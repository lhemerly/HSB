//! Consistent P1 projection and transpose force transfer on coplanar overlaps,
//! paired facets, or explicitly charted nonmatching faceted surfaces.
//!
//! This fixed-reference operator supports the standalone moving FSI trial,
//! which admits current geometry explicitly. Circulation trials and runs can
//! also use it with explicit work and geometry limits.
use std::collections::{BTreeMap, BTreeSet};

mod objective;
mod rigid;
pub use objective::{
    ObjectiveMidpointDiagnostics, ObjectiveMidpointForce, ObjectiveMidpointForceLimits,
    ObjectiveMidpointOptions, ObjectiveMidpointStep, ObjectiveMortar, ObjectiveOptions,
    ObjectiveSecant, ObjectiveSecantDiagnostics, ObjectiveSecantOptions, ObjectiveState,
    ObjectiveStep, ObjectiveStepOptions,
};
#[cfg(feature = "p2-fsi-circulation")]
pub(crate) use objective::{ObjectiveMidpointStepHistory, ObjectiveStepHistory};
use rigid::RigidCorrection;
pub use rigid::RigidCorrectionOptions;

use hemo_core::{Error, Result};
use hemo_geom::volume::TetrahedralMesh;

use super::chart::build_charted_with_rows;
use super::{
    ChartPatch, CoplanarOverlap, OverlapOptions, SurfacePatch, build_faceted_with_rows,
    build_with_rows,
};
use crate::surface_traction::StructuralSample;

/// Per-call limits for face/sample visits and the consistent-mass solve.
/// Overlap construction has its own `OverlapOptions` limits. Vector operations
/// and all construction work, including mass setup, are outside `maximum_work`.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "p2-fsi-circulation", derive(serde::Serialize))]
pub struct MortarOptions {
    /// Maximum iterations for each of the three scalar mass solves.
    pub maximum_iterations: usize,
    /// Shared face/sample-visit allowance for one transfer or geometry check.
    pub maximum_work: usize,
    /// Maximum true L2 residual divided by the L2 right-hand-side norm.
    pub relative_residual_tolerance: f64,
}

impl Default for MortarOptions {
    fn default() -> Self {
        Self {
            maximum_iterations: 512,
            maximum_work: 100_000_000,
            relative_residual_tolerance: 1e-12,
        }
    }
}

impl MortarOptions {
    fn validate(self) -> Result<()> {
        if self.maximum_iterations == 0
            || self.maximum_iterations > 100_000
            || self.maximum_work == 0
            || !self.relative_residual_tolerance.is_finite()
            || !(0. ..1.).contains(&self.relative_residual_tolerance)
            || self.relative_residual_tolerance == 0.
        {
            return Err(Error::InvalidInput("mortar solver options"));
        }
        Ok(())
    }
}

/// Diagnostics across the three scalar solves in one transfer.
#[derive(Debug, Clone, Copy)]
pub struct MortarDiagnostics {
    pub iterations: usize,
    pub maximum_relative_true_residual: f64,
    /// Face and overlap-sample visits in this call, not total CPU work.
    pub work: usize,
}

/// A completed transfer, in the ordering documented by the called method.
#[derive(Debug)]
pub struct MortarTransfer {
    pub values: Vec<[f64; 3]>,
    pub diagnostics: MortarDiagnostics,
}

/// Constrained P2 reactions and their P1 fluid-vertex condensation.
#[cfg(feature = "p2-surface-traction")]
#[derive(Debug)]
pub struct MortarP2Reactions {
    /// Selected global P2 node indices in ascending order.
    pub nodes: Vec<usize>,
    /// Fluid-on-structure force at each selected node, in newtons.
    pub fluid_on_structure_n: Vec<[f64; 3]>,
    /// Condensed force in `CoplanarMortar::fluid_vertices()` order.
    pub vertex_forces_n: Vec<[f64; 3]>,
    /// Interface face visits for condensation; excludes later transfers.
    pub work: usize,
}

/// Current gap and opposing-normal measurements on the reference overlap.
#[derive(Debug, Clone, Copy)]
pub struct MortarGeometryDiagnostics {
    /// Maximum Euclidean gap over all overlap-triangle vertices in metres.
    pub maximum_gap_m: f64,
    /// Minimum negative dot product of corresponding current outward normals.
    pub minimum_opposition_cos: f64,
    /// Overlap-sample visits used by this measurement.
    pub work: usize,
}

impl MortarGeometryDiagnostics {
    /// Apply caller-selected tolerances after retaining the measured values.
    pub fn admit(self, maximum_gap_m: f64, minimum_opposition_cos: f64) -> Result<()> {
        if !maximum_gap_m.is_finite()
            || maximum_gap_m < 0.
            || !minimum_opposition_cos.is_finite()
            || !(0. ..=1.).contains(&minimum_opposition_cos)
            || minimum_opposition_cos == 0.
        {
            return Err(Error::InvalidInput("mortar geometry tolerances"));
        }
        if !self.maximum_gap_m.is_finite()
            || self.maximum_gap_m < 0.
            || !self.minimum_opposition_cos.is_finite()
            || !(-1. ..=1.).contains(&self.minimum_opposition_cos)
        {
            return Err(Error::Numerical("mortar geometry measurements"));
        }
        if self.maximum_gap_m > maximum_gap_m {
            return Err(Error::InvalidInput("mortar current gap"));
        }
        if self.minimum_opposition_cos < minimum_opposition_cos {
            return Err(Error::InvalidInput("mortar current normals"));
        }
        Ok(())
    }
}

#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "p2-fsi-circulation", derive(serde::Serialize))]
struct Face {
    #[cfg(feature = "p2-surface-traction")]
    index: usize,
    vertices: [usize; 3],
    area_over_twelve: f64,
}

#[derive(Debug, Clone, PartialEq)]
#[cfg_attr(feature = "p2-fsi-circulation", derive(serde::Serialize))]
struct Sample {
    fluid_face: usize,
    solid_face: usize,
    fluid_vertices: [usize; 3],
    fluid_weights: [f64; 3],
    solid_vertices: [usize; 3],
    solid_weights: [f64; 3],
    area: f64,
}

/// Fixed-reference consistent P1 fluid/solid overlap projection. `build_faceted`
/// couples coplanar patch pairs; `build_charted` accepts explicit common charts.
///
/// `interpolate` returns fluid values in `fluid_vertices()` order. For the
/// transpose transfer, input forces use that same order and must already act
/// on the structure; reverse fluid-on-fluid forces before passing them in.
#[derive(Debug)]
pub struct CoplanarMortar<'a> {
    overlap: CoplanarOverlap<'a>,
    fluid_vertices: Vec<usize>,
    faces: Vec<Face>,
    samples: Vec<Sample>,
    diagonal: Vec<f64>,
    options: MortarOptions,
    rigid_correction: Option<RigidCorrection>,
}

/// Exact, owned identity of the fluid reference and assembled operator.
/// The structural reference object is checked separately by the run.
#[cfg(feature = "p2-fsi-circulation")]
#[derive(Clone, PartialEq, serde::Serialize)]
pub(crate) struct MortarDefinition {
    fluid_vertices_m: Vec<[f64; 3]>,
    fluid_cells: Vec<[u32; 4]>,
    fluid_vertices: Vec<usize>,
    faces: Vec<Face>,
    samples: Vec<Sample>,
    diagonal: Vec<f64>,
    options: MortarOptions,
    #[serde(skip_serializing_if = "Option::is_none")]
    rigid_correction: Option<Box<RigidCorrection>>,
}

struct Work {
    remaining: usize,
    initial: usize,
}

impl Work {
    fn new(limit: usize) -> Self {
        Self {
            remaining: limit,
            initial: limit,
        }
    }

    fn charge(&mut self, count: usize) -> Result<()> {
        self.remaining = self
            .remaining
            .checked_sub(count)
            .ok_or(Error::ResourceLimit("mortar work"))?;
        Ok(())
    }

    fn used(&self) -> usize {
        self.initial - self.remaining
    }
}

fn cancel(cancelled: &impl Fn() -> bool) -> Result<()> {
    if cancelled() {
        Err(Error::Cancelled)
    } else {
        Ok(())
    }
}

fn norm(values: &[f64]) -> f64 {
    values.iter().fold(0f64, |a, &v| a.hypot(v))
}

fn dot(a: &[f64], b: &[f64]) -> Result<f64> {
    let value: f64 = a.iter().zip(b).map(|(x, y)| x * y).sum();
    if value.is_finite() {
        Ok(value)
    } else {
        Err(Error::Numerical("mortar dot product"))
    }
}

impl<'a> CoplanarMortar<'a> {
    /// Build from complete, oppositely oriented coplanar patches. Coverage,
    /// overlap, reference gap and pair-check limits are checked by the overlap
    /// builder before the consistent surface mass operator is assembled.
    pub fn build(
        fluid: &'a TetrahedralMesh,
        solid: &'a TetrahedralMesh,
        fluid_faces: &[usize],
        solid_faces: &[usize],
        overlap_options: OverlapOptions,
        options: MortarOptions,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        options.validate()?;
        let (overlap, structural) = build_with_rows(
            fluid,
            solid,
            fluid_faces,
            solid_faces,
            overlap_options,
            &cancelled,
        )?;
        Self::assemble(
            fluid,
            solid,
            fluid_faces,
            overlap,
            structural,
            options,
            &cancelled,
        )
    }

    /// Assemble one globally coupled surface mass operator over a faceted
    /// interface. Each pair must cover a complete coplanar region and each
    /// reference plane must occur in only one patch. Adjacent patches can
    /// share vertices and their projection remains coupled at those vertices.
    pub fn build_faceted(
        fluid: &'a TetrahedralMesh,
        solid: &'a TetrahedralMesh,
        patches: &[SurfacePatch<'_>],
        overlap_options: OverlapOptions,
        options: MortarOptions,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        options.validate()?;
        let (overlap, structural, faces) =
            build_faceted_with_rows(fluid, solid, patches, overlap_options, &cancelled)?;
        Self::assemble(
            fluid, solid, &faces, overlap, structural, options, &cancelled,
        )
    }

    /// Build a single conservative operator from explicit common charts for
    /// nonmatching faceted surfaces. Chart coverage is checked independently
    /// for every pair, and reference geometry is checked over all overlap
    /// triangle vertices before the operator is returned. The caller remains
    /// responsible for valid charts and global physical self-intersections.
    pub fn build_charted(
        fluid: &'a TetrahedralMesh,
        solid: &'a TetrahedralMesh,
        charts: &[ChartPatch<'_>],
        overlap_options: OverlapOptions,
        minimum_opposition_cos: f64,
        options: MortarOptions,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        options.validate()?;
        let (overlap, structural, faces) = build_charted_with_rows(
            fluid,
            solid,
            charts,
            overlap_options,
            minimum_opposition_cos,
            &cancelled,
        )?;
        let mortar = Self::assemble(
            fluid, solid, &faces, overlap, structural, options, &cancelled,
        )?;
        mortar
            .measure_configuration(fluid, solid, &cancelled)?
            .admit(overlap_options.distance_tolerance_m, minimum_opposition_cos)?;
        Ok(mortar)
    }

    fn assemble(
        fluid: &'a TetrahedralMesh,
        solid: &'a TetrahedralMesh,
        fluid_faces: &[usize],
        overlap: CoplanarOverlap<'a>,
        structural: Vec<StructuralSample>,
        options: MortarOptions,
        cancelled: &impl Fn() -> bool,
    ) -> Result<Self> {
        cancel(&cancelled)?;
        let mut unique = BTreeSet::new();
        for (i, &face) in fluid_faces.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            for vertex in fluid.boundary_faces()[face].vertices() {
                unique.insert(vertex as usize);
            }
        }
        let fluid_vertices: Vec<_> = unique.into_iter().collect();
        let index: BTreeMap<_, _> = fluid_vertices
            .iter()
            .enumerate()
            .map(|(i, &v)| (v, i))
            .collect();
        let mut faces = Vec::with_capacity(fluid_faces.len());
        let mut by_face = BTreeMap::new();
        let mut diagonal = vec![0.; fluid_vertices.len()];
        for (i, &face) in fluid_faces.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            let f = fluid.boundary_faces()[face];
            let vertices = f.vertices().map(|v| index[&(v as usize)]);
            let area_over_twelve = f.area_m2() / 12.;
            if !area_over_twelve.is_finite() || area_over_twelve <= 0. {
                return Err(Error::Numerical("mortar face area"));
            }
            for &vertex in &vertices {
                diagonal[vertex] += 2. * area_over_twelve;
            }
            by_face.insert(face, vertices);
            faces.push(Face {
                #[cfg(feature = "p2-surface-traction")]
                index: face,
                vertices,
                area_over_twelve,
            });
        }
        if diagonal.iter().any(|x| !x.is_finite() || *x <= 0.) {
            return Err(Error::Numerical("mortar mass diagonal"));
        }
        if overlap.transfer.samples().len() != structural.len() {
            return Err(Error::Numerical("mortar sample count"));
        }
        let mut samples = Vec::with_capacity(structural.len());
        for (i, (sample, mapped)) in overlap
            .transfer
            .samples()
            .iter()
            .zip(structural)
            .enumerate()
        {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            let vertices = *by_face
                .get(&sample.face)
                .ok_or(Error::Numerical("mortar sample face"))?;
            let solid_vertices = solid.boundary_faces()[mapped.face]
                .vertices()
                .map(|v| v as usize);
            samples.push(Sample {
                fluid_face: sample.face,
                solid_face: mapped.face,
                fluid_vertices: vertices,
                fluid_weights: sample.barycentric,
                solid_vertices,
                solid_weights: mapped.barycentric,
                area: sample.area_weight_m2,
            });
        }
        cancel(&cancelled)?;
        Ok(Self {
            overlap,
            fluid_vertices,
            faces,
            samples,
            diagonal,
            options,
            rigid_correction: None,
        })
    }

    /// Opt in to a global linear correction that reproduces reference rigid
    /// translations and infinitesimal rotations and transfers their conjugate
    /// force and moment. This changes
    /// the operator and can introduce nonlocal forces. In a deforming run it
    /// preserves reference, not necessarily current-configuration, moments.
    pub fn with_rigid_motion_correction(
        mut self,
        options: RigidCorrectionOptions,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        if self.rigid_correction.is_some() {
            return Err(Error::InvalidInput(
                "mortar rigid correction already enabled",
            ));
        }
        self.rigid_correction = Some(RigidCorrection::build(&self, options, &cancelled)?);
        Ok(self)
    }

    pub fn fluid_vertices(&self) -> &[usize] {
        &self.fluid_vertices
    }

    pub fn overlap(&self) -> &CoplanarOverlap<'a> {
        &self.overlap
    }

    /// Per-call limits used by this operator.
    pub fn options(&self) -> MortarOptions {
        self.options
    }

    #[cfg(feature = "p2-fsi-circulation")]
    pub(crate) fn definition(&self) -> MortarDefinition {
        let fluid = self.overlap.transfer.fluid_mesh();
        MortarDefinition {
            fluid_vertices_m: fluid.vertices_m().iter().map(|p| [p.x, p.y, p.z]).collect(),
            fluid_cells: fluid.cells().to_vec(),
            fluid_vertices: self.fluid_vertices.clone(),
            faces: self.faces.clone(),
            samples: self.samples.clone(),
            diagonal: self.diagonal.clone(),
            options: self.options,
            rigid_correction: self.rigid_correction.clone().map(Box::new),
        }
    }

    /// Fluid boundary faces in the order supplied at construction.
    #[cfg(feature = "p2-surface-traction")]
    pub fn fluid_faces(&self) -> impl Iterator<Item = usize> + '_ {
        self.faces.iter().map(|face| face.index)
    }

    /// Condense the negative uncondensed P2 momentum residual onto fluid P1
    /// interface vertices. Each P2 edge force is split equally between its
    /// endpoints, matching the P1 mesh-motion interpolation. Nodes shared with
    /// other boundaries are wholly owned by this interface, as in
    /// `SurfaceMotion::p2_reactions`. The caller must measure and admit the
    /// current solid/fluid geometry before using these forces in a moving solve.
    #[cfg(feature = "p2-surface-traction")]
    pub fn condense_p2_reactions(
        &self,
        model: &hemo_solver_3d::tetra_p2::Model<'_>,
        residual: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<MortarP2Reactions> {
        cancel(&cancelled)?;
        let fluid = model.mesh();
        let reference = self.overlap.transfer.fluid_mesh();
        if fluid.vertices_m().len() != reference.vertices_m().len()
            || fluid.cells() != reference.cells()
            || fluid.boundary_faces().len() != reference.boundary_faces().len()
        {
            return Err(Error::InvalidInput("mortar topology changed"));
        }
        if residual.len() != model.nodes_m().len()
            || residual.iter().flatten().any(|v| !v.is_finite())
        {
            return Err(Error::InvalidInput("mortar P2 residual"));
        }
        let mut work = Work::new(self.options.maximum_work);
        work.charge(self.faces.len())?;
        let mut fixed = vec![false; model.nodes_m().len()];
        for &node in model.boundary_nodes() {
            fixed[node] = true;
        }
        let mut selected = BTreeMap::<usize, [f64; 3]>::new();
        let mut vertex_forces = vec![[0.; 3]; self.fluid_vertices.len()];
        for (i, &vertex) in self.fluid_vertices.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            if !fixed[vertex] {
                return Err(Error::InvalidInput("unconstrained mortar P2 node"));
            }
            let force = residual[vertex].map(|v| -v);
            selected.insert(vertex, force);
            vertex_forces[i] = force;
        }
        let mut edges = BTreeMap::<usize, (usize, usize)>::new();
        for (i, face) in self.faces.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            if fluid.boundary_faces()[face.index].vertices()
                != reference.boundary_faces()[face.index].vertices()
            {
                return Err(Error::InvalidInput("mortar face orientation changed"));
            }
            let nodes = model.boundary_face_velocity_nodes(face.index)?;
            for (&node, (a, b)) in nodes[3..].iter().zip([(0, 1), (0, 2), (1, 2)]) {
                if !fixed[node] {
                    return Err(Error::InvalidInput("unconstrained mortar P2 node"));
                }
                let pair = (nodes[a].min(nodes[b]), nodes[a].max(nodes[b]));
                if edges.insert(node, pair).is_some_and(|old| old != pair) {
                    return Err(Error::Numerical("inconsistent mortar P2 edge"));
                }
            }
        }
        for (i, (&node, &(a, b))) in edges.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            let force = residual[node].map(|v| -v);
            selected.insert(node, force);
            let ia = self
                .fluid_vertices
                .binary_search(&a)
                .map_err(|_| Error::Numerical("mortar edge vertex"))?;
            let ib = self
                .fluid_vertices
                .binary_search(&b)
                .map_err(|_| Error::Numerical("mortar edge vertex"))?;
            for (k, value) in force.iter().enumerate() {
                vertex_forces[ia][k] += value / 2.;
                vertex_forces[ib][k] += value / 2.;
            }
        }
        if vertex_forces.iter().flatten().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("mortar P2 force accumulation"));
        }
        cancel(&cancelled)?;
        let (nodes, fluid_on_structure_n) = selected.into_iter().unzip();
        Ok(MortarP2Reactions {
            nodes,
            fluid_on_structure_n,
            vertex_forces_n: vertex_forces,
            work: work.used(),
        })
    }

    /// Measure current geometry at the fixed reference overlap. Within each
    /// overlap triangle the gap is affine; reconstructing its three vertex
    /// gaps from the three degree-two quadrature samples gives a maximum over
    /// that triangle. This does not check nonadjacent self-intersections.
    pub fn measure_configuration(
        &self,
        fluid: &TetrahedralMesh,
        solid: &TetrahedralMesh,
        cancelled: impl Fn() -> bool,
    ) -> Result<MortarGeometryDiagnostics> {
        cancel(&cancelled)?;
        for (current, reference) in [
            (fluid, self.overlap.transfer.fluid_mesh()),
            (solid, self.overlap.transfer.structural_mesh()),
        ] {
            if current.vertices_m().len() != reference.vertices_m().len()
                || current.cells() != reference.cells()
                || current.boundary_faces().len() != reference.boundary_faces().len()
            {
                return Err(Error::InvalidInput("mortar topology changed"));
            }
        }
        if !self.samples.len().is_multiple_of(3) {
            return Err(Error::Numerical("mortar overlap triangle samples"));
        }
        let mut work = Work::new(self.options.maximum_work);
        work.charge(self.samples.len())?;
        let mut maximum_gap: f64 = 0.;
        let mut minimum_opposition: f64 = 1.;
        for (i, triangle) in self.samples.chunks_exact(3).enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            let first = &triangle[0];
            if triangle
                .iter()
                .any(|s| s.fluid_face != first.fluid_face || s.solid_face != first.solid_face)
            {
                return Err(Error::Numerical("mortar overlap triangle faces"));
            }
            let ff = fluid.boundary_faces()[first.fluid_face];
            let sf = solid.boundary_faces()[first.solid_face];
            if ff.vertices()
                != self.overlap.transfer.fluid_mesh().boundary_faces()[first.fluid_face].vertices()
                || sf.vertices()
                    != self.overlap.transfer.structural_mesh().boundary_faces()[first.solid_face]
                        .vertices()
            {
                return Err(Error::InvalidInput("mortar face orientation changed"));
            }
            let nf = ff.outward_normal();
            let ns = sf.outward_normal();
            let opposition = -(0..3).map(|k| nf[k] * ns[k]).sum::<f64>();
            if !opposition.is_finite() {
                return Err(Error::Numerical("mortar current normals"));
            }
            minimum_opposition = minimum_opposition.min(opposition.clamp(-1., 1.));
            let mut gaps = [[0.; 3]; 3];
            let anchor = fluid.vertices_m()[ff.vertices()[0] as usize];
            for (gap, sample) in gaps.iter_mut().zip(triangle) {
                for ((&fv, &fw), (&sv, &sw)) in ff
                    .vertices()
                    .iter()
                    .zip(&sample.fluid_weights)
                    .zip(sample.solid_vertices.iter().zip(&sample.solid_weights))
                {
                    for (k, component) in gap.iter_mut().enumerate() {
                        *component += fw * (fluid.vertices_m()[fv as usize][k] - anchor[k])
                            - sw * (solid.vertices_m()[sv][k] - anchor[k]);
                    }
                }
            }
            let mean: [f64; 3] =
                std::array::from_fn(|k| gaps.iter().map(|g| g[k]).sum::<f64>() / 3.);
            for gap in gaps {
                let vertex_gap: [f64; 3] = std::array::from_fn(|k| 2. * gap[k] - mean[k]);
                let length = norm(&vertex_gap);
                if !length.is_finite() {
                    return Err(Error::Numerical("mortar current gap"));
                }
                maximum_gap = maximum_gap.max(length);
            }
        }
        cancel(&cancelled)?;
        Ok(MortarGeometryDiagnostics {
            maximum_gap_m: maximum_gap,
            minimum_opposition_cos: minimum_opposition,
            work: work.used(),
        })
    }

    fn multiply(
        &self,
        values: &[f64],
        work: &mut Work,
        cancelled: &impl Fn() -> bool,
    ) -> Result<Vec<f64>> {
        work.charge(self.faces.len())?;
        let mut result = vec![0.; values.len()];
        for (i, face) in self.faces.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(cancelled)?;
            }
            let [a, b, c] = face.vertices;
            let sum = values[a] + values[b] + values[c];
            for vertex in [a, b, c] {
                result[vertex] += face.area_over_twelve * (sum + values[vertex]);
            }
        }
        if result.iter().any(|x| !x.is_finite()) {
            return Err(Error::Numerical("mortar mass multiply"));
        }
        Ok(result)
    }

    fn solve(
        &self,
        rhs: &[f64],
        work: &mut Work,
        cancelled: &impl Fn() -> bool,
    ) -> Result<(Vec<f64>, usize, f64)> {
        let rhs_norm = norm(rhs);
        if !rhs_norm.is_finite() {
            return Err(Error::Numerical("mortar right hand side"));
        }
        let mut x = vec![0.; rhs.len()];
        if rhs_norm == 0. {
            return Ok((x, 0, 0.));
        }
        let mut residual = rhs.to_vec();
        let mut z: Vec<_> = residual
            .iter()
            .zip(&self.diagonal)
            .map(|(r, d)| r / d)
            .collect();
        let mut direction = z.clone();
        let mut rz = dot(&residual, &z)?;
        for iteration in 1..=self.options.maximum_iterations {
            cancel(cancelled)?;
            let product = self.multiply(&direction, work, cancelled)?;
            let denom = dot(&direction, &product)?;
            if rz <= 0. || denom <= 0. {
                return Err(Error::Numerical("mortar conjugate gradient breakdown"));
            }
            let alpha = rz / denom;
            if !alpha.is_finite() {
                return Err(Error::Numerical("mortar conjugate gradient step"));
            }
            for i in 0..x.len() {
                x[i] += alpha * direction[i];
                residual[i] -= alpha * product[i];
            }
            if norm(&residual) <= self.options.relative_residual_tolerance * rhs_norm {
                let exact = self.multiply(&x, work, cancelled)?;
                let true_residual: Vec<_> = rhs.iter().zip(exact).map(|(b, a)| b - a).collect();
                let relative = norm(&true_residual) / rhs_norm;
                if !relative.is_finite() {
                    return Err(Error::Numerical("mortar true residual"));
                }
                if relative <= self.options.relative_residual_tolerance {
                    return Ok((x, iteration, relative));
                }
                // Restart from the recomputed residual rather than accepting drift.
                residual = true_residual;
                z = residual
                    .iter()
                    .zip(&self.diagonal)
                    .map(|(r, d)| r / d)
                    .collect();
                direction.clone_from(&z);
                rz = dot(&residual, &z)?;
                continue;
            }
            z = residual
                .iter()
                .zip(&self.diagonal)
                .map(|(r, d)| r / d)
                .collect();
            let next = dot(&residual, &z)?;
            if next <= 0. {
                return Err(Error::Numerical("mortar conjugate gradient breakdown"));
            }
            let beta = next / rz;
            if !beta.is_finite() {
                return Err(Error::Numerical("mortar conjugate gradient step"));
            }
            for (d, z) in direction.iter_mut().zip(&z) {
                *d = z + beta * *d;
            }
            rz = next;
        }
        Err(Error::Numerical("mortar iteration limit"))
    }

    /// L2-project structural P1 displacement or velocity onto fluid P1 vertices.
    /// If rigid correction is enabled, the returned values also include its
    /// nonlocal adjustment; the diagnostic residual applies to the underlying
    /// mass solve, not to the corrected values.
    pub fn interpolate(
        &self,
        structural: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<MortarTransfer> {
        cancel(&cancelled)?;
        if structural.len() != self.overlap.transfer.structural_mesh().vertices_m().len()
            || structural.iter().flatten().any(|x| !x.is_finite())
        {
            return Err(Error::InvalidInput("mortar structural values"));
        }
        let mut work = Work::new(self.options.maximum_work);
        work.charge(self.samples.len())?;
        let mut rhs = vec![[0.; 3]; self.fluid_vertices.len()];
        for (i, s) in self.samples.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            let mut value = [0.; 3];
            for (vertex, weight) in s.solid_vertices.into_iter().zip(s.solid_weights) {
                for (out, component) in value.iter_mut().zip(structural[vertex]) {
                    *out += weight * component;
                }
            }
            for (vertex, weight) in s.fluid_vertices.into_iter().zip(s.fluid_weights) {
                for (out, component) in rhs[vertex].iter_mut().zip(value) {
                    *out += s.area * weight * component;
                }
            }
        }
        let mut result = self.solve_vectors(&rhs, &mut work, &cancelled)?;
        if let Some(correction) = &self.rigid_correction {
            correction.interpolate(structural, &mut result.values, &mut work, &cancelled)?;
            result.diagnostics.work = work.used();
        }
        Ok(result)
    }

    fn solve_vectors(
        &self,
        rhs: &[[f64; 3]],
        work: &mut Work,
        cancelled: &impl Fn() -> bool,
    ) -> Result<MortarTransfer> {
        let mut values = vec![[0.; 3]; rhs.len()];
        let mut iterations = 0usize;
        let mut residual: f64 = 0.;
        for axis in 0..3 {
            let b: Vec<_> = rhs.iter().map(|v| v[axis]).collect();
            let (x, count, relative) = self.solve(&b, work, cancelled)?;
            iterations = iterations
                .checked_add(count)
                .ok_or(Error::ResourceLimit("mortar iterations"))?;
            residual = residual.max(relative);
            for (value, x) in values.iter_mut().zip(x) {
                value[axis] = x;
            }
        }
        Ok(MortarTransfer {
            values,
            diagnostics: MortarDiagnostics {
                iterations,
                maximum_relative_true_residual: residual,
                work: work.used(),
            },
        })
    }

    /// Transfer already-integrated fluid-vertex forces by the exact transpose
    /// of the projection, up to the reported mass-solve residual.
    pub fn distribute_forces(
        &self,
        fluid_forces_n: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<MortarTransfer> {
        cancel(&cancelled)?;
        if fluid_forces_n.len() != self.fluid_vertices.len()
            || fluid_forces_n.iter().flatten().any(|x| !x.is_finite())
        {
            return Err(Error::InvalidInput("mortar fluid forces"));
        }
        let mut work = Work::new(self.options.maximum_work);
        let solved = self.solve_vectors(fluid_forces_n, &mut work, &cancelled)?;
        work.charge(self.samples.len())?;
        let mut result = vec![[0.; 3]; self.overlap.transfer.structural_mesh().vertices_m().len()];
        for (i, s) in self.samples.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            let mut value = [0.; 3];
            for (vertex, weight) in s.fluid_vertices.into_iter().zip(s.fluid_weights) {
                for (out, component) in value.iter_mut().zip(solved.values[vertex]) {
                    *out += weight * component;
                }
            }
            for (vertex, weight) in s.solid_vertices.into_iter().zip(s.solid_weights) {
                for (out, component) in result[vertex].iter_mut().zip(value) {
                    *out += s.area * weight * component;
                }
            }
        }
        if let Some(correction) = &self.rigid_correction {
            correction.distribute(fluid_forces_n, &mut result, &mut work, &cancelled)?;
        }
        if result.iter().flatten().any(|x| !x.is_finite()) {
            return Err(Error::Numerical("mortar force accumulation"));
        }
        Ok(MortarTransfer {
            values: result,
            diagnostics: MortarDiagnostics {
                work: work.used(),
                ..solved.diagnostics
            },
        })
    }
}
