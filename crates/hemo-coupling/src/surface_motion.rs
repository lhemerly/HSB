//! A shared P1 interface map for fluid-boundary motion and structural loads.
//!
//! Each fluid triangle must lie within one structural triangle. The same
//! interpolation rows are used at fluid vertices and at force quadrature
//! points, so their transpose maps are work-conjugate. Callers must identify
//! all physical interface faces; this type cannot infer missing coverage.
use std::collections::{BTreeMap, HashSet};

use hemo_core::{Error, Result};
use hemo_geom::volume::TetrahedralMesh;

use crate::surface_traction::{FluidTractionTransfer, StructuralSample, fluid_samples};
use crate::surface_transfer::{SurfacePoint, SurfaceTransfer};

const MAX_INTERFACE_FACES: usize = 333_333;
const WEIGHT_TOLERANCE: f64 = 1e-12;

/// All vertex and weight orders follow the corresponding reference boundary
/// face's `vertices()` order. A fluid face may occupy part of a solid face.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(feature = "p2-fsi-circulation", derive(serde::Serialize))]
pub struct FaceMapping {
    pub fluid_face: usize,
    pub structural_face: usize,
    pub structural_weights_at_fluid_vertices: [[f64; 3]; 3],
}

/// Fluid-on-structure reactions at selected P2 nodes and on the solid.
#[cfg(feature = "p2-surface-traction")]
#[derive(Debug)]
pub struct P2Reactions {
    pub fluid_nodes: Vec<usize>,
    pub fluid_on_structure_n: Vec<[f64; 3]>,
    pub structural_force_n: Vec<[f64; 3]>,
}

/// A fixed-reference interface operator. Reconstruct force transfer at each
/// configuration with `traction_transfer` before sampling current stresses.
#[derive(Debug)]
pub struct SurfaceMotion<'a> {
    fluid_reference: &'a TetrahedralMesh,
    structural_reference: &'a TetrahedralMesh,
    faces: Vec<FaceMapping>,
    fluid_vertices: Vec<usize>,
    rows: Vec<SurfacePoint>,
    vertex_transfer: SurfaceTransfer,
    tolerance_m: f64,
    minimum_opposition_cos: f64,
}

/// Owned reference definition for a resumable run. It identifies the explicit
/// fluid reference geometry and mapping, not anatomical validity.
#[cfg(feature = "p2-fsi-circulation")]
#[derive(Clone, PartialEq, serde::Serialize)]
pub(crate) struct MotionDefinition {
    fluid_vertices_m: Vec<[f64; 3]>,
    fluid_cells: Vec<[u32; 4]>,
    faces: Vec<FaceMapping>,
    tolerance_m: f64,
    minimum_opposition_cos: f64,
}

fn check_cancel(cancelled: &impl Fn() -> bool) -> Result<()> {
    if cancelled() {
        Err(Error::Cancelled)
    } else {
        Ok(())
    }
}

fn equivalent(a: &SurfacePoint, b: &SurfacePoint) -> bool {
    let mut weights = BTreeMap::<usize, f64>::new();
    for (&i, &v) in a.structural_vertices.iter().zip(&a.weights) {
        *weights.entry(i).or_default() += v;
    }
    for (&i, &v) in b.structural_vertices.iter().zip(&b.weights) {
        *weights.entry(i).or_default() -= v;
    }
    weights.values().all(|x| x.abs() <= WEIGHT_TOLERANCE)
}

fn same_topology(reference: &TetrahedralMesh, current: &TetrahedralMesh) -> bool {
    reference.vertices_m().len() == current.vertices_m().len()
        && reference.cells() == current.cells()
        && reference.boundary_faces().len() == current.boundary_faces().len()
}

impl<'a> SurfaceMotion<'a> {
    pub fn new(
        fluid_reference: &'a TetrahedralMesh,
        structural_reference: &'a TetrahedralMesh,
        faces: &[FaceMapping],
        tolerance_m: f64,
        minimum_opposition_cos: f64,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        check_cancel(&cancelled)?;
        if faces.is_empty() {
            return Err(Error::InvalidInput("empty interface motion faces"));
        }
        if faces.len() > MAX_INTERFACE_FACES {
            return Err(Error::ResourceLimit("interface motion faces"));
        }
        let mut faces = faces.to_vec();
        let mut seen = HashSet::with_capacity(faces.len());
        let mut vertices = BTreeMap::<usize, SurfacePoint>::new();
        for (j, mapping) in faces.iter_mut().enumerate() {
            if j % 4096 == 0 {
                check_cancel(&cancelled)?;
            }
            let fluid = fluid_reference
                .boundary_faces()
                .get(mapping.fluid_face)
                .ok_or(Error::InvalidInput("invalid fluid interface face"))?;
            let solid = structural_reference
                .boundary_faces()
                .get(mapping.structural_face)
                .ok_or(Error::InvalidInput("invalid structural interface face"))?;
            if !seen.insert(mapping.fluid_face) {
                return Err(Error::InvalidInput("duplicate fluid interface face"));
            }
            for (&v, weights) in fluid
                .vertices()
                .iter()
                .zip(&mut mapping.structural_weights_at_fluid_vertices)
            {
                if weights.iter().any(|w| !w.is_finite() || *w < 0. || *w > 1.)
                    || (weights.iter().sum::<f64>() - 1.).abs() > WEIGHT_TOLERANCE
                {
                    return Err(Error::InvalidInput("interface vertex weights"));
                }
                let sum = weights.iter().sum::<f64>();
                for weight in weights.iter_mut() {
                    *weight /= sum;
                }
                let row = SurfacePoint {
                    structural_vertices: solid.vertices().map(|x| x as usize),
                    weights: *weights,
                };
                if let Some(previous) = vertices.get(&(v as usize)) {
                    if !equivalent(previous, &row) {
                        return Err(Error::InvalidInput("inconsistent shared interface vertex"));
                    }
                } else {
                    vertices.insert(v as usize, row);
                }
            }
        }
        let (fluid_vertices, rows): (Vec<_>, Vec<_>) = vertices.into_iter().unzip();
        let structural_positions: Vec<_> = structural_reference
            .vertices_m()
            .iter()
            .map(|p| [p.x, p.y, p.z])
            .collect();
        let fluid_positions: Vec<_> = fluid_vertices
            .iter()
            .map(|&i| {
                let p = fluid_reference.vertices_m()[i];
                [p.x, p.y, p.z]
            })
            .collect();
        let vertex_transfer =
            SurfaceTransfer::new(&structural_positions, &fluid_positions, &rows, tolerance_m)?;
        let result = Self {
            fluid_reference,
            structural_reference,
            faces,
            fluid_vertices,
            rows,
            vertex_transfer,
            tolerance_m,
            minimum_opposition_cos,
        };
        // The quadrature transfer additionally checks face orientation, sample
        // geometry, and admissibility of the prescribed opposition tolerance.
        result.traction_transfer(fluid_reference, structural_reference, &cancelled)?;
        check_cancel(&cancelled)?;
        Ok(result)
    }

    pub fn fluid_vertices(&self) -> &[usize] {
        &self.fluid_vertices
    }

    pub fn fluid_reference(&self) -> &'a TetrahedralMesh {
        self.fluid_reference
    }

    pub fn structural_reference(&self) -> &'a TetrahedralMesh {
        self.structural_reference
    }

    pub fn faces(&self) -> &[FaceMapping] {
        &self.faces
    }

    #[cfg(feature = "p2-fsi-circulation")]
    pub(crate) fn definition(&self) -> MotionDefinition {
        MotionDefinition {
            fluid_vertices_m: self
                .fluid_reference
                .vertices_m()
                .iter()
                .map(|p| [p.x, p.y, p.z])
                .collect(),
            fluid_cells: self.fluid_reference.cells().to_vec(),
            faces: self.faces.clone(),
            tolerance_m: self.tolerance_m,
            minimum_opposition_cos: self.minimum_opposition_cos,
        }
    }

    /// Values are returned in `fluid_vertices()` order.
    pub fn interpolate(&self, structural_values: &[[f64; 3]]) -> Result<Vec<[f64; 3]>> {
        self.vertex_transfer.interpolate(structural_values)
    }

    /// Distribute integrated fluid-vertex forces with the transpose map.
    pub fn distribute_vertex_forces(&self, fluid_forces: &[[f64; 3]]) -> Result<Vec<[f64; 3]>> {
        self.vertex_transfer.distribute_forces(fluid_forces)
    }

    /// Transfer the negative of the fluid's unconstrained momentum residual.
    /// The interface owns the entire reaction at every selected constrained
    /// P2 node, including nodes shared with non-interface boundary faces.
    /// P2 edge-node virtual motion is the average of its endpoint motions.
    #[cfg(feature = "p2-surface-traction")]
    pub fn p2_reactions(
        &self,
        state: &hemo_solver_3d::tetra_p2::State<'_, '_>,
        cancelled: impl Fn() -> bool,
    ) -> Result<P2Reactions> {
        let model = state.model();
        let residual = state
            .momentum_residual_n()
            .ok_or(Error::InvalidInput("P2 momentum residual required"))?;
        self.p2_reactions_from_residual(model, residual, cancelled)
    }

    /// Transfer a supplied uncondensed P2 residual, for example the midpoint
    /// residual of a trial, rather than its extrapolated endpoint residual.
    #[cfg(feature = "p2-surface-traction")]
    pub fn p2_reactions_from_residual(
        &self,
        model: &hemo_solver_3d::tetra_p2::Model<'_>,
        residual: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<P2Reactions> {
        check_cancel(&cancelled)?;
        let fluid = model.mesh();
        if !same_topology(self.fluid_reference, fluid) {
            return Err(Error::InvalidInput("interface topology changed"));
        }
        if residual.len() != model.nodes_m().len()
            || residual.iter().flatten().any(|v| !v.is_finite())
        {
            return Err(Error::InvalidInput("P2 reaction residual"));
        }
        let mut fixed = vec![false; model.nodes_m().len()];
        for &i in model.boundary_nodes() {
            fixed[i] = true;
        }
        let mut vertex_forces = vec![[0.; 3]; self.fluid_vertices.len()];
        let mut selected = BTreeMap::<usize, [f64; 3]>::new();
        for (i, &vertex) in self.fluid_vertices.iter().enumerate() {
            if !fixed[vertex] {
                return Err(Error::InvalidInput("unconstrained interface P2 node"));
            }
            let force = residual[vertex].map(|x| -x);
            vertex_forces[i] = force;
            selected.insert(vertex, force);
        }
        let mut edges = BTreeMap::<usize, (usize, usize)>::new();
        for (j, mapping) in self.faces.iter().enumerate() {
            if j % 4096 == 0 {
                check_cancel(&cancelled)?;
            }
            if fluid.boundary_faces()[mapping.fluid_face].vertices()
                != self.fluid_reference.boundary_faces()[mapping.fluid_face].vertices()
            {
                return Err(Error::InvalidInput("interface face orientation changed"));
            }
            let nodes = model.boundary_face_velocity_nodes(mapping.fluid_face)?;
            for (node, (a, b)) in nodes[3..].iter().zip([(0, 1), (0, 2), (1, 2)]) {
                if !fixed[*node] {
                    return Err(Error::InvalidInput("unconstrained interface P2 node"));
                }
                let pair = (nodes[a].min(nodes[b]), nodes[a].max(nodes[b]));
                if edges
                    .insert(*node, pair)
                    .is_some_and(|previous| previous != pair)
                {
                    return Err(Error::Numerical("inconsistent interface P2 edge"));
                }
            }
        }
        for (&node, &(a, b)) in &edges {
            let force = residual[node].map(|x| -x);
            selected.insert(node, force);
            let ia = self
                .fluid_vertices
                .binary_search(&a)
                .map_err(|_| Error::InvalidInput("interface edge vertex"))?;
            let ib = self
                .fluid_vertices
                .binary_search(&b)
                .map_err(|_| Error::InvalidInput("interface edge vertex"))?;
            for (k, &component) in force.iter().enumerate() {
                vertex_forces[ia][k] += component / 2.;
                vertex_forces[ib][k] += component / 2.;
            }
        }
        let structural_force_n = self.distribute_vertex_forces(&vertex_forces)?;
        let (fluid_nodes, fluid_on_structure_n) = selected.into_iter().unzip();
        check_cancel(&cancelled)?;
        Ok(P2Reactions {
            fluid_nodes,
            fluid_on_structure_n,
            structural_force_n,
        })
    }

    /// Overlay the mapped solid increment on explicitly supplied fluid motion.
    /// Other entries, including port vertices, retain the caller's values.
    pub fn boundary_increment(
        &self,
        old_solid_m: &[[f64; 3]],
        new_solid_m: &[[f64; 3]],
        other_fluid_increment_m: &[[f64; 3]],
    ) -> Result<Vec<[f64; 3]>> {
        if other_fluid_increment_m.len() != self.fluid_reference.vertices_m().len()
            || other_fluid_increment_m
                .iter()
                .flatten()
                .any(|v| !v.is_finite())
        {
            return Err(Error::InvalidInput("fluid boundary increment"));
        }
        let old = self.interpolate(old_solid_m)?;
        let new = self.interpolate(new_solid_m)?;
        let mut result = other_fluid_increment_m.to_vec();
        for (j, &v) in self.fluid_vertices.iter().enumerate() {
            for k in 0..3 {
                result[v][k] = new[j][k] - old[j][k];
                if !result[v][k].is_finite() {
                    return Err(Error::Numerical("interface motion overflow"));
                }
            }
        }
        Ok(result)
    }

    /// Rebuild the quadrature load operator for current meshes with unchanged
    /// topology. Current interface gap and normal opposition are rechecked.
    pub fn traction_transfer<'b>(
        &self,
        fluid: &'b TetrahedralMesh,
        structural: &'b TetrahedralMesh,
        cancelled: impl Fn() -> bool,
    ) -> Result<FluidTractionTransfer<'b>> {
        check_cancel(&cancelled)?;
        if !same_topology(self.fluid_reference, fluid)
            || !same_topology(self.structural_reference, structural)
        {
            return Err(Error::InvalidInput("interface topology changed"));
        }
        for (i, m) in self.faces.iter().enumerate() {
            if i % 4096 == 0 {
                check_cancel(&cancelled)?;
            }
            if fluid.boundary_faces()[m.fluid_face].vertices()
                != self.fluid_reference.boundary_faces()[m.fluid_face].vertices()
                || structural.boundary_faces()[m.structural_face].vertices()
                    != self.structural_reference.boundary_faces()[m.structural_face].vertices()
            {
                return Err(Error::InvalidInput("interface face orientation changed"));
            }
        }
        let solid_positions: Vec<_> = structural
            .vertices_m()
            .iter()
            .map(|p| [p.x, p.y, p.z])
            .collect();
        let fluid_positions: Vec<_> = self
            .fluid_vertices
            .iter()
            .map(|&i| {
                let p = fluid.vertices_m()[i];
                [p.x, p.y, p.z]
            })
            .collect();
        SurfaceTransfer::new(
            &solid_positions,
            &fluid_positions,
            &self.rows,
            self.tolerance_m,
        )?;
        let indices: Vec<_> = self.faces.iter().map(|m| m.fluid_face).collect();
        let samples = fluid_samples(fluid, &indices, &cancelled)?;
        let mut structural_samples = Vec::with_capacity(samples.len());
        for (i, sample) in samples.iter().enumerate() {
            if i % 4096 == 0 {
                check_cancel(&cancelled)?;
            }
            let face = &self.faces[i / 3];
            let mut barycentric = [0.; 3];
            for (weight, row) in sample
                .barycentric
                .iter()
                .zip(face.structural_weights_at_fluid_vertices)
            {
                for k in 0..3 {
                    barycentric[k] += weight * row[k];
                }
            }
            structural_samples.push(StructuralSample {
                face: face.structural_face,
                barycentric,
            });
        }
        FluidTractionTransfer::new(
            fluid,
            structural,
            &indices,
            &structural_samples,
            self.tolerance_m,
            self.minimum_opposition_cos,
            cancelled,
        )
    }
}
