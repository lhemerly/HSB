//! Fixed-reference transfer of evaluated P1 fluid stress to an admitted solid.
//!
//! This is a static interface component, not a moving-wall flow or FSI solver.
use std::collections::HashSet;
use std::ptr;

use hemo_core::uom::si::{dynamic_viscosity::pascal_second, pressure::pascal};
use hemo_core::{DynamicViscosity, Error, Pressure, Result, metrics};
use hemo_fields::VolumeFields;
use hemo_geom::volume::TetrahedralMesh;

use crate::surface_transfer::{SurfacePoint, SurfaceTransfer};

const MAX_SAMPLES: usize = 1_000_000;
const QUADRATURE: [[f64; 3]; 3] = [
    [2. / 3., 1. / 6., 1. / 6.],
    [1. / 6., 2. / 3., 1. / 6.],
    [1. / 6., 1. / 6., 2. / 3.],
];

/// A quadrature sample, ordered by supplied fluid face and then by the three
/// fixed barycentric rows. `area_weight_m2` is the integration weight.
#[derive(Debug, Clone, Copy)]
pub struct FluidSample {
    pub face: usize,
    pub position_m: [f64; 3],
    pub barycentric: [f64; 3],
    pub area_weight_m2: f64,
}

/// Structural boundary face index and interpolation weights, in the exact
/// vertex order returned by that face's `vertices()` method.
#[derive(Debug, Clone, Copy)]
pub struct StructuralSample {
    pub face: usize,
    pub barycentric: [f64; 3],
}

fn check_cancel(cancelled: &impl Fn() -> bool) -> Result<()> {
    if cancelled() {
        Err(Error::Cancelled)
    } else {
        Ok(())
    }
}

/// Return fixed physical quadrature positions for explicitly selected faces.
/// No assumption is made that the selection covers the whole interface.
pub fn fluid_samples(
    mesh: &TetrahedralMesh,
    fluid_faces: &[usize],
    cancelled: impl Fn() -> bool,
) -> Result<Vec<FluidSample>> {
    check_cancel(&cancelled)?;
    let count = fluid_faces
        .len()
        .checked_mul(3)
        .ok_or(Error::ResourceLimit("fluid surface samples"))?;
    if count > MAX_SAMPLES {
        return Err(Error::ResourceLimit("fluid surface samples"));
    }
    if fluid_faces.is_empty() {
        return Err(Error::InvalidInput("empty fluid surface"));
    }
    let mut seen = HashSet::with_capacity(fluid_faces.len());
    let mut samples = Vec::with_capacity(count);
    for (j, &index) in fluid_faces.iter().enumerate() {
        if j % 4096 == 0 {
            check_cancel(&cancelled)?;
        }
        let face = mesh
            .boundary_faces()
            .get(index)
            .ok_or(Error::InvalidInput("invalid fluid face"))?;
        if !seen.insert(index) {
            return Err(Error::InvalidInput("duplicate fluid face"));
        }
        let nodes = face.vertices().map(|i| mesh.vertices_m()[i as usize]);
        for barycentric in QUADRATURE {
            let mut position_m = [0.; 3];
            for (node, weight) in nodes.iter().zip(barycentric) {
                for i in 0..3 {
                    position_m[i] += weight * node[i];
                }
            }
            if position_m.iter().any(|v| !v.is_finite()) {
                return Err(Error::Numerical("fluid sample geometry overflow"));
            }
            samples.push(FluidSample {
                face: index,
                position_m,
                barycentric,
                area_weight_m2: face.area_m2() / 3.,
            });
        }
    }
    check_cancel(&cancelled)?;
    Ok(samples)
}

/// A mapping tied by borrow to the exact fluid and structural reference meshes.
#[derive(Debug)]
pub struct FluidTractionTransfer<'a> {
    fluid_mesh: &'a TetrahedralMesh,
    structural_mesh: &'a TetrahedralMesh,
    samples: Vec<FluidSample>,
    transfer: SurfaceTransfer,
}

/// Integrated fluid-on-structure point and nodal forces, in newtons.
#[derive(Debug)]
pub struct InterfaceForces {
    pub sample_force_n: Vec<[f64; 3]>,
    pub structural_force_n: Vec<[f64; 3]>,
}

impl<'a> FluidTractionTransfer<'a> {
    /// `minimum_opposition_cos` is in (0,1]; for each sample the normals must
    /// satisfy `-n_fluid . n_structure >= minimum_opposition_cos`.
    pub fn new(
        fluid_mesh: &'a TetrahedralMesh,
        structural_mesh: &'a TetrahedralMesh,
        fluid_faces: &[usize],
        structural_samples: &[StructuralSample],
        tolerance_m: f64,
        minimum_opposition_cos: f64,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        if !minimum_opposition_cos.is_finite()
            || minimum_opposition_cos <= 0.
            || minimum_opposition_cos > 1.
        {
            return Err(Error::InvalidInput("surface normal opposition"));
        }
        if structural_mesh.vertices_m().len() > MAX_SAMPLES {
            return Err(Error::ResourceLimit("structural surface vertices"));
        }
        let samples = fluid_samples(fluid_mesh, fluid_faces, &cancelled)?;
        Self::from_samples(
            fluid_mesh,
            structural_mesh,
            samples,
            structural_samples,
            tolerance_m,
            minimum_opposition_cos,
            cancelled,
        )
    }

    pub(crate) fn from_samples(
        fluid_mesh: &'a TetrahedralMesh,
        structural_mesh: &'a TetrahedralMesh,
        samples: Vec<FluidSample>,
        structural_samples: &[StructuralSample],
        tolerance_m: f64,
        minimum_opposition_cos: f64,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        if !minimum_opposition_cos.is_finite()
            || minimum_opposition_cos <= 0.
            || minimum_opposition_cos > 1.
        {
            return Err(Error::InvalidInput("surface normal opposition"));
        }
        if structural_mesh.vertices_m().len() > MAX_SAMPLES || samples.len() > MAX_SAMPLES {
            return Err(Error::ResourceLimit("surface samples or vertices"));
        }
        if samples.is_empty() {
            return Err(Error::InvalidInput("empty fluid surface"));
        }
        if samples.len() != structural_samples.len() {
            return Err(Error::InvalidInput("structural sample count"));
        }
        let mut rows = Vec::with_capacity(samples.len());
        for (i, (sample, mapped)) in samples.iter().zip(structural_samples).enumerate() {
            if i % 4096 == 0 {
                check_cancel(&cancelled)?;
            }
            let solid = structural_mesh
                .boundary_faces()
                .get(mapped.face)
                .ok_or(Error::InvalidInput("invalid structural face"))?;
            let fluid = *fluid_mesh
                .boundary_faces()
                .get(sample.face)
                .ok_or(Error::InvalidInput("invalid fluid face"))?;
            if !sample.area_weight_m2.is_finite()
                || sample.area_weight_m2 <= 0.
                || sample
                    .barycentric
                    .iter()
                    .any(|x| !x.is_finite() || *x < 0. || *x > 1.)
                || (sample.barycentric.iter().sum::<f64>() - 1.).abs() > 1e-12
            {
                return Err(Error::InvalidInput("fluid quadrature sample"));
            }
            let points = fluid
                .vertices()
                .map(|j| fluid_mesh.vertices_m()[j as usize]);
            for axis in 0..3 {
                let reconstructed: f64 = points
                    .iter()
                    .zip(sample.barycentric)
                    .map(|(p, w)| p[axis] * w)
                    .sum();
                if !reconstructed.is_finite()
                    || !sample.position_m[axis].is_finite()
                    || (reconstructed - sample.position_m[axis]).abs() > tolerance_m
                {
                    return Err(Error::InvalidInput("fluid quadrature position"));
                }
            }
            let opposition: f64 = fluid
                .outward_normal()
                .iter()
                .zip(solid.outward_normal())
                .map(|(a, b)| -a * b)
                .sum();
            if !opposition.is_finite() || opposition < minimum_opposition_cos {
                return Err(Error::InvalidInput("incompatible interface normals"));
            }
            rows.push(SurfacePoint {
                structural_vertices: solid.vertices().map(|i| i as usize),
                weights: mapped.barycentric,
            });
        }
        let solid_positions: Vec<[f64; 3]> = structural_mesh
            .vertices_m()
            .iter()
            .map(|p| [p[0], p[1], p[2]])
            .collect();
        let sample_positions: Vec<[f64; 3]> = samples.iter().map(|p| p.position_m).collect();
        let transfer =
            SurfaceTransfer::new(&solid_positions, &sample_positions, &rows, tolerance_m)?;
        check_cancel(&cancelled)?;
        Ok(Self {
            fluid_mesh,
            structural_mesh,
            samples,
            transfer,
        })
    }

    pub fn fluid_mesh(&self) -> &'a TetrahedralMesh {
        self.fluid_mesh
    }
    pub fn structural_mesh(&self) -> &'a TetrahedralMesh {
        self.structural_mesh
    }
    pub fn samples(&self) -> &[FluidSample] {
        &self.samples
    }
    pub fn maximum_reference_gap_m(&self) -> f64 {
        self.transfer.maximum_reference_gap_m()
    }

    /// Map structural displacements (m) or velocities (m/s) to quadrature points.
    pub fn interpolate(&self, structural: &[[f64; 3]]) -> Result<Vec<[f64; 3]>> {
        self.transfer.interpolate(structural)
    }

    /// Integrate `-sigma*n_fluid` into sample forces and transfer using `Hᵀ`.
    /// Pressure values must have a structural-model-compatible reference.
    pub fn forces(
        &self,
        fields: &VolumeFields<'_>,
        cancelled: impl Fn() -> bool,
    ) -> Result<InterfaceForces> {
        check_cancel(&cancelled)?;
        if !ptr::eq(self.fluid_mesh, fields.mesh()) {
            return Err(Error::InvalidInput("fluid field mesh identity"));
        }
        let mut sample_force_n = Vec::with_capacity(self.samples.len());
        for (i, sample) in self.samples.iter().enumerate() {
            if i % 4096 == 0 {
                check_cancel(&cancelled)?;
            }
            let face = self.fluid_mesh.boundary_faces()[sample.face];
            let pressure = fields.boundary()[sample.face]
                .vertex_pressure_pa
                .ok_or(Error::InvalidInput("fluid pressure required"))?;
            let p: f64 = pressure
                .iter()
                .zip(sample.barycentric)
                .map(|(p, w)| p * w)
                .sum();
            let cell = fields.cells()[face.cell() as usize];
            let stress = metrics::cauchy_stress(
                Pressure::new::<pascal>(p),
                DynamicViscosity::new::<pascal_second>(cell.viscosity_pa_s),
                cell.velocity_gradient_per_second,
            )?;
            let n = face.outward_normal();
            let force = stress.map(|row| {
                -(row[0] * n[0] + row[1] * n[1] + row[2] * n[2]) * sample.area_weight_m2
            });
            if force.iter().any(|v| !v.is_finite()) {
                return Err(Error::Numerical("fluid surface force overflow"));
            }
            sample_force_n.push(force);
        }
        let structural_force_n = self.transfer.distribute_forces(&sample_force_n)?;
        check_cancel(&cancelled)?;
        Ok(InterfaceForces {
            sample_force_n,
            structural_force_n,
        })
    }

    /// Transfer the P2 solver's natural fluid-on-structure traction, using the
    /// model's selected vector-Laplacian or symmetric-gradient viscous form.
    /// The meshes and mapping describe the current configuration; rebuilding
    /// them is the caller's responsibility.
    /// This pointwise stress integral is not the discrete Dirichlet reaction.
    #[cfg(feature = "p2-surface-traction")]
    pub fn forces_p2(
        &self,
        state: &hemo_solver_3d::tetra_p2::State<'_, '_>,
        cancelled: impl Fn() -> bool,
    ) -> Result<InterfaceForces> {
        check_cancel(&cancelled)?;
        if !ptr::eq(self.fluid_mesh, state.model().mesh()) {
            return Err(Error::InvalidInput("fluid field mesh identity"));
        }
        let mu = state.model().dynamic_viscosity_pa_s();
        let mut sample_force_n = Vec::with_capacity(self.samples.len());
        for (i, sample) in self.samples.iter().enumerate() {
            if i % 4096 == 0 {
                check_cancel(&cancelled)?;
            }
            let face = self.fluid_mesh.boundary_faces()[sample.face];
            let cell = face.cell() as usize;
            let vertices = self.fluid_mesh.cells()[cell];
            let mut lambda = [0.; 4];
            for (vertex, weight) in face.vertices().iter().zip(sample.barycentric) {
                let local = vertices
                    .iter()
                    .position(|v| v == vertex)
                    .ok_or(Error::InvalidInput("fluid face cell"))?;
                lambda[local] = weight;
            }
            let (gradient, pressure) = state.gradient_and_pressure_at_barycentric(cell, lambda)?;
            let normal = face.outward_normal();
            let mut force = [0.; 3];
            for component in 0..3 {
                let mut viscous: f64 = gradient[component]
                    .iter()
                    .zip(normal)
                    .map(|(g, n)| g * n)
                    .sum();
                if state.model().options().viscous_form
                    == hemo_solver_3d::tetra_p2::ViscousForm::SymmetricGradient
                {
                    viscous += (0..3)
                        .map(|axis| gradient[axis][component] * normal[axis])
                        .sum::<f64>();
                }
                force[component] =
                    (pressure * normal[component] - mu * viscous) * sample.area_weight_m2;
            }
            if force.iter().any(|v| !v.is_finite()) {
                return Err(Error::Numerical("fluid surface force overflow"));
            }
            sample_force_n.push(force);
        }
        let structural_force_n = self.transfer.distribute_forces(&sample_force_n)?;
        check_cancel(&cancelled)?;
        Ok(InterfaceForces {
            sample_force_n,
            structural_force_n,
        })
    }
}
