//! Synthetic static compressible-pressure/elastic-slab feedback benchmark.
//!
//! This restricted reference-geometry case does not solve fluid momentum,
//! fluid inertia, moving-wall flow, dynamic FSI, or cardiac physiology.
pub mod closed_reservoir;
pub mod dynamics;
pub mod inertial;
pub mod network_cavity;
use crate::surface_overlap::{OverlapOptions, build};
use hemo_core::uom::si::{
    dynamic_viscosity::pascal_second, pressure::pascal, velocity::meter_per_second,
};
use hemo_core::{DynamicViscosity, Error, Pressure, Result, Velocity, blood::ViscosityModel};
use hemo_fields::{
    VolumeFields,
    conservative_flux::FluxTopology,
    moving_flux::{LedgerOptions, MovingFluxLedger},
};
use hemo_geom::{
    Point3,
    moving_volume::{MotionOptions, trial},
    volume::TetrahedralMesh,
};
use hemo_mechanics::{Constraint, Material, Options as ElasticOptions, solve};

const PRESSURE_TOLERANCE_PA: f64 = 1e-8;
const INTERFACE_TOLERANCE_M: f64 = 1e-11;
const VOLUME_TOLERANCE_M3: f64 = 1e-12;
const WORK_TOLERANCE_J: f64 = 1e-10;

#[derive(Debug, Clone, Copy)]
pub struct Config {
    pub young_modulus_pa: f64,
    pub poisson_ratio: f64,
    pub reference_pressure_pa: f64,
    /// Bulk modulus at unit reference volume; the tangent modulus varies as 1/V.
    pub reference_fluid_bulk_modulus_pa: f64,
    pub pressure_relaxation: f64,
    pub maximum_iterations: usize,
}
impl Default for Config {
    fn default() -> Self {
        Self {
            young_modulus_pa: 1e6,
            poisson_ratio: 0.3,
            reference_pressure_pa: 100.,
            reference_fluid_bulk_modulus_pa: 1e6,
            pressure_relaxation: 0.5,
            maximum_iterations: 200,
        }
    }
}

#[derive(Debug)]
pub struct Failure {
    pub cause: Error,
    pub completed_iterations: usize,
    pub last_pressure_residual_pa: Option<f64>,
}

#[derive(Debug)]
pub struct Solution {
    pub pressure_pa: f64,
    pub target_pressure_pa: f64,
    pub pressure_residual_pa: f64,
    pub fluid_volume_m3: f64,
    pub solid_displacement_m: Vec<[f64; 3]>,
    pub iterations: usize,
    pub maximum_interface_displacement_error_m: f64,
    pub maximum_cell_geometric_residual_m3: f64,
    pub fluid_interface_work_j: f64,
    pub structural_load_work_j: f64,
    pub elastic_strain_energy_j: f64,
    pub pressure_volume_work_j: f64,
}

#[derive(Debug)]
pub struct CavityCase {
    fluid: TetrahedralMesh,
    solid: TetrahedralMesh,
    fluid_wall: Vec<usize>,
    solid_wall: Vec<usize>,
    fluid_to_solid: Vec<Option<usize>>,
    constraints: Vec<Constraint>,
}

fn cube(offset: f64) -> Result<TetrahedralMesh> {
    let idx = |x: usize, y: usize, z: usize| -> u32 { (z * 4 + y * 2 + x) as u32 };
    let mut p = Vec::new();
    for z in 0..=1 {
        for y in 0..=1 {
            for x in 0..=1 {
                p.push(Point3::new(offset + x as f64, y as f64, z as f64));
            }
        }
    }
    let mut cells = Vec::new();
    for order in [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ] {
        let mut q = [0, 0, 0];
        let a = idx(q[0], q[1], q[2]);
        q[order[0]] += 1;
        let b = idx(q[0], q[1], q[2]);
        q[order[1]] += 1;
        let c = idx(q[0], q[1], q[2]);
        q[order[2]] += 1;
        let d = idx(q[0], q[1], q[2]);
        cells.push([a, b, c, d]);
    }
    TetrahedralMesh::new(p, cells, Default::default(), || false)
}
fn wall(mesh: &TetrahedralMesh, x: f64) -> Vec<usize> {
    mesh.boundary_faces()
        .iter()
        .enumerate()
        .filter(|(_, f)| {
            f.vertices()
                .iter()
                .all(|id| mesh.vertices_m()[*id as usize].x == x)
        })
        .map(|(i, _)| i)
        .collect()
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}

impl CavityCase {
    pub fn new() -> Result<Self> {
        let fluid = cube(0.)?;
        let solid = cube(1.)?;
        let fluid_wall = wall(&fluid, 1.);
        let solid_wall = wall(&solid, 1.);
        if fluid_wall.len() != 2 || solid_wall.len() != 2 {
            return Err(Error::Numerical("cavity interface topology"));
        }
        let mut fluid_to_solid = Vec::with_capacity(fluid.vertices_m().len());
        for p in fluid.vertices_m() {
            if p.x == 1. {
                let id = solid
                    .vertices_m()
                    .iter()
                    .position(|q| q.x == 1. && q.y == p.y && q.z == p.z)
                    .ok_or(Error::Numerical("cavity interface vertex identity"))?;
                fluid_to_solid.push(Some(id));
            } else {
                fluid_to_solid.push(None);
            }
        }
        let mut constraints = Vec::new();
        for (vertex, p) in solid.vertices_m().iter().enumerate() {
            for axis in [1, 2] {
                constraints.push(Constraint {
                    vertex,
                    axis,
                    displacement_m: 0.,
                });
            }
            if p.x == 2. {
                constraints.push(Constraint {
                    vertex,
                    axis: 0,
                    displacement_m: 0.,
                });
            }
        }
        Ok(Self {
            fluid,
            solid,
            fluid_wall,
            solid_wall,
            fluid_to_solid,
            constraints,
        })
    }
    pub fn fluid_mesh(&self) -> &TetrahedralMesh {
        &self.fluid
    }
    pub fn solid_mesh(&self) -> &TetrahedralMesh {
        &self.solid
    }

    /// Solve from the specified pressure reference without mutating this case.
    /// Iterations are algebraic, not physical time. Only accepted results are returned.
    pub fn solve(
        &self,
        config: Config,
        cancelled: impl Fn() -> bool,
    ) -> std::result::Result<Solution, Failure> {
        let mut completed = 0usize;
        let mut last = None;
        let mut run = || -> Result<Solution> {
            if !config.young_modulus_pa.is_finite()
                || config.young_modulus_pa <= 0.
                || !config.poisson_ratio.is_finite()
                || config.poisson_ratio <= -1.
                || config.poisson_ratio > 0.49
                || !config.reference_pressure_pa.is_finite()
                || config.reference_pressure_pa < 0.
                || !config.reference_fluid_bulk_modulus_pa.is_finite()
                || config.reference_fluid_bulk_modulus_pa < 0.
                || !config.pressure_relaxation.is_finite()
                || config.pressure_relaxation <= 0.
                || config.pressure_relaxation > 1.
                || config.maximum_iterations == 0
                || config.maximum_iterations > 512
            {
                return Err(Error::InvalidInput("elastic cavity configuration"));
            }
            let overlap = build(
                &self.fluid,
                &self.solid,
                &self.fluid_wall,
                &self.solid_wall,
                OverlapOptions {
                    distance_tolerance_m: 1e-12,
                    relative_area_tolerance: 1e-10,
                    maximum_pair_checks: 100,
                },
                &cancelled,
            )?;
            let topology = FluxTopology::new(&self.fluid, Default::default(), &cancelled)?;
            let velocity =
                vec![[Velocity::new::<meter_per_second>(0.); 3]; self.fluid.vertices_m().len()];
            let material = Material {
                young_modulus_pa: config.young_modulus_pa,
                poisson_ratio: config.poisson_ratio,
            };
            let mut p = config.reference_pressure_pa;
            for iteration in 1..=config.maximum_iterations {
                if cancelled() {
                    return Err(Error::Cancelled);
                }
                let pressure = vec![Pressure::new::<pascal>(p); self.fluid.vertices_m().len()];
                let fields = VolumeFields::evaluate(
                    &self.fluid,
                    &velocity,
                    Some(&pressure),
                    ViscosityModel::Newtonian {
                        viscosity: DynamicViscosity::new::<pascal_second>(0.004),
                    },
                    Default::default(),
                    &cancelled,
                )?;
                let forces = overlap.transfer.forces(&fields, &cancelled)?;
                let solid = solve(
                    &self.solid,
                    material,
                    &forces.structural_force_n,
                    &[],
                    &self.constraints,
                    ElasticOptions::default(),
                    &cancelled,
                )?;
                let displacement: Vec<_> = self
                    .fluid_to_solid
                    .iter()
                    .map(|index| index.map_or([0.; 3], |i| solid.displacement_m[i]))
                    .collect();
                let solid_sample = overlap.transfer.interpolate(&solid.displacement_m)?;
                let mut interface_error: f64 = 0.;
                for (sample, target) in overlap.transfer.samples().iter().zip(&solid_sample) {
                    let ids = self.fluid.boundary_faces()[sample.face].vertices();
                    let fluid_u: [f64; 3] = std::array::from_fn(|axis| {
                        (0..3)
                            .map(|j| sample.barycentric[j] * displacement[ids[j] as usize][axis])
                            .sum()
                    });
                    for axis in 0..3 {
                        interface_error = interface_error.max((fluid_u[axis] - target[axis]).abs());
                    }
                }
                if !interface_error.is_finite() || interface_error > INTERFACE_TOLERANCE_M {
                    return Err(Error::Numerical("cavity interface displacement mismatch"));
                }
                // Unit duration is a geometric parameter only, not a physical timestep.
                let motion = trial(
                    &self.fluid,
                    &displacement,
                    1.,
                    MotionOptions::default(),
                    &cancelled,
                )?;
                let ledger = MovingFluxLedger::build(
                    &topology,
                    &motion,
                    LedgerOptions::default(),
                    &cancelled,
                )?;
                let cell_error = ledger
                    .cells()
                    .iter()
                    .map(|c| c.residual_m3.abs())
                    .fold(0f64, f64::max);
                let volume_change = motion.endpoint_volume_m3 - motion.initial_volume_m3;
                let side_sweep: f64 = motion
                    .faces
                    .iter()
                    .filter(|face| !self.fluid_wall.contains(&face.boundary_face))
                    .map(|f| f.swept_volume_m3.abs())
                    .sum();
                if cell_error > VOLUME_TOLERANCE_M3 || side_sweep > VOLUME_TOLERANCE_M3 {
                    return Err(Error::Numerical("cavity geometric volume consistency"));
                }
                let target = config.reference_pressure_pa
                    - config.reference_fluid_bulk_modulus_pa * volume_change
                        / motion.endpoint_volume_m3;
                if !target.is_finite() || target < 0. {
                    return Err(Error::Numerical("cavity pressure law range"));
                }
                let residual = (target - p).abs();
                let fluid_work: f64 = forces
                    .sample_force_n
                    .iter()
                    .zip(&solid_sample)
                    .map(|(f, u)| dot(*f, *u))
                    .sum();
                let solid_work: f64 = forces
                    .structural_force_n
                    .iter()
                    .zip(&solid.displacement_m)
                    .map(|(f, u)| dot(*f, *u))
                    .sum();
                let pressure_work = p * volume_change;
                if [
                    residual,
                    fluid_work,
                    solid_work,
                    pressure_work,
                    solid.strain_energy_j,
                ]
                .iter()
                .any(|x| !x.is_finite())
                    || (fluid_work - solid_work).abs() > WORK_TOLERANCE_J
                    || (solid_work - 2. * solid.strain_energy_j).abs() > WORK_TOLERANCE_J
                    || (fluid_work - pressure_work).abs() > WORK_TOLERANCE_J
                {
                    return Err(Error::Numerical("cavity static work identity"));
                }
                completed = iteration;
                last = Some(residual);
                if residual <= PRESSURE_TOLERANCE_PA {
                    if cancelled() {
                        return Err(Error::Cancelled);
                    }
                    return Ok(Solution {
                        pressure_pa: p,
                        target_pressure_pa: target,
                        pressure_residual_pa: residual,
                        fluid_volume_m3: motion.endpoint_volume_m3,
                        solid_displacement_m: solid.displacement_m,
                        iterations: iteration,
                        maximum_interface_displacement_error_m: interface_error,
                        maximum_cell_geometric_residual_m3: cell_error,
                        fluid_interface_work_j: fluid_work,
                        structural_load_work_j: solid_work,
                        elastic_strain_energy_j: solid.strain_energy_j,
                        pressure_volume_work_j: pressure_work,
                    });
                }
                p += config.pressure_relaxation * (target - p);
                if !p.is_finite() || p < 0. {
                    return Err(Error::Numerical("cavity pressure iteration range"));
                }
            }
            Err(Error::ResourceLimit("cavity pressure iteration limit"))
        };
        run().map_err(|cause| Failure {
            cause,
            completed_iterations: completed,
            last_pressure_residual_pa: last,
        })
    }
}
