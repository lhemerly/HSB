//! Experimental partitioned P2 ALE flow and dynamic structure.
//!
//! A step evaluates every candidate from the same old states. Fluid boundary
//! follows a quadratic path whose initial velocity and endpoint displacement
//! determine its endpoint velocity. Interface force uses the discrete
//! momentum reaction, with selected shared nodes owned by the interface.
//! Exact temporal energy conservation is not claimed. Failed steps leave
//! both old states untouched.
mod multisecant;

use std::ptr;

use hemo_core::{Error, Result};
use hemo_geom::{
    Point3,
    volume::{TetrahedralMesh, VolumeLimits},
};
use hemo_mechanics::dynamics::{self, Acceptance};
use hemo_mechanics::hyperelastic::dynamics as finite_dynamics;
use hemo_solver_3d::{
    tetra_ale::{Kinematics, Limits as AleLimits},
    tetra_harmonic,
    tetra_p2::{self, Inputs as FluidInputs, Mode, Model},
};

use crate::{
    surface_motion::{P2Reactions, SurfaceMotion},
    surface_overlap::{
        CoplanarMortar, ObjectiveMidpointForceLimits, ObjectiveMidpointOptions,
        ObjectiveMidpointStep, ObjectiveMortar, ObjectiveStep, ObjectiveStepOptions,
    },
};

// Internal abstraction lets both solid models use the same FSI iteration,
// geometry, load, work, and acceptance checks. Public legacy checkpoint and
// circulation types remain bound to the original small-strain state; separate
// matching-interface circulation APIs accept the finite-strain state.
/// Structural trial diagnostics before the energy-acceptance decision.
/// This observation does not expose or commit the candidate state.
#[derive(Debug, Clone, Copy)]
pub struct SolidTrialObservation {
    pub iteration: usize,
    pub energy_residual_j: f64,
    pub initial_kinetic_energy_j: f64,
    pub final_kinetic_energy_j: f64,
    pub initial_strain_energy_j: f64,
    pub final_strain_energy_j: f64,
    pub external_work_j: f64,
    /// Work supplied by prescribed active stress, when an active solid is used.
    pub active_work_j: Option<f64>,
    pub free_residual_norm_n: f64,
}
type SolidTrialObserver<'o> = dyn FnMut(SolidTrialObservation) -> Result<()> + 'o;

trait CoupledSolid: Clone {
    fn mesh(&self) -> &TetrahedralMesh;
    fn maximum_step_cell_applications(&self) -> usize;
    fn time_s(&self) -> f64;
    fn displacement_m(&self) -> &[[f64; 3]];
    fn velocity_m_s(&self) -> &[[f64; 3]];
    fn force_n(&self) -> &[[f64; 3]];
    fn kinetic_energy_j(&self) -> f64;
    fn strain_energy_j(&self) -> f64;
    fn active_work_j(&self) -> Option<f64> {
        None
    }
    fn advance(
        &self,
        dt: f64,
        force: &[[f64; 3]],
        acceptance: Acceptance,
        iteration: usize,
        observe: &mut SolidTrialObserver<'_>,
        cancelled: &dyn Fn() -> bool,
    ) -> Result<(Self, f64)>;
}

impl CoupledSolid for dynamics::State<'_, '_> {
    fn mesh(&self) -> &TetrahedralMesh {
        self.body().mesh()
    }
    fn maximum_step_cell_applications(&self) -> usize {
        self.body().maximum_step_cell_applications()
    }
    fn time_s(&self) -> f64 {
        self.time_s()
    }
    fn displacement_m(&self) -> &[[f64; 3]] {
        self.displacement_m()
    }
    fn velocity_m_s(&self) -> &[[f64; 3]] {
        self.velocity_m_s()
    }
    fn force_n(&self) -> &[[f64; 3]] {
        self.force_n()
    }
    fn kinetic_energy_j(&self) -> f64 {
        self.kinetic_energy_j()
    }
    fn strain_energy_j(&self) -> f64 {
        self.strain_energy_j()
    }
    fn advance(
        &self,
        dt: f64,
        force: &[[f64; 3]],
        acceptance: Acceptance,
        iteration: usize,
        observe: &mut SolidTrialObserver<'_>,
        cancelled: &dyn Fn() -> bool,
    ) -> Result<(Self, f64)> {
        let trial = self.trial_step(dt, force, cancelled)?;
        let d = trial.diagnostics();
        let energy = d.energy_residual_j;
        observe(SolidTrialObservation {
            iteration,
            energy_residual_j: energy,
            initial_kinetic_energy_j: d.initial_kinetic_energy_j,
            final_kinetic_energy_j: d.final_kinetic_energy_j,
            initial_strain_energy_j: d.initial_strain_energy_j,
            final_strain_energy_j: d.final_strain_energy_j,
            external_work_j: d.external_work_j,
            active_work_j: None,
            free_residual_norm_n: d.free_residual_norm_n,
        })?;
        Ok((trial.commit(acceptance)?, energy))
    }
}

impl CoupledSolid for finite_dynamics::State<'_, '_> {
    fn mesh(&self) -> &TetrahedralMesh {
        self.body().mesh()
    }
    fn maximum_step_cell_applications(&self) -> usize {
        self.body().maximum_step_cell_applications()
    }
    fn time_s(&self) -> f64 {
        self.time_s()
    }
    fn displacement_m(&self) -> &[[f64; 3]] {
        self.displacement_m()
    }
    fn velocity_m_s(&self) -> &[[f64; 3]] {
        self.velocity_m_s()
    }
    fn force_n(&self) -> &[[f64; 3]] {
        self.force_n()
    }
    fn kinetic_energy_j(&self) -> f64 {
        self.kinetic_energy_j()
    }
    fn strain_energy_j(&self) -> f64 {
        self.strain_energy_j()
    }
    fn advance(
        &self,
        dt: f64,
        force: &[[f64; 3]],
        acceptance: Acceptance,
        iteration: usize,
        observe: &mut SolidTrialObserver<'_>,
        cancelled: &dyn Fn() -> bool,
    ) -> Result<(Self, f64)> {
        let trial = self.trial_step(dt, force, cancelled)?;
        let d = trial.diagnostics();
        let energy = d.energy_residual_j;
        observe(SolidTrialObservation {
            iteration,
            energy_residual_j: energy,
            initial_kinetic_energy_j: d.initial_kinetic_energy_j,
            final_kinetic_energy_j: d.final_kinetic_energy_j,
            initial_strain_energy_j: d.initial_strain_energy_j,
            final_strain_energy_j: d.final_strain_energy_j,
            external_work_j: d.external_work_j,
            active_work_j: None,
            free_residual_norm_n: d.free_residual_norm_n,
        })?;
        let acceptance = finite_dynamics::Acceptance {
            relative_energy_residual: acceptance.relative_energy_residual,
            absolute_energy_residual_j: acceptance.absolute_energy_residual_j,
        };
        Ok((trial.commit(acceptance)?, energy))
    }
}

#[derive(Clone)]
struct ActiveSolid<'body, 'mesh> {
    state: finite_dynamics::active::State<'body, 'mesh>,
    next_tension_pa: Vec<f64>,
    last_active_work_j: Option<f64>,
}
impl CoupledSolid for ActiveSolid<'_, '_> {
    fn mesh(&self) -> &TetrahedralMesh {
        self.state.body().mesh()
    }
    fn maximum_step_cell_applications(&self) -> usize {
        self.state.maximum_step_cell_applications()
    }
    fn time_s(&self) -> f64 {
        self.state.time_s()
    }
    fn displacement_m(&self) -> &[[f64; 3]] {
        self.state.displacement_m()
    }
    fn velocity_m_s(&self) -> &[[f64; 3]] {
        self.state.velocity_m_s()
    }
    fn force_n(&self) -> &[[f64; 3]] {
        self.state.force_n()
    }
    fn kinetic_energy_j(&self) -> f64 {
        self.state.kinetic_energy_j()
    }
    fn strain_energy_j(&self) -> f64 {
        self.state.passive_strain_energy_j()
    }
    fn active_work_j(&self) -> Option<f64> {
        self.last_active_work_j
    }
    fn advance(
        &self,
        dt: f64,
        force: &[[f64; 3]],
        acceptance: Acceptance,
        iteration: usize,
        observe: &mut SolidTrialObserver<'_>,
        cancelled: &dyn Fn() -> bool,
    ) -> Result<(Self, f64)> {
        let trial = self
            .state
            .trial_step(dt, force, &self.next_tension_pa, cancelled)?;
        let d = trial.diagnostics();
        let energy = d.energy_residual_j;
        let active_work = d.active_work_j;
        observe(SolidTrialObservation {
            iteration,
            energy_residual_j: energy,
            initial_kinetic_energy_j: d.initial_kinetic_energy_j,
            final_kinetic_energy_j: d.final_kinetic_energy_j,
            initial_strain_energy_j: d.initial_passive_strain_energy_j,
            final_strain_energy_j: d.final_passive_strain_energy_j,
            external_work_j: d.external_work_j,
            active_work_j: Some(active_work),
            free_residual_norm_n: d.free_residual_norm_n,
        })?;
        let acceptance = finite_dynamics::Acceptance {
            relative_energy_residual: acceptance.relative_energy_residual,
            absolute_energy_residual_j: acceptance.absolute_energy_residual_j,
        };
        Ok((
            Self {
                state: trial.commit(acceptance)?,
                next_tension_pa: self.next_tension_pa.clone(),
                last_active_work_j: Some(active_work),
            },
            energy,
        ))
    }
}

/// Additional limits for a mortar-backed standalone FSI trial. Geometry is
/// checked at the old, candidate and accepted configurations. The work limit
/// reserves a conservative per-call bound; overlap construction and vector
/// operations are outside it. Circulation provides separate mortar APIs.
#[derive(Debug, Clone, Copy)]
pub struct MortarFsiOptions {
    pub maximum_gap_m: f64,
    pub minimum_opposition_cos: f64,
    pub absolute_interface_power_tolerance_w: f64,
    pub relative_interface_power_tolerance: f64,
    pub maximum_total_mortar_work: u64,
}

#[derive(Debug, Clone, Copy)]
pub struct MortarTrialOptions {
    pub fsi: Options,
    pub mortar: MortarFsiOptions,
}

/// Worst-case mortar face/sample visits reserved for one FSI trial. This is
/// an admission bound, not measured work; overlap construction and vector
/// operations are outside it.
pub fn mortar_work_bound(interface: &CoplanarMortar<'_>, maximum_iterations: usize) -> Result<u64> {
    if !(1..=50).contains(&maximum_iterations) {
        return Err(Error::InvalidInput("FSI iteration limit"));
    }
    let calls = maximum_iterations
        .checked_mul(7)
        .and_then(|v| v.checked_add(4))
        .ok_or(Error::ResourceLimit("FSI mortar work"))?;
    u64::try_from(interface.options().maximum_work)
        .ok()
        .and_then(|v| {
            u64::try_from(calls)
                .ok()
                .and_then(|calls| v.checked_mul(calls))
        })
        .ok_or(Error::ResourceLimit("FSI mortar work"))
}

/// Conservative total mortar reservation for one objective FSI trial.
pub fn objective_mortar_work_bound(
    interface: &ObjectiveMortar<'_>,
    maximum_iterations: usize,
    maximum_step_work: usize,
) -> Result<u64> {
    if maximum_step_work < interface.newmark_work_bound()? {
        return Err(Error::ResourceLimit("objective step work"));
    }
    let base = mortar_work_bound(interface.base(), maximum_iterations)?;
    let step =
        u64::try_from(maximum_step_work).map_err(|_| Error::ResourceLimit("FSI mortar work"))?;
    let extra = step
        .checked_mul(maximum_iterations as u64)
        .and_then(|v| v.checked_add(interface.base().options().maximum_work as u64))
        .ok_or(Error::ResourceLimit("FSI mortar work"))?;
    base.checked_add(extra)
        .ok_or(Error::ResourceLimit("FSI mortar work"))
}

/// Reserve midpoint step construction, transpose, candidate-velocity checks,
/// and the existing mortar calls for a standalone FSI trial. Vector visits,
/// nested solver vector operations, and allocations are excluded.
pub fn objective_midpoint_mortar_work_bound(
    interface: &ObjectiveMortar<'_>,
    maximum_iterations: usize,
    step: ObjectiveMidpointOptions,
    force: ObjectiveMidpointForceLimits,
) -> Result<u64> {
    let base = mortar_work_bound(interface.base(), maximum_iterations)?;
    let extra = step
        .maximum_total_work
        .checked_add(force.maximum_total_work)
        .and_then(|v| v.checked_add(step.secant.maximum_total_work))
        .and_then(|v| v.checked_mul(maximum_iterations))
        .and_then(|v| u64::try_from(v).ok())
        .ok_or(Error::ResourceLimit("FSI mortar work"))?;
    base.checked_add(extra)
        .ok_or(Error::ResourceLimit("FSI mortar work"))
}

enum FsiInterface<'a, 'h, 'm> {
    Matching(&'a SurfaceMotion<'m>),
    Mortar(&'a CoplanarMortar<'m>, MortarFsiOptions),
    Objective(ObjectiveInterface<'a, 'h, 'm>),
    ObjectiveMidpoint(Box<ObjectiveMidpointInterface<'a, 'h, 'm>>),
}

struct ObjectiveInterface<'a, 'h, 'm> {
    mortar: &'a ObjectiveMortar<'m>,
    limits: MortarFsiOptions,
    step: ObjectiveStepOptions,
    previous: Option<&'h ObjectiveStep<'a, 'm>>,
    history_displacement_tolerance_m: f64,
    history_velocity_tolerance_m_s: f64,
    old_fluid_geometry_tolerance_m: f64,
}

struct ObjectiveMidpointInterface<'a, 'h, 'm> {
    mortar: &'a ObjectiveMortar<'m>,
    options: ObjectiveMidpointTrialOptions,
    previous: Option<&'h ObjectiveMidpointFsiHistory<'a, 'm>>,
}

impl FsiInterface<'_, '_, '_> {
    fn structural_reference(&self) -> &TetrahedralMesh {
        match self {
            Self::Matching(interface) => interface.structural_reference(),
            Self::Mortar(interface, _) => interface.overlap().transfer.structural_mesh(),
            Self::Objective(interface) => {
                interface.mortar.base().overlap().transfer.structural_mesh()
            }
            Self::ObjectiveMidpoint(interface) => {
                interface.mortar.base().overlap().transfer.structural_mesh()
            }
        }
    }

    fn fluid_vertices(&self) -> &[usize] {
        match self {
            Self::Matching(interface) => interface.fluid_vertices(),
            Self::Mortar(interface, _) => interface.fluid_vertices(),
            Self::Objective(interface) => interface.mortar.fluid_vertices(),
            Self::ObjectiveMidpoint(interface) => interface.mortar.fluid_vertices(),
        }
    }

    fn fluid_faces(&self) -> Vec<usize> {
        match self {
            Self::Matching(interface) => interface
                .faces()
                .iter()
                .map(|face| face.fluid_face)
                .collect(),
            Self::Mortar(interface, _) => interface.fluid_faces().collect(),
            Self::Objective(interface) => interface.mortar.base().fluid_faces().collect(),
            Self::ObjectiveMidpoint(interface) => interface.mortar.base().fluid_faces().collect(),
        }
    }

    fn admit_work(&self, iterations: usize) -> Result<()> {
        let pair = match self {
            Self::Matching(_) => None,
            Self::Mortar(interface, options) => Some((*interface, *options, None)),
            Self::Objective(interface) => Some((
                interface.mortar.base(),
                interface.limits,
                Some((interface.mortar, interface.step)),
            )),
            Self::ObjectiveMidpoint(interface) => {
                Some((interface.mortar.base(), interface.options.mortar, None))
            }
        };
        if let Some((interface, options, objective)) = pair {
            if !options.maximum_gap_m.is_finite()
                || options.maximum_gap_m < 0.
                || !options.minimum_opposition_cos.is_finite()
                || !(0. ..=1.).contains(&options.minimum_opposition_cos)
                || options.minimum_opposition_cos == 0.
                || !options.absolute_interface_power_tolerance_w.is_finite()
                || options.absolute_interface_power_tolerance_w < 0.
                || !options.relative_interface_power_tolerance.is_finite()
                || !(0. ..=0.1).contains(&options.relative_interface_power_tolerance)
                || (options.absolute_interface_power_tolerance_w == 0.
                    && options.relative_interface_power_tolerance == 0.)
                || options.maximum_total_mortar_work == 0
            {
                return Err(Error::InvalidInput("FSI mortar options"));
            }
            // Old geometry, reaction condensation/transfer and velocity use
            // four calls; each iteration can use seven more bounded calls.
            let mut bound = if let Some((mortar, step)) = objective {
                objective_mortar_work_bound(mortar, iterations, step.maximum_total_work)?
            } else {
                mortar_work_bound(interface, iterations)?
            };
            if let Self::ObjectiveMidpoint(config) = self {
                bound = objective_midpoint_mortar_work_bound(
                    config.mortar,
                    iterations,
                    config.options.step,
                    config.options.force,
                )?;
            }
            if bound > options.maximum_total_mortar_work {
                return Err(Error::ResourceLimit("FSI mortar work"));
            }
        }
        Ok(())
    }

    fn check_power(&self, fluid: f64, solid: f64) -> Result<()> {
        if let Self::Mortar(_, options) = self {
            check_mortar_power(*options, fluid, solid)?;
        } else if let Self::Objective(interface) = self {
            check_mortar_power(interface.limits, fluid, solid)?;
        } else if let Self::ObjectiveMidpoint(interface) = self {
            check_mortar_power(interface.options.mortar, fluid, solid)?;
        }
        Ok(())
    }

    fn check_geometry(
        &self,
        fluid: &TetrahedralMesh,
        solid: &TetrahedralMesh,
        cancelled: &impl Fn() -> bool,
    ) -> Result<()> {
        match self {
            Self::Matching(interface) => {
                interface.traction_transfer(fluid, solid, cancelled)?;
                Ok(())
            }
            Self::Mortar(interface, options) => interface
                .measure_configuration(fluid, solid, cancelled)?
                .admit(options.maximum_gap_m, options.minimum_opposition_cos),
            Self::Objective(interface) => interface
                .mortar
                .base()
                .measure_configuration(fluid, solid, cancelled)?
                .admit(
                    interface.limits.maximum_gap_m,
                    interface.limits.minimum_opposition_cos,
                ),
            Self::ObjectiveMidpoint(interface) => interface
                .mortar
                .base()
                .measure_configuration(fluid, solid, cancelled)?
                .admit(
                    interface.options.mortar.maximum_gap_m,
                    interface.options.mortar.minimum_opposition_cos,
                ),
        }
    }

    fn interpolate(
        &self,
        values: &[[f64; 3]],
        cancelled: &impl Fn() -> bool,
    ) -> Result<Vec<[f64; 3]>> {
        match self {
            Self::Matching(interface) => interface.interpolate(values),
            Self::Mortar(interface, _) => Ok(interface.interpolate(values, cancelled)?.values),
            Self::Objective(_) | Self::ObjectiveMidpoint(_) => Err(Error::InvalidInput(
                "objective interface requires configuration",
            )),
        }
    }

    fn boundary_increment(
        &self,
        old: &[[f64; 3]],
        new: &[[f64; 3]],
        other: &[[f64; 3]],
        cancelled: &impl Fn() -> bool,
    ) -> Result<Vec<[f64; 3]>> {
        match self {
            Self::Matching(interface) => interface.boundary_increment(old, new, other),
            Self::Mortar(interface, _) => {
                if other.len() != interface.overlap().transfer.fluid_mesh().vertices_m().len()
                    || other.iter().flatten().any(|x| !x.is_finite())
                {
                    return Err(Error::InvalidInput("fluid boundary increment"));
                }
                let before = self.interpolate(old, cancelled)?;
                let after = self.interpolate(new, cancelled)?;
                let mut result = other.to_vec();
                for (i, &vertex) in interface.fluid_vertices().iter().enumerate() {
                    for k in 0..3 {
                        result[vertex][k] = after[i][k] - before[i][k];
                        if !result[vertex][k].is_finite() {
                            return Err(Error::Numerical("interface motion overflow"));
                        }
                    }
                }
                Ok(result)
            }
            Self::Objective(_) | Self::ObjectiveMidpoint(_) => {
                Err(Error::InvalidInput("objective interface requires step"))
            }
        }
    }

    fn reactions(
        &self,
        model: &Model<'_>,
        residual: &[[f64; 3]],
        cancelled: &impl Fn() -> bool,
    ) -> Result<P2Reactions> {
        match self {
            Self::Matching(interface) => {
                interface.p2_reactions_from_residual(model, residual, cancelled)
            }
            Self::Mortar(interface, _) => {
                let reaction = interface.condense_p2_reactions(model, residual, cancelled)?;
                let structural =
                    interface.distribute_forces(&reaction.vertex_forces_n, cancelled)?;
                Ok(P2Reactions {
                    fluid_nodes: reaction.nodes,
                    fluid_on_structure_n: reaction.fluid_on_structure_n,
                    structural_force_n: structural.values,
                })
            }
            Self::Objective(_) | Self::ObjectiveMidpoint(_) => {
                Err(Error::InvalidInput("objective interface requires step"))
            }
        }
    }
}

fn check_mortar_power(options: MortarFsiOptions, fluid: f64, solid: f64) -> Result<()> {
    let tolerance = options.absolute_interface_power_tolerance_w
        + options.relative_interface_power_tolerance * fluid.abs().max(solid.abs());
    if !fluid.is_finite()
        || !solid.is_finite()
        || !tolerance.is_finite()
        || (fluid - solid).abs() > tolerance
    {
        return Err(Error::Numerical("FSI mortar interface power"));
    }
    Ok(())
}

// The midpoint flow solve currently assembles on the endpoint mesh. Check the
// stage force moment on that geometry as well as on the adapter's midpoint.
pub(crate) fn check_midpoint_solver_moment(
    mortar: &ObjectiveMortar<'_>,
    model: &Model<'_>,
    displacement: &[[f64; 3]],
    fluid_force: &[[f64; 3]],
    solid_force: &[[f64; 3]],
    limits: ObjectiveMidpointForceLimits,
    cancelled: &impl Fn() -> bool,
) -> Result<()> {
    let solid = mortar.base().overlap().transfer.structural_mesh();
    if fluid_force.len() != mortar.fluid_vertices().len()
        || displacement.len() != solid.vertices_m().len()
        || solid_force.len() != displacement.len()
    {
        return Err(Error::InvalidInput(
            "objective midpoint solver moment input",
        ));
    }
    let origin = model.mesh().vertices_m()[mortar.fluid_vertices()[0]];
    let mut fluid = [0.; 3];
    let mut structure = [0.; 3];
    let cross = |p: [f64; 3], f: [f64; 3]| {
        [
            p[1] * f[2] - p[2] * f[1],
            p[2] * f[0] - p[0] * f[2],
            p[0] * f[1] - p[1] * f[0],
        ]
    };
    for (i, (&node, &force)) in mortar.fluid_vertices().iter().zip(fluid_force).enumerate() {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let p = model.mesh().vertices_m()[node];
        let m = cross([p.x - origin.x, p.y - origin.y, p.z - origin.z], force);
        for k in 0..3 {
            fluid[k] += m[k];
        }
    }
    for (i, ((p, u), &force)) in solid
        .vertices_m()
        .iter()
        .zip(displacement)
        .zip(solid_force)
        .enumerate()
    {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let m = cross(
            [
                p.x - origin.x + u[0],
                p.y - origin.y + u[1],
                p.z - origin.z + u[2],
            ],
            force,
        );
        for k in 0..3 {
            structure[k] += m[k];
        }
    }
    let mut error = 0f64;
    let mut scale = 0f64;
    for k in 0..3 {
        if !fluid[k].is_finite() || !structure[k].is_finite() {
            return Err(Error::Numerical("objective midpoint solver moment"));
        }
        error = error.max((fluid[k] - structure[k]).abs());
        scale = scale.max(fluid[k].abs()).max(structure[k].abs());
    }
    let tolerance = limits.absolute_moment_tolerance_nm + limits.relative_moment_tolerance * scale;
    if !error.is_finite() || !tolerance.is_finite() || error > tolerance {
        return Err(Error::Numerical("objective midpoint solver moment"));
    }
    Ok(())
}

/// Fixed-point relaxation. Aitken is bounded to positive under-relaxation or
/// full steps; it does not alter the final acceptance checks.
#[derive(Debug, Clone, Copy)]
pub enum RelaxationStrategy {
    Fixed,
    Aitken {
        minimum: f64,
        maximum: f64,
    },
    /// Experimental regularized multisecant update with bounded history and
    /// a componentwise step limit relative to the current residual.
    Multisecant {
        depth: usize,
        regularization: f64,
        step_limit: f64,
    },
    /// Experimental QR-filtered history, with no reuse across time steps.
    FilteredMultisecant {
        depth: usize,
        filter: f64,
        step_limit: f64,
    },
}

#[derive(Debug, Clone, Copy)]
pub struct Options {
    pub maximum_iterations: usize,
    pub relaxation: f64,
    pub relaxation_strategy: RelaxationStrategy,
    pub absolute_displacement_tolerance_m: f64,
    pub relative_displacement_tolerance: f64,
    pub absolute_old_force_tolerance_n: f64,
    pub relative_old_force_tolerance: f64,
    pub absolute_interface_velocity_tolerance_m_s: f64,
    /// Optional maximum nodal endpoint-pressure change between successive FSI
    /// iterations, in pascals. This is an iterate-change check, not an error
    /// bound; it requires at least two fluid solves when enabled.
    pub absolute_pressure_iteration_tolerance_pa: Option<f64>,
    pub absolute_energy_balance_tolerance_j: f64,
    pub relative_energy_balance_tolerance: f64,
    pub time_scheme: tetra_p2::TimeScheme,
    pub maximum_sparse_work: u64,
    pub maximum_structural_cell_applications: u64,
    pub maximum_harmonic_cell_applications: u64,
    pub maximum_jacobian_subintervals: usize,
    pub maximum_total_jacobian_subintervals: u64,
    pub harmonic: tetra_harmonic::Options,
    pub ale: AleLimits,
    pub structural_mesh: VolumeLimits,
    pub structural_acceptance: Acceptance,
}
impl Default for Options {
    fn default() -> Self {
        Self {
            maximum_iterations: 20,
            relaxation: 0.5,
            relaxation_strategy: RelaxationStrategy::Fixed,
            absolute_displacement_tolerance_m: 1e-10,
            relative_displacement_tolerance: 1e-6,
            absolute_old_force_tolerance_n: 1e-9,
            relative_old_force_tolerance: 1e-6,
            absolute_interface_velocity_tolerance_m_s: 1e-8,
            absolute_pressure_iteration_tolerance_pa: None,
            absolute_energy_balance_tolerance_j: 1e-12,
            relative_energy_balance_tolerance: 1e-8,
            time_scheme: tetra_p2::TimeScheme::BackwardEuler,
            maximum_sparse_work: 30_000_000_000,
            maximum_structural_cell_applications: 1_000_000_000,
            maximum_harmonic_cell_applications: 500_000_000,
            maximum_jacobian_subintervals: 1_000_000,
            maximum_total_jacobian_subintervals: 30_000_000,
            harmonic: Default::default(),
            ale: Default::default(),
            structural_mesh: Default::default(),
            structural_acceptance: Acceptance {
                relative_energy_residual: 1e-8,
                absolute_energy_residual_j: 1e-12,
            },
        }
    }
}

/// Additional world-coordinate traction, separate from the circuit pressure.
/// Each face has six values in the model's P2 boundary-node order. The caller
/// supplies both actual endpoint histories; midpoint uses their arithmetic
/// average. These may include normal components and are externally imposed.
#[derive(Clone, Copy)]
pub struct PortTractionOffsets<'a> {
    pub old_pa: &'a [[[f64; 3]; 6]],
    pub endpoint_pa: &'a [[[f64; 3]; 6]],
}

pub struct Inputs<'a> {
    pub fluid_mode: Mode,
    /// Vertex increments at all fluid vertices; interface values are replaced
    /// by mapped structural increments, and interior values are ignored.
    pub other_fluid_increment_m: &'a [[f64; 3]],
    /// Body-force density at P2 nodes, in old-model node order; this is the
    /// endpoint value for backward Euler and midpoint value for midpoint.
    pub fluid_body_force_n_m3: &'a [[f64; 3]],
    /// External pressures at natural-traction faces in the old model's order.
    pub port_pressure_pa: &'a [f64],
    /// Required for midpoint momentum; values are in traction-face order.
    /// The caller must supply the actual prior endpoint pressures; a returned
    /// `Step` exposes them for a subsequent step.
    pub old_port_pressure_pa: Option<&'a [f64]>,
    pub port_traction_offsets: Option<PortTractionOffsets<'a>>,
    pub old_external_solid_force_n: &'a [[f64; 3]],
    pub new_external_solid_force_n: &'a [[f64; 3]],
}

#[derive(Debug, Clone, Copy)]
#[cfg_attr(
    feature = "p2-fsi-circulation",
    derive(serde::Serialize, serde::Deserialize)
)]
pub struct Diagnostics {
    pub iterations: usize,
    pub displacement_residual_m: f64,
    /// Maximum endpoint-pressure change from the preceding coupling iterate,
    /// when the optional pressure check is enabled.
    #[cfg_attr(
        feature = "p2-fsi-circulation",
        serde(default, skip_serializing_if = "Option::is_none")
    )]
    pub pressure_iteration_change_pa: Option<f64>,
    /// Number of fixed-point updates. For multisecant updates the factor is
    /// the base under-relaxation, not the effective coefficient of the step.
    pub relaxation_updates: usize,
    pub last_relaxation_factor: Option<f64>,
    /// Number of updates using a finite, resolved Aitken estimate.
    pub aitken_updates: usize,
    pub old_force_residual_n: f64,
    pub solid_energy_residual_j: f64,
    pub fluid: tetra_p2::Diagnostics,
    /// Dense fallback solves across fluid iterations in this FSI trial.
    pub dense_fallback_solves: usize,
    /// Newton line-search backtracks across the fluid iterations in this trial.
    pub newton_line_search_backtracks: usize,
    /// Picard fallback directions across the fluid iterations in this trial.
    pub newton_picard_fallbacks: usize,
    pub minimum_mesh_jacobian_ratio: f64,
    pub swept_volume_m3: f64,
    /// Initial fluid/solid velocity mismatch over all interface P2 nodes.
    pub initial_wall_velocity_mismatch_m_s: f64,
    /// Initial no-slip mismatch over every velocity-constrained P2 node.
    pub initial_boundary_velocity_mismatch_m_s: f64,
    /// Difference between Newmark and quadratic-mesh endpoint velocities,
    /// maximum absolute component on mapped fluid vertices.
    pub endpoint_wall_velocity_mismatch_m_s: f64,
    /// Structural and fluid interface power mismatch at the guessed endpoint
    /// velocity; this checks transfer work, not total step energy.
    pub interface_power_residual_w: f64,
    /// `delta fluid volume + sum(relative boundary exchange)` for this step.
    pub relative_volume_balance_error_m3: f64,
    /// Sum of trapezoidal relative exchanges over natural-traction faces.
    pub port_relative_volume_m3: f64,
    /// Fluid volume change plus port exchange; non-port walls are no-slip.
    /// This is a temporal quadrature error, not a forced conservation gate.
    pub port_volume_balance_error_m3: f64,
    /// Comparison using endpoint-only fluid fluxes on the same port faces.
    pub endpoint_port_volume_balance_error_m3: f64,
    /// Trapezoidal work of the old/new fluid load on the actual solid motion.
    pub structural_interface_work_j: f64,
    /// Fluid stage force/velocity work, positive fluid to solid.
    pub fluid_interface_work_j: f64,
    pub temporal_interface_work_mismatch_j: f64,
    pub energy: CoupledEnergyDiagnostics,
}

/// Discrete energy ledger for the implemented ALE and Newmark equations.
/// Convective and mesh-transport terms remain explicit; this does not assert
/// continuum energy conservation.
#[derive(Debug, Clone, Copy)]
#[cfg_attr(
    feature = "p2-fsi-circulation",
    derive(serde::Serialize, serde::Deserialize)
)]
pub struct CoupledEnergyDiagnostics {
    pub fluid: tetra_p2::EnergyDiagnostics,
    pub old_fluid_kinetic_j: f64,
    pub old_solid_energy_j: f64,
    pub new_solid_energy_j: f64,
    pub old_field_mesh_transport_j: f64,
    /// Sum of non-interface constraint and free-node residual powers.
    pub other_fluid_reaction_power_w: f64,
    pub noninterface_constraint_power_w: f64,
    pub free_momentum_residual_power_w: f64,
    pub external_solid_work_j: f64,
    /// Work supplied by prescribed active stress, when present.
    #[cfg_attr(
        feature = "p2-fsi-circulation",
        serde(default, skip_serializing_if = "Option::is_none")
    )]
    pub active_solid_work_j: Option<f64>,
    pub balance_residual_j: f64,
    pub balance_scale_j: f64,
}

/// A trapezoidal fluid flux paired with the time-integrated geometric mesh
/// flux. Positive relative volume leaves the moving fluid domain. On a
/// no-slip wall this approximation can be nonzero when face geometry moves;
/// it is not the exact time-integrated physical wall leakage.
#[derive(Debug, Clone, Copy)]
#[cfg_attr(
    feature = "p2-fsi-circulation",
    derive(serde::Serialize, serde::Deserialize)
)]
pub struct BoundaryExchange {
    pub face: usize,
    pub initial_fluid_flux_m3_s: f64,
    pub endpoint_fluid_flux_m3_s: f64,
    pub swept_mesh_volume_m3: f64,
    pub relative_volume_m3: f64,
}

/// Owned result; constructing and binding its next model preserves pressure.
pub struct Step<'body, 'mesh> {
    endpoint: TetrahedralMesh,
    solid: dynamics::State<'body, 'mesh>,
    velocity: Vec<[f64; 3]>,
    pressure: Vec<f64>,
    momentum_residual_n: Vec<[f64; 3]>,
    stage_velocity_m_s: Vec<[f64; 3]>,
    stage_pressure_pa: Vec<f64>,
    stage_momentum_residual_n: Vec<[f64; 3]>,
    initial_mesh_velocity_m_s: Vec<[f64; 3]>,
    endpoint_mesh_velocity_m_s: Vec<[f64; 3]>,
    time_s: f64,
    fluid_options: tetra_p2::Options,
    gauge: usize,
    traction_faces: Vec<usize>,
    kinetic_pressure_faces: Vec<usize>,
    backflow_faces: Vec<usize>,
    backflow_coefficient: f64,
    endpoint_port_pressure_pa: Vec<f64>,
    endpoint_port_traction_offsets_pa: Option<Vec<[[f64; 3]; 6]>>,
    boundary_exchange: Vec<BoundaryExchange>,
    pub diagnostics: Diagnostics,
}

struct RawStep<S> {
    endpoint: TetrahedralMesh,
    solid: S,
    velocity: Vec<[f64; 3]>,
    pressure: Vec<f64>,
    momentum_residual_n: Vec<[f64; 3]>,
    stage_velocity_m_s: Vec<[f64; 3]>,
    stage_pressure_pa: Vec<f64>,
    stage_momentum_residual_n: Vec<[f64; 3]>,
    initial_mesh_velocity_m_s: Vec<[f64; 3]>,
    endpoint_mesh_velocity_m_s: Vec<[f64; 3]>,
    time_s: f64,
    fluid_options: tetra_p2::Options,
    gauge: usize,
    traction_faces: Vec<usize>,
    kinetic_pressure_faces: Vec<usize>,
    backflow_faces: Vec<usize>,
    backflow_coefficient: f64,
    endpoint_port_pressure_pa: Vec<f64>,
    endpoint_port_traction_offsets_pa: Option<Vec<[[f64; 3]; 6]>>,
    boundary_exchange: Vec<BoundaryExchange>,
    diagnostics: Diagnostics,
}

impl<'body, 'mesh> From<RawStep<dynamics::State<'body, 'mesh>>> for Step<'body, 'mesh> {
    fn from(raw: RawStep<dynamics::State<'body, 'mesh>>) -> Self {
        Self {
            endpoint: raw.endpoint,
            solid: raw.solid,
            velocity: raw.velocity,
            pressure: raw.pressure,
            momentum_residual_n: raw.momentum_residual_n,
            stage_velocity_m_s: raw.stage_velocity_m_s,
            stage_pressure_pa: raw.stage_pressure_pa,
            stage_momentum_residual_n: raw.stage_momentum_residual_n,
            initial_mesh_velocity_m_s: raw.initial_mesh_velocity_m_s,
            endpoint_mesh_velocity_m_s: raw.endpoint_mesh_velocity_m_s,
            time_s: raw.time_s,
            fluid_options: raw.fluid_options,
            gauge: raw.gauge,
            traction_faces: raw.traction_faces,
            kinetic_pressure_faces: raw.kinetic_pressure_faces,
            backflow_faces: raw.backflow_faces,
            backflow_coefficient: raw.backflow_coefficient,
            endpoint_port_pressure_pa: raw.endpoint_port_pressure_pa,
            endpoint_port_traction_offsets_pa: raw.endpoint_port_traction_offsets_pa,
            boundary_exchange: raw.boundary_exchange,
            diagnostics: raw.diagnostics,
        }
    }
}

/// A matching-interface step with a prescribed active finite-strain solid.
pub struct ActiveHyperelasticStep<'body, 'mesh> {
    raw: RawStep<ActiveSolid<'body, 'mesh>>,
}
impl<'body, 'mesh> ActiveHyperelasticStep<'body, 'mesh> {
    pub fn endpoint_mesh(&self) -> &TetrahedralMesh {
        &self.raw.endpoint
    }
    pub fn solid(&self) -> &finite_dynamics::active::State<'body, 'mesh> {
        &self.raw.solid.state
    }
    pub fn pressure_pa(&self) -> &[f64] {
        &self.raw.pressure
    }
    pub fn velocity_m_s(&self) -> &[[f64; 3]] {
        &self.raw.velocity
    }
    pub fn stage_velocity_m_s(&self) -> &[[f64; 3]] {
        &self.raw.stage_velocity_m_s
    }
    pub fn stage_pressure_pa(&self) -> &[f64] {
        &self.raw.stage_pressure_pa
    }
    pub fn stage_momentum_residual_n(&self) -> &[[f64; 3]] {
        &self.raw.stage_momentum_residual_n
    }
    pub fn initial_mesh_velocity_m_s(&self) -> &[[f64; 3]] {
        &self.raw.initial_mesh_velocity_m_s
    }
    pub fn endpoint_mesh_velocity_m_s(&self) -> &[[f64; 3]] {
        &self.raw.endpoint_mesh_velocity_m_s
    }
    pub fn endpoint_port_pressure_pa(&self) -> &[f64] {
        &self.raw.endpoint_port_pressure_pa
    }
    pub fn endpoint_port_traction_offsets_pa(&self) -> Option<&[[[f64; 3]; 6]]> {
        self.raw.endpoint_port_traction_offsets_pa.as_deref()
    }
    pub fn boundary_exchange(&self) -> &[BoundaryExchange] {
        &self.raw.boundary_exchange
    }
    pub fn diagnostics(&self) -> &Diagnostics {
        &self.raw.diagnostics
    }
    pub fn endpoint_model(&self, cancelled: impl Fn() -> bool) -> Result<Model<'_>> {
        let raw = &self.raw;
        let model = Model::new(&raw.endpoint, raw.gauge, raw.fluid_options, &cancelled)?;
        let model = if raw.traction_faces.is_empty() {
            model
        } else {
            model.with_traction_faces(&raw.traction_faces, &cancelled)?
        };
        model
            .with_kinetic_pressure_faces(&raw.kinetic_pressure_faces, &cancelled)?
            .with_backflow_stabilization(&raw.backflow_faces, raw.backflow_coefficient, cancelled)
    }
    pub fn bind_fluid<'a, 'm>(&self, model: &'a Model<'m>) -> Result<tetra_p2::State<'a, 'm>> {
        let raw = &self.raw;
        if !ptr::eq(model.mesh(), &raw.endpoint)
            || model.traction_faces() != raw.traction_faces
            || model.kinetic_pressure_faces() != raw.kinetic_pressure_faces
            || model.backflow_faces() != raw.backflow_faces
            || model.backflow_coefficient() != raw.backflow_coefficient
            || model.gauge_vertex() != raw.gauge
            || model.density_kg_m3() != raw.fluid_options.density_kg_m3
            || model.dynamic_viscosity_pa_s() != raw.fluid_options.dynamic_viscosity_pa_s
            || model.options().viscous_form != raw.fluid_options.viscous_form
            || model.options().weak_continuity != raw.fluid_options.weak_continuity
        {
            return Err(Error::InvalidInput(
                "FSI endpoint model identity or physics",
            ));
        }
        model.initialize_with_momentum_residual(
            &raw.velocity,
            &raw.pressure,
            &raw.momentum_residual_n,
            raw.time_s,
        )
    }
}

/// A matching-interface FSI step with a finite-strain structural state.
/// A separate matching-interface circulation path accepts this result and
/// checkpoints completed runs. Fluid endpoint binding enforces the same
/// identity checks as the original small-strain result.
pub struct HyperelasticStep<'body, 'mesh> {
    raw: RawStep<finite_dynamics::State<'body, 'mesh>>,
}

impl<'body, 'mesh> HyperelasticStep<'body, 'mesh> {
    pub fn endpoint_mesh(&self) -> &TetrahedralMesh {
        &self.raw.endpoint
    }
    pub fn solid(&self) -> &finite_dynamics::State<'body, 'mesh> {
        &self.raw.solid
    }
    pub fn pressure_pa(&self) -> &[f64] {
        &self.raw.pressure
    }
    pub fn velocity_m_s(&self) -> &[[f64; 3]] {
        &self.raw.velocity
    }
    pub fn stage_velocity_m_s(&self) -> &[[f64; 3]] {
        &self.raw.stage_velocity_m_s
    }
    pub fn stage_pressure_pa(&self) -> &[f64] {
        &self.raw.stage_pressure_pa
    }
    pub fn stage_momentum_residual_n(&self) -> &[[f64; 3]] {
        &self.raw.stage_momentum_residual_n
    }
    pub fn initial_mesh_velocity_m_s(&self) -> &[[f64; 3]] {
        &self.raw.initial_mesh_velocity_m_s
    }
    pub fn endpoint_mesh_velocity_m_s(&self) -> &[[f64; 3]] {
        &self.raw.endpoint_mesh_velocity_m_s
    }
    pub fn endpoint_port_pressure_pa(&self) -> &[f64] {
        &self.raw.endpoint_port_pressure_pa
    }
    pub fn endpoint_port_traction_offsets_pa(&self) -> Option<&[[[f64; 3]; 6]]> {
        self.raw.endpoint_port_traction_offsets_pa.as_deref()
    }
    pub fn boundary_exchange(&self) -> &[BoundaryExchange] {
        &self.raw.boundary_exchange
    }
    pub fn diagnostics(&self) -> &Diagnostics {
        &self.raw.diagnostics
    }
    pub fn endpoint_model(&self, cancelled: impl Fn() -> bool) -> Result<Model<'_>> {
        let raw = &self.raw;
        let model = Model::new(&raw.endpoint, raw.gauge, raw.fluid_options, &cancelled)?;
        let model = if raw.traction_faces.is_empty() {
            model
        } else {
            model.with_traction_faces(&raw.traction_faces, &cancelled)?
        };
        model
            .with_kinetic_pressure_faces(&raw.kinetic_pressure_faces, &cancelled)?
            .with_backflow_stabilization(&raw.backflow_faces, raw.backflow_coefficient, cancelled)
    }
    pub fn bind_fluid<'a, 'm>(&self, model: &'a Model<'m>) -> Result<tetra_p2::State<'a, 'm>> {
        let raw = &self.raw;
        if !ptr::eq(model.mesh(), &raw.endpoint)
            || model.traction_faces() != raw.traction_faces
            || model.kinetic_pressure_faces() != raw.kinetic_pressure_faces
            || model.backflow_faces() != raw.backflow_faces
            || model.backflow_coefficient() != raw.backflow_coefficient
            || model.gauge_vertex() != raw.gauge
            || model.density_kg_m3() != raw.fluid_options.density_kg_m3
            || model.dynamic_viscosity_pa_s() != raw.fluid_options.dynamic_viscosity_pa_s
            || model.options().viscous_form != raw.fluid_options.viscous_form
            || model.options().weak_continuity != raw.fluid_options.weak_continuity
        {
            return Err(Error::InvalidInput(
                "FSI endpoint model identity or physics",
            ));
        }
        model.initialize_with_momentum_residual(
            &raw.velocity,
            &raw.pressure,
            &raw.momentum_residual_n,
            raw.time_s,
        )
    }

    #[cfg(feature = "p2-fsi-circulation")]
    pub(crate) fn checkpoint_metadata(&self) -> StepCheckpointMetadata {
        let raw = &self.raw;
        StepCheckpointMetadata {
            stage_velocity_m_s: raw.stage_velocity_m_s.clone(),
            stage_pressure_pa: raw.stage_pressure_pa.clone(),
            stage_momentum_residual_n: raw.stage_momentum_residual_n.clone(),
            initial_mesh_velocity_m_s: raw.initial_mesh_velocity_m_s.clone(),
            endpoint_mesh_velocity_m_s: raw.endpoint_mesh_velocity_m_s.clone(),
            endpoint_port_pressure_pa: raw.endpoint_port_pressure_pa.clone(),
            endpoint_port_traction_offsets_pa: raw.endpoint_port_traction_offsets_pa.clone(),
            boundary_exchange: raw.boundary_exchange.clone(),
            diagnostics: raw.diagnostics,
        }
    }

    /// Rebuild an accepted step's owned endpoint after component verification.
    /// The enclosing checkpoint validates the interface and run accounting.
    #[cfg(feature = "p2-fsi-circulation")]
    pub(crate) fn restore_checkpoint(
        endpoint: TetrahedralMesh,
        solid: finite_dynamics::State<'body, 'mesh>,
        template: &Model<'_>,
        fluid_layout: &[u8],
        fluid_state: &[u8],
        metadata: StepCheckpointMetadata,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let (velocity, pressure, momentum_residual_n, time_s) = {
            let model = Model::new(
                &endpoint,
                template.gauge_vertex(),
                template.options(),
                &cancelled,
            )?;
            let model = if template.traction_faces().is_empty() {
                model
            } else {
                model.with_traction_faces(template.traction_faces(), &cancelled)?
            }
            .with_kinetic_pressure_faces(template.kinetic_pressure_faces(), &cancelled)?
            .with_backflow_stabilization(
                template.backflow_faces(),
                template.backflow_coefficient(),
                &cancelled,
            )?;
            let state = model.checkpoint_restore(fluid_layout, fluid_state, &cancelled)?;
            let residual = state
                .momentum_residual_n()
                .ok_or(Error::InvalidInput("FSI checkpoint momentum residual"))?;
            let nodes = model.nodes_m().len();
            let vertices = endpoint.vertices_m().len();
            let faces = endpoint.boundary_faces().len();
            if metadata.stage_velocity_m_s.len() != nodes
                || metadata.stage_pressure_pa.len() != vertices
                || metadata.stage_momentum_residual_n.len() != nodes
                || metadata.initial_mesh_velocity_m_s.len() != vertices
                || metadata.endpoint_mesh_velocity_m_s.len() != vertices
                || metadata.endpoint_port_pressure_pa.len() != template.traction_faces().len()
                || metadata
                    .endpoint_port_traction_offsets_pa
                    .as_ref()
                    .is_some_and(|v| v.len() != template.traction_faces().len())
                || metadata.boundary_exchange.len() != faces
                || metadata
                    .diagnostics
                    .pressure_iteration_change_pa
                    .is_some_and(|v| !v.is_finite() || v < 0.)
                || metadata
                    .boundary_exchange
                    .iter()
                    .enumerate()
                    .any(|(i, face)| face.face != i)
                || metadata
                    .stage_velocity_m_s
                    .iter()
                    .flatten()
                    .chain(metadata.stage_momentum_residual_n.iter().flatten())
                    .chain(metadata.initial_mesh_velocity_m_s.iter().flatten())
                    .chain(metadata.endpoint_mesh_velocity_m_s.iter().flatten())
                    .any(|v| !v.is_finite())
                || metadata
                    .stage_pressure_pa
                    .iter()
                    .chain(&metadata.endpoint_port_pressure_pa)
                    .any(|v| !v.is_finite())
                || metadata
                    .endpoint_port_traction_offsets_pa
                    .as_ref()
                    .is_some_and(|v| v.iter().flatten().flatten().any(|x| !x.is_finite()))
            {
                return Err(Error::InvalidInput("FSI checkpoint endpoint metadata"));
            }
            let time = state.time_s();
            if (time - solid.time_s()).abs() > 1e-14_f64.max(time.abs() * 1e-12) {
                return Err(Error::InvalidInput("FSI checkpoint clocks"));
            }
            (
                state.velocity_m_s().to_vec(),
                state.pressure_pa().to_vec(),
                residual.to_vec(),
                time,
            )
        };
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(Self {
            raw: RawStep {
                endpoint,
                solid,
                velocity,
                pressure,
                momentum_residual_n,
                stage_velocity_m_s: metadata.stage_velocity_m_s,
                stage_pressure_pa: metadata.stage_pressure_pa,
                stage_momentum_residual_n: metadata.stage_momentum_residual_n,
                initial_mesh_velocity_m_s: metadata.initial_mesh_velocity_m_s,
                endpoint_mesh_velocity_m_s: metadata.endpoint_mesh_velocity_m_s,
                time_s,
                fluid_options: template.options(),
                gauge: template.gauge_vertex(),
                traction_faces: template.traction_faces().to_vec(),
                kinetic_pressure_faces: template.kinetic_pressure_faces().to_vec(),
                backflow_faces: template.backflow_faces().to_vec(),
                backflow_coefficient: template.backflow_coefficient(),
                endpoint_port_pressure_pa: metadata.endpoint_port_pressure_pa,
                endpoint_port_traction_offsets_pa: metadata.endpoint_port_traction_offsets_pa,
                boundary_exchange: metadata.boundary_exchange,
                diagnostics: metadata.diagnostics,
            },
        })
    }
}

#[cfg(feature = "p2-fsi-circulation")]
#[derive(serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct StepCheckpointMetadata {
    stage_velocity_m_s: Vec<[f64; 3]>,
    stage_pressure_pa: Vec<f64>,
    stage_momentum_residual_n: Vec<[f64; 3]>,
    initial_mesh_velocity_m_s: Vec<[f64; 3]>,
    endpoint_mesh_velocity_m_s: Vec<[f64; 3]>,
    endpoint_port_pressure_pa: Vec<f64>,
    endpoint_port_traction_offsets_pa: Option<Vec<[[f64; 3]; 6]>>,
    boundary_exchange: Vec<BoundaryExchange>,
    diagnostics: Diagnostics,
}
impl<'body, 'mesh> Step<'body, 'mesh> {
    pub fn endpoint_mesh(&self) -> &TetrahedralMesh {
        &self.endpoint
    }
    pub fn solid(&self) -> &dynamics::State<'body, 'mesh> {
        &self.solid
    }
    pub fn pressure_pa(&self) -> &[f64] {
        &self.pressure
    }
    pub fn velocity_m_s(&self) -> &[[f64; 3]] {
        &self.velocity
    }
    pub fn stage_velocity_m_s(&self) -> &[[f64; 3]] {
        &self.stage_velocity_m_s
    }
    pub fn stage_pressure_pa(&self) -> &[f64] {
        &self.stage_pressure_pa
    }
    pub fn stage_momentum_residual_n(&self) -> &[[f64; 3]] {
        &self.stage_momentum_residual_n
    }
    /// Endpoint pressure values, in the endpoint model's traction-face order.
    pub fn endpoint_port_pressure_pa(&self) -> &[f64] {
        &self.endpoint_port_pressure_pa
    }
    /// Additional prescribed endpoint traction in face/P2-node order.
    pub fn endpoint_port_traction_offsets_pa(&self) -> Option<&[[[f64; 3]; 6]]> {
        self.endpoint_port_traction_offsets_pa.as_deref()
    }
    pub fn initial_mesh_velocity_m_s(&self) -> &[[f64; 3]] {
        &self.initial_mesh_velocity_m_s
    }
    pub fn endpoint_mesh_velocity_m_s(&self) -> &[[f64; 3]] {
        &self.endpoint_mesh_velocity_m_s
    }
    /// One row per exterior face in mesh boundary-face order.
    pub fn boundary_exchange(&self) -> &[BoundaryExchange] {
        &self.boundary_exchange
    }
    pub fn endpoint_model(&self, cancelled: impl Fn() -> bool) -> Result<Model<'_>> {
        let model = Model::new(&self.endpoint, self.gauge, self.fluid_options, &cancelled)?;
        let model = if self.traction_faces.is_empty() {
            model
        } else {
            model.with_traction_faces(&self.traction_faces, &cancelled)?
        };
        model
            .with_kinetic_pressure_faces(&self.kinetic_pressure_faces, &cancelled)?
            .with_backflow_stabilization(&self.backflow_faces, self.backflow_coefficient, cancelled)
    }
    pub fn bind_fluid<'a, 'm>(&self, model: &'a Model<'m>) -> Result<tetra_p2::State<'a, 'm>> {
        if !ptr::eq(model.mesh(), &self.endpoint)
            || model.traction_faces() != self.traction_faces
            || model.kinetic_pressure_faces() != self.kinetic_pressure_faces
            || model.backflow_faces() != self.backflow_faces
            || model.backflow_coefficient() != self.backflow_coefficient
            || model.gauge_vertex() != self.gauge
            || model.density_kg_m3() != self.fluid_options.density_kg_m3
            || model.dynamic_viscosity_pa_s() != self.fluid_options.dynamic_viscosity_pa_s
            || model.options().viscous_form != self.fluid_options.viscous_form
            || model.options().weak_continuity != self.fluid_options.weak_continuity
        {
            return Err(Error::InvalidInput(
                "FSI endpoint model identity or physics",
            ));
        }
        model.initialize_with_momentum_residual(
            &self.velocity,
            &self.pressure,
            &self.momentum_residual_n,
            self.time_s,
        )
    }

    #[cfg(feature = "p2-fsi-circulation")]
    pub(crate) fn checkpoint_metadata(&self) -> StepCheckpointMetadata {
        StepCheckpointMetadata {
            stage_velocity_m_s: self.stage_velocity_m_s.clone(),
            stage_pressure_pa: self.stage_pressure_pa.clone(),
            stage_momentum_residual_n: self.stage_momentum_residual_n.clone(),
            initial_mesh_velocity_m_s: self.initial_mesh_velocity_m_s.clone(),
            endpoint_mesh_velocity_m_s: self.endpoint_mesh_velocity_m_s.clone(),
            endpoint_port_pressure_pa: self.endpoint_port_pressure_pa.clone(),
            endpoint_port_traction_offsets_pa: self.endpoint_port_traction_offsets_pa.clone(),
            boundary_exchange: self.boundary_exchange.clone(),
            diagnostics: self.diagnostics,
        }
    }

    /// Rebuild an accepted step's owned endpoint after component verification.
    /// The enclosing checkpoint validates the interface and run accounting.
    #[cfg(feature = "p2-fsi-circulation")]
    pub(crate) fn restore_checkpoint(
        endpoint: TetrahedralMesh,
        solid: dynamics::State<'body, 'mesh>,
        template: &Model<'_>,
        fluid_layout: &[u8],
        fluid_state: &[u8],
        metadata: StepCheckpointMetadata,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let (velocity, pressure, momentum_residual_n, time_s) = {
            let model = Model::new(
                &endpoint,
                template.gauge_vertex(),
                template.options(),
                &cancelled,
            )?;
            let model = if template.traction_faces().is_empty() {
                model
            } else {
                model.with_traction_faces(template.traction_faces(), &cancelled)?
            }
            .with_kinetic_pressure_faces(template.kinetic_pressure_faces(), &cancelled)?
            .with_backflow_stabilization(
                template.backflow_faces(),
                template.backflow_coefficient(),
                &cancelled,
            )?;
            let state = model.checkpoint_restore(fluid_layout, fluid_state, &cancelled)?;
            let residual = state
                .momentum_residual_n()
                .ok_or(Error::InvalidInput("FSI checkpoint momentum residual"))?;
            let nodes = model.nodes_m().len();
            let vertices = endpoint.vertices_m().len();
            let faces = endpoint.boundary_faces().len();
            if metadata.stage_velocity_m_s.len() != nodes
                || metadata.stage_pressure_pa.len() != vertices
                || metadata.stage_momentum_residual_n.len() != nodes
                || metadata.initial_mesh_velocity_m_s.len() != vertices
                || metadata.endpoint_mesh_velocity_m_s.len() != vertices
                || metadata.endpoint_port_pressure_pa.len() != template.traction_faces().len()
                || metadata
                    .endpoint_port_traction_offsets_pa
                    .as_ref()
                    .is_some_and(|v| v.len() != template.traction_faces().len())
                || metadata.boundary_exchange.len() != faces
                || metadata
                    .diagnostics
                    .pressure_iteration_change_pa
                    .is_some_and(|v| !v.is_finite() || v < 0.)
                || metadata
                    .boundary_exchange
                    .iter()
                    .enumerate()
                    .any(|(i, face)| face.face != i)
                || metadata
                    .stage_velocity_m_s
                    .iter()
                    .flatten()
                    .chain(metadata.stage_momentum_residual_n.iter().flatten())
                    .chain(metadata.initial_mesh_velocity_m_s.iter().flatten())
                    .chain(metadata.endpoint_mesh_velocity_m_s.iter().flatten())
                    .any(|v| !v.is_finite())
                || metadata
                    .stage_pressure_pa
                    .iter()
                    .chain(&metadata.endpoint_port_pressure_pa)
                    .any(|v| !v.is_finite())
                || metadata
                    .endpoint_port_traction_offsets_pa
                    .as_ref()
                    .is_some_and(|v| v.iter().flatten().flatten().any(|x| !x.is_finite()))
            {
                return Err(Error::InvalidInput("FSI checkpoint endpoint metadata"));
            }
            let time = state.time_s();
            if (time - solid.time_s()).abs() > 1e-14_f64.max(time.abs() * 1e-12) {
                return Err(Error::InvalidInput("FSI checkpoint clocks"));
            }
            (
                state.velocity_m_s().to_vec(),
                state.pressure_pa().to_vec(),
                residual.to_vec(),
                time,
            )
        };
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(Self {
            endpoint,
            solid,
            velocity,
            pressure,
            momentum_residual_n,
            stage_velocity_m_s: metadata.stage_velocity_m_s,
            stage_pressure_pa: metadata.stage_pressure_pa,
            stage_momentum_residual_n: metadata.stage_momentum_residual_n,
            initial_mesh_velocity_m_s: metadata.initial_mesh_velocity_m_s,
            endpoint_mesh_velocity_m_s: metadata.endpoint_mesh_velocity_m_s,
            time_s,
            fluid_options: template.options(),
            gauge: template.gauge_vertex(),
            traction_faces: template.traction_faces().to_vec(),
            kinetic_pressure_faces: template.kinetic_pressure_faces().to_vec(),
            backflow_faces: template.backflow_faces().to_vec(),
            backflow_coefficient: template.backflow_coefficient(),
            endpoint_port_pressure_pa: metadata.endpoint_port_pressure_pa,
            endpoint_port_traction_offsets_pa: metadata.endpoint_port_traction_offsets_pa,
            boundary_exchange: metadata.boundary_exchange,
            diagnostics: metadata.diagnostics,
        })
    }
}

pub(crate) fn solid_configuration(
    reference: &TetrahedralMesh,
    displacement: &[[f64; 3]],
    limits: VolumeLimits,
    cancelled: &impl Fn() -> bool,
) -> Result<TetrahedralMesh> {
    if displacement.len() != reference.vertices_m().len()
        || displacement.iter().flatten().any(|x| !x.is_finite())
    {
        return Err(Error::InvalidInput("FSI structural displacement"));
    }
    let positions = reference
        .vertices_m()
        .iter()
        .zip(displacement)
        .map(|(p, d)| Point3::new(p.x + d[0], p.y + d[1], p.z + d[2]))
        .collect();
    TetrahedralMesh::new(positions, reference.cells().to_vec(), limits, cancelled)
}
fn check_vectors(v: &[[f64; 3]], n: usize) -> Result<()> {
    if v.len() != n || v.iter().flatten().any(|x| !x.is_finite()) {
        Err(Error::InvalidInput("FSI force field"))
    } else {
        Ok(())
    }
}
fn max_norm(v: &[[f64; 3]]) -> f64 {
    v.iter().flatten().fold(0f64, |m, x| m.max(x.abs()))
}

struct RelaxationState {
    previous: Option<Vec<[f64; 3]>>,
    multisecant: multisecant::MultiSecant,
    factor: f64,
    updates: usize,
    aitken_updates: usize,
}
impl RelaxationState {
    fn new(factor: f64) -> Self {
        Self {
            previous: None,
            multisecant: multisecant::MultiSecant::default(),
            factor,
            updates: 0,
            aitken_updates: 0,
        }
    }
    fn advance(
        &mut self,
        guess: &mut [[f64; 3]],
        candidate: &[[f64; 3]],
        strategy: RelaxationStrategy,
        cancelled: &impl Fn() -> bool,
    ) -> Result<()> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        if guess.len() != candidate.len() {
            return Err(Error::InvalidInput("FSI relaxation dimension"));
        }
        let multisecant_settings = match strategy {
            RelaxationStrategy::Multisecant {
                depth,
                regularization,
                step_limit,
            } => Some(multisecant::Settings {
                beta: self.factor,
                depth,
                regularization,
                step_limit,
                filter: None,
            }),
            RelaxationStrategy::FilteredMultisecant {
                depth,
                filter,
                step_limit,
            } => Some(multisecant::Settings {
                beta: self.factor,
                depth,
                regularization: 1e-10,
                step_limit,
                filter: Some(filter),
            }),
            _ => None,
        };
        if let Some(settings) = multisecant_settings {
            self.multisecant
                .advance(guess, candidate, settings, cancelled)?;
            self.updates += 1;
            return Ok(());
        }
        if let RelaxationStrategy::Aitken { minimum, maximum } = strategy {
            let mut current = Vec::with_capacity(guess.len());
            for (i, (g, c)) in guess.iter().zip(candidate).enumerate() {
                if i % 4096 == 0 && cancelled() {
                    return Err(Error::Cancelled);
                }
                let r = std::array::from_fn(|k| c[k] - g[k]);
                if r.iter().any(|v| !v.is_finite()) {
                    return Err(Error::Numerical("FSI relaxation residual"));
                }
                current.push(r);
            }
            if let Some(previous) = &self.previous {
                let scale = max_norm(previous).max(max_norm(&current));
                if scale > 0. && scale.is_finite() {
                    let mut numerator = 0.;
                    let mut denominator = 0.;
                    for (i, (p, c)) in previous.iter().zip(&current).enumerate() {
                        if i % 4096 == 0 && cancelled() {
                            return Err(Error::Cancelled);
                        }
                        for k in 0..3 {
                            let old = p[k] / scale;
                            let delta = c[k] / scale - old;
                            numerator += old * delta;
                            denominator += delta * delta;
                        }
                    }
                    if denominator > 1e-24 {
                        let estimate = -self.factor * numerator / denominator;
                        if estimate.is_finite() {
                            self.factor = estimate.clamp(minimum, maximum);
                            self.aitken_updates += 1;
                        }
                    }
                }
            }
            self.previous = Some(current);
        }
        for (i, (x, y)) in guess.iter_mut().zip(candidate).enumerate() {
            if i % 4096 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            for k in 0..3 {
                x[k] += self.factor * (y[k] - x[k]);
                if !x[k].is_finite() {
                    return Err(Error::Numerical("FSI relaxation update"));
                }
            }
        }
        self.updates += 1;
        Ok(())
    }
}

/// Run an explicit-geometry fixed-point trial. `old_solid.force_n()` must
/// equal the old fluid surface load plus the supplied old external load.
pub fn trial_step<'body, 'mesh>(
    interface: &SurfaceMotion<'_>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &dynamics::State<'body, 'mesh>,
    dt: f64,
    inputs: Inputs<'_>,
    options: Options,
    cancelled: impl Fn() -> bool,
) -> Result<Step<'body, 'mesh>> {
    trial_with_interface(
        FsiInterface::Matching(interface),
        old_fluid,
        old_solid,
        dt,
        inputs,
        options,
        None,
        cancelled,
    )
    .map(|(step, _)| step)
}

/// Advance a matching-interface FSI trial with prescribed endpoint fiber stress.
/// This path currently admits backward-Euler fluid time integration only.
/// The old nodal force equals the old fluid load plus old external load.
/// All fluid/solid iterates start from the supplied old states; `old_solid`
/// remains unchanged if the trial or an acceptance check fails.
#[allow(clippy::too_many_arguments)]
pub fn trial_active_hyperelastic_step<'body, 'mesh>(
    interface: &SurfaceMotion<'_>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &finite_dynamics::active::State<'body, 'mesh>,
    next_tension_pa: &[f64],
    dt: f64,
    inputs: Inputs<'_>,
    options: Options,
    cancelled: impl Fn() -> bool,
) -> Result<ActiveHyperelasticStep<'body, 'mesh>> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if options.time_scheme != tetra_p2::TimeScheme::BackwardEuler
        || next_tension_pa.len() != old_solid.tension_pa().len()
    {
        return Err(Error::InvalidInput(
            "active FSI time scheme or tension length",
        ));
    }
    for (i, &tension) in next_tension_pa.iter().enumerate() {
        if i % 1024 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        if !tension.is_finite() || tension < 0. {
            return Err(Error::InvalidInput("active FSI tension"));
        }
    }
    let solid = ActiveSolid {
        state: old_solid.clone(),
        next_tension_pa: next_tension_pa.to_vec(),
        last_active_work_j: None,
    };
    let (raw, history) = trial_with_interface_core(
        FsiInterface::Matching(interface),
        old_fluid,
        &solid,
        dt,
        inputs,
        options,
        None,
        None,
        false,
        50,
        None,
        cancelled,
    )?;
    if history.is_some() {
        return Err(Error::Numerical("unexpected matching active FSI history"));
    }
    Ok(ActiveHyperelasticStep { raw })
}

/// Run the same bounded matching-interface FSI iteration with finite-strain
/// structural dynamics.
pub fn trial_hyperelastic_step<'body, 'mesh>(
    interface: &SurfaceMotion<'_>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &finite_dynamics::State<'body, 'mesh>,
    dt: f64,
    inputs: Inputs<'_>,
    options: Options,
    cancelled: impl Fn() -> bool,
) -> Result<HyperelasticStep<'body, 'mesh>> {
    let (raw, history) = trial_with_interface_core(
        FsiInterface::Matching(interface),
        old_fluid,
        old_solid,
        dt,
        inputs,
        options,
        None,
        None,
        false,
        50,
        None,
        cancelled,
    )?;
    if history.is_some() {
        return Err(Error::Numerical("unexpected matching FSI history"));
    }
    Ok(HyperelasticStep { raw })
}

/// Observe tentative finite-strain matching-interface iterates. Callback
/// errors abort the trial; callback side effects are not rolled back.
#[allow(clippy::too_many_arguments)]
pub fn trial_hyperelastic_step_diagnostic<'body, 'mesh>(
    interface: &SurfaceMotion<'_>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &finite_dynamics::State<'body, 'mesh>,
    dt: f64,
    inputs: Inputs<'_>,
    options: Options,
    mut observe: impl for<'a> FnMut(IterationObservation<'a>) -> Result<()>,
    cancelled: impl Fn() -> bool,
) -> Result<HyperelasticStep<'body, 'mesh>> {
    let (raw, history) = trial_with_interface_core(
        FsiInterface::Matching(interface),
        old_fluid,
        old_solid,
        dt,
        inputs,
        options,
        Some(&mut observe),
        None,
        false,
        50,
        None,
        cancelled,
    )?;
    if history.is_some() {
        return Err(Error::Numerical("unexpected matching FSI history"));
    }
    Ok(HyperelasticStep { raw })
}

/// Observe both tentative coupling iterates and structural trial diagnostics.
/// The structural callback runs before energy acceptance, even when that
/// acceptance subsequently fails. Callback effects are not rolled back.
#[allow(clippy::too_many_arguments)]
pub fn trial_hyperelastic_step_inspected<'body, 'mesh>(
    interface: &SurfaceMotion<'_>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &finite_dynamics::State<'body, 'mesh>,
    dt: f64,
    inputs: Inputs<'_>,
    options: Options,
    mut observe: impl for<'a> FnMut(IterationObservation<'a>) -> Result<()>,
    mut observe_solid: impl FnMut(SolidTrialObservation) -> Result<()>,
    cancelled: impl Fn() -> bool,
) -> Result<HyperelasticStep<'body, 'mesh>> {
    let (raw, history) = trial_with_interface_core(
        FsiInterface::Matching(interface),
        old_fluid,
        old_solid,
        dt,
        inputs,
        options,
        Some(&mut observe),
        Some(&mut observe_solid),
        false,
        50,
        None,
        cancelled,
    )?;
    if history.is_some() {
        return Err(Error::Numerical("unexpected matching FSI history"));
    }
    Ok(HyperelasticStep { raw })
}

/// Opt in to at most 100 standalone finite-strain matching-interface coupling
/// iterations without a fluid warm start. All per-solve and aggregate work
/// limits and physical acceptance checks still apply.
#[allow(clippy::too_many_arguments)]
pub fn trial_hyperelastic_step_extended_inspected<'body, 'mesh>(
    interface: &SurfaceMotion<'_>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &finite_dynamics::State<'body, 'mesh>,
    dt: f64,
    inputs: Inputs<'_>,
    options: Options,
    mut observe: impl for<'a> FnMut(IterationObservation<'a>) -> Result<()>,
    mut observe_solid: impl FnMut(SolidTrialObservation) -> Result<()>,
    cancelled: impl Fn() -> bool,
) -> Result<HyperelasticStep<'body, 'mesh>> {
    let (raw, history) = trial_with_interface_core(
        FsiInterface::Matching(interface),
        old_fluid,
        old_solid,
        dt,
        inputs,
        options,
        Some(&mut observe),
        Some(&mut observe_solid),
        false,
        100,
        None,
        cancelled,
    )?;
    if history.is_some() {
        return Err(Error::Numerical("unexpected matching FSI history"));
    }
    Ok(HyperelasticStep { raw })
}

/// Opt-in backward-Euler Stokes FSI trial that uses the preceding fluid
/// coupling iterate as the next linear-solver hint. This does not alter the
/// accepted old state or bypass any acceptance or work limits.
#[allow(clippy::too_many_arguments)]
pub fn trial_hyperelastic_step_warm_inspected<'body, 'mesh>(
    interface: &SurfaceMotion<'_>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &finite_dynamics::State<'body, 'mesh>,
    dt: f64,
    inputs: Inputs<'_>,
    options: Options,
    mut observe: impl for<'a> FnMut(IterationObservation<'a>) -> Result<()>,
    mut observe_solid: impl FnMut(SolidTrialObservation) -> Result<()>,
    cancelled: impl Fn() -> bool,
) -> Result<HyperelasticStep<'body, 'mesh>> {
    let (raw, history) = trial_with_interface_core(
        FsiInterface::Matching(interface),
        old_fluid,
        old_solid,
        dt,
        inputs,
        options,
        Some(&mut observe),
        Some(&mut observe_solid),
        true,
        50,
        None,
        cancelled,
    )?;
    if history.is_some() {
        return Err(Error::Numerical("unexpected matching FSI history"));
    }
    Ok(HyperelasticStep { raw })
}

/// Opt in to at most 100 iterations for standalone finite-strain matching
/// FSI with backward-Euler Stokes warm starts. Aggregate work admission and
/// every existing physical acceptance check remain mandatory. Existing entry
/// points retain their 50-iteration limit.
#[allow(clippy::too_many_arguments)]
pub fn trial_hyperelastic_step_warm_extended_inspected<'body, 'mesh>(
    interface: &SurfaceMotion<'_>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &finite_dynamics::State<'body, 'mesh>,
    dt: f64,
    inputs: Inputs<'_>,
    options: Options,
    mut observe: impl for<'a> FnMut(IterationObservation<'a>) -> Result<()>,
    mut observe_solid: impl FnMut(SolidTrialObservation) -> Result<()>,
    cancelled: impl Fn() -> bool,
) -> Result<HyperelasticStep<'body, 'mesh>> {
    let (raw, history) = trial_with_interface_core(
        FsiInterface::Matching(interface),
        old_fluid,
        old_solid,
        dt,
        inputs,
        options,
        Some(&mut observe),
        Some(&mut observe_solid),
        true,
        100,
        None,
        cancelled,
    )?;
    if history.is_some() {
        return Err(Error::Numerical("unexpected matching FSI history"));
    }
    Ok(HyperelasticStep { raw })
}

/// Advance a bounded constant-load sequence while observing tentative trials
/// and accepted solid states. For fluid-state observations, use
/// [`trial_hyperelastic_sequence_full_inspected`]. Callback effects persist on
/// later failure.
#[allow(clippy::too_many_arguments)]
pub fn trial_hyperelastic_sequence_inspected<'body, 'mesh>(
    interface: &SurfaceMotion<'_>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &finite_dynamics::State<'body, 'mesh>,
    dt: f64,
    inputs: Inputs<'_>,
    options: Options,
    steps: usize,
    observe_iteration: impl for<'a> FnMut(usize, IterationObservation<'a>) -> Result<()>,
    observe_solid: impl FnMut(usize, SolidTrialObservation) -> Result<()>,
    mut observe_step: impl FnMut(
        usize,
        &finite_dynamics::State<'body, 'mesh>,
        &HyperelasticStep<'body, 'mesh>,
    ) -> Result<()>,
    cancelled: impl Fn() -> bool,
) -> Result<()> {
    trial_hyperelastic_sequence_full_inspected(
        interface,
        old_fluid,
        old_solid,
        dt,
        inputs,
        options,
        steps,
        observe_iteration,
        observe_solid,
        |index, _old_fluid, old_solid, step, _new_fluid| observe_step(index, old_solid, step),
        cancelled,
    )
}

/// Advance one to five constant-load backward-Euler Stokes steps on the
/// standalone finite-strain matching interface. Iteration and solid callbacks
/// observe tentative trials; the step callback observes each accepted step
/// together with its actual preceding solid and fluid states and rebound
/// endpoint fluid state. Callback effects are
/// not rolled back if a later step fails; no partial sequence is complete.
#[allow(clippy::too_many_arguments)]
pub fn trial_hyperelastic_sequence_full_inspected<'body, 'mesh>(
    interface: &SurfaceMotion<'_>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &finite_dynamics::State<'body, 'mesh>,
    dt: f64,
    inputs: Inputs<'_>,
    options: Options,
    steps: usize,
    observe_iteration: impl for<'a> FnMut(usize, IterationObservation<'a>) -> Result<()>,
    observe_solid: impl FnMut(usize, SolidTrialObservation) -> Result<()>,
    observe_step: impl FnMut(
        usize,
        &tetra_p2::State<'_, '_>,
        &finite_dynamics::State<'body, 'mesh>,
        &HyperelasticStep<'body, 'mesh>,
        &tetra_p2::State<'_, '_>,
    ) -> Result<()>,
    cancelled: impl Fn() -> bool,
) -> Result<()> {
    trial_hyperelastic_sequence_impl(
        interface,
        old_fluid,
        old_solid,
        dt,
        inputs,
        options,
        steps,
        true,
        false,
        observe_iteration,
        observe_solid,
        observe_step,
        cancelled,
    )
}

/// Experimental filtered history reuse across one to five constant-load
/// backward-Euler Stokes steps on the standalone finite-strain matching interface.
/// Only accepted steps supply history, and no cross-step secant is formed. Iteration and solid callbacks
/// observe tentative trials; the step callback observes each accepted step
/// together with its actual preceding solid and fluid states and rebound
/// endpoint fluid state. Callback effects are
/// not rolled back if a later step fails; no partial sequence is complete.
#[allow(clippy::too_many_arguments)]
pub fn trial_hyperelastic_sequence_reused_filtered_full_inspected<'body, 'mesh>(
    interface: &SurfaceMotion<'_>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &finite_dynamics::State<'body, 'mesh>,
    dt: f64,
    inputs: Inputs<'_>,
    options: Options,
    steps: usize,
    observe_iteration: impl for<'a> FnMut(usize, IterationObservation<'a>) -> Result<()>,
    observe_solid: impl FnMut(usize, SolidTrialObservation) -> Result<()>,
    observe_step: impl FnMut(
        usize,
        &tetra_p2::State<'_, '_>,
        &finite_dynamics::State<'body, 'mesh>,
        &HyperelasticStep<'body, 'mesh>,
        &tetra_p2::State<'_, '_>,
    ) -> Result<()>,
    cancelled: impl Fn() -> bool,
) -> Result<()> {
    trial_hyperelastic_sequence_impl(
        interface,
        old_fluid,
        old_solid,
        dt,
        inputs,
        options,
        steps,
        true,
        true,
        observe_iteration,
        observe_solid,
        observe_step,
        cancelled,
    )
}

/// Advance one to five constant-load backward-Euler finite-strain FSI steps
/// with a nonlinear fluid mode. Each coupling iteration starts its fluid solve
/// without a coupling-iterate warm start, with an opt-in limit of at most 100
/// coupling iterations. Callback effects persist on error.
#[allow(clippy::too_many_arguments)]
pub fn trial_hyperelastic_nonlinear_sequence_full_inspected<'body, 'mesh>(
    interface: &SurfaceMotion<'_>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &finite_dynamics::State<'body, 'mesh>,
    dt: f64,
    inputs: Inputs<'_>,
    options: Options,
    steps: usize,
    observe_iteration: impl for<'a> FnMut(usize, IterationObservation<'a>) -> Result<()>,
    observe_solid: impl FnMut(usize, SolidTrialObservation) -> Result<()>,
    observe_step: impl FnMut(
        usize,
        &tetra_p2::State<'_, '_>,
        &finite_dynamics::State<'body, 'mesh>,
        &HyperelasticStep<'body, 'mesh>,
        &tetra_p2::State<'_, '_>,
    ) -> Result<()>,
    cancelled: impl Fn() -> bool,
) -> Result<()> {
    trial_hyperelastic_sequence_impl(
        interface,
        old_fluid,
        old_solid,
        dt,
        inputs,
        options,
        steps,
        false,
        false,
        observe_iteration,
        observe_solid,
        observe_step,
        cancelled,
    )
}

#[allow(clippy::too_many_arguments)]
fn trial_hyperelastic_sequence_impl<'body, 'mesh>(
    interface: &SurfaceMotion<'_>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &finite_dynamics::State<'body, 'mesh>,
    dt: f64,
    inputs: Inputs<'_>,
    options: Options,
    steps: usize,
    warm_stokes: bool,
    reuse_filtered_history: bool,
    mut observe_iteration: impl for<'a> FnMut(usize, IterationObservation<'a>) -> Result<()>,
    mut observe_solid: impl FnMut(usize, SolidTrialObservation) -> Result<()>,
    mut observe_step: impl FnMut(
        usize,
        &tetra_p2::State<'_, '_>,
        &finite_dynamics::State<'body, 'mesh>,
        &HyperelasticStep<'body, 'mesh>,
        &tetra_p2::State<'_, '_>,
    ) -> Result<()>,
    cancelled: impl Fn() -> bool,
) -> Result<()> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if !(1..=5).contains(&steps)
        || (reuse_filtered_history
            && !matches!(
                options.relaxation_strategy,
                RelaxationStrategy::FilteredMultisecant { .. }
            ))
        || options.time_scheme != tetra_p2::TimeScheme::BackwardEuler
        || if warm_stokes {
            !matches!(inputs.fluid_mode, Mode::Stokes)
        } else {
            !matches!(
                inputs.fluid_mode,
                Mode::Nonlinear(_) | Mode::Newton(_) | Mode::NewtonLineSearch(_)
            )
        }
        || inputs.old_external_solid_force_n != inputs.new_external_solid_force_n
        || inputs
            .old_port_pressure_pa
            .is_some_and(|old| old != inputs.port_pressure_pa)
        || inputs
            .port_traction_offsets
            .is_some_and(|offsets| offsets.old_pa != offsets.endpoint_pa)
    {
        return Err(Error::InvalidInput("FSI sequence options or varying loads"));
    }
    for reserved in [
        options.maximum_sparse_work,
        options.maximum_structural_cell_applications,
        options.maximum_harmonic_cell_applications,
        options.maximum_total_jacobian_subintervals,
    ] {
        reserved
            .checked_mul(steps as u64)
            .ok_or(Error::ResourceLimit("FSI sequence work"))?;
    }
    #[allow(clippy::too_many_arguments)]
    fn advance<'body, 'mesh>(
        interface: &SurfaceMotion<'_>,
        old_fluid: &tetra_p2::State<'_, '_>,
        old_solid: &finite_dynamics::State<'body, 'mesh>,
        dt: f64,
        inputs: &Inputs<'_>,
        options: Options,
        index: usize,
        steps: usize,
        warm_stokes: bool,
        history: &mut Option<multisecant::MultiSecant>,
        observe_iteration: &mut impl for<'a> FnMut(usize, IterationObservation<'a>) -> Result<()>,
        observe_solid: &mut impl FnMut(usize, SolidTrialObservation) -> Result<()>,
        observe_step: &mut impl FnMut(
            usize,
            &tetra_p2::State<'_, '_>,
            &finite_dynamics::State<'body, 'mesh>,
            &HyperelasticStep<'body, 'mesh>,
            &tetra_p2::State<'_, '_>,
        ) -> Result<()>,
        cancelled: &impl Fn() -> bool,
    ) -> Result<()> {
        let step_inputs = Inputs {
            fluid_mode: inputs.fluid_mode,
            other_fluid_increment_m: inputs.other_fluid_increment_m,
            fluid_body_force_n_m3: inputs.fluid_body_force_n_m3,
            port_pressure_pa: inputs.port_pressure_pa,
            old_port_pressure_pa: inputs.old_port_pressure_pa,
            port_traction_offsets: inputs.port_traction_offsets,
            old_external_solid_force_n: inputs.old_external_solid_force_n,
            new_external_solid_force_n: inputs.new_external_solid_force_n,
        };
        let step = if history.is_some() {
            let mut iteration =
                |observation: IterationObservation<'_>| observe_iteration(index, observation);
            let mut solid = |observation| observe_solid(index, observation);
            let (raw, objective) = trial_with_interface_core(
                FsiInterface::Matching(interface),
                old_fluid,
                old_solid,
                dt,
                step_inputs,
                options,
                Some(&mut iteration),
                Some(&mut solid),
                warm_stokes,
                100,
                history.as_mut(),
                cancelled,
            )?;
            if objective.is_some() {
                return Err(Error::Numerical("unexpected matching FSI history"));
            }
            HyperelasticStep { raw }
        } else if warm_stokes {
            trial_hyperelastic_step_warm_extended_inspected(
                interface,
                old_fluid,
                old_solid,
                dt,
                step_inputs,
                options,
                |observation| observe_iteration(index, observation),
                |observation| observe_solid(index, observation),
                cancelled,
            )?
        } else {
            trial_hyperelastic_step_extended_inspected(
                interface,
                old_fluid,
                old_solid,
                dt,
                step_inputs,
                options,
                |observation| observe_iteration(index, observation),
                |observation| observe_solid(index, observation),
                cancelled,
            )?
        };
        let model = step.endpoint_model(cancelled)?;
        let fluid = step.bind_fluid(&model)?;
        observe_step(index, old_fluid, old_solid, &step, &fluid)?;
        if index < steps {
            advance(
                interface,
                &fluid,
                step.solid(),
                dt,
                inputs,
                options,
                index + 1,
                steps,
                warm_stokes,
                history,
                observe_iteration,
                observe_solid,
                observe_step,
                cancelled,
            )?;
        }
        Ok(())
    }
    let mut history = reuse_filtered_history.then(multisecant::MultiSecant::default);
    advance(
        interface,
        old_fluid,
        old_solid,
        dt,
        &inputs,
        options,
        1,
        steps,
        warm_stokes,
        &mut history,
        &mut observe_iteration,
        &mut observe_solid,
        &mut observe_step,
        &cancelled,
    )
}

/// Run a standalone FSI trial with a coplanar-reference mortar. The caller
/// supplies a consistent old state and must choose gap, normal and work
/// limits. Circulation has separate mortar trial, run and template-bound
/// run-checkpoint entry points.
pub fn trial_mortar<'body, 'mesh>(
    interface: &CoplanarMortar<'_>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &dynamics::State<'body, 'mesh>,
    dt: f64,
    inputs: Inputs<'_>,
    options: MortarTrialOptions,
    cancelled: impl Fn() -> bool,
) -> Result<Step<'body, 'mesh>> {
    trial_with_interface(
        FsiInterface::Mortar(interface, options.mortar),
        old_fluid,
        old_solid,
        dt,
        inputs,
        options.fsi,
        None,
        cancelled,
    )
    .map(|(step, _)| step)
}

/// Run a finite-strain FSI trial on a fixed-reference coplanar mortar.
/// The caller supplies a consistent old state and gap, normal and work limits.
pub fn trial_hyperelastic_mortar<'body, 'mesh>(
    interface: &CoplanarMortar<'_>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &finite_dynamics::State<'body, 'mesh>,
    dt: f64,
    inputs: Inputs<'_>,
    options: MortarTrialOptions,
    cancelled: impl Fn() -> bool,
) -> Result<HyperelasticStep<'body, 'mesh>> {
    let (raw, history) = trial_with_interface_core(
        FsiInterface::Mortar(interface, options.mortar),
        old_fluid,
        old_solid,
        dt,
        inputs,
        options.fsi,
        None,
        None,
        false,
        50,
        None,
        cancelled,
    )?;
    if history.is_some() {
        return Err(Error::Numerical("unexpected mortar FSI history"));
    }
    Ok(HyperelasticStep { raw })
}

/// Limits and history tolerances for a backward-Euler objective FSI trial.
#[derive(Debug, Clone, Copy)]
pub struct ObjectiveTrialOptions {
    pub fsi: Options,
    pub mortar: MortarFsiOptions,
    pub step: ObjectiveStepOptions,
    /// Maximum componentwise difference from the prior accepted guess.
    pub history_displacement_tolerance_m: f64,
    /// Maximum componentwise difference from its prior structural velocity.
    pub history_velocity_tolerance_m_s: f64,
    /// Maximum Euclidean difference between old fluid and mapped interface vertices.
    pub old_fluid_geometry_tolerance_m: f64,
}

/// A committed fluid/solid trial and the interface history needed to continue.
pub struct ObjectiveTrial<'i, 'm, 'body, 'mesh> {
    pub physical: Step<'body, 'mesh>,
    pub interface: ObjectiveStep<'i, 'm>,
}

/// Accepted finite-strain objective FSI state and its interface history.
pub struct HyperelasticObjectiveTrial<'i, 'm, 'body, 'mesh> {
    pub physical: HyperelasticStep<'body, 'mesh>,
    pub interface: ObjectiveStep<'i, 'm>,
}

/// Limits for a standalone objective midpoint FSI step.
#[derive(Debug, Clone, Copy)]
pub struct ObjectiveMidpointTrialOptions {
    pub fsi: Options,
    pub mortar: MortarFsiOptions,
    pub step: ObjectiveMidpointOptions,
    pub force: ObjectiveMidpointForceLimits,
    pub history_displacement_tolerance_m: f64,
    pub history_velocity_tolerance_m_s: f64,
    pub old_fluid_geometry_tolerance_m: f64,
}

/// Accepted midpoint interface and endpoint loads required for continuation.
pub struct ObjectiveMidpointFsiHistory<'i, 'm> {
    pub(crate) step: ObjectiveMidpointStep<'i, 'm>,
    pub(crate) endpoint_structural_force_n: Vec<[f64; 3]>,
    pub(crate) endpoint_fluid_residual_n: Vec<[f64; 3]>,
    pub(crate) endpoint_time_s: f64,
    #[cfg(feature = "p2-fsi-circulation")]
    pub(crate) old_structural_force_n: Vec<[f64; 3]>,
    #[cfg(feature = "p2-fsi-circulation")]
    pub(crate) old_fluid_residual_n: Vec<[f64; 3]>,
    #[cfg(feature = "p2-fsi-circulation")]
    pub(crate) endpoint_external_force_n: Vec<[f64; 3]>,
    #[cfg(feature = "p2-fsi-circulation")]
    pub(crate) force_limits: ObjectiveMidpointForceLimits,
}

impl ObjectiveMidpointFsiHistory<'_, '_> {
    pub fn step(&self) -> &ObjectiveMidpointStep<'_, '_> {
        &self.step
    }
    pub fn endpoint_structural_force_n(&self) -> &[[f64; 3]] {
        &self.endpoint_structural_force_n
    }
    pub fn endpoint_fluid_residual_n(&self) -> &[[f64; 3]] {
        &self.endpoint_fluid_residual_n
    }
    pub fn endpoint_time_s(&self) -> f64 {
        self.endpoint_time_s
    }
}

pub struct ObjectiveMidpointTrial<'i, 'm, 'body, 'mesh> {
    pub physical: Step<'body, 'mesh>,
    pub history: ObjectiveMidpointFsiHistory<'i, 'm>,
}

/// Finite-strain midpoint history, kept separate from small-strain history.
pub struct HyperelasticObjectiveMidpointHistory<'i, 'm> {
    pub(crate) inner: ObjectiveMidpointFsiHistory<'i, 'm>,
}
impl HyperelasticObjectiveMidpointHistory<'_, '_> {
    pub fn step(&self) -> &ObjectiveMidpointStep<'_, '_> {
        self.inner.step()
    }
    pub fn endpoint_structural_force_n(&self) -> &[[f64; 3]] {
        self.inner.endpoint_structural_force_n()
    }
    pub fn endpoint_fluid_residual_n(&self) -> &[[f64; 3]] {
        self.inner.endpoint_fluid_residual_n()
    }
    pub fn endpoint_time_s(&self) -> f64 {
        self.inner.endpoint_time_s()
    }
}

/// Accepted finite-strain midpoint FSI state and interface history.
pub struct HyperelasticObjectiveMidpointTrial<'i, 'm, 'body, 'mesh> {
    pub physical: HyperelasticStep<'body, 'mesh>,
    pub history: HyperelasticObjectiveMidpointHistory<'i, 'm>,
}

enum ObjectiveResult<'i, 'm> {
    Endpoint(Box<ObjectiveStep<'i, 'm>>),
    Midpoint(Box<ObjectiveMidpointFsiHistory<'i, 'm>>),
}

/// Run a standalone objective midpoint FSI step; pass the accepted history on continuation.
#[allow(clippy::too_many_arguments)]
pub fn trial_objective_midpoint<'i, 'm, 'body, 'mesh>(
    interface: &'i ObjectiveMortar<'m>,
    previous: Option<&ObjectiveMidpointFsiHistory<'i, 'm>>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &dynamics::State<'body, 'mesh>,
    dt: f64,
    inputs: Inputs<'_>,
    options: ObjectiveMidpointTrialOptions,
    cancelled: impl Fn() -> bool,
) -> Result<ObjectiveMidpointTrial<'i, 'm, 'body, 'mesh>> {
    trial_objective_midpoint_inner(
        interface, previous, old_fluid, old_solid, dt, inputs, options, None, cancelled,
    )
}

/// Observe tentative midpoint FSI iterates; callback side effects are not rolled back.
#[allow(clippy::too_many_arguments)]
pub fn trial_objective_midpoint_diagnostic<'i, 'm, 'body, 'mesh>(
    interface: &'i ObjectiveMortar<'m>,
    previous: Option<&ObjectiveMidpointFsiHistory<'i, 'm>>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &dynamics::State<'body, 'mesh>,
    dt: f64,
    inputs: Inputs<'_>,
    options: ObjectiveMidpointTrialOptions,
    mut observe: impl for<'a> FnMut(IterationObservation<'a>) -> Result<()>,
    cancelled: impl Fn() -> bool,
) -> Result<ObjectiveMidpointTrial<'i, 'm, 'body, 'mesh>> {
    trial_objective_midpoint_inner(
        interface,
        previous,
        old_fluid,
        old_solid,
        dt,
        inputs,
        options,
        Some(&mut observe),
        cancelled,
    )
}

#[allow(clippy::too_many_arguments)]
fn trial_objective_midpoint_inner<'i, 'm, 'body, 'mesh>(
    interface: &'i ObjectiveMortar<'m>,
    previous: Option<&ObjectiveMidpointFsiHistory<'i, 'm>>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &dynamics::State<'body, 'mesh>,
    dt: f64,
    inputs: Inputs<'_>,
    options: ObjectiveMidpointTrialOptions,
    observe: Option<&mut IterationObserver<'_>>,
    cancelled: impl Fn() -> bool,
) -> Result<ObjectiveMidpointTrial<'i, 'm, 'body, 'mesh>> {
    validate_objective_midpoint_options(options)?;
    let (physical, result) = trial_with_interface(
        FsiInterface::ObjectiveMidpoint(Box::new(ObjectiveMidpointInterface {
            mortar: interface,
            options,
            previous,
        })),
        old_fluid,
        old_solid,
        dt,
        inputs,
        options.fsi,
        observe,
        cancelled,
    )?;
    match result {
        Some(ObjectiveResult::Midpoint(history)) => Ok(ObjectiveMidpointTrial {
            physical,
            history: *history,
        }),
        _ => Err(Error::Numerical(
            "missing objective midpoint interface step",
        )),
    }
}

fn validate_objective_midpoint_options(options: ObjectiveMidpointTrialOptions) -> Result<()> {
    if options.fsi.time_scheme != tetra_p2::TimeScheme::Midpoint {
        return Err(Error::Unsupported(
            "objective midpoint FSI requires midpoint",
        ));
    }
    for value in [
        options.history_displacement_tolerance_m,
        options.history_velocity_tolerance_m_s,
        options.old_fluid_geometry_tolerance_m,
    ] {
        if !value.is_finite() || value < 0. {
            return Err(Error::InvalidInput("objective FSI history tolerance"));
        }
    }
    Ok(())
}

/// Advance one finite-strain objective midpoint FSI trial. The preceding
/// accepted finite-strain history is required on continuation.
#[allow(clippy::too_many_arguments)]
pub fn trial_hyperelastic_objective_midpoint<'i, 'm, 'body, 'mesh>(
    interface: &'i ObjectiveMortar<'m>,
    previous: Option<&HyperelasticObjectiveMidpointHistory<'i, 'm>>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &finite_dynamics::State<'body, 'mesh>,
    dt: f64,
    inputs: Inputs<'_>,
    options: ObjectiveMidpointTrialOptions,
    cancelled: impl Fn() -> bool,
) -> Result<HyperelasticObjectiveMidpointTrial<'i, 'm, 'body, 'mesh>> {
    trial_hyperelastic_objective_midpoint_inner(
        interface, previous, old_fluid, old_solid, dt, inputs, options, None, cancelled,
    )
}

/// Observe tentative finite-strain midpoint iterates. Observer effects cannot
/// be rolled back when a trial fails.
#[allow(clippy::too_many_arguments)]
pub fn trial_hyperelastic_objective_midpoint_diagnostic<'i, 'm, 'body, 'mesh>(
    interface: &'i ObjectiveMortar<'m>,
    previous: Option<&HyperelasticObjectiveMidpointHistory<'i, 'm>>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &finite_dynamics::State<'body, 'mesh>,
    dt: f64,
    inputs: Inputs<'_>,
    options: ObjectiveMidpointTrialOptions,
    mut observe: impl for<'a> FnMut(IterationObservation<'a>) -> Result<()>,
    cancelled: impl Fn() -> bool,
) -> Result<HyperelasticObjectiveMidpointTrial<'i, 'm, 'body, 'mesh>> {
    trial_hyperelastic_objective_midpoint_inner(
        interface,
        previous,
        old_fluid,
        old_solid,
        dt,
        inputs,
        options,
        Some(&mut observe),
        cancelled,
    )
}

#[allow(clippy::too_many_arguments)]
fn trial_hyperelastic_objective_midpoint_inner<'i, 'm, 'body, 'mesh>(
    interface: &'i ObjectiveMortar<'m>,
    previous: Option<&HyperelasticObjectiveMidpointHistory<'i, 'm>>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &finite_dynamics::State<'body, 'mesh>,
    dt: f64,
    inputs: Inputs<'_>,
    options: ObjectiveMidpointTrialOptions,
    observe: Option<&mut IterationObserver<'_>>,
    cancelled: impl Fn() -> bool,
) -> Result<HyperelasticObjectiveMidpointTrial<'i, 'm, 'body, 'mesh>> {
    validate_objective_midpoint_options(options)?;
    let (raw, result) = trial_with_interface_core(
        FsiInterface::ObjectiveMidpoint(Box::new(ObjectiveMidpointInterface {
            mortar: interface,
            options,
            previous: previous.map(|history| &history.inner),
        })),
        old_fluid,
        old_solid,
        dt,
        inputs,
        options.fsi,
        observe,
        None,
        false,
        50,
        None,
        cancelled,
    )?;
    match result {
        Some(ObjectiveResult::Midpoint(history)) => Ok(HyperelasticObjectiveMidpointTrial {
            physical: HyperelasticStep { raw },
            history: HyperelasticObjectiveMidpointHistory { inner: *history },
        }),
        _ => Err(Error::Numerical(
            "missing objective midpoint interface step",
        )),
    }
}

/// Which convergence check an observed FSI iteration reached. Passing the
/// kinematic checks does not imply that later work, power or volume checks pass.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum IterationCheck {
    Displacement,
    Geometry,
    WallVelocity,
    PressureIteration,
    KinematicsPassed,
}

/// A borrowed fixed-point iterate. The caller may copy data for diagnostics;
/// the callback's own memory, work and side effects are not bounded or rolled back.
pub struct IterationObservation<'a> {
    pub iteration: usize,
    pub guess_displacement_m: &'a [[f64; 3]],
    pub candidate_displacement_m: &'a [[f64; 3]],
    /// Endpoint nodal pressures at this tentative coupling iterate.
    pub pressure_pa: &'a [f64],
    /// Maximum difference from the preceding iterate if the check is enabled.
    pub pressure_iteration_change_pa: Option<f64>,
    /// Iterations in this coupling iterate's fluid sparse solve.
    pub fluid_sparse_iterations: usize,
    pub displacement_residual_m: f64,
    pub displacement_tolerance_m: f64,
    pub wall_velocity_mismatch_m_s: Option<f64>,
    pub objective_corrected: Option<bool>,
    pub objective_correction_gain: Option<f64>,
    pub objective_mismatch_before_m_s: Option<f64>,
    /// Factor before this iteration's relaxation update; for multisecant it
    /// is the base under-relaxation, not the effective step coefficient.
    pub relaxation_factor: f64,
    pub check: IterationCheck,
}

type IterationObserver<'o> = dyn for<'a> FnMut(IterationObservation<'a>) -> Result<()> + 'o;

/// Run an objective-interface FSI trial. A continuation must supply the
/// preceding accepted interface step. This experimental path supports only
/// backward Euler; objective circulation runs and their checkpoints retain
/// the history needed for continuation.
#[allow(clippy::too_many_arguments)]
pub fn trial_objective<'i, 'm, 'body, 'mesh>(
    interface: &'i ObjectiveMortar<'m>,
    previous: Option<&ObjectiveStep<'i, 'm>>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &dynamics::State<'body, 'mesh>,
    dt: f64,
    inputs: Inputs<'_>,
    options: ObjectiveTrialOptions,
    cancelled: impl Fn() -> bool,
) -> Result<ObjectiveTrial<'i, 'm, 'body, 'mesh>> {
    trial_objective_inner(
        interface, previous, old_fluid, old_solid, dt, inputs, options, None, cancelled,
    )
}

/// Run one finite-strain objective FSI step, retaining the accepted transfer
/// history for a subsequent step. This endpoint formulation uses backward Euler.
#[allow(clippy::too_many_arguments)]
pub fn trial_hyperelastic_objective<'i, 'm, 'body, 'mesh>(
    interface: &'i ObjectiveMortar<'m>,
    previous: Option<&ObjectiveStep<'i, 'm>>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &finite_dynamics::State<'body, 'mesh>,
    dt: f64,
    inputs: Inputs<'_>,
    options: ObjectiveTrialOptions,
    cancelled: impl Fn() -> bool,
) -> Result<HyperelasticObjectiveTrial<'i, 'm, 'body, 'mesh>> {
    if options.fsi.time_scheme != tetra_p2::TimeScheme::BackwardEuler {
        return Err(Error::Unsupported("objective FSI requires backward Euler"));
    }
    for value in [
        options.history_displacement_tolerance_m,
        options.history_velocity_tolerance_m_s,
        options.old_fluid_geometry_tolerance_m,
    ] {
        if !value.is_finite() || value < 0. {
            return Err(Error::InvalidInput("objective FSI history tolerance"));
        }
    }
    if previous.is_some_and(|p| !p.belongs_to(interface)) {
        return Err(Error::InvalidInput("objective step operator changed"));
    }
    let (raw, history) = trial_with_interface_core(
        FsiInterface::Objective(ObjectiveInterface {
            mortar: interface,
            limits: options.mortar,
            step: options.step,
            previous,
            history_displacement_tolerance_m: options.history_displacement_tolerance_m,
            history_velocity_tolerance_m_s: options.history_velocity_tolerance_m_s,
            old_fluid_geometry_tolerance_m: options.old_fluid_geometry_tolerance_m,
        }),
        old_fluid,
        old_solid,
        dt,
        inputs,
        options.fsi,
        None,
        None,
        false,
        50,
        None,
        cancelled,
    )?;
    match history {
        Some(ObjectiveResult::Endpoint(interface)) => Ok(HyperelasticObjectiveTrial {
            physical: HyperelasticStep { raw },
            interface: *interface,
        }),
        _ => Err(Error::Numerical("missing objective interface step")),
    }
}

/// Diagnose one objective FSI trial by observing its fixed-point iterations.
/// The observer sees tentative iterates, not committed states. Callback errors
/// abort the trial, and callback side effects are the caller's responsibility.
#[allow(clippy::too_many_arguments)]
pub fn trial_objective_diagnostic<'i, 'm, 'body, 'mesh>(
    interface: &'i ObjectiveMortar<'m>,
    previous: Option<&ObjectiveStep<'i, 'm>>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &dynamics::State<'body, 'mesh>,
    dt: f64,
    inputs: Inputs<'_>,
    options: ObjectiveTrialOptions,
    mut observe: impl for<'a> FnMut(IterationObservation<'a>) -> Result<()>,
    cancelled: impl Fn() -> bool,
) -> Result<ObjectiveTrial<'i, 'm, 'body, 'mesh>> {
    trial_objective_inner(
        interface,
        previous,
        old_fluid,
        old_solid,
        dt,
        inputs,
        options,
        Some(&mut observe),
        cancelled,
    )
}

#[allow(clippy::too_many_arguments)]
fn trial_objective_inner<'i, 'm, 'body, 'mesh>(
    interface: &'i ObjectiveMortar<'m>,
    previous: Option<&ObjectiveStep<'i, 'm>>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &dynamics::State<'body, 'mesh>,
    dt: f64,
    inputs: Inputs<'_>,
    options: ObjectiveTrialOptions,
    observe: Option<&mut IterationObserver<'_>>,
    cancelled: impl Fn() -> bool,
) -> Result<ObjectiveTrial<'i, 'm, 'body, 'mesh>> {
    if options.fsi.time_scheme != tetra_p2::TimeScheme::BackwardEuler {
        return Err(Error::Unsupported("objective FSI requires backward Euler"));
    }
    for value in [
        options.history_displacement_tolerance_m,
        options.history_velocity_tolerance_m_s,
        options.old_fluid_geometry_tolerance_m,
    ] {
        if !value.is_finite() || value < 0. {
            return Err(Error::InvalidInput("objective FSI history tolerance"));
        }
    }
    if previous.is_some_and(|p| !p.belongs_to(interface)) {
        return Err(Error::InvalidInput("objective step operator changed"));
    }
    let (physical, step) = trial_with_interface(
        FsiInterface::Objective(ObjectiveInterface {
            mortar: interface,
            limits: options.mortar,
            step: options.step,
            previous,
            history_displacement_tolerance_m: options.history_displacement_tolerance_m,
            history_velocity_tolerance_m_s: options.history_velocity_tolerance_m_s,
            old_fluid_geometry_tolerance_m: options.old_fluid_geometry_tolerance_m,
        }),
        old_fluid,
        old_solid,
        dt,
        inputs,
        options.fsi,
        observe,
        cancelled,
    )?;
    match step {
        Some(ObjectiveResult::Endpoint(interface)) => Ok(ObjectiveTrial {
            physical,
            interface: *interface,
        }),
        _ => Err(Error::Numerical("missing objective interface step")),
    }
}

#[allow(clippy::too_many_arguments)]
fn trial_with_interface<'i, 'm, 'body, 'mesh>(
    interface: FsiInterface<'i, '_, 'm>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &dynamics::State<'body, 'mesh>,
    dt: f64,
    inputs: Inputs<'_>,
    options: Options,
    observe: Option<&mut IterationObserver<'_>>,
    cancelled: impl Fn() -> bool,
) -> Result<(Step<'body, 'mesh>, Option<ObjectiveResult<'i, 'm>>)> {
    let (raw, history) = trial_with_interface_core(
        interface, old_fluid, old_solid, dt, inputs, options, observe, None, false, 50, None,
        cancelled,
    )?;
    Ok((raw.into(), history))
}

#[allow(clippy::too_many_arguments)]
fn trial_with_interface_core<'i, 'm, S: CoupledSolid>(
    interface: FsiInterface<'i, '_, 'm>,
    old_fluid: &tetra_p2::State<'_, '_>,
    old_solid: &S,
    dt: f64,
    inputs: Inputs<'_>,
    options: Options,
    mut observe: Option<&mut IterationObserver<'_>>,
    mut observe_solid: Option<&mut SolidTrialObserver<'_>>,
    reuse_fluid_guess: bool,
    maximum_iterations_allowed: usize,
    mut reusable_history: Option<&mut multisecant::MultiSecant>,
    cancelled: impl Fn() -> bool,
) -> Result<(RawStep<S>, Option<ObjectiveResult<'i, 'm>>)> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if reuse_fluid_guess
        && (options.time_scheme != tetra_p2::TimeScheme::BackwardEuler
            || !matches!(inputs.fluid_mode, Mode::Stokes))
    {
        return Err(Error::Unsupported(
            "FSI warm start requires backward-Euler Stokes",
        ));
    }
    if !ptr::eq(old_solid.mesh(), interface.structural_reference()) {
        return Err(Error::InvalidInput("FSI structural reference identity"));
    }
    if !dt.is_finite()
        || dt <= 0.
        || options.maximum_iterations == 0
        || options.maximum_iterations > maximum_iterations_allowed
        || !options.relaxation.is_finite()
        || options.relaxation <= 0.
        || options.relaxation > 1.
        || match options.relaxation_strategy {
            RelaxationStrategy::Fixed => false,
            RelaxationStrategy::Aitken { minimum, maximum } => {
                !minimum.is_finite()
                    || !maximum.is_finite()
                    || minimum <= 0.
                    || maximum > 1.
                    || minimum > maximum
                    || options.relaxation < minimum
                    || options.relaxation > maximum
            }
            RelaxationStrategy::Multisecant {
                depth,
                regularization,
                step_limit,
            } => {
                !(1..=8).contains(&depth)
                    || !regularization.is_finite()
                    || !(1e-14..=0.1).contains(&regularization)
                    || !step_limit.is_finite()
                    || !(0.1..=100.0).contains(&step_limit)
            }
            RelaxationStrategy::FilteredMultisecant {
                depth,
                filter,
                step_limit,
            } => {
                !(1..=8).contains(&depth)
                    || !filter.is_finite()
                    || !(1e-12..=0.5).contains(&filter)
                    || !step_limit.is_finite()
                    || !(0.1..=100.0).contains(&step_limit)
            }
        }
        || !options.absolute_displacement_tolerance_m.is_finite()
        || options.absolute_displacement_tolerance_m <= 0.
        || !options.relative_displacement_tolerance.is_finite()
        || !(0. ..=0.1).contains(&options.relative_displacement_tolerance)
        || !options.absolute_old_force_tolerance_n.is_finite()
        || options.absolute_old_force_tolerance_n < 0.
        || !options.relative_old_force_tolerance.is_finite()
        || !(0. ..=0.1).contains(&options.relative_old_force_tolerance)
        || !options
            .absolute_interface_velocity_tolerance_m_s
            .is_finite()
        || options.absolute_interface_velocity_tolerance_m_s <= 0.
        || options
            .absolute_pressure_iteration_tolerance_pa
            .is_some_and(|v| !v.is_finite() || v <= 0.)
        || !options.absolute_energy_balance_tolerance_j.is_finite()
        || options.absolute_energy_balance_tolerance_j < 0.
        || !options.relative_energy_balance_tolerance.is_finite()
        || !(0. ..=0.1).contains(&options.relative_energy_balance_tolerance)
        || (options.absolute_energy_balance_tolerance_j == 0.
            && options.relative_energy_balance_tolerance == 0.)
        || options.maximum_sparse_work == 0
        || options.maximum_structural_cell_applications == 0
        || options.maximum_harmonic_cell_applications == 0
        || options.maximum_jacobian_subintervals == 0
        || options.maximum_jacobian_subintervals > 10_000_000
        || options.maximum_total_jacobian_subintervals == 0
    {
        return Err(Error::InvalidInput("FSI options or timestep"));
    }
    interface.admit_work(options.maximum_iterations)?;
    if (old_fluid.time_s() - old_solid.time_s()).abs()
        > 16.
            * f64::EPSILON
            * old_fluid
                .time_s()
                .abs()
                .max(old_solid.time_s().abs())
                .max(1.)
    {
        return Err(Error::InvalidInput("FSI old time mismatch"));
    }
    let old_model = old_fluid.model();
    let faces = old_model.traction_faces();
    if inputs.port_pressure_pa.len() != faces.len()
        || inputs.port_pressure_pa.iter().any(|p| !p.is_finite())
        || inputs
            .old_port_pressure_pa
            .is_some_and(|p| p.len() != faces.len() || p.iter().any(|v| !v.is_finite()))
        || (options.time_scheme == tetra_p2::TimeScheme::Midpoint
            && inputs.old_port_pressure_pa.is_none())
        || inputs.port_traction_offsets.is_some_and(|o| {
            [o.old_pa, o.endpoint_pa].iter().any(|v| {
                v.len() != faces.len() || v.iter().flatten().flatten().any(|x| !x.is_finite())
            })
        })
        || interface
            .fluid_faces()
            .iter()
            .any(|face| faces.contains(face))
    {
        return Err(Error::InvalidInput("FSI port/interface selection"));
    }
    check_vectors(inputs.fluid_body_force_n_m3, old_model.nodes_m().len())?;
    let solid_n = interface.structural_reference().vertices_m().len();
    check_vectors(inputs.old_external_solid_force_n, solid_n)?;
    check_vectors(inputs.new_external_solid_force_n, solid_n)?;
    let solve_count = match inputs.fluid_mode {
        Mode::Nonlinear(o) | Mode::Newton(o) | Mode::NewtonLineSearch(o) => o.maximum_solves,
        _ => 1,
    };
    let sparse_bound = (old_model.options().sparse.maximum_work as u64)
        .checked_mul(solve_count as u64)
        .and_then(|x| x.checked_mul(options.maximum_iterations as u64))
        .ok_or(Error::ResourceLimit("FSI sparse work"))?;
    let structural_bound = (old_solid.maximum_step_cell_applications() as u64)
        .checked_mul(options.maximum_iterations as u64)
        .ok_or(Error::ResourceLimit("FSI structural work"))?;
    let harmonic_bound = (options.harmonic.maximum_cell_applications as u64)
        .checked_mul(options.maximum_iterations as u64 + 1)
        .ok_or(Error::ResourceLimit("FSI harmonic work"))?;
    let jacobian_bound = (options.maximum_jacobian_subintervals as u64)
        .checked_mul(options.maximum_iterations as u64)
        .ok_or(Error::ResourceLimit("FSI Jacobian work"))?;
    if sparse_bound > options.maximum_sparse_work
        || structural_bound > options.maximum_structural_cell_applications
        || harmonic_bound > options.maximum_harmonic_cell_applications
        || jacobian_bound > options.maximum_total_jacobian_subintervals
    {
        return Err(Error::ResourceLimit("FSI admitted work"));
    }
    let old_config = solid_configuration(
        interface.structural_reference(),
        old_solid.displacement_m(),
        options.structural_mesh,
        &cancelled,
    )?;
    interface.check_geometry(old_model.mesh(), &old_config, &cancelled)?;
    let old_momentum = old_fluid
        .momentum_residual_n()
        .ok_or(Error::InvalidInput("P2 momentum residual required"))?;
    let mut objective_old_velocity = None;
    let old_reaction = if let FsiInterface::Objective(config) = &interface {
        let state = config
            .mortar
            .state(old_solid.displacement_m(), &cancelled)?;
        let reference = config.mortar.base().overlap().transfer.fluid_mesh();
        if old_model.mesh().vertices_m().len() != reference.vertices_m().len()
            || old_model.mesh().cells() != reference.cells()
        {
            return Err(Error::InvalidInput("objective FSI fluid topology"));
        }
        for (i, (&vertex, u)) in config
            .mortar
            .fluid_vertices()
            .iter()
            .zip(state.displacement_m())
            .enumerate()
        {
            if i % 4096 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            let old = old_model.mesh().vertices_m()[vertex];
            let p = reference.vertices_m()[vertex];
            let gap = std::array::from_fn::<_, 3, _>(|k| old[k] - p[k] - u[k]);
            let distance = gap[0].hypot(gap[1]).hypot(gap[2]);
            if !distance.is_finite() || distance > config.old_fluid_geometry_tolerance_m {
                return Err(Error::InvalidInput("objective FSI old fluid geometry"));
            }
        }
        let condensed =
            config
                .mortar
                .base()
                .condense_p2_reactions(old_model, old_momentum, &cancelled)?;
        let structural = if let Some(previous) = config.previous {
            if previous.structural_displacement_m().len() != old_solid.displacement_m().len()
                || previous.structural_velocity_m_s().len() != old_solid.velocity_m_s().len()
            {
                return Err(Error::InvalidInput("objective step history mismatch"));
            }
            for (i, ((u, old_u), (v, old_v))) in previous
                .structural_displacement_m()
                .iter()
                .zip(old_solid.displacement_m())
                .zip(
                    previous
                        .structural_velocity_m_s()
                        .iter()
                        .zip(old_solid.velocity_m_s()),
                )
                .enumerate()
            {
                if i % 4096 == 0 && cancelled() {
                    return Err(Error::Cancelled);
                }
                for k in 0..3 {
                    if (u[k] - old_u[k]).abs() > config.history_displacement_tolerance_m
                        || (v[k] - old_v[k]).abs() > config.history_velocity_tolerance_m_s
                    {
                        return Err(Error::InvalidInput("objective step history mismatch"));
                    }
                }
            }
            objective_old_velocity = Some(previous.wall_velocity_m_s().to_vec());
            previous.distribute_forces(&condensed.vertex_forces_n, &cancelled)?
        } else {
            objective_old_velocity =
                Some(state.velocity(old_solid.velocity_m_s(), &cancelled)?.values);
            state.distribute_forces(&condensed.vertex_forces_n, &cancelled)?
        };
        P2Reactions {
            fluid_nodes: condensed.nodes,
            fluid_on_structure_n: condensed.fluid_on_structure_n,
            structural_force_n: structural.values,
        }
    } else if let FsiInterface::ObjectiveMidpoint(config) = &interface {
        let state = config
            .mortar
            .state(old_solid.displacement_m(), &cancelled)?;
        let reference = config.mortar.base().overlap().transfer.fluid_mesh();
        if old_model.mesh().vertices_m().len() != reference.vertices_m().len()
            || old_model.mesh().cells() != reference.cells()
        {
            return Err(Error::InvalidInput("objective FSI fluid topology"));
        }
        for (i, (&vertex, u)) in config
            .mortar
            .fluid_vertices()
            .iter()
            .zip(state.displacement_m())
            .enumerate()
        {
            if i % 4096 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            let old = old_model.mesh().vertices_m()[vertex];
            let p = reference.vertices_m()[vertex];
            let gap = std::array::from_fn::<_, 3, _>(|k| old[k] - p[k] - u[k]);
            let distance = gap[0].hypot(gap[1]).hypot(gap[2]);
            if !distance.is_finite() || distance > config.options.old_fluid_geometry_tolerance_m {
                return Err(Error::InvalidInput("objective FSI old fluid geometry"));
            }
        }
        let condensed =
            config
                .mortar
                .base()
                .condense_p2_reactions(old_model, old_momentum, &cancelled)?;
        let structural_force_n = if let Some(previous) = config.previous {
            if !previous.step.belongs_to(config.mortar)
                || (previous.endpoint_time_s - old_solid.time_s()).abs()
                    > 16.
                        * f64::EPSILON
                        * previous
                            .endpoint_time_s
                            .abs()
                            .max(old_solid.time_s().abs())
                            .max(1.)
                || previous.step.structural_displacement_m().len()
                    != old_solid.displacement_m().len()
                || previous.step.structural_endpoint_velocity_m_s().len()
                    != old_solid.velocity_m_s().len()
                || previous.endpoint_structural_force_n.len() != old_solid.force_n().len()
                || previous.endpoint_fluid_residual_n.len() != old_momentum.len()
            {
                return Err(Error::InvalidInput(
                    "objective midpoint FSI history mismatch",
                ));
            }
            for (i, ((u, old_u), (v, old_v))) in previous
                .step
                .structural_displacement_m()
                .iter()
                .zip(old_solid.displacement_m())
                .zip(
                    previous
                        .step
                        .structural_endpoint_velocity_m_s()
                        .iter()
                        .zip(old_solid.velocity_m_s()),
                )
                .enumerate()
            {
                if i % 4096 == 0 && cancelled() {
                    return Err(Error::Cancelled);
                }
                for k in 0..3 {
                    if (u[k] - old_u[k]).abs() > config.options.history_displacement_tolerance_m
                        || (v[k] - old_v[k]).abs() > config.options.history_velocity_tolerance_m_s
                    {
                        return Err(Error::InvalidInput(
                            "objective midpoint FSI history mismatch",
                        ));
                    }
                }
            }
            let mut error = 0f64;
            let mut scale = 0f64;
            for (i, (a, b)) in previous
                .endpoint_fluid_residual_n
                .iter()
                .zip(old_momentum)
                .enumerate()
            {
                if i % 4096 == 0 && cancelled() {
                    return Err(Error::Cancelled);
                }
                for k in 0..3 {
                    error = error.max((a[k] - b[k]).abs());
                    scale = scale.max(a[k].abs()).max(b[k].abs());
                }
            }
            if !error.is_finite()
                || !scale.is_finite()
                || error
                    > options
                        .absolute_old_force_tolerance_n
                        .max(options.relative_old_force_tolerance * scale)
            {
                return Err(Error::InvalidInput(
                    "objective midpoint FSI fluid history mismatch",
                ));
            }
            objective_old_velocity = Some(previous.step.wall_endpoint_velocity_m_s().to_vec());
            previous.endpoint_structural_force_n.clone()
        } else {
            objective_old_velocity =
                Some(state.velocity(old_solid.velocity_m_s(), &cancelled)?.values);
            state
                .distribute_forces(&condensed.vertex_forces_n, &cancelled)?
                .values
        };
        P2Reactions {
            fluid_nodes: condensed.nodes,
            fluid_on_structure_n: condensed.fluid_on_structure_n,
            structural_force_n,
        }
    } else {
        interface.reactions(old_model, old_momentum, &cancelled)?
    };
    let old_load = &old_reaction.structural_force_n;
    let mut old_residual = 0f64;
    let mut old_scale = 0f64;
    for ((load, external), actual) in old_load
        .iter()
        .zip(inputs.old_external_solid_force_n)
        .zip(old_solid.force_n())
    {
        for ((&load, &external), &actual) in load.iter().zip(external).zip(actual) {
            let expected = load + external;
            if !expected.is_finite() {
                return Err(Error::Numerical("FSI old load overflow"));
            }
            old_residual = old_residual.max((actual - expected).abs());
            old_scale = old_scale.max(actual.abs()).max(expected.abs());
        }
    }
    if old_residual
        > options
            .absolute_old_force_tolerance_n
            .max(options.relative_old_force_tolerance * old_scale)
    {
        return Err(Error::InvalidInput("FSI inconsistent old structural force"));
    }
    let old_fluid_kinetic = old_model.kinetic_energy_j(old_fluid, &cancelled)?;
    let fluid_n = old_model.mesh().vertices_m().len();
    check_vectors(inputs.other_fluid_increment_m, fluid_n)?;
    let mapped_old_velocity = if let Some(values) = objective_old_velocity {
        values
    } else {
        interface.interpolate(old_solid.velocity_m_s(), &cancelled)?
    };
    let mut initial_boundary_displacement = inputs.other_fluid_increment_m.to_vec();
    let mut expected_initial_p2 = vec![[f64::NAN; 3]; old_model.nodes_m().len()];
    for (i, &v) in interface.fluid_vertices().iter().enumerate() {
        expected_initial_p2[v] = mapped_old_velocity[i];
        for k in 0..3 {
            initial_boundary_displacement[v][k] = mapped_old_velocity[i][k] * dt;
        }
    }
    for face in interface.fluid_faces() {
        let nodes = old_model.boundary_face_velocity_nodes(face)?;
        for (i, (a, b)) in [(0, 1), (0, 2), (1, 2)].into_iter().enumerate() {
            expected_initial_p2[nodes[3 + i]] = std::array::from_fn(|k| {
                (expected_initial_p2[nodes[a]][k] + expected_initial_p2[nodes[b]][k]) * 0.5
            });
        }
    }
    let mut initial_wall_mismatch = 0f64;
    for &node in &old_reaction.fluid_nodes {
        for (a, b) in expected_initial_p2[node]
            .iter()
            .zip(old_fluid.velocity_m_s()[node])
        {
            if !a.is_finite() {
                return Err(Error::Numerical("FSI initial interface mapping"));
            }
            initial_wall_mismatch = initial_wall_mismatch.max((a - b).abs());
        }
    }
    if !initial_wall_mismatch.is_finite()
        || initial_wall_mismatch > options.absolute_interface_velocity_tolerance_m_s
    {
        return Err(Error::InvalidInput(
            "FSI initial interface velocity mismatch",
        ));
    }
    let mut old_flux = 0.;
    let mut old_abs_flux = 0.;
    for face in 0..old_model.mesh().boundary_faces().len() {
        if face % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let q = old_model.boundary_face_flux_m3_s(old_fluid, face)?;
        old_flux += q;
        old_abs_flux += q.abs();
    }
    let old_flux_tolerance = old_model.options().absolute_boundary_flux_tolerance_m3_s
        + old_model.options().relative_boundary_flux_tolerance * old_abs_flux;
    if !old_flux.is_finite() || !old_flux_tolerance.is_finite() {
        return Err(Error::Numerical("FSI initial boundary flux"));
    }
    if old_flux.abs() > old_flux_tolerance {
        return Err(Error::InvalidInput("FSI initial boundary flux"));
    }
    let initial_extension = tetra_harmonic::extend(
        old_model.mesh(),
        &initial_boundary_displacement,
        options.harmonic,
        &cancelled,
    )?;
    let initial_mesh_velocity: Vec<[f64; 3]> = initial_extension
        .displacement_m
        .iter()
        .map(|v| v.map(|x| x / dt))
        .collect();
    let mut initial_mesh_p2 = vec![[f64::NAN; 3]; old_model.nodes_m().len()];
    initial_mesh_p2[..fluid_n].copy_from_slice(&initial_mesh_velocity);
    for (cell, vertices) in old_model.mesh().cells().iter().enumerate() {
        if cell % 1024 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let nodes = old_model
            .cell_velocity_nodes(cell)
            .ok_or(Error::InvalidInput("FSI initial P2 cell"))?;
        for (i, (a, b)) in [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)]
            .into_iter()
            .enumerate()
        {
            let va = initial_mesh_velocity[vertices[a] as usize];
            let vb = initial_mesh_velocity[vertices[b] as usize];
            initial_mesh_p2[nodes[4 + i]] = std::array::from_fn(|k| 0.5 * va[k] + 0.5 * vb[k]);
        }
    }
    let mut initial_boundary_mismatch = 0f64;
    for &node in old_model.boundary_nodes() {
        for (&expected, &actual) in initial_mesh_p2[node]
            .iter()
            .zip(&old_fluid.velocity_m_s()[node])
        {
            if !expected.is_finite() {
                return Err(Error::Numerical("FSI initial P2 mesh velocity"));
            }
            initial_boundary_mismatch = initial_boundary_mismatch.max((expected - actual).abs());
        }
    }
    if !initial_boundary_mismatch.is_finite()
        || initial_boundary_mismatch > options.absolute_interface_velocity_tolerance_m_s
    {
        return Err(Error::InvalidInput(
            "FSI initial boundary velocity mismatch",
        ));
    }
    let mut guess = old_solid.displacement_m().to_vec();
    for (d, v) in guess.iter_mut().zip(old_solid.velocity_m_s()) {
        for k in 0..3 {
            d[k] += dt * v[k];
        }
    }
    if guess.iter().flatten().any(|x| !x.is_finite()) {
        return Err(Error::Numerical("FSI displacement predictor"));
    }
    let mut relaxation = RelaxationState::new(options.relaxation);
    if let Some(history) = reusable_history.as_deref() {
        relaxation.multisecant = history.clone();
        relaxation.multisecant.begin_window();
    }
    let mut previous_pressure: Option<Vec<f64>> = None;
    let mut previous_fluid_guess: Option<(Vec<[f64; 3]>, Vec<f64>)> = None;
    let mut dense_fallback_solves = 0usize;
    let mut newton_line_search_backtracks = 0usize;
    let mut newton_picard_fallbacks = 0usize;
    for iteration in 1..=options.maximum_iterations {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let objective_step = if let FsiInterface::Objective(config) = &interface {
            Some(if let Some(previous) = config.previous {
                config.mortar.continue_newmark_step_with_state(
                    previous,
                    old_solid.displacement_m(),
                    old_solid.velocity_m_s(),
                    &guess,
                    dt,
                    config.history_displacement_tolerance_m,
                    config.history_velocity_tolerance_m_s,
                    config.step,
                    &cancelled,
                )?
            } else {
                config.mortar.newmark_step(
                    old_solid.displacement_m(),
                    &guess,
                    old_solid.velocity_m_s(),
                    dt,
                    config.step,
                    &cancelled,
                )?
            })
        } else {
            None
        };
        let midpoint_step = if let FsiInterface::ObjectiveMidpoint(config) = &interface {
            Some(if let Some(previous) = config.previous {
                config.mortar.continue_midpoint_step_with_state(
                    &previous.step,
                    old_solid.displacement_m(),
                    &guess,
                    old_solid.velocity_m_s(),
                    dt,
                    config.options.history_displacement_tolerance_m,
                    config.options.history_velocity_tolerance_m_s,
                    config.options.step,
                    &cancelled,
                )?
            } else {
                config.mortar.midpoint_step(
                    old_solid.displacement_m(),
                    &guess,
                    old_solid.velocity_m_s(),
                    dt,
                    config.options.step,
                    &cancelled,
                )?
            })
        } else {
            None
        };
        let objective_mortar = match &interface {
            FsiInterface::Objective(config) => Some(config.mortar),
            FsiInterface::ObjectiveMidpoint(config) => Some(config.mortar),
            _ => None,
        };
        let prescribed = if let Some(mortar) = objective_mortar {
            if inputs.other_fluid_increment_m.len() != old_model.mesh().vertices_m().len()
                || inputs
                    .other_fluid_increment_m
                    .iter()
                    .flatten()
                    .any(|v| !v.is_finite())
            {
                return Err(Error::InvalidInput("fluid boundary increment"));
            }
            let before = mortar.state(old_solid.displacement_m(), &cancelled)?;
            let after = if let Some(step) = &objective_step {
                step.endpoint().displacement_m()
            } else {
                midpoint_step
                    .as_ref()
                    .expect("objective midpoint step")
                    .secant()
                    .end()
                    .displacement_m()
            };
            let mut result = inputs.other_fluid_increment_m.to_vec();
            for (i, &vertex) in mortar.fluid_vertices().iter().enumerate() {
                if i % 4096 == 0 && cancelled() {
                    return Err(Error::Cancelled);
                }
                for k in 0..3 {
                    result[vertex][k] = after[i][k] - before.displacement_m()[i][k];
                    if !result[vertex][k].is_finite() {
                        return Err(Error::Numerical("interface motion overflow"));
                    }
                }
            }
            result
        } else {
            interface.boundary_increment(
                old_solid.displacement_m(),
                &guess,
                inputs.other_fluid_increment_m,
                &cancelled,
            )?
        };
        let extended =
            tetra_harmonic::extend(old_model.mesh(), &prescribed, options.harmonic, &cancelled)?;
        let motion = Kinematics::new_quadratic(
            old_model.mesh(),
            &extended.displacement_m,
            &initial_mesh_velocity,
            dt,
            options.ale,
            options.maximum_jacobian_subintervals,
            &cancelled,
        )?;
        let solid_guess = solid_configuration(
            interface.structural_reference(),
            &guess,
            options.structural_mesh,
            &cancelled,
        )?;
        interface.check_geometry(motion.endpoint_mesh(), &solid_guess, &cancelled)?;
        let model = Model::new(
            motion.endpoint_mesh(),
            old_model.gauge_vertex(),
            old_model.options(),
            &cancelled,
        )?;
        let model = if faces.is_empty() {
            model
        } else {
            model.with_traction_faces(faces, &cancelled)?
        }
        .with_kinetic_pressure_faces(old_model.kinetic_pressure_faces(), &cancelled)?
        .with_backflow_stabilization(
            old_model.backflow_faces(),
            old_model.backflow_coefficient(),
            &cancelled,
        )?;
        for cell in 0..old_model.mesh().cells().len() {
            if cell % 1024 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            if old_model.cell_velocity_nodes(cell) != model.cell_velocity_nodes(cell) {
                return Err(Error::InvalidInput("FSI P2 node identity changed"));
            }
        }
        if inputs.port_traction_offsets.is_some()
            && faces.iter().any(|&i| {
                old_model.mesh().boundary_faces()[i].vertices()
                    != model.mesh().boundary_faces()[i].vertices()
            })
        {
            return Err(Error::InvalidInput(
                "FSI port traction node identity changed",
            ));
        }
        let w_end = motion.p2_mesh_velocity(&model, &cancelled)?;
        let w = if options.time_scheme == tetra_p2::TimeScheme::Midpoint {
            motion.p2_midpoint_mesh_velocity(&model, &cancelled)?
        } else {
            w_end.clone()
        };
        let boundary: Vec<_> = model.boundary_nodes().iter().map(|&i| w_end[i]).collect();
        let port_traction: Vec<_> = faces
            .iter()
            .zip(inputs.port_pressure_pa)
            .enumerate()
            .map(|(j, (&i, &p))| {
                let p = if options.time_scheme == tetra_p2::TimeScheme::Midpoint {
                    0.5 * (p + inputs
                        .old_port_pressure_pa
                        .expect("validated midpoint pressure")[j])
                } else {
                    p
                };
                model.mesh().boundary_faces()[i]
                    .outward_normal()
                    .map(|v| -p * v)
            })
            .collect();
        let quadratic_traction = inputs.port_traction_offsets.map(|offsets| {
            port_traction
                .iter()
                .enumerate()
                .map(|(j, base)| {
                    std::array::from_fn(|node| {
                        std::array::from_fn(|axis| {
                            let extra = if options.time_scheme == tetra_p2::TimeScheme::Midpoint {
                                0.5 * offsets.old_pa[j][node][axis]
                                    + 0.5 * offsets.endpoint_pa[j][node][axis]
                            } else {
                                offsets.endpoint_pa[j][node][axis]
                            };
                            base[axis] + extra
                        })
                    })
                })
                .collect::<Vec<[[f64; 3]; 6]>>()
        });
        let boundary_traction = quadratic_traction
            .as_ref()
            .map_or(tetra_p2::BoundaryTraction::Constant(&port_traction), |v| {
                tetra_p2::BoundaryTraction::Quadratic(v)
            });
        let fluid_inputs = FluidInputs {
            boundary_velocity: &boundary,
            body_force: inputs.fluid_body_force_n_m3,
        };
        let fluid_trial = if options.time_scheme == tetra_p2::TimeScheme::Midpoint {
            motion.trial_p2_midpoint_with_boundary_traction(
                &model,
                old_fluid,
                fluid_inputs,
                boundary_traction,
                inputs.fluid_mode,
                &cancelled,
            )?
        } else if let Some((velocity, pressure)) = &previous_fluid_guess {
            motion.trial_p2_stokes_with_initial_guess(
                &model,
                old_fluid,
                fluid_inputs,
                boundary_traction,
                tetra_p2::LinearGuess {
                    velocity_m_s: velocity,
                    pressure_pa: pressure,
                },
                &cancelled,
            )?
        } else {
            motion.trial_p2_with_boundary_traction(
                &model,
                old_fluid,
                fluid_inputs,
                boundary_traction,
                inputs.fluid_mode,
                &cancelled,
            )?
        };
        if reuse_fluid_guess {
            previous_fluid_guess = Some((
                fluid_trial.state().velocity_m_s().to_vec(),
                fluid_trial.state().pressure_pa().to_vec(),
            ));
        }
        let pressure_iteration_change =
            if options.absolute_pressure_iteration_tolerance_pa.is_some() {
                let current = fluid_trial.state().pressure_pa();
                let mut change = None;
                if let Some(previous) = &previous_pressure {
                    if previous.len() != current.len() {
                        return Err(Error::InvalidInput("FSI pressure node identity changed"));
                    }
                    let mut max_change = 0f64;
                    for (i, (&a, &b)) in current.iter().zip(previous).enumerate() {
                        if i % 4096 == 0 && cancelled() {
                            return Err(Error::Cancelled);
                        }
                        let delta = (a - b).abs();
                        if !delta.is_finite() {
                            return Err(Error::Numerical("FSI pressure iterate change"));
                        }
                        max_change = max_change.max(delta);
                    }
                    change = Some(max_change);
                }
                previous_pressure = Some(current.to_vec());
                change
            } else {
                None
            };
        dense_fallback_solves = dense_fallback_solves
            .checked_add(fluid_trial.diagnostics().dense_fallback_solves)
            .ok_or(Error::ResourceLimit("FSI dense fallback count"))?;
        newton_line_search_backtracks = newton_line_search_backtracks
            .checked_add(fluid_trial.diagnostics().newton_line_search_backtracks)
            .ok_or(Error::ResourceLimit("FSI Newton backtrack count"))?;
        newton_picard_fallbacks = newton_picard_fallbacks
            .checked_add(fluid_trial.diagnostics().newton_picard_fallbacks)
            .ok_or(Error::ResourceLimit("FSI Newton fallback count"))?;
        let reaction = if let FsiInterface::Objective(config) = &interface {
            let condensed = config.mortar.base().condense_p2_reactions(
                &model,
                fluid_trial.stage_momentum_residual_n(),
                &cancelled,
            )?;
            let structural = objective_step
                .as_ref()
                .expect("objective step")
                .distribute_forces(&condensed.vertex_forces_n, &cancelled)?;
            P2Reactions {
                fluid_nodes: condensed.nodes,
                fluid_on_structure_n: condensed.fluid_on_structure_n,
                structural_force_n: structural.values,
            }
        } else if let FsiInterface::ObjectiveMidpoint(config) = &interface {
            let condensed = config.mortar.base().condense_p2_reactions(
                &model,
                fluid_trial.stage_momentum_residual_n(),
                &cancelled,
            )?;
            let structural = midpoint_step
                .as_ref()
                .expect("objective midpoint step")
                .distribute_forces(&condensed.vertex_forces_n, config.options.force, &cancelled)?;
            check_midpoint_solver_moment(
                config.mortar,
                &model,
                &guess,
                &condensed.vertex_forces_n,
                &structural.structural.values,
                config.options.force,
                &cancelled,
            )?;
            P2Reactions {
                fluid_nodes: condensed.nodes,
                fluid_on_structure_n: condensed.fluid_on_structure_n,
                structural_force_n: structural.structural.values,
            }
        } else {
            interface.reactions(&model, fluid_trial.stage_momentum_residual_n(), &cancelled)?
        };
        let stage_load = &reaction.structural_force_n;
        let endpoint_load: Vec<[f64; 3]> = stage_load
            .iter()
            .zip(old_load)
            .map(|(stage, old)| {
                std::array::from_fn(|k| {
                    if options.time_scheme == tetra_p2::TimeScheme::Midpoint {
                        2. * stage[k] - old[k]
                    } else {
                        stage[k]
                    }
                })
            })
            .collect();
        let total: Vec<[f64; 3]> = endpoint_load
            .iter()
            .zip(inputs.new_external_solid_force_n)
            .map(|(a, b)| std::array::from_fn(|k| a[k] + b[k]))
            .collect();
        check_vectors(&total, solid_n)?;
        let mut report_solid = |diagnostics| match observe_solid.as_deref_mut() {
            Some(observer) => observer(diagnostics),
            None => Ok(()),
        };
        let (candidate, energy_residual) = old_solid.advance(
            dt,
            &total,
            options.structural_acceptance,
            iteration,
            &mut report_solid,
            &cancelled,
        )?;
        let mut residual = 0f64;
        for (a, b) in candidate.displacement_m().iter().zip(&guess) {
            for k in 0..3 {
                residual = residual.max((a[k] - b[k]).abs());
            }
        }
        let scale = max_norm(candidate.displacement_m()).max(max_norm(&guess));
        let tolerance = options
            .absolute_displacement_tolerance_m
            .max(options.relative_displacement_tolerance * scale);
        if !residual.is_finite() || !tolerance.is_finite() {
            return Err(Error::Numerical("FSI displacement residual"));
        }
        if residual <= tolerance {
            let actual_solid = solid_configuration(
                interface.structural_reference(),
                candidate.displacement_m(),
                options.structural_mesh,
                &cancelled,
            )?;
            // The accepted solid and fluid meshes must still match, not just
            // the intermediate fixed-point guess.
            match interface.check_geometry(motion.endpoint_mesh(), &actual_solid, &cancelled) {
                Ok(_) => {}
                Err(Error::InvalidInput(
                    "surface transfer reference gap" | "mortar current gap",
                )) => {
                    if let Some(observe) = observe.as_deref_mut() {
                        observe(IterationObservation {
                            iteration,
                            guess_displacement_m: &guess,
                            candidate_displacement_m: candidate.displacement_m(),
                            pressure_pa: fluid_trial.state().pressure_pa(),
                            pressure_iteration_change_pa: pressure_iteration_change,
                            fluid_sparse_iterations: fluid_trial.diagnostics().sparse_iterations,
                            displacement_residual_m: residual,
                            displacement_tolerance_m: tolerance,
                            wall_velocity_mismatch_m_s: None,
                            objective_corrected: objective_step
                                .as_ref()
                                .map(|s| s.diagnostics().corrected),
                            objective_correction_gain: objective_step
                                .as_ref()
                                .map(|s| s.diagnostics().correction_gain),
                            objective_mismatch_before_m_s: objective_step
                                .as_ref()
                                .map(|s| s.diagnostics().mismatch_before_m_s),
                            relaxation_factor: relaxation.factor,
                            check: IterationCheck::Geometry,
                        })?;
                    }
                    relaxation.advance(
                        &mut guess,
                        candidate.displacement_m(),
                        options.relaxation_strategy,
                        &cancelled,
                    )?;
                    continue;
                }
                Err(error) => return Err(error),
            }
            let wall_velocity = if let Some(step) = &objective_step {
                step.velocity(candidate.velocity_m_s(), &cancelled)?.values
            } else if let Some(step) = &midpoint_step {
                let stage_velocity: Vec<[f64; 3]> = candidate
                    .velocity_m_s()
                    .iter()
                    .zip(old_solid.velocity_m_s())
                    .map(|(a, b)| std::array::from_fn(|k| 0.5 * (a[k] + b[k])))
                    .collect();
                let stage = step.secant().velocity(&stage_velocity, &cancelled)?.values;
                stage
                    .iter()
                    .zip(step.wall_stage_velocity_m_s())
                    .zip(step.wall_endpoint_velocity_m_s())
                    .map(|((mapped, old_stage), old_endpoint)| {
                        std::array::from_fn(|k| {
                            2. * mapped[k] - (2. * old_stage[k] - old_endpoint[k])
                        })
                    })
                    .collect()
            } else {
                interface.interpolate(candidate.velocity_m_s(), &cancelled)?
            };
            let mut wall_mismatch = 0f64;
            for (i, &v) in interface.fluid_vertices().iter().enumerate() {
                for (&a, &b) in wall_velocity[i]
                    .iter()
                    .zip(&motion.vertex_velocity_m_s()[v])
                {
                    wall_mismatch = wall_mismatch.max((a - b).abs());
                }
            }
            if !wall_mismatch.is_finite() {
                return Err(Error::Numerical("FSI wall velocity mismatch"));
            }
            if wall_mismatch > options.absolute_interface_velocity_tolerance_m_s {
                if let Some(observe) = observe.as_deref_mut() {
                    observe(IterationObservation {
                        iteration,
                        guess_displacement_m: &guess,
                        candidate_displacement_m: candidate.displacement_m(),
                        pressure_pa: fluid_trial.state().pressure_pa(),
                        pressure_iteration_change_pa: pressure_iteration_change,
                        fluid_sparse_iterations: fluid_trial.diagnostics().sparse_iterations,
                        displacement_residual_m: residual,
                        displacement_tolerance_m: tolerance,
                        wall_velocity_mismatch_m_s: Some(wall_mismatch),
                        objective_corrected: objective_step
                            .as_ref()
                            .map(|s| s.diagnostics().corrected),
                        objective_correction_gain: objective_step
                            .as_ref()
                            .map(|s| s.diagnostics().correction_gain),
                        objective_mismatch_before_m_s: objective_step
                            .as_ref()
                            .map(|s| s.diagnostics().mismatch_before_m_s),
                        relaxation_factor: relaxation.factor,
                        check: IterationCheck::WallVelocity,
                    })?;
                }
                relaxation.advance(
                    &mut guess,
                    candidate.displacement_m(),
                    options.relaxation_strategy,
                    &cancelled,
                )?;
                continue;
            }
            if options
                .absolute_pressure_iteration_tolerance_pa
                .is_some_and(|limit| pressure_iteration_change.is_none_or(|change| change > limit))
            {
                if let Some(observe) = observe.as_deref_mut() {
                    observe(IterationObservation {
                        iteration,
                        guess_displacement_m: &guess,
                        candidate_displacement_m: candidate.displacement_m(),
                        pressure_pa: fluid_trial.state().pressure_pa(),
                        pressure_iteration_change_pa: pressure_iteration_change,
                        fluid_sparse_iterations: fluid_trial.diagnostics().sparse_iterations,
                        displacement_residual_m: residual,
                        displacement_tolerance_m: tolerance,
                        wall_velocity_mismatch_m_s: Some(wall_mismatch),
                        objective_corrected: objective_step
                            .as_ref()
                            .map(|s| s.diagnostics().corrected),
                        objective_correction_gain: objective_step
                            .as_ref()
                            .map(|s| s.diagnostics().correction_gain),
                        objective_mismatch_before_m_s: objective_step
                            .as_ref()
                            .map(|s| s.diagnostics().mismatch_before_m_s),
                        relaxation_factor: relaxation.factor,
                        check: IterationCheck::PressureIteration,
                    })?;
                }
                relaxation.advance(
                    &mut guess,
                    candidate.displacement_m(),
                    options.relaxation_strategy,
                    &cancelled,
                )?;
                continue;
            }
            if let Some(observe) = observe.as_deref_mut() {
                observe(IterationObservation {
                    iteration,
                    guess_displacement_m: &guess,
                    candidate_displacement_m: candidate.displacement_m(),
                    pressure_pa: fluid_trial.state().pressure_pa(),
                    pressure_iteration_change_pa: pressure_iteration_change,
                    fluid_sparse_iterations: fluid_trial.diagnostics().sparse_iterations,
                    displacement_residual_m: residual,
                    displacement_tolerance_m: tolerance,
                    wall_velocity_mismatch_m_s: Some(wall_mismatch),
                    objective_corrected: objective_step.as_ref().map(|s| s.diagnostics().corrected),
                    objective_correction_gain: objective_step
                        .as_ref()
                        .map(|s| s.diagnostics().correction_gain),
                    objective_mismatch_before_m_s: objective_step
                        .as_ref()
                        .map(|s| s.diagnostics().mismatch_before_m_s),
                    relaxation_factor: relaxation.factor,
                    check: IterationCheck::KinematicsPassed,
                })?;
            }
            let mesh_power: f64 = reaction
                .fluid_nodes
                .iter()
                .zip(&reaction.fluid_on_structure_n)
                .map(|(&i, f)| f.iter().zip(w[i]).map(|(a, b)| a * b).sum::<f64>())
                .sum();
            let fluid_power: f64 = reaction
                .fluid_nodes
                .iter()
                .zip(&reaction.fluid_on_structure_n)
                .map(|(&i, f)| {
                    f.iter()
                        .zip(fluid_trial.stage_velocity_m_s()[i])
                        .map(|(a, b)| a * b)
                        .sum::<f64>()
                })
                .sum();
            let solid_power: f64 = stage_load
                .iter()
                .zip(&guess)
                .zip(old_solid.displacement_m())
                .zip(old_solid.velocity_m_s())
                .map(|(((f, x), old), old_v)| {
                    f.iter()
                        .zip(x)
                        .zip(old)
                        .zip(old_v)
                        .map(|(((f, x), old), v)| {
                            f * if options.time_scheme == tetra_p2::TimeScheme::Midpoint {
                                (x - old) / dt
                            } else {
                                2. * (x - old) / dt - v
                            }
                        })
                        .sum::<f64>()
                })
                .sum();
            let power_residual = solid_power - mesh_power;
            if !power_residual.is_finite() {
                return Err(Error::Numerical("FSI interface power"));
            }
            interface.check_power(mesh_power, solid_power)?;
            let structural_interface_work: f64 = old_load
                .iter()
                .zip(&endpoint_load)
                .zip(candidate.displacement_m())
                .zip(old_solid.displacement_m())
                .map(|(((a, b), next), old)| {
                    a.iter()
                        .zip(b)
                        .zip(next)
                        .zip(old)
                        .map(|(((&a, &b), &next), &old)| 0.5 * (a + b) * (next - old))
                        .sum::<f64>()
                })
                .sum();
            let fluid_endpoint_work = dt * fluid_power;
            let temporal_work_mismatch = fluid_endpoint_work - structural_interface_work;
            let fluid_energy = fluid_trial.energy_diagnostics();
            let old_solid_energy = old_solid.kinetic_energy_j() + old_solid.strain_energy_j();
            let new_solid_energy = candidate.kinetic_energy_j() + candidate.strain_energy_j();
            let mesh_transport = fluid_energy.old_kinetic_on_current_mesh_j - old_fluid_kinetic;
            let mut is_fixed = vec![false; model.nodes_m().len()];
            let mut is_interface = vec![false; model.nodes_m().len()];
            for &i in model.boundary_nodes() {
                is_fixed[i] = true;
            }
            for &i in &reaction.fluid_nodes {
                is_interface[i] = true;
            }
            let full_residual = fluid_trial.stage_momentum_residual_n();
            let mut noninterface_power = 0.;
            let mut free_residual_power = 0.;
            for i in 0..model.nodes_m().len() {
                let power: f64 = full_residual[i]
                    .iter()
                    .zip(fluid_trial.stage_velocity_m_s()[i])
                    .map(|(a, b)| a * b)
                    .sum();
                if !is_fixed[i] {
                    free_residual_power += power;
                } else if !is_interface[i] {
                    noninterface_power += power;
                }
            }
            let other_reaction_power = noninterface_power + free_residual_power;
            let external_solid_work: f64 = inputs
                .old_external_solid_force_n
                .iter()
                .zip(inputs.new_external_solid_force_n)
                .zip(candidate.displacement_m())
                .zip(old_solid.displacement_m())
                .map(|(((a, b), next), old)| {
                    a.iter()
                        .zip(b)
                        .zip(next)
                        .zip(old)
                        .map(|(((&a, &b), &next), &old)| 0.5 * (a + b) * (next - old))
                        .sum::<f64>()
                })
                .sum();
            let active_solid_work = candidate.active_work_j();
            let terms = [
                fluid_energy.new_kinetic_j - old_fluid_kinetic,
                new_solid_energy - old_solid_energy,
                fluid_energy.backward_euler_dissipation_j,
                dt * fluid_energy.viscous_power_w,
                dt * fluid_energy.convection_power_w,
                dt * fluid_energy.pressure_power_w,
                -dt * fluid_energy.body_force_power_w,
                -dt * fluid_energy.traction_power_w,
                -dt * other_reaction_power,
                -mesh_transport,
                -external_solid_work,
                -active_solid_work.unwrap_or(0.),
                temporal_work_mismatch,
            ];
            let balance_residual: f64 = terms.iter().sum();
            let balance_scale: f64 = terms.iter().map(|x| x.abs()).sum();
            let balance_tolerance = options.absolute_energy_balance_tolerance_j
                + options.relative_energy_balance_tolerance * balance_scale;
            if [balance_residual, balance_scale, balance_tolerance]
                .iter()
                .any(|v| !v.is_finite())
                || balance_residual.abs() > balance_tolerance
            {
                return Err(Error::Numerical("FSI discrete energy balance"));
            }
            let energy = CoupledEnergyDiagnostics {
                fluid: fluid_energy,
                old_fluid_kinetic_j: old_fluid_kinetic,
                old_solid_energy_j: old_solid_energy,
                new_solid_energy_j: new_solid_energy,
                old_field_mesh_transport_j: mesh_transport,
                other_fluid_reaction_power_w: other_reaction_power,
                noninterface_constraint_power_w: noninterface_power,
                free_momentum_residual_power_w: free_residual_power,
                external_solid_work_j: external_solid_work,
                active_solid_work_j: active_solid_work,
                balance_residual_j: balance_residual,
                balance_scale_j: balance_scale,
            };
            let mut boundary_exchange = Vec::with_capacity(model.mesh().boundary_faces().len());
            for (face, &swept) in motion.boundary_face_swept_volume_m3().iter().enumerate() {
                if face % 4096 == 0 && cancelled() {
                    return Err(Error::Cancelled);
                }
                let q0 = old_model.boundary_face_flux_m3_s(old_fluid, face)?;
                let q = model.boundary_face_flux_m3_s(fluid_trial.state(), face)?;
                let relative_volume = 0.5 * dt * (q0 + q) - swept;
                if !relative_volume.is_finite() {
                    return Err(Error::Numerical("FSI boundary volume exchange"));
                }
                boundary_exchange.push(BoundaryExchange {
                    face,
                    initial_fluid_flux_m3_s: q0,
                    endpoint_fluid_flux_m3_s: q,
                    swept_mesh_volume_m3: swept,
                    relative_volume_m3: relative_volume,
                });
            }
            let volume_balance = motion.final_volume_m3() - motion.initial_volume_m3()
                + boundary_exchange
                    .iter()
                    .map(|v| v.relative_volume_m3)
                    .sum::<f64>();
            let port_relative_volume: f64 = faces
                .iter()
                .map(|&i| boundary_exchange[i].relative_volume_m3)
                .sum();
            let port_volume_balance =
                motion.final_volume_m3() - motion.initial_volume_m3() + port_relative_volume;
            let endpoint_port_volume_balance = motion.final_volume_m3()
                - motion.initial_volume_m3()
                + faces
                    .iter()
                    .map(|&i| {
                        dt * boundary_exchange[i].endpoint_fluid_flux_m3_s
                            - boundary_exchange[i].swept_mesh_volume_m3
                    })
                    .sum::<f64>();
            if [
                structural_interface_work,
                fluid_endpoint_work,
                temporal_work_mismatch,
                volume_balance,
                port_relative_volume,
                port_volume_balance,
                endpoint_port_volume_balance,
            ]
            .iter()
            .any(|v| !v.is_finite())
            {
                return Err(Error::Numerical("FSI interface ledger"));
            }
            let diagnostics = Diagnostics {
                iterations: iteration,
                displacement_residual_m: residual,
                pressure_iteration_change_pa: pressure_iteration_change,
                relaxation_updates: relaxation.updates,
                last_relaxation_factor: (relaxation.updates > 0).then_some(relaxation.factor),
                aitken_updates: relaxation.aitken_updates,
                old_force_residual_n: old_residual,
                solid_energy_residual_j: energy_residual,
                fluid: fluid_trial.diagnostics(),
                dense_fallback_solves,
                newton_line_search_backtracks,
                newton_picard_fallbacks,
                minimum_mesh_jacobian_ratio: motion.minimum_jacobian_ratio(),
                swept_volume_m3: motion.swept_volume_m3(),
                initial_wall_velocity_mismatch_m_s: initial_wall_mismatch,
                initial_boundary_velocity_mismatch_m_s: initial_boundary_mismatch,
                endpoint_wall_velocity_mismatch_m_s: wall_mismatch,
                interface_power_residual_w: power_residual,
                relative_volume_balance_error_m3: volume_balance,
                port_relative_volume_m3: port_relative_volume,
                port_volume_balance_error_m3: port_volume_balance,
                endpoint_port_volume_balance_error_m3: endpoint_port_volume_balance,
                structural_interface_work_j: structural_interface_work,
                fluid_interface_work_j: fluid_endpoint_work,
                temporal_interface_work_mismatch_j: temporal_work_mismatch,
                energy,
            };
            let velocity = fluid_trial.state().velocity_m_s().to_vec();
            let pressure = fluid_trial.state().pressure_pa().to_vec();
            let stage_velocity_m_s = fluid_trial.stage_velocity_m_s().to_vec();
            let stage_pressure_pa = fluid_trial.stage_pressure_pa().to_vec();
            let stage_momentum_residual_n = fluid_trial.stage_momentum_residual_n().to_vec();
            let momentum_residual_n = fluid_trial
                .state()
                .momentum_residual_n()
                .ok_or(Error::Numerical("FSI missing momentum residual"))?
                .to_vec();
            let midpoint_endpoint_fluid =
                midpoint_step.as_ref().map(|_| momentum_residual_n.clone());
            let time_s = fluid_trial.state().time_s();
            let endpoint_mesh_velocity_m_s = motion.vertex_velocity_m_s().to_vec();
            drop(fluid_trial);
            drop(model);
            if cancelled() {
                return Err(Error::Cancelled);
            }
            if let Some(history) = reusable_history.as_deref_mut() {
                *history = relaxation.multisecant;
            }
            return Ok((
                RawStep {
                    endpoint: motion.into_endpoint_mesh(),
                    solid: candidate,
                    velocity,
                    pressure,
                    momentum_residual_n,
                    stage_velocity_m_s,
                    stage_pressure_pa,
                    stage_momentum_residual_n,
                    initial_mesh_velocity_m_s: initial_mesh_velocity.clone(),
                    endpoint_mesh_velocity_m_s,
                    time_s,
                    fluid_options: old_model.options(),
                    gauge: old_model.gauge_vertex(),
                    traction_faces: faces.to_vec(),
                    kinetic_pressure_faces: old_model.kinetic_pressure_faces().to_vec(),
                    backflow_faces: old_model.backflow_faces().to_vec(),
                    backflow_coefficient: old_model.backflow_coefficient(),
                    endpoint_port_pressure_pa: inputs.port_pressure_pa.to_vec(),
                    endpoint_port_traction_offsets_pa: inputs
                        .port_traction_offsets
                        .map(|o| o.endpoint_pa.to_vec()),
                    boundary_exchange,
                    diagnostics,
                },
                if let Some(step) = objective_step {
                    Some(ObjectiveResult::Endpoint(Box::new(step)))
                } else {
                    midpoint_step.map(|step| {
                        ObjectiveResult::Midpoint(Box::new(ObjectiveMidpointFsiHistory {
                            step,
                            endpoint_structural_force_n: endpoint_load,
                            endpoint_fluid_residual_n: midpoint_endpoint_fluid
                                .expect("midpoint endpoint fluid residual"),
                            endpoint_time_s: time_s,
                            #[cfg(feature = "p2-fsi-circulation")]
                            old_structural_force_n: old_load.to_vec(),
                            #[cfg(feature = "p2-fsi-circulation")]
                            old_fluid_residual_n: old_momentum.to_vec(),
                            #[cfg(feature = "p2-fsi-circulation")]
                            endpoint_external_force_n: inputs.new_external_solid_force_n.to_vec(),
                            #[cfg(feature = "p2-fsi-circulation")]
                            force_limits: match &interface {
                                FsiInterface::ObjectiveMidpoint(config) => config.options.force,
                                _ => unreachable!("midpoint interface"),
                            },
                        }))
                    })
                },
            ));
        }
        if let Some(observe) = observe.as_deref_mut() {
            observe(IterationObservation {
                iteration,
                guess_displacement_m: &guess,
                candidate_displacement_m: candidate.displacement_m(),
                pressure_pa: fluid_trial.state().pressure_pa(),
                pressure_iteration_change_pa: pressure_iteration_change,
                fluid_sparse_iterations: fluid_trial.diagnostics().sparse_iterations,
                displacement_residual_m: residual,
                displacement_tolerance_m: tolerance,
                wall_velocity_mismatch_m_s: None,
                objective_corrected: objective_step.as_ref().map(|s| s.diagnostics().corrected),
                objective_correction_gain: objective_step
                    .as_ref()
                    .map(|s| s.diagnostics().correction_gain),
                objective_mismatch_before_m_s: objective_step
                    .as_ref()
                    .map(|s| s.diagnostics().mismatch_before_m_s),
                relaxation_factor: relaxation.factor,
                check: IterationCheck::Displacement,
            })?;
        }
        relaxation.advance(
            &mut guess,
            candidate.displacement_m(),
            options.relaxation_strategy,
            &cancelled,
        )?;
    }
    Err(Error::Numerical("FSI coupling did not converge"))
}

#[cfg(test)]
mod relaxation_tests {
    use super::{MortarFsiOptions, RelaxationState, RelaxationStrategy, check_mortar_power};
    use hemo_core::Error;

    #[test]
    fn mortar_power_gate_rejects_mismatch_and_nonfinite_values() {
        let options = MortarFsiOptions {
            maximum_gap_m: 1e-6,
            minimum_opposition_cos: 0.99,
            absolute_interface_power_tolerance_w: 1e-12,
            relative_interface_power_tolerance: 1e-6,
            maximum_total_mortar_work: 1,
        };
        check_mortar_power(options, 1., 1. + 5e-7).unwrap();
        assert!(matches!(
            check_mortar_power(options, 1., 1.1),
            Err(Error::Numerical("FSI mortar interface power"))
        ));
        assert!(matches!(
            check_mortar_power(options, f64::NAN, 1.),
            Err(Error::Numerical("FSI mortar interface power"))
        ));
    }

    #[test]
    fn aitken_bounds_and_unresolved_fallback_are_explicit() {
        let strategy = RelaxationStrategy::Aitken {
            minimum: 0.1,
            maximum: 1.,
        };
        let mut r = RelaxationState::new(0.5);
        let mut guess = [[0., 0., 0.]];
        r.advance(&mut guess, &[[1., 0., 0.]], strategy, &|| false)
            .unwrap();
        assert_eq!(guess[0][0], 0.5);
        r.advance(&mut guess, &[[1.1, 0., 0.]], strategy, &|| false)
            .unwrap();
        assert!((r.factor - 1.).abs() < 1e-14);
        assert!((guess[0][0] - 1.1).abs() < 1e-14);
        assert_eq!(r.aitken_updates, 1);
        let mut stalled = RelaxationState::new(0.5);
        let mut x = [[0., 0., 0.]];
        stalled
            .advance(&mut x, &[[1., 0., 0.]], strategy, &|| false)
            .unwrap();
        stalled
            .advance(&mut x, &[[1.5, 0., 0.]], strategy, &|| false)
            .unwrap();
        assert_eq!(stalled.factor, 0.5);
        assert_eq!(stalled.aitken_updates, 0);
        let mut divergent = RelaxationState::new(0.5);
        let mut y = [[0., 0., 0.]];
        divergent
            .advance(&mut y, &[[1., 0., 0.]], strategy, &|| false)
            .unwrap();
        divergent
            .advance(&mut y, &[[2.5, 0., 0.]], strategy, &|| false)
            .unwrap();
        assert_eq!(divergent.factor, 0.1);
        assert!(matches!(
            divergent.advance(&mut y, &[[0., 0., 0.]], strategy, &|| true),
            Err(Error::Cancelled)
        ));
        assert!(matches!(
            divergent.advance(&mut y, &[], strategy, &|| false),
            Err(Error::InvalidInput(_))
        ));
    }
}
