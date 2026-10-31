//! Experimental moving P2 fluid–structure coupling to a closed 0D–1D circuit.
//!
//! Every pressure probe replays both the FSI step and the circulation from
//! their old states. Each port's relative exchanged volume is supplied to the
//! circuit with a volume-preserving linear endpoint-flux approximation, or
//! optionally as a constant average. Neither determines the true waveform.
mod active_hyperelastic;
mod active_hyperelastic_run;
pub mod checkpoint;
mod hyperelastic;
mod hyperelastic_mortar_run;
mod hyperelastic_objective_midpoint_run;
mod hyperelastic_objective_run;
mod hyperelastic_run;
mod midpoint_run;
mod objective_run;
pub use active_hyperelastic::{
    ActiveHyperelasticOld, ActiveHyperelasticTrial, trial_active_hyperelastic,
};
pub use active_hyperelastic_run::{
    ActiveHyperelasticRun, ActiveRunInput, run_active_hyperelastic,
    run_active_hyperelastic_observed,
};
use hemo_core::{Error, Result};
use hemo_geom::volume::TetrahedralMesh;
use hemo_mechanics::dynamics;
use hemo_solver_1d::network::{AdvanceBudget, NetworkAdvance};
use hemo_solver_3d::tetra_p2::{self, Mode};
pub use hyperelastic::{
    HyperelasticMortarOld, HyperelasticObjectiveMidpointOld, HyperelasticObjectiveMidpointTrial,
    HyperelasticObjectiveOld, HyperelasticObjectiveTrial, HyperelasticOld, HyperelasticTrial,
    trial_hyperelastic, trial_hyperelastic_mortar, trial_hyperelastic_objective,
    trial_hyperelastic_objective_midpoint,
};
pub use hyperelastic_mortar_run::{
    HyperelasticMortarContinuationAttempt, HyperelasticMortarRun,
    attempt_continue_hyperelastic_mortar, attempt_continue_hyperelastic_mortar_observed,
    continue_hyperelastic_mortar_run, continue_hyperelastic_mortar_run_observed,
    run_hyperelastic_mortar, run_hyperelastic_mortar_observed,
};
pub use hyperelastic_objective_midpoint_run::{
    HyperelasticObjectiveMidpointContinuationAttempt,
    HyperelasticObjectiveMidpointContinuationObserved, HyperelasticObjectiveMidpointRun,
    attempt_continue_hyperelastic_objective_midpoint,
    attempt_continue_hyperelastic_objective_midpoint_observed,
    continue_hyperelastic_objective_midpoint_run,
    continue_hyperelastic_objective_midpoint_run_observed, run_hyperelastic_objective_midpoint,
    run_hyperelastic_objective_midpoint_observed,
};
pub use hyperelastic_objective_run::{
    HyperelasticObjectiveContinuationAttempt, HyperelasticObjectiveContinuationObserved,
    HyperelasticObjectiveRun, attempt_continue_hyperelastic_objective,
    attempt_continue_hyperelastic_objective_observed, continue_hyperelastic_objective_run,
    continue_hyperelastic_objective_run_observed, run_hyperelastic_objective,
    run_hyperelastic_objective_observed,
};
pub use hyperelastic_run::{
    HyperelasticContinuationAttempt, HyperelasticRun, attempt_continue_hyperelastic,
    attempt_continue_hyperelastic_observed, continue_hyperelastic_run,
    continue_hyperelastic_run_observed, run_hyperelastic, run_hyperelastic_observed,
};
pub use midpoint_run::{
    ObjectiveMidpointContinuationAttempt, ObjectiveMidpointContinuationObserved,
    ObjectiveMidpointRun, attempt_continue_objective_midpoint,
    attempt_continue_objective_midpoint_observed, continue_objective_midpoint_run,
    continue_objective_midpoint_run_observed, run_objective_midpoint,
    run_objective_midpoint_observed,
};
use nalgebra::{DMatrix, DVector};
pub use objective_run::{
    ObjectiveContinuationAttempt, ObjectiveContinuationObserved, ObjectiveRun,
    attempt_continue_objective, attempt_continue_objective_observed, continue_objective_run,
    continue_objective_run_observed, run_objective, run_objective_observed,
};

use crate::{
    Circulation,
    surface_motion::{MotionDefinition, SurfaceMotion},
    surface_overlap::{
        CoplanarMortar, MortarDefinition, ObjectiveMidpointForceLimits, ObjectiveMidpointOptions,
        ObjectiveMortar, ObjectiveStep, ObjectiveStepOptions,
    },
    tetra_multiscale::{Limits, Port, Runner, validate_ports},
    tetra_p2_fsi,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq, Default, serde::Serialize, serde::Deserialize)]
pub enum SourceProfile {
    /// A constant flow equal to the discrete exchanged volume divided by dt.
    Constant,
    /// A linear flow with the endpoint relative-flux difference as its slope
    /// and its mean set by the discrete exchanged volume. Both endpoints may
    /// therefore differ from the measured endpoint flux by a common offset.
    #[default]
    Linear,
}

#[derive(Debug, Clone)]
pub struct Options {
    pub ports: Vec<Port>,
    pub coupling: Limits,
    pub fsi: tetra_p2_fsi::Options,
    pub source_profile: SourceProfile,
    pub maximum_fsi_evaluations: usize,
    pub maximum_total_sparse_work: u64,
    pub maximum_total_structural_cell_applications: u64,
    pub maximum_total_harmonic_cell_applications: u64,
    pub maximum_total_jacobian_subintervals: u64,
}
impl Default for Options {
    fn default() -> Self {
        Self {
            ports: Vec::new(),
            coupling: Limits::default(),
            fsi: Default::default(),
            source_profile: SourceProfile::Linear,
            maximum_fsi_evaluations: 32,
            maximum_total_sparse_work: 1_000_000_000_000,
            maximum_total_structural_cell_applications: 40_000_000_000,
            maximum_total_harmonic_cell_applications: 20_000_000_000,
            maximum_total_jacobian_subintervals: 1_000_000_000,
        }
    }
}

#[derive(Clone, Copy)]
pub struct Old<'s, 'body, 'mesh> {
    pub interface: &'s SurfaceMotion<'s>,
    pub fluid: &'s tetra_p2::State<'s, 's>,
    pub solid: &'s dynamics::State<'body, 'mesh>,
    pub circulation: &'s Circulation,
    /// Pressures previously applied to fluid faces in traction-face order.
    pub face_pressure_pa: &'s [f64],
}

/// Old states and reference interface for a mortar-backed circulation trial.
#[derive(Clone, Copy)]
pub struct MortarOld<'s, 'body, 'mesh> {
    pub interface: &'s CoplanarMortar<'s>,
    pub fluid: &'s tetra_p2::State<'s, 's>,
    pub solid: &'s dynamics::State<'body, 'mesh>,
    pub circulation: &'s Circulation,
    pub face_pressure_pa: &'s [f64],
}

/// Old states and the accepted objective-interface history, if continuing.
#[derive(Clone, Copy)]
pub struct ObjectiveOld<'i, 's, 'body, 'mesh> {
    pub interface: &'i ObjectiveMortar<'i>,
    pub previous: Option<&'s ObjectiveStep<'i, 'i>>,
    pub fluid: &'s tetra_p2::State<'s, 's>,
    pub solid: &'s dynamics::State<'body, 'mesh>,
    pub circulation: &'s Circulation,
    pub face_pressure_pa: &'s [f64],
}

/// Old states and accepted midpoint interface history, if continuing.
#[derive(Clone, Copy)]
pub struct ObjectiveMidpointOld<'i, 's, 'body, 'mesh> {
    pub interface: &'i ObjectiveMortar<'i>,
    pub previous: Option<&'s tetra_p2_fsi::ObjectiveMidpointFsiHistory<'i, 'i>>,
    pub fluid: &'s tetra_p2::State<'s, 's>,
    pub solid: &'s dynamics::State<'body, 'mesh>,
    pub circulation: &'s Circulation,
    pub face_pressure_pa: &'s [f64],
}

/// Mortar-specific limits for all pressure probes in a circulation trial.
#[derive(Debug, Clone, Copy)]
pub struct MortarCirculationOptions {
    pub fsi: tetra_p2_fsi::MortarFsiOptions,
    /// Conservative face/sample visit reservation over every allowed probe.
    /// Construction and vector operations are not included.
    pub maximum_total_mortar_work: u64,
}

/// Objective-interface limits for every pressure probe in a trial.
#[derive(Debug, Clone, Copy)]
pub struct ObjectiveCirculationOptions {
    pub fsi: tetra_p2_fsi::MortarFsiOptions,
    pub step: ObjectiveStepOptions,
    pub history_displacement_tolerance_m: f64,
    pub history_velocity_tolerance_m_s: f64,
    pub old_fluid_geometry_tolerance_m: f64,
    /// Conservative objective mortar reservation over all allowed probes.
    pub maximum_total_mortar_work: u64,
}

/// Limits for each midpoint FSI probe and their combined mortar work.
#[derive(Debug, Clone, Copy)]
pub struct ObjectiveMidpointCirculationOptions {
    pub fsi: tetra_p2_fsi::MortarFsiOptions,
    pub step: ObjectiveMidpointOptions,
    pub force: ObjectiveMidpointForceLimits,
    pub history_displacement_tolerance_m: f64,
    pub history_velocity_tolerance_m_s: f64,
    pub old_fluid_geometry_tolerance_m: f64,
    pub maximum_total_mortar_work: u64,
}

#[derive(Clone, Copy)]
enum TrialInterface<'i, 's> {
    Matching(&'s SurfaceMotion<'s>),
    Mortar(&'s CoplanarMortar<'s>, MortarCirculationOptions),
    Objective(
        &'i ObjectiveMortar<'i>,
        Option<&'s ObjectiveStep<'i, 'i>>,
        ObjectiveCirculationOptions,
    ),
    ObjectiveMidpoint(
        &'i ObjectiveMortar<'i>,
        Option<&'s tetra_p2_fsi::ObjectiveMidpointFsiHistory<'i, 'i>>,
        &'s ObjectiveMidpointCirculationOptions,
    ),
}

#[derive(Clone, Copy)]
struct OldState<'i, 's, 'body, 'mesh> {
    interface: TrialInterface<'i, 's>,
    fluid: &'s tetra_p2::State<'s, 's>,
    solid: &'s dynamics::State<'body, 'mesh>,
    circulation: &'s Circulation,
    face_pressure_pa: &'s [f64],
}

impl<'s, 'body, 'mesh> From<Old<'s, 'body, 'mesh>> for OldState<'s, 's, 'body, 'mesh> {
    fn from(old: Old<'s, 'body, 'mesh>) -> Self {
        Self {
            interface: TrialInterface::Matching(old.interface),
            fluid: old.fluid,
            solid: old.solid,
            circulation: old.circulation,
            face_pressure_pa: old.face_pressure_pa,
        }
    }
}

impl<'i, 's, 'body, 'mesh> OldState<'i, 's, 'body, 'mesh> {
    fn mortar(old: MortarOld<'s, 'body, 'mesh>, limits: MortarCirculationOptions) -> Self {
        Self {
            interface: TrialInterface::Mortar(old.interface, limits),
            fluid: old.fluid,
            solid: old.solid,
            circulation: old.circulation,
            face_pressure_pa: old.face_pressure_pa,
        }
    }
    fn objective(
        old: ObjectiveOld<'i, 's, 'body, 'mesh>,
        limits: ObjectiveCirculationOptions,
    ) -> Self {
        Self {
            interface: TrialInterface::Objective(old.interface, old.previous, limits),
            fluid: old.fluid,
            solid: old.solid,
            circulation: old.circulation,
            face_pressure_pa: old.face_pressure_pa,
        }
    }
    fn objective_midpoint(
        old: ObjectiveMidpointOld<'i, 's, 'body, 'mesh>,
        limits: &'s ObjectiveMidpointCirculationOptions,
    ) -> Self {
        Self {
            interface: TrialInterface::ObjectiveMidpoint(old.interface, old.previous, limits),
            fluid: old.fluid,
            solid: old.solid,
            circulation: old.circulation,
            face_pressure_pa: old.face_pressure_pa,
        }
    }
}

#[derive(Clone, PartialEq, serde::Serialize)]
enum RunDefinition {
    Matching(MotionDefinition),
    Mortar(MortarDefinition),
}

/// Worst-case mortar visit reservation across the permitted pressure probes.
pub fn mortar_work_bound(
    interface: &CoplanarMortar<'_>,
    maximum_fsi_iterations: usize,
    maximum_fsi_evaluations: usize,
) -> Result<u64> {
    if !(1..=256).contains(&maximum_fsi_evaluations) {
        return Err(Error::InvalidInput("FSI circulation evaluations"));
    }
    tetra_p2_fsi::mortar_work_bound(interface, maximum_fsi_iterations)?
        .checked_mul(maximum_fsi_evaluations as u64)
        .ok_or(Error::ResourceLimit("FSI circulation mortar work"))
}

/// Worst-case objective mortar visit reservation across pressure probes.
pub fn objective_mortar_work_bound(
    interface: &ObjectiveMortar<'_>,
    maximum_fsi_iterations: usize,
    maximum_step_work: usize,
    maximum_fsi_evaluations: usize,
) -> Result<u64> {
    if !(1..=256).contains(&maximum_fsi_evaluations) {
        return Err(Error::InvalidInput("FSI circulation evaluations"));
    }
    tetra_p2_fsi::objective_mortar_work_bound(interface, maximum_fsi_iterations, maximum_step_work)?
        .checked_mul(maximum_fsi_evaluations as u64)
        .ok_or(Error::ResourceLimit("FSI circulation mortar work"))
}

/// Worst-case midpoint objective mortar reservation across pressure probes.
pub fn objective_midpoint_mortar_work_bound(
    interface: &ObjectiveMortar<'_>,
    maximum_fsi_iterations: usize,
    step: ObjectiveMidpointOptions,
    force: ObjectiveMidpointForceLimits,
    maximum_fsi_evaluations: usize,
) -> Result<u64> {
    if !(1..=256).contains(&maximum_fsi_evaluations) {
        return Err(Error::InvalidInput("FSI circulation evaluations"));
    }
    tetra_p2_fsi::objective_midpoint_mortar_work_bound(
        interface,
        maximum_fsi_iterations,
        step,
        force,
    )?
    .checked_mul(maximum_fsi_evaluations as u64)
    .ok_or(Error::ResourceLimit("FSI circulation mortar work"))
}

#[derive(Clone, Copy)]
pub struct Inputs<'s> {
    pub dt_s: f64,
    pub fluid_mode: Mode,
    pub other_fluid_increment_m: &'s [[f64; 3]],
    pub fluid_body_force_n_m3: &'s [[f64; 3]],
    /// Additional prescribed face-local traction in world coordinates. The
    /// pressure matcher changes only the isotropic circuit-pressure component.
    pub port_traction_offsets: Option<tetra_p2_fsi::PortTractionOffsets<'s>>,
    pub old_external_solid_force_n: &'s [[f64; 3]],
    pub new_external_solid_force_n: &'s [[f64; 3]],
}

pub struct Trial<'body, 'mesh> {
    fsi: tetra_p2_fsi::Step<'body, 'mesh>,
    circulation: Circulation,
    pub network: NetworkAdvance,
    pub port_pressures_pa: Vec<f64>,
    /// Positive volume leaves the moving 3D fluid and enters the circuit.
    pub port_relative_volumes_m3: Vec<f64>,
    /// Rates supplied to the circulation at the start and end of the step.
    pub port_source_start_m3_s: Vec<f64>,
    pub port_source_end_m3_s: Vec<f64>,
    pub maximum_pressure_residual_pa: f64,
    pub circuit_source_residual_m3: f64,
    pub total_volume_change_m3: f64,
    pub pressure_updates: usize,
    /// Nonlinear fluid failures rejected while shrinking a pressure update or probe.
    pub pressure_nonlinear_backtracks: usize,
    pub fsi_evaluations: usize,
    pub network_evaluations: usize,
    pub network_steps: usize,
    pub network_attempts: usize,
}
impl<'body, 'mesh> Trial<'body, 'mesh> {
    pub fn fsi(&self) -> &tetra_p2_fsi::Step<'body, 'mesh> {
        &self.fsi
    }
    pub fn circulation(&self) -> &Circulation {
        &self.circulation
    }
    pub fn commit(self) -> (tetra_p2_fsi::Step<'body, 'mesh>, Circulation) {
        (self.fsi, self.circulation)
    }
}

/// Accepted circulation trial and the objective history for its next step.
pub struct ObjectiveTrial<'s, 'body, 'mesh> {
    pub trial: Trial<'body, 'mesh>,
    pub interface: ObjectiveStep<'s, 's>,
}

/// Accepted pressure-matched trial with the history required by the next step.
pub struct ObjectiveMidpointTrial<'s, 'body, 'mesh> {
    pub trial: Trial<'body, 'mesh>,
    pub history: tetra_p2_fsi::ObjectiveMidpointFsiHistory<'s, 's>,
}
impl<'s, 'body, 'mesh> ObjectiveMidpointTrial<'s, 'body, 'mesh> {
    pub fn commit(
        self,
    ) -> (
        tetra_p2_fsi::Step<'body, 'mesh>,
        Circulation,
        tetra_p2_fsi::ObjectiveMidpointFsiHistory<'s, 's>,
    ) {
        let (physical, circulation) = self.trial.commit();
        (physical, circulation, self.history)
    }
}
impl<'s, 'body, 'mesh> ObjectiveTrial<'s, 'body, 'mesh> {
    pub fn commit(
        self,
    ) -> (
        tetra_p2_fsi::Step<'body, 'mesh>,
        Circulation,
        ObjectiveStep<'s, 's>,
    ) {
        let (physical, circulation) = self.trial.commit();
        (physical, circulation, self.interface)
    }
}

struct Candidate<'s, 'body, 'mesh> {
    fsi: tetra_p2_fsi::Step<'body, 'mesh>,
    objective: Option<ObjectiveStep<'s, 's>>,
    midpoint: Option<tetra_p2_fsi::ObjectiveMidpointFsiHistory<'s, 's>>,
    circulation: Circulation,
    network: NetworkAdvance,
    port_volume: Vec<f64>,
    source_start: Vec<f64>,
    source_end: Vec<f64>,
    residual: Vec<f64>,
}

fn recoverable_fluid_nonlinearity(error: &Error) -> bool {
    matches!(
        error,
        Error::Numerical("P2 nonlinear iteration limit" | "P2 Newton line search")
    )
}

// Retry a nonconvergent finite-difference probe with at most eight halvings.
// Each invocation still passes through the same FSI/network work ledger.
fn pressure_jacobian_probe<T>(
    pressure: &[f64],
    column: usize,
    initial_step: f64,
    mut evaluate: impl FnMut(&[f64]) -> Result<T>,
) -> Result<(T, f64, usize)> {
    let mut requested_step = initial_step;
    for rejected in 0..=8 {
        let mut probe = pressure.to_vec();
        probe[column] += requested_step;
        let step = probe[column] - pressure[column];
        if !step.is_finite() || step <= 0. {
            return Err(Error::Numerical("FSI circulation pressure probe"));
        }
        match evaluate(&probe) {
            Ok(value) => return Ok((value, step, rejected)),
            Err(error) if recoverable_fluid_nonlinearity(&error) && rejected < 8 => {
                requested_step *= 0.5;
            }
            Err(error) => return Err(error),
        }
    }
    unreachable!("bounded pressure probe returns on its final attempt")
}

// Only failure to converge a nonlinear candidate is recoverable here. Work,
// cancellation, input and other numerical failures must propagate unchanged.
fn pressure_line_search<T>(
    pressure: &[f64],
    direction: &[f64],
    current_norm: f64,
    maximum_backtracks: usize,
    mut evaluate: impl FnMut(&[f64]) -> Result<(T, f64)>,
) -> Result<(Vec<f64>, T, usize)> {
    let mut alpha = 1.;
    let mut nonlinear_backtracks = 0;
    for _ in 0..maximum_backtracks {
        let next: Vec<_> = pressure
            .iter()
            .zip(direction)
            .map(|(p, d)| p + alpha * d)
            .collect();
        if next.iter().all(|v| v.is_finite()) {
            match evaluate(&next) {
                Ok((candidate, norm)) if norm.is_finite() && norm < current_norm => {
                    return Ok((next, candidate, nonlinear_backtracks));
                }
                Ok((_, norm)) if !norm.is_finite() => {
                    return Err(Error::Numerical("FSI circulation pressure residual"));
                }
                Ok(_) => {}
                Err(error) if recoverable_fluid_nonlinearity(&error) => nonlinear_backtracks += 1,
                Err(e) => return Err(e),
            }
        }
        alpha *= 0.5;
    }
    Err(Error::Numerical("FSI circulation line search"))
}

// A P1 mesh velocity has constant face-normal direction and integrates to
// area times its vertex average. The face normal is outward from the fluid.
fn mesh_face_flux(mesh: &TetrahedralMesh, velocity: &[[f64; 3]], face: usize) -> Result<f64> {
    let f = mesh
        .boundary_faces()
        .get(face)
        .ok_or(Error::InvalidInput("FSI circulation face"))?;
    let mut q = 0.;
    for vertex in f.vertices() {
        let v = velocity
            .get(vertex as usize)
            .ok_or(Error::InvalidInput("FSI circulation mesh velocity"))?;
        q += v
            .iter()
            .zip(f.outward_normal())
            .map(|(a, n)| a * n)
            .sum::<f64>()
            * f.area_m2()
            / 3.;
    }
    if !q.is_finite() {
        return Err(Error::Numerical("FSI circulation mesh flux"));
    }
    Ok(q)
}

// A declared external tree describes one fluid domain. Verify exact port
// membership and face connectivity, not merely a shared mesh vertex.
fn validate_declared_domain(
    circulation: &Circulation,
    ports: &[Port],
    mesh: &TetrahedralMesh,
    cancelled: &impl Fn() -> bool,
) -> Result<()> {
    if circulation.external_links().is_empty() {
        return Ok(());
    }
    let expected: std::collections::BTreeSet<_> = circulation
        .external_links()
        .iter()
        .flat_map(|p| p.iter().copied())
        .collect();
    let actual: std::collections::BTreeSet<_> = ports.iter().map(|p| p.compartment).collect();
    if expected != actual {
        return Err(Error::InvalidInput("FSI declared external ports"));
    }
    validate_face_connectivity(mesh, cancelled)
}

fn validate_kinetic_port_conventions(ports: &[Port], kinetic_faces: &[usize]) -> Result<()> {
    for port in ports {
        let kinetic = port
            .faces
            .iter()
            .filter(|face| kinetic_faces.binary_search(face).is_ok())
            .count();
        if kinetic != 0 && kinetic != port.faces.len() {
            return Err(Error::InvalidInput(
                "FSI circulation mixed pressure convention",
            ));
        }
    }
    Ok(())
}

fn validate_face_connectivity(mesh: &TetrahedralMesh, cancelled: &impl Fn() -> bool) -> Result<()> {
    let cells = mesh.cells();
    let mut parent: Vec<_> = (0..cells.len()).collect();
    let mut size = vec![1usize; cells.len()];
    let mut faces = std::collections::HashMap::<[u32; 3], usize>::new();
    fn root(parent: &mut [usize], mut i: usize) -> usize {
        while parent[i] != i {
            parent[i] = parent[parent[i]];
            i = parent[i];
        }
        i
    }
    for (i, &v) in cells.iter().enumerate() {
        if i % 1024 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        for mut face in [
            [v[1], v[2], v[3]],
            [v[0], v[2], v[3]],
            [v[0], v[1], v[3]],
            [v[0], v[1], v[2]],
        ] {
            face.sort_unstable();
            if let Some(&j) = faces.get(&face) {
                let mut a = root(&mut parent, i);
                let mut b = root(&mut parent, j);
                if a != b {
                    if size[a] < size[b] {
                        std::mem::swap(&mut a, &mut b);
                    }
                    parent[b] = a;
                    size[a] += size[b];
                }
            } else {
                faces.insert(face, i);
            }
        }
    }
    let first = root(&mut parent, 0);
    for i in 1..parent.len() {
        if i % 1024 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        if root(&mut parent, i) != first {
            return Err(Error::InvalidInput(
                "FSI external domain is not face connected",
            ));
        }
    }
    Ok(())
}

/// A pressure probe evaluation. A successful probe is still tentative until
/// the matcher passes all pressure, volume and clock checks.
pub struct PressureProbeObservation<'a> {
    pub pressure_pa: &'a [f64],
    pub error: Option<&'a Error>,
    pub pressure_residual_pa: Option<f64>,
    pub fsi_evaluations: usize,
    pub network_evaluations: usize,
}
type PressureObserver<'o> = dyn for<'a> FnMut(PressureProbeObservation<'a>) -> Result<()> + 'o;

struct Matcher<'i, 'h, 's, 'o, 'body, 'mesh, F: Fn() -> bool> {
    old: OldState<'i, 'h, 'body, 'mesh>,
    inputs: Inputs<'s>,
    options: &'s Options,
    face_port: Vec<usize>,
    runner: Runner<'s, F>,
    cancelled: &'s F,
    evaluations: usize,
    observe: Option<&'o mut PressureObserver<'o>>,
}
impl<'i, 'h, 's, 'o, 'body, 'mesh, F: Fn() -> bool> Matcher<'i, 'h, 's, 'o, 'body, 'mesh, F> {
    fn evaluate(&mut self, pressure: &[f64]) -> Result<Candidate<'i, 'body, 'mesh>> {
        if (self.cancelled)() {
            return Err(Error::Cancelled);
        }
        if self.evaluations >= self.options.maximum_fsi_evaluations {
            return Err(Error::ResourceLimit("FSI circulation evaluations"));
        }
        if pressure.len() != self.options.ports.len() || pressure.iter().any(|x| !x.is_finite()) {
            return Err(Error::InvalidInput("FSI circulation pressure"));
        }
        self.evaluations += 1;
        let result = self.evaluate_candidate(pressure);
        if let Some(observe) = self.observe.as_deref_mut() {
            observe(PressureProbeObservation {
                pressure_pa: pressure,
                error: result.as_ref().err(),
                pressure_residual_pa: result
                    .as_ref()
                    .ok()
                    .map(|candidate| candidate.residual.iter().fold(0f64, |a, x| a.max(x.abs()))),
                fsi_evaluations: self.evaluations,
                network_evaluations: self.runner.evaluations,
            })?;
        }
        result
    }

    fn evaluate_candidate(&mut self, pressure: &[f64]) -> Result<Candidate<'i, 'body, 'mesh>> {
        let face_pressure: Vec<_> = self.face_port.iter().map(|&port| pressure[port]).collect();
        let fsi_inputs = tetra_p2_fsi::Inputs {
            fluid_mode: self.inputs.fluid_mode,
            other_fluid_increment_m: self.inputs.other_fluid_increment_m,
            fluid_body_force_n_m3: self.inputs.fluid_body_force_n_m3,
            port_pressure_pa: &face_pressure,
            old_port_pressure_pa: Some(self.old.face_pressure_pa),
            port_traction_offsets: self.inputs.port_traction_offsets,
            old_external_solid_force_n: self.inputs.old_external_solid_force_n,
            new_external_solid_force_n: self.inputs.new_external_solid_force_n,
        };
        let (fsi, objective, midpoint) = match self.old.interface {
            TrialInterface::Matching(interface) => (
                tetra_p2_fsi::trial_step(
                    interface,
                    self.old.fluid,
                    self.old.solid,
                    self.inputs.dt_s,
                    fsi_inputs,
                    self.options.fsi,
                    self.cancelled,
                )?,
                None,
                None,
            ),
            TrialInterface::Mortar(interface, limits) => (
                tetra_p2_fsi::trial_mortar(
                    interface,
                    self.old.fluid,
                    self.old.solid,
                    self.inputs.dt_s,
                    fsi_inputs,
                    tetra_p2_fsi::MortarTrialOptions {
                        fsi: self.options.fsi,
                        mortar: limits.fsi,
                    },
                    self.cancelled,
                )?,
                None,
                None,
            ),
            TrialInterface::Objective(interface, previous, limits) => {
                let trial = tetra_p2_fsi::trial_objective(
                    interface,
                    previous,
                    self.old.fluid,
                    self.old.solid,
                    self.inputs.dt_s,
                    fsi_inputs,
                    tetra_p2_fsi::ObjectiveTrialOptions {
                        fsi: self.options.fsi,
                        mortar: limits.fsi,
                        step: limits.step,
                        history_displacement_tolerance_m: limits.history_displacement_tolerance_m,
                        history_velocity_tolerance_m_s: limits.history_velocity_tolerance_m_s,
                        old_fluid_geometry_tolerance_m: limits.old_fluid_geometry_tolerance_m,
                    },
                    self.cancelled,
                )?;
                (trial.physical, Some(trial.interface), None)
            }
            TrialInterface::ObjectiveMidpoint(interface, previous, limits) => {
                let trial = tetra_p2_fsi::trial_objective_midpoint(
                    interface,
                    previous,
                    self.old.fluid,
                    self.old.solid,
                    self.inputs.dt_s,
                    fsi_inputs,
                    tetra_p2_fsi::ObjectiveMidpointTrialOptions {
                        fsi: self.options.fsi,
                        mortar: limits.fsi,
                        step: limits.step,
                        force: limits.force,
                        history_displacement_tolerance_m: limits.history_displacement_tolerance_m,
                        history_velocity_tolerance_m_s: limits.history_velocity_tolerance_m_s,
                        old_fluid_geometry_tolerance_m: limits.old_fluid_geometry_tolerance_m,
                    },
                    self.cancelled,
                )?;
                (trial.physical, None, Some(trial.history))
            }
        };
        let mut port_volume = vec![0.; self.options.ports.len()];
        let mut change = vec![0.; self.options.ports.len()];
        for (j, (&face, &port)) in self
            .old
            .fluid
            .model()
            .traction_faces()
            .iter()
            .zip(&self.face_port)
            .enumerate()
        {
            if j % 4096 == 0 && (self.cancelled)() {
                return Err(Error::Cancelled);
            }
            let exchange = fsi.boundary_exchange()[face];
            port_volume[port] += exchange.relative_volume_m3;
            if self.options.source_profile == SourceProfile::Linear {
                let old_mesh_flux = mesh_face_flux(
                    self.old.fluid.model().mesh(),
                    fsi.initial_mesh_velocity_m_s(),
                    face,
                )?;
                let new_mesh_flux =
                    mesh_face_flux(fsi.endpoint_mesh(), fsi.endpoint_mesh_velocity_m_s(), face)?;
                change[port] += (exchange.endpoint_fluid_flux_m3_s - new_mesh_flux)
                    - (exchange.initial_fluid_flux_m3_s - old_mesh_flux);
            }
        }
        let rates: Vec<_> = port_volume.iter().map(|v| v / self.inputs.dt_s).collect();
        let source_start: Vec<_> = rates
            .iter()
            .zip(&change)
            .map(|(q, dq)| q - 0.5 * dq)
            .collect();
        let source_end: Vec<_> = rates
            .iter()
            .zip(&change)
            .map(|(q, dq)| q + 0.5 * dq)
            .collect();
        if rates
            .iter()
            .chain(&source_start)
            .chain(&source_end)
            .any(|v| !v.is_finite())
        {
            return Err(Error::Numerical("FSI circulation port exchange"));
        }
        let (circulation, network) = self.runner.run_linear(&rates, &change)?;
        let current = circulation.pressures()?;
        let residual: Vec<_> = pressure
            .iter()
            .zip(&self.options.ports)
            .map(|(p, port)| p - current[port.compartment].value)
            .collect();
        if residual.iter().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("FSI circulation pressure residual"));
        }
        Ok(Candidate {
            fsi,
            objective,
            midpoint,
            circulation,
            network,
            port_volume,
            source_start,
            source_end,
            residual,
        })
    }
}

/// A bounded, transactional pressure iteration. The old face pressures must
/// agree with the old circuit, and all physical states remain unchanged if a
/// pressure probe, FSI step, network advance, or acceptance check fails.
pub fn trial_step<'body, 'mesh>(
    old: Old<'_, 'body, 'mesh>,
    inputs: Inputs<'_>,
    options: &Options,
    budget: AdvanceBudget,
    cancelled: impl Fn() -> bool,
) -> Result<Trial<'body, 'mesh>> {
    trial_with_interface(old.into(), inputs, options, budget, None, cancelled)
        .map(|(trial, _, _)| trial)
}

/// Transactional circulation pressure matching using a fixed-reference mortar.
/// This single-step API does not provide run or checkpoint identity tracking.
pub fn trial_mortar<'body, 'mesh>(
    old: MortarOld<'_, 'body, 'mesh>,
    inputs: Inputs<'_>,
    options: &Options,
    mortar: MortarCirculationOptions,
    budget: AdvanceBudget,
    cancelled: impl Fn() -> bool,
) -> Result<Trial<'body, 'mesh>> {
    let old = OldState::mortar(old, mortar);
    trial_with_interface(old, inputs, options, budget, None, cancelled).map(|(trial, _, _)| trial)
}

/// Transactional pressure-matched objective FSI/circulation trial. Retain the
/// returned interface for the next trial. Objective runs and their separate
/// checkpoint format retain the inputs required to reconstruct that history.
pub fn trial_objective<'i, 's, 'body, 'mesh>(
    old: ObjectiveOld<'i, 's, 'body, 'mesh>,
    inputs: Inputs<'_>,
    options: &Options,
    limits: ObjectiveCirculationOptions,
    budget: AdvanceBudget,
    cancelled: impl Fn() -> bool,
) -> Result<ObjectiveTrial<'i, 'body, 'mesh>> {
    let (trial, interface, _) = trial_with_interface(
        OldState::objective(old, limits),
        inputs,
        options,
        budget,
        None,
        cancelled,
    )?;
    Ok(ObjectiveTrial {
        trial,
        interface: interface.ok_or(Error::Numerical("missing objective circulation interface"))?,
    })
}

/// Diagnose the pressure probes of a single objective circulation trial.
/// Observations include rejected probes and are not committed states. A
/// callback error aborts the trial; caller side effects cannot be rolled back.
#[allow(clippy::too_many_arguments)]
pub fn trial_objective_pressure_diagnostic<'i, 's, 'body, 'mesh>(
    old: ObjectiveOld<'i, 's, 'body, 'mesh>,
    inputs: Inputs<'_>,
    options: &Options,
    limits: ObjectiveCirculationOptions,
    budget: AdvanceBudget,
    mut observe: impl for<'a> FnMut(PressureProbeObservation<'a>) -> Result<()>,
    cancelled: impl Fn() -> bool,
) -> Result<ObjectiveTrial<'i, 'body, 'mesh>> {
    let (trial, interface, _) = trial_with_interface(
        OldState::objective(old, limits),
        inputs,
        options,
        budget,
        Some(&mut observe),
        cancelled,
    )?;
    Ok(ObjectiveTrial {
        trial,
        interface: interface.ok_or(Error::Numerical("missing objective circulation interface"))?,
    })
}

/// Transactional pressure-matched midpoint FSI/circulation step.
/// Retain the returned history for the next step.
pub fn trial_objective_midpoint<'i, 's, 'body, 'mesh>(
    old: ObjectiveMidpointOld<'i, 's, 'body, 'mesh>,
    inputs: Inputs<'_>,
    options: &Options,
    limits: &'s ObjectiveMidpointCirculationOptions,
    budget: AdvanceBudget,
    cancelled: impl Fn() -> bool,
) -> Result<ObjectiveMidpointTrial<'i, 'body, 'mesh>> {
    let (trial, _, history) = trial_with_interface(
        OldState::objective_midpoint(old, limits),
        inputs,
        options,
        budget,
        None,
        cancelled,
    )?;
    Ok(ObjectiveMidpointTrial {
        trial,
        history: history.ok_or(Error::Numerical(
            "missing objective midpoint circulation history",
        ))?,
    })
}

type InterfaceTrial<'i, 'body, 'mesh> = (
    Trial<'body, 'mesh>,
    Option<ObjectiveStep<'i, 'i>>,
    Option<tetra_p2_fsi::ObjectiveMidpointFsiHistory<'i, 'i>>,
);

fn trial_with_interface<'i, 's, 'o, 'body, 'mesh>(
    old: OldState<'i, 's, 'body, 'mesh>,
    inputs: Inputs<'_>,
    options: &Options,
    budget: AdvanceBudget,
    observe: Option<&'o mut PressureObserver<'o>>,
    cancelled: impl Fn() -> bool,
) -> Result<InterfaceTrial<'i, 'body, 'mesh>> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if !inputs.dt_s.is_finite()
        || inputs.dt_s <= 0.
        || budget.maximum_steps == 0
        || budget.maximum_attempts == 0
        || !(1..=256).contains(&options.maximum_fsi_evaluations)
    {
        return Err(Error::InvalidInput("FSI circulation step or budget"));
    }
    let time = old.fluid.time_s();
    let tolerance = 1e-14_f64.max(time.abs() * 1e-12);
    if (time - old.solid.time_s()).abs() > tolerance
        || (time - old.circulation.time_seconds()).abs() > tolerance
    {
        return Err(Error::InvalidInput("FSI circulation time mismatch"));
    }
    let selected = old.fluid.model().traction_faces();
    validate_kinetic_port_conventions(&options.ports, old.fluid.model().kinetic_pressure_faces())?;
    let face_port = validate_ports(
        selected,
        old.fluid.model().density_kg_m3(),
        old.circulation,
        &options.ports,
        options.coupling,
    )?;
    validate_declared_domain(
        old.circulation,
        &options.ports,
        old.fluid.model().mesh(),
        &cancelled,
    )?;
    if old.face_pressure_pa.len() != selected.len()
        || old.face_pressure_pa.iter().any(|p| !p.is_finite())
    {
        return Err(Error::InvalidInput("FSI circulation prior face pressures"));
    }
    let pressures = old.circulation.pressures()?;
    let base: Vec<_> = options
        .ports
        .iter()
        .map(|port| pressures[port.compartment].value)
        .collect();
    if old
        .face_pressure_pa
        .iter()
        .zip(&face_port)
        .any(|(&p, &port)| (p - base[port]).abs() > options.coupling.pressure_tolerance_pa)
    {
        return Err(Error::InvalidInput(
            "FSI circulation prior pressure mismatch",
        ));
    }
    let maximum = options.maximum_fsi_evaluations as u64;
    if let TrialInterface::Mortar(interface, limits) = old.interface {
        let per_trial = tetra_p2_fsi::mortar_work_bound(interface, options.fsi.maximum_iterations)?;
        let total = mortar_work_bound(
            interface,
            options.fsi.maximum_iterations,
            options.maximum_fsi_evaluations,
        )?;
        if per_trial > limits.fsi.maximum_total_mortar_work
            || total > limits.maximum_total_mortar_work
        {
            return Err(Error::ResourceLimit("FSI circulation mortar work"));
        }
    }
    if let TrialInterface::Objective(interface, previous, limits) = old.interface {
        if options.fsi.time_scheme != tetra_p2::TimeScheme::BackwardEuler {
            return Err(Error::Unsupported("objective FSI requires backward Euler"));
        }
        if previous.is_some_and(|p| !p.belongs_to(interface)) {
            return Err(Error::InvalidInput("objective step operator changed"));
        }
        let per = tetra_p2_fsi::objective_mortar_work_bound(
            interface,
            options.fsi.maximum_iterations,
            limits.step.maximum_total_work,
        )?;
        let total = objective_mortar_work_bound(
            interface,
            options.fsi.maximum_iterations,
            limits.step.maximum_total_work,
            options.maximum_fsi_evaluations,
        )?;
        if per > limits.fsi.maximum_total_mortar_work || total > limits.maximum_total_mortar_work {
            return Err(Error::ResourceLimit("FSI circulation mortar work"));
        }
    }
    if let TrialInterface::ObjectiveMidpoint(interface, previous, limits) = old.interface {
        if options.fsi.time_scheme != tetra_p2::TimeScheme::Midpoint {
            return Err(Error::Unsupported(
                "objective midpoint FSI requires midpoint",
            ));
        }
        if previous.is_some_and(|p| !p.step().belongs_to(interface)) {
            return Err(Error::InvalidInput(
                "objective midpoint step operator changed",
            ));
        }
        let per = tetra_p2_fsi::objective_midpoint_mortar_work_bound(
            interface,
            options.fsi.maximum_iterations,
            limits.step,
            limits.force,
        )?;
        let total = objective_midpoint_mortar_work_bound(
            interface,
            options.fsi.maximum_iterations,
            limits.step,
            limits.force,
            options.maximum_fsi_evaluations,
        )?;
        if per > limits.fsi.maximum_total_mortar_work || total > limits.maximum_total_mortar_work {
            return Err(Error::ResourceLimit("FSI circulation mortar work"));
        }
    }
    for (per_trial, limit) in [
        (
            options.fsi.maximum_sparse_work,
            options.maximum_total_sparse_work,
        ),
        (
            options.fsi.maximum_structural_cell_applications,
            options.maximum_total_structural_cell_applications,
        ),
        (
            options.fsi.maximum_harmonic_cell_applications,
            options.maximum_total_harmonic_cell_applications,
        ),
        (
            options.fsi.maximum_total_jacobian_subintervals,
            options.maximum_total_jacobian_subintervals,
        ),
    ] {
        if per_trial.checked_mul(maximum).is_none_or(|v| v > limit) {
            return Err(Error::ResourceLimit("FSI circulation admitted work"));
        }
    }
    let mut runner = Runner::new(
        &options.ports,
        options.coupling,
        old.circulation,
        inputs.dt_s,
        &cancelled,
        budget,
    );
    if !old.circulation.external_links().is_empty() {
        runner.authorize_external();
    }
    let mut matcher = Matcher {
        old,
        inputs,
        options,
        face_port,
        runner,
        cancelled: &cancelled,
        evaluations: 0,
        observe,
    };
    let mut p = base;
    let mut current = matcher.evaluate(&p)?;
    let mut updates = 0;
    let mut nonlinear_backtracks = 0;
    loop {
        let norm = current.residual.iter().fold(0f64, |a, x| a.max(x.abs()));
        if norm <= options.coupling.pressure_tolerance_pa {
            break;
        }
        if updates >= options.coupling.maximum_iterations {
            return Err(Error::Numerical("FSI circulation pressure iteration limit"));
        }
        let n = p.len();
        let mut jacobian = DMatrix::<f64>::zeros(n, n);
        for j in 0..n {
            let (sample, step, rejected) =
                pressure_jacobian_probe(&p, j, options.coupling.probe_pressure_pa, |probe| {
                    matcher.evaluate(probe)
                })?;
            nonlinear_backtracks += rejected;
            for i in 0..n {
                jacobian[(i, j)] = (sample.residual[i] - current.residual[i]) / step;
            }
        }
        if jacobian.iter().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("FSI circulation pressure Jacobian"));
        }
        let direction = jacobian
            .lu()
            .solve(&DVector::from_iterator(
                n,
                current.residual.iter().map(|x| -x),
            ))
            .ok_or(Error::Numerical("FSI circulation singular Jacobian"))?;
        let (next, candidate, rejected) = pressure_line_search(
            &p,
            direction.as_slice(),
            norm,
            options.coupling.maximum_backtracks,
            |next| {
                let candidate = matcher.evaluate(next)?;
                let candidate_norm = candidate.residual.iter().fold(0f64, |a, x| a.max(x.abs()));
                Ok((candidate, candidate_norm))
            },
        )?;
        nonlinear_backtracks += rejected;
        p = next;
        current = candidate;
        updates += 1;
    }
    let fluid_old_volume: f64 = old
        .fluid
        .model()
        .mesh()
        .cell_geometry()
        .iter()
        .map(|g| g.volume_m3())
        .sum();
    let fluid_new_volume: f64 = current
        .fsi
        .endpoint_mesh()
        .cell_geometry()
        .iter()
        .map(|g| g.volume_m3())
        .sum();
    let circuit_change =
        current.circulation.total_volume().value - old.circulation.total_volume().value;
    let source_residual = circuit_change - current.port_volume.iter().sum::<f64>();
    let total_change = circuit_change + (fluid_new_volume - fluid_old_volume);
    let pressure_residual = current.residual.iter().fold(0f64, |a, x| a.max(x.abs()));
    let clock_error = (current.circulation.time_seconds() - current.fsi.solid().time_s()).abs();
    if [
        source_residual,
        total_change,
        pressure_residual,
        clock_error,
    ]
    .iter()
    .any(|v| !v.is_finite())
        || source_residual.abs() > options.coupling.volume_tolerance_m3
        || total_change.abs() > options.coupling.volume_tolerance_m3
        || pressure_residual > options.coupling.pressure_tolerance_pa
        || clock_error > 1e-14_f64.max(current.circulation.time_seconds().abs() * 1e-12)
    {
        return Err(Error::Numerical("FSI circulation acceptance"));
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok((
        Trial {
            fsi: current.fsi,
            circulation: current.circulation,
            network: current.network,
            port_pressures_pa: p,
            port_relative_volumes_m3: current.port_volume,
            port_source_start_m3_s: current.source_start,
            port_source_end_m3_s: current.source_end,
            maximum_pressure_residual_pa: pressure_residual,
            circuit_source_residual_m3: source_residual,
            total_volume_change_m3: total_change,
            pressure_updates: updates,
            pressure_nonlinear_backtracks: nonlinear_backtracks,
            fsi_evaluations: matcher.evaluations,
            network_evaluations: matcher.runner.evaluations,
            network_steps: matcher.runner.steps,
            network_attempts: matcher.runner.attempts,
        },
        current.objective,
        current.midpoint,
    ))
}

/// Whole-run limits. FSI work is charged conservatively as the configured
/// per-probe maxima multiplied by the number of completed pressure probes.
/// Network counters include all pressure probes, not just accepted states.
/// These limits do not bound endpoint model construction, allocation, or
/// wall-clock time.
#[derive(Debug, Clone, Copy, serde::Serialize, serde::Deserialize)]
pub struct RunBudget {
    pub maximum_steps: usize,
    pub maximum_fsi_evaluations: usize,
    pub maximum_network_evaluations: usize,
    pub maximum_network_steps: usize,
    pub maximum_network_attempts: usize,
    pub maximum_sparse_work: u64,
    pub maximum_structural_cell_applications: u64,
    pub maximum_harmonic_cell_applications: u64,
    pub maximum_jacobian_subintervals: u64,
    /// Absolute allowed change in circulation volume plus 3D fluid volume,
    /// relative to the initial state, at every accepted step.
    pub maximum_cumulative_volume_error_m3: f64,
}

#[derive(Debug, Clone, Copy, Default, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct RunUsage {
    pub fsi_evaluations: usize,
    pub network_evaluations: usize,
    pub network_steps: usize,
    pub network_attempts: usize,
    pub admitted_sparse_work: u64,
    pub admitted_structural_cell_applications: u64,
    pub admitted_harmonic_cell_applications: u64,
    pub admitted_jacobian_subintervals: u64,
}

/// Conservative mortar face/sample visit reservations for a whole run.
/// These do not measure visits and exclude construction and vector operations.
#[derive(Debug, Clone, Copy, PartialEq, Eq, serde::Serialize, serde::Deserialize)]
pub struct MortarRunUsage {
    pub maximum_work: u64,
    pub admitted_work: u64,
    pub retry_reserved_work: u64,
}

/// Bounded per-step record; positive relative port volume enters the circuit.
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
pub struct RunStep {
    pub time_s: f64,
    pub dt_s: f64,
    pub port_pressures_pa: Vec<f64>,
    pub port_relative_volumes_m3: Vec<f64>,
    pub port_source_start_m3_s: Vec<f64>,
    pub port_source_end_m3_s: Vec<f64>,
    pub maximum_pressure_residual_pa: f64,
    pub circuit_source_residual_m3: f64,
    pub total_volume_change_m3: f64,
    pub cumulative_volume_change_m3: f64,
    pub fsi_evaluations: usize,
    /// Nonlinear fluid failures rejected during pressure matching.
    pub pressure_nonlinear_backtracks: usize,
    pub network_evaluations: usize,
    /// Network work summed over all pressure probes in this step.
    pub network_steps: usize,
    pub network_attempts: usize,
    pub fsi: tetra_p2_fsi::Diagnostics,
    /// Statistics for the accepted network advance; global usage also counts
    /// the rejected pressure probes.
    pub network: NetworkAdvance,
}

/// An owned, completed run. Failure at any step returns no candidate and does
/// not change the initial states; committing transfers the final states.
pub struct Run<'body, 'mesh> {
    fsi: tetra_p2_fsi::Step<'body, 'mesh>,
    circulation: Circulation,
    steps: Vec<RunStep>,
    usage: RunUsage,
    retry_reservations: RunUsage,
    initial_circuit_volume_m3: f64,
    initial_fluid_volume_m3: f64,
    budget: RunBudget,
    interface_definition: RunDefinition,
    mortar_usage: Option<MortarRunUsage>,
    ports: Vec<Port>,
    source_profile: SourceProfile,
}
impl<'body, 'mesh> Run<'body, 'mesh> {
    pub fn fsi(&self) -> &tetra_p2_fsi::Step<'body, 'mesh> {
        &self.fsi
    }
    pub fn circulation(&self) -> &Circulation {
        &self.circulation
    }
    pub fn steps(&self) -> &[RunStep] {
        &self.steps
    }
    pub fn usage(&self) -> RunUsage {
        self.usage
    }
    /// Returns mortar reservations for mortar-backed runs.
    pub fn mortar_usage(&self) -> Option<MortarRunUsage> {
        self.mortar_usage
    }
    /// Conservative worst-case work charged for failed retryable attempts.
    /// These are reservations, not measurements of completed work.
    pub fn retry_reservations(&self) -> RunUsage {
        self.retry_reservations
    }
    pub fn budget(&self) -> RunBudget {
        self.budget
    }
    /// Original circulation and fluid volumes used for the cumulative ledger.
    pub fn initial_volumes_m3(&self) -> (f64, f64) {
        (self.initial_circuit_volume_m3, self.initial_fluid_volume_m3)
    }
    pub fn commit(self) -> (tetra_p2_fsi::Step<'body, 'mesh>, Circulation) {
        (self.fsi, self.circulation)
    }
}

struct RunContext {
    initial_circuit: f64,
    initial_fluid: f64,
    usage: RunUsage,
    retry_reservations: RunUsage,
    records: Vec<RunStep>,
    budget: RunBudget,
    interface_definition: RunDefinition,
    mortar_usage: Option<MortarRunUsage>,
    ports: Vec<Port>,
    source_profile: SourceProfile,
}

fn volume_with_cancel(mesh: &TetrahedralMesh, cancelled: &impl Fn() -> bool) -> Result<f64> {
    let mut volume = 0.;
    for (i, cell) in mesh.cell_geometry().iter().enumerate() {
        if i % 1024 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        volume += cell.volume_m3();
    }
    if !volume.is_finite() {
        return Err(Error::Numerical("FSI circulation run volume"));
    }
    Ok(volume)
}

fn charged_add(current: u64, per_probe: u64, probes: usize, limit: u64) -> Result<u64> {
    let probes =
        u64::try_from(probes).map_err(|_| Error::ResourceLimit("FSI circulation run work"))?;
    current
        .checked_add(
            per_probe
                .checked_mul(probes)
                .ok_or(Error::ResourceLimit("FSI circulation run work"))?,
        )
        .filter(|v| *v <= limit)
        .ok_or(Error::ResourceLimit("FSI circulation run work"))
}

fn budget_after_reservations(budget: RunBudget, reserved: RunUsage) -> Result<RunBudget> {
    let error = || Error::ResourceLimit("FSI circulation retry budget");
    Ok(RunBudget {
        maximum_fsi_evaluations: budget
            .maximum_fsi_evaluations
            .checked_sub(reserved.fsi_evaluations)
            .ok_or_else(error)?,
        maximum_network_evaluations: budget
            .maximum_network_evaluations
            .checked_sub(reserved.network_evaluations)
            .ok_or_else(error)?,
        maximum_network_steps: budget
            .maximum_network_steps
            .checked_sub(reserved.network_steps)
            .ok_or_else(error)?,
        maximum_network_attempts: budget
            .maximum_network_attempts
            .checked_sub(reserved.network_attempts)
            .ok_or_else(error)?,
        maximum_sparse_work: budget
            .maximum_sparse_work
            .checked_sub(reserved.admitted_sparse_work)
            .ok_or_else(error)?,
        maximum_structural_cell_applications: budget
            .maximum_structural_cell_applications
            .checked_sub(reserved.admitted_structural_cell_applications)
            .ok_or_else(error)?,
        maximum_harmonic_cell_applications: budget
            .maximum_harmonic_cell_applications
            .checked_sub(reserved.admitted_harmonic_cell_applications)
            .ok_or_else(error)?,
        maximum_jacobian_subintervals: budget
            .maximum_jacobian_subintervals
            .checked_sub(reserved.admitted_jacobian_subintervals)
            .ok_or_else(error)?,
        ..budget
    })
}

fn add_usage(a: RunUsage, b: RunUsage) -> Result<RunUsage> {
    let error = || Error::ResourceLimit("FSI circulation retry budget");
    Ok(RunUsage {
        fsi_evaluations: a
            .fsi_evaluations
            .checked_add(b.fsi_evaluations)
            .ok_or_else(error)?,
        network_evaluations: a
            .network_evaluations
            .checked_add(b.network_evaluations)
            .ok_or_else(error)?,
        network_steps: a
            .network_steps
            .checked_add(b.network_steps)
            .ok_or_else(error)?,
        network_attempts: a
            .network_attempts
            .checked_add(b.network_attempts)
            .ok_or_else(error)?,
        admitted_sparse_work: a
            .admitted_sparse_work
            .checked_add(b.admitted_sparse_work)
            .ok_or_else(error)?,
        admitted_structural_cell_applications: a
            .admitted_structural_cell_applications
            .checked_add(b.admitted_structural_cell_applications)
            .ok_or_else(error)?,
        admitted_harmonic_cell_applications: a
            .admitted_harmonic_cell_applications
            .checked_add(b.admitted_harmonic_cell_applications)
            .ok_or_else(error)?,
        admitted_jacobian_subintervals: a
            .admitted_jacobian_subintervals
            .checked_add(b.admitted_jacobian_subintervals)
            .ok_or_else(error)?,
    })
}

fn reserve_retry(options: &Options, step: AdvanceBudget) -> Result<RunUsage> {
    let n = options.maximum_fsi_evaluations;
    if !(1..=256).contains(&n)
        || !(1..=512).contains(&options.coupling.maximum_network_evaluations)
        || step.maximum_steps == 0
        || step.maximum_attempts == 0
        || [
            options.fsi.maximum_sparse_work,
            options.fsi.maximum_structural_cell_applications,
            options.fsi.maximum_harmonic_cell_applications,
            options.fsi.maximum_total_jacobian_subintervals,
        ]
        .contains(&0)
    {
        return Err(Error::InvalidInput("FSI circulation retry limits"));
    }
    let n64 = u64::try_from(n).map_err(|_| Error::ResourceLimit("FSI circulation retry budget"))?;
    let charge = |v: u64| {
        v.checked_mul(n64)
            .ok_or(Error::ResourceLimit("FSI circulation retry budget"))
    };
    Ok(RunUsage {
        fsi_evaluations: n,
        network_evaluations: n.min(options.coupling.maximum_network_evaluations),
        network_steps: step.maximum_steps,
        network_attempts: step.maximum_attempts,
        admitted_sparse_work: charge(options.fsi.maximum_sparse_work)?,
        admitted_structural_cell_applications: charge(
            options.fsi.maximum_structural_cell_applications,
        )?,
        admitted_harmonic_cell_applications: charge(
            options.fsi.maximum_harmonic_cell_applications,
        )?,
        admitted_jacobian_subintervals: charge(options.fsi.maximum_total_jacobian_subintervals)?,
    })
}

fn ensure_usage_within(budget: RunBudget, usage: RunUsage) -> Result<()> {
    if usage.fsi_evaluations > budget.maximum_fsi_evaluations
        || usage.network_evaluations > budget.maximum_network_evaluations
        || usage.network_steps > budget.maximum_network_steps
        || usage.network_attempts > budget.maximum_network_attempts
        || usage.admitted_sparse_work > budget.maximum_sparse_work
        || usage.admitted_structural_cell_applications > budget.maximum_structural_cell_applications
        || usage.admitted_harmonic_cell_applications > budget.maximum_harmonic_cell_applications
        || usage.admitted_jacobian_subintervals > budget.maximum_jacobian_subintervals
    {
        return Err(Error::ResourceLimit("FSI circulation retry budget"));
    }
    Ok(())
}

fn same_offsets(a: Option<&[[[f64; 3]; 6]]>, b: Option<&[[[f64; 3]; 6]]>) -> bool {
    match (a, b) {
        (Some(a), Some(b)) => a == b,
        (None, None) => true,
        (Some(v), None) | (None, Some(v)) => v.iter().flatten().flatten().all(|&x| x == 0.),
    }
}

#[allow(clippy::too_many_arguments)]
fn run_trial<'i, 'body, 'mesh>(
    old: OldState<'i, '_, 'body, 'mesh>,
    input: Inputs<'_>,
    options: &Options,
    step_budget: AdvanceBudget,
    run_budget: RunBudget,
    usage: &mut RunUsage,
    mortar_usage: &mut Option<MortarRunUsage>,
    cancelled: &impl Fn() -> bool,
) -> Result<InterfaceTrial<'i, 'body, 'mesh>> {
    let mut allowed = options
        .maximum_fsi_evaluations
        .min(
            run_budget
                .maximum_fsi_evaluations
                .saturating_sub(usage.fsi_evaluations),
        )
        .min(
            run_budget
                .maximum_network_evaluations
                .saturating_sub(usage.network_evaluations),
        );
    for (per_probe, used, limit) in [
        (
            options.fsi.maximum_sparse_work,
            usage.admitted_sparse_work,
            run_budget.maximum_sparse_work,
        ),
        (
            options.fsi.maximum_structural_cell_applications,
            usage.admitted_structural_cell_applications,
            run_budget.maximum_structural_cell_applications,
        ),
        (
            options.fsi.maximum_harmonic_cell_applications,
            usage.admitted_harmonic_cell_applications,
            run_budget.maximum_harmonic_cell_applications,
        ),
        (
            options.fsi.maximum_total_jacobian_subintervals,
            usage.admitted_jacobian_subintervals,
            run_budget.maximum_jacobian_subintervals,
        ),
    ] {
        if per_probe == 0 {
            return Err(Error::InvalidInput("FSI circulation run work limits"));
        }
        let room = limit.saturating_sub(used) / per_probe;
        allowed = allowed.min(usize::try_from(room).unwrap_or(usize::MAX));
    }
    let mortar_per_probe = match (old.interface, mortar_usage.as_ref()) {
        (TrialInterface::Matching(_), None) => None,
        (TrialInterface::Mortar(interface, limits), Some(ledger)) => {
            let per = tetra_p2_fsi::mortar_work_bound(interface, options.fsi.maximum_iterations)?;
            if per > limits.fsi.maximum_total_mortar_work {
                return Err(Error::ResourceLimit("FSI circulation mortar work"));
            }
            let remaining = ledger
                .maximum_work
                .checked_sub(ledger.retry_reserved_work)
                .and_then(|v| v.checked_sub(ledger.admitted_work))
                .ok_or(Error::ResourceLimit("FSI circulation run mortar work"))?;
            let room = (remaining / per).min(limits.maximum_total_mortar_work / per);
            allowed = allowed.min(usize::try_from(room).unwrap_or(usize::MAX));
            Some(per)
        }
        (TrialInterface::Objective(interface, _, limits), Some(ledger)) => {
            let per = tetra_p2_fsi::objective_mortar_work_bound(
                interface,
                options.fsi.maximum_iterations,
                limits.step.maximum_total_work,
            )?;
            if per > limits.fsi.maximum_total_mortar_work {
                return Err(Error::ResourceLimit("FSI circulation mortar work"));
            }
            let remaining = ledger
                .maximum_work
                .checked_sub(ledger.retry_reserved_work)
                .and_then(|v| v.checked_sub(ledger.admitted_work))
                .ok_or(Error::ResourceLimit("FSI circulation run mortar work"))?;
            let room = (remaining / per).min(limits.maximum_total_mortar_work / per);
            allowed = allowed.min(usize::try_from(room).unwrap_or(usize::MAX));
            Some(per)
        }
        (TrialInterface::ObjectiveMidpoint(interface, _, limits), Some(ledger)) => {
            let per = tetra_p2_fsi::objective_midpoint_mortar_work_bound(
                interface,
                options.fsi.maximum_iterations,
                limits.step,
                limits.force,
            )?;
            if per > limits.fsi.maximum_total_mortar_work {
                return Err(Error::ResourceLimit("FSI circulation mortar work"));
            }
            let remaining = ledger
                .maximum_work
                .checked_sub(ledger.retry_reserved_work)
                .and_then(|v| v.checked_sub(ledger.admitted_work))
                .ok_or(Error::ResourceLimit("FSI circulation run mortar work"))?;
            let room = (remaining / per).min(limits.maximum_total_mortar_work / per);
            allowed = allowed.min(usize::try_from(room).unwrap_or(usize::MAX));
            Some(per)
        }
        _ => return Err(Error::InvalidInput("FSI circulation run interface")),
    };
    let remaining_steps = step_budget.maximum_steps.min(
        run_budget
            .maximum_network_steps
            .saturating_sub(usage.network_steps),
    );
    let remaining_attempts = step_budget.maximum_attempts.min(
        run_budget
            .maximum_network_attempts
            .saturating_sub(usage.network_attempts),
    );
    if allowed == 0 || remaining_steps == 0 || remaining_attempts == 0 {
        return Err(Error::ResourceLimit("FSI circulation run budget"));
    }
    let mut bounded = options.clone();
    bounded.maximum_fsi_evaluations = allowed;
    bounded.coupling.maximum_network_evaluations =
        bounded.coupling.maximum_network_evaluations.min(
            run_budget
                .maximum_network_evaluations
                .saturating_sub(usage.network_evaluations),
        );
    let (trial, objective, midpoint) = trial_with_interface(
        old,
        input,
        &bounded,
        AdvanceBudget {
            maximum_steps: remaining_steps,
            maximum_attempts: remaining_attempts,
        },
        None,
        cancelled,
    )?;
    usage.fsi_evaluations = usage
        .fsi_evaluations
        .checked_add(trial.fsi_evaluations)
        .ok_or(Error::ResourceLimit("FSI circulation run budget"))?;
    usage.network_evaluations = usage
        .network_evaluations
        .checked_add(trial.network_evaluations)
        .ok_or(Error::ResourceLimit("FSI circulation run budget"))?;
    usage.network_steps = usage
        .network_steps
        .checked_add(trial.network_steps)
        .ok_or(Error::ResourceLimit("FSI circulation run budget"))?;
    usage.network_attempts = usage
        .network_attempts
        .checked_add(trial.network_attempts)
        .ok_or(Error::ResourceLimit("FSI circulation run budget"))?;
    usage.admitted_sparse_work = charged_add(
        usage.admitted_sparse_work,
        options.fsi.maximum_sparse_work,
        trial.fsi_evaluations,
        run_budget.maximum_sparse_work,
    )?;
    usage.admitted_structural_cell_applications = charged_add(
        usage.admitted_structural_cell_applications,
        options.fsi.maximum_structural_cell_applications,
        trial.fsi_evaluations,
        run_budget.maximum_structural_cell_applications,
    )?;
    usage.admitted_harmonic_cell_applications = charged_add(
        usage.admitted_harmonic_cell_applications,
        options.fsi.maximum_harmonic_cell_applications,
        trial.fsi_evaluations,
        run_budget.maximum_harmonic_cell_applications,
    )?;
    usage.admitted_jacobian_subintervals = charged_add(
        usage.admitted_jacobian_subintervals,
        options.fsi.maximum_total_jacobian_subintervals,
        trial.fsi_evaluations,
        run_budget.maximum_jacobian_subintervals,
    )?;
    if let (Some(per), Some(ledger)) = (mortar_per_probe, mortar_usage.as_mut()) {
        let available = ledger
            .maximum_work
            .checked_sub(ledger.retry_reserved_work)
            .ok_or(Error::ResourceLimit("FSI circulation run mortar work"))?;
        ledger.admitted_work =
            charged_add(ledger.admitted_work, per, trial.fsi_evaluations, available)?;
    }
    Ok((trial, objective, midpoint))
}

/// Advance prescribed per-step inputs transactionally, including an aggregate
/// budget and a cumulative volume check. The inputs are applied in order; the
/// caller is responsible for consistent external force histories. At most
/// 4096 records are retained. This does not make the experimental FSI model
/// clinically validated or resolve the within-step port waveform.
pub fn run<'body, 'mesh>(
    initial: Old<'_, 'body, 'mesh>,
    inputs: &[Inputs<'_>],
    options: &Options,
    step_budget: AdvanceBudget,
    run_budget: RunBudget,
    cancelled: impl Fn() -> bool,
) -> Result<Run<'body, 'mesh>> {
    run_observed(
        initial,
        inputs,
        options,
        step_budget,
        run_budget,
        |_, _, _| Ok(()),
        cancelled,
    )
    .map(|(run, _)| run)
}

/// Advance as in [`run`], collecting one observation for each accepted step.
/// The observer sees the validated endpoint, its circulation and step record;
/// pressure probes and rejected candidates are never passed to it. An observer
/// error, cancellation or later failed step returns no run or observation list,
/// and leaves the supplied initial states unchanged. External side effects of
/// the caller's observer cannot be rolled back. The step limit bounds the number
/// of observations, but the caller controls their size and computation cost.
pub fn run_observed<'body, 'mesh, T>(
    initial: Old<'_, 'body, 'mesh>,
    inputs: &[Inputs<'_>],
    options: &Options,
    step_budget: AdvanceBudget,
    run_budget: RunBudget,
    observe: impl FnMut(&tetra_p2_fsi::Step<'body, 'mesh>, &Circulation, &RunStep) -> Result<T>,
    cancelled: impl Fn() -> bool,
) -> Result<(Run<'body, 'mesh>, Vec<T>)> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    let initial_circuit = initial.circulation.total_volume().value;
    let initial_fluid = volume_with_cancel(initial.fluid.model().mesh(), &cancelled)?;
    if !initial_circuit.is_finite() {
        return Err(Error::Numerical("FSI circulation run volume"));
    }
    let context = RunContext {
        initial_circuit,
        initial_fluid,
        usage: RunUsage::default(),
        retry_reservations: RunUsage::default(),
        records: Vec::new(),
        budget: run_budget,
        interface_definition: RunDefinition::Matching(initial.interface.definition()),
        mortar_usage: None,
        ports: options.ports.clone(),
        source_profile: options.source_profile,
    };
    advance_run(
        initial.into(),
        inputs,
        options,
        step_budget,
        context,
        observe,
        cancelled,
    )
}

/// Advance a mortar-backed circulation run with a whole-run mortar work cap.
/// The cap reserves face/sample visits, not total CPU or construction work.
#[allow(clippy::too_many_arguments)]
pub fn run_mortar<'body, 'mesh>(
    initial: MortarOld<'_, 'body, 'mesh>,
    inputs: &[Inputs<'_>],
    options: &Options,
    mortar: MortarCirculationOptions,
    step_budget: AdvanceBudget,
    run_budget: RunBudget,
    maximum_mortar_work: u64,
    cancelled: impl Fn() -> bool,
) -> Result<Run<'body, 'mesh>> {
    run_mortar_observed(
        initial,
        inputs,
        options,
        mortar,
        step_budget,
        run_budget,
        maximum_mortar_work,
        |_, _, _| Ok(()),
        cancelled,
    )
    .map(|(run, _)| run)
}

/// Like [`run_mortar`], with an observation for each accepted step.
/// Observer side effects are the caller's responsibility.
#[allow(clippy::too_many_arguments)]
pub fn run_mortar_observed<'body, 'mesh, T>(
    initial: MortarOld<'_, 'body, 'mesh>,
    inputs: &[Inputs<'_>],
    options: &Options,
    mortar: MortarCirculationOptions,
    step_budget: AdvanceBudget,
    run_budget: RunBudget,
    maximum_mortar_work: u64,
    observe: impl FnMut(&tetra_p2_fsi::Step<'body, 'mesh>, &Circulation, &RunStep) -> Result<T>,
    cancelled: impl Fn() -> bool,
) -> Result<(Run<'body, 'mesh>, Vec<T>)> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if maximum_mortar_work == 0 {
        return Err(Error::InvalidInput("FSI circulation run mortar work"));
    }
    let initial_circuit = initial.circulation.total_volume().value;
    let initial_fluid = volume_with_cancel(initial.fluid.model().mesh(), &cancelled)?;
    if !initial_circuit.is_finite() {
        return Err(Error::Numerical("FSI circulation run volume"));
    }
    let context = RunContext {
        initial_circuit,
        initial_fluid,
        usage: RunUsage::default(),
        retry_reservations: RunUsage::default(),
        records: Vec::new(),
        budget: run_budget,
        interface_definition: RunDefinition::Mortar(initial.interface.definition()),
        mortar_usage: Some(MortarRunUsage {
            maximum_work: maximum_mortar_work,
            admitted_work: 0,
            retry_reserved_work: 0,
        }),
        ports: options.ports.clone(),
        source_profile: options.source_profile,
    };
    advance_run(
        OldState::mortar(initial, mortar),
        inputs,
        options,
        step_budget,
        context,
        observe,
        cancelled,
    )
}

/// Continue a completed run without resetting its original volume baseline or
/// aggregate work budget. The original run remains usable if this call fails.
pub fn continue_run<'body, 'mesh>(
    previous: &Run<'body, 'mesh>,
    interface: &SurfaceMotion<'_>,
    inputs: &[Inputs<'_>],
    options: &Options,
    step_budget: AdvanceBudget,
    cancelled: impl Fn() -> bool,
) -> Result<Run<'body, 'mesh>> {
    continue_run_observed(
        previous,
        interface,
        inputs,
        options,
        step_budget,
        |_, _, _| Ok(()),
        cancelled,
    )
    .map(|(run, _)| run)
}

/// Like [`continue_run`], with one returned observation per newly accepted
/// step. Observer side effects are the caller's responsibility. Interface
/// reference geometry, mapping, port assignment and source profile must match
/// the original run; other solver options may change explicitly. The original
/// run's budget is retained, and at most 4096 total records can be retained.
pub fn continue_run_observed<'body, 'mesh, T>(
    previous: &Run<'body, 'mesh>,
    interface: &SurfaceMotion<'_>,
    inputs: &[Inputs<'_>],
    options: &Options,
    step_budget: AdvanceBudget,
    observe: impl FnMut(&tetra_p2_fsi::Step<'body, 'mesh>, &Circulation, &RunStep) -> Result<T>,
    cancelled: impl Fn() -> bool,
) -> Result<(Run<'body, 'mesh>, Vec<T>)> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if RunDefinition::Matching(interface.definition()) != previous.interface_definition
        || !std::ptr::eq(
            interface.structural_reference(),
            previous.fsi.solid().body().mesh(),
        )
        || options.source_profile != previous.source_profile
        || options.ports.len() != previous.ports.len()
        || options
            .ports
            .iter()
            .zip(&previous.ports)
            .any(|(a, b)| a.compartment != b.compartment || a.faces != b.faces)
    {
        return Err(Error::InvalidInput(
            "FSI circulation continuation definition",
        ));
    }
    if let Some(first) = inputs.first() {
        if !same_offsets(
            previous.fsi.endpoint_port_traction_offsets_pa(),
            first.port_traction_offsets.map(|o| o.old_pa),
        ) {
            return Err(Error::InvalidInput("FSI circulation traction history"));
        }
    }
    let model = previous.fsi.endpoint_model(&cancelled)?;
    let fluid = previous.fsi.bind_fluid(&model)?;
    let old = Old {
        interface,
        fluid: &fluid,
        solid: previous.fsi.solid(),
        circulation: &previous.circulation,
        face_pressure_pa: previous.fsi.endpoint_port_pressure_pa(),
    };
    let context = RunContext {
        initial_circuit: previous.initial_circuit_volume_m3,
        initial_fluid: previous.initial_fluid_volume_m3,
        usage: previous.usage,
        retry_reservations: previous.retry_reservations,
        records: previous.steps.clone(),
        budget: previous.budget,
        interface_definition: previous.interface_definition.clone(),
        mortar_usage: previous.mortar_usage,
        ports: previous.ports.clone(),
        source_profile: previous.source_profile,
    };
    advance_run(
        old.into(),
        inputs,
        options,
        step_budget,
        context,
        observe,
        cancelled,
    )
}

/// Continue a mortar-backed run, retaining its original volume and work limits.
pub fn continue_mortar_run<'body, 'mesh>(
    previous: &Run<'body, 'mesh>,
    interface: &CoplanarMortar<'_>,
    inputs: &[Inputs<'_>],
    options: &Options,
    mortar: MortarCirculationOptions,
    step_budget: AdvanceBudget,
    cancelled: impl Fn() -> bool,
) -> Result<Run<'body, 'mesh>> {
    continue_mortar_run_observed(
        previous,
        interface,
        inputs,
        options,
        mortar,
        step_budget,
        |_, _, _| Ok(()),
        cancelled,
    )
    .map(|(run, _)| run)
}

/// Continue only if the assembled mortar, structural reference, ports and
/// source profile match the original run. The constructed mortar's solver
/// options are part of its identity; FSI and circulation limits may change.
#[allow(clippy::too_many_arguments)]
pub fn continue_mortar_run_observed<'body, 'mesh, T>(
    previous: &Run<'body, 'mesh>,
    interface: &CoplanarMortar<'_>,
    inputs: &[Inputs<'_>],
    options: &Options,
    mortar: MortarCirculationOptions,
    step_budget: AdvanceBudget,
    observe: impl FnMut(&tetra_p2_fsi::Step<'body, 'mesh>, &Circulation, &RunStep) -> Result<T>,
    cancelled: impl Fn() -> bool,
) -> Result<(Run<'body, 'mesh>, Vec<T>)> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if RunDefinition::Mortar(interface.definition()) != previous.interface_definition
        || previous.mortar_usage.is_none()
        || !std::ptr::eq(
            interface.overlap().transfer.structural_mesh(),
            previous.fsi.solid().body().mesh(),
        )
        || options.source_profile != previous.source_profile
        || options.ports.len() != previous.ports.len()
        || options
            .ports
            .iter()
            .zip(&previous.ports)
            .any(|(a, b)| a.compartment != b.compartment || a.faces != b.faces)
    {
        return Err(Error::InvalidInput(
            "FSI circulation continuation definition",
        ));
    }
    if let Some(first) = inputs.first() {
        if !same_offsets(
            previous.fsi.endpoint_port_traction_offsets_pa(),
            first.port_traction_offsets.map(|o| o.old_pa),
        ) {
            return Err(Error::InvalidInput("FSI circulation traction history"));
        }
    }
    let model = previous.fsi.endpoint_model(&cancelled)?;
    let fluid = previous.fsi.bind_fluid(&model)?;
    let old = MortarOld {
        interface,
        fluid: &fluid,
        solid: previous.fsi.solid(),
        circulation: &previous.circulation,
        face_pressure_pa: previous.fsi.endpoint_port_pressure_pa(),
    };
    let context = RunContext {
        initial_circuit: previous.initial_circuit_volume_m3,
        initial_fluid: previous.initial_fluid_volume_m3,
        usage: previous.usage,
        retry_reservations: previous.retry_reservations,
        records: previous.steps.clone(),
        budget: previous.budget,
        interface_definition: previous.interface_definition.clone(),
        mortar_usage: previous.mortar_usage,
        ports: previous.ports.clone(),
        source_profile: previous.source_profile,
    };
    advance_run(
        OldState::mortar(old, mortar),
        inputs,
        options,
        step_budget,
        context,
        observe,
        cancelled,
    )
}

/// Result of a single owned continuation attempt. A rejection returns the
/// unchanged physical state; when charged, its run carries a conservative
/// reservation for all work that the failed call could have consumed.
pub enum ContinuationAttempt<'body, 'mesh, T> {
    Advanced {
        run: Run<'body, 'mesh>,
        observations: Vec<T>,
    },
    Rejected {
        run: Run<'body, 'mesh>,
        error: Error,
        reservation_charged: bool,
    },
}

/// Attempt one continuation step while retaining a budgeted state on failure.
/// Before executing, the whole run must have room for the configured maximum
/// FSI probes and network work of this attempt. A successful attempt records
/// measured work normally; a failed call reserves that full upper bound.
/// No errors are swallowed: the caller receives the error and decides whether
/// to retry. Observer side effects remain the caller's responsibility.
pub fn attempt_continue_observed<'body, 'mesh, T>(
    mut previous: Run<'body, 'mesh>,
    interface: &SurfaceMotion<'_>,
    input: Inputs<'_>,
    options: &Options,
    step_budget: AdvanceBudget,
    observe: impl FnMut(&tetra_p2_fsi::Step<'body, 'mesh>, &Circulation, &RunStep) -> Result<T>,
    cancelled: impl Fn() -> bool,
) -> ContinuationAttempt<'body, 'mesh, T> {
    let preflight = (|| {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        if previous.steps.len() >= previous.budget.maximum_steps {
            return Err(Error::ResourceLimit("FSI circulation run steps"));
        }
        let reservation = reserve_retry(options, step_budget)?;
        let total = add_usage(
            add_usage(previous.usage, previous.retry_reservations)?,
            reservation,
        )?;
        ensure_usage_within(previous.budget, total)?;
        Ok(reservation)
    })();
    let reservation = match preflight {
        Ok(v) => v,
        Err(error) => {
            return ContinuationAttempt::Rejected {
                run: previous,
                error,
                reservation_charged: false,
            };
        }
    };
    match continue_run_observed(
        &previous,
        interface,
        &[input],
        options,
        step_budget,
        observe,
        cancelled,
    ) {
        Ok((run, observations)) => ContinuationAttempt::Advanced { run, observations },
        Err(error) => {
            // Preflight checked the exact addition, so this cannot overflow.
            previous.retry_reservations = add_usage(previous.retry_reservations, reservation)
                .expect("retry reservation was preflight checked");
            ContinuationAttempt::Rejected {
                run: previous,
                error,
                reservation_charged: true,
            }
        }
    }
}

/// Like [`attempt_continue_observed`] without endpoint observations.
pub fn attempt_continue<'body, 'mesh>(
    previous: Run<'body, 'mesh>,
    interface: &SurfaceMotion<'_>,
    input: Inputs<'_>,
    options: &Options,
    step_budget: AdvanceBudget,
    cancelled: impl Fn() -> bool,
) -> ContinuationAttempt<'body, 'mesh, ()> {
    attempt_continue_observed(
        previous,
        interface,
        input,
        options,
        step_budget,
        |_, _, _| Ok(()),
        cancelled,
    )
}

/// Attempt one mortar continuation with worst-case retry reservations.
/// Rejection returns the unchanged physical state and, after preflight,
/// charges both the ordinary run budget and the mortar work ledger.
#[allow(clippy::too_many_arguments)]
pub fn attempt_continue_mortar_observed<'body, 'mesh, T>(
    mut previous: Run<'body, 'mesh>,
    interface: &CoplanarMortar<'_>,
    input: Inputs<'_>,
    options: &Options,
    mortar: MortarCirculationOptions,
    step_budget: AdvanceBudget,
    observe: impl FnMut(&tetra_p2_fsi::Step<'body, 'mesh>, &Circulation, &RunStep) -> Result<T>,
    cancelled: impl Fn() -> bool,
) -> ContinuationAttempt<'body, 'mesh, T> {
    let preflight = (|| {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        if previous.steps.len() >= previous.budget.maximum_steps {
            return Err(Error::ResourceLimit("FSI circulation run steps"));
        }
        let reservation = reserve_retry(options, step_budget)?;
        let total = add_usage(
            add_usage(previous.usage, previous.retry_reservations)?,
            reservation,
        )?;
        ensure_usage_within(previous.budget, total)?;
        let per = tetra_p2_fsi::mortar_work_bound(interface, options.fsi.maximum_iterations)?;
        let mortar_reservation = mortar_work_bound(
            interface,
            options.fsi.maximum_iterations,
            options.maximum_fsi_evaluations,
        )?;
        if per > mortar.fsi.maximum_total_mortar_work
            || mortar_reservation > mortar.maximum_total_mortar_work
        {
            return Err(Error::ResourceLimit("FSI circulation mortar work"));
        }
        let ledger = previous
            .mortar_usage
            .ok_or(Error::InvalidInput("FSI circulation run interface"))?;
        let total_mortar = ledger
            .admitted_work
            .checked_add(ledger.retry_reserved_work)
            .and_then(|v| v.checked_add(mortar_reservation))
            .ok_or(Error::ResourceLimit("FSI circulation run mortar work"))?;
        if total_mortar > ledger.maximum_work {
            return Err(Error::ResourceLimit("FSI circulation run mortar work"));
        }
        Ok((reservation, mortar_reservation))
    })();
    let (reservation, mortar_reservation) = match preflight {
        Ok(v) => v,
        Err(error) => {
            return ContinuationAttempt::Rejected {
                run: previous,
                error,
                reservation_charged: false,
            };
        }
    };
    match continue_mortar_run_observed(
        &previous,
        interface,
        &[input],
        options,
        mortar,
        step_budget,
        observe,
        cancelled,
    ) {
        Ok((run, observations)) => ContinuationAttempt::Advanced { run, observations },
        Err(error) => {
            previous.retry_reservations = add_usage(previous.retry_reservations, reservation)
                .expect("retry reservation was preflight checked");
            let ledger = previous
                .mortar_usage
                .as_mut()
                .expect("mortar ledger was preflight checked");
            ledger.retry_reserved_work = ledger
                .retry_reserved_work
                .checked_add(mortar_reservation)
                .expect("mortar reservation was preflight checked");
            ContinuationAttempt::Rejected {
                run: previous,
                error,
                reservation_charged: true,
            }
        }
    }
}

/// Like [`attempt_continue_mortar_observed`] without observations.
pub fn attempt_continue_mortar<'body, 'mesh>(
    previous: Run<'body, 'mesh>,
    interface: &CoplanarMortar<'_>,
    input: Inputs<'_>,
    options: &Options,
    mortar: MortarCirculationOptions,
    step_budget: AdvanceBudget,
    cancelled: impl Fn() -> bool,
) -> ContinuationAttempt<'body, 'mesh, ()> {
    attempt_continue_mortar_observed(
        previous,
        interface,
        input,
        options,
        mortar,
        step_budget,
        |_, _, _| Ok(()),
        cancelled,
    )
}

fn advance_run<'body, 'mesh, T>(
    initial: OldState<'_, '_, 'body, 'mesh>,
    inputs: &[Inputs<'_>],
    options: &Options,
    step_budget: AdvanceBudget,
    context: RunContext,
    mut observe: impl FnMut(&tetra_p2_fsi::Step<'body, 'mesh>, &Circulation, &RunStep) -> Result<T>,
    cancelled: impl Fn() -> bool,
) -> Result<(Run<'body, 'mesh>, Vec<T>)> {
    let RunContext {
        initial_circuit,
        initial_fluid,
        mut usage,
        retry_reservations,
        mut records,
        budget: run_budget,
        interface_definition,
        mut mortar_usage,
        ports,
        source_profile,
    } = context;
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if inputs.is_empty()
        || run_budget.maximum_steps == 0
        || run_budget.maximum_steps > 4096
        || !(1..=256).contains(&options.maximum_fsi_evaluations)
        || !(1..=512).contains(&options.coupling.maximum_network_evaluations)
        || !run_budget.maximum_cumulative_volume_error_m3.is_finite()
        || run_budget.maximum_cumulative_volume_error_m3 <= 0.
    {
        return Err(Error::InvalidInput(
            "FSI circulation run steps or tolerance",
        ));
    }
    if records
        .len()
        .checked_add(inputs.len())
        .is_none_or(|n| n > run_budget.maximum_steps)
    {
        return Err(Error::ResourceLimit("FSI circulation run steps"));
    }
    let interface = initial.interface;
    let available_budget = budget_after_reservations(run_budget, retry_reservations)?;
    let mut observations = Vec::with_capacity(inputs.len());
    let mut state: Option<(tetra_p2_fsi::Step<'body, 'mesh>, Circulation)> = None;
    for &input in inputs {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let (trial, _, _) = match &state {
            None => run_trial(
                initial,
                input,
                options,
                step_budget,
                available_budget,
                &mut usage,
                &mut mortar_usage,
                &cancelled,
            )?,
            Some((fsi, circulation)) => {
                if !same_offsets(
                    fsi.endpoint_port_traction_offsets_pa(),
                    input.port_traction_offsets.map(|o| o.old_pa),
                ) {
                    return Err(Error::InvalidInput("FSI circulation traction history"));
                }
                let model = fsi.endpoint_model(&cancelled)?;
                let fluid = fsi.bind_fluid(&model)?;
                let old = OldState {
                    interface,
                    fluid: &fluid,
                    solid: fsi.solid(),
                    circulation,
                    face_pressure_pa: fsi.endpoint_port_pressure_pa(),
                };
                run_trial(
                    old,
                    input,
                    options,
                    step_budget,
                    available_budget,
                    &mut usage,
                    &mut mortar_usage,
                    &cancelled,
                )?
            }
        };
        let volume = (trial.circulation.total_volume().value - initial_circuit)
            + (volume_with_cancel(trial.fsi.endpoint_mesh(), &cancelled)? - initial_fluid);
        if !volume.is_finite() || volume.abs() > run_budget.maximum_cumulative_volume_error_m3 {
            return Err(Error::Numerical("FSI circulation cumulative volume"));
        }
        let record = RunStep {
            time_s: trial.fsi.solid().time_s(),
            dt_s: input.dt_s,
            port_pressures_pa: trial.port_pressures_pa.clone(),
            port_relative_volumes_m3: trial.port_relative_volumes_m3.clone(),
            port_source_start_m3_s: trial.port_source_start_m3_s.clone(),
            port_source_end_m3_s: trial.port_source_end_m3_s.clone(),
            maximum_pressure_residual_pa: trial.maximum_pressure_residual_pa,
            circuit_source_residual_m3: trial.circuit_source_residual_m3,
            total_volume_change_m3: trial.total_volume_change_m3,
            cumulative_volume_change_m3: volume,
            fsi_evaluations: trial.fsi_evaluations,
            pressure_nonlinear_backtracks: trial.pressure_nonlinear_backtracks,
            network_evaluations: trial.network_evaluations,
            network_steps: trial.network_steps,
            network_attempts: trial.network_attempts,
            fsi: trial.fsi.diagnostics,
            network: trial.network.clone(),
        };
        observations.push(observe(&trial.fsi, &trial.circulation, &record)?);
        records.push(record);
        state = Some(trial.commit());
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    let (fsi, circulation) = state.ok_or(Error::InvalidInput("FSI circulation empty run"))?;
    Ok((
        Run {
            fsi,
            circulation,
            steps: records,
            usage,
            retry_reservations,
            initial_circuit_volume_m3: initial_circuit,
            initial_fluid_volume_m3: initial_fluid,
            budget: run_budget,
            interface_definition,
            mortar_usage,
            ports,
            source_profile,
        },
        observations,
    ))
}

#[cfg(test)]
mod tests {
    use super::{
        Options, Port, RunBudget, RunUsage, add_usage, budget_after_reservations,
        ensure_usage_within, pressure_jacobian_probe, pressure_line_search, reserve_retry,
        validate_face_connectivity, validate_kinetic_port_conventions,
    };
    use hemo_core::Error;
    use hemo_geom::{Point3, volume::TetrahedralMesh};
    use hemo_solver_1d::network::AdvanceBudget;

    #[test]
    fn port_pressure_conventions_must_be_uniform_within_each_port() {
        let ports = vec![
            Port {
                faces: vec![1, 2],
                compartment: 0,
            },
            Port {
                faces: vec![3, 4],
                compartment: 1,
            },
        ];
        assert!(validate_kinetic_port_conventions(&ports, &[]).is_ok());
        assert!(validate_kinetic_port_conventions(&ports, &[1, 2]).is_ok());
        assert!(validate_kinetic_port_conventions(&ports, &[1, 2, 3, 4]).is_ok());
        assert!(matches!(
            validate_kinetic_port_conventions(&ports, &[1]),
            Err(Error::InvalidInput(
                "FSI circulation mixed pressure convention"
            ))
        ));
    }

    #[test]
    fn jacobian_probe_shrinks_only_recoverable_failures() {
        let mut visited = Vec::new();
        let (value, step, rejected) = pressure_jacobian_probe(&[10.], 0, 1., |p| {
            visited.push(p[0]);
            if p[0] > 10.25 {
                Err(Error::Numerical("P2 Newton line search"))
            } else {
                Ok(p[0])
            }
        })
        .unwrap();
        assert_eq!(visited, [11., 10.5, 10.25]);
        assert_eq!(value, 10.25);
        assert_eq!(step, 0.25);
        assert_eq!(rejected, 2);
        for error in [
            Error::Cancelled,
            Error::ResourceLimit("FSI circulation evaluations"),
            Error::Numerical("tetra ILU pivot"),
        ] {
            let mut calls = 0;
            let result = pressure_jacobian_probe::<()>(&[10.], 0, 1., |_| {
                calls += 1;
                Err(error.clone())
            });
            assert!(matches!(result, Err(ref e) if *e == error));
            assert_eq!(calls, 1);
        }
        let mut calls = 0;
        let result = pressure_jacobian_probe::<()>(&[10.], 0, 1., |_| {
            calls += 1;
            Err(Error::Numerical("P2 nonlinear iteration limit"))
        });
        assert!(matches!(
            result,
            Err(Error::Numerical("P2 nonlinear iteration limit"))
        ));
        assert_eq!(calls, 9);
        assert!(matches!(
            pressure_jacobian_probe(&[1e300], 0, 1., |_| Ok(())),
            Err(Error::Numerical("FSI circulation pressure probe"))
        ));
    }

    #[test]
    fn failed_retry_reservations_bound_every_work_category() {
        let options = Options {
            maximum_fsi_evaluations: 2,
            ..Default::default()
        };
        let step = AdvanceBudget {
            maximum_steps: 9,
            maximum_attempts: 13,
        };
        let reservation = reserve_retry(&options, step).unwrap();
        assert_eq!(reservation.fsi_evaluations, 2);
        assert_eq!(reservation.network_evaluations, 2);
        assert_eq!(reservation.network_steps, 9);
        assert_eq!(reservation.network_attempts, 13);
        assert_eq!(
            reservation.admitted_sparse_work,
            2 * options.fsi.maximum_sparse_work
        );
        let twice = add_usage(reservation, reservation).unwrap();
        let budget = RunBudget {
            maximum_steps: 4,
            maximum_fsi_evaluations: twice.fsi_evaluations,
            maximum_network_evaluations: twice.network_evaluations,
            maximum_network_steps: twice.network_steps,
            maximum_network_attempts: twice.network_attempts,
            maximum_sparse_work: twice.admitted_sparse_work,
            maximum_structural_cell_applications: twice.admitted_structural_cell_applications,
            maximum_harmonic_cell_applications: twice.admitted_harmonic_cell_applications,
            maximum_jacobian_subintervals: twice.admitted_jacobian_subintervals,
            maximum_cumulative_volume_error_m3: 1e-12,
        };
        ensure_usage_within(budget, twice).unwrap();
        let remaining = budget_after_reservations(budget, reservation).unwrap();
        ensure_usage_within(remaining, reservation).unwrap();
        let over = add_usage(twice, reservation).unwrap();
        assert!(matches!(
            ensure_usage_within(budget, over),
            Err(Error::ResourceLimit("FSI circulation retry budget"))
        ));
        assert!(matches!(
            add_usage(
                RunUsage {
                    network_steps: usize::MAX,
                    ..Default::default()
                },
                reservation
            ),
            Err(Error::ResourceLimit("FSI circulation retry budget"))
        ));
        let bad = Options {
            maximum_fsi_evaluations: 0,
            ..options.clone()
        };
        assert!(matches!(
            reserve_retry(&bad, step),
            Err(Error::InvalidInput("FSI circulation retry limits"))
        ));
    }

    #[test]
    fn pressure_search_retries_only_nonlinear_convergence_failures() {
        let mut visited = Vec::new();
        let (p, result, failed) = pressure_line_search(&[0.], &[4.], 2., 3, |x| {
            visited.push(x[0]);
            if x[0] > 2. {
                Err(Error::Numerical("P2 nonlinear iteration limit"))
            } else {
                Ok((x[0], (x[0] - 1.).abs()))
            }
        })
        .unwrap();
        assert_eq!(visited, [4., 2.]);
        assert_eq!(p, [2.]);
        assert_eq!(result, 2.);
        assert_eq!(failed, 1);
        let (_, _, failed) = pressure_line_search(&[0.], &[4.], 2., 3, |x| {
            if x[0] > 2. {
                Err(Error::Numerical("P2 Newton line search"))
            } else {
                Ok(((), 1.))
            }
        })
        .unwrap();
        assert_eq!(failed, 1);
        for error in [
            Error::Cancelled,
            Error::ResourceLimit("FSI circulation evaluations"),
            Error::Numerical("tetra ILU pivot"),
        ] {
            let mut calls = 0;
            let result = pressure_line_search::<()>(&[0.], &[4.], 2., 3, |_| {
                calls += 1;
                Err(error.clone())
            });
            assert!(matches!(result, Err(ref e) if *e == error));
            assert_eq!(calls, 1);
        }
        let mut calls = 0;
        let result = pressure_line_search::<()>(&[0.], &[4.], 2., 2, |_| {
            calls += 1;
            Err(Error::Numerical("P2 nonlinear iteration limit"))
        });
        assert!(matches!(
            result,
            Err(Error::Numerical("FSI circulation line search"))
        ));
        assert_eq!(calls, 2);
    }

    #[test]
    fn declared_domain_requires_face_connectivity() {
        let connected = TetrahedralMesh::new(
            vec![
                Point3::new(0., 0., 0.),
                Point3::new(1., 0., 0.),
                Point3::new(0., 1., 0.),
                Point3::new(0., 0., 1.),
                Point3::new(0., 0., -1.),
            ],
            vec![[0, 1, 2, 3], [0, 1, 2, 4]],
            Default::default(),
            || false,
        )
        .unwrap();
        assert!(validate_face_connectivity(&connected, &|| false).is_ok());
        assert!(matches!(
            validate_face_connectivity(&connected, &|| true),
            Err(Error::Cancelled)
        ));
        let separated = TetrahedralMesh::new(
            vec![
                Point3::new(0., 0., 0.),
                Point3::new(1., 0., 0.),
                Point3::new(0., 1., 0.),
                Point3::new(0., 0., 1.),
                Point3::new(2., 0., 0.),
                Point3::new(3., 0., 0.),
                Point3::new(2., 1., 0.),
                Point3::new(2., 0., 1.),
            ],
            vec![[0, 1, 2, 3], [4, 5, 6, 7]],
            Default::default(),
            || false,
        )
        .unwrap();
        assert!(matches!(
            validate_face_connectivity(&separated, &|| false),
            Err(Error::InvalidInput(
                "FSI external domain is not face connected"
            ))
        ));
    }
}
