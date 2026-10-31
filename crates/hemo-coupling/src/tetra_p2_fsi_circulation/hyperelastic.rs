//! Transactional finite-strain FSI and circulation steps.
use super::{
    Inputs, MortarCirculationOptions, ObjectiveCirculationOptions,
    ObjectiveMidpointCirculationOptions, Options, SourceProfile, mesh_face_flux, mortar_work_bound,
    objective_midpoint_mortar_work_bound, objective_mortar_work_bound, pressure_jacobian_probe,
    pressure_line_search, validate_declared_domain, validate_kinetic_port_conventions,
};
use crate::{
    Circulation,
    surface_motion::SurfaceMotion,
    surface_overlap::{CoplanarMortar, ObjectiveMortar, ObjectiveStep},
    tetra_multiscale::{Runner, validate_ports},
    tetra_p2_fsi,
};
use hemo_core::{Error, Result};
use hemo_mechanics::hyperelastic::dynamics;
use hemo_solver_1d::network::{AdvanceBudget, NetworkAdvance};
use hemo_solver_3d::tetra_p2;
use nalgebra::{DMatrix, DVector};

/// Old accepted states and pressures applied to traction faces in model order.
#[derive(Clone, Copy)]
pub struct HyperelasticOld<'s, 'body, 'mesh> {
    pub interface: &'s SurfaceMotion<'s>,
    pub fluid: &'s tetra_p2::State<'s, 's>,
    pub solid: &'s dynamics::State<'body, 'mesh>,
    pub circulation: &'s Circulation,
    pub face_pressure_pa: &'s [f64],
}

/// Old accepted finite-strain states on a fixed-reference coplanar mortar.
#[derive(Clone, Copy)]
pub struct HyperelasticMortarOld<'s, 'body, 'mesh> {
    pub interface: &'s CoplanarMortar<'s>,
    pub fluid: &'s tetra_p2::State<'s, 's>,
    pub solid: &'s dynamics::State<'body, 'mesh>,
    pub circulation: &'s Circulation,
    pub face_pressure_pa: &'s [f64],
}

/// Old finite-strain states and the accepted objective-interface history.
#[derive(Clone, Copy)]
pub struct HyperelasticObjectiveOld<'i, 's, 'body, 'mesh> {
    pub interface: &'i ObjectiveMortar<'i>,
    pub previous: Option<&'s ObjectiveStep<'i, 'i>>,
    pub fluid: &'s tetra_p2::State<'s, 's>,
    pub solid: &'s dynamics::State<'body, 'mesh>,
    pub circulation: &'s Circulation,
    pub face_pressure_pa: &'s [f64],
}

/// Old finite-strain states and accepted objective midpoint history.
#[derive(Clone, Copy)]
pub struct HyperelasticObjectiveMidpointOld<'i, 's, 'body, 'mesh> {
    pub interface: &'i ObjectiveMortar<'i>,
    pub previous: Option<&'s tetra_p2_fsi::HyperelasticObjectiveMidpointHistory<'i, 'i>>,
    pub fluid: &'s tetra_p2::State<'s, 's>,
    pub solid: &'s dynamics::State<'body, 'mesh>,
    pub circulation: &'s Circulation,
    pub face_pressure_pa: &'s [f64],
}

/// An accepted pressure-matched finite-strain midpoint trial and history.
pub struct HyperelasticObjectiveMidpointTrial<'i, 'body, 'mesh> {
    pub trial: HyperelasticTrial<'body, 'mesh>,
    pub history: tetra_p2_fsi::HyperelasticObjectiveMidpointHistory<'i, 'i>,
}

/// An accepted pressure-matched trial and its objective history.
pub struct HyperelasticObjectiveTrial<'i, 'body, 'mesh> {
    pub trial: HyperelasticTrial<'body, 'mesh>,
    pub interface: ObjectiveStep<'i, 'i>,
}

#[derive(Clone, Copy)]
enum Interface<'i, 's> {
    Matching(&'s SurfaceMotion<'s>),
    Mortar(&'s CoplanarMortar<'s>, MortarCirculationOptions),
    Objective(
        &'i ObjectiveMortar<'i>,
        Option<&'s ObjectiveStep<'i, 'i>>,
        ObjectiveCirculationOptions,
    ),
    ObjectiveMidpoint(
        &'i ObjectiveMortar<'i>,
        Option<&'s tetra_p2_fsi::HyperelasticObjectiveMidpointHistory<'i, 'i>>,
        ObjectiveMidpointCirculationOptions,
    ),
}

#[derive(Clone, Copy)]
struct OldState<'i, 's, 'body, 'mesh> {
    interface: Interface<'i, 's>,
    fluid: &'s tetra_p2::State<'s, 's>,
    solid: &'s dynamics::State<'body, 'mesh>,
    circulation: &'s Circulation,
    face_pressure_pa: &'s [f64],
}

impl<'s, 'body, 'mesh> From<HyperelasticOld<'s, 'body, 'mesh>> for OldState<'s, 's, 'body, 'mesh> {
    fn from(old: HyperelasticOld<'s, 'body, 'mesh>) -> Self {
        Self {
            interface: Interface::Matching(old.interface),
            fluid: old.fluid,
            solid: old.solid,
            circulation: old.circulation,
            face_pressure_pa: old.face_pressure_pa,
        }
    }
}

impl<'i, 's, 'body, 'mesh> OldState<'i, 's, 'body, 'mesh> {
    fn objective(
        old: HyperelasticObjectiveOld<'i, 's, 'body, 'mesh>,
        limits: ObjectiveCirculationOptions,
    ) -> Self {
        Self {
            interface: Interface::Objective(old.interface, old.previous, limits),
            fluid: old.fluid,
            solid: old.solid,
            circulation: old.circulation,
            face_pressure_pa: old.face_pressure_pa,
        }
    }
    fn objective_midpoint(
        old: HyperelasticObjectiveMidpointOld<'i, 's, 'body, 'mesh>,
        limits: ObjectiveMidpointCirculationOptions,
    ) -> Self {
        Self {
            interface: Interface::ObjectiveMidpoint(old.interface, old.previous, limits),
            fluid: old.fluid,
            solid: old.solid,
            circulation: old.circulation,
            face_pressure_pa: old.face_pressure_pa,
        }
    }
    fn mortar(
        old: HyperelasticMortarOld<'s, 'body, 'mesh>,
        limits: MortarCirculationOptions,
    ) -> Self {
        Self {
            interface: Interface::Mortar(old.interface, limits),
            fluid: old.fluid,
            solid: old.solid,
            circulation: old.circulation,
            face_pressure_pa: old.face_pressure_pa,
        }
    }
}

/// A candidate accepted by the FSI, pressure, clock and volume checks.
pub struct HyperelasticTrial<'body, 'mesh> {
    fsi: tetra_p2_fsi::HyperelasticStep<'body, 'mesh>,
    circulation: Circulation,
    pub network: NetworkAdvance,
    pub port_pressures_pa: Vec<f64>,
    pub port_relative_volumes_m3: Vec<f64>,
    pub port_source_start_m3_s: Vec<f64>,
    pub port_source_end_m3_s: Vec<f64>,
    pub maximum_pressure_residual_pa: f64,
    pub circuit_source_residual_m3: f64,
    pub total_volume_change_m3: f64,
    pub pressure_updates: usize,
    pub pressure_nonlinear_backtracks: usize,
    pub fsi_evaluations: usize,
    pub network_evaluations: usize,
    pub network_steps: usize,
    pub network_attempts: usize,
}
impl<'body, 'mesh> HyperelasticTrial<'body, 'mesh> {
    pub fn fsi(&self) -> &tetra_p2_fsi::HyperelasticStep<'body, 'mesh> {
        &self.fsi
    }
    pub fn circulation(&self) -> &Circulation {
        &self.circulation
    }
    pub fn commit(self) -> (tetra_p2_fsi::HyperelasticStep<'body, 'mesh>, Circulation) {
        (self.fsi, self.circulation)
    }
}

enum InterfaceHistory<'i> {
    Objective(Box<ObjectiveStep<'i, 'i>>),
    Midpoint(Box<tetra_p2_fsi::HyperelasticObjectiveMidpointHistory<'i, 'i>>),
}

struct Candidate<'i, 'body, 'mesh> {
    objective: Option<InterfaceHistory<'i>>,
    fsi: tetra_p2_fsi::HyperelasticStep<'body, 'mesh>,
    circulation: Circulation,
    network: NetworkAdvance,
    port_volume: Vec<f64>,
    source_start: Vec<f64>,
    source_end: Vec<f64>,
    residual: Vec<f64>,
}

struct Matcher<'a, 'i, 's, 'body, 'mesh, F: Fn() -> bool> {
    old: OldState<'i, 's, 'body, 'mesh>,
    inputs: Inputs<'s>,
    options: &'a Options,
    face_port: Vec<usize>,
    runner: Runner<'a, F>,
    cancelled: &'a F,
    evaluations: usize,
}
impl<'a, 'i, 's, 'body, 'mesh, F: Fn() -> bool> Matcher<'a, 'i, 's, 'body, 'mesh, F> {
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
        let (fsi, objective) = match self.old.interface {
            Interface::Matching(interface) => (
                tetra_p2_fsi::trial_hyperelastic_step(
                    interface,
                    self.old.fluid,
                    self.old.solid,
                    self.inputs.dt_s,
                    fsi_inputs,
                    self.options.fsi,
                    self.cancelled,
                )?,
                None,
            ),
            Interface::Mortar(interface, limits) => (
                tetra_p2_fsi::trial_hyperelastic_mortar(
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
            ),
            Interface::Objective(interface, previous, limits) => {
                let trial = tetra_p2_fsi::trial_hyperelastic_objective(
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
                (
                    trial.physical,
                    Some(InterfaceHistory::Objective(Box::new(trial.interface))),
                )
            }
            Interface::ObjectiveMidpoint(interface, previous, limits) => {
                let trial = tetra_p2_fsi::trial_hyperelastic_objective_midpoint(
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
                (
                    trial.physical,
                    Some(InterfaceHistory::Midpoint(Box::new(trial.history))),
                )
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
            objective,
            fsi,
            circulation,
            network,
            port_volume,
            source_start,
            source_end,
            residual,
        })
    }
}

/// One bounded pressure-matched finite-strain FSI/circulation trial. All
/// pressure probes replay from the same old states; errors do not commit them.
/// This entry point uses the matching interface.
pub fn trial_hyperelastic<'s, 'body, 'mesh>(
    old: HyperelasticOld<'s, 'body, 'mesh>,
    inputs: Inputs<'s>,
    options: &'s Options,
    budget: AdvanceBudget,
    cancelled: impl Fn() -> bool,
) -> Result<HyperelasticTrial<'body, 'mesh>> {
    trial_hyperelastic_with_interface(old.into(), inputs, options, budget, cancelled)
        .map(|(trial, _)| trial)
}

/// One transactional pressure-matched finite-strain trial on a fixed-reference mortar.
/// Mortar visits are reserved across all allowed pressure probes before work begins.
pub fn trial_hyperelastic_mortar<'s, 'body, 'mesh>(
    old: HyperelasticMortarOld<'s, 'body, 'mesh>,
    inputs: Inputs<'s>,
    options: &'s Options,
    mortar: MortarCirculationOptions,
    budget: AdvanceBudget,
    cancelled: impl Fn() -> bool,
) -> Result<HyperelasticTrial<'body, 'mesh>> {
    trial_hyperelastic_with_interface(
        OldState::mortar(old, mortar),
        inputs,
        options,
        budget,
        cancelled,
    )
    .map(|(trial, _)| trial)
}

/// One pressure-matched finite-strain trial with objective interface history.
pub fn trial_hyperelastic_objective<'i, 's, 'body, 'mesh>(
    old: HyperelasticObjectiveOld<'i, 's, 'body, 'mesh>,
    inputs: Inputs<'s>,
    options: &'s Options,
    limits: ObjectiveCirculationOptions,
    budget: AdvanceBudget,
    cancelled: impl Fn() -> bool,
) -> Result<HyperelasticObjectiveTrial<'i, 'body, 'mesh>> {
    let (trial, interface) = trial_hyperelastic_with_interface(
        OldState::objective(old, limits),
        inputs,
        options,
        budget,
        cancelled,
    )?;
    match interface {
        Some(InterfaceHistory::Objective(interface)) => Ok(HyperelasticObjectiveTrial {
            trial,
            interface: *interface,
        }),
        _ => Err(Error::Numerical("missing objective circulation interface")),
    }
}

/// One transactional pressure-matched finite-strain objective midpoint step.
/// Rejected pressure probes leave all prior physical and interface states unchanged.
pub fn trial_hyperelastic_objective_midpoint<'i, 's, 'body, 'mesh>(
    old: HyperelasticObjectiveMidpointOld<'i, 's, 'body, 'mesh>,
    inputs: Inputs<'s>,
    options: &'s Options,
    limits: ObjectiveMidpointCirculationOptions,
    budget: AdvanceBudget,
    cancelled: impl Fn() -> bool,
) -> Result<HyperelasticObjectiveMidpointTrial<'i, 'body, 'mesh>> {
    let (trial, history) = trial_hyperelastic_with_interface(
        OldState::objective_midpoint(old, limits),
        inputs,
        options,
        budget,
        cancelled,
    )?;
    match history {
        Some(InterfaceHistory::Midpoint(history)) => Ok(HyperelasticObjectiveMidpointTrial {
            trial,
            history: *history,
        }),
        _ => Err(Error::Numerical(
            "missing objective midpoint circulation history",
        )),
    }
}

fn trial_hyperelastic_with_interface<'i, 's, 'body, 'mesh>(
    old: OldState<'i, 's, 'body, 'mesh>,
    inputs: Inputs<'s>,
    options: &'s Options,
    budget: AdvanceBudget,
    cancelled: impl Fn() -> bool,
) -> Result<(
    HyperelasticTrial<'body, 'mesh>,
    Option<InterfaceHistory<'i>>,
)> {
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
    if let Interface::Mortar(interface, limits) = old.interface {
        let per = tetra_p2_fsi::mortar_work_bound(interface, options.fsi.maximum_iterations)?;
        let total = mortar_work_bound(
            interface,
            options.fsi.maximum_iterations,
            options.maximum_fsi_evaluations,
        )?;
        if per > limits.fsi.maximum_total_mortar_work || total > limits.maximum_total_mortar_work {
            return Err(Error::ResourceLimit("FSI circulation mortar work"));
        }
    }
    if let Interface::Objective(interface, previous, limits) = old.interface {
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
    if let Interface::ObjectiveMidpoint(interface, previous, limits) = old.interface {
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
    for (per, limit) in [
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
        if per.checked_mul(maximum).is_none_or(|v| v > limit) {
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
    let old_volume: f64 = old
        .fluid
        .model()
        .mesh()
        .cell_geometry()
        .iter()
        .map(|g| g.volume_m3())
        .sum();
    let new_volume: f64 = current
        .fsi
        .endpoint_mesh()
        .cell_geometry()
        .iter()
        .map(|g| g.volume_m3())
        .sum();
    let circuit_change =
        current.circulation.total_volume().value - old.circulation.total_volume().value;
    let source_residual = circuit_change - current.port_volume.iter().sum::<f64>();
    let total_change = circuit_change + (new_volume - old_volume);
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
        HyperelasticTrial {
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
    ))
}
