//! Bounded synthetic elastic cavity coupled to an existing closed 0D/1D circulation.
//!
//! Constant cavity-volume source per outer step; no 3D fluid momentum, solid
//! inertia, complete network energy ledger, or clinical validity is implied.
use super::dynamics::{self, ModelConfig, StepOptions};
use crate::{CircuitBoundary, Circulation, PortState};
use hemo_core::{Error, Result, Time, uom::si::time::second};
use hemo_solver_0d::circuit::PressureLaw;
use hemo_solver_1d::{
    Boundary, Tube,
    dynamics::{BoundaryDynamics, BoundaryExchange},
    network::{AdvanceBudget, NetworkAdvance},
};
use std::{
    cell::{Cell, RefCell},
    ptr,
};

const VOLUME_LIMIT_M3: f64 = 1e-12;
const MAX_NETWORK_STEPS: usize = 1_000_000;
const MAX_NETWORK_ATTEMPTS: usize = 2_000_000;

#[derive(Clone)]
struct SourcedCircuit {
    circuit: CircuitBoundary,
    compartment: usize,
    source_m3_s: f64,
    /// Optional integrated work channels, appended after compartment volumes.
    augmented: Option<Vec<f64>>,
    /// Tube metadata in the circuit's binding order, present only for diagnostics.
    port_tubes: Option<Vec<Tube>>,
}
impl BoundaryDynamics for SourcedCircuit {
    fn state(&self) -> &[f64] {
        self.augmented
            .as_deref()
            .unwrap_or_else(|| self.circuit.state())
    }
    fn set_state(&mut self, state: &[f64]) -> Result<()> {
        if let Some(augmented) = &mut self.augmented {
            let n = self.circuit.state().len();
            if state.len() != augmented.len() || state.iter().any(|v| !v.is_finite()) {
                return Err(Error::InvalidInput("cavity stage energy state"));
            }
            self.circuit.set_state(&state[..n])?;
            augmented.copy_from_slice(state);
            Ok(())
        } else {
            self.circuit.set_state(state)
        }
    }
    fn boundary(&self, node: usize, time: f64) -> Result<Boundary> {
        self.circuit.boundary(node, time)
    }
    fn rhs(&self, time: f64, exchanges: &[BoundaryExchange], derivative: &mut [f64]) -> Result<()> {
        let n = self.circuit.state().len();
        if derivative.len() != self.state().len() {
            return Err(Error::InvalidInput("cavity stage energy derivative"));
        }
        self.circuit.rhs(time, exchanges, &mut derivative[..n])?;
        derivative[self.compartment] += self.source_m3_s;
        if !derivative[self.compartment].is_finite() {
            return Err(Error::Numerical("cavity circulation source overflow"));
        }
        if self.augmented.is_some() {
            let pressures = self
                .circuit
                .model
                .pressures_pa(time, self.circuit.state())?;
            let source = pressures[self.compartment] * self.source_m3_s;
            let mut direct = 0.;
            for link in self.circuit.model.connections() {
                let delta = pressures[link.from] - pressures[link.to];
                direct += delta * link.flow_m3_s(pressures[link.from], pressures[link.to]);
            }
            let (mut loss, mut vessel, mut compartment, mut kinetic) = (0., 0., 0., 0.);
            let tubes = self.port_tubes.as_ref().ok_or(Error::Numerical(
                "cavity stage energy missing tube metadata",
            ))?;
            for exchange in exchanges {
                let binding = self
                    .circuit
                    .lookup
                    .get(exchange.node)
                    .and_then(|i| *i)
                    .ok_or(Error::InvalidInput("cavity stage energy port"))?;
                let p = pressures[self.circuit.bindings[binding].connection.compartment];
                let q = exchange.outward_flow.value;
                let tube = tubes
                    .get(binding)
                    .ok_or(Error::Numerical("cavity stage energy tube binding"))?;
                let area = tube.area_at_pressure(exchange.pressure)?.value;
                loss += (exchange.pressure.value - p) * q;
                vessel += exchange.pressure.value * q;
                compartment += p * q;
                kinetic += 0.5 * tube.density().value * q * q * q / (area * area);
            }
            let rates = [source, direct, loss, vessel, compartment, kinetic];
            if rates.iter().any(|v| !v.is_finite()) {
                return Err(Error::Numerical("cavity stage energy overflow"));
            }
            derivative[n..].copy_from_slice(&rates);
        }
        Ok(())
    }
    fn maximum_step_seconds(&self, time: f64) -> Result<f64> {
        self.circuit.maximum_step_seconds(time)
    }
}

/// Stage-integrated static-pressure work, port kinetic transport and connection power.
/// These values are not a complete 0D/1D energy budget.
#[derive(Debug, Clone, Copy)]
pub struct StageEnergy {
    pub source_work_j: f64,
    pub circuit_resistor_dissipation_j: f64,
    pub port_resistor_dissipation_j: f64,
    pub vessel_pressure_work_out_j: f64,
    pub compartment_port_work_in_j: f64,
    /// Signed kinetic energy transported outward through vessel ports.
    pub vessel_kinetic_work_out_j: f64,
    /// Static-pressure work plus signed kinetic transport from vessel ports.
    pub vessel_total_work_out_j: f64,
}

impl SourcedCircuit {
    fn stage_energy(&self) -> Result<Option<StageEnergy>> {
        let Some(state) = self.augmented.as_ref() else {
            return Ok(None);
        };
        let n = self.circuit.state().len();
        let total = state[n + 3] + state[n + 5];
        if !total.is_finite() {
            return Err(Error::Numerical("cavity stage energy total overflow"));
        }
        Ok(Some(StageEnergy {
            source_work_j: state[n],
            circuit_resistor_dissipation_j: state[n + 1],
            port_resistor_dissipation_j: state[n + 2],
            vessel_pressure_work_out_j: state[n + 3],
            compartment_port_work_in_j: state[n + 4],
            vessel_kinetic_work_out_j: state[n + 5],
            vessel_total_work_out_j: total,
        }))
    }
}

#[derive(Debug, Clone, Copy)]
pub struct WorkBudget {
    pub maximum_network_steps: usize,
    pub maximum_network_attempts: usize,
}
impl Default for WorkBudget {
    fn default() -> Self {
        Self {
            maximum_network_steps: 100_000,
            maximum_network_attempts: 200_000,
        }
    }
}

#[derive(Debug)]
pub struct Failure {
    pub cause: Error,
    pub completed_pressure_evaluations: usize,
    pub completed_network_steps: usize,
    pub completed_network_attempts: usize,
    pub last_volume_residual_m3: Option<f64>,
}

#[derive(Debug)]
pub struct Model {
    cavity: dynamics::Model,
    compartment: usize,
}

#[derive(Debug)]
pub struct State<'a> {
    model: &'a Model,
    cavity: dynamics::State<'a>,
    circulation: Circulation,
}
impl State<'_> {
    pub fn time_s(&self) -> f64 {
        self.cavity.time_s()
    }
    pub fn cavity_pressure_pa(&self) -> f64 {
        self.cavity.pressure_pa()
    }
    pub fn cavity_volume_m3(&self) -> f64 {
        self.cavity.volume_m3()
    }
    pub fn circulation(&self) -> &Circulation {
        &self.circulation
    }
    pub fn total_volume_m3(&self) -> f64 {
        self.cavity.volume_m3() + self.circulation.total_volume().value
    }
}

#[derive(Debug, Clone)]
pub struct StepReport {
    pub cavity: dynamics::StepReport,
    pub network: NetworkAdvance,
    pub source_compartment: usize,
    /// Signed source into the circulation, equal to minus cavity volume change.
    pub circulation_source_m3: f64,
    pub circulation_source_residual_m3: f64,
    pub combined_volume_error_m3: f64,
    pub source_pressure_pa: f64,
    pub pressure_bracket_pa: [f64; 2],
    pub completed_network_steps: usize,
    pub completed_network_attempts: usize,
    /// Instantaneous endpoint observations, not integrated 1D transfers.
    pub endpoint_ports: Vec<PortState>,
    /// Present only when requested; collected from accepted Heun stages.
    pub stage_energy: Option<StageEnergy>,
}

#[derive(Debug)]
pub struct Trial<'a> {
    model: &'a Model,
    cavity: dynamics::Trial<'a>,
    circulation: Circulation,
    report: StepReport,
}
impl<'a> Trial<'a> {
    pub fn cavity_state(&self) -> &dynamics::State<'a> {
        self.cavity.state()
    }
    pub fn circulation(&self) -> &Circulation {
        &self.circulation
    }
    pub fn report(&self) -> &StepReport {
        &self.report
    }
    pub fn commit(self) -> State<'a> {
        State {
            model: self.model,
            cavity: self.cavity.commit(),
            circulation: self.circulation,
        }
    }
}

struct Candidate {
    circulation: Circulation,
    network: NetworkAdvance,
    volume: f64,
    pressure: f64,
    source_residual: f64,
    stage_energy: Option<StageEnergy>,
}
fn same_time(a: f64, b: f64) -> bool {
    a.is_finite() && b.is_finite() && (a - b).abs() <= 1e-14_f64.max(a.abs().max(b.abs()) * 1e-12)
}

impl Model {
    pub fn new(wall: ModelConfig, compartment: usize) -> Result<Self> {
        Ok(Self {
            cavity: dynamics::Model::new(wall)?,
            compartment,
        })
    }
    /// The supplied circulation is moved into the committed state.
    pub fn initialize(
        &self,
        circulation: Circulation,
        cavity_pressure_pa: f64,
        cancelled: impl Fn() -> bool,
    ) -> Result<State<'_>> {
        if !circulation.external_links().is_empty() {
            return Err(Error::InvalidInput(
                "circulation requires moving FSI external coupling",
            ));
        }
        let compartment = circulation
            .circuit
            .model
            .compartments()
            .get(self.compartment)
            .ok_or(Error::InvalidInput("cavity circulation compartment"))?;
        if !matches!(compartment.pressure_law, PressureLaw::Vascular { .. })
            || !same_time(circulation.time_seconds(), 0.)
        {
            return Err(Error::InvalidInput(
                "cavity circulation source or initial clock",
            ));
        }
        let pressure = circulation.pressures()?[self.compartment].value;
        if !pressure.is_finite() || pressure < 0. {
            return Err(Error::InvalidInput("cavity circulation source pressure"));
        }
        let cavity = self.cavity.initialize(cavity_pressure_pa, &cancelled)?;
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(State {
            model: self,
            cavity,
            circulation,
        })
    }

    /// Stage an outer step. The bracket is for cavity pressure, in pascals.
    /// All network advances, including bracket endpoints, share the given budget.
    pub fn trial<'a>(
        &'a self,
        old: &State<'a>,
        dt: f64,
        bracket_pa: [f64; 2],
        pressure_options: StepOptions,
        budget: WorkBudget,
        cancelled: impl Fn() -> bool,
    ) -> std::result::Result<Trial<'a>, Failure> {
        self.trial_impl(
            old,
            dt,
            bracket_pa,
            (pressure_options, budget, false),
            cancelled,
        )
    }

    /// Stage a trial with per-candidate work integrated at accepted 0D/1D stages.
    /// Only the chosen candidate's work is returned; no incomplete result commits.
    pub fn trial_with_stage_energy<'a>(
        &'a self,
        old: &State<'a>,
        dt: f64,
        bracket_pa: [f64; 2],
        pressure_options: StepOptions,
        budget: WorkBudget,
        cancelled: impl Fn() -> bool,
    ) -> std::result::Result<Trial<'a>, Failure> {
        self.trial_impl(
            old,
            dt,
            bracket_pa,
            (pressure_options, budget, true),
            cancelled,
        )
    }

    fn trial_impl<'a>(
        &'a self,
        old: &State<'a>,
        dt: f64,
        bracket_pa: [f64; 2],
        options: (StepOptions, WorkBudget, bool),
        cancelled: impl Fn() -> bool,
    ) -> std::result::Result<Trial<'a>, Failure> {
        let (pressure_options, budget, collect_stage_energy) = options;
        let steps = Cell::new(0usize);
        let attempts = Cell::new(0usize);
        let mut evaluations = 0usize;
        let mut last = None;
        let cache = RefCell::new(None::<Candidate>);
        let mut run = || -> Result<Trial<'a>> {
            if cancelled() {
                return Err(Error::Cancelled);
            }
            if !ptr::eq(self, old.model)
                || !old.cavity.is_committed()
                || !same_time(old.time_s(), old.circulation.time_seconds())
            {
                return Err(Error::InvalidInput(
                    "cavity circulation committed state or clock",
                ));
            }
            if budget.maximum_network_steps == 0
                || budget.maximum_network_steps > MAX_NETWORK_STEPS
                || budget.maximum_network_attempts == 0
                || budget.maximum_network_attempts > MAX_NETWORK_ATTEMPTS
            {
                return Err(Error::ResourceLimit(
                    "cavity circulation aggregate work budget",
                ));
            }
            if collect_stage_energy && old.circulation.circuit.state().len() > 4090 {
                return Err(Error::ResourceLimit("cavity stage energy state dimension"));
            }
            let target_time = old.time_s() + dt;
            let span = target_time - old.circulation.time_seconds();
            if !dt.is_finite()
                || dt <= 0.
                || !target_time.is_finite()
                || !span.is_finite()
                || span <= 0.
            {
                return Err(Error::InvalidInput("cavity circulation time span"));
            }
            let original_circulation = old.circulation.total_volume().value;
            let source = |candidate_volume: f64| -> Result<f64> {
                if cancelled() {
                    return Err(Error::Cancelled);
                }
                let remaining_steps = budget.maximum_network_steps.saturating_sub(steps.get());
                let remaining_attempts = budget
                    .maximum_network_attempts
                    .saturating_sub(attempts.get());
                if remaining_steps == 0 || remaining_attempts == 0 {
                    return Err(Error::ResourceLimit(
                        "cavity circulation aggregate work budget",
                    ));
                }
                let change = candidate_volume - old.cavity.volume_m3();
                let rate = -change / span;
                if !change.is_finite() || !rate.is_finite() {
                    return Err(Error::Numerical("cavity circulation source rate"));
                }
                let mut working = old.circulation.clone();
                let mut dynamic = SourcedCircuit {
                    circuit: working.circuit.clone(),
                    compartment: self.compartment,
                    source_m3_s: rate,
                    augmented: if collect_stage_energy {
                        let mut values = working.circuit.state().to_vec();
                        values.resize(values.len() + 6, 0.);
                        Some(values)
                    } else {
                        None
                    },
                    port_tubes: if collect_stage_energy {
                        Some(
                            working
                                .circuit
                                .bindings
                                .iter()
                                .map(|binding| {
                                    working.network.segments()[binding.segment].vessel().tube()
                                })
                                .collect(),
                        )
                    } else {
                        None
                    },
                };
                let control = || {
                    if cancelled() {
                        Err(Error::Cancelled)
                    } else {
                        Ok(())
                    }
                };
                let network_budget = AdvanceBudget {
                    maximum_steps: remaining_steps.min(working.options.maximum_steps),
                    maximum_attempts: remaining_attempts.min(working.options.maximum_attempts),
                };
                let report = if collect_stage_energy {
                    working.network.advance_coupled_bounded_with_vessel_energy(
                        Time::new::<second>(span),
                        &mut dynamic,
                        control,
                        network_budget,
                    )?
                } else {
                    working.network.advance_coupled_bounded(
                        Time::new::<second>(span),
                        &mut dynamic,
                        control,
                        network_budget,
                    )?
                };
                steps.set(
                    steps
                        .get()
                        .checked_add(report.steps)
                        .ok_or(Error::ResourceLimit("cavity circulation work counter"))?,
                );
                attempts.set(
                    attempts
                        .get()
                        .checked_add(report.attempts)
                        .ok_or(Error::ResourceLimit("cavity circulation work counter"))?,
                );
                let stage_energy = dynamic.stage_energy()?;
                working.circuit = dynamic.circuit;
                if !same_time(working.time_seconds(), target_time) {
                    return Err(Error::Numerical("cavity circulation final clock"));
                }
                let source_residual =
                    (working.total_volume().value - original_circulation) + change;
                if !source_residual.is_finite() || source_residual.abs() > VOLUME_LIMIT_M3 {
                    return Err(Error::Numerical("cavity circulation source volume"));
                }
                let pressure = working.pressures()?[self.compartment].value;
                if !pressure.is_finite() || pressure < 0. {
                    return Err(Error::InvalidInput("cavity circulation candidate pressure"));
                }
                *cache.borrow_mut() = Some(Candidate {
                    circulation: working,
                    network: report,
                    volume: candidate_volume,
                    pressure,
                    source_residual,
                    stage_energy,
                });
                Ok(pressure)
            };
            let cavity = self
                .cavity
                .trial_with_bounded_source(
                    &old.cavity,
                    bracket_pa,
                    dt,
                    pressure_options,
                    source,
                    &cancelled,
                )
                .map_err(|f| {
                    evaluations = f.completed_pressure_evaluations;
                    last = f.last_volume_residual_m3;
                    f.cause
                })?;
            let cr = *cavity.report();
            evaluations = cr.pressure_evaluations;
            last = Some(cr.volume_residual_m3);
            let candidate = cache.borrow_mut().take().ok_or(Error::Numerical(
                "cavity circulation missing evaluated state",
            ))?;
            if candidate.volume.to_bits() != cavity.state().volume_m3().to_bits()
                || (candidate.pressure - cr.upstream_pressure_pa).abs() > 1e-10
            {
                return Err(Error::Numerical("cavity circulation candidate identity"));
            }
            let combined = (candidate.circulation.total_volume().value
                + cavity.state().volume_m3())
                - old.total_volume_m3();
            if !combined.is_finite()
                || combined.abs() > VOLUME_LIMIT_M3
                || cr.volume_residual_m3.abs() > VOLUME_LIMIT_M3
            {
                return Err(Error::Numerical("cavity circulation combined volume"));
            }
            let endpoint_ports = candidate.circulation.port_states()?;
            if cancelled() {
                return Err(Error::Cancelled);
            }
            let report = StepReport {
                cavity: cr,
                network: candidate.network,
                source_compartment: self.compartment,
                circulation_source_m3: -(cavity.state().volume_m3() - old.cavity.volume_m3()),
                circulation_source_residual_m3: candidate.source_residual,
                combined_volume_error_m3: combined,
                source_pressure_pa: candidate.pressure,
                pressure_bracket_pa: bracket_pa,
                completed_network_steps: steps.get(),
                completed_network_attempts: attempts.get(),
                endpoint_ports,
                stage_energy: candidate.stage_energy,
            };
            Ok(Trial {
                model: self,
                cavity,
                circulation: candidate.circulation,
                report,
            })
        };
        run().map_err(|cause| Failure {
            cause,
            completed_pressure_evaluations: evaluations,
            completed_network_steps: steps.get(),
            completed_network_attempts: attempts.get(),
            last_volume_residual_m3: last,
        })
    }
}
