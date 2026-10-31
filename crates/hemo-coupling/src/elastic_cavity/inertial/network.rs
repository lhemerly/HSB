//! Dynamic solid and lumped chamber coupled to a closed 0D/1D circulation.
//! The network's vessel-energy terms are diagnostics, not an exact global ledger.
use super::{
    MAX_COUPLED_CELL_APPLICATIONS, Model as CavityModel, Options as PressureOptions,
    State as CavityState,
};
use crate::{CircuitBoundary, Circulation, PortState, elastic_cavity::network_cavity::WorkBudget};
use hemo_core::{Error, Result, Time, uom::si::time::second};
use hemo_mechanics::dynamics::State as SolidState;
use hemo_solver_0d::circuit::PressureLaw;
use hemo_solver_1d::{
    Boundary,
    dynamics::{BoundaryDynamics, BoundaryExchange},
    network::{AdvanceBudget, NetworkAdvance},
};
use std::ptr;

#[derive(Clone)]
struct SourceCircuit {
    circuit: CircuitBoundary,
    compartment: usize,
    rate: f64,
    augmented: Vec<f64>,
}
impl BoundaryDynamics for SourceCircuit {
    fn state(&self) -> &[f64] {
        &self.augmented
    }
    fn set_state(&mut self, state: &[f64]) -> Result<()> {
        let n = self.circuit.state().len();
        if state.len() != n + 1 || state.iter().any(|x| !x.is_finite()) {
            return Err(Error::InvalidInput("inertial network source state"));
        }
        self.circuit.set_state(&state[..n])?;
        self.augmented.copy_from_slice(state);
        Ok(())
    }
    fn boundary(&self, node: usize, time: f64) -> Result<Boundary> {
        self.circuit.boundary(node, time)
    }
    fn rhs(&self, time: f64, exchanges: &[BoundaryExchange], derivative: &mut [f64]) -> Result<()> {
        let n = self.circuit.state().len();
        if derivative.len() != n + 1 {
            return Err(Error::InvalidInput("inertial network source derivative"));
        }
        self.circuit.rhs(time, exchanges, &mut derivative[..n])?;
        derivative[self.compartment] += self.rate;
        let pressure = self
            .circuit
            .model
            .pressures_pa(time, self.circuit.state())?[self.compartment];
        derivative[n] = pressure * self.rate;
        if !derivative[self.compartment].is_finite() || !derivative[n].is_finite() {
            return Err(Error::Numerical("inertial network source overflow"));
        }
        Ok(())
    }
    fn maximum_step_seconds(&self, time: f64) -> Result<f64> {
        self.circuit.maximum_step_seconds(time)
    }
}
fn same_time(a: f64, b: f64) -> bool {
    a.is_finite() && b.is_finite() && (a - b).abs() <= 1e-14_f64.max(a.abs().max(b.abs()) * 1e-12)
}

/// Absolute interface energy residual bound is in joules.
#[derive(Debug, Clone, Copy)]
pub struct Options {
    pub pressure: PressureOptions,
    pub network: WorkBudget,
    pub interface_energy_tolerance_j: f64,
}
#[derive(Debug)]
pub struct Failure {
    pub cause: Error,
    pub completed_pressure_evaluations: usize,
    pub completed_network_steps: usize,
    pub completed_network_attempts: usize,
    pub last_pressure_residual_pa: Option<f64>,
}
pub struct Model<'cavity, 'body, 'mesh> {
    cavity: &'cavity CavityModel<'body, 'mesh>,
    compartment: usize,
    resistance_pa_s_m3: f64,
}
#[derive(Clone)]
pub struct State<'model, 'cavity, 'body, 'mesh> {
    model: &'model Model<'cavity, 'body, 'mesh>,
    cavity: CavityState<'cavity, 'body, 'mesh>,
    circulation: Circulation,
}
impl State<'_, '_, '_, '_> {
    pub fn time_s(&self) -> f64 {
        self.cavity.time_s()
    }
    pub fn cavity(&self) -> &CavityState<'_, '_, '_> {
        &self.cavity
    }
    pub fn circulation(&self) -> &Circulation {
        &self.circulation
    }
}
#[derive(Debug, Clone)]
pub struct Report {
    pub pressure_evaluations: usize,
    pub completed_network_steps: usize,
    pub completed_network_attempts: usize,
    pub pressure_residual_pa: f64,
    pub mean_flow_m3_s: f64,
    pub transferred_volume_m3: f64,
    pub wall_volume_change_m3: f64,
    pub initial_circulation_volume_m3: f64,
    pub final_circulation_volume_m3: f64,
    pub circulation_source_residual_m3: f64,
    pub combined_inventory_residual_m3: f64,
    pub initial_compartment_pressure_pa: f64,
    pub final_compartment_pressure_pa: f64,
    pub structural_work_j: f64,
    pub pressure_work_j: f64,
    pub pressure_work_residual_j: f64,
    pub solid_energy_change_j: f64,
    pub chamber_energy_change_j: f64,
    pub network_source_work_j: f64,
    pub coupling_resistor_dissipation_j: f64,
    pub interface_energy_residual_j: f64,
    pub network: NetworkAdvance,
    pub endpoint_ports: Vec<PortState>,
}
/// A staged joint state cannot be obtained before committing the entire trial.
///
/// ```compile_fail
/// use hemo_coupling::elastic_cavity::inertial::network::Trial;
/// fn bypass(trial: Trial<'_, '_, '_, '_>) { let _ = trial.state; }
/// ```
pub struct Trial<'model, 'cavity, 'body, 'mesh> {
    state: State<'model, 'cavity, 'body, 'mesh>,
    report: Report,
}
impl<'model, 'cavity, 'body, 'mesh> Trial<'model, 'cavity, 'body, 'mesh> {
    pub fn report(&self) -> &Report {
        &self.report
    }
    pub fn commit(self) -> State<'model, 'cavity, 'body, 'mesh> {
        self.state
    }
}
struct Candidate<'body, 'mesh> {
    solid: SolidState<'body, 'mesh>,
    circulation: Circulation,
    network: NetworkAdvance,
    p: f64,
    source_pressure: f64,
    volume: f64,
    delta: f64,
    transfer: f64,
    residual: f64,
    source_balance: f64,
    solid_work: f64,
    source_work: f64,
}

impl<'cavity, 'body, 'mesh> Model<'cavity, 'body, 'mesh> {
    pub fn new(
        cavity: &'cavity CavityModel<'body, 'mesh>,
        compartment: usize,
        resistance_pa_s_m3: f64,
    ) -> Result<Self> {
        if !resistance_pa_s_m3.is_finite() || resistance_pa_s_m3 <= 0. {
            return Err(Error::InvalidInput("inertial network resistance"));
        }
        Ok(Self {
            cavity,
            compartment,
            resistance_pa_s_m3,
        })
    }
    /// The owned circulation and solid must start at physical time zero.
    pub fn initialize<'model>(
        &'model self,
        circulation: Circulation,
        displacement: &[[f64; 3]],
        velocity: &[[f64; 3]],
        pressure_pa: f64,
        cancelled: impl Fn() -> bool,
    ) -> Result<State<'model, 'cavity, 'body, 'mesh>> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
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
            .ok_or(Error::InvalidInput("inertial network compartment"))?;
        if !matches!(compartment.pressure_law, PressureLaw::Vascular { .. })
            || !same_time(circulation.time_seconds(), 0.)
            || !circulation.pressures()?[self.compartment].value.is_finite()
        {
            return Err(Error::InvalidInput("inertial network source or clock"));
        }
        if circulation.circuit.state().len() > 4095 {
            return Err(Error::ResourceLimit(
                "inertial network source state dimension",
            ));
        }
        let cavity = self
            .cavity
            .initialize(displacement, velocity, pressure_pa, &cancelled)?;
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(State {
            model: self,
            cavity,
            circulation,
        })
    }
    pub fn trial_step<'model>(
        &'model self,
        old: &State<'model, 'cavity, 'body, 'mesh>,
        dt: f64,
        options: Options,
        cancelled: impl Fn() -> bool,
    ) -> std::result::Result<Trial<'model, 'cavity, 'body, 'mesh>, Failure> {
        let mut evaluations = 0usize;
        let mut used_steps = 0usize;
        let mut used_attempts = 0usize;
        let mut last = None;
        let mut run = || -> Result<Trial<'model, 'cavity, 'body, 'mesh>> {
            if cancelled() {
                return Err(Error::Cancelled);
            }
            options.pressure.validate()?;
            if !ptr::eq(self, old.model) || !same_time(old.time_s(), old.circulation.time_seconds())
            {
                return Err(Error::InvalidInput("inertial network model or clock"));
            }
            if options.network.maximum_network_steps == 0
                || options.network.maximum_network_steps > 1_000_000
                || options.network.maximum_network_attempts == 0
                || options.network.maximum_network_attempts > 2_000_000
                || !options.interface_energy_tolerance_j.is_finite()
                || options.interface_energy_tolerance_j < 0.
            {
                return Err(Error::InvalidInput(
                    "inertial network work or energy options",
                ));
            }
            if self
                .cavity
                .body
                .maximum_step_cell_applications()
                .checked_mul(options.pressure.maximum_pressure_evaluations)
                .is_none_or(|x| x > MAX_COUPLED_CELL_APPLICATIONS)
            {
                return Err(Error::ResourceLimit("inertial network solid work"));
            }
            let target = old.time_s() + dt;
            let span = target - old.circulation.time_seconds();
            if !dt.is_finite()
                || dt <= 0.
                || !target.is_finite()
                || target <= old.time_s()
                || !span.is_finite()
                || span <= 0.
            {
                return Err(Error::InvalidInput("inertial network timestep"));
            }
            let initial_volume = old.circulation.total_volume().value;
            let initial_pressure = old.circulation.pressures()?[self.compartment].value;
            if !initial_volume.is_finite()
                || initial_volume <= 0.
                || !initial_pressure.is_finite()
                || initial_pressure.abs() > options.pressure.maximum_absolute_pressure_pa
            {
                return Err(Error::InvalidInput("inertial network initial circulation"));
            }
            let evaluate = |p: f64,
                            count: &mut usize,
                            steps: &mut usize,
                            attempts: &mut usize,
                            last: &mut Option<f64>|
             -> Result<Candidate<'body, 'mesh>> {
                if cancelled() {
                    return Err(Error::Cancelled);
                }
                if *count >= options.pressure.maximum_pressure_evaluations {
                    return Err(Error::ResourceLimit(
                        "inertial network pressure evaluations",
                    ));
                }
                if !p.is_finite() || p.abs() > options.pressure.maximum_absolute_pressure_pa {
                    return Err(Error::InvalidInput(
                        "inertial network cavity pressure bound",
                    ));
                }
                let remaining_steps = options
                    .network
                    .maximum_network_steps
                    .saturating_sub(*steps)
                    .min(old.circulation.options.maximum_steps);
                let remaining_attempts = options
                    .network
                    .maximum_network_attempts
                    .saturating_sub(*attempts)
                    .min(old.circulation.options.maximum_attempts);
                if remaining_steps == 0 || remaining_attempts == 0 {
                    return Err(Error::ResourceLimit("inertial network aggregate work"));
                }
                let force = self.cavity.loads(p)?;
                let trial = old.cavity.solid.trial_step(dt, &force, &cancelled)?;
                let solid_work = trial.diagnostics().external_work_j;
                let solid = trial.commit(options.pressure.solid_acceptance)?;
                let volume = self.cavity.volume(solid.displacement_m())?;
                let fluid_inventory = volume + self.cavity.compliance_m3_pa * p;
                if !fluid_inventory.is_finite() || fluid_inventory <= 0. {
                    return Err(Error::InvalidInput("inertial network cavity inventory"));
                }
                let mut delta = 0.;
                for ((g, u), prior) in self
                    .cavity
                    .volume_gradient
                    .iter()
                    .zip(solid.displacement_m())
                    .zip(old.cavity.solid.displacement_m())
                {
                    for a in 0..3 {
                        delta += g[a] * (u[a] - prior[a]);
                    }
                }
                let transfer = delta + self.cavity.compliance_m3_pa * (p - old.cavity.pressure_pa);
                let rate = -transfer / span;
                if !delta.is_finite() || !transfer.is_finite() || !rate.is_finite() {
                    return Err(Error::Numerical("inertial network transfer"));
                }
                let mut circulation = old.circulation.clone();
                let mut augmented = circulation.circuit.state().to_vec();
                augmented.push(0.);
                let mut dynamic = SourceCircuit {
                    circuit: circulation.circuit.clone(),
                    compartment: self.compartment,
                    rate,
                    augmented,
                };
                let network = circulation
                    .network
                    .advance_coupled_bounded_with_vessel_energy(
                        Time::new::<second>(span),
                        &mut dynamic,
                        || {
                            if cancelled() {
                                Err(Error::Cancelled)
                            } else {
                                Ok(())
                            }
                        },
                        AdvanceBudget {
                            maximum_steps: remaining_steps,
                            maximum_attempts: remaining_attempts,
                        },
                    )?;
                *steps = steps
                    .checked_add(network.steps)
                    .ok_or(Error::ResourceLimit("inertial network steps"))?;
                *attempts = attempts
                    .checked_add(network.attempts)
                    .ok_or(Error::ResourceLimit("inertial network attempts"))?;
                let source_work = *dynamic
                    .augmented
                    .last()
                    .ok_or(Error::Numerical("inertial network source work"))?;
                circulation.circuit = dynamic.circuit;
                if !same_time(circulation.time_seconds(), target) {
                    return Err(Error::Numerical("inertial network final clock"));
                }
                let source_pressure = circulation.pressures()?[self.compartment].value;
                if !source_pressure.is_finite()
                    || source_pressure.abs() > options.pressure.maximum_absolute_pressure_pa
                {
                    return Err(Error::InvalidInput("inertial network endpoint pressure"));
                }
                let source_balance = circulation.total_volume().value - initial_volume + transfer;
                let residual = self.resistance_pa_s_m3 * transfer / span
                    - 0.5 * ((initial_pressure - old.cavity.pressure_pa) + (source_pressure - p));
                if !source_balance.is_finite() || !source_work.is_finite() || !residual.is_finite()
                {
                    return Err(Error::Numerical("inertial network candidate residual"));
                }
                *count += 1;
                *last = Some(residual);
                Ok(Candidate {
                    solid,
                    circulation,
                    network,
                    p,
                    source_pressure,
                    volume,
                    delta,
                    transfer,
                    residual,
                    source_balance,
                    solid_work,
                    source_work,
                })
            };
            let mut a = evaluate(
                old.cavity.pressure_pa,
                &mut evaluations,
                &mut used_steps,
                &mut used_attempts,
                &mut last,
            )?;
            if a.residual.abs() > options.pressure.pressure_tolerance_pa {
                let mut b = evaluate(
                    old.cavity.pressure_pa + options.pressure.pressure_perturbation_pa,
                    &mut evaluations,
                    &mut used_steps,
                    &mut used_attempts,
                    &mut last,
                )?;
                while b.residual.abs() > options.pressure.pressure_tolerance_pa {
                    let slope = (b.residual - a.residual) / (b.p - a.p);
                    if !slope.is_finite() || slope <= 1e-12 {
                        return Err(Error::Numerical("inertial network pressure response"));
                    }
                    let next = b.p - b.residual / slope;
                    if !next.is_finite() || next == b.p {
                        return Err(Error::Numerical("inertial network pressure convergence"));
                    }
                    a = b;
                    b = evaluate(
                        next,
                        &mut evaluations,
                        &mut used_steps,
                        &mut used_attempts,
                        &mut last,
                    )?;
                }
                a = b;
            }
            let final_volume = a.circulation.total_volume().value;
            let network_change = final_volume - initial_volume;
            let inventory = a.delta
                + self.cavity.compliance_m3_pa * (a.p - old.cavity.pressure_pa)
                + network_change;
            let q = a.transfer / span;
            let pressure_work = 0.5 * (a.p + old.cavity.pressure_pa) * a.delta;
            let work_residual = a.solid_work - pressure_work;
            let solid_change = (a.solid.kinetic_energy_j() + a.solid.strain_energy_j())
                - (old.cavity.solid.kinetic_energy_j() + old.cavity.solid.strain_energy_j());
            let fluid_change =
                0.5 * self.cavity.compliance_m3_pa * a.p * a.p - old.cavity.fluid_energy_j();
            let loss = self.resistance_pa_s_m3 * q * q * span;
            let energy_residual = solid_change + fluid_change + a.source_work + loss;
            let scale = (old.cavity.solid.kinetic_energy_j() + old.cavity.solid.strain_energy_j())
                .abs()
                .max((a.solid.kinetic_energy_j() + a.solid.strain_energy_j()).abs())
                .max(old.cavity.fluid_energy_j().abs())
                .max((0.5 * self.cavity.compliance_m3_pa * a.p * a.p).abs())
                .max(pressure_work.abs());
            let work_limit = options
                .pressure
                .absolute_energy_tolerance_j
                .max(options.pressure.relative_energy_tolerance * scale);
            if !final_volume.is_finite()
                || final_volume <= 0.
                || !inventory.is_finite()
                || inventory.abs() > options.pressure.inventory_tolerance_m3
                || a.source_balance.abs() > options.pressure.inventory_tolerance_m3
                || !q.is_finite()
                || !pressure_work.is_finite()
                || !work_residual.is_finite()
                || !work_limit.is_finite()
                || work_residual.abs() > work_limit
                || !loss.is_finite()
                || loss < 0.
                || !energy_residual.is_finite()
                || energy_residual.abs() > options.interface_energy_tolerance_j
            {
                return Err(Error::Numerical("inertial network interface conservation"));
            }
            let endpoint_ports = a.circulation.port_states()?;
            if cancelled() {
                return Err(Error::Cancelled);
            }
            let report = Report {
                pressure_evaluations: evaluations,
                completed_network_steps: used_steps,
                completed_network_attempts: used_attempts,
                pressure_residual_pa: a.residual,
                mean_flow_m3_s: q,
                transferred_volume_m3: a.transfer,
                wall_volume_change_m3: a.delta,
                initial_circulation_volume_m3: initial_volume,
                final_circulation_volume_m3: final_volume,
                circulation_source_residual_m3: a.source_balance,
                combined_inventory_residual_m3: inventory,
                initial_compartment_pressure_pa: initial_pressure,
                final_compartment_pressure_pa: a.source_pressure,
                structural_work_j: a.solid_work,
                pressure_work_j: pressure_work,
                pressure_work_residual_j: work_residual,
                solid_energy_change_j: solid_change,
                chamber_energy_change_j: fluid_change,
                network_source_work_j: a.source_work,
                coupling_resistor_dissipation_j: loss,
                interface_energy_residual_j: energy_residual,
                network: a.network,
                endpoint_ports,
            };
            let cavity = CavityState {
                model: self.cavity,
                solid: a.solid,
                pressure_pa: a.p,
                volume_m3: a.volume,
            };
            let state = State {
                model: self,
                cavity,
                circulation: a.circulation,
            };
            Ok(Trial { state, report })
        };
        run().map_err(|cause| Failure {
            cause,
            completed_pressure_evaluations: evaluations,
            completed_network_steps: used_steps,
            completed_network_attempts: used_attempts,
            last_pressure_residual_pa: last,
        })
    }
}
