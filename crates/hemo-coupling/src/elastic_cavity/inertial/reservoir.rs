//! Closed resistive 0D reservoir coupled to an inertial elastic cavity.
//! This model does not resolve fluid momentum, wave propagation or anatomy.
use super::{
    Failure, MAX_COUPLED_CELL_APPLICATIONS, Model as CavityModel, Options, State as CavityState,
};
use hemo_core::{Error, Result};
use hemo_mechanics::dynamics::State as SolidState;
use std::ptr;

pub struct Model<'cavity, 'body, 'mesh> {
    cavity: &'cavity CavityModel<'body, 'mesh>,
    reservoir_unstressed_volume_m3: f64,
    reservoir_compliance_m3_pa: f64,
    resistance_pa_s_m3: f64,
}
#[derive(Clone)]
pub struct State<'model, 'cavity, 'body, 'mesh> {
    model: &'model Model<'cavity, 'body, 'mesh>,
    cavity: CavityState<'cavity, 'body, 'mesh>,
    reservoir_pressure_pa: f64,
}
impl State<'_, '_, '_, '_> {
    pub fn time_s(&self) -> f64 {
        self.cavity.time_s()
    }
    pub fn cavity(&self) -> &CavityState<'_, '_, '_> {
        &self.cavity
    }
    pub fn reservoir_pressure_pa(&self) -> f64 {
        self.reservoir_pressure_pa
    }
    pub fn reservoir_volume_m3(&self) -> f64 {
        self.model.reservoir_unstressed_volume_m3
            + self.model.reservoir_compliance_m3_pa * self.reservoir_pressure_pa
    }
    pub fn reservoir_energy_j(&self) -> f64 {
        0.5 * self.model.reservoir_compliance_m3_pa
            * self.reservoir_pressure_pa
            * self.reservoir_pressure_pa
    }
}
#[derive(Clone, Copy, Debug)]
pub struct Report {
    pub pressure_evaluations: usize,
    pub pressure_residual_pa: f64,
    /// Positive from reservoir into cavity.
    pub mean_flow_m3_s: f64,
    pub transferred_volume_m3: f64,
    pub wall_volume_change_m3: f64,
    pub cavity_balance_residual_m3: f64,
    pub reservoir_balance_residual_m3: f64,
    pub total_inventory_residual_m3: f64,
    pub pressure_work_j: f64,
    pub pressure_work_residual_j: f64,
    pub solid_energy_change_j: f64,
    pub chamber_energy_change_j: f64,
    pub reservoir_energy_change_j: f64,
    pub resistor_dissipation_j: f64,
    pub total_energy_residual_j: f64,
}
/// Joint state is hidden until the cavity and reservoir have both passed checks.
///
/// ```compile_fail
/// use hemo_coupling::elastic_cavity::inertial::reservoir::Trial;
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
    cavity_pressure: f64,
    reservoir_pressure: f64,
    volume: f64,
    delta: f64,
    transfer: f64,
    residual: f64,
    work: f64,
}

impl<'cavity, 'body, 'mesh> Model<'cavity, 'body, 'mesh> {
    /// Reservoir volume and compliance are in m³ and m³/Pa; resistance is Pa s/m³.
    pub fn new(
        cavity: &'cavity CavityModel<'body, 'mesh>,
        reservoir_unstressed_volume_m3: f64,
        reservoir_compliance_m3_pa: f64,
        resistance_pa_s_m3: f64,
    ) -> Result<Self> {
        if !reservoir_unstressed_volume_m3.is_finite()
            || reservoir_unstressed_volume_m3 <= 0.
            || !reservoir_compliance_m3_pa.is_finite()
            || reservoir_compliance_m3_pa <= 0.
            || !resistance_pa_s_m3.is_finite()
            || resistance_pa_s_m3 <= 0.
        {
            return Err(Error::InvalidInput("inertial reservoir configuration"));
        }
        Ok(Self {
            cavity,
            reservoir_unstressed_volume_m3,
            reservoir_compliance_m3_pa,
            resistance_pa_s_m3,
        })
    }
    fn reservoir_volume(&self, p: f64) -> Result<f64> {
        let v = self.reservoir_unstressed_volume_m3 + self.reservoir_compliance_m3_pa * p;
        if !p.is_finite() || !v.is_finite() || v <= 0. {
            return Err(Error::InvalidInput("inertial reservoir volume"));
        }
        Ok(v)
    }
    fn reservoir_energy(&self, p: f64) -> Result<f64> {
        let e = 0.5 * self.reservoir_compliance_m3_pa * p * p;
        if !e.is_finite() {
            return Err(Error::Numerical("inertial reservoir energy"));
        }
        Ok(e)
    }
    /// Initial pressures share a gauge; initial solid acceleration includes cavity pressure.
    pub fn initialize<'model>(
        &'model self,
        displacement: &[[f64; 3]],
        velocity: &[[f64; 3]],
        cavity_pressure_pa: f64,
        reservoir_pressure_pa: f64,
        cancelled: impl Fn() -> bool,
    ) -> Result<State<'model, 'cavity, 'body, 'mesh>> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        self.reservoir_volume(reservoir_pressure_pa)?;
        self.reservoir_energy(reservoir_pressure_pa)?;
        let cavity =
            self.cavity
                .initialize(displacement, velocity, cavity_pressure_pa, &cancelled)?;
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(State {
            model: self,
            cavity,
            reservoir_pressure_pa,
        })
    }
    /// Trial with trapezoidal resistor flow and a bounded pressure secant solve.
    pub fn trial_step<'model>(
        &'model self,
        old: &State<'model, 'cavity, 'body, 'mesh>,
        dt: f64,
        options: Options,
        cancelled: impl Fn() -> bool,
    ) -> std::result::Result<Trial<'model, 'cavity, 'body, 'mesh>, Failure> {
        let mut evaluations = 0usize;
        let mut last = None;
        let mut execute = || -> Result<Trial<'model, 'cavity, 'body, 'mesh>> {
            if cancelled() {
                return Err(Error::Cancelled);
            }
            options.validate()?;
            if !ptr::eq(self, old.model) {
                return Err(Error::InvalidInput("inertial reservoir model identity"));
            }
            if self
                .cavity
                .body
                .maximum_step_cell_applications()
                .checked_mul(options.maximum_pressure_evaluations)
                .is_none_or(|x| x > MAX_COUPLED_CELL_APPLICATIONS)
            {
                return Err(Error::ResourceLimit("inertial reservoir work budget"));
            }
            let half = 0.5 * dt / self.resistance_pa_s_m3;
            let denominator = self.reservoir_compliance_m3_pa + half;
            if !dt.is_finite()
                || dt <= 0.
                || !half.is_finite()
                || half <= 0.
                || !denominator.is_finite()
                || denominator <= 0.
            {
                return Err(Error::InvalidInput("inertial reservoir timestep"));
            }
            let alpha = half / denominator;
            if !alpha.is_finite() || alpha <= 0. || alpha >= 1. {
                return Err(Error::Numerical("inertial reservoir time coefficient"));
            }
            let evaluate = |p: f64,
                            count: &mut usize,
                            last: &mut Option<f64>|
             -> Result<Candidate<'body, 'mesh>> {
                if cancelled() {
                    return Err(Error::Cancelled);
                }
                if *count >= options.maximum_pressure_evaluations {
                    return Err(Error::ResourceLimit(
                        "inertial reservoir pressure evaluations",
                    ));
                }
                if !p.is_finite() || p.abs() > options.maximum_absolute_pressure_pa {
                    return Err(Error::InvalidInput("inertial cavity pressure bound"));
                }
                let pr = old.reservoir_pressure_pa
                    + alpha
                        * ((old.cavity.pressure_pa - old.reservoir_pressure_pa)
                            + (p - old.reservoir_pressure_pa));
                if !pr.is_finite() || pr.abs() > options.maximum_absolute_pressure_pa {
                    return Err(Error::InvalidInput("inertial reservoir pressure bound"));
                }
                self.reservoir_volume(pr)?;
                self.reservoir_energy(pr)?;
                let force = self.cavity.loads(p)?;
                let trial = old.cavity.solid.trial_step(dt, &force, &cancelled)?;
                let work = trial.diagnostics().external_work_j;
                let solid = trial.commit(options.solid_acceptance)?;
                let volume = self.cavity.volume(solid.displacement_m())?;
                let fluid_inventory = volume + self.cavity.compliance_m3_pa * p;
                if !fluid_inventory.is_finite() || fluid_inventory <= 0. {
                    return Err(Error::InvalidInput("inertial cavity fluid inventory"));
                }
                let mut delta = 0.;
                for ((g, next), prior) in self
                    .cavity
                    .volume_gradient
                    .iter()
                    .zip(solid.displacement_m())
                    .zip(old.cavity.solid.displacement_m())
                {
                    for a in 0..3 {
                        delta += g[a] * (next[a] - prior[a]);
                    }
                }
                let transfer =
                    half * ((old.reservoir_pressure_pa - old.cavity.pressure_pa) + (pr - p));
                let residual = (delta
                    + self.cavity.compliance_m3_pa * (p - old.cavity.pressure_pa)
                    - transfer)
                    / self.cavity.compliance_m3_pa;
                if !delta.is_finite() || !transfer.is_finite() || !residual.is_finite() {
                    return Err(Error::Numerical("inertial reservoir residual"));
                }
                *count += 1;
                *last = Some(residual);
                Ok(Candidate {
                    solid,
                    cavity_pressure: p,
                    reservoir_pressure: pr,
                    volume,
                    delta,
                    transfer,
                    residual,
                    work,
                })
            };
            let mut a = evaluate(old.cavity.pressure_pa, &mut evaluations, &mut last)?;
            if a.residual.abs() > options.pressure_tolerance_pa {
                let mut b = evaluate(
                    old.cavity.pressure_pa + options.pressure_perturbation_pa,
                    &mut evaluations,
                    &mut last,
                )?;
                while b.residual.abs() > options.pressure_tolerance_pa {
                    let slope = (b.residual - a.residual) / (b.cavity_pressure - a.cavity_pressure);
                    if !slope.is_finite() || slope <= 1e-12 {
                        return Err(Error::Numerical("inertial reservoir pressure response"));
                    }
                    let next = b.cavity_pressure - b.residual / slope;
                    if !next.is_finite() || next == b.cavity_pressure {
                        return Err(Error::Numerical("inertial reservoir pressure convergence"));
                    }
                    a = b;
                    b = evaluate(next, &mut evaluations, &mut last)?;
                }
                a = b;
            }
            let cavity_balance = a.delta
                + self.cavity.compliance_m3_pa * (a.cavity_pressure - old.cavity.pressure_pa)
                - a.transfer;
            let reservoir_balance = self.reservoir_compliance_m3_pa
                * (a.reservoir_pressure - old.reservoir_pressure_pa)
                + a.transfer;
            let total_balance = cavity_balance + reservoir_balance;
            let mean_flow = a.transfer / dt;
            let pressure_work = 0.5 * (a.cavity_pressure + old.cavity.pressure_pa) * a.delta;
            let pressure_residual = a.work - pressure_work;
            let solid0 = old.cavity.solid.kinetic_energy_j() + old.cavity.solid.strain_energy_j();
            let solid1 = a.solid.kinetic_energy_j() + a.solid.strain_energy_j();
            let fluid0 = old.cavity.fluid_energy_j();
            let fluid1 = 0.5 * self.cavity.compliance_m3_pa * a.cavity_pressure * a.cavity_pressure;
            let reservoir0 = old.reservoir_energy_j();
            let reservoir1 = self.reservoir_energy(a.reservoir_pressure)?;
            let solid_change = solid1 - solid0;
            let fluid_change = fluid1 - fluid0;
            let reservoir_change = reservoir1 - reservoir0;
            let dissipation = dt * self.resistance_pa_s_m3 * mean_flow * mean_flow;
            let energy_residual = solid_change + fluid_change + reservoir_change + dissipation;
            let scale = solid0
                .abs()
                .max(solid1.abs())
                .max(fluid0.abs())
                .max(fluid1.abs())
                .max(reservoir0.abs())
                .max(reservoir1.abs())
                .max(pressure_work.abs())
                .max(dissipation.abs());
            let energy_limit = options
                .absolute_energy_tolerance_j
                .max(options.relative_energy_tolerance * scale);
            if !cavity_balance.is_finite()
                || !reservoir_balance.is_finite()
                || !total_balance.is_finite()
                || cavity_balance.abs() > options.inventory_tolerance_m3
                || reservoir_balance.abs() > options.inventory_tolerance_m3
                || total_balance.abs() > options.inventory_tolerance_m3
                || !mean_flow.is_finite()
                || !pressure_work.is_finite()
                || !pressure_residual.is_finite()
                || !dissipation.is_finite()
                || dissipation < 0.
                || !energy_limit.is_finite()
                || !energy_residual.is_finite()
                || pressure_residual.abs() > energy_limit
                || energy_residual.abs() > energy_limit
            {
                return Err(Error::Numerical("inertial reservoir conservation"));
            }
            if cancelled() {
                return Err(Error::Cancelled);
            }
            let report = Report {
                pressure_evaluations: evaluations,
                pressure_residual_pa: a.residual,
                mean_flow_m3_s: mean_flow,
                transferred_volume_m3: a.transfer,
                wall_volume_change_m3: a.delta,
                cavity_balance_residual_m3: cavity_balance,
                reservoir_balance_residual_m3: reservoir_balance,
                total_inventory_residual_m3: total_balance,
                pressure_work_j: pressure_work,
                pressure_work_residual_j: pressure_residual,
                solid_energy_change_j: solid_change,
                chamber_energy_change_j: fluid_change,
                reservoir_energy_change_j: reservoir_change,
                resistor_dissipation_j: dissipation,
                total_energy_residual_j: energy_residual,
            };
            let cavity = CavityState {
                model: self.cavity,
                solid: a.solid,
                pressure_pa: a.cavity_pressure,
                volume_m3: a.volume,
            };
            let state = State {
                model: self,
                cavity,
                reservoir_pressure_pa: a.reservoir_pressure,
            };
            Ok(Trial { state, report })
        };
        execute().map_err(|cause| Failure {
            cause,
            completed_pressure_evaluations: evaluations,
            last_pressure_residual_pa: last,
        })
    }
}
