//! Closed 0D vascular reservoir and quasi-static elastic-cavity experiment.
//! No 3D fluid momentum, solid inertia, activation, or clinical validity.
use super::dynamics::{self, ModelConfig, StepOptions};
use hemo_core::uom::si::{pressure::pascal, volume::cubic_meter};
use hemo_core::{Error, Pressure, Result, Volume, boundary::Compliance};
use hemo_solver_0d::circuit::{Compartment, PressureLaw};
use std::ptr;

const VOLUME_LIMIT_M3: f64 = 1e-12;
const ENERGY_LIMIT_J: f64 = 1e-9;

#[derive(Debug, Clone, Copy)]
pub struct Config {
    pub wall: ModelConfig,
    pub reservoir_compliance_m3_pa: f64,
    pub reservoir_unstressed_volume_m3: f64,
}
impl Default for Config {
    fn default() -> Self {
        Self {
            wall: ModelConfig::default(),
            reservoir_compliance_m3_pa: 1.4857142857142858e-6,
            reservoir_unstressed_volume_m3: 1.,
        }
    }
}

#[derive(Debug)]
pub struct Model {
    cavity: dynamics::Model,
    reservoir: Compartment,
    compliance: f64,
}

#[derive(Debug)]
pub struct State<'a> {
    model: &'a Model,
    cavity: dynamics::State<'a>,
    reservoir_volume_m3: f64,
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
    pub fn cavity_strain_energy_j(&self) -> f64 {
        self.cavity.strain_energy_j()
    }
    pub fn reservoir_volume_m3(&self) -> f64 {
        self.reservoir_volume_m3
    }
    pub fn reservoir_pressure_pa(&self) -> f64 {
        self.model
            .reservoir
            .pressure_pa(self.time_s(), self.reservoir_volume_m3)
    }
    pub fn reservoir_energy_j(&self) -> f64 {
        self.model.energy(self.reservoir_volume_m3)
    }
    pub fn total_volume_m3(&self) -> f64 {
        self.cavity.volume_m3() + self.reservoir_volume_m3
    }
}

#[derive(Debug, Clone, Copy)]
pub struct StepReport {
    pub cavity: dynamics::StepReport,
    pub reservoir_pressure_pa: f64,
    pub reservoir_volume_m3: f64,
    pub reservoir_energy_change_j: f64,
    pub reservoir_backward_euler_dissipation_j: f64,
    pub total_volume_error_m3: f64,
    pub total_energy_residual_j: f64,
}

#[derive(Debug)]
pub struct Trial<'a> {
    model: &'a Model,
    cavity: dynamics::Trial<'a>,
    reservoir_volume_m3: f64,
    report: StepReport,
}
impl<'a> Trial<'a> {
    pub fn cavity_state(&self) -> &dynamics::State<'a> {
        self.cavity.state()
    }
    pub fn reservoir_volume_m3(&self) -> f64 {
        self.reservoir_volume_m3
    }
    pub fn report(&self) -> &StepReport {
        &self.report
    }
    pub fn commit(self) -> State<'a> {
        State {
            model: self.model,
            cavity: self.cavity.commit(),
            reservoir_volume_m3: self.reservoir_volume_m3,
        }
    }
}

impl Model {
    pub fn new(config: Config) -> Result<Self> {
        if !config.reservoir_unstressed_volume_m3.is_finite()
            || config.reservoir_unstressed_volume_m3 <= 0.
        {
            return Err(Error::InvalidInput("closed reservoir unstressed volume"));
        }
        let compliance = Compliance::from_si(config.reservoir_compliance_m3_pa)?;
        let reservoir = Compartment {
            unstressed_volume: Volume::new::<cubic_meter>(config.reservoir_unstressed_volume_m3),
            pressure_law: PressureLaw::Vascular {
                compliance,
                reference_pressure: Pressure::new::<pascal>(0.),
            },
        };
        Ok(Self {
            cavity: dynamics::Model::new(config.wall)?,
            reservoir,
            compliance: compliance.si(),
        })
    }
    fn energy(&self, volume: f64) -> f64 {
        let s = volume - self.reservoir.unstressed_volume.value;
        0.5 * s * s / self.compliance
    }

    /// Initialize both committed components at physical time zero.
    pub fn initialize(
        &self,
        cavity_pressure_pa: f64,
        reservoir_pressure_pa: f64,
        cancelled: impl Fn() -> bool,
    ) -> Result<State<'_>> {
        if !reservoir_pressure_pa.is_finite() || reservoir_pressure_pa < 0. {
            return Err(Error::InvalidInput("closed reservoir initial pressure"));
        }
        let volume =
            self.reservoir.unstressed_volume.value + self.compliance * reservoir_pressure_pa;
        if !volume.is_finite() || volume <= 0. || !self.energy(volume).is_finite() {
            return Err(Error::InvalidInput("closed reservoir initial volume"));
        }
        let actual_pressure = self.reservoir.pressure_pa(0., volume);
        if !actual_pressure.is_finite()
            || (actual_pressure - reservoir_pressure_pa).abs()
                > 1e-8 + 1e-12 * reservoir_pressure_pa.abs()
        {
            return Err(Error::InvalidInput(
                "closed reservoir initial pressure rounding",
            ));
        }
        let cavity = self.cavity.initialize(cavity_pressure_pa, &cancelled)?;
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(State {
            model: self,
            cavity,
            reservoir_volume_m3: volume,
        })
    }

    /// Stage a closed-system step; only `Trial::commit` advances either component.
    pub fn trial<'a>(
        &'a self,
        old: &State<'a>,
        dt: f64,
        options: StepOptions,
        cancelled: impl Fn() -> bool,
    ) -> std::result::Result<Trial<'a>, dynamics::Failure> {
        let mut completed = 0usize;
        let mut last = None;
        let mut run = || -> Result<Trial<'a>> {
            if cancelled() {
                return Err(Error::Cancelled);
            }
            if !ptr::eq(self, old.model) {
                return Err(Error::InvalidInput("closed reservoir model identity"));
            }
            let reservoir0 = old.reservoir_volume_m3;
            let cavity0 = old.cavity.volume_m3();
            let initial_pressure = old.reservoir_pressure_pa();
            let source = |candidate_cavity: f64| -> Result<f64> {
                let volume = reservoir0 - (candidate_cavity - cavity0);
                if !volume.is_finite() || volume <= 0. {
                    return Err(Error::InvalidInput("closed reservoir candidate volume"));
                }
                let p = self.reservoir.pressure_pa(old.time_s() + dt, volume);
                if !p.is_finite() || p < 0. {
                    return Err(Error::InvalidInput("closed reservoir candidate pressure"));
                }
                Ok(p)
            };
            let cavity = self
                .cavity
                .trial_with_source(
                    &old.cavity,
                    initial_pressure,
                    dt,
                    options,
                    source,
                    &cancelled,
                )
                .map_err(|f| {
                    completed = f.completed_pressure_evaluations;
                    last = f.last_volume_residual_m3;
                    f.cause
                })?;
            let r = *cavity.report();
            completed = r.pressure_evaluations;
            last = Some(r.volume_residual_m3);
            let delta = cavity.state().volume_m3() - cavity0;
            let reservoir_volume = reservoir0 - delta;
            if !reservoir_volume.is_finite() || reservoir_volume <= 0. {
                return Err(Error::InvalidInput("closed reservoir endpoint volume"));
            }
            let pressure = self
                .reservoir
                .pressure_pa(cavity.state().time_s(), reservoir_volume);
            let before = self.energy(reservoir0);
            let after = self.energy(reservoir_volume);
            let reservoir_energy_change = after - before;
            let reservoir_numerical = 0.5 * delta * delta / self.compliance;
            let total_volume_error =
                (cavity.state().volume_m3() + reservoir_volume) - old.total_volume_m3();
            let energy_residual = r.solid_energy_change_j
                + reservoir_energy_change
                + r.resistor_dissipation_j
                + r.backward_euler_dissipation_j
                + reservoir_numerical;
            if [
                pressure,
                before,
                after,
                reservoir_energy_change,
                reservoir_numerical,
                total_volume_error,
                energy_residual,
            ]
            .iter()
            .any(|x| !x.is_finite())
                || pressure < 0.
                || (pressure - r.upstream_pressure_pa).abs() > 1e-8
                || total_volume_error.abs() > VOLUME_LIMIT_M3
                || energy_residual.abs() > ENERGY_LIMIT_J
                || reservoir_numerical < 0.
            {
                return Err(Error::Numerical("closed reservoir conservation"));
            }
            if cancelled() {
                return Err(Error::Cancelled);
            }
            let report = StepReport {
                cavity: r,
                reservoir_pressure_pa: pressure,
                reservoir_volume_m3: reservoir_volume,
                reservoir_energy_change_j: reservoir_energy_change,
                reservoir_backward_euler_dissipation_j: reservoir_numerical,
                total_volume_error_m3: total_volume_error,
                total_energy_residual_j: energy_residual,
            };
            Ok(Trial {
                model: self,
                cavity,
                reservoir_volume_m3: reservoir_volume,
                report,
            })
        };
        run().map_err(|cause| dynamics::Failure {
            cause,
            completed_pressure_evaluations: completed,
            last_volume_residual_m3: last,
        })
    }
}
