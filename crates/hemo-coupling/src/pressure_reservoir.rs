//! Narrow two-reservoir / aligned pressure-channel research experiment.
//!
//! A one-lattice-step staggered exchange; no general 3D/0D/1D coupling,
//! anatomical boundary, FSI, physiological or clinical validation is implied.
use hemo_core::{Error, Result, Volume};
use hemo_solver_0d::circuit::{Compartment, PressureLaw};
use hemo_solver_3d::{
    MAX_UPDATES,
    pressure_channel::{
        ChannelAcceptance, PressureChannelState, PressureChannelTrial, PressureSample, StepExchange,
    },
    voxel::Failure as ChannelFailure,
};

pub mod checkpoint;

const MAX_COUPLED_STEPS: usize = 2048;

#[derive(Clone, Copy, Debug)]
pub struct CouplingLimits {
    pub pressure_tolerance_pa: f64,
    pub probe_mass_tolerance_kg: f64,
    pub global_relative_mass_tolerance: f64,
    /// Optional bound on the window's sum of absolute per-step aggregate
    /// collision mass changes, divided by the window's initial channel mass.
    pub maximum_relative_collision_source: Option<f64>,
    pub channel: ChannelAcceptance,
}
impl CouplingLimits {
    fn validate(&self) -> Result<()> {
        if !self.pressure_tolerance_pa.is_finite()
            || self.pressure_tolerance_pa <= 0.
            || !self.probe_mass_tolerance_kg.is_finite()
            || self.probe_mass_tolerance_kg <= 0.
            || !self.global_relative_mass_tolerance.is_finite()
            || !(0. ..=0.1).contains(&self.global_relative_mass_tolerance)
            || self
                .maximum_relative_collision_source
                .is_some_and(|v| !v.is_finite() || !(0. ..=0.1).contains(&v))
            || !self.channel.maximum_mach.is_finite()
            || !(0. ..=0.15).contains(&self.channel.maximum_mach)
            || !self
                .channel
                .maximum_relative_mass_balance_residual
                .is_finite()
            || !(0. ..=0.1).contains(&self.channel.maximum_relative_mass_balance_residual)
        {
            return Err(Error::InvalidInput("pressure reservoir coupling limits"));
        }
        Ok(())
    }
}

#[derive(Clone, Debug)]
pub struct CoupledState {
    channel: PressureChannelState,
    reservoirs: [Compartment; 2],
    volumes: [Volume; 2],
    collision_source: CollisionSourceLedger,
    committed: bool,
}

/// Caller-persisted accounting window; values must retain their provenance.
/// The numerator sums absolute per-step aggregate sources, not per-cell sources.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct CollisionSourceLedger {
    pub reference_channel_mass_kg: f64,
    pub accumulated_absolute_collision_kg: f64,
}
impl CollisionSourceLedger {
    fn validate(self) -> Result<Self> {
        if !self.reference_channel_mass_kg.is_finite()
            || self.reference_channel_mass_kg <= 0.
            || !self.accumulated_absolute_collision_kg.is_finite()
            || self.accumulated_absolute_collision_kg < 0.
            || !(self.accumulated_absolute_collision_kg / self.reference_channel_mass_kg)
                .is_finite()
        {
            return Err(Error::InvalidInput(
                "pressure reservoir collision source ledger",
            ));
        }
        Ok(self)
    }
    pub fn relative_absolute_source(self) -> f64 {
        self.accumulated_absolute_collision_kg / self.reference_channel_mass_kg
    }
    fn advanced(self, collision_mass_kg: f64) -> Result<Self> {
        let accumulated = self.accumulated_absolute_collision_kg + collision_mass_kg.abs();
        if !accumulated.is_finite() || !(accumulated / self.reference_channel_mass_kg).is_finite() {
            return Err(Error::Numerical(
                "pressure reservoir collision source overflow",
            ));
        }
        Ok(Self {
            accumulated_absolute_collision_kg: accumulated,
            ..self
        })
    }
}

#[derive(Clone, Debug)]
pub struct CoupledStep {
    pub end_time_s: f64,
    pub reservoir_pressure_pa: [f64; 2],
    pub reservoir_volume_m3: [f64; 2],
    pub exchange: StepExchange,
    pub channel_initial_mass_kg: f64,
    pub channel_final_mass_kg: f64,
    pub channel_mass_residual_kg: f64,
    pub channel_maximum_mach: f64,
    pub pressure_roundtrip_max_pa: f64,
    pub probe_transfer_max_difference_kg: f64,
    pub global_mass_residual_kg: f64,
    /// End-pressure times outward nominal volume; model diagnostic only.
    pub pressure_transfer_work_j: f64,
}

#[derive(Debug)]
pub struct CoupledTrial {
    state: CoupledState,
    pub steps: Vec<CoupledStep>,
}
impl CoupledTrial {
    pub fn state(&self) -> &CoupledState {
        &self.state
    }
    /// Returns the jointly accepted state; the original remains unchanged.
    pub fn commit(mut self) -> CoupledState {
        self.state.committed = true;
        self.state
    }
}

#[derive(Debug)]
pub struct CouplingFailure {
    pub cause: Error,
    /// Completed steps in the discarded trial, not committed progress.
    pub completed_steps: usize,
    /// Last completed trial step for diagnosis only; this is not a checkpoint.
    pub last_completed_diagnostic: Option<Box<CoupledStep>>,
    /// Optional backend details, including GPU status where available.
    pub channel_failure: Option<Box<ChannelFailure>>,
}

struct StepFailure {
    cause: Error,
    channel_failure: Option<Box<ChannelFailure>>,
}
impl From<Error> for StepFailure {
    fn from(cause: Error) -> Self {
        Self {
            cause,
            channel_failure: None,
        }
    }
}
impl From<ChannelFailure> for StepFailure {
    fn from(failure: ChannelFailure) -> Self {
        Self {
            cause: failure.cause.clone(),
            channel_failure: Some(Box::new(failure)),
        }
    }
}
trait ChannelBackend {
    fn trial(
        &mut self,
        channel: &PressureChannelState,
        sample: PressureSample,
        cancelled: &(impl Fn() -> bool + Sync),
    ) -> std::result::Result<PressureChannelTrial, ChannelFailure>;

    fn correct(
        &mut self,
        channel: &PressureChannelState,
        probe: PressureChannelTrial,
        sample: PressureSample,
        cancelled: &(impl Fn() -> bool + Sync),
    ) -> std::result::Result<PressureChannelTrial, ChannelFailure> {
        drop(probe);
        self.trial(channel, sample, cancelled)
    }
}
struct CpuBackend;
impl ChannelBackend for CpuBackend {
    fn trial(
        &mut self,
        channel: &PressureChannelState,
        sample: PressureSample,
        cancelled: &(impl Fn() -> bool + Sync),
    ) -> std::result::Result<PressureChannelTrial, ChannelFailure> {
        channel.trial_cpu(&[sample], cancelled)
    }

    fn correct(
        &mut self,
        _channel: &PressureChannelState,
        probe: PressureChannelTrial,
        sample: PressureSample,
        cancelled: &(impl Fn() -> bool + Sync),
    ) -> std::result::Result<PressureChannelTrial, ChannelFailure> {
        probe.retarget_cpu(sample, cancelled)
    }
}

pub mod circulation;

#[cfg(feature = "pressure-channel-gpu")]
mod gpu;
#[cfg(feature = "pressure-channel-gpu")]
pub use gpu::CouplingGpuTiming;
impl std::fmt::Display for CouplingFailure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{} after {} coupled steps",
            self.cause, self.completed_steps
        )
    }
}
impl std::error::Error for CouplingFailure {}

fn pressure(compartment: &Compartment, time: f64, volume: f64) -> Result<f64> {
    if !volume.is_finite()
        || volume <= 0.
        || !compartment.unstressed_volume.value.is_finite()
        || compartment.unstressed_volume.value < 0.
    {
        return Err(Error::InvalidInput("pressure reservoir volume"));
    }
    match compartment.pressure_law {
        PressureLaw::Vascular {
            reference_pressure, ..
        } if reference_pressure.value.is_finite() => {}
        _ => {
            return Err(Error::InvalidInput(
                "pressure reservoir requires vascular compliance",
            ));
        }
    }
    let p = compartment.pressure_pa(time, volume);
    if !p.is_finite() {
        return Err(Error::Numerical("pressure reservoir pressure"));
    }
    Ok(p)
}
fn boundary_residual(channel: &PressureChannelState, pressure: [f64; 2]) -> Result<f64> {
    channel.boundary_pressure_residual_pa(pressure)
}
fn channel_target(channel: &PressureChannelState, p: [f64; 2]) -> Result<PressureSample> {
    let c = channel.config();
    let scale = c.density_kg_m3 * (c.spacing_m / c.timestep_s).powi(2) / 3.;
    if !scale.is_finite()
        || scale <= 0.
        || p.iter()
            .any(|x| !x.is_finite() || !(-0.1..=0.1).contains(&(x / scale)))
    {
        return Err(Error::InvalidInput(
            "pressure reservoir target outside channel range",
        ));
    }
    Ok(PressureSample {
        inlet_pa: p[0],
        outlet_pa: p[1],
    })
}

impl CoupledState {
    /// Start a new collision-source accounting window. This does not restore
    /// a previous ledger; use `restore_with_source_ledger` for checkpoints.
    pub fn new(
        channel: PressureChannelState,
        reservoirs: [Compartment; 2],
        volumes: [Volume; 2],
        initial_pressure_tolerance_pa: f64,
    ) -> Result<Self> {
        if !channel.is_committed() {
            return Err(Error::InvalidInput("pressure reservoir staged channel"));
        }
        let ledger = CollisionSourceLedger {
            reference_channel_mass_kg: channel.interior_mass_kg()?,
            accumulated_absolute_collision_kg: 0.,
        };
        Self::restore_with_source_ledger(
            channel,
            reservoirs,
            volumes,
            initial_pressure_tolerance_pa,
            ledger,
        )
    }
    /// Restore a caller-provenanced source ledger with channel and reservoirs.
    /// The caller must preserve and authenticate the ledger with the checkpoint.
    pub fn restore_with_source_ledger(
        channel: PressureChannelState,
        reservoirs: [Compartment; 2],
        volumes: [Volume; 2],
        initial_pressure_tolerance_pa: f64,
        ledger: CollisionSourceLedger,
    ) -> Result<Self> {
        if !channel.is_committed() {
            return Err(Error::InvalidInput("pressure reservoir staged channel"));
        }
        let collision_source = ledger.validate()?;
        if !initial_pressure_tolerance_pa.is_finite() || initial_pressure_tolerance_pa <= 0. {
            return Err(Error::InvalidInput("initial pressure tolerance"));
        }
        let p = [
            pressure(&reservoirs[0], channel.time_s(), volumes[0].value)?,
            pressure(&reservoirs[1], channel.time_s(), volumes[1].value)?,
        ];
        channel_target(&channel, p)?;
        if boundary_residual(&channel, p)? > initial_pressure_tolerance_pa {
            return Err(Error::InvalidInput(
                "initial channel-reservoir pressure mismatch",
            ));
        }
        Ok(Self {
            channel,
            reservoirs,
            volumes,
            collision_source,
            committed: true,
        })
    }
    pub fn channel(&self) -> &PressureChannelState {
        &self.channel
    }
    pub fn reservoirs(&self) -> &[Compartment; 2] {
        &self.reservoirs
    }
    pub fn volumes(&self) -> [Volume; 2] {
        self.volumes
    }
    pub fn collision_source_ledger(&self) -> CollisionSourceLedger {
        self.collision_source
    }
    pub fn time_s(&self) -> f64 {
        self.channel.time_s()
    }
    pub fn pressures_pa(&self) -> Result<[f64; 2]> {
        Ok([
            pressure(&self.reservoirs[0], self.time_s(), self.volumes[0].value)?,
            pressure(&self.reservoirs[1], self.time_s(), self.volumes[1].value)?,
        ])
    }
    /// Trial `steps` one-lattice-step exchanges. The original state is never
    /// mutated. A cancellation observation must be pure and thread-safe.
    pub fn trial_cpu(
        &self,
        steps: usize,
        limits: CouplingLimits,
        cancelled: impl Fn() -> bool + Sync,
    ) -> std::result::Result<CoupledTrial, CouplingFailure> {
        self.trial_cpu_with_progress(steps, limits, |_| cancelled())
    }
    /// Trial with an observational cancellation callback receiving the number
    /// of fully completed, still-uncommitted coupled steps. It may be polled
    /// repeatedly from worker threads and must be pure and thread-safe.
    pub fn trial_cpu_with_progress(
        &self,
        steps: usize,
        limits: CouplingLimits,
        cancelled: impl Fn(usize) -> bool + Sync,
    ) -> std::result::Result<CoupledTrial, CouplingFailure> {
        self.trial_with_backend(steps, limits, &cancelled, &mut CpuBackend)
    }
    fn trial_with_backend(
        &self,
        steps: usize,
        limits: CouplingLimits,
        cancelled: &(impl Fn(usize) -> bool + Sync),
        backend: &mut impl ChannelBackend,
    ) -> std::result::Result<CoupledTrial, CouplingFailure> {
        if !self.committed {
            return Err(CouplingFailure {
                cause: Error::InvalidInput("pressure reservoir staged state"),
                completed_steps: 0,
                last_completed_diagnostic: None,
                channel_failure: None,
            });
        }
        limits.validate().map_err(|cause| CouplingFailure {
            cause,
            completed_steps: 0,
            last_completed_diagnostic: None,
            channel_failure: None,
        })?;
        let cells = self
            .channel
            .config()
            .cells()
            .map_err(|cause| CouplingFailure {
                cause,
                completed_steps: 0,
                last_completed_diagnostic: None,
                channel_failure: None,
            })?;
        if steps == 0
            || steps > MAX_COUPLED_STEPS
            || cells
                .checked_mul(steps)
                .and_then(|x| x.checked_mul(2))
                .is_none_or(|x| x > MAX_UPDATES)
        {
            return Err(CouplingFailure {
                cause: Error::ResourceLimit("pressure reservoir work"),
                completed_steps: 0,
                last_completed_diagnostic: None,
                channel_failure: None,
            });
        }
        if limits
            .maximum_relative_collision_source
            .is_some_and(|limit| self.collision_source.relative_absolute_source() > limit)
        {
            return Err(CouplingFailure {
                cause: Error::Numerical("pressure reservoir collision source budget"),
                completed_steps: 0,
                last_completed_diagnostic: None,
                channel_failure: None,
            });
        }
        let mut working = self.clone();
        let mut records: Vec<CoupledStep> = Vec::with_capacity(steps);
        for k in 0..steps {
            if cancelled(k) {
                return Err(CouplingFailure {
                    cause: Error::Cancelled,
                    completed_steps: k,
                    last_completed_diagnostic: records.last().cloned().map(Box::new),
                    channel_failure: None,
                });
            }
            let during_step = || cancelled(k);
            let step = working
                .one_step(limits, &during_step, backend)
                .map_err(|failure| CouplingFailure {
                    cause: failure.cause,
                    completed_steps: k,
                    last_completed_diagnostic: records.last().cloned().map(Box::new),
                    channel_failure: failure.channel_failure,
                })?;
            if limits
                .maximum_relative_collision_source
                .is_some_and(|limit| step.0.collision_source.relative_absolute_source() > limit)
            {
                return Err(CouplingFailure {
                    cause: Error::Numerical("pressure reservoir collision source budget"),
                    completed_steps: k,
                    last_completed_diagnostic: records.last().cloned().map(Box::new),
                    channel_failure: None,
                });
            }
            working = step.0;
            records.push(step.1);
        }
        if cancelled(steps) {
            return Err(CouplingFailure {
                cause: Error::Cancelled,
                completed_steps: steps,
                last_completed_diagnostic: records.last().cloned().map(Box::new),
                channel_failure: None,
            });
        }
        Ok(CoupledTrial {
            state: working,
            steps: records,
        })
    }
    fn one_step(
        &self,
        limits: CouplingLimits,
        cancelled: &(impl Fn() -> bool + Sync),
        backend: &mut impl ChannelBackend,
    ) -> std::result::Result<(Self, CoupledStep), StepFailure> {
        let p0 = self.pressures_pa()?;
        let probe_target = channel_target(&self.channel, p0)?;
        let probe = backend.trial(&self.channel, probe_target, cancelled)?;
        let probe_diag = probe.diagnostics().clone();
        let probe_exchange = probe_diag.exchanges[0];
        probe.validate(limits.channel)?;
        let density = self.channel.config().density_kg_m3;
        let old = [self.volumes[0].value, self.volumes[1].value];
        let predict = [
            old[0] + probe_exchange.inlet_outward_mass_kg / density,
            old[1] + probe_exchange.outlet_outward_mass_kg / density,
        ];
        let next_time = (self.channel.steps() + 1) as f64 * self.channel.config().timestep_s;
        if !next_time.is_finite() || next_time <= self.time_s() {
            return Err(Error::Numerical("pressure reservoir time cannot advance").into());
        }
        let target = [
            pressure(&self.reservoirs[0], next_time, predict[0])?,
            pressure(&self.reservoirs[1], next_time, predict[1])?,
        ];
        let trial = backend.correct(
            &self.channel,
            probe,
            channel_target(&self.channel, target)?,
            cancelled,
        )?;
        let d = trial.diagnostics().clone();
        let exchange = d.exchanges[0];
        let transfer_error = (exchange.inlet_outward_mass_kg
            - probe_exchange.inlet_outward_mass_kg)
            .abs()
            .max((exchange.outlet_outward_mass_kg - probe_exchange.outlet_outward_mass_kg).abs());
        if !transfer_error.is_finite() || transfer_error > limits.probe_mass_tolerance_kg {
            return Err(Error::Numerical("pressure reservoir probe transfer mismatch").into());
        }
        let updated = [
            old[0] + exchange.inlet_outward_mass_kg / density,
            old[1] + exchange.outlet_outward_mass_kg / density,
        ];
        let p1 = [
            pressure(&self.reservoirs[0], next_time, updated[0])?,
            pressure(&self.reservoirs[1], next_time, updated[1])?,
        ];
        let mismatch = (p1[0] - target[0])
            .abs()
            .max((p1[1] - target[1]).abs())
            .max(boundary_residual(trial.state(), p1)?);
        if !mismatch.is_finite() || mismatch > limits.pressure_tolerance_pa {
            return Err(Error::Numerical("pressure reservoir pressure roundtrip").into());
        }
        let global = (d.final_interior_mass_kg - d.initial_interior_mass_kg)
            + density * ((updated[0] - old[0]) + (updated[1] - old[1]))
            - exchange.collision_mass_change_kg;
        let initial_total = d.initial_interior_mass_kg + density * (old[0] + old[1]);
        if !global.is_finite()
            || !initial_total.is_finite()
            || initial_total <= 0.
            || global.abs() / initial_total > limits.global_relative_mass_tolerance
        {
            return Err(Error::Numerical("pressure reservoir closed-system mass").into());
        }
        let work = (p1[0] * exchange.inlet_outward_mass_kg
            + p1[1] * exchange.outlet_outward_mass_kg)
            / density;
        if !work.is_finite() {
            return Err(Error::Numerical("pressure reservoir diagnostic work").into());
        }
        let channel = trial.commit(limits.channel)?;
        let collision_source = self
            .collision_source
            .advanced(exchange.collision_mass_change_kg)?;
        let volumes = [
            Volume::new::<hemo_core::uom::si::volume::cubic_meter>(updated[0]),
            Volume::new::<hemo_core::uom::si::volume::cubic_meter>(updated[1]),
        ];
        let state = Self {
            channel,
            reservoirs: self.reservoirs,
            volumes,
            collision_source,
            committed: false,
        };
        Ok((
            state,
            CoupledStep {
                end_time_s: next_time,
                reservoir_pressure_pa: p1,
                reservoir_volume_m3: updated,
                exchange,
                channel_initial_mass_kg: d.initial_interior_mass_kg,
                channel_final_mass_kg: d.final_interior_mass_kg,
                channel_mass_residual_kg: d.mass_balance_residual_kg,
                channel_maximum_mach: d.maximum_mach,
                pressure_roundtrip_max_pa: mismatch,
                probe_transfer_max_difference_kg: transfer_error,
                global_mass_residual_kg: global,
                pressure_transfer_work_j: work,
            },
        ))
    }
}

#[cfg(test)]
mod collision_source_tests {
    use super::{
        ChannelBackend, ChannelFailure, CollisionSourceLedger, CoupledState, CouplingLimits,
    };
    use hemo_core::{
        Error, Pressure, Volume,
        boundary::Compliance,
        uom::si::{pressure::pascal, volume::cubic_meter},
    };
    use hemo_solver_0d::circuit::{Compartment, PressureLaw};
    use hemo_solver_3d::{
        Config,
        pressure_channel::{
            ChannelAcceptance, PressureChannelState, PressureChannelTrial, PressureSample,
        },
    };

    #[test]
    fn accumulated_source_rejects_overflow() {
        let ledger = CollisionSourceLedger {
            reference_channel_mass_kg: 1.,
            accumulated_absolute_collision_kg: f64::MAX,
        };
        assert!(matches!(
            ledger.advanced(f64::MAX),
            Err(Error::Numerical(_))
        ));
        let ledger = CollisionSourceLedger {
            reference_channel_mass_kg: f64::MIN_POSITIVE,
            accumulated_absolute_collision_kg: 1.,
        };
        assert!(matches!(ledger.advanced(10.), Err(Error::Numerical(_))));
    }

    struct BrokenBackend;
    impl ChannelBackend for BrokenBackend {
        fn trial(
            &mut self,
            _: &PressureChannelState,
            _: PressureSample,
            _: &(impl Fn() -> bool + Sync),
        ) -> std::result::Result<PressureChannelTrial, ChannelFailure> {
            Err(ChannelFailure {
                cause: Error::Numerical("simulated device failure"),
                completed_steps: 0,
                failing_cell: Some(7),
                gpu_status: Some(42),
            })
        }
    }
    #[test]
    fn backend_failure_details_survive_coupled_rollback() {
        let cfg = Config {
            dimensions: [8, 6, 5],
            spacing_m: 0.0005,
            timestep_s: 0.2 / 91.,
            density_kg_m3: 1060.,
            dynamic_viscosity_pa_s: 0.004,
            acceleration_x_m_s2: 0.,
            wall_y: true,
        };
        let n = cfg.cells().unwrap();
        let channel =
            PressureChannelState::initialize(cfg, &vec![1.; n], &vec![[0.; 3]; n]).unwrap();
        let reservoir = Compartment {
            unstressed_volume: Volume::new::<cubic_meter>(1e-4),
            pressure_law: PressureLaw::Vascular {
                compliance: Compliance::from_si(5e-7).unwrap(),
                reference_pressure: Pressure::new::<pascal>(0.),
            },
        };
        let state = CoupledState::new(
            channel,
            [reservoir, reservoir],
            [Volume::new::<cubic_meter>(1e-4); 2],
            1e-5,
        )
        .unwrap();
        let before = state.to_checkpoint_bytes().unwrap();
        let limits = CouplingLimits {
            pressure_tolerance_pa: 1e-5,
            probe_mass_tolerance_kg: 1e-13,
            global_relative_mass_tolerance: 1e-9,
            maximum_relative_collision_source: None,
            channel: ChannelAcceptance {
                maximum_mach: 0.15,
                maximum_relative_mass_balance_residual: 1e-8,
            },
        };
        let failure = state
            .trial_with_backend(1, limits, &|_| false, &mut BrokenBackend)
            .unwrap_err();
        assert_eq!(failure.cause, Error::Numerical("simulated device failure"));
        assert_eq!(failure.completed_steps, 0);
        let detail = failure.channel_failure.unwrap();
        assert_eq!(detail.failing_cell, Some(7));
        assert_eq!(detail.gpu_status, Some(42));
        assert_eq!(state.to_checkpoint_bytes().unwrap(), before);
    }
}
