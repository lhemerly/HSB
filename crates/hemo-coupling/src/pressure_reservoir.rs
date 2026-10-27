//! Narrow two-reservoir / aligned pressure-channel research experiment.
//!
//! A one-lattice-step staggered exchange; no general 3D/0D/1D coupling,
//! anatomical boundary, FSI, physiological or clinical validation is implied.
use hemo_core::{Error, Result, Volume};
use hemo_solver_0d::circuit::{Compartment, PressureLaw};
use hemo_solver_3d::{
    MAX_UPDATES,
    pressure_channel::{ChannelAcceptance, PressureChannelState, PressureSample, StepExchange},
};

const MAX_COUPLED_STEPS: usize = 2048;

#[derive(Clone, Copy, Debug)]
pub struct CouplingLimits {
    pub pressure_tolerance_pa: f64,
    pub probe_mass_tolerance_kg: f64,
    pub global_relative_mass_tolerance: f64,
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
    pub fn commit(self) -> CoupledState {
        self.state
    }
}

#[derive(Debug)]
pub struct CouplingFailure {
    pub cause: Error,
    pub completed_steps: usize,
}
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
    let [nx, ny, nz] = channel.config().dimensions;
    let fields = channel.fields()?;
    let mut residual = 0f64;
    for z in 0..nz {
        for y in 0..ny {
            for (x, target) in [(0, pressure[0]), (nx - 1, pressure[1])] {
                let actual = fields[(z * ny + y) * nx + x].pressure_pa;
                residual = residual.max((actual - target).abs());
            }
        }
    }
    if !residual.is_finite() {
        return Err(Error::Numerical("pressure reservoir boundary residual"));
    }
    Ok(residual)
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
    /// Construct only if both vascular reservoirs and existing channel pressure
    /// nodes agree under the same gauge; no state or hidden callback is modified.
    pub fn new(
        channel: PressureChannelState,
        reservoirs: [Compartment; 2],
        volumes: [Volume; 2],
        initial_pressure_tolerance_pa: f64,
    ) -> Result<Self> {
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
        limits.validate().map_err(|cause| CouplingFailure {
            cause,
            completed_steps: 0,
        })?;
        let cells = self
            .channel
            .config()
            .cells()
            .map_err(|cause| CouplingFailure {
                cause,
                completed_steps: 0,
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
            });
        }
        let mut working = self.clone();
        let mut records = Vec::with_capacity(steps);
        for k in 0..steps {
            if cancelled() {
                return Err(CouplingFailure {
                    cause: Error::Cancelled,
                    completed_steps: k,
                });
            }
            let step = working
                .one_cpu(limits, &cancelled)
                .map_err(|cause| CouplingFailure {
                    cause,
                    completed_steps: k,
                })?;
            working = step.0;
            records.push(step.1);
        }
        if cancelled() {
            return Err(CouplingFailure {
                cause: Error::Cancelled,
                completed_steps: steps,
            });
        }
        Ok(CoupledTrial {
            state: working,
            steps: records,
        })
    }
    fn one_cpu(
        &self,
        limits: CouplingLimits,
        cancelled: &(impl Fn() -> bool + Sync),
    ) -> Result<(Self, CoupledStep)> {
        let p0 = self.pressures_pa()?;
        let probe_target = channel_target(&self.channel, p0)?;
        let probe = self
            .channel
            .trial_cpu(&[probe_target], cancelled)
            .map_err(|f| f.cause)?;
        let probe_diag = probe.diagnostics.clone();
        let probe_exchange = probe_diag.exchanges[0];
        probe.commit(limits.channel)?;
        let density = self.channel.config().density_kg_m3;
        let old = [self.volumes[0].value, self.volumes[1].value];
        let predict = [
            old[0] + probe_exchange.inlet_outward_mass_kg / density,
            old[1] + probe_exchange.outlet_outward_mass_kg / density,
        ];
        let next_time = (self.channel.steps() + 1) as f64 * self.channel.config().timestep_s;
        if !next_time.is_finite() || next_time <= self.time_s() {
            return Err(Error::Numerical("pressure reservoir time cannot advance"));
        }
        let target = [
            pressure(&self.reservoirs[0], next_time, predict[0])?,
            pressure(&self.reservoirs[1], next_time, predict[1])?,
        ];
        let trial = self
            .channel
            .trial_cpu(&[channel_target(&self.channel, target)?], cancelled)
            .map_err(|f| f.cause)?;
        let d = trial.diagnostics.clone();
        let exchange = d.exchanges[0];
        let transfer_error = (exchange.inlet_outward_mass_kg
            - probe_exchange.inlet_outward_mass_kg)
            .abs()
            .max((exchange.outlet_outward_mass_kg - probe_exchange.outlet_outward_mass_kg).abs());
        if !transfer_error.is_finite() || transfer_error > limits.probe_mass_tolerance_kg {
            return Err(Error::Numerical(
                "pressure reservoir probe transfer mismatch",
            ));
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
            return Err(Error::Numerical("pressure reservoir pressure roundtrip"));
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
            return Err(Error::Numerical("pressure reservoir closed-system mass"));
        }
        let work = (p1[0] * exchange.inlet_outward_mass_kg
            + p1[1] * exchange.outlet_outward_mass_kg)
            / density;
        if !work.is_finite() {
            return Err(Error::Numerical("pressure reservoir diagnostic work"));
        }
        let channel = trial.commit(limits.channel)?;
        let volumes = [
            Volume::new::<hemo_core::uom::si::volume::cubic_meter>(updated[0]),
            Volume::new::<hemo_core::uom::si::volume::cubic_meter>(updated[1]),
        ];
        let state = Self {
            channel,
            reservoirs: self.reservoirs,
            volumes,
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
