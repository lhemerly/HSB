//! Experimental staggered aligned 3D channel with closed 0D/1D circulation.
//! The channel link transfer is held constant over one lattice step; this is
//! not implicit coupling, anatomical validation or complete energy accounting.
pub mod checkpoint;

use super::{
    ChannelBackend, ChannelFailure, CollisionSourceLedger, CoupledState, CoupledStep,
    CouplingLimits, CpuBackend, MAX_COUPLED_STEPS, MAX_UPDATES, StepFailure, boundary_residual,
    channel_target,
};
use crate::{CircuitBoundary, Circulation, PortState};
use hemo_core::{
    Error, Result, Time, Volume,
    uom::si::{time::second, volume::cubic_meter},
};
use hemo_solver_0d::circuit::PressureLaw;
use hemo_solver_1d::{
    Boundary,
    dynamics::{BoundaryDynamics, BoundaryExchange},
    network::{AdvanceBudget, NetworkAdvance},
};
use hemo_solver_3d::pressure_channel::PressureChannelState;

#[derive(Clone)]
struct SourcedCircuit {
    circuit: CircuitBoundary,
    indices: [usize; 2],
    source_m3_s: [f64; 2],
}
impl BoundaryDynamics for SourcedCircuit {
    fn state(&self) -> &[f64] {
        self.circuit.state()
    }
    fn set_state(&mut self, state: &[f64]) -> Result<()> {
        self.circuit.set_state(state)
    }
    fn boundary(&self, node: usize, time: f64) -> Result<Boundary> {
        self.circuit.boundary(node, time)
    }
    fn rhs(&self, time: f64, exchanges: &[BoundaryExchange], derivative: &mut [f64]) -> Result<()> {
        self.circuit.rhs(time, exchanges, derivative)?;
        for i in 0..2 {
            derivative[self.indices[i]] += self.source_m3_s[i];
            if !derivative[self.indices[i]].is_finite() {
                return Err(Error::Numerical("multiscale circuit source overflow"));
            }
        }
        Ok(())
    }
    fn maximum_step_seconds(&self, time: f64) -> Result<f64> {
        self.circuit.maximum_step_seconds(time)
    }
}

#[derive(Debug, Clone)]
pub struct MultiscaleState {
    channel: CoupledState,
    circulation: Circulation,
    compartments: [usize; 2],
}
#[derive(Debug, Clone)]
pub struct MultiscaleStep {
    pub channel: CoupledStep,
    pub network: NetworkAdvance,
    /// Change in 0D+1D stored volume minus channel probe volume transfers.
    pub circulation_source_residual_m3: f64,
    pub initial_circulation_volume_m3: f64,
    pub final_circulation_volume_m3: f64,
    /// End-state instantaneous 1D port observations, not stage-integrated flux.
    pub port_states: Vec<PortState>,
    pub final_vessel_volume_m3: f64,
    pub final_circuit_volume_m3: f64,
}
#[derive(Debug)]
pub struct MultiscaleTrial {
    state: MultiscaleState,
    pub steps: Vec<MultiscaleStep>,
}
impl MultiscaleTrial {
    pub fn state(&self) -> &MultiscaleState {
        &self.state
    }
    pub fn commit(mut self) -> MultiscaleState {
        self.state.channel.committed = true;
        self.state
    }
}
#[derive(Debug)]
pub struct MultiscaleFailure {
    pub cause: Error,
    pub completed_steps: usize,
    pub last_completed_diagnostic: Option<Box<MultiscaleStep>>,
    pub channel_failure: Option<Box<ChannelFailure>>,
}
impl std::fmt::Display for MultiscaleFailure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{} after {} multiscale steps",
            self.cause, self.completed_steps
        )
    }
}
impl std::error::Error for MultiscaleFailure {}

impl MultiscaleState {
    /// Both indices refer to distinct vascular compartments in the already
    /// closed circulation. The channel and circulation clocks must coincide.
    pub fn new(
        channel: PressureChannelState,
        circulation: Circulation,
        compartments: [usize; 2],
        initial_pressure_tolerance_pa: f64,
    ) -> Result<Self> {
        if !circulation.external_links().is_empty() {
            return Err(Error::InvalidInput(
                "circulation requires moving FSI external coupling",
            ));
        }
        if compartments[0] == compartments[1]
            || compartments
                .iter()
                .any(|&i| i >= circulation.circuit.model.compartments().len())
        {
            return Err(Error::InvalidInput("multiscale compartment binding"));
        }
        let density = channel.config().density_kg_m3;
        if circulation
            .network
            .segments()
            .iter()
            .any(|s| (s.vessel().tube().density().value / density - 1.).abs() > 1e-12)
        {
            return Err(Error::InvalidInput("multiscale density mismatch"));
        }
        if !same_time(channel.time_s(), circulation.time_seconds()) {
            return Err(Error::InvalidInput("multiscale clocks differ"));
        }
        let models = circulation.circuit.model.compartments();
        let reservoirs = [models[compartments[0]], models[compartments[1]]];
        if reservoirs
            .iter()
            .any(|c| !matches!(c.pressure_law, PressureLaw::Vascular { .. }))
        {
            return Err(Error::InvalidInput(
                "multiscale requires vascular compartments",
            ));
        }
        let volumes =
            compartments.map(|i| Volume::new::<cubic_meter>(circulation.circuit.volumes[i]));
        let channel =
            CoupledState::new(channel, reservoirs, volumes, initial_pressure_tolerance_pa)?;
        Ok(Self {
            channel,
            circulation,
            compartments,
        })
    }
    pub fn channel(&self) -> &CoupledState {
        &self.channel
    }
    pub fn circulation(&self) -> &Circulation {
        &self.circulation
    }
    pub fn compartments(&self) -> [usize; 2] {
        self.compartments
    }
    pub fn collision_source_ledger(&self) -> CollisionSourceLedger {
        self.channel.collision_source_ledger()
    }
    /// Progress counts fully completed but still uncommitted lattice steps.
    /// The pure cancellation callback may also be called by channel workers.
    pub fn trial_cpu(
        &self,
        steps: usize,
        limits: CouplingLimits,
        budget: AdvanceBudget,
        cancelled: impl Fn(usize) -> bool + Sync,
    ) -> std::result::Result<MultiscaleTrial, MultiscaleFailure> {
        self.trial_with_backend(steps, limits, budget, &cancelled, &mut CpuBackend)
    }

    /// Explicit hardware Vulkan; no CPU or software fallback. Progress counts
    /// completed, uncommitted joint steps. Cancellation may wait for an already
    /// submitted channel trial to finish.
    #[cfg(feature = "pressure-channel-gpu")]
    pub fn trial_vulkan(
        &self,
        gpu: &hemo_solver_3d::pressure_channel::gpu::PressureChannelGpu,
        steps: usize,
        limits: CouplingLimits,
        budget: AdvanceBudget,
        cancelled: impl Fn(usize) -> bool + Sync,
    ) -> std::result::Result<(MultiscaleTrial, super::CouplingGpuTiming), MultiscaleFailure> {
        let mut backend = super::gpu::VulkanBackend::new(gpu);
        let trial = self.trial_with_backend(steps, limits, budget, &cancelled, &mut backend)?;
        Ok((trial, backend.into_timing()))
    }

    fn trial_with_backend(
        &self,
        steps: usize,
        limits: CouplingLimits,
        budget: AdvanceBudget,
        cancelled: &(impl Fn(usize) -> bool + Sync),
        backend: &mut impl ChannelBackend,
    ) -> std::result::Result<MultiscaleTrial, MultiscaleFailure> {
        let failure = |cause, completed_steps, last_completed_diagnostic, channel_failure| {
            MultiscaleFailure {
                cause,
                completed_steps,
                last_completed_diagnostic,
                channel_failure,
            }
        };
        if !self.channel.committed {
            return Err(failure(
                Error::InvalidInput("multiscale staged state"),
                0,
                None,
                None,
            ));
        }
        limits.validate().map_err(|e| failure(e, 0, None, None))?;
        let cells = self
            .channel
            .channel
            .config()
            .cells()
            .map_err(|e| failure(e, 0, None, None))?;
        if steps == 0
            || steps > MAX_COUPLED_STEPS
            || cells
                .checked_mul(steps)
                .and_then(|x| x.checked_mul(2))
                .is_none_or(|x| x > MAX_UPDATES)
            || budget.maximum_steps == 0
            || budget.maximum_attempts == 0
        {
            return Err(failure(
                Error::ResourceLimit("multiscale work"),
                0,
                None,
                None,
            ));
        }
        if limits
            .maximum_relative_collision_source
            .is_some_and(|m| self.channel.collision_source.relative_absolute_source() > m)
        {
            return Err(failure(
                Error::Numerical("pressure reservoir collision source budget"),
                0,
                None,
                None,
            ));
        }
        // Both configured circulation limits and the caller's tighter limits
        // apply across the entire multi-step transaction, not per lattice step.
        let budget = AdvanceBudget {
            maximum_steps: budget
                .maximum_steps
                .min(self.circulation.options.maximum_steps),
            maximum_attempts: budget
                .maximum_attempts
                .min(self.circulation.options.maximum_attempts),
        };
        let mut working = self.clone();
        let mut records: Vec<MultiscaleStep> = Vec::with_capacity(steps);
        let mut used_steps = 0usize;
        let mut used_attempts = 0usize;
        for k in 0..steps {
            let last = || records.last().cloned().map(Box::new);
            if cancelled(k) {
                return Err(failure(Error::Cancelled, k, last(), None));
            }
            let remaining = AdvanceBudget {
                maximum_steps: budget.maximum_steps.saturating_sub(used_steps),
                maximum_attempts: budget.maximum_attempts.saturating_sub(used_attempts),
            };
            if remaining.maximum_steps == 0 || remaining.maximum_attempts == 0 {
                return Err(failure(
                    Error::ResourceLimit("multiscale network work"),
                    k,
                    last(),
                    None,
                ));
            }
            let (next, record) = working
                .one_step(limits, remaining, &|| cancelled(k), backend)
                .map_err(|e| failure(e.cause, k, last(), e.channel_failure))?;
            used_steps = used_steps
                .checked_add(record.network.steps)
                .ok_or_else(|| {
                    failure(
                        Error::ResourceLimit("multiscale network steps"),
                        k,
                        last(),
                        None,
                    )
                })?;
            used_attempts = used_attempts
                .checked_add(record.network.attempts)
                .ok_or_else(|| {
                    failure(
                        Error::ResourceLimit("multiscale network attempts"),
                        k,
                        last(),
                        None,
                    )
                })?;
            if limits
                .maximum_relative_collision_source
                .is_some_and(|m| next.channel.collision_source.relative_absolute_source() > m)
            {
                return Err(failure(
                    Error::Numerical("pressure reservoir collision source budget"),
                    k,
                    last(),
                    None,
                ));
            }
            working = next;
            records.push(record);
        }
        if cancelled(steps) {
            return Err(failure(
                Error::Cancelled,
                steps,
                records.last().cloned().map(Box::new),
                None,
            ));
        }
        Ok(MultiscaleTrial {
            state: working,
            steps: records,
        })
    }
    fn one_step(
        &self,
        limits: CouplingLimits,
        budget: AdvanceBudget,
        cancelled: &(impl Fn() -> bool + Sync),
        backend: &mut impl ChannelBackend,
    ) -> std::result::Result<(Self, MultiscaleStep), StepFailure> {
        let current = self.channel.pressures_pa()?;
        let probe = backend.trial(
            &self.channel.channel,
            channel_target(&self.channel.channel, current)?,
            cancelled,
        )?;
        let probe_exchange = probe.diagnostics().exchanges[0];
        probe.validate(limits.channel)?;
        let cfg = self.channel.channel.config();
        let dt = cfg.timestep_s;
        let density = cfg.density_kg_m3;
        let time = (self.channel.channel.steps() + 1) as f64 * dt;
        let span = time - self.circulation.time_seconds();
        if !time.is_finite()
            || !span.is_finite()
            || span <= 0.
            || !same_time(self.channel.time_s(), self.circulation.time_seconds())
        {
            return Err(Error::Numerical("multiscale time cannot advance").into());
        }
        // Use the actual network span to preserve the probe's exact total
        // volume transfer despite accumulated representational clock rounding.
        let source = [
            probe_exchange.inlet_outward_mass_kg / density / span,
            probe_exchange.outlet_outward_mass_kg / density / span,
        ];
        if source.iter().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("multiscale source overflow").into());
        }
        let mut circulation = self.circulation.clone();
        let initial_volume = circulation.total_volume().value;
        let mut dynamic = SourcedCircuit {
            circuit: circulation.circuit.clone(),
            indices: self.compartments,
            source_m3_s: source,
        };
        let network = circulation.network.advance_coupled_bounded(
            Time::new::<second>(span),
            &mut dynamic,
            || {
                if cancelled() {
                    Err(Error::Cancelled)
                } else {
                    Ok(())
                }
            },
            budget,
        )?;
        circulation.circuit = dynamic.circuit;
        if !same_time(circulation.time_seconds(), time) {
            return Err(Error::Numerical("multiscale final time mismatch").into());
        }
        let final_volume = circulation.total_volume().value;
        let volume_residual = (final_volume - initial_volume)
            - (probe_exchange.inlet_outward_mass_kg + probe_exchange.outlet_outward_mass_kg)
                / density;
        let target = [self.compartments[0], self.compartments[1]].map(|i| {
            circulation.circuit.model.compartments()[i]
                .pressure_pa(time, circulation.circuit.volumes[i])
        });
        let trial = backend.correct(
            &self.channel.channel,
            probe,
            channel_target(&self.channel.channel, target)?,
            cancelled,
        )?;
        let d = trial.diagnostics().clone();
        let exchange = d.exchanges[0];
        let transfer_error = (exchange.inlet_outward_mass_kg
            - probe_exchange.inlet_outward_mass_kg)
            .abs()
            .max((exchange.outlet_outward_mass_kg - probe_exchange.outlet_outward_mass_kg).abs());
        if !transfer_error.is_finite() || transfer_error > limits.probe_mass_tolerance_kg {
            return Err(Error::Numerical("multiscale probe transfer mismatch").into());
        }
        let mismatch = boundary_residual(trial.state(), target)?;
        if !mismatch.is_finite() || mismatch > limits.pressure_tolerance_pa {
            return Err(Error::Numerical("multiscale pressure roundtrip").into());
        }
        let global = (d.final_interior_mass_kg - d.initial_interior_mass_kg)
            + density * (final_volume - initial_volume)
            - exchange.collision_mass_change_kg;
        let total = d.initial_interior_mass_kg + density * initial_volume;
        if !global.is_finite()
            || !volume_residual.is_finite()
            || !total.is_finite()
            || total <= 0.
            || global.abs() / total > limits.global_relative_mass_tolerance
        {
            return Err(Error::Numerical("multiscale closed-system mass").into());
        }
        let work = (target[0] * exchange.inlet_outward_mass_kg
            + target[1] * exchange.outlet_outward_mass_kg)
            / density;
        if !work.is_finite() {
            return Err(Error::Numerical("multiscale diagnostic work").into());
        }
        let channel = trial.commit(limits.channel)?;
        let collision_source = self
            .channel
            .collision_source
            .advanced(exchange.collision_mass_change_kg)?;
        let volumes = self
            .compartments
            .map(|i| Volume::new::<cubic_meter>(circulation.circuit.volumes[i]));
        let staged = CoupledState {
            channel,
            reservoirs: self.channel.reservoirs,
            volumes,
            collision_source,
            committed: false,
        };
        let record = CoupledStep {
            end_time_s: time,
            reservoir_pressure_pa: target,
            reservoir_volume_m3: volumes.map(|v| v.value),
            exchange,
            channel_initial_mass_kg: d.initial_interior_mass_kg,
            channel_final_mass_kg: d.final_interior_mass_kg,
            channel_mass_residual_kg: d.mass_balance_residual_kg,
            channel_maximum_mach: d.maximum_mach,
            pressure_roundtrip_max_pa: mismatch,
            probe_transfer_max_difference_kg: transfer_error,
            global_mass_residual_kg: global,
            pressure_transfer_work_j: work,
        };
        let port_states = circulation.port_states()?;
        let final_vessel_volume_m3 = circulation.network.vessel_volume().value;
        let final_circuit_volume_m3 = circulation.circuit.volumes.iter().sum();
        Ok((
            Self {
                channel: staged,
                circulation,
                compartments: self.compartments,
            },
            MultiscaleStep {
                channel: record,
                network,
                circulation_source_residual_m3: volume_residual,
                initial_circulation_volume_m3: initial_volume,
                final_circulation_volume_m3: final_volume,
                port_states,
                final_vessel_volume_m3,
                final_circuit_volume_m3,
            },
        ))
    }
}
fn same_time(a: f64, b: f64) -> bool {
    a.is_finite() && b.is_finite() && (a - b).abs() <= 1e-14_f64.max(a.abs().max(b.abs()) * 1e-12)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[allow(dead_code)]
    mod fixture {
        use crate as hemo_coupling;
        include!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/examples/support/pressure_channel_circulation.rs"
        ));
    }
    struct FailingBackend {
        calls: usize,
    }
    struct RejectedProbeBackend {
        trials: usize,
        corrections: usize,
    }
    impl ChannelBackend for RejectedProbeBackend {
        fn trial(
            &mut self,
            channel: &PressureChannelState,
            sample: super::super::PressureSample,
            cancelled: &(impl Fn() -> bool + Sync),
        ) -> std::result::Result<super::super::PressureChannelTrial, ChannelFailure> {
            self.trials += 1;
            CpuBackend.trial(channel, sample, cancelled)
        }
        fn correct(
            &mut self,
            channel: &PressureChannelState,
            probe: super::super::PressureChannelTrial,
            sample: super::super::PressureSample,
            cancelled: &(impl Fn() -> bool + Sync),
        ) -> std::result::Result<super::super::PressureChannelTrial, ChannelFailure> {
            self.corrections += 1;
            drop(probe);
            CpuBackend.trial(channel, sample, cancelled)
        }
    }
    #[test]
    fn unacceptable_probe_is_rejected_before_any_correction() {
        let state = fixture::build(12, 123, 140., 0.0005, false, 1060., None);
        let before = state.to_checkpoint_bytes().unwrap();
        let mut backend = RejectedProbeBackend {
            trials: 0,
            corrections: 0,
        };
        let mut strict_limits = fixture::limits();
        strict_limits.channel.maximum_mach = 0.;
        let failure = state
            .trial_with_backend(
                1,
                strict_limits,
                fixture::budget(),
                &|_| false,
                &mut backend,
            )
            .unwrap_err();
        assert!(matches!(failure.cause, Error::Numerical(_)));
        assert_eq!(failure.completed_steps, 0);
        assert_eq!((backend.trials, backend.corrections), (1, 0));
        assert_eq!(state.to_checkpoint_bytes().unwrap(), before);
    }
    impl ChannelBackend for FailingBackend {
        fn trial(
            &mut self,
            channel: &PressureChannelState,
            sample: super::super::PressureSample,
            cancelled: &(impl Fn() -> bool + Sync),
        ) -> std::result::Result<super::super::PressureChannelTrial, ChannelFailure> {
            self.calls += 1;
            if self.calls > 2 {
                return Err(ChannelFailure {
                    cause: Error::Numerical("simulated multiscale backend failure"),
                    completed_steps: 0,
                    failing_cell: Some(7),
                    gpu_status: Some(8),
                });
            }
            CpuBackend.trial(channel, sample, cancelled)
        }
    }
    #[test]
    fn backend_failure_preserves_details_and_joint_state() {
        let state = fixture::build(12, 123, 140., 0.0005, false, 1060., None);
        let before = state.to_checkpoint_bytes().unwrap();
        let error = state
            .trial_with_backend(
                3,
                fixture::limits(),
                fixture::budget(),
                &|_| false,
                &mut FailingBackend { calls: 0 },
            )
            .unwrap_err();
        assert_eq!(error.completed_steps, 1);
        assert!(error.last_completed_diagnostic.is_some());
        let detail = error.channel_failure.unwrap();
        assert_eq!(detail.failing_cell, Some(7));
        assert_eq!(detail.gpu_status, Some(8));
        assert_eq!(state.to_checkpoint_bytes().unwrap(), before);
    }

    #[test]
    fn configured_circulation_work_limit_applies_to_full_transaction() {
        let mut state = fixture::build(12, 123, 140., 0.0005, false, 1060., None);
        state.circulation.options.maximum_steps = 1;
        state.circulation.options.maximum_attempts = 2;
        let before = format!("{state:?}");
        let failed = state
            .trial_cpu(4, fixture::limits(), fixture::budget(), |_| false)
            .unwrap_err();
        assert!(matches!(failed.cause, Error::ResourceLimit(_)));
        assert_eq!(format!("{state:?}"), before);
    }

    #[test]
    fn zero_source_replays_existing_circulation_and_source_ledger() {
        let (_, baseline) = fixture::parts(12, 123, 140., 0.0005, false, 1060., None);
        let mut existing = baseline.clone();
        existing.advance(Time::new::<second>(0.01)).unwrap();
        let mut network = baseline.network.clone();
        let mut dynamics = SourcedCircuit {
            circuit: baseline.circuit.clone(),
            indices: [0, 1],
            source_m3_s: [0., 0.],
        };
        network
            .advance_coupled_bounded(
                Time::new::<second>(0.01),
                &mut dynamics,
                || Ok(()),
                fixture::budget(),
            )
            .unwrap();
        assert_eq!(format!("{network:?}"), format!("{:?}", existing.network));
        assert_eq!(
            format!("{:?}", dynamics.circuit),
            format!("{:?}", existing.circuit)
        );
        let mut network = baseline.network.clone();
        let mut dynamics = SourcedCircuit {
            circuit: baseline.circuit.clone(),
            indices: [0, 1],
            source_m3_s: [-1e-7, 2e-7],
        };
        let initial = network.vessel_volume().value + dynamics.state().iter().sum::<f64>();
        network
            .advance_coupled_bounded(
                Time::new::<second>(0.01),
                &mut dynamics,
                || Ok(()),
                fixture::budget(),
            )
            .unwrap();
        let final_volume = network.vessel_volume().value + dynamics.state().iter().sum::<f64>();
        assert!((final_volume - initial - 1e-9).abs() < 1e-16);
    }
}
