//! Explicit hardware Vulkan backend for the aligned research coupling.
use super::{
    ChannelBackend, ChannelFailure, CoupledState, CoupledTrial, CouplingFailure, CouplingLimits,
    PressureChannelState, PressureChannelTrial, PressureSample,
};
use hemo_solver_3d::pressure_channel::gpu::PressureChannelGpu;

/// Aggregate timings for successful channel trials; device time is unavailable
/// if the device does not support timestamps. Wall time also includes host work.
#[derive(Clone, Debug, Default)]
pub struct CouplingGpuTiming {
    /// Complete streaming/collision/boundary trials.
    pub channel_trials: usize,
    /// Compact boundary-only operations after accepted probes.
    pub boundary_retargets: usize,
    pub input_setup_seconds: f64,
    pub solve_seconds: f64,
    pub readback_seconds: f64,
    pub device_seconds: Option<f64>,
    pub max_allocated_buffer_bytes: u64,
}
pub(super) struct VulkanBackend<'a> {
    gpu: &'a PressureChannelGpu,
    timing: CouplingGpuTiming,
}
impl<'a> VulkanBackend<'a> {
    pub(super) fn new(gpu: &'a PressureChannelGpu) -> Self {
        Self {
            gpu,
            timing: CouplingGpuTiming {
                device_seconds: Some(0.),
                ..CouplingGpuTiming::default()
            },
        }
    }
    pub(super) fn into_timing(self) -> CouplingGpuTiming {
        self.timing
    }

    fn record(&mut self, timing: hemo_solver_3d::pressure_channel::gpu::Timing) {
        self.timing.input_setup_seconds += timing.input_setup_seconds;
        self.timing.solve_seconds += timing.solve_seconds;
        self.timing.readback_seconds += timing.readback_seconds;
        self.timing.max_allocated_buffer_bytes = self
            .timing
            .max_allocated_buffer_bytes
            .max(timing.allocated_buffer_bytes);
        self.timing.device_seconds = match (self.timing.device_seconds, timing.device_seconds) {
            (Some(a), Some(b)) => Some(a + b),
            _ => None,
        };
    }
}
impl ChannelBackend for VulkanBackend<'_> {
    fn trial(
        &mut self,
        channel: &PressureChannelState,
        sample: PressureSample,
        cancelled: &(impl Fn() -> bool + Sync),
    ) -> std::result::Result<PressureChannelTrial, ChannelFailure> {
        let (trial, timing) = self.gpu.trial(channel, &[sample], cancelled)?;
        self.timing.channel_trials += 1;
        self.record(timing);
        Ok(trial)
    }

    fn correct(
        &mut self,
        _channel: &PressureChannelState,
        probe: PressureChannelTrial,
        sample: PressureSample,
        cancelled: &(impl Fn() -> bool + Sync),
    ) -> std::result::Result<PressureChannelTrial, ChannelFailure> {
        let (trial, timing) = self.gpu.retarget(probe, sample, cancelled)?;
        self.timing.boundary_retargets += 1;
        self.record(timing);
        Ok(trial)
    }
}
impl CoupledState {
    /// Explicit hardware Vulkan; errors never fall back to a CPU trial.
    pub fn trial_vulkan(
        &self,
        gpu: &PressureChannelGpu,
        steps: usize,
        limits: CouplingLimits,
        cancelled: impl Fn() -> bool + Sync,
    ) -> std::result::Result<(CoupledTrial, CouplingGpuTiming), CouplingFailure> {
        self.trial_vulkan_with_progress(gpu, steps, limits, |_| cancelled())
    }
    /// Progress counts whole uncommitted coupled steps. Cancellation may wait
    /// for an already submitted channel step; the committed state is unchanged.
    pub fn trial_vulkan_with_progress(
        &self,
        gpu: &PressureChannelGpu,
        steps: usize,
        limits: CouplingLimits,
        cancelled: impl Fn(usize) -> bool + Sync,
    ) -> std::result::Result<(CoupledTrial, CouplingGpuTiming), CouplingFailure> {
        let mut backend = VulkanBackend::new(gpu);
        let trial = self.trial_with_backend(steps, limits, &cancelled, &mut backend)?;
        Ok((trial, backend.into_timing()))
    }
}
