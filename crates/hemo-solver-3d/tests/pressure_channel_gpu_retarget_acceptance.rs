#![cfg(feature = "gpu")]
use hemo_core::Error;
use hemo_solver_3d::{
    Config,
    pressure_channel::{
        ChannelAcceptance, PressureChannelState, PressureSample, gpu::PressureChannelGpu,
    },
};
use std::sync::atomic::{AtomicUsize, Ordering};

fn state() -> PressureChannelState {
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
    let rho: Vec<_> = (0..n)
        .map(|i| 1. + 0.0001 * (i as f64 * 0.11).sin())
        .collect();
    let velocity: Vec<_> = (0..n)
        .map(|i| [0.0002 * (i as f64 * 0.1).sin(), 0.0001, -0.00008])
        .collect();
    PressureChannelState::initialize(cfg, &rho, &velocity).unwrap()
}
fn sample() -> PressureSample {
    PressureSample {
        inlet_pa: 0.04,
        outlet_pa: -0.03,
    }
}
fn limits() -> ChannelAcceptance {
    ChannelAcceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_balance_residual: 1e-8,
    }
}

#[test]
#[ignore = "requires hardware Vulkan"]
fn corrected_boundary_still_obeys_mach_acceptance() {
    let gpu = PressureChannelGpu::new_vulkan().unwrap();
    let state = state();
    let before = state.shifted_populations().to_vec();
    let probe = gpu.trial(&state, &[sample()], || false).unwrap().0;
    probe.validate(limits()).unwrap();
    let corrected = gpu.retarget(probe, sample(), || false).unwrap().0;
    let rejection = corrected.commit(ChannelAcceptance {
        maximum_mach: 0.,
        ..limits()
    });
    assert!(matches!(rejection, Err(Error::Numerical(_))));
    assert_eq!(state.shifted_populations(), before);
    assert_eq!(state.steps(), 0);
}

#[test]
#[ignore = "requires hardware Vulkan"]
fn cancellation_after_gpu_submission_preserves_state_and_device_reuse() {
    let gpu = PressureChannelGpu::new_vulkan().unwrap();
    let state = state();
    let before = state.shifted_populations().to_vec();
    let probe = gpu.trial(&state, &[sample()], || false).unwrap().0;
    let calls = AtomicUsize::new(0);
    // One initial poll, ten input-plane polls, and one pre-submission poll.
    // The thirteenth poll occurs while decoding the completed GPU result.
    let failed = gpu
        .retarget(probe, sample(), || {
            calls.fetch_add(1, Ordering::SeqCst) >= 12
        })
        .unwrap_err();
    assert_eq!(failed.cause, Error::Cancelled);
    assert!(calls.load(Ordering::SeqCst) >= 13);
    assert_eq!(state.shifted_populations(), before);
    assert_eq!(state.steps(), 0);
    let probe = gpu.trial(&state, &[sample()], || false).unwrap().0;
    gpu.retarget(probe, sample(), || false)
        .unwrap()
        .0
        .commit(limits())
        .unwrap();
}
