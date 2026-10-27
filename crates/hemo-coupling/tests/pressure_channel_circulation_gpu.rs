#![cfg(feature = "pressure-channel-gpu")]
#[allow(dead_code)]
#[path = "../examples/support/pressure_channel_circulation.rs"]
mod fixture;
use hemo_core::Error;
use hemo_coupling::pressure_reservoir::circulation::MultiscaleState;
use hemo_solver_1d::network::AdvanceBudget;
use hemo_solver_3d::pressure_channel::gpu::PressureChannelGpu;
#[test]
#[ignore = "requires hardware Vulkan"]
fn gpu_joint_transaction_restart_limits_and_rollback() {
    let gpu = PressureChannelGpu::new_vulkan().unwrap();
    assert_eq!(gpu.identity().backend, "Vulkan");
    let state = fixture::build(12, 123, 140., 0.0005, false, 1060., None);
    let before = state.to_checkpoint_bytes().unwrap();
    let cpu = state
        .trial_cpu(4, fixture::limits(), fixture::budget(), |_| false)
        .unwrap();
    let (trial, timing) = state
        .trial_vulkan(&gpu, 4, fixture::limits(), fixture::budget(), |_| false)
        .unwrap();
    assert_eq!(timing.channel_trials, 4);
    assert_eq!(timing.boundary_retargets, 4);
    for (a, b) in cpu.steps.iter().zip(&trial.steps) {
        for i in 0..2 {
            assert!(
                (a.channel.reservoir_pressure_pa[i] - b.channel.reservoir_pressure_pa[i]).abs()
                    < 1e-4
            );
        }
        assert!(b.channel.pressure_roundtrip_max_pa <= 1e-5);
        assert!(b.channel.global_mass_residual_kg.abs() < 1e-9);
    }
    assert!(trial.state().to_checkpoint_bytes().is_err());
    let whole = trial.commit();
    let first = state
        .trial_vulkan(&gpu, 2, fixture::limits(), fixture::budget(), |_| false)
        .unwrap()
        .0
        .commit();
    let checkpoint = first.to_checkpoint_bytes().unwrap();
    let restored = MultiscaleState::from_checkpoint_bytes(&checkpoint, &state, 1e-5).unwrap();
    let split = restored
        .trial_vulkan(&gpu, 2, fixture::limits(), fixture::budget(), |_| false)
        .unwrap()
        .0
        .commit();
    assert_eq!(
        whole.to_checkpoint_bytes().unwrap(),
        split.to_checkpoint_bytes().unwrap()
    );
    let cancel = state
        .trial_vulkan(&gpu, 4, fixture::limits(), fixture::budget(), |n| n >= 2)
        .unwrap_err();
    assert_eq!(cancel.cause, Error::Cancelled);
    assert_eq!(cancel.completed_steps, 2);
    assert!(cancel.last_completed_diagnostic.is_some());
    let budget = AdvanceBudget {
        maximum_steps: 1,
        maximum_attempts: 2,
    };
    assert!(
        matches!(state.trial_vulkan(&gpu,4,fixture::limits(),budget,|_|false),Err(e) if matches!(e.cause,Error::ResourceLimit(_)))
    );
    let mut zero = fixture::limits();
    zero.maximum_relative_collision_source = Some(0.);
    assert!(
        matches!(state.trial_vulkan(&gpu,4,zero,fixture::budget(),|_|false),Err(e) if matches!(e.cause,Error::Numerical(_)))
    );
    let mut invalid = fixture::limits();
    invalid.pressure_tolerance_pa = f64::NAN;
    assert!(
        matches!(state.trial_vulkan(&gpu,1,invalid,fixture::budget(),|_|false),Err(e) if matches!(e.cause,Error::InvalidInput(_)))
    );
    let mut tight = fixture::limits();
    tight.channel.maximum_mach = 0.;
    assert!(
        matches!(state.trial_vulkan(&gpu,1,tight,fixture::budget(),|_|false),Err(e) if matches!(e.cause,Error::Numerical(_)))
    );
    assert_eq!(state.to_checkpoint_bytes().unwrap(), before);
}
