#![cfg(feature = "gpu")]
use hemo_core::Error;
use hemo_solver_3d::{
    Config,
    pressure_channel::{
        ChannelAcceptance, CollisionMode, PressureChannelState, PressureSample,
        gpu::PressureChannelGpu,
    },
};
use std::sync::{
    Arc, Barrier,
    atomic::{AtomicUsize, Ordering},
};

fn state() -> PressureChannelState {
    let c = Config {
        dimensions: [8, 6, 5],
        spacing_m: 0.0005,
        timestep_s: 0.2 / 91.,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: true,
    };
    let n = c.cells().unwrap();
    let rho: Vec<_> = (0..n)
        .map(|i| 1. + 0.0002 * (i as f64 * 0.13).sin())
        .collect();
    let velocity: Vec<_> = (0..n)
        .map(|i| {
            [
                0.0002 * (i as f64 * 0.2).sin(),
                0.0001 * (i as f64 * 0.11).cos(),
                0.00008 * (i as f64 * 0.07).sin(),
            ]
        })
        .collect();
    PressureChannelState::initialize(c, &rho, &velocity).unwrap()
}
fn schedule(n: usize) -> Vec<PressureSample> {
    (0..n)
        .map(|i| PressureSample {
            inlet_pa: 0.04 * (i as f64 * 0.09).sin(),
            outlet_pa: -0.025 * (i as f64 * 0.07).cos(),
        })
        .collect()
}
fn limits() -> ChannelAcceptance {
    ChannelAcceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_balance_residual: 1e-8,
    }
}

#[test]
#[ignore = "requires hardware Vulkan"]
fn compact_retarget_matches_full_gpu_trial_and_checks_provenance() {
    let gpu = PressureChannelGpu::new_vulkan().unwrap();
    let other = PressureChannelGpu::new_vulkan().unwrap();
    let initial = state();
    let before = initial.shifted_populations().to_vec();
    let samples = schedule(3);
    for mode in [CollisionMode::Legacy, CollisionMode::RestMassCorrection] {
        let state = initial.clone().with_collision_mode(mode);
        let probe = gpu.trial(&state, &samples[..1], || false).unwrap().0;
        probe.validate(limits()).unwrap();
        assert!(!probe.state().is_committed());
        let (corrected, timing) = gpu.retarget(probe, samples[1], || false).unwrap();
        assert!(!corrected.state().is_committed());
        let full = gpu.trial(&state, &samples[1..2], || false).unwrap().0;
        assert_eq!(
            corrected.state().shifted_populations(),
            full.state().shifted_populations()
        );
        assert_eq!(
            format!("{:?}", corrected.diagnostics()),
            format!("{:?}", full.diagnostics())
        );
        assert!(timing.allocated_buffer_bytes < 128 * 1024 * 1024);
        assert_eq!(
            corrected.commit(limits()).unwrap().shifted_populations(),
            full.commit(limits()).unwrap().shifted_populations()
        );
        let fresh = || gpu.trial(&state, &samples[..1], || false).unwrap().0;
        assert!(
            matches!(other.retarget(fresh(), samples[1], || false), Err(e) if matches!(e.cause, Error::InvalidInput(_)))
        );
        assert!(
            matches!(gpu.retarget(fresh(), PressureSample { inlet_pa: f64::NAN, outlet_pa: 0. }, || false), Err(e) if matches!(e.cause, Error::InvalidInput(_)))
        );
        assert!(
            matches!(gpu.retarget(fresh(), samples[1], || true), Err(e) if e.cause == Error::Cancelled)
        );
        assert!(
            matches!(gpu.retarget(state.trial_cpu(&samples[..1], || false).unwrap(), samples[1], || false), Err(e) if matches!(e.cause, Error::InvalidInput(_)))
        );
        assert!(
            matches!(gpu.retarget(gpu.trial(&state, &samples[..2], || false).unwrap().0, samples[1], || false), Err(e) if matches!(e.cause, Error::InvalidInput(_)))
        );
    }
    assert_eq!(initial.shifted_populations(), before);
    assert_eq!(initial.steps(), 0);
}

#[test]
#[ignore = "requires hardware Vulkan"]
fn corrected_collision_parity_split_and_rollback() {
    let state = state().with_collision_mode(CollisionMode::RestMassCorrection);
    let before = state.shifted_populations().to_vec();
    let samples = schedule(70);
    let gpu = PressureChannelGpu::new_vulkan().unwrap();
    let cpu = state.trial_cpu(&samples, || false).unwrap();
    let gpu_probe = gpu.trial(&state, &samples[..1], || false).unwrap().0;
    assert!(
        matches!(gpu_probe.retarget_cpu(samples[1], || false), Err(e) if matches!(e.cause, Error::InvalidInput(_)))
    );
    let (whole, _) = gpu.trial(&state, &samples, || false).unwrap();
    for (c, g) in cpu
        .state()
        .fields()
        .unwrap()
        .iter()
        .zip(whole.state().fields().unwrap())
    {
        assert!((c.pressure_pa - g.pressure_pa).abs() < 0.001);
        for axis in 0..3 {
            assert!((c.velocity_m_s[axis] - g.velocity_m_s[axis]).abs() < 1e-4);
        }
    }
    let whole = whole.commit(limits()).unwrap();
    let first = gpu
        .trial(&state, &samples[..32], || false)
        .unwrap()
        .0
        .commit(limits())
        .unwrap();
    let split = gpu
        .trial(&first, &samples[32..], || false)
        .unwrap()
        .0
        .commit(limits())
        .unwrap();
    assert_eq!(whole.collision_mode(), CollisionMode::RestMassCorrection);
    assert_eq!(whole.shifted_populations(), split.shifted_populations());
    assert!(matches!(gpu.trial(&state, &samples, || true), Err(e) if e.cause == Error::Cancelled));
    let rejected = gpu
        .trial(&state, &samples[..2], || false)
        .unwrap()
        .0
        .commit(ChannelAcceptance {
            maximum_mach: 0.,
            maximum_relative_mass_balance_residual: 1e-8,
        });
    assert!(matches!(rejected, Err(Error::Numerical(_))));
    assert!(
        matches!(gpu.trial(&state, &[PressureSample { inlet_pa:f64::NAN, outlet_pa:0. }], || false), Err(e) if matches!(e.cause, Error::InvalidInput(_)))
    );
    assert_eq!(state.shifted_populations(), before);
    assert_eq!(state.steps(), 0);
}

#[test]
#[ignore = "requires hardware Vulkan"]
fn noncubic_asymmetric_parity_split_cancellation_and_rejection() {
    let gpu = PressureChannelGpu::new_vulkan().unwrap();
    assert_eq!(gpu.identity().backend, "Vulkan");
    let state = state();
    let before = state.shifted_populations().to_vec();
    let schedule = schedule(70);
    let cpu = state.trial_cpu(&schedule, || false).unwrap();
    let (gpu_trial, timing) = gpu.trial(&state, &schedule, || false).unwrap();
    assert!(timing.allocated_buffer_bytes < 128 * 1024 * 1024);
    assert_eq!(timing.chunks, 2);
    let cf = cpu.state().fields().unwrap();
    let gf = gpu_trial.state().fields().unwrap();
    for (a, b) in cf.iter().zip(&gf) {
        assert!((a.pressure_pa - b.pressure_pa).abs() < 0.001);
        for axis in 0..3 {
            assert!((a.velocity_m_s[axis] - b.velocity_m_s[axis]).abs() < 1e-4);
        }
    }
    for selector in 0..3 {
        let total = |data: &hemo_solver_3d::pressure_channel::ChannelDiagnostics| {
            data.exchanges
                .iter()
                .map(|x| match selector {
                    0 => x.inlet_outward_mass_kg,
                    1 => x.outlet_outward_mass_kg,
                    _ => x.collision_mass_change_kg,
                })
                .sum::<f64>()
        };
        assert!((total(cpu.diagnostics()) - total(gpu_trial.diagnostics())).abs() < 1e-11);
    }
    assert!(
        gpu_trial.diagnostics().mass_balance_residual_kg.abs()
            / gpu_trial.diagnostics().initial_interior_mass_kg
            <= 1e-8
    );
    let whole = gpu_trial.commit(limits()).unwrap();
    let (first, _) = gpu.trial(&state, &schedule[..32], || false).unwrap();
    let first = first.commit(limits()).unwrap();
    let (second, _) = gpu.trial(&first, &schedule[32..], || false).unwrap();
    let split = second.commit(limits()).unwrap();
    assert_eq!(whole.shifted_populations(), split.shifted_populations());
    let calls = AtomicUsize::new(0);
    let failure = gpu
        .trial(&state, &schedule, || {
            calls.fetch_add(1, Ordering::SeqCst) >= 2
        })
        .unwrap_err();
    assert_eq!(failure.cause, Error::Cancelled);
    assert_eq!(failure.completed_steps, 64);
    let (trial, _) = gpu.trial(&state, &schedule[..2], || false).unwrap();
    assert!(matches!(
        trial.commit(ChannelAcceptance {
            maximum_mach: 0.,
            maximum_relative_mass_balance_residual: 1e-8
        }),
        Err(Error::Numerical(_))
    ));
    assert!(
        matches!(gpu.trial(&state,&[PressureSample{inlet_pa:f64::NAN,outlet_pa:0.}],||false),Err(f) if matches!(f.cause,Error::InvalidInput(_)))
    );
    assert!(
        matches!(gpu.trial(&state,&[],||false),Err(f) if matches!(f.cause,Error::ResourceLimit(_)))
    );
    let too_many = vec![
        PressureSample {
            inlet_pa: 0.,
            outlet_pa: 0.
        };
        hemo_solver_3d::MAX_STEPS + 1
    ];
    assert!(
        matches!(gpu.trial(&state,&too_many,||false),Err(f) if matches!(f.cause,Error::ResourceLimit(_)))
    );
    if let Ok(high_step) = usize::try_from(1u64 << 53) {
        let frozen =
            PressureChannelState::from_shifted(state.config().clone(), before.clone(), high_step)
                .unwrap();
        assert!(
            matches!(gpu.trial(&frozen,&schedule[..1],||false),Err(f) if matches!(f.cause,Error::Numerical(_)))
        );
    }
    let mut big_config = state.config().clone();
    big_config.dimensions = [50, 50, 50];
    let cells = big_config.cells().unwrap();
    let large =
        PressureChannelState::initialize(big_config, &vec![1.; cells], &vec![[0.; 3]; cells])
            .unwrap();
    let too_much = vec![
        PressureSample {
            inlet_pa: 0.,
            outlet_pa: 0.
        };
        4000
    ];
    assert!(
        matches!(gpu.trial(&large,&too_much,||false),Err(f) if matches!(f.cause,Error::ResourceLimit(_)))
    );
    assert_eq!(state.shifted_populations(), before);
    assert_eq!(state.steps(), 0);
}

#[test]
#[ignore = "requires hardware Vulkan"]
fn simultaneous_use_rejects_without_mutation() {
    let gpu = Arc::new(PressureChannelGpu::new_vulkan().unwrap());
    let state = Arc::new(state());
    let before = state.shifted_populations().to_vec();
    let reached = Arc::new(Barrier::new(2));
    let release = Arc::new(Barrier::new(2));
    let calls = Arc::new(AtomicUsize::new(0));
    let worker = {
        let gpu = Arc::clone(&gpu);
        let state = Arc::clone(&state);
        let reached = Arc::clone(&reached);
        let release = Arc::clone(&release);
        let calls = Arc::clone(&calls);
        std::thread::spawn(move || {
            gpu.trial(&state, &schedule(2), || {
                if calls.fetch_add(1, Ordering::SeqCst) == 1 {
                    reached.wait();
                    release.wait();
                }
                false
            })
        })
    };
    reached.wait();
    let concurrent = gpu.trial(&state, &schedule(1), || false);
    release.wait();
    let finished = worker.join().unwrap();
    assert!(matches!(concurrent,Err(f) if matches!(f.cause,Error::ResourceLimit(_))));
    assert!(finished.is_ok());
    assert_eq!(state.shifted_populations(), before);
}

#[test]
#[ignore = "requires hardware Vulkan"]
fn staged_gpu_channel_cannot_advance_until_accepted() {
    let initial = state();
    let original = initial.shifted_populations().to_vec();
    let gpu = PressureChannelGpu::new_vulkan().unwrap();
    let sample = schedule(1);
    let trial = gpu.trial(&initial, &sample, || false).unwrap().0;
    let staged = trial.state().clone();
    assert!(!staged.is_committed());
    assert!(
        matches!(staged.trial_cpu(&sample, || false), Err(e) if matches!(e.cause, Error::InvalidInput(_)) && e.completed_steps == 0)
    );
    assert!(
        matches!(gpu.trial(&staged, &sample, || false), Err(e) if matches!(e.cause, Error::InvalidInput(_)) && e.completed_steps == 0)
    );
    let accepted = trial.commit(limits()).unwrap();
    assert!(accepted.is_committed());
    assert!(gpu.trial(&accepted, &sample, || false).is_ok());
    assert_eq!(initial.shifted_populations(), original);
}
