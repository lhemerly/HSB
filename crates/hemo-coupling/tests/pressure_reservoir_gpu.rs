#![cfg(feature = "pressure-channel-gpu")]
use hemo_core::{
    Error, Pressure, Volume,
    boundary::Compliance,
    uom::si::{pressure::pascal, volume::cubic_meter},
};
use hemo_coupling::pressure_reservoir::{CoupledState, CouplingLimits};
use hemo_solver_0d::circuit::{Compartment, PressureLaw};
use hemo_solver_3d::{
    Config,
    pressure_channel::{
        ChannelAcceptance, CollisionMode, PressureChannelState, gpu::PressureChannelGpu,
    },
};
fn state() -> CoupledState {
    let n = 8;
    let c = Config {
        dimensions: [n, n, n],
        spacing_m: 0.004 / n as f64,
        timestep_s: 0.2 / 91.,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: true,
    };
    let scale = c.density_kg_m3 * (c.spacing_m / c.timestep_s).powi(2) / 3.;
    let pin = 50. * (n - 1) as f64 * c.spacing_m;
    let rho: Vec<_> = (0..n * n * n)
        .map(|i| 1. + pin * (1. - 2. * (i % n) as f64 / (n - 1) as f64) / scale)
        .collect();
    let ch = PressureChannelState::initialize(c, &rho, &vec![[0.; 3]; n * n * n])
        .unwrap()
        .with_collision_mode(CollisionMode::RestMassCorrection);
    let res = Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(1e-4),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(5e-7).unwrap(),
            reference_pressure: Pressure::new::<pascal>(0.),
        },
    };
    CoupledState::new(
        ch,
        [res, res],
        [
            Volume::new::<cubic_meter>(1e-4 + 5e-7 * pin),
            Volume::new::<cubic_meter>(1e-4 - 5e-7 * pin),
        ],
        1e-5,
    )
    .unwrap()
}
fn limits() -> CouplingLimits {
    CouplingLimits {
        pressure_tolerance_pa: 1e-5,
        probe_mass_tolerance_kg: 1e-13,
        global_relative_mass_tolerance: 1e-9,
        maximum_relative_collision_source: Some(1e-8),
        channel: ChannelAcceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_balance_residual: 1e-8,
        },
    }
}
#[test]
#[ignore = "requires hardware Vulkan"]
fn gpu_coupling_preserves_transaction_budget_and_checkpoint() {
    let gpu = PressureChannelGpu::new_vulkan().unwrap();
    assert_eq!(gpu.identity().backend, "Vulkan");
    let initial = state();
    let before = initial.to_checkpoint_bytes().unwrap();
    let cpu = initial.trial_cpu(4, limits(), || false).unwrap();
    let (trial, timing) = initial.trial_vulkan(&gpu, 4, limits(), || false).unwrap();
    assert_eq!(timing.channel_trials, 4);
    assert_eq!(timing.boundary_retargets, 4);
    for (a, b) in cpu.steps.iter().zip(&trial.steps) {
        for k in 0..2 {
            assert!((a.reservoir_pressure_pa[k] - b.reservoir_pressure_pa[k]).abs() < 1e-4);
        }
        assert!(b.pressure_roundtrip_max_pa <= 1e-5);
        assert!(b.global_mass_residual_kg.abs() < 1e-9);
    }
    assert!(matches!(
        trial.state().to_checkpoint_bytes(),
        Err(Error::InvalidInput(_))
    ));
    let whole = trial.commit();
    let first = initial
        .trial_vulkan(&gpu, 2, limits(), || false)
        .unwrap()
        .0
        .commit();
    let split = first
        .trial_vulkan(&gpu, 2, limits(), || false)
        .unwrap()
        .0
        .commit();
    assert_eq!(
        whole.channel().shifted_populations(),
        split.channel().shifted_populations()
    );
    assert_eq!(whole.volumes(), split.volumes());
    assert_eq!(
        whole.collision_source_ledger(),
        split.collision_source_ledger()
    );
    let checkpoint = whole.to_checkpoint_bytes().unwrap();
    let restored = CoupledState::from_checkpoint_bytes(&checkpoint, 1e-5).unwrap();
    assert_eq!(restored.to_checkpoint_bytes().unwrap(), checkpoint);
    let cancelled = initial
        .trial_vulkan_with_progress(&gpu, 4, limits(), |n| n >= 2)
        .unwrap_err();
    assert_eq!(cancelled.cause, Error::Cancelled);
    assert_eq!(cancelled.completed_steps, 2);
    assert!(cancelled.last_completed_diagnostic.is_some());
    assert!(
        matches!(initial.trial_vulkan(&gpu,1,limits(),||true),Err(e) if e.cause==Error::Cancelled && e.completed_steps==0)
    );
    let mut zero = limits();
    zero.maximum_relative_collision_source = Some(0.);
    assert!(
        matches!(initial.trial_vulkan(&gpu,4,zero,||false),Err(e) if matches!(e.cause,Error::Numerical(_)))
    );
    let mut bad = limits();
    bad.pressure_tolerance_pa = f64::NAN;
    assert!(
        matches!(initial.trial_vulkan(&gpu,1,bad,||false),Err(e) if matches!(e.cause,Error::InvalidInput(_)))
    );
    let mut tight = limits();
    tight.channel.maximum_mach = 0.;
    assert!(
        matches!(initial.trial_vulkan(&gpu,1,tight,||false),Err(e) if matches!(e.cause,Error::Numerical(_)))
    );
    assert_eq!(initial.to_checkpoint_bytes().unwrap(), before);
}
