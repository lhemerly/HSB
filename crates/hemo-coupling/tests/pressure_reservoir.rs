#![cfg(feature = "pressure-channel")]
use hemo_core::{
    Error, Pressure, Volume,
    boundary::Compliance,
    uom::si::{pressure::pascal, volume::cubic_meter},
};
use hemo_coupling::pressure_reservoir::{CoupledState, CouplingLimits};
use hemo_solver_0d::circuit::{Compartment, PressureLaw};
use hemo_solver_3d::{
    Config,
    pressure_channel::{ChannelAcceptance, PressureChannelState},
};

fn reservoir() -> Compartment {
    Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(1e-4),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(5e-7).unwrap(),
            reference_pressure: Pressure::new::<pascal>(0.),
        },
    }
}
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
    let channel = PressureChannelState::initialize(c, &rho, &vec![[0.; 3]; n * n * n]).unwrap();
    let vols = [
        Volume::new::<cubic_meter>(1e-4 + 5e-7 * pin),
        Volume::new::<cubic_meter>(1e-4 - 5e-7 * pin),
    ];
    CoupledState::new(channel, [reservoir(), reservoir()], vols, 1e-5).unwrap()
}
fn limits() -> CouplingLimits {
    CouplingLimits {
        pressure_tolerance_pa: 1e-5,
        probe_mass_tolerance_kg: 1e-13,
        global_relative_mass_tolerance: 1e-9,
        channel: ChannelAcceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_balance_residual: 1e-8,
        },
    }
}

#[test]
fn trial_is_atomic_and_split_reproduces_state() {
    let original = state();
    let before = original.channel().shifted_populations().to_vec();
    let vols = original.volumes();
    let trial = original.trial_cpu(4, limits(), || false).unwrap();
    assert_eq!(trial.steps.len(), 4);
    for step in &trial.steps {
        assert!(step.pressure_roundtrip_max_pa <= 1e-5);
        assert!(step.probe_transfer_max_difference_kg <= 1e-13);
        assert!(step.global_mass_residual_kg.abs() < 1e-10);
    }
    assert_eq!(original.channel().shifted_populations(), before);
    assert_eq!(original.volumes(), vols);
    assert_eq!(original.time_s(), 0.);
    let whole = trial.commit();
    let first = original.trial_cpu(2, limits(), || false).unwrap().commit();
    let split = first.trial_cpu(2, limits(), || false).unwrap().commit();
    assert_eq!(
        whole.channel().shifted_populations(),
        split.channel().shifted_populations()
    );
    assert_eq!(whole.volumes(), split.volumes());
    assert_eq!(whole.time_s(), split.time_s());
    assert_eq!(whole.channel().steps(), 4);
    assert!(whole.pressures_pa().unwrap()[0] > whole.pressures_pa().unwrap()[1]);
}

#[test]
fn mismatches_rejection_cancellation_and_bounds_leave_state_unchanged() {
    let original = state();
    let before = original.channel().shifted_populations().to_vec();
    let volumes = original.volumes();
    let shifted = original.channel().clone();
    let bad = [Volume::new::<cubic_meter>(0.), volumes[1]];
    assert!(CoupledState::new(shifted.clone(), [reservoir(), reservoir()], bad, 1e-5).is_err());
    assert!(
        CoupledState::new(
            shifted,
            [reservoir(), reservoir()],
            [volumes[1], volumes[0]],
            1e-5
        )
        .is_err()
    );
    assert!(
        matches!(original.trial_cpu(0,limits(),||false),Err(f) if matches!(f.cause,Error::ResourceLimit(_)))
    );
    assert!(
        matches!(original.trial_cpu(2049,limits(),||false),Err(f) if matches!(f.cause,Error::ResourceLimit(_)))
    );
    assert!(
        matches!(original.trial_cpu(2,limits(),||true),Err(f) if f.cause==Error::Cancelled && f.completed_steps==0)
    );
    let mut bad_limits = limits();
    bad_limits.channel.maximum_mach = 0.;
    assert!(
        matches!(original.trial_cpu(2,bad_limits,||false),Err(f) if matches!(f.cause,Error::Numerical(_)))
    );
    let mut strict = limits();
    strict.pressure_tolerance_pa = 1e-20;
    assert!(
        matches!(original.trial_cpu(1,strict,||false),Err(f) if matches!(f.cause,Error::Numerical(_)))
    );
    let mut invalid = limits();
    invalid.probe_mass_tolerance_kg = f64::NAN;
    assert!(
        matches!(original.trial_cpu(1,invalid,||false),Err(f) if matches!(f.cause,Error::InvalidInput(_)))
    );
    assert_eq!(original.channel().shifted_populations(), before);
    assert_eq!(original.volumes(), volumes);
    assert_eq!(original.time_s(), 0.);
}
