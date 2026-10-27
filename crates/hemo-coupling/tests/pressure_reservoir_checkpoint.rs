#![cfg(feature = "pressure-channel")]
use hemo_core::{
    Error, Pressure, Volume,
    boundary::Compliance,
    uom::si::{pressure::pascal, volume::cubic_meter},
};
use hemo_coupling::pressure_reservoir::{
    CoupledState, CouplingLimits, checkpoint::MAX_CHECKPOINT_BYTES,
};
use hemo_solver_0d::circuit::{Compartment, PressureLaw};
use hemo_solver_3d::{
    Config, Q,
    pressure_channel::{ChannelAcceptance, CollisionMode, PressureChannelState},
};
use sha2::{Digest, Sha256};

fn fixture(mode: CollisionMode) -> CoupledState {
    let cfg = Config {
        dimensions: [8, 6, 5],
        spacing_m: 0.0005,
        timestep_s: 0.2 / 91.,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: true,
    };
    let cells = cfg.cells().unwrap();
    let scale = cfg.density_kg_m3 * (cfg.spacing_m / cfg.timestep_s).powi(2) / 3.;
    let ratios: Vec<_> = (0..cells)
        .map(|i| 1. + (0.1 - 0.16 * (i % 8) as f64 / 7.) / scale)
        .collect();
    let channel = PressureChannelState::initialize(cfg, &ratios, &vec![[0.; 3]; cells])
        .unwrap()
        .with_collision_mode(mode);
    let cs = [3.5e-7, 7.5e-7];
    let refs = [0.02, -0.01];
    let ps = [0.1, -0.06];
    let reservoirs = std::array::from_fn(|i| Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(1e-4),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(cs[i]).unwrap(),
            reference_pressure: Pressure::new::<pascal>(refs[i]),
        },
    });
    let volumes =
        std::array::from_fn(|i| Volume::new::<cubic_meter>(1e-4 + cs[i] * (ps[i] - refs[i])));
    CoupledState::new(channel, reservoirs, volumes, 1e-5).unwrap()
}
fn limits() -> CouplingLimits {
    CouplingLimits {
        pressure_tolerance_pa: 1e-5,
        probe_mass_tolerance_kg: 1e-13,
        global_relative_mass_tolerance: 1e-9,
        maximum_relative_collision_source: Some(0.01),
        channel: ChannelAcceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_balance_residual: 1e-8,
        },
    }
}
fn rehash(bytes: &mut [u8]) {
    let n = bytes.len() - 32;
    let d = Sha256::digest(&bytes[..n]);
    bytes[n..].copy_from_slice(&d);
}
fn altered(bytes: &[u8], offset: usize, value: &[u8]) -> Vec<u8> {
    let mut x = bytes.to_vec();
    x[offset..offset + value.len()].copy_from_slice(value);
    rehash(&mut x);
    x
}

#[test]
fn checkpoint_roundtrip_restart_and_budget_are_exact() {
    for mode in [CollisionMode::Legacy, CollisionMode::RestMassCorrection] {
        let state = fixture(mode);
        let original = state.to_checkpoint_bytes().unwrap();
        let trial = state.trial_cpu(3, limits(), || false).unwrap();
        let mid = trial.commit();
        let bytes = mid.to_checkpoint_bytes().unwrap();
        assert_eq!(bytes.len(), 168 + 8 * 6 * 5 * Q * 4 + 32);
        assert_eq!(bytes, mid.to_checkpoint_bytes().unwrap());
        let restored = CoupledState::from_checkpoint_bytes(&bytes, 1e-5).unwrap();
        assert_eq!(restored.to_checkpoint_bytes().unwrap(), bytes);
        assert_eq!(restored.channel().collision_mode(), mode);
        assert_eq!(restored.channel().steps(), 3);
        assert_eq!(
            restored.collision_source_ledger(),
            mid.collision_source_ledger()
        );
        assert_eq!(restored.volumes(), mid.volumes());
        assert_eq!(
            restored.channel().shifted_populations(),
            mid.channel().shifted_populations()
        );
        let whole = state.trial_cpu(6, limits(), || false).unwrap();
        let resumed = restored.trial_cpu(3, limits(), || false).unwrap();
        for (a, b) in whole.steps[3..].iter().zip(&resumed.steps) {
            assert_eq!(a.end_time_s, b.end_time_s);
            assert_eq!(a.reservoir_pressure_pa, b.reservoir_pressure_pa);
            assert_eq!(a.reservoir_volume_m3, b.reservoir_volume_m3);
            assert_eq!(
                a.exchange.collision_mass_change_kg,
                b.exchange.collision_mass_change_kg
            );
        }
        let final_whole = whole.commit();
        let final_resumed = resumed.commit();
        assert_eq!(
            final_whole.to_checkpoint_bytes().unwrap(),
            final_resumed.to_checkpoint_bytes().unwrap()
        );
        let mut tight = limits();
        tight.maximum_relative_collision_source = Some(0.);
        assert!(
            matches!(restored.trial_cpu(1,tight,||false),Err(e) if matches!(e.cause,Error::Numerical(_)) && e.completed_steps==0)
        );
        assert!(
            matches!(restored.trial_cpu_with_progress(3,limits(),|n|n>=1),Err(e) if e.cause==Error::Cancelled)
        );
        assert_eq!(restored.to_checkpoint_bytes().unwrap(), bytes);
        assert_eq!(state.to_checkpoint_bytes().unwrap(), original);
    }
}

#[test]
fn staged_candidates_cannot_be_checkpointed_or_advanced() {
    for mode in [CollisionMode::Legacy, CollisionMode::RestMassCorrection] {
        let original = fixture(mode);
        let before = original.to_checkpoint_bytes().unwrap();
        let trial = original.trial_cpu(2, limits(), || false).unwrap();
        assert_eq!(trial.state().channel().steps(), 2);
        assert!(matches!(
            trial.state().to_checkpoint_bytes(),
            Err(Error::InvalidInput(_))
        ));
        let clone = trial.state().clone();
        assert!(matches!(
            clone.to_checkpoint_bytes(),
            Err(Error::InvalidInput(_))
        ));
        assert!(
            matches!(clone.trial_cpu(1, limits(), || false), Err(e) if matches!(e.cause, Error::InvalidInput(_)) && e.completed_steps == 0)
        );
        assert_eq!(original.to_checkpoint_bytes().unwrap(), before);
        let committed = trial.commit();
        assert!(committed.to_checkpoint_bytes().is_ok());
        assert!(committed.trial_cpu(1, limits(), || false).is_ok());
        assert!(
            matches!(original.trial_cpu_with_progress(2, limits(), |n| n >= 1), Err(e) if e.cause == Error::Cancelled)
        );
        assert_eq!(original.to_checkpoint_bytes().unwrap(), before);
    }
}

#[test]
fn rejects_corruption_and_rehashed_invalid_state() {
    let state = fixture(CollisionMode::RestMassCorrection)
        .trial_cpu(2, limits(), || false)
        .unwrap()
        .commit();
    let bytes = state.to_checkpoint_bytes().unwrap();
    for n in [0, 1, 167, 168, bytes.len() - 1] {
        assert!(CoupledState::from_checkpoint_bytes(&bytes[..n], 1e-5).is_err());
    }
    let mut trailing = bytes.clone();
    trailing.push(0);
    assert!(CoupledState::from_checkpoint_bytes(&trailing, 1e-5).is_err());
    let mut corrupt = bytes.clone();
    corrupt[170] ^= 1;
    assert!(matches!(
        CoupledState::from_checkpoint_bytes(&corrupt, 1e-5),
        Err(Error::InvalidInput(_))
    ));
    let mut trailing = bytes.clone();
    let end = trailing.len() - 32;
    trailing.insert(end, 0);
    rehash(&mut trailing);
    assert!(CoupledState::from_checkpoint_bytes(&trailing, 1e-5).is_err());
    for (offset, value) in [
        (0, vec![0u8; 8]),
        (8, 2u32.to_le_bytes().to_vec()),
        (12, 2u32.to_le_bytes().to_vec()),
        (16, 0u32.to_le_bytes().to_vec()),
        (28, 2u32.to_le_bytes().to_vec()),
        (32, u64::MAX.to_le_bytes().to_vec()),
        (40, f64::NAN.to_le_bytes().to_vec()),
        (48, 0f64.to_le_bytes().to_vec()),
        (72, 1f64.to_le_bytes().to_vec()),
        (80, (-1f64).to_le_bytes().to_vec()),
        (88, (-1f64).to_le_bytes().to_vec()),
        (96, 0f64.to_le_bytes().to_vec()),
        (104, f64::NAN.to_le_bytes().to_vec()),
        (144, 0f64.to_le_bytes().to_vec()),
        (152, (-1f64).to_le_bytes().to_vec()),
        (160, u64::MAX.to_le_bytes().to_vec()),
        (168, f32::NAN.to_le_bytes().to_vec()),
    ] {
        let x = altered(&bytes, offset, &value);
        assert!(
            CoupledState::from_checkpoint_bytes(&x, 1e-5).is_err(),
            "offset {offset}"
        );
    }
    let v = altered(&bytes, 80, &1f64.to_le_bytes());
    assert!(CoupledState::from_checkpoint_bytes(&v, 1e-5).is_err());
    for tolerance in [0., -1., f64::NAN, f64::INFINITY] {
        assert!(matches!(
            CoupledState::from_checkpoint_bytes(&bytes, tolerance),
            Err(Error::InvalidInput(_))
        ));
    }
    assert!(matches!(
        CoupledState::from_checkpoint_bytes(&vec![0; MAX_CHECKPOINT_BYTES + 1], 1e-5),
        Err(Error::ResourceLimit(_))
    ));
    // A digest is not authentication: a sender able to rewrite it can reset a valid ledger.
    let rewritten = altered(&bytes, 152, &0f64.to_le_bytes());
    let forged = CoupledState::from_checkpoint_bytes(&rewritten, 1e-5).unwrap();
    assert_eq!(
        forged
            .collision_source_ledger()
            .accumulated_absolute_collision_kg,
        0.
    );
}
