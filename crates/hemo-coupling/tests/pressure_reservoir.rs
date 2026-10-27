#![cfg(feature = "pressure-channel")]
use hemo_core::{
    Error, Pressure, Time, Volume,
    boundary::Compliance,
    uom::si::{pressure::pascal, time::second, volume::cubic_meter},
};
use hemo_coupling::pressure_reservoir::{CollisionSourceLedger, CoupledState, CouplingLimits};
use hemo_solver_0d::circuit::{Compartment, Elastance, PressureLaw};
use hemo_solver_3d::{
    Config,
    pressure_channel::{ChannelAcceptance, CollisionMode, PressureChannelState, PressureSample},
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
        maximum_relative_collision_source: None,
        channel: ChannelAcceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_balance_residual: 1e-8,
        },
    }
}

#[test]
fn collision_budget_is_transactional_and_survives_split_and_restore() {
    for mode in [CollisionMode::Legacy, CollisionMode::RestMassCorrection] {
        let base = state();
        let channel = base.channel().clone().with_collision_mode(mode);
        let original =
            CoupledState::new(channel, *base.reservoirs(), base.volumes(), 1e-5).unwrap();
        let initial = original.collision_source_ledger();
        assert_eq!(
            initial.reference_channel_mass_kg,
            original.channel().interior_mass_kg().unwrap()
        );
        assert_eq!(initial.accumulated_absolute_collision_kg, 0.);
        let unbounded = original.trial_cpu(8, limits(), || false).unwrap();
        let terms: Vec<_> = unbounded
            .steps
            .iter()
            .map(|x| x.exchange.collision_mass_change_kg.abs())
            .collect();
        let first = terms.iter().position(|x| *x > 0.).unwrap();
        let next_nonzero = (first + 1..terms.len()).find(|&i| terms[i] > 0.).unwrap();
        let prefix: f64 = terms[..next_nonzero].iter().sum();
        let limit = (prefix + terms[next_nonzero] / 2.) / initial.reference_channel_mass_kg;
        let mut bounded = limits();
        bounded.maximum_relative_collision_source = Some(limit);
        let failure = original.trial_cpu(8, bounded, || false).unwrap_err();
        assert!(matches!(failure.cause, Error::Numerical(_)));
        assert_eq!(failure.completed_steps, next_nonzero);
        assert!(failure.last_completed_diagnostic.is_some());
        assert_eq!(original.collision_source_ledger(), initial);
        assert_eq!(original.time_s(), 0.);
        let segment = original
            .trial_cpu(next_nonzero, bounded, || false)
            .unwrap()
            .commit();
        assert_eq!(
            segment
                .collision_source_ledger()
                .accumulated_absolute_collision_kg,
            prefix
        );
        let rejected = segment.trial_cpu(1, bounded, || false).unwrap_err();
        assert_eq!(rejected.completed_steps, 0);
        assert!(rejected.last_completed_diagnostic.is_none());
        let channel = PressureChannelState::from_shifted(
            segment.channel().config().clone(),
            segment.channel().shifted_populations().to_vec(),
            segment.channel().steps(),
        )
        .unwrap()
        .with_collision_mode(mode);
        let restored = CoupledState::restore_with_source_ledger(
            channel,
            *segment.reservoirs(),
            segment.volumes(),
            1e-5,
            segment.collision_source_ledger(),
        )
        .unwrap();
        assert_eq!(
            restored.collision_source_ledger(),
            segment.collision_source_ledger()
        );
        assert!(
            matches!(restored.trial_cpu(1, bounded, || false), Err(e) if matches!(e.cause, Error::Numerical(_)))
        );
        let full = unbounded.commit();
        let mut exact = limits();
        exact.maximum_relative_collision_source =
            Some(full.collision_source_ledger().relative_absolute_source());
        let bounded_full = original.trial_cpu(8, exact, || false).unwrap().commit();
        assert_eq!(
            full.channel().shifted_populations(),
            bounded_full.channel().shifted_populations()
        );
        assert_eq!(
            full.collision_source_ledger(),
            bounded_full.collision_source_ledger()
        );
        let zero = {
            let mut b = limits();
            b.maximum_relative_collision_source = Some(0.);
            b
        };
        let rejected = original.trial_cpu(8, zero, || false).unwrap_err();
        assert_eq!(rejected.completed_steps, first);
        let cancelled = original
            .trial_cpu_with_progress(8, exact, |steps| steps >= 2)
            .unwrap_err();
        assert_eq!(cancelled.cause, Error::Cancelled);
        assert_eq!(original.collision_source_ledger(), initial);
        assert_eq!(
            original.channel().shifted_populations(),
            base.channel().shifted_populations()
        );
    }
}

#[test]
fn collision_budget_rejects_invalid_limits_and_restored_ledgers() {
    let original = state();
    for value in [-1., f64::NAN, f64::INFINITY, 0.2] {
        let mut bad = limits();
        bad.maximum_relative_collision_source = Some(value);
        let failure = original.trial_cpu(1, bad, || false).unwrap_err();
        assert!(matches!(failure.cause, Error::InvalidInput(_)));
        assert_eq!(failure.completed_steps, 0);
        assert!(failure.last_completed_diagnostic.is_none());
    }
    let ledger = original.collision_source_ledger();
    for invalid in [
        CollisionSourceLedger {
            reference_channel_mass_kg: 0.,
            ..ledger
        },
        CollisionSourceLedger {
            reference_channel_mass_kg: f64::NAN,
            ..ledger
        },
        CollisionSourceLedger {
            reference_channel_mass_kg: f64::INFINITY,
            ..ledger
        },
        CollisionSourceLedger {
            accumulated_absolute_collision_kg: -1.,
            ..ledger
        },
        CollisionSourceLedger {
            accumulated_absolute_collision_kg: f64::NAN,
            ..ledger
        },
        CollisionSourceLedger {
            accumulated_absolute_collision_kg: f64::INFINITY,
            ..ledger
        },
        CollisionSourceLedger {
            reference_channel_mass_kg: f64::MIN_POSITIVE,
            accumulated_absolute_collision_kg: f64::MAX,
        },
    ] {
        assert!(matches!(
            CoupledState::restore_with_source_ledger(
                original.channel().clone(),
                *original.reservoirs(),
                original.volumes(),
                1e-5,
                invalid
            ),
            Err(Error::InvalidInput(_))
        ));
    }
    let used = CollisionSourceLedger {
        accumulated_absolute_collision_kg: ledger.reference_channel_mass_kg * 1e-4,
        ..ledger
    };
    let restored = CoupledState::restore_with_source_ledger(
        original.channel().clone(),
        *original.reservoirs(),
        original.volumes(),
        1e-5,
        used,
    )
    .unwrap();
    let mut tight = limits();
    tight.maximum_relative_collision_source = Some(1e-5);
    let err = restored
        .trial_cpu_with_progress(1, tight, |_| false)
        .unwrap_err();
    assert!(matches!(err.cause, Error::Numerical(_)));
    assert_eq!(err.completed_steps, 0);
    assert_eq!(restored.collision_source_ledger(), used);
}

#[test]
fn progress_cancellation_reports_only_uncommitted_diagnostics() {
    for mode in [CollisionMode::Legacy, CollisionMode::RestMassCorrection] {
        let base = state();
        let channel = base.channel().clone().with_collision_mode(mode);
        let original =
            CoupledState::new(channel, *base.reservoirs(), base.volumes(), 1e-5).unwrap();
        let original_populations = original.channel().shifted_populations().to_vec();
        let original_volumes = original.volumes();
        let expected = original.trial_cpu(2, limits(), || false).unwrap();
        let last = expected.steps.last().unwrap();
        let failure = original
            .trial_cpu_with_progress(4, limits(), |completed| completed >= 2)
            .unwrap_err();
        assert_eq!(failure.cause, Error::Cancelled);
        assert_eq!(failure.completed_steps, 2);
        let diagnostic = failure.last_completed_diagnostic.as_deref().unwrap();
        assert_eq!(diagnostic.end_time_s, last.end_time_s);
        assert_eq!(diagnostic.reservoir_volume_m3, last.reservoir_volume_m3);
        assert_eq!(diagnostic.reservoir_pressure_pa, last.reservoir_pressure_pa);
        assert_eq!(
            diagnostic.global_mass_residual_kg,
            last.global_mass_residual_kg
        );
        let first_mach = expected.steps[0].channel_maximum_mach;
        let second_mach = expected.steps[1].channel_maximum_mach;
        assert!(second_mach > first_mach);
        let mut constrained = limits();
        constrained.channel.maximum_mach = (first_mach + second_mach) / 2.;
        let rejected = original
            .trial_cpu_with_progress(4, constrained, |_| false)
            .unwrap_err();
        assert!(matches!(rejected.cause, Error::Numerical(_)));
        assert_eq!(rejected.completed_steps, 1);
        assert_eq!(
            rejected
                .last_completed_diagnostic
                .as_deref()
                .unwrap()
                .end_time_s,
            expected.steps[0].end_time_s
        );
        let final_cancel = original
            .trial_cpu_with_progress(2, limits(), |completed| completed >= 2)
            .unwrap_err();
        assert_eq!(final_cancel.completed_steps, 2);
        assert_eq!(final_cancel.cause, Error::Cancelled);
        assert!(final_cancel.last_completed_diagnostic.is_some());
        let early = original
            .trial_cpu_with_progress(2, limits(), |_| true)
            .unwrap_err();
        assert_eq!(early.completed_steps, 0);
        assert!(early.last_completed_diagnostic.is_none());
        assert_eq!(
            original.channel().shifted_populations(),
            original_populations
        );
        assert_eq!(original.volumes(), original_volumes);
        assert_eq!(original.time_s(), 0.);
        assert_eq!(original.channel().collision_mode(), mode);
        let clone = original.clone();
        let after = clone.trial_cpu(2, limits(), || false).unwrap().commit();
        let committed = expected.commit();
        assert_eq!(
            after.channel().shifted_populations(),
            committed.channel().shifted_populations()
        );
        assert_eq!(after.volumes(), committed.volumes());
        assert_eq!(
            original.channel().shifted_populations(),
            original_populations
        );
    }
}

#[test]
fn invalid_reservoirs_and_overflow_are_rejected_without_mutation() {
    let original = state();
    let channel = original.channel().clone();
    let populations = channel.shifted_populations().to_vec();
    let volumes = original.volumes();
    let try_new = |left: Compartment, vs: [Volume; 2], tolerance: f64| {
        CoupledState::new(channel.clone(), [left, reservoir()], vs, tolerance)
    };
    let chamber = Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(1e-4),
        pressure_law: PressureLaw::Chamber {
            elastance: Elastance {
                minimum_pa_per_m3: 1.,
                maximum_pa_per_m3: 2.,
                period: Time::new::<second>(1.),
                active_fraction: 0.5,
                phase: 0.,
            },
        },
    };
    assert!(matches!(
        try_new(chamber, volumes, 1e-5),
        Err(Error::InvalidInput(_))
    ));
    for invalid in [f64::NAN, -1., 0., f64::INFINITY] {
        assert!(matches!(
            try_new(
                reservoir(),
                [Volume::new::<cubic_meter>(invalid), volumes[1]],
                1e-5
            ),
            Err(Error::InvalidInput(_))
        ));
    }
    for invalid in [0., -1., f64::NAN, f64::INFINITY] {
        assert!(matches!(
            try_new(reservoir(), volumes, invalid),
            Err(Error::InvalidInput(_))
        ));
    }
    let mut invalid = reservoir();
    for value in [-1., f64::NAN, f64::INFINITY] {
        invalid.unstressed_volume = Volume::new::<cubic_meter>(value);
        assert!(matches!(
            try_new(invalid, volumes, 1e-5),
            Err(Error::InvalidInput(_))
        ));
    }
    invalid = reservoir();
    invalid.pressure_law = PressureLaw::Vascular {
        compliance: Compliance::from_si(5e-7).unwrap(),
        reference_pressure: Pressure::new::<pascal>(f64::NAN),
    };
    assert!(matches!(
        try_new(invalid, volumes, 1e-5),
        Err(Error::InvalidInput(_))
    ));
    invalid.pressure_law = PressureLaw::Vascular {
        compliance: Compliance::from_si(5e-7).unwrap(),
        reference_pressure: Pressure::new::<pascal>(1e8),
    };
    assert!(matches!(
        try_new(invalid, volumes, 1e-5),
        Err(Error::InvalidInput(_))
    ));
    invalid.pressure_law = PressureLaw::Vascular {
        compliance: Compliance::from_si(f64::MIN_POSITIVE).unwrap(),
        reference_pressure: Pressure::new::<pascal>(0.),
    };
    assert!(matches!(
        try_new(
            invalid,
            [Volume::new::<cubic_meter>(f64::MAX), volumes[1]],
            1e-5
        ),
        Err(Error::Numerical(_))
    ));
    let failure = original
        .trial_cpu_with_progress(2049, limits(), |_| false)
        .unwrap_err();
    assert!(matches!(failure.cause, Error::ResourceLimit(_)));
    assert_eq!(failure.completed_steps, 0);
    assert!(failure.last_completed_diagnostic.is_none());
    assert_eq!(original.channel().shifted_populations(), populations);
    assert_eq!(original.volumes(), volumes);
    assert_eq!(original.time_s(), 0.);
}

#[test]
fn corrected_collision_mode_survives_coupled_trials_and_restore() {
    let initial = state();
    let channel = initial
        .channel()
        .clone()
        .with_collision_mode(CollisionMode::RestMassCorrection);
    let corrected =
        CoupledState::new(channel, *initial.reservoirs(), initial.volumes(), 1e-5).unwrap();
    let before = corrected.channel().shifted_populations().to_vec();
    let whole = corrected.trial_cpu(4, limits(), || false).unwrap().commit();
    let split = corrected
        .trial_cpu(2, limits(), || false)
        .unwrap()
        .commit()
        .trial_cpu(2, limits(), || false)
        .unwrap()
        .commit();
    assert_eq!(
        whole.channel().collision_mode(),
        CollisionMode::RestMassCorrection
    );
    assert_eq!(
        whole.channel().shifted_populations(),
        split.channel().shifted_populations()
    );
    assert_eq!(whole.volumes(), split.volumes());
    let restored = PressureChannelState::from_shifted(
        whole.channel().config().clone(),
        whole.channel().shifted_populations().to_vec(),
        whole.channel().steps(),
    )
    .unwrap()
    .with_collision_mode(CollisionMode::RestMassCorrection);
    let restored = CoupledState::restore_with_source_ledger(
        restored,
        *whole.reservoirs(),
        whole.volumes(),
        1e-5,
        whole.collision_source_ledger(),
    )
    .unwrap();
    let after_whole = whole.trial_cpu(1, limits(), || false).unwrap().commit();
    let after_restore = restored.trial_cpu(1, limits(), || false).unwrap().commit();
    assert_eq!(
        after_whole.channel().shifted_populations(),
        after_restore.channel().shifted_populations()
    );
    assert_eq!(after_whole.volumes(), after_restore.volumes());
    assert_eq!(
        after_whole.collision_source_ledger(),
        after_restore.collision_source_ledger()
    );
    assert!(
        matches!(corrected.trial_cpu(1, limits(), || true), Err(e) if e.cause == Error::Cancelled)
    );
    assert_eq!(corrected.channel().shifted_populations(), before);
    assert_eq!(corrected.time_s(), 0.);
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

#[test]
fn coupled_constructors_reject_staged_channel_clones() {
    let original = state();
    let before = original.channel().shifted_populations().to_vec();
    let trial = original
        .channel()
        .trial_cpu(
            &[PressureSample {
                inlet_pa: 0.,
                outlet_pa: 0.,
            }],
            || false,
        )
        .unwrap();
    let staged = trial.state().clone();
    assert!(!staged.is_committed());
    let reservoirs = *original.reservoirs();
    let volumes = original.volumes();
    assert!(matches!(
        CoupledState::new(staged.clone(), reservoirs, volumes, 1e-5),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        CoupledState::restore_with_source_ledger(
            staged,
            reservoirs,
            volumes,
            1e-5,
            original.collision_source_ledger()
        ),
        Err(Error::InvalidInput(_))
    ));
    assert_eq!(original.channel().shifted_populations(), before);
    assert!(original.channel().is_committed());
}
