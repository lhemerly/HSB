use hemo_core::Error;
use hemo_solver_3d::{
    Config, MAX_STEPS, Q,
    pressure_channel::{ChannelAcceptance, CollisionMode, PressureChannelState, PressureSample},
};
use std::sync::atomic::{AtomicUsize, Ordering};

fn config() -> Config {
    Config {
        dimensions: [8, 6, 5],
        spacing_m: 0.0005,
        timestep_s: 0.2 / 91.,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: true,
    }
}
fn initial() -> PressureChannelState {
    let c = config();
    let cells = c.cells().unwrap();
    PressureChannelState::initialize(c, &vec![1.; cells], &vec![[0.; 3]; cells]).unwrap()
}
fn limits() -> ChannelAcceptance {
    ChannelAcceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_balance_residual: 1e-8,
    }
}
fn schedule() -> Vec<PressureSample> {
    vec![
        PressureSample {
            inlet_pa: 0.1,
            outlet_pa: -0.06,
        },
        PressureSample {
            inlet_pa: -0.08,
            outlet_pa: 0.04,
        },
        PressureSample {
            inlet_pa: 0.03,
            outlet_pa: 0.01,
        },
        PressureSample {
            inlet_pa: 0.,
            outlet_pa: 0.,
        },
    ]
}

#[test]
fn single_step_cpu_retarget_matches_a_fresh_trial_and_keeps_failures_atomic() {
    let mut cfg = config();
    cfg.dimensions = [11, 8, 7];
    let count = cfg.cells().unwrap();
    let density: Vec<_> = (0..count)
        .map(|i| 1. + 0.0001 * (i as f64 * 0.17).sin())
        .collect();
    let velocity: Vec<_> = (0..count)
        .map(|i| [0.0002 * (i as f64 * 0.13).sin(), 0.0001, -0.00008])
        .collect();
    let initial = PressureChannelState::initialize(cfg, &density, &velocity).unwrap();
    let original = initial.shifted_populations().to_vec();
    for mode in [CollisionMode::Legacy, CollisionMode::RestMassCorrection] {
        let state = initial.clone().with_collision_mode(mode);
        for (probe, target) in [
            (schedule()[0], schedule()[1]),
            (schedule()[2], schedule()[0]),
        ] {
            let old = state.trial_cpu(&[probe], || false).unwrap();
            old.validate(limits()).unwrap();
            assert!(!old.state().is_committed());
            let reused = old.retarget_cpu(target, || false).unwrap();
            assert!(!reused.state().is_committed());
            let fresh = state.trial_cpu(&[target], || false).unwrap();
            assert_eq!(
                reused.state().shifted_populations(),
                fresh.state().shifted_populations()
            );
            assert_eq!(
                format!("{:?}", reused.diagnostics()),
                format!("{:?}", fresh.diagnostics())
            );
            assert_eq!(
                reused.commit(limits()).unwrap().shifted_populations(),
                fresh.commit(limits()).unwrap().shifted_populations()
            );
        }
        let one = || state.trial_cpu(&schedule()[..1], || false).unwrap();
        assert!(
            matches!(one().retarget_cpu(PressureSample { inlet_pa: f64::NAN, outlet_pa: 0. }, || false), Err(f) if matches!(f.cause, Error::InvalidInput(_)))
        );
        assert!(
            matches!(one().retarget_cpu(schedule()[0], || true), Err(f) if f.cause == Error::Cancelled)
        );
        assert!(
            matches!(state.trial_cpu(&schedule()[..2], || false).unwrap().retarget_cpu(schedule()[0], || false), Err(f) if matches!(f.cause, Error::InvalidInput(_)))
        );
        let rejected =
            one()
                .retarget_cpu(schedule()[1], || false)
                .unwrap()
                .commit(ChannelAcceptance {
                    maximum_mach: 0.,
                    maximum_relative_mass_balance_residual: 1e-8,
                });
        assert!(matches!(rejected, Err(Error::Numerical(_))));
        assert_eq!(state.shifted_populations(), original);
        assert_eq!(state.steps(), 0);
    }
}

#[test]
fn initialization_preserves_requested_density_and_velocity() {
    let mut cfg = config();
    cfg.timestep_s = 0.2 / 1452.;
    let cells = cfg.cells().unwrap();
    let ratios: Vec<_> = (0..cells)
        .map(|i| [1., 1. - 1e-5, 1. + 1e-5][i % 3])
        .collect();
    let velocities: Vec<_> = (0..cells)
        .map(|i| {
            if i % 2 == 0 {
                [0.; 3]
            } else {
                [0.03, -0.02, 0.01]
            }
        })
        .collect();
    let state = PressureChannelState::initialize(cfg.clone(), &ratios, &velocities).unwrap();
    for ((field, rho), velocity) in state.fields().unwrap().iter().zip(&ratios).zip(&velocities) {
        assert!((field.density_kg_m3 / cfg.density_kg_m3 - rho).abs() < 1e-9);
        for (observed, requested) in field.velocity_m_s.iter().zip(velocity) {
            assert!((observed - requested).abs() < 1e-7);
        }
        if *velocity == [0.; 3] {
            let scale = cfg.density_kg_m3 * (cfg.spacing_m / cfg.timestep_s).powi(2) / 3.;
            assert!((field.pressure_pa - (rho - 1.) * scale).abs() < 1e-8);
        }
    }
}

#[test]
fn collision_correction_is_opt_in_and_survives_split_trials() {
    let legacy = initial();
    let corrected = legacy
        .clone()
        .with_collision_mode(CollisionMode::RestMassCorrection);
    assert_eq!(legacy.collision_mode(), CollisionMode::Legacy);
    assert_eq!(
        corrected.shifted_populations(),
        legacy.shifted_populations()
    );
    let samples = vec![
        PressureSample {
            inlet_pa: 0.03,
            outlet_pa: -0.02
        };
        32
    ];
    let a = legacy.trial_cpu(&samples, || false).unwrap();
    let b = corrected.trial_cpu(&samples, || false).unwrap();
    let sum = |trial: &hemo_solver_3d::pressure_channel::PressureChannelTrial| {
        trial
            .diagnostics()
            .exchanges
            .iter()
            .map(|e| e.collision_mass_change_kg)
            .sum::<f64>()
            .abs()
    };
    assert!(sum(&b) < sum(&a) * 0.1);
    let whole = b.commit(limits()).unwrap();
    let split = corrected
        .trial_cpu(&samples[..16], || false)
        .unwrap()
        .commit(limits())
        .unwrap()
        .trial_cpu(&samples[16..], || false)
        .unwrap()
        .commit(limits())
        .unwrap();
    assert_eq!(whole.collision_mode(), CollisionMode::RestMassCorrection);
    assert_eq!(whole.shifted_populations(), split.shifted_populations());
    let restored = PressureChannelState::from_shifted(
        whole.config().clone(),
        whole.shifted_populations().to_vec(),
        whole.steps(),
    )
    .unwrap();
    assert_eq!(restored.collision_mode(), CollisionMode::Legacy);
    let restored = restored.with_collision_mode(CollisionMode::RestMassCorrection);
    let next = whole
        .trial_cpu(&samples[..1], || false)
        .unwrap()
        .commit(limits())
        .unwrap();
    let replay = restored
        .trial_cpu(&samples[..1], || false)
        .unwrap()
        .commit(limits())
        .unwrap();
    assert_eq!(next.shifted_populations(), replay.shifted_populations());
    assert_eq!(corrected.steps(), 0);
    assert_eq!(
        corrected.shifted_populations(),
        legacy.shifted_populations()
    );
}

#[test]
fn unequal_pressures_restore_time_and_transactional_split_match() {
    let state = initial();
    let before = state.shifted_populations().to_vec();
    let seq = schedule();
    let whole = state.trial_cpu(&seq, || false).unwrap();
    assert_eq!(state.shifted_populations(), before);
    assert_eq!(state.steps(), 0);
    assert_eq!(whole.diagnostics().exchanges.len(), 4);
    assert!(
        whole.diagnostics().mass_balance_residual_kg.abs()
            / whole.diagnostics().initial_interior_mass_kg
            < 1e-8
    );
    assert_eq!(
        whole.diagnostics().exchanges[0].end_time_s,
        config().timestep_s
    );
    let full = whole.commit(limits()).unwrap();
    assert_eq!(full.steps(), 4);
    assert_eq!(full.time_s(), 4. * config().timestep_s);
    let first = state
        .trial_cpu(&seq[..2], || false)
        .unwrap()
        .commit(limits())
        .unwrap();
    let split = first
        .trial_cpu(&seq[2..], || false)
        .unwrap()
        .commit(limits())
        .unwrap();
    assert_eq!(full.shifted_populations(), split.shifted_populations());
    let restored = PressureChannelState::from_shifted(
        config(),
        full.shifted_populations().to_vec(),
        full.steps(),
    )
    .unwrap();
    assert_eq!(restored.shifted_populations(), full.shifted_populations());
    assert_eq!(restored.time_s(), full.time_s());
    assert_eq!(state.shifted_populations(), before);
    let trial = state.trial_cpu(&seq[..1], || false).unwrap();
    let fields = trial.state().fields().unwrap();
    let [nx, ny, nz] = config().dimensions;
    for z in 0..nz {
        for y in 0..ny {
            assert!((fields[(z * ny + y) * nx].pressure_pa - 0.1).abs() < 1e-5);
            assert!((fields[(z * ny + y) * nx + nx - 1].pressure_pa + 0.06).abs() < 1e-5);
        }
    }
}

#[test]
fn mass_ledger_uses_outward_signs_and_density_storage() {
    let state = initial();
    let trial = state
        .trial_cpu(
            &[PressureSample {
                inlet_pa: 0.1,
                outlet_pa: -0.1,
            }; 12],
            || false,
        )
        .unwrap();
    let cfg = config();
    let cells = trial.state().fields().unwrap();
    let [nx, _, _] = cfg.dimensions;
    let final_mass = cells
        .iter()
        .enumerate()
        .filter(|(i, _)| i % nx > 0 && i % nx + 1 < nx)
        .map(|(_, c)| c.density_kg_m3 * cfg.spacing_m.powi(3))
        .sum::<f64>();
    assert!((final_mass - trial.diagnostics().final_interior_mass_kg).abs() < 1e-14);
    let exchange = &trial.diagnostics().exchanges;
    let balance = final_mass - trial.diagnostics().initial_interior_mass_kg
        + exchange
            .iter()
            .map(|x| {
                x.inlet_outward_mass_kg + x.outlet_outward_mass_kg - x.collision_mass_change_kg
            })
            .sum::<f64>();
    assert!(balance.abs() < 1e-14);
    let last = exchange.last().unwrap();
    assert!(last.inlet_outward_mass_kg < 0. && last.outlet_outward_mass_kg > 0.);
    assert!(
        (last.inlet_outward_nominal_m3_s
            - last.inlet_outward_mass_kg / cfg.density_kg_m3 / cfg.timestep_s)
            .abs()
            < 1e-20
    );
    assert!(trial.commit(limits()).is_ok());
}

#[test]
fn failures_and_cancellation_do_not_change_committed_state() {
    let state = initial();
    let before = state.shifted_populations().to_vec();
    assert!(
        matches!(state.trial_cpu(&[],||false),Err(f) if matches!(f.cause,Error::ResourceLimit(_)))
    );
    assert!(
        matches!(state.trial_cpu(&[PressureSample{inlet_pa:f64::NAN,outlet_pa:0.}],||false),Err(f) if matches!(f.cause,Error::InvalidInput(_)))
    );
    assert!(
        matches!(state.trial_cpu(&[PressureSample{inlet_pa:1e9,outlet_pa:0.}],||false),Err(f) if matches!(f.cause,Error::InvalidInput(_)))
    );
    assert!(
        matches!(state.trial_cpu(&vec![PressureSample{inlet_pa:0.,outlet_pa:0.};MAX_STEPS+1],||false),Err(f) if matches!(f.cause,Error::ResourceLimit(_)))
    );
    let counter = AtomicUsize::new(0);
    let cancelled = || counter.fetch_add(1, Ordering::Relaxed) > 1;
    assert!(
        matches!(state.trial_cpu(&schedule(),cancelled),Err(f) if f.cause==Error::Cancelled && f.completed_steps<4)
    );
    let trial = state.trial_cpu(&schedule()[..2], || false).unwrap();
    assert!(trial.diagnostics().maximum_mach > 0.);
    let mut detached = trial.diagnostics().clone();
    detached.maximum_mach = 0.;
    detached.mass_balance_residual_kg = 0.;
    assert_eq!(detached.maximum_mach, 0.);
    let rejected = trial.commit(ChannelAcceptance {
        maximum_mach: 0.,
        maximum_relative_mass_balance_residual: 1e-8,
    });
    assert!(matches!(rejected, Err(Error::Numerical(_))));
    assert_eq!(state.shifted_populations(), before);
    assert_eq!(state.steps(), 0);
}

#[test]
fn rejects_invalid_shapes_geometry_time_and_population() {
    let c = config();
    let cells = c.cells().unwrap();
    assert!(PressureChannelState::initialize(c.clone(), &[1.], &[[0.; 3]]).is_err());
    let mut wrong = c.clone();
    wrong.wall_y = false;
    assert!(
        PressureChannelState::initialize(wrong, &vec![1.; cells], &vec![[0.; 3]; cells]).is_err()
    );
    let mut wrong = c.clone();
    wrong.acceleration_x_m_s2 = 1.;
    assert!(
        PressureChannelState::initialize(wrong, &vec![1.; cells], &vec![[0.; 3]; cells]).is_err()
    );
    let mut wrong = c.clone();
    wrong.dimensions[0] = 3;
    let nc = wrong.cells().unwrap();
    assert!(PressureChannelState::initialize(wrong, &vec![1.; nc], &vec![[0.; 3]; nc]).is_err());
    let state = initial();
    let mut invalid = state.shifted_populations().to_vec();
    invalid[0] = f32::NAN;
    assert!(PressureChannelState::from_shifted(c.clone(), invalid, 0).is_err());
    let mut negative = state.shifted_populations().to_vec();
    negative[1] = -1.;
    assert!(PressureChannelState::from_shifted(c.clone(), negative, 0).is_err());
    assert!(PressureChannelState::from_shifted(c.clone(), vec![0.; cells * Q - 1], 0).is_err());
    if let Ok(high_step) = usize::try_from(1u64 << 53) {
        let frozen_time = PressureChannelState::from_shifted(
            c.clone(),
            state.shifted_populations().to_vec(),
            high_step,
        )
        .unwrap();
        assert!(
            matches!(frozen_time.trial_cpu(&schedule()[..1],||false),Err(f) if matches!(f.cause,Error::Numerical(_)))
        );
    }
    let max =
        PressureChannelState::from_shifted(c, state.shifted_populations().to_vec(), usize::MAX)
            .unwrap();
    assert!(
        matches!(max.trial_cpu(&schedule()[..1],||false),Err(f) if matches!(f.cause,Error::ResourceLimit(_)))
    );
}

#[test]
fn pressure_plane_residual_matches_full_field_on_nonuniform_state() {
    let c = config();
    let cells = c.cells().unwrap();
    let ratios: Vec<_> = (0..cells)
        .map(|i| 1. + ((i * 13 % 29) as f64 - 14.) * 1e-6)
        .collect();
    let velocity: Vec<_> = (0..cells)
        .map(|i| [((i % 5) as f64 - 2.) * 0.001, 0.0002, -0.0001])
        .collect();
    let state = PressureChannelState::initialize(c.clone(), &ratios, &velocity).unwrap();
    let targets = [0.03, -0.04];
    let [nx, ny, nz] = c.dimensions;
    let fields = state.fields().unwrap();
    let mut expected = 0f64;
    for z in 0..nz {
        for y in 0..ny {
            for (x, target) in [(0, targets[0]), (nx - 1, targets[1])] {
                expected = expected.max((fields[(z * ny + y) * nx + x].pressure_pa - target).abs());
            }
        }
    }
    assert_eq!(
        state.boundary_pressure_residual_pa(targets).unwrap(),
        expected
    );
    assert!(matches!(
        state.boundary_pressure_residual_pa([f64::NAN, 0.]),
        Err(Error::InvalidInput(_))
    ));
}

#[test]
fn staged_channel_clone_cannot_advance_until_trial_is_accepted() {
    let initial = initial();
    let before = initial.shifted_populations().to_vec();
    assert!(initial.is_committed());
    let trial = initial.trial_cpu(&schedule()[..2], || false).unwrap();
    assert!(!trial.state().is_committed());
    let cloned = trial.state().clone();
    let changed_mode = cloned
        .clone()
        .with_collision_mode(CollisionMode::RestMassCorrection);
    assert!(!changed_mode.is_committed());
    assert!(matches!(cloned.trial_cpu(&schedule()[..1], || false),
        Err(e) if matches!(e.cause, Error::InvalidInput(_)) && e.completed_steps == 0));
    assert!(matches!(changed_mode.trial_cpu(&schedule()[..1], || false),
        Err(e) if matches!(e.cause, Error::InvalidInput(_)) && e.completed_steps == 0));
    assert!(trial.diagnostics().maximum_mach > 0.);
    assert!(
        trial
            .commit(ChannelAcceptance {
                maximum_mach: 0.,
                maximum_relative_mass_balance_residual: 1e-8,
            })
            .is_err()
    );
    assert!(!cloned.is_committed());
    assert_eq!(initial.shifted_populations(), before);
    let committed = initial
        .trial_cpu(&schedule()[..1], || false)
        .unwrap()
        .commit(limits())
        .unwrap();
    assert!(committed.is_committed());
    assert!(committed.trial_cpu(&schedule()[..1], || false).is_ok());
}
