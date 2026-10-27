#![cfg(feature = "pressure-channel")]
#[allow(dead_code)]
#[path = "../examples/support/pressure_channel_circulation.rs"]
mod fixture;
use hemo_core::{Error, Time, uom::si::time::second};
use hemo_coupling::pressure_reservoir::circulation::MultiscaleState;
use hemo_solver_1d::network::AdvanceBudget;

#[test]
fn closed_multiscale_equilibrium_and_orientation() {
    let mut outputs = Vec::new();
    for reversed in [false, true] {
        let state = fixture::build(12, 123, 0., 0.0005, reversed, 1060., None);
        let initial = state.circulation().total_volume().value;
        let trial = state
            .trial_cpu(8, fixture::limits(), fixture::budget(), |_| false)
            .unwrap();
        for x in &trial.steps {
            assert!(x.channel.global_mass_residual_kg.abs() < 1e-12);
            assert!(x.circulation_source_residual_m3.abs() < 1e-16);
            assert!(x.network.volume_balance_error.value.abs() < 1e-16);
        }
        let result = trial.commit();
        assert!((result.circulation().total_volume().value - initial).abs() < 1e-14);
        assert!((result.channel().time_s() - 8. * 0.12 / 123.).abs() < 1e-15);
        outputs.push(result.circulation().volumes_m3().to_vec());
    }
    for (a, b) in outputs[0].iter().zip(&outputs[1]) {
        assert!((a - b).abs() < 1e-15);
    }
}

#[test]
fn flow_reverses_and_network_orientation_does_not_change_pressures() {
    for gradient in [-140., 140.] {
        let mut results = Vec::new();
        for reversed in [false, true] {
            let state = fixture::build(12, 123, gradient, 0.0005, reversed, 1060., None);
            let trial = state
                .trial_cpu(16, fixture::limits(), fixture::budget(), |_| false)
                .unwrap();
            let last = trial.steps.last().unwrap();
            assert!((-last.channel.exchange.inlet_outward_nominal_m3_s) * gradient < 0.);
            assert!(last.channel.exchange.outlet_outward_nominal_m3_s * gradient < 0.);
            assert!(last.circulation_source_residual_m3.abs() < 1e-16);
            results.push(last.channel.reservoir_pressure_pa);
        }
        for i in 0..2 {
            assert!(
                (results[0][i] - results[1][i]).abs() < 1e-6,
                "gradient {gradient}, endpoint {i}, differences: {results:?}"
            );
        }
    }
}

#[test]
fn split_cancel_budget_rejection_and_staging_are_atomic() {
    let state = fixture::build(12, 123, 140., 0.0005, false, 1060., None);
    let before = format!("{state:?}");
    let full = state
        .trial_cpu(6, fixture::limits(), fixture::budget(), |_| false)
        .unwrap();
    assert!(
        matches!(full.state().trial_cpu(1,fixture::limits(),fixture::budget(),|_|false),Err(e) if matches!(e.cause,Error::InvalidInput(_)))
    );
    assert!(full.state().channel().to_checkpoint_bytes().is_err());
    let split = state
        .trial_cpu(3, fixture::limits(), fixture::budget(), |_| false)
        .unwrap()
        .commit()
        .trial_cpu(3, fixture::limits(), fixture::budget(), |_| false)
        .unwrap()
        .commit();
    let whole = full.commit();
    assert_eq!(format!("{whole:?}"), format!("{split:?}"));
    let failed = state
        .trial_cpu(6, fixture::limits(), fixture::budget(), |n| n >= 2)
        .unwrap_err();
    assert_eq!(failed.cause, Error::Cancelled);
    assert_eq!(failed.completed_steps, 2);
    assert!(failed.last_completed_diagnostic.is_some());
    let exhausted = state
        .trial_cpu(
            6,
            fixture::limits(),
            AdvanceBudget {
                maximum_steps: 1,
                maximum_attempts: 2,
            },
            |_| false,
        )
        .unwrap_err();
    assert!(matches!(exhausted.cause, Error::ResourceLimit(_)));
    let mut zero_source = fixture::limits();
    zero_source.maximum_relative_collision_source = Some(0.);
    assert!(
        matches!(state.trial_cpu(6,zero_source,fixture::budget(),|_|false),Err(e) if matches!(e.cause,Error::Numerical(_)))
    );
    let mut tight = fixture::limits();
    tight.pressure_tolerance_pa = 1e-30;
    assert!(
        matches!(state.trial_cpu(1,tight,fixture::budget(),|_|false),Err(e) if matches!(e.cause,Error::Numerical(_)))
    );
    assert_eq!(format!("{state:?}"), before);
}

#[test]
fn rejects_invalid_binding_density_pressure_and_clock_without_mutation() {
    let (channel, circuit) = fixture::parts(12, 123, 140., 0.0005, false, 1000., None);
    assert!(matches!(
        MultiscaleState::new(channel, circuit, [0, 1], 1e-5),
        Err(Error::InvalidInput(_))
    ));
    let (channel, circuit) = fixture::parts(12, 123, 140., 0.0005, false, 1060., None);
    assert!(matches!(
        MultiscaleState::new(channel.clone(), circuit.clone(), [0, 0], 1e-5),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        MultiscaleState::new(channel.clone(), circuit.clone(), [0, 2], 1e-5),
        Err(Error::InvalidInput(_))
    ));
    let (bad_channel, _) = fixture::parts(12, 123, 0., 0.0005, false, 1060., None);
    let pressure_error =
        MultiscaleState::new(bad_channel, circuit.clone(), [0, 1], 1e-5).unwrap_err();
    assert!(matches!(pressure_error, Error::InvalidInput(_)));
    let mut later = circuit;
    later.advance(Time::new::<second>(0.001)).unwrap();
    assert!(matches!(
        MultiscaleState::new(channel, later, [0, 1], 1e-5),
        Err(Error::InvalidInput(_))
    ));
}
