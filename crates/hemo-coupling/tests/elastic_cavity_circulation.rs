#![cfg(feature = "elastic-cavity")]
#[allow(dead_code)]
#[path = "../examples/support/elastic_cavity_circulation.rs"]
mod fixture;
use hemo_core::{Error, Time, uom::si::time::second};
use hemo_coupling::elastic_cavity::{
    dynamics::{ModelConfig, StepOptions},
    network_cavity::{Model, WorkBudget},
};
use std::cell::Cell;

fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} != {b}, tolerance {tol}");
}

#[test]
fn substep_sensitivity_preserves_joint_volume_and_resolves_a_vessel() {
    let mut runs = Vec::new();
    for substep in [0.0005, 0.00025, 0.000125] {
        let model = fixture::model();
        let circ = fixture::circulation(substep, false, [0.069, 0.531]);
        let mut state = model.initialize(circ, 0.1, || false).unwrap();
        let initial_total = state.total_volume_m3();
        let mut phases = Vec::new();
        for i in 1..=6 {
            let trial = model
                .trial(
                    &state,
                    0.002,
                    [0., 0.5],
                    StepOptions::default(),
                    WorkBudget::default(),
                    || false,
                )
                .unwrap();
            let r = trial.report();
            assert!(!trial.cavity_state().is_committed());
            assert!(
                r.circulation_source_residual_m3.abs() <= 1e-12
                    && r.combined_volume_error_m3.abs() <= 1e-12
            );
            assert!(
                r.cavity.volume_residual_m3.abs() <= 1e-12
                    && r.cavity.maximum_cell_geometric_residual_m3 <= 1e-12
            );
            assert!(
                r.completed_network_steps >= r.network.steps
                    && r.completed_network_attempts >= r.network.attempts
            );
            let bracket = r.cavity.bracket_endpoints.unwrap();
            assert!(bracket[0].volume_residual_m3 <= 0. && bracket[1].volume_residual_m3 >= 0.);
            close(
                r.source_pressure_pa,
                trial.circulation().pressures().unwrap()[1].value,
                1e-10,
            );
            let pressures = trial.circulation().pressures().unwrap();
            if [1, 2, 4, 6].contains(&i) {
                phases.push([
                    trial.cavity_state().pressure_pa(),
                    pressures[0].value,
                    pressures[1].value,
                ]);
            }
            state = trial.commit();
            close(state.total_volume_m3(), initial_total, 1e-12);
        }
        close(state.time_s(), 0.012, 1e-14);
        let flow = state.circulation().network().segments()[0]
            .vessel()
            .cells()
            .map(|c| c.flow.value.abs())
            .fold(0f64, f64::max);
        assert!(
            flow > 1e-12,
            "vessel did not develop a resolved flow: {flow}"
        );
        runs.push(phases);
    }
    for other in &runs[..2] {
        for (a, b) in other.iter().zip(&runs[2]) {
            for j in 0..3 {
                assert!((a[j] - b[j]).abs() / 0.5 < 0.05);
            }
        }
    }
}

#[test]
fn reverse_flow_orientation_equilibrium_and_split_replay() {
    let mut outcomes = Vec::new();
    for reversed in [false, true] {
        let model = fixture::model();
        let circ = fixture::circulation(0.00025, reversed, [0.069, 0.531]);
        let state = model.initialize(circ, 0.6, || false).unwrap();
        let trial = model
            .trial(
                &state,
                0.002,
                [0.4, 0.7],
                StepOptions::default(),
                WorkBudget::default(),
                || false,
            )
            .unwrap();
        assert!(trial.report().cavity.inflow_m3_s < 0.);
        let p = trial.circulation().pressures().unwrap();
        outcomes.push([trial.cavity_state().pressure_pa(), p[0].value, p[1].value]);
    }
    for (first, other) in outcomes[0].iter().zip(&outcomes[1]) {
        close(*first, *other, 1e-6);
    }
    let model = fixture::model();
    let equal = fixture::circulation(0.00025, false, [0.3, 0.3]);
    let equilibrium = model.initialize(equal, 0.3, || false).unwrap();
    let trial = model
        .trial(
            &equilibrium,
            0.002,
            [0.25, 0.35],
            StepOptions::default(),
            WorkBudget::default(),
            || false,
        )
        .unwrap();
    assert!(trial.report().cavity.inflow_m3_s.abs() < 1e-12);
    let mut full = model
        .initialize(
            fixture::circulation(0.0005, false, [0.069, 0.531]),
            0.1,
            || false,
        )
        .unwrap();
    for _ in 0..4 {
        full = model
            .trial(
                &full,
                0.002,
                [0., 0.5],
                StepOptions::default(),
                WorkBudget::default(),
                || false,
            )
            .unwrap()
            .commit();
    }
    let mut split = model
        .initialize(
            fixture::circulation(0.0005, false, [0.069, 0.531]),
            0.1,
            || false,
        )
        .unwrap();
    for _ in 0..2 {
        split = model
            .trial(
                &split,
                0.002,
                [0., 0.5],
                StepOptions::default(),
                WorkBudget::default(),
                || false,
            )
            .unwrap()
            .commit();
    }
    let before = format!("{split:?}");
    let discarded = model
        .trial(
            &split,
            0.002,
            [0., 0.5],
            StepOptions::default(),
            WorkBudget::default(),
            || false,
        )
        .unwrap();
    assert!(!discarded.cavity_state().is_committed());
    drop(discarded);
    assert_eq!(format!("{split:?}"), before);
    for _ in 0..2 {
        split = model
            .trial(
                &split,
                0.002,
                [0., 0.5],
                StepOptions::default(),
                WorkBudget::default(),
                || false,
            )
            .unwrap()
            .commit();
    }
    assert_eq!(format!("{full:?}"), format!("{split:?}"));
}

#[test]
fn rejects_unbracketed_pressure_exhaustion_cancellation_and_wrong_identity() {
    let model = fixture::model();
    let other = fixture::model();
    let state = model
        .initialize(
            fixture::circulation(0.0005, false, [0.069, 0.531]),
            0.1,
            || false,
        )
        .unwrap();
    let before = format!("{state:?}");
    assert!(
        other
            .trial(
                &state,
                0.002,
                [0., 0.5],
                StepOptions::default(),
                WorkBudget::default(),
                || false
            )
            .is_err()
    );
    let bad = model
        .trial(
            &state,
            0.002,
            [0.2, 0.3],
            StepOptions::default(),
            WorkBudget::default(),
            || false,
        )
        .unwrap_err();
    assert!(matches!(
        bad.cause,
        Error::InvalidInput("resistive cavity pressure not bracketed")
    ));
    assert_eq!(bad.completed_pressure_evaluations, 2);
    let probe = model
        .trial(
            &state,
            0.002,
            [0., 0.5],
            StepOptions::default(),
            WorkBudget::default(),
            || false,
        )
        .unwrap();
    let aggregate_limit = WorkBudget {
        maximum_network_steps: probe.report().network.steps,
        maximum_network_attempts: 1000,
    };
    drop(probe);
    let aggregate_failure = model
        .trial(
            &state,
            0.002,
            [0., 0.5],
            StepOptions::default(),
            aggregate_limit,
            || false,
        )
        .unwrap_err();
    assert!(matches!(aggregate_failure.cause, Error::ResourceLimit(_)));
    assert!(
        aggregate_failure.completed_pressure_evaluations >= 1
            && aggregate_failure.completed_network_steps > 0
    );
    let limited = WorkBudget {
        maximum_network_steps: 1,
        maximum_network_attempts: 1,
    };
    let fail = model
        .trial(
            &state,
            0.002,
            [0., 0.5],
            StepOptions::default(),
            limited,
            || false,
        )
        .unwrap_err();
    assert!(matches!(fail.cause, Error::ResourceLimit(_)));
    let calls = Cell::new(0);
    let cancelled = model
        .trial(
            &state,
            0.002,
            [0., 0.5],
            StepOptions::default(),
            WorkBudget::default(),
            || {
                let n = calls.get() + 1;
                calls.set(n);
                n >= 30
            },
        )
        .unwrap_err();
    assert_eq!(cancelled.cause, Error::Cancelled);
    let bad_model = Model::new(ModelConfig::default(), 99).unwrap();
    assert!(
        bad_model
            .initialize(
                fixture::circulation(0.0005, false, [0.069, 0.531]),
                0.1,
                || false
            )
            .is_err()
    );
    let mut later = fixture::circulation(0.0005, false, [0.069, 0.531]);
    later.advance(Time::new::<second>(0.001)).unwrap();
    assert!(model.initialize(later, 0.1, || false).is_err());
    assert_eq!(format!("{state:?}"), before);
}

#[test]
fn cancellation_at_final_joint_acceptance_preserves_input() {
    let model = fixture::model();
    let state = model
        .initialize(fixture::circulation(0.0005, false, [0.3, 0.3]), 0.3, || {
            false
        })
        .unwrap();
    let before = format!("{state:?}");
    let calls = Cell::new(0usize);
    let staged = model
        .trial(
            &state,
            0.002,
            [0.25, 0.35],
            StepOptions::default(),
            WorkBudget::default(),
            || {
                calls.set(calls.get() + 1);
                false
            },
        )
        .unwrap();
    let count = calls.get();
    let evaluations = staged.report().cavity.pressure_evaluations;
    drop(staged);
    let replay = Cell::new(0usize);
    let fail = model
        .trial(
            &state,
            0.002,
            [0.25, 0.35],
            StepOptions::default(),
            WorkBudget::default(),
            || {
                let n = replay.get() + 1;
                replay.set(n);
                n >= count
            },
        )
        .unwrap_err();
    assert_eq!(fail.cause, Error::Cancelled);
    assert_eq!(fail.completed_pressure_evaluations, evaluations);
    assert_eq!(format!("{state:?}"), before);
}
