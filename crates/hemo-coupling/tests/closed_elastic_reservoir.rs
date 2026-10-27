#![cfg(feature = "elastic-cavity")]
use hemo_core::Error;
use hemo_coupling::elastic_cavity::{
    closed_reservoir::{Config, Model},
    dynamics::StepOptions,
};
use std::cell::Cell;

fn compliance() -> f64 {
    let (e, nu) = (1e6, 0.3);
    (1. + nu) * (1. - 2. * nu) / (e * (1. - nu))
}
fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} != {b} tolerance {tol}");
}

#[test]
fn closed_pressure_transient_refines_and_conserves_volume_and_energy() {
    let model = Model::new(Config::default()).unwrap();
    let cc = compliance();
    let cu = 2. * cc;
    let tau = 1e5 * cc * cu / (cc + cu);
    let equilibrium = (cc * 20. + cu * 100.) / (cc + cu);
    let exact = equilibrium + (20. - equilibrium) * (-0.2 / tau).exp();
    let mut errors = Vec::new();
    for (dt, limit) in [(0.02, 0.011), (0.01, 0.0053), (0.005, 0.0026)] {
        let mut state = model.initialize(20., 100., || false).unwrap();
        let total = state.total_volume_m3();
        let mut difference = 80.;
        for _ in 0..(0.2_f64 / dt).round() as usize {
            let staged = model
                .trial(&state, dt, StepOptions::default(), || false)
                .unwrap();
            assert!(!staged.cavity_state().is_committed());
            let r = *staged.report();
            difference /= 1. + dt / tau;
            let expected_cavity = equilibrium - cu / (cc + cu) * difference;
            let expected_reservoir = equilibrium + cc / (cc + cu) * difference;
            close(staged.cavity_state().pressure_pa(), expected_cavity, 1e-6);
            close(r.reservoir_pressure_pa, expected_reservoir, 1e-6);
            assert!(
                r.total_volume_error_m3.abs() <= 1e-12
                    && r.cavity.volume_residual_m3.abs() <= 1e-12
            );
            assert!(
                r.total_energy_residual_j.abs() <= 1e-9
                    && r.cavity.resistor_dissipation_j >= -1e-12
            );
            assert!(
                r.reservoir_backward_euler_dissipation_j >= 0.
                    && r.cavity.backward_euler_dissipation_j >= -1e-12
            );
            assert!(
                r.cavity.maximum_cell_geometric_residual_m3 <= 1e-12
                    && r.cavity.maximum_uniform_scalar_error <= 1e-9
            );
            state = staged.commit();
            close(state.total_volume_m3(), total, 1e-12);
        }
        close(state.time_s(), 0.2, 1e-12);
        let error = (state.cavity_pressure_pa() - exact).abs() / 80.;
        assert!(error < limit, "dt={dt}: {error} >= {limit}");
        errors.push(error);
    }
    assert!(errors[1] / errors[0] < 0.53 && errors[2] / errors[1] < 0.53);
}

#[test]
fn reverse_flow_equilibrium_discard_and_split_replay() {
    let model = Model::new(Config::default()).unwrap();
    let reverse_state = model.initialize(100., 20., || false).unwrap();
    let reverse = model
        .trial(&reverse_state, 0.01, StepOptions::default(), || false)
        .unwrap();
    assert!(reverse.report().cavity.inflow_m3_s < 0.);
    assert!(reverse.reservoir_volume_m3() > reverse_state.reservoir_volume_m3());
    assert!(reverse.report().cavity.resistor_dissipation_j > 0.);
    let equilibrium = model.initialize(20., 20., || false).unwrap();
    let stable = model
        .trial(&equilibrium, 0.01, StepOptions::default(), || false)
        .unwrap();
    close(
        stable.cavity_state().pressure_pa(),
        equilibrium.cavity_pressure_pa(),
        1e-8,
    );
    close(
        stable.reservoir_volume_m3(),
        equilibrium.reservoir_volume_m3(),
        1e-12,
    );
    let mut uninterrupted = model.initialize(20., 100., || false).unwrap();
    for _ in 0..4 {
        uninterrupted = model
            .trial(&uninterrupted, 0.01, StepOptions::default(), || false)
            .unwrap()
            .commit();
    }
    let mut split = model.initialize(20., 100., || false).unwrap();
    for _ in 0..2 {
        split = model
            .trial(&split, 0.01, StepOptions::default(), || false)
            .unwrap()
            .commit();
    }
    let snapshot = (
        split.time_s(),
        split.cavity_pressure_pa(),
        split.reservoir_volume_m3(),
    );
    let discarded = model
        .trial(&split, 0.01, StepOptions::default(), || false)
        .unwrap();
    assert!(!discarded.cavity_state().is_committed());
    drop(discarded);
    assert_eq!(
        (
            split.time_s(),
            split.cavity_pressure_pa(),
            split.reservoir_volume_m3()
        ),
        snapshot
    );
    for _ in 0..2 {
        split = model
            .trial(&split, 0.01, StepOptions::default(), || false)
            .unwrap()
            .commit();
    }
    assert_eq!(uninterrupted.time_s(), split.time_s());
    assert_eq!(
        uninterrupted.cavity_pressure_pa(),
        split.cavity_pressure_pa()
    );
    assert_eq!(
        uninterrupted.reservoir_volume_m3(),
        split.reservoir_volume_m3()
    );
}

#[test]
fn failures_and_cancellation_preserve_both_committed_components() {
    let model = Model::new(Config::default()).unwrap();
    let other = Model::new(Config::default()).unwrap();
    let state = model.initialize(20., 100., || false).unwrap();
    let snapshot = (
        state.time_s(),
        state.cavity_pressure_pa(),
        state.reservoir_volume_m3(),
    );
    assert!(
        other
            .trial(&state, 0.01, StepOptions::default(), || false)
            .is_err()
    );
    let limited = StepOptions {
        maximum_pressure_evaluations: 1,
        ..StepOptions::default()
    };
    let fail = model.trial(&state, 0.01, limited, || false).unwrap_err();
    assert!(matches!(
        fail.cause,
        Error::ResourceLimit("resistive cavity pressure iteration limit")
    ));
    assert_eq!(fail.completed_pressure_evaluations, 1);
    assert!(fail.last_volume_residual_m3.is_some());
    assert!(
        model
            .trial(&state, 0., StepOptions::default(), || false)
            .is_err()
    );
    let calls = Cell::new(0);
    let fail = model
        .trial(&state, 0.01, StepOptions::default(), || {
            let n = calls.get() + 1;
            calls.set(n);
            n >= 20
        })
        .unwrap_err();
    assert_eq!(fail.cause, Error::Cancelled);
    assert_eq!(
        (
            state.time_s(),
            state.cavity_pressure_pa(),
            state.reservoir_volume_m3()
        ),
        snapshot
    );
    assert!(
        Model::new(Config {
            reservoir_unstressed_volume_m3: 0.,
            ..Config::default()
        })
        .is_err()
    );
    assert!(
        Model::new(Config {
            reservoir_compliance_m3_pa: 0.,
            ..Config::default()
        })
        .is_err()
    );
    assert!(model.initialize(20., -1., || false).is_err());
    let poorly_scaled = Model::new(Config {
        reservoir_unstressed_volume_m3: 1e6,
        reservoir_compliance_m3_pa: 1e-12,
        ..Config::default()
    })
    .unwrap();
    assert!(matches!(
        poorly_scaled.initialize(20., 1., || false),
        Err(Error::InvalidInput(
            "closed reservoir initial pressure rounding"
        ))
    ));
    let tiny = Model::new(Config {
        reservoir_unstressed_volume_m3: 1e-8,
        reservoir_compliance_m3_pa: 1e-12,
        ..Config::default()
    })
    .unwrap();
    let tiny_state = tiny.initialize(0., 100., || false).unwrap();
    let error = tiny
        .trial(&tiny_state, 0.01, StepOptions::default(), || false)
        .unwrap_err();
    assert!(matches!(
        error.cause,
        Error::InvalidInput("closed reservoir candidate volume")
    ));
}

#[test]
fn cancellation_immediately_before_joint_acceptance_does_not_commit() {
    let model = Model::new(Config::default()).unwrap();
    let state = model.initialize(20., 20., || false).unwrap();
    let calls = Cell::new(0usize);
    let staged = model
        .trial(&state, 0.01, StepOptions::default(), || {
            calls.set(calls.get() + 1);
            false
        })
        .unwrap();
    let final_call = calls.get();
    drop(staged);
    let replay = Cell::new(0usize);
    let error = model
        .trial(&state, 0.01, StepOptions::default(), || {
            let n = replay.get() + 1;
            replay.set(n);
            n >= final_call
        })
        .unwrap_err();
    assert_eq!(error.cause, Error::Cancelled);
    assert_eq!(state.time_s(), 0.);
}
