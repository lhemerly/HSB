#![cfg(feature = "elastic-cavity")]
use hemo_core::Error;
use hemo_coupling::elastic_cavity::dynamics::{Model, ModelConfig, StepOptions};
use std::cell::Cell;

fn compliance() -> f64 {
    let (e, nu) = (1e6, 0.3);
    (1. + nu) * (1. - 2. * nu) / (e * (1. - nu))
}
fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} != {b} tolerance {tol}");
}

#[test]
fn pressure_transient_refines_toward_independent_rc_reference() {
    let model = Model::new(ModelConfig::default()).unwrap();
    let tau = 1e5 * compliance();
    let exact = 100. - 80. * (-0.2 / tau).exp();
    let mut errors = Vec::new();
    for (dt, limit) in [(0.02, 0.026), (0.01, 0.013), (0.005, 0.0066)] {
        let mut state = model.initialize(20., || false).unwrap();
        let mut reference = 20.;
        for _ in 0..(0.2_f64 / dt).round() as usize {
            let staged = model
                .trial(&state, 100., dt, StepOptions::default(), || false)
                .unwrap();
            assert!(!staged.state().is_committed());
            let r = *staged.report();
            reference = (reference + (dt / tau) * 100.) / (1. + dt / tau);
            close(staged.state().pressure_pa(), reference, 1e-6);
            assert!(
                r.volume_residual_m3.abs() <= 1e-12
                    && r.maximum_cell_geometric_residual_m3 <= 1e-12
            );
            assert!(r.wall_resistor_residual_m3.abs() <= 1e-12);
            close(r.inlet_outward_volume_m3, -r.wall_swept_volume_m3, 1e-15);
            assert!(r.maximum_uniform_scalar_error <= 1e-9 && r.energy_residual_j.abs() <= 1e-9);
            assert!(r.resistor_dissipation_j >= -1e-12 && r.backward_euler_dissipation_j >= -1e-12);
            state = staged.commit();
            assert!(state.is_committed());
        }
        close(state.time_s(), 0.2, 1e-12);
        let error = (state.pressure_pa() - exact).abs() / 80.;
        assert!(error < limit, "dt={dt}: {error} >= {limit}");
        errors.push(error);
    }
    assert!(errors[1] / errors[0] < 0.55 && errors[2] / errors[1] < 0.55);
}

#[test]
fn reverse_flow_equilibrium_and_split_replay_are_consistent() {
    let model = Model::new(ModelConfig::default()).unwrap();
    let start = model.initialize(100., || false).unwrap();
    let reverse = model
        .trial(&start, 20., 0.01, StepOptions::default(), || false)
        .unwrap();
    assert!(reverse.report().inflow_m3_s < 0. && reverse.report().cavity_volume_change_m3 < 0.);
    assert!(
        reverse.report().resistor_dissipation_j > 0.
            && reverse.report().backward_euler_dissipation_j >= 0.
    );
    let equilibrium = model
        .trial(&start, 100., 0.01, StepOptions::default(), || false)
        .unwrap();
    close(equilibrium.report().inflow_m3_s, 0., 1e-15);
    close(
        equilibrium.state().pressure_pa(),
        start.pressure_pa(),
        1e-12,
    );
    close(equilibrium.state().volume_m3(), start.volume_m3(), 1e-12);
    let mut first = model.initialize(20., || false).unwrap();
    for _ in 0..4 {
        first = model
            .trial(&first, 100., 0.01, StepOptions::default(), || false)
            .unwrap()
            .commit();
    }
    let mut split = model.initialize(20., || false).unwrap();
    for _ in 0..2 {
        split = model
            .trial(&split, 100., 0.01, StepOptions::default(), || false)
            .unwrap()
            .commit();
    }
    let saved = (split.time_s(), split.pressure_pa(), split.volume_m3());
    let discarded = model
        .trial(&split, 100., 0.01, StepOptions::default(), || false)
        .unwrap();
    assert!(
        model
            .trial(
                discarded.state(),
                100.,
                0.01,
                StepOptions::default(),
                || false
            )
            .is_err()
    );
    drop(discarded);
    assert_eq!(
        (split.time_s(), split.pressure_pa(), split.volume_m3()),
        saved
    );
    for _ in 0..2 {
        split = model
            .trial(&split, 100., 0.01, StepOptions::default(), || false)
            .unwrap()
            .commit();
    }
    assert_eq!(first.time_s(), split.time_s());
    assert_eq!(first.pressure_pa(), split.pressure_pa());
    assert_eq!(first.volume_m3(), split.volume_m3());
}

#[test]
fn failures_cancel_or_reject_without_mutating_committed_state() {
    let model = Model::new(ModelConfig::default()).unwrap();
    let other = Model::new(ModelConfig::default()).unwrap();
    let state = model.initialize(20., || false).unwrap();
    let snapshot = (state.time_s(), state.pressure_pa(), state.volume_m3());
    assert!(
        other
            .trial(&state, 100., 0.01, StepOptions::default(), || false)
            .is_err()
    );
    let too_few = StepOptions {
        maximum_pressure_evaluations: 1,
        ..StepOptions::default()
    };
    let failure = model
        .trial(&state, 100., 0.01, too_few, || false)
        .unwrap_err();
    assert!(matches!(
        failure.cause,
        Error::ResourceLimit("resistive cavity pressure iteration limit")
    ));
    assert_eq!(failure.completed_pressure_evaluations, 1);
    assert!(failure.last_volume_residual_m3.is_some());
    assert!(
        model
            .trial(&state, -1., 0.01, StepOptions::default(), || false)
            .is_err()
    );
    assert!(
        model
            .trial(&state, 100., 0., StepOptions::default(), || false)
            .is_err()
    );
    let calls = Cell::new(0);
    let cancelled = model
        .trial(&state, 100., 0.01, StepOptions::default(), || {
            let n = calls.get() + 1;
            calls.set(n);
            n >= 20
        })
        .unwrap_err();
    assert_eq!(cancelled.cause, Error::Cancelled);
    assert_eq!(
        (state.time_s(), state.pressure_pa(), state.volume_m3()),
        snapshot
    );
    assert!(
        Model::new(ModelConfig {
            inlet_resistance_pa_s_m3: 0.,
            ..ModelConfig::default()
        })
        .is_err()
    );
}

#[test]
fn cancellation_at_final_acceptance_preserves_committed_state() {
    let model = Model::new(ModelConfig::default()).unwrap();
    let state = model.initialize(20., || false).unwrap();
    let count = Cell::new(0usize);
    let probe = model
        .trial(&state, 20., 0.01, StepOptions::default(), || {
            count.set(count.get() + 1);
            false
        })
        .unwrap();
    let final_call = count.get();
    assert!(!probe.state().is_committed());
    drop(probe);
    let replay = Cell::new(0usize);
    let err = model
        .trial(&state, 20., 0.01, StepOptions::default(), || {
            let n = replay.get() + 1;
            replay.set(n);
            n >= final_call
        })
        .unwrap_err();
    assert_eq!(err.cause, Error::Cancelled);
    assert_eq!(err.completed_pressure_evaluations, 1);
    assert!(state.is_committed());
    close(state.time_s(), 0., 0.);
}
