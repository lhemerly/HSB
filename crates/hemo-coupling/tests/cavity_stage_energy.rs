#![cfg(feature = "elastic-cavity")]
#[allow(dead_code)]
#[path = "../examples/support/elastic_cavity_circulation.rs"]
mod fixture;
use hemo_core::Error;
use hemo_coupling::elastic_cavity::{
    dynamics::StepOptions,
    network_cavity::{Model, WorkBudget},
};
use std::cell::Cell;

fn close(a: f64, b: f64, tolerance: f64) {
    assert!(
        (a - b).abs() <= tolerance,
        "{a} != {b} with tolerance {tolerance}"
    );
}
fn energy(pressure: &[hemo_core::Pressure]) -> f64 {
    0.5 * (3.5e-7 * pressure[0].value.powi(2) + 7.5e-7 * pressure[1].value.powi(2))
}

#[test]
fn stage_work_preserves_physical_trajectory_and_closes_circuit_work() {
    let model = fixture::model();
    let mut plain = model
        .initialize(
            fixture::circulation_with_cells(0.000125, false, [0.069, 0.531], 128),
            0.1,
            || false,
        )
        .unwrap();
    let mut staged = model
        .initialize(
            fixture::circulation_with_cells(0.000125, false, [0.069, 0.531], 128),
            0.1,
            || false,
        )
        .unwrap();
    for _ in 0..32 {
        let old_energy = energy(&staged.circulation().pressures().unwrap());
        let standard = model
            .trial(
                &plain,
                0.0025,
                [0., 0.5],
                StepOptions::default(),
                WorkBudget::default(),
                || false,
            )
            .unwrap();
        let observed = model
            .trial_with_stage_energy(
                &staged,
                0.0025,
                [0., 0.5],
                StepOptions::default(),
                WorkBudget::default(),
                || false,
            )
            .unwrap();
        assert!(standard.report().stage_energy.is_none());
        let e = observed.report().stage_energy.unwrap();
        assert!(
            e.source_work_j < 0.
                && e.circuit_resistor_dissipation_j >= 0.
                && e.port_resistor_dissipation_j >= 0.
        );
        close(
            e.vessel_pressure_work_out_j,
            e.compartment_port_work_in_j + e.port_resistor_dissipation_j,
            1e-20,
        );
        let new_energy = energy(&observed.circulation().pressures().unwrap());
        close(
            new_energy - old_energy,
            e.source_work_j + e.compartment_port_work_in_j - e.circuit_resistor_dissipation_j,
            1e-15,
        );
        plain = standard.commit();
        staged = observed.commit();
        assert_eq!(format!("{plain:?}"), format!("{staged:?}"));
    }
}

#[test]
fn single_substep_source_and_resistor_work_match_independent_heun_stages() {
    let model = fixture::model();
    let old = model
        .initialize(
            fixture::circulation(0.0005, false, [0.069, 0.531]),
            0.1,
            || false,
        )
        .unwrap();
    let initial = old.circulation().pressures().unwrap();
    let ports = old.circulation().port_states().unwrap();
    let dt = 0.0005;
    let trial = model
        .trial_with_stage_energy(
            &old,
            dt,
            [0., 0.5],
            StepOptions::default(),
            WorkBudget::default(),
            || false,
        )
        .unwrap();
    assert_eq!(trial.report().network.steps, 1);
    let e = trial.report().stage_energy.unwrap();
    let source = trial.report().circulation_source_m3 / dt;
    let direct = (initial[0].value - initial[1].value) / 5e6;
    let q0 = ports
        .iter()
        .find(|p| p.compartment == 0)
        .unwrap()
        .outward_flow
        .value;
    let q1 = ports
        .iter()
        .find(|p| p.compartment == 1)
        .unwrap()
        .outward_flow
        .value;
    let p0_predict = initial[0].value + dt * (-direct + q0) / 3.5e-7;
    let p1_predict = initial[1].value + dt * (direct + q1 + source) / 7.5e-7;
    let expected_source = 0.5 * dt * source * (initial[1].value + p1_predict);
    let expected_direct = 0.5
        * dt
        * ((initial[0].value - initial[1].value).powi(2) + (p0_predict - p1_predict).powi(2))
        / 5e6;
    close(e.source_work_j, expected_source, 1e-22);
    close(e.circuit_resistor_dissipation_j, expected_direct, 1e-22);
}

#[test]
fn reverse_equilibrium_and_failures_leave_inputs_unchanged() {
    let model = fixture::model();
    for reverse in [false, true] {
        let state = model
            .initialize(
                fixture::circulation(0.00025, reverse, [0.069, 0.531]),
                0.6,
                || false,
            )
            .unwrap();
        let before = format!("{state:?}");
        let trial = model
            .trial_with_stage_energy(
                &state,
                0.002,
                [0.4, 0.7],
                StepOptions::default(),
                WorkBudget::default(),
                || false,
            )
            .unwrap();
        assert!(trial.report().cavity.inflow_m3_s < 0.);
        assert!(trial.report().stage_energy.unwrap().source_work_j > 0.);
        drop(trial);
        assert_eq!(format!("{state:?}"), before);
        let err = model
            .trial_with_stage_energy(
                &state,
                0.002,
                [0.4, 0.7],
                StepOptions::default(),
                WorkBudget {
                    maximum_network_steps: 1,
                    maximum_network_attempts: 1,
                },
                || false,
            )
            .unwrap_err();
        assert!(matches!(err.cause, Error::ResourceLimit(_)));
        assert_eq!(format!("{state:?}"), before);
        let err = model
            .trial_with_stage_energy(
                &state,
                0.002,
                [0., 0.01],
                StepOptions::default(),
                WorkBudget::default(),
                || false,
            )
            .unwrap_err();
        assert!(matches!(
            err.cause,
            Error::Numerical(_) | Error::InvalidInput(_)
        ));
        assert_eq!(format!("{state:?}"), before);
        let other = Model::new(Default::default(), 1).unwrap();
        assert!(
            other
                .trial_with_stage_energy(
                    &state,
                    0.002,
                    [0.4, 0.7],
                    StepOptions::default(),
                    WorkBudget::default(),
                    || false
                )
                .is_err()
        );
        let calls = Cell::new(0usize);
        let accepted = model
            .trial_with_stage_energy(
                &state,
                0.002,
                [0.4, 0.7],
                StepOptions::default(),
                WorkBudget::default(),
                || {
                    calls.set(calls.get() + 1);
                    false
                },
            )
            .unwrap();
        drop(accepted);
        let last = calls.get();
        let calls = Cell::new(0usize);
        let rejected = model
            .trial_with_stage_energy(
                &state,
                0.002,
                [0.4, 0.7],
                StepOptions::default(),
                WorkBudget::default(),
                || {
                    calls.set(calls.get() + 1);
                    calls.get() >= last
                },
            )
            .unwrap_err();
        assert!(matches!(rejected.cause, Error::Cancelled));
        assert_eq!(format!("{state:?}"), before);
    }
    let equal = model
        .initialize(
            fixture::circulation(0.00025, false, [0.3, 0.3]),
            0.3,
            || false,
        )
        .unwrap();
    let trial = model
        .trial_with_stage_energy(
            &equal,
            0.002,
            [0.25, 0.35],
            StepOptions::default(),
            WorkBudget::default(),
            || false,
        )
        .unwrap();
    let e = trial.report().stage_energy.unwrap();
    assert!(e.vessel_kinetic_work_out_j.abs() < 1e-24);
    assert!(
        e.source_work_j.abs() < 1e-14
            && e.circuit_resistor_dissipation_j.abs() < 1e-14
            && e.port_resistor_dissipation_j.abs() < 1e-14
    );
}
