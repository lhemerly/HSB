use hemo_core::{
    boundary::{Compliance, FlowRestriction, Resistance},
    uom::si::{pressure::pascal, time::second, volume::cubic_meter},
    *,
};
use hemo_solver_0d::{
    IntegratorOptions,
    circuit::{ClosedLoop, Compartment, Connection, Elastance, PressureLaw},
    comparison::{
        Candidate, ComparisonPlan, ComparisonRequest, NumericalLimits, RunOutcome, Scenario,
        compare, compare_with_directional_transfers,
    },
};

fn fixture() -> ComparisonRequest {
    let c = Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(1e-4),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(1e-8).unwrap(),
            reference_pressure: Pressure::new::<pascal>(0.),
        },
    };
    let link = |from, to| Connection {
        from,
        to,
        forward_resistance: Resistance::from_si(1e8).unwrap(),
        reverse_resistance: Resistance::from_si(1e8).unwrap(),
    };
    let model = ClosedLoop::new(vec![c; 3], vec![link(0, 1), link(1, 2), link(2, 0)]).unwrap();
    let initial = [3e-4, 1e-4, 2e-4]
        .into_iter()
        .map(Volume::new::<cubic_meter>)
        .collect();
    ComparisonRequest {
        scenarios: vec![Scenario {
            id: "first".into(),
            baseline: model,
            initial_volumes: initial,
        }],
        candidates: vec![
            Candidate {
                id: "invalid".into(),
                connection_index: 99,
                restriction: FlowRestriction::Closed,
            },
            Candidate {
                id: "partial".into(),
                connection_index: 2,
                restriction: FlowRestriction::ResistanceMultiplier(4.),
            },
            Candidate {
                id: "closed".into(),
                connection_index: 2,
                restriction: FlowRestriction::Closed,
            },
        ],
        plan: ComparisonPlan {
            period_s: 1.,
            cycles: 5,
            samples_per_cycle: 20,
            integrator: IntegratorOptions {
                absolute_tolerance: 1e-15,
                relative_tolerance: 1e-9,
                ..Default::default()
            },
            limits: NumericalLimits {
                maximum_relative_volume_drift: 1e-9,
                maximum_periodic_volume_difference: 0.1,
                periodic_volume_floor_m3: 1e-6,
                node_balance_absolute_m3: 1e-13,
                node_balance_relative: 1e-10,
            },
        },
    }
}

#[test]
fn directional_comparison_preserves_edge_mapping_and_failure_isolation() {
    let mut request = fixture();
    request.candidates[2].connection_index = 1;
    let report = compare_with_directional_transfers(&request).unwrap();
    let scenario = &report.scenarios[0];
    let RunOutcome::PassedNumericalChecks(baseline) = &scenario.baseline else {
        panic!("baseline should pass")
    };
    let RunOutcome::PassedNumericalChecks(closed) = &scenario.candidates[2].outcome else {
        panic!("closed candidate should pass")
    };
    assert!(matches!(
        scenario.candidates[0].outcome,
        RunOutcome::Failed(_)
    ));
    assert!(scenario.candidates[0].difference.is_none());
    let d = baseline.summary.directional.as_ref().unwrap();
    assert!(d.reverse_m3_s[2] > 0.);
    for i in 0..3 {
        assert!(
            (d.forward_m3_s[i] - d.reverse_m3_s[i] - baseline.summary.mean_connection_flow_m3_s[i])
                .abs()
                < 1e-17
        );
    }
    let c = closed.summary.directional.as_ref().unwrap();
    assert_eq!(c.forward_m3_s[1], 0.);
    assert_eq!(c.reverse_m3_s[1], 0.);
    let trace = closed.directional_trajectory.as_ref().unwrap();
    assert_eq!(trace.cumulative_forward_m3[0].len(), 2);
    let last = closed.trajectory.times_seconds.len() - 1;
    let first = last - request.plan.samples_per_cycle;
    let period = closed.summary.cycle_end_s - closed.summary.cycle_start_s;
    assert!(
        (c.forward_m3_s[2]
            - (trace.cumulative_forward_m3[last][1] - trace.cumulative_forward_m3[first][1])
                / period)
            .abs()
            < 1e-17
    );
    let delta = scenario.candidates[2]
        .difference
        .as_ref()
        .unwrap()
        .directional
        .as_ref()
        .unwrap();
    assert_eq!(delta.forward_m3_s[1], -d.forward_m3_s[1]);
    assert_eq!(delta.reverse_m3_s[1], -d.reverse_m3_s[1]);
    request.plan.limits.maximum_periodic_volume_difference = 0.;
    let rejected = compare_with_directional_transfers(&request).unwrap();
    assert!(matches!(
        rejected.scenarios[0].baseline,
        RunOutcome::RejectedNumerically(_)
    ));
    assert!(
        rejected.scenarios[0]
            .candidates
            .iter()
            .all(|c| c.difference.is_none())
    );
}

#[test]
fn comparisons_isolate_invalid_candidates_and_preserve_baseline() {
    let request = fixture();
    let initial = request.scenarios[0].initial_volumes.clone();
    let report = compare(&request).unwrap();
    let scenario = &report.scenarios[0];
    let RunOutcome::PassedNumericalChecks(baseline) = &scenario.baseline else {
        panic!("baseline should pass")
    };
    assert_eq!(
        scenario
            .candidates
            .iter()
            .map(|c| c.candidate_id.as_str())
            .collect::<Vec<_>>(),
        vec!["invalid", "partial", "closed"]
    );
    assert!(matches!(
        scenario.candidates[0].outcome,
        RunOutcome::Failed(Error::InvalidInput(_))
    ));
    assert!(scenario.candidates[0].difference.is_none());
    let RunOutcome::PassedNumericalChecks(partial) = &scenario.candidates[1].outcome else {
        panic!("partial should pass")
    };
    let RunOutcome::PassedNumericalChecks(closed) = &scenario.candidates[2].outcome else {
        panic!("closed should pass")
    };
    assert!(baseline.summary.mean_connection_flow_m3_s[2] < 0.);
    assert_eq!(closed.summary.mean_connection_flow_m3_s[2], 0.);
    assert_eq!(closed.trajectory.cumulative_transfer_m3[0].len(), 2);
    let delta = scenario.candidates[1].difference.as_ref().unwrap();
    for i in 0..3 {
        assert_eq!(
            delta.mean_connection_flow_m3_s[i],
            partial.summary.mean_connection_flow_m3_s[i]
                - baseline.summary.mean_connection_flow_m3_s[i]
        );
    }
    assert_eq!(request.scenarios[0].baseline.connections().len(), 3);
    assert_eq!(request.scenarios[0].initial_volumes, initial);
    assert_eq!(report.request.scenarios[0].initial_volumes, initial);
}

#[test]
fn rejection_and_solver_failure_never_produce_candidate_differences() {
    let mut request = fixture();
    request.plan.limits.maximum_periodic_volume_difference = 0.;
    let report = compare(&request).unwrap();
    assert!(matches!(
        report.scenarios[0].baseline,
        RunOutcome::RejectedNumerically(_)
    ));
    assert!(
        report.scenarios[0]
            .candidates
            .iter()
            .all(|c| c.difference.is_none())
    );
    request.plan.integrator.maximum_attempts = 1;
    let failed = compare(&request).unwrap();
    assert!(matches!(
        failed.scenarios[0].baseline,
        RunOutcome::Failed(Error::ResourceLimit(_))
    ));
    assert!(
        failed.scenarios[0]
            .candidates
            .iter()
            .all(|c| c.difference.is_none())
    );
}

#[test]
fn invalid_topology_period_and_budgets_reject_the_whole_request() {
    let mut request = fixture();
    let mut other = request.scenarios[0].clone();
    other.id = "second".into();
    let mut edges = other.baseline.connections().to_vec();
    edges.swap(0, 1);
    other.baseline = ClosedLoop::new(other.baseline.compartments().to_vec(), edges).unwrap();
    request.scenarios.push(other);
    assert!(compare(&request).is_err());
    let mut request = fixture();
    let mut compartments = request.scenarios[0].baseline.compartments().to_vec();
    compartments[0].pressure_law = PressureLaw::Chamber {
        elastance: Elastance {
            minimum_pa_per_m3: 1e7,
            maximum_pa_per_m3: 1e8,
            period: Time::new::<second>(0.8),
            active_fraction: 0.4,
            phase: 0.,
        },
    };
    request.scenarios[0].baseline = ClosedLoop::new(
        compartments,
        request.scenarios[0].baseline.connections().to_vec(),
    )
    .unwrap();
    assert!(compare(&request).is_err());
    let mut request = fixture();
    request.plan.integrator.maximum_attempts = 50_000_001;
    assert!(compare(&request).is_err());
    let mut request = fixture();
    request.candidates[1].id = request.candidates[0].id.clone();
    assert!(compare(&request).is_err());
}
