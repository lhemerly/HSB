use hemo_core::{
    boundary::{Compliance, FlowRestriction, Resistance},
    uom::si::{pressure::pascal, time::second, volume::cubic_meter},
    *,
};
use hemo_solver_0d::{
    IntegratorOptions,
    circuit::{AsymmetricElastance, ClosedLoop, Compartment, Connection, Elastance, PressureLaw},
    comparison::{
        ActionCandidate, ActionComparisonRequest, Candidate, CandidateAction, ComparisonPlan,
        ComparisonRequest, NumericalLimits, RunOutcome, Scenario, compare, compare_actions,
        compare_actions_with_directional_transfers, compare_with_directional_transfers,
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

fn action_request(request: &ComparisonRequest) -> ActionComparisonRequest {
    ActionComparisonRequest {
        scenarios: request.scenarios.clone(),
        candidates: request
            .candidates
            .iter()
            .map(|c| ActionCandidate {
                id: c.id.clone(),
                action: CandidateAction::RestrictConnection {
                    connection_index: c.connection_index,
                    restriction: c.restriction,
                },
            })
            .collect(),
        plan: request.plan,
    }
}

#[test]
fn action_connection_comparisons_preserve_legacy_directional_results() {
    let request = fixture();
    let original = compare_with_directional_transfers(&request).unwrap();
    let extended = compare_actions_with_directional_transfers(&action_request(&request)).unwrap();
    for (a, b) in original.scenarios.iter().zip(&extended.scenarios) {
        let (RunOutcome::PassedNumericalChecks(a_base), RunOutcome::PassedNumericalChecks(b_base)) =
            (&a.baseline, &b.baseline)
        else {
            panic!("baseline should pass")
        };
        assert_eq!(a_base.trajectory.volumes_m3, b_base.trajectory.volumes_m3);
        for (a_candidate, b_candidate) in a.candidates.iter().zip(&b.candidates) {
            assert_eq!(a_candidate.candidate_id, b_candidate.candidate_id);
            match (&a_candidate.outcome, &b_candidate.outcome) {
                (RunOutcome::Failed(_), RunOutcome::Failed(_)) => {
                    assert!(a_candidate.difference.is_none() && b_candidate.difference.is_none());
                }
                (RunOutcome::PassedNumericalChecks(x), RunOutcome::PassedNumericalChecks(y)) => {
                    assert_eq!(x.trajectory.volumes_m3, y.trajectory.volumes_m3);
                    assert_eq!(
                        x.trajectory.cumulative_transfer_m3,
                        y.trajectory.cumulative_transfer_m3
                    );
                    assert_eq!(
                        x.summary.mean_connection_flow_m3_s,
                        y.summary.mean_connection_flow_m3_s
                    );
                    assert_eq!(
                        x.summary.directional.as_ref().unwrap().forward_m3_s,
                        y.summary.directional.as_ref().unwrap().forward_m3_s
                    );
                    assert_eq!(
                        x.summary.directional.as_ref().unwrap().reverse_m3_s,
                        y.summary.directional.as_ref().unwrap().reverse_m3_s
                    );
                    assert_eq!(
                        a_candidate.difference.as_ref().unwrap().final_volume_m3,
                        b_candidate.difference.as_ref().unwrap().final_volume_m3
                    );
                }
                _ => panic!("legacy and extended outcomes differ"),
            }
        }
    }
}

#[test]
fn chamber_scaling_is_scenario_relative_and_matches_independently_built_circuits() {
    let base = fixture();
    let mut scenarios = Vec::new();
    for (id, minimum, maximum) in [("low", 1e7, 2e7), ("high", 2e7, 4e7)] {
        let mut scenario = base.scenarios[0].clone();
        scenario.id = id.into();
        let mut compartments = scenario.baseline.compartments().to_vec();
        compartments[0].pressure_law = PressureLaw::Chamber {
            elastance: Elastance {
                minimum_pa_per_m3: minimum,
                maximum_pa_per_m3: maximum,
                period: Time::new::<second>(1.),
                active_fraction: 0.4,
                phase: 0.2,
            },
        };
        scenario.baseline =
            ClosedLoop::new(compartments, scenario.baseline.connections().to_vec()).unwrap();
        scenarios.push(scenario);
    }
    let request = ActionComparisonRequest {
        scenarios,
        candidates: vec![ActionCandidate {
            id: "scaled".into(),
            action: CandidateAction::ScaleChamberElastance {
                compartment_index: 0,
                minimum_multiplier: 1.5,
                maximum_multiplier: 2.,
            },
        }],
        plan: ComparisonPlan {
            cycles: 20,
            ..base.plan
        },
    };
    let report = compare_actions(&request).unwrap();
    let directional_report = compare_actions_with_directional_transfers(&request).unwrap();
    for (i, scenario) in request.scenarios.iter().enumerate() {
        let before = scenario.baseline.compartments().to_vec();
        let PressureLaw::Chamber { elastance } = before[0].pressure_law else {
            panic!("chamber")
        };
        let mut compartments = before.clone();
        compartments[0].pressure_law = PressureLaw::Chamber {
            elastance: Elastance {
                minimum_pa_per_m3: elastance.minimum_pa_per_m3 * 1.5,
                maximum_pa_per_m3: elastance.maximum_pa_per_m3 * 2.,
                ..elastance
            },
        };
        let independent =
            ClosedLoop::new(compartments, scenario.baseline.connections().to_vec()).unwrap();
        let outcome = &report.scenarios[i].candidates[0].outcome;
        let RunOutcome::PassedNumericalChecks(data) = outcome else {
            panic!("candidate did not pass its numerical checks")
        };
        let direct = independent
            .simulate_with_transfers(
                &scenario.initial_volumes,
                &data.trajectory.times_seconds,
                request.plan.integrator,
            )
            .unwrap();
        assert_eq!(data.trajectory.volumes_m3, direct.volumes_m3);
        assert_eq!(
            data.trajectory.cumulative_transfer_m3,
            direct.cumulative_transfer_m3
        );
        let RunOutcome::PassedNumericalChecks(directional) =
            &directional_report.scenarios[i].candidates[0].outcome
        else {
            panic!("directional candidate did not pass its numerical checks")
        };
        let direct_directional = independent
            .simulate_with_directional_transfers(
                &scenario.initial_volumes,
                &directional.trajectory.times_seconds,
                request.plan.integrator,
            )
            .unwrap();
        assert_eq!(
            directional.trajectory.volumes_m3,
            direct_directional.volumes_m3
        );
        let saved = directional.directional_trajectory.as_ref().unwrap();
        assert_eq!(
            saved.cumulative_forward_m3,
            direct_directional.cumulative_forward_m3
        );
        assert_eq!(
            saved.cumulative_reverse_m3,
            direct_directional.cumulative_reverse_m3
        );
        let pressures = independent
            .pressures_pa(
                *direct.times_seconds.last().unwrap(),
                direct.volumes_m3.last().unwrap(),
            )
            .unwrap();
        assert!(pressures[0] >= data.summary.sampled_pressure_range_pa[0][0]);
        assert!(pressures[0] <= data.summary.sampled_pressure_range_pa[0][1]);
        let PressureLaw::Chamber {
            elastance: still_original,
        } = scenario.baseline.compartments()[0].pressure_law
        else {
            panic!("chamber")
        };
        assert_eq!(
            still_original.minimum_pa_per_m3,
            elastance.minimum_pa_per_m3
        );
        assert_eq!(
            still_original.maximum_pa_per_m3,
            elastance.maximum_pa_per_m3
        );
        assert_eq!(
            scenario.initial_volumes,
            report.request.scenarios[i].initial_volumes
        );
        let RunOutcome::PassedNumericalChecks(baseline) = &report.scenarios[i].baseline else {
            panic!("baseline did not pass its numerical checks")
        };
        let delta = report.scenarios[i].candidates[0]
            .difference
            .as_ref()
            .unwrap();
        assert_eq!(
            delta.final_volume_m3[0],
            data.summary.final_volume_m3[0] - baseline.summary.final_volume_m3[0]
        );
    }
}

#[test]
fn chamber_scaling_rejects_invalid_actions_without_mutating_or_blocking_others() {
    let base = fixture();
    let mut scenario = base.scenarios[0].clone();
    let mut compartments = scenario.baseline.compartments().to_vec();
    compartments[0].pressure_law = PressureLaw::Chamber {
        elastance: Elastance {
            minimum_pa_per_m3: 1e7,
            maximum_pa_per_m3: 2e7,
            period: Time::new::<second>(1.),
            active_fraction: 0.4,
            phase: 0.,
        },
    };
    scenario.baseline =
        ClosedLoop::new(compartments, scenario.baseline.connections().to_vec()).unwrap();
    let changes = [
        ("valid", 0, 1., 1.),
        ("bad_index", 99, 1., 1.),
        ("vascular", 1, 1., 1.),
        ("zero", 0, 0., 1.),
        ("negative", 0, 1., -1.),
        ("nan", 0, f64::NAN, 1.),
        ("infinite", 0, 1., f64::INFINITY),
        ("overflow", 0, 1., f64::MAX),
        ("inverted", 0, 3., 1.),
    ];
    let request = ActionComparisonRequest {
        scenarios: vec![scenario],
        candidates: changes
            .into_iter()
            .map(|(id, index, minimum, maximum)| ActionCandidate {
                id: id.into(),
                action: CandidateAction::ScaleChamberElastance {
                    compartment_index: index,
                    minimum_multiplier: minimum,
                    maximum_multiplier: maximum,
                },
            })
            .collect(),
        plan: base.plan,
    };
    let report = compare_actions(&request).unwrap();
    let results = &report.scenarios[0].candidates;
    assert!(!matches!(results[0].outcome, RunOutcome::Failed(_)));
    for candidate in &results[1..] {
        assert!(
            matches!(candidate.outcome, RunOutcome::Failed(_)),
            "{}",
            candidate.candidate_id
        );
        assert!(candidate.difference.is_none());
    }
    let PressureLaw::Chamber { elastance } =
        request.scenarios[0].baseline.compartments()[0].pressure_law
    else {
        panic!("chamber")
    };
    assert_eq!(elastance.minimum_pa_per_m3, 1e7);
    assert_eq!(elastance.maximum_pa_per_m3, 2e7);
    let mut tiny = request.scenarios[0].baseline.compartments().to_vec();
    tiny[0].pressure_law = PressureLaw::Chamber {
        elastance: Elastance {
            minimum_pa_per_m3: f64::MIN_POSITIVE,
            maximum_pa_per_m3: f64::MIN_POSITIVE,
            ..elastance
        },
    };
    let tiny = ClosedLoop::new(tiny, request.scenarios[0].baseline.connections().to_vec()).unwrap();
    assert!(
        tiny.with_scaled_chamber_elastance(0, f64::MIN_POSITIVE, f64::MIN_POSITIVE)
            .is_err()
    );

    let mut rejected = request;
    rejected.plan.limits.maximum_periodic_volume_difference = 0.;
    let report = compare_actions(&rejected).unwrap();
    assert!(matches!(
        report.scenarios[0].baseline,
        RunOutcome::RejectedNumerically(_)
    ));
    assert!(
        report.scenarios[0]
            .candidates
            .iter()
            .all(|candidate| candidate.difference.is_none())
    );
}

#[test]
fn constant_elastance_candidate_matches_two_compartment_analytic_solution() {
    let chamber = Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(0.),
        pressure_law: PressureLaw::Chamber {
            elastance: Elastance {
                minimum_pa_per_m3: 2e6,
                maximum_pa_per_m3: 2e6,
                period: Time::new::<second>(1.),
                active_fraction: 0.4,
                phase: 0.,
            },
        },
    };
    let vascular = Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(0.),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(1e-6).unwrap(),
            reference_pressure: Pressure::new::<pascal>(0.),
        },
    };
    let resistance = 1e7;
    let model = ClosedLoop::new(
        vec![chamber, vascular],
        vec![Connection {
            from: 0,
            to: 1,
            forward_resistance: Resistance::from_si(resistance).unwrap(),
            reverse_resistance: Resistance::from_si(resistance).unwrap(),
        }],
    )
    .unwrap();
    let request = ActionComparisonRequest {
        scenarios: vec![Scenario {
            id: "analytical".into(),
            baseline: model,
            initial_volumes: [4e-4, 2e-4]
                .into_iter()
                .map(Volume::new::<cubic_meter>)
                .collect(),
        }],
        candidates: vec![
            ActionCandidate {
                id: "stiffer".into(),
                action: CandidateAction::ScaleChamberElastance {
                    compartment_index: 0,
                    minimum_multiplier: 1.5,
                    maximum_multiplier: 1.5,
                },
            },
            ActionCandidate {
                id: "more-compliant".into(),
                action: CandidateAction::ScaleVascularCompliance {
                    compartment_index: 1,
                    multiplier: 2.,
                },
            },
        ],
        plan: ComparisonPlan {
            period_s: 1.,
            cycles: 10,
            samples_per_cycle: 20,
            integrator: IntegratorOptions {
                absolute_tolerance: 1e-15,
                relative_tolerance: 1e-10,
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
    };
    let report = compare_actions(&request).unwrap();
    for (outcome, e1, e2) in [
        (&report.scenarios[0].baseline, 2e6, 1e6),
        (&report.scenarios[0].candidates[0].outcome, 3e6, 1e6),
        (&report.scenarios[0].candidates[1].outcome, 2e6, 0.5e6),
    ] {
        let RunOutcome::PassedNumericalChecks(data) = outcome else {
            panic!("analytical case did not pass numerical checks")
        };
        let initial = 4e-4;
        let total = 6e-4;
        let equilibrium = total * e2 / (e1 + e2);
        for ((&t, volumes), transfers) in data
            .trajectory
            .times_seconds
            .iter()
            .zip(&data.trajectory.volumes_m3)
            .zip(&data.trajectory.cumulative_transfer_m3)
        {
            let expected =
                equilibrium + (initial - equilibrium) * f64::exp(-(e1 + e2) * t / resistance);
            assert!((volumes[0] - expected).abs() < 2e-12);
            assert!((volumes[1] - (total - expected)).abs() < 2e-12);
            assert!((transfers[0] - (initial - expected)).abs() < 2e-12);
        }
    }
}

#[test]
fn vascular_compliance_actions_preserve_baselines_and_isolate_invalid_candidates() {
    let mut base = fixture();
    let mut compartments = base.scenarios[0].baseline.compartments().to_vec();
    compartments[0].pressure_law = PressureLaw::Vascular {
        compliance: Compliance::from_si(1e-8).unwrap(),
        reference_pressure: Pressure::new::<pascal>(42.),
    };
    compartments[1].pressure_law = PressureLaw::Chamber {
        elastance: Elastance {
            minimum_pa_per_m3: 1e7,
            maximum_pa_per_m3: 1e7,
            period: Time::new::<second>(1.),
            active_fraction: 0.4,
            phase: 0.,
        },
    };
    base.scenarios[0].baseline = ClosedLoop::new(
        compartments,
        base.scenarios[0].baseline.connections().to_vec(),
    )
    .unwrap();
    let model = &base.scenarios[0].baseline;
    let candidate = model.with_scaled_vascular_compliance(0, 2.).unwrap();
    let PressureLaw::Vascular {
        compliance: original,
        reference_pressure,
    } = model.compartments()[0].pressure_law
    else {
        panic!("vascular")
    };
    let PressureLaw::Vascular {
        compliance: changed,
        reference_pressure: retained,
    } = candidate.compartments()[0].pressure_law
    else {
        panic!("vascular")
    };
    assert_eq!(changed.si(), original.si() * 2.);
    assert_eq!(retained.value, reference_pressure.value);
    assert_eq!(
        candidate.compartments()[0].unstressed_volume,
        model.compartments()[0].unstressed_volume
    );
    assert_eq!(model.compartments()[0].pressure_pa(0., 2e-4), 10042.);
    assert_eq!(candidate.compartments()[0].pressure_pa(0., 2e-4), 5042.);
    for factor in [0., -1., f64::NAN, f64::INFINITY] {
        assert!(model.with_scaled_vascular_compliance(0, factor).is_err());
    }
    assert!(model.with_scaled_vascular_compliance(1, 2.).is_err());
    assert!(model.with_scaled_vascular_compliance(99, 2.).is_err());
    let mut tiny = model.compartments().to_vec();
    tiny[0].pressure_law = PressureLaw::Vascular {
        compliance: Compliance::from_si(f64::MIN_POSITIVE).unwrap(),
        reference_pressure,
    };
    let tiny = ClosedLoop::new(tiny, model.connections().to_vec()).unwrap();
    assert!(
        tiny.with_scaled_vascular_compliance(0, f64::MIN_POSITIVE)
            .is_err()
    );
    let mut huge = model.compartments().to_vec();
    huge[0].pressure_law = PressureLaw::Vascular {
        compliance: Compliance::from_si(1e100).unwrap(),
        reference_pressure,
    };
    let huge = ClosedLoop::new(huge, model.connections().to_vec()).unwrap();
    assert!(huge.with_scaled_vascular_compliance(0, f64::MAX).is_err());
    let request = ActionComparisonRequest {
        scenarios: base.scenarios.clone(),
        candidates: vec![
            ActionCandidate {
                id: "valid".into(),
                action: CandidateAction::ScaleVascularCompliance {
                    compartment_index: 0,
                    multiplier: 2.,
                },
            },
            ActionCandidate {
                id: "wrong-kind".into(),
                action: CandidateAction::ScaleVascularCompliance {
                    compartment_index: 1,
                    multiplier: 2.,
                },
            },
            ActionCandidate {
                id: "bad-index".into(),
                action: CandidateAction::ScaleVascularCompliance {
                    compartment_index: 99,
                    multiplier: 1.,
                },
            },
        ],
        plan: base.plan,
    };
    let report = compare_actions(&request).unwrap();
    assert!(!matches!(
        report.scenarios[0].candidates[0].outcome,
        RunOutcome::Failed(_)
    ));
    for row in &report.scenarios[0].candidates[1..] {
        assert!(matches!(row.outcome, RunOutcome::Failed(_)));
        assert!(row.difference.is_none());
    }
    let PressureLaw::Vascular {
        compliance: unchanged,
        ..
    } = request.scenarios[0].baseline.compartments()[0].pressure_law
    else {
        panic!("vascular")
    };
    assert_eq!(unchanged.si(), original.si());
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
    let mut compartments = request.scenarios[0].baseline.compartments().to_vec();
    compartments[0].pressure_law = PressureLaw::AsymmetricChamber {
        elastance: AsymmetricElastance {
            minimum_pa_per_m3: 1e7,
            maximum_pa_per_m3: 1e8,
            period: Time::new::<second>(0.8),
            start_seconds: 0.1,
            contraction_seconds: 0.1,
            relaxation_seconds: 0.3,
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
