use hemo_research::{
    Manifest, run_bundle,
    sensitivity::{Selection, analyze, analyze_bundle},
};
use serde_json::{Value, json};
use std::fs;

fn manifest() -> Manifest {
    Manifest::parse(include_bytes!(
        "../../../examples/synthetic-circuit-manifest.json"
    ))
    .unwrap()
}
fn selection() -> Selection {
    serde_json::from_slice(include_bytes!(
        "../../../examples/synthetic-circuit-sensitivity.json"
    ))
    .unwrap()
}
fn action_manifest() -> hemo_research::ActionManifest {
    let mut value = serde_json::to_value(manifest()).unwrap();
    value["schema_version"] = json!(2);
    for candidate in value["candidates"].as_array_mut().unwrap() {
        let original = candidate.clone();
        *candidate = json!({"id":original["id"],"action":{
            "kind":"restrict_connection","connection_index":original["connection_index"],
            "restriction":original["restriction"]
        }});
    }
    serde_json::from_value(value).unwrap()
}
fn summary(x: f64) -> Value {
    json!({"status":"passed_numerical_checks","data":{"checks":{"passed":true},
       "summary":{"cycle_start_s":399.2,"cycle_end_s":400.,"mean_connection_flow_m3_s":vec![x;9],"sampled_pressure_range_pa":vec![[x,x+1.];8],"final_volume_m3":vec![0.0001+x*0.000001;8]}}})
}

#[test]
fn pressure_volume_metric_uses_final_cycle_and_exposes_open_path() {
    let m = manifest();
    let mut input = report(&m);
    let samples = m.plan.samples_per_cycle;
    let start = (m.plan.cycles - 2) as f64 * m.plan.period_s;
    let mut times = vec![0.];
    times.extend((0..=2 * samples).map(|i| start + i as f64 * m.plan.period_s / samples as f64));
    for scenario in input["scenarios"].as_array_mut().unwrap() {
        let volumes: Vec<_> = (0..times.len())
            .map(|i| {
                let mut row = vec![0.0001; 8];
                row[0] += i as f64 * 1e-9;
                row
            })
            .collect();
        let trajectory = json!({"times_seconds":times,"volumes_m3":volumes});
        scenario["baseline"]["data"]["trajectory"] = trajectory.clone();
        for candidate in scenario["candidates"].as_array_mut().unwrap() {
            candidate["outcome"]["data"]["trajectory"] = trajectory.clone();
        }
    }
    let s: Selection = serde_json::from_value(json!({"schema_version":1,"metrics":[
        {"id":"lv","kind":"sampled_pressure_volume_work","index":0,"pressure_reference_pa":0.}
    ]}))
    .unwrap();
    let out = analyze(&m, &input, &s).unwrap();
    let pair = &out["candidates"][0]["metrics"][0]["scenario_pairs"][0];
    assert_eq!(out["candidates"][0]["metrics"][0]["unit"], "J");
    assert_eq!(pair["sample_count"], samples + 1);
    let dv = pair["baseline_volume_change_m3"].as_f64().unwrap();
    assert!((dv - samples as f64 * 1e-9).abs() < 1e-16);
    let mut shifted = s.clone();
    shifted.metrics[0].pressure_reference_pa = Some(1000.);
    let changed = analyze(&m, &input, &shifted).unwrap();
    let b0 = pair["baseline"].as_f64().unwrap();
    let b1 = changed["candidates"][0]["metrics"][0]["scenario_pairs"][0]["baseline"]
        .as_f64()
        .unwrap();
    assert!((b1 - b0 - 1000. * dv).abs() < 1e-12);
    let mut missing_reference = s.clone();
    missing_reference.metrics[0].pressure_reference_pa = None;
    assert!(analyze(&m, &input, &missing_reference).is_err());
    input["scenarios"][0]["baseline"]["data"]["trajectory"]["times_seconds"][samples + 1] =
        json!(0.);
    assert!(analyze(&m, &input, &s).is_err());
}

#[test]
fn action_pressure_volume_analysis_uses_the_changed_chamber_law() {
    let m = manifest();
    let mut actions = action_manifest();
    actions.candidates[0].action = hemo_research::ActionInput::ScaleChamberElastance {
        compartment_index: 0,
        minimum_multiplier: 2.,
        maximum_multiplier: 2.,
    };
    let mut input = report(&m);
    let samples = m.plan.samples_per_cycle;
    let start = (m.plan.cycles - 2) as f64 * m.plan.period_s;
    let mut times = vec![0.];
    times.extend((0..=2 * samples).map(|i| start + i as f64 * m.plan.period_s / samples as f64));
    for scenario in input["scenarios"].as_array_mut().unwrap() {
        let volumes: Vec<_> = (0..times.len())
            .map(|i| {
                let mut row = vec![0.0001; 8];
                row[0] += i as f64 * 1e-9;
                row
            })
            .collect();
        let trajectory = json!({"times_seconds":times,"volumes_m3":volumes});
        scenario["baseline"]["data"]["trajectory"] = trajectory.clone();
        for candidate in scenario["candidates"].as_array_mut().unwrap() {
            candidate["outcome"]["data"]["trajectory"] = trajectory.clone();
        }
    }
    let selection: Selection = serde_json::from_value(json!({"schema_version":1,"metrics":[
        {"id":"work","kind":"sampled_pressure_volume_work","index":0,"pressure_reference_pa":0.0}
    ]}))
    .unwrap();
    let output = hemo_research::sensitivity::analyze_actions(&actions, &input, &selection).unwrap();
    let pair = &output["candidates"][0]["metrics"][0]["scenario_pairs"][0];
    let baseline = pair["baseline"].as_f64().unwrap();
    let candidate = pair["candidate"].as_f64().unwrap();
    assert!(baseline.abs() > 1e-12);
    assert!((candidate - 2. * baseline).abs() < 1e-12);
    let restricted = &output["candidates"][1]["metrics"][0]["scenario_pairs"][0];
    assert!(
        (restricted["candidate"].as_f64().unwrap() - restricted["baseline"].as_f64().unwrap())
            .abs()
            < 1e-12
    );
}

#[test]
fn action_pressure_volume_analysis_uses_changed_vascular_compliance() {
    let m = manifest();
    let mut actions = action_manifest();
    actions.candidates[0].action = hemo_research::ActionInput::ScaleVascularCompliance {
        compartment_index: 1,
        multiplier: 2.,
    };
    let mut input = report(&m);
    let samples = m.plan.samples_per_cycle;
    let start = (m.plan.cycles - 2) as f64 * m.plan.period_s;
    let mut times = vec![0.];
    times.extend((0..=2 * samples).map(|i| start + i as f64 * m.plan.period_s / samples as f64));
    for scenario in input["scenarios"].as_array_mut().unwrap() {
        let volumes: Vec<_> = (0..times.len())
            .map(|i| {
                let mut row = vec![0.0001; 8];
                row[1] = 0.0008 + i as f64 * 1e-9;
                row
            })
            .collect();
        let trajectory = json!({"times_seconds":times,"volumes_m3":volumes});
        scenario["baseline"]["data"]["trajectory"] = trajectory.clone();
        for candidate in scenario["candidates"].as_array_mut().unwrap() {
            candidate["outcome"]["data"]["trajectory"] = trajectory.clone();
        }
    }
    let selection: Selection = serde_json::from_value(json!({"schema_version":1,"metrics":[
        {"id":"vascular-work","kind":"sampled_pressure_volume_work","index":1,"pressure_reference_pa":0.0}
    ]})).unwrap();
    let output = hemo_research::sensitivity::analyze_actions(&actions, &input, &selection).unwrap();
    let pair = &output["candidates"][0]["metrics"][0]["scenario_pairs"][0];
    let baseline = pair["baseline"].as_f64().unwrap();
    let candidate = pair["candidate"].as_f64().unwrap();
    assert!(baseline.abs() > 1e-12);
    assert!((candidate - 0.5 * baseline).abs() < 1e-12);
}

#[test]
fn sampled_mean_pressure_integrates_cycle_and_uses_action_pressure_laws() {
    let m = manifest();
    let mut actions = action_manifest();
    actions.candidates[0].action = hemo_research::ActionInput::ScaleVascularCompliance {
        compartment_index: 1,
        multiplier: 2.,
    };
    actions.candidates[1].action = hemo_research::ActionInput::ScaleChamberElastance {
        compartment_index: 0,
        minimum_multiplier: 2.,
        maximum_multiplier: 2.,
    };
    let mut input = report(&m);
    let samples = m.plan.samples_per_cycle;
    let start = (m.plan.cycles - 2) as f64 * m.plan.period_s;
    let mut times = vec![0.];
    times.extend((0..=2 * samples).map(|i| start + i as f64 * m.plan.period_s / samples as f64));
    let volumes: Vec<_> = (0..times.len())
        .map(|i| {
            let mut row = vec![0.0001; 8];
            row[1] = 0.0008 + i as f64 * 1e-9;
            row
        })
        .collect();
    let trajectory = json!({"times_seconds": times, "volumes_m3": volumes});
    for scenario in input["scenarios"].as_array_mut().unwrap() {
        scenario["baseline"]["data"]["trajectory"] = trajectory.clone();
        for candidate in scenario["candidates"].as_array_mut().unwrap() {
            candidate["outcome"]["data"]["trajectory"] = trajectory.clone();
        }
    }
    let selection: Selection = serde_json::from_value(json!({"schema_version":1,"metrics":[
        {"id":"vascular","kind":"sampled_mean_pressure","index":1},
        {"id":"chamber","kind":"sampled_mean_pressure","index":0}
    ]}))
    .unwrap();
    let output = hemo_research::sensitivity::analyze_actions(&actions, &input, &selection).unwrap();
    let pair = &output["candidates"][0]["metrics"][0]["scenario_pairs"][0];
    // The vascular pressure law is affine in volume, so its time mean for
    // this linear trajectory is the pressure at the average endpoint volume.
    let compartment = m.request().unwrap().scenarios[0].baseline.compartments()[1];
    let first = 0.0008 + (samples + 1) as f64 * 1e-9;
    let last = 0.0008 + (2 * samples + 1) as f64 * 1e-9;
    let expected = compartment.pressure_pa(0., (first + last) * 0.5);
    assert_eq!(output["candidates"][0]["metrics"][0]["unit"], "Pa");
    assert_eq!(pair["sample_count"], samples + 1);
    assert!((pair["baseline"].as_f64().unwrap() - expected).abs() < 1e-8);
    assert!((pair["candidate"].as_f64().unwrap() - 0.5 * expected).abs() < 1e-8);
    let chamber = &output["candidates"][1]["metrics"][1]["scenario_pairs"][0];
    assert!(
        (chamber["candidate"].as_f64().unwrap() - 2. * chamber["baseline"].as_f64().unwrap()).abs()
            < 1e-8
    );

    let mut wrong_grid = input.clone();
    wrong_grid["scenarios"][0]["baseline"]["data"]["trajectory"]["times_seconds"][samples + 1] =
        json!(0.);
    assert!(
        hemo_research::sensitivity::analyze_actions(&actions, &wrong_grid, &selection).is_err()
    );

    input["scenarios"][0]["baseline"] = json!({"status":"failed","error":"synthetic failure"});
    for candidate in input["scenarios"][0]["candidates"].as_array_mut().unwrap() {
        candidate["difference"] = Value::Null;
    }
    let incomplete =
        hemo_research::sensitivity::analyze_actions(&actions, &input, &selection).unwrap();
    assert_eq!(incomplete["candidates"][0]["metrics"][0]["complete"], false);
    assert!(incomplete["candidates"][0]["metrics"][0]["paired_difference_envelope"].is_null());

    let mut bad = selection.clone();
    bad.metrics[0].pressure_reference_pa = Some(0.);
    assert!(hemo_research::sensitivity::validate_selection(&m, &bad).is_err());
}
fn report(m: &Manifest) -> Value {
    let scenarios:Vec<_>=m.scenarios.iter().enumerate().map(|(i,s)| {
        let candidates:Vec<_>=m.candidates.iter().enumerate().map(|(j,c)|
            json!({"candidate_id":c.id,"outcome":summary((i+j+1) as f64),"difference":{}})).collect();
        json!({"scenario_id":s.id,"baseline":summary(0.),"candidates":candidates})
    }).collect();
    json!({"schema_version":1,"case_id":m.case_id,"status":"completed","clinical_validation":false,"scenarios":scenarios})
}

#[test]
fn paired_ranges_preserve_scenario_identity_and_units() {
    let m = manifest();
    let r = analyze(&m, &report(&m), &selection()).unwrap();
    let metric = &r["candidates"][0]["metrics"][0];
    assert_eq!(metric["unit"], "m3/s");
    assert_eq!(metric["complete"], true);
    assert_eq!(metric["scenario_pairs"][1]["difference"], 2.);
    assert_eq!(metric["paired_difference_envelope"]["minimum"], 1.);
    assert_eq!(
        metric["paired_difference_envelope"]["minimum_scenario_id"],
        m.scenarios[0].id
    );
    assert_eq!(metric["paired_difference_envelope"]["maximum"], 3.);
    assert_eq!(
        metric["paired_difference_envelope"]["maximum_scenario_id"],
        m.scenarios[2].id
    );
    assert_eq!(r["candidates"][0]["metrics"][1]["unit"], "Pa");
    assert_eq!(r["candidates"][0]["metrics"][3]["unit"], "m3");
}

#[test]
fn optional_change_classes_use_explicit_tolerance_and_require_complete_pairs() {
    let m = manifest();
    let mut input = report(&m);
    let mut selected = selection();
    selected.metrics.truncate(1);
    selected.metrics[0].change_tolerance = Some(0.5);

    for (scenario, difference) in input["scenarios"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .zip([-0.5, 0.5, 0.75])
    {
        scenario["candidates"][0]["outcome"] = summary(difference);
    }
    let result = analyze(&m, &input, &selected).unwrap();
    let metric = &result["candidates"][0]["metrics"][0];
    let pairs = metric["scenario_pairs"].as_array().unwrap();
    assert_eq!(pairs[0]["change_class"], "within_tolerance");
    assert_eq!(pairs[1]["change_class"], "within_tolerance");
    assert_eq!(pairs[2]["change_class"], "above_tolerance");
    let aggregate = &metric["change_summary"];
    assert_eq!(aggregate["unit"], "m3/s");
    assert_eq!(aggregate["within_tolerance"], 2);
    assert_eq!(aggregate["above_tolerance"], 1);
    assert_eq!(aggregate["below_tolerance"], 0);
    assert_eq!(aggregate["unavailable"], 0);
    assert_eq!(aggregate["classification"], "mixed");

    input["scenarios"][0]["candidates"][0]["outcome"] = summary(-0.75);
    input["scenarios"][1]["candidates"][0]["outcome"] = summary(-1.);
    input["scenarios"][2]["candidates"][0]["outcome"] = summary(-2.);
    let result = analyze(&m, &input, &selected).unwrap();
    let aggregate = &result["candidates"][0]["metrics"][0]["change_summary"];
    assert_eq!(aggregate["below_tolerance"], 3);
    assert_eq!(aggregate["classification"], "below_tolerance");

    input["scenarios"][1]["candidates"][0]["outcome"] =
        json!({"status":"failed","error":"synthetic failure"});
    input["scenarios"][1]["candidates"][0]["difference"] = Value::Null;
    let result = analyze(&m, &input, &selected).unwrap();
    let metric = &result["candidates"][0]["metrics"][0];
    assert!(metric["scenario_pairs"][1]["change_class"].is_null());
    assert_eq!(metric["change_summary"]["below_tolerance"], 2);
    assert_eq!(metric["change_summary"]["unavailable"], 1);
    assert!(metric["change_summary"]["classification"].is_null());
    assert!(metric["paired_difference_envelope"].is_null());

    selected.metrics[0].change_tolerance = None;
    let result = analyze(&m, &input, &selected).unwrap();
    let metric = &result["candidates"][0]["metrics"][0];
    assert!(metric.get("change_summary").is_none());
    assert!(metric["scenario_pairs"][0].get("change_class").is_none());
    for invalid in [-1., f64::INFINITY, f64::NAN] {
        selected.metrics[0].change_tolerance = Some(invalid);
        assert!(analyze(&m, &input, &selected).is_err());
    }
}

#[test]
fn change_classification_handles_zero_tolerance_and_undefined_ratios() {
    let m = manifest();
    let mut input = report(&m);
    let mut selected = selection();
    selected.metrics.truncate(1);
    selected.metrics[0].change_tolerance = Some(0.);
    for scenario in input["scenarios"].as_array_mut().unwrap() {
        scenario["candidates"][0]["outcome"] = summary(0.);
    }
    let result = analyze(&m, &input, &selected).unwrap();
    let aggregate = &result["candidates"][0]["metrics"][0]["change_summary"];
    assert_eq!(aggregate["classification"], "within_tolerance");
    assert_eq!(aggregate["within_tolerance"], 3);

    let ratio: Selection = serde_json::from_value(json!({"schema_version":1,"metrics":[{
        "id":"ratio","kind":"mean_connection_flow_ratio","index":0,
        "denominator_index":1,"minimum_denominator_flow_m3_s":0.1,
        "change_tolerance":0.01
    }]}))
    .unwrap();
    let result = analyze(&m, &input, &ratio).unwrap();
    let metric = &result["candidates"][0]["metrics"][0];
    assert_eq!(metric["change_summary"]["unit"], "1");
    assert_eq!(metric["change_summary"]["unavailable"], 3);
    assert!(metric["change_summary"]["classification"].is_null());
    assert!(metric["scenario_pairs"][0]["change_class"].is_null());
}

#[test]
fn stateless_service_analyzes_its_own_comparison_and_rejects_bad_selections() {
    let mut m = manifest();
    m.scenarios.truncate(1);
    m.candidates.truncate(1);
    m.plan.cycles = 3;
    m.plan.samples_per_cycle = 4;
    m.plan.integrator.maximum_attempts = 250_000;
    let mut s = selection();
    s.metrics.truncate(1);
    s.metrics[0].change_tolerance = Some(0.);
    let request = hemo_research::ServiceSensitivityRequest {
        manifest: m.clone(),
        selection: s.clone(),
    };
    let result = hemo_research::execute_service_sensitivity(&request).unwrap();
    let comparison = hemo_research::execute_service(&m).unwrap();
    assert_eq!(result["comparison"], comparison);
    assert_eq!(
        result["sensitivity"],
        analyze(&m, &comparison["report"], &s).unwrap()
    );
    let mut invalid = request;
    invalid.selection.metrics[0].index = usize::MAX;
    assert!(matches!(
        hemo_research::execute_service_sensitivity(&invalid),
        Err(hemo_core::Error::InvalidInput(
            "invalid sensitivity selection"
        ))
    ));
}

#[test]
fn action_service_keeps_invalid_candidates_isolated_and_preserves_v1_contract() {
    let mut m = action_manifest();
    m.scenarios.truncate(1);
    m.candidates.truncate(1);
    m.plan.cycles = 3;
    m.plan.samples_per_cycle = 4;
    m.plan.integrator.maximum_attempts = 250_000;
    m.candidates[0].action = hemo_research::ActionInput::ScaleChamberElastance {
        compartment_index: 0,
        minimum_multiplier: 1.2,
        maximum_multiplier: 1.2,
    };
    let mut invalid = m.candidates[0].clone();
    invalid.id = "invalid-chamber".into();
    invalid.action = hemo_research::ActionInput::ScaleChamberElastance {
        compartment_index: 999,
        minimum_multiplier: 1.,
        maximum_multiplier: 1.,
    };
    m.candidates.push(invalid);
    let mut s = selection();
    s.metrics.truncate(1);
    s.metrics[0].change_tolerance = Some(0.);
    let request = hemo_research::ServiceActionSensitivityRequest {
        manifest: m.clone(),
        selection: s.clone(),
    };
    let result = hemo_research::execute_action_service_sensitivity(&request).unwrap();
    let comparison = hemo_research::execute_action_service(&m).unwrap();
    assert_eq!(result["comparison"], comparison);
    assert_eq!(
        result["sensitivity"],
        hemo_research::sensitivity::analyze_actions(&m, &comparison["report"], &s).unwrap()
    );
    assert_eq!(
        comparison["report"]["scenarios"][0]["candidates"][1]["outcome"]["status"],
        "failed"
    );
    assert!(comparison["report"]["scenarios"][0]["candidates"][1]["difference"].is_null());
    assert!(
        result["sensitivity"]["candidates"][1]["metrics"][0]["change_summary"]["classification"]
            .is_null()
    );
    let bytes = serde_json::to_vec(&m).unwrap();
    assert!(Manifest::parse(&bytes).is_err());
    assert!(hemo_research::ActionManifest::parse(&bytes).is_ok());
    let mut invalid = request;
    invalid.selection.metrics[0].index = usize::MAX;
    assert!(matches!(
        hemo_research::execute_action_service_sensitivity(&invalid),
        Err(hemo_core::Error::InvalidInput(
            "invalid sensitivity selection"
        ))
    ));
}

#[test]
fn action_bundle_verifies_replays_and_analyzes_its_version_two_manifest() {
    let mut manifest = action_manifest();
    manifest.scenarios.truncate(1);
    manifest.candidates.truncate(1);
    manifest.plan.cycles = 3;
    manifest.plan.samples_per_cycle = 4;
    manifest.candidates[0].action = hemo_research::ActionInput::ScaleChamberElastance {
        compartment_index: 0,
        minimum_multiplier: 1.2,
        maximum_multiplier: 1.2,
    };
    let bytes = serde_json::to_vec(&manifest).unwrap();
    let temp = tempfile::tempdir().unwrap();
    let bundle = temp.path().join("first");
    let result = run_bundle(&bytes, &bundle, &"a".repeat(64), None).unwrap();
    assert!(!result.request_failed);
    let record = hemo_research::verify_bundle(&bundle).unwrap();
    let replay = temp.path().join("replay");
    let repeated = run_bundle(
        &bytes,
        &replay,
        &"a".repeat(64),
        Some(&record.report_sha256),
    )
    .unwrap();
    assert_eq!(repeated.replay_matches, Some(true));
    hemo_research::verify_bundle(&replay).unwrap();
    let selection = temp.path().join("selection.json");
    fs::write(
        &selection,
        serde_json::to_vec(&json!({"schema_version":1,"metrics":[{
            "id":"work","kind":"sampled_pressure_volume_work","index":0,"pressure_reference_pa":0.0
        }]}))
        .unwrap(),
    )
    .unwrap();
    let output = temp.path().join("analysis.json");
    analyze_bundle(
        &bundle,
        &selection,
        &output,
        &std::env::current_exe().unwrap(),
    )
    .unwrap();
    let report: Value =
        serde_json::from_slice(&fs::read(bundle.join("report.json")).unwrap()).unwrap();
    let selection: Selection = serde_json::from_slice(&fs::read(selection).unwrap()).unwrap();
    let expected =
        hemo_research::sensitivity::analyze_actions(&manifest, &report, &selection).unwrap();
    let mut observed: Value = serde_json::from_slice(&fs::read(output).unwrap()).unwrap();
    observed.as_object_mut().unwrap().remove("provenance");
    assert_eq!(observed, expected);
}

#[test]
fn failed_candidate_or_baseline_suppresses_only_affected_envelopes() {
    let m = manifest();
    let mut input = report(&m);
    input["scenarios"][1]["candidates"][0]["outcome"] =
        json!({"status":"failed","error":"synthetic failure"});
    input["scenarios"][1]["candidates"][0]["difference"] = Value::Null;
    let output = analyze(&m, &input, &selection()).unwrap();
    let partial = &output["candidates"][0]["metrics"][0];
    assert_eq!(partial["complete"], false);
    assert!(partial["paired_difference_envelope"].is_null());
    assert_eq!(partial["scenario_pairs"][1]["baseline"], 0.);
    assert!(partial["scenario_pairs"][1]["candidate"].is_null());
    assert!(partial["scenario_pairs"][1]["difference"].is_null());
    assert_eq!(output["candidates"][1]["metrics"][0]["complete"], true);
    input["scenarios"][2]["baseline"] =
        json!({"status":"rejected_numerically","data":{"checks":{"passed":false}}});
    for c in input["scenarios"][2]["candidates"].as_array_mut().unwrap() {
        c["difference"] = Value::Null;
    }
    let output = analyze(&m, &input, &selection()).unwrap();
    assert_eq!(output["candidates"][1]["metrics"][0]["complete"], false);
    assert!(output["candidates"][1]["metrics"][0]["paired_difference_envelope"].is_null());
}

#[test]
fn rejects_invalid_selection_shapes_status_and_malformed_summaries() {
    let m = manifest();
    let original = report(&m);
    let s = selection();
    let mut bad = s.clone();
    bad.metrics.push(bad.metrics[0].clone());
    assert!(analyze(&m, &original, &bad).is_err());
    let mut bad = s.clone();
    bad.metrics[0].index = 9;
    assert!(analyze(&m, &original, &bad).is_err());
    let mut bad = s.clone();
    bad.metrics.clear();
    assert!(analyze(&m, &original, &bad).is_err());
    let mut bad = original.clone();
    bad["scenarios"].as_array_mut().unwrap().pop();
    assert!(analyze(&m, &bad, &s).is_err());
    let mut bad = original.clone();
    bad["scenarios"][0]["candidates"]
        .as_array_mut()
        .unwrap()
        .pop();
    assert!(analyze(&m, &bad, &s).is_err());
    let mut bad = original.clone();
    bad["scenarios"][0]["scenario_id"] = json!("wrong");
    assert!(analyze(&m, &bad, &s).is_err());
    let mut bad = original.clone();
    bad["scenarios"][0]["baseline"]["data"]["summary"]["sampled_pressure_range_pa"][0] =
        json!([2., 1.]);
    assert!(analyze(&m, &bad, &s).is_err());
    let mut bad = original.clone();
    bad["scenarios"][0]["baseline"]["data"]["summary"]["final_volume_m3"][0] = Value::Null;
    assert!(analyze(&m, &bad, &s).is_err());
    let mut bad = original.clone();
    bad["scenarios"][0]["candidates"][0]["difference"] = Value::Null;
    assert!(analyze(&m, &bad, &s).is_err());
    let mut bad = original.clone();
    bad["scenarios"][0]["baseline"]["data"]["checks"]["passed"] = json!(false);
    assert!(analyze(&m, &bad, &s).is_err());
    assert!(serde_json::from_str::<Selection>(r#"{"schema_version":1,"metrics":[{"id":"x","kind":"final_volume","index":0,"surprise":1}]}"#).is_err());
    assert!(
        serde_json::from_str::<Selection>(
            r#"{"schema_version":1,"metrics":[{"id":"x","kind":"final_volume","index":1e999}]}"#
        )
        .is_err()
    );
}

#[test]
fn bundle_integrity_output_exclusivity_and_selection_size() {
    let mut v: Value = serde_json::from_slice(include_bytes!(
        "../../../examples/synthetic-circuit-manifest.json"
    ))
    .unwrap();
    v["scenarios"].as_array_mut().unwrap().truncate(1);
    v["candidates"].as_array_mut().unwrap().truncate(1);
    v["plan"]["cycles"] = json!(3);
    v["plan"]["samples_per_cycle"] = json!(4);
    let bytes = serde_json::to_vec(&v).unwrap();
    let tmp = tempfile::tempdir().unwrap();
    let bundle = tmp.path().join("bundle");
    run_bundle(&bytes, &bundle, &"a".repeat(64), None).unwrap();
    let selection_path = tmp.path().join("selection.json");
    fs::write(
        &selection_path,
        include_bytes!("../../../examples/synthetic-circuit-sensitivity.json"),
    )
    .unwrap();
    let output = tmp.path().join("analysis.json");
    let exe = std::env::current_exe().unwrap();
    analyze_bundle(&bundle, &selection_path, &output, &exe).unwrap();
    let saved = fs::read(&output).unwrap();
    assert!(analyze_bundle(&bundle, &selection_path, &output, &exe).is_err());
    assert_eq!(saved, fs::read(&output).unwrap());
    assert!(analyze_bundle(&bundle, &selection_path, &bundle.join("extra.json"), &exe).is_err());
    fs::write(&selection_path, vec![b' '; 65537]).unwrap();
    assert!(
        analyze_bundle(
            &bundle,
            &selection_path,
            &tmp.path().join("large.json"),
            &exe
        )
        .is_err()
    );
    fs::write(bundle.join("report.json"), b"{}\n").unwrap();
    assert!(
        analyze_bundle(
            &bundle,
            &selection_path,
            &tmp.path().join("corrupt.json"),
            &exe
        )
        .is_err()
    );
}

fn directional_selection() -> Selection {
    serde_json::from_value(json!({"schema_version":1,"metrics":[
        {"id":"forward", "kind":"forward_connection_flow", "index":8},
        {"id":"reverse", "kind":"reverse_connection_flow", "index":8},
        {"id":"net", "kind":"mean_connection_flow", "index":8}
    ]}))
    .unwrap()
}

fn directional_report(m: &Manifest) -> Value {
    let mut r = report(m);
    for (i, s) in r["scenarios"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .enumerate()
    {
        let base = &mut s["baseline"]["data"]["summary"];
        base["directional"] =
            json!({"forward_m3_s":vec![10. + i as f64;9],"reverse_m3_s":vec![3.;9]});
        for (j, candidate) in s["candidates"]
            .as_array_mut()
            .unwrap()
            .iter_mut()
            .enumerate()
        {
            let target = &mut candidate["outcome"]["data"]["summary"];
            target["directional"] = if j == 1 {
                json!({"forward_m3_s":vec![0.;9],"reverse_m3_s":vec![0.;9]})
            } else {
                json!({"forward_m3_s":vec![4. + i as f64;9],"reverse_m3_s":vec![1. + i as f64;9]})
            };
        }
    }
    r
}

#[test]
fn directional_sensitivity_keeps_both_directions_and_closure() {
    let mut m = manifest();
    m.include_directional_transfers = true;
    let report = directional_report(&m);
    let output = analyze(&m, &report, &directional_selection()).unwrap();
    let forward = &output["candidates"][0]["metrics"][0];
    assert_eq!(forward["unit"], "m3/s");
    assert_eq!(forward["scenario_pairs"][0]["baseline"], 10.);
    assert_eq!(forward["scenario_pairs"][0]["candidate"], 4.);
    assert_eq!(forward["paired_difference_envelope"]["minimum"], -6.);
    let reverse = &output["candidates"][0]["metrics"][1];
    assert_eq!(reverse["scenario_pairs"][0]["difference"], -2.);
    assert_eq!(reverse["paired_difference_envelope"]["maximum"], 0.);
    assert_eq!(
        reverse["paired_difference_envelope"]["maximum_scenario_id"],
        m.scenarios[2].id
    );
    let closed = &output["candidates"][1]["metrics"];
    assert_eq!(closed[0]["scenario_pairs"][0]["candidate"], 0.);
    assert_eq!(closed[1]["scenario_pairs"][0]["candidate"], 0.);
    assert_eq!(closed[0]["paired_difference_envelope"]["minimum"], -12.);
    assert_eq!(closed[1]["paired_difference_envelope"]["maximum"], -3.);
}

#[test]
fn directional_sensitivity_rejects_missing_or_malformed_passed_data() {
    let mut m = manifest();
    let request = directional_selection();
    assert!(analyze(&m, &report(&m), &request).is_err());
    m.include_directional_transfers = true;
    let original = directional_report(&m);
    let mut bad = original.clone();
    bad["scenarios"][0]["baseline"]["data"]["summary"]
        .as_object_mut()
        .unwrap()
        .remove("directional");
    assert!(analyze(&m, &bad, &request).is_err());
    let mut bad = original.clone();
    bad["scenarios"][0]["candidates"][0]["outcome"]["data"]["summary"]["directional"]["reverse_m3_s"] =
        json!([1.]);
    assert!(analyze(&m, &bad, &request).is_err());
    let mut bad = original.clone();
    bad["scenarios"][0]["baseline"]["data"]["summary"]["directional"]["forward_m3_s"][1] =
        Value::Null;
    assert!(analyze(&m, &bad, &request).is_err());
    let mut bad = request.clone();
    bad.metrics[1].index = 9;
    assert!(analyze(&m, &original, &bad).is_err());
    let mut bad = original;
    bad["scenarios"][1]["candidates"][0]["outcome"] = json!({"status":"failed","error":"failure"});
    bad["scenarios"][1]["candidates"][0]["difference"] = Value::Null;
    let result = analyze(&m, &bad, &request).unwrap();
    assert_eq!(result["candidates"][0]["metrics"][0]["complete"], false);
    assert!(result["candidates"][0]["metrics"][0]["paired_difference_envelope"].is_null());
    assert_eq!(result["candidates"][1]["metrics"][0]["complete"], true);
    assert!(result["candidates"][0]["metrics"][0]["scenario_pairs"][1]["candidate"].is_null());
}

fn ratio_selection() -> Selection {
    serde_json::from_value(json!({"schema_version":1,"metrics":[{
        "id":"qp_qs", "kind":"mean_connection_flow_ratio", "index":5,
        "denominator_index":1, "minimum_denominator_flow_m3_s":0.001
    }]}))
    .unwrap()
}

#[test]
fn guarded_flow_ratios_preserve_pairs_and_scenario_envelopes() {
    let m = manifest();
    let mut r = report(&m);
    for (i, s) in r["scenarios"]
        .as_array_mut()
        .unwrap()
        .iter_mut()
        .enumerate()
    {
        let a = &mut s["baseline"]["data"]["summary"]["mean_connection_flow_m3_s"];
        a[5] = json!(2. + i as f64);
        a[1] = json!(2.);
        let a = &mut s["candidates"][0]["outcome"]["data"]["summary"]["mean_connection_flow_m3_s"];
        a[5] = json!(6.);
        a[1] = json!(2.);
    }
    let result = analyze(&m, &r, &ratio_selection()).unwrap();
    let metric = &result["candidates"][0]["metrics"][0];
    assert_eq!(metric["unit"], "1");
    assert_eq!(metric["complete"], true);
    assert_eq!(metric["scenario_pairs"][0]["baseline"], 1.);
    assert_eq!(metric["scenario_pairs"][0]["candidate"], 3.);
    assert_eq!(metric["scenario_pairs"][0]["difference"], 2.);
    assert_eq!(metric["scenario_pairs"][2]["difference"], 1.);
    assert_eq!(
        metric["scenario_pairs"][0]["baseline_metric_status"],
        "available"
    );
    assert_eq!(
        metric["paired_difference_envelope"]["minimum_scenario_id"],
        m.scenarios[2].id
    );
}

#[test]
fn undefined_flow_ratios_do_not_become_complete_comparisons() {
    let m = manifest();
    let original = report(&m);
    let req = ratio_selection();
    for (num, den, expected) in [
        (1., 0., "denominator_below_threshold"),
        (1., 0.001, "denominator_below_threshold"),
        (1., -1., "denominator_below_threshold"),
        (-1., 1., "negative_numerator"),
        (1e308, 0.002, "ratio_nonfinite"),
    ] {
        let mut r = original.clone();
        let flows = &mut r["scenarios"][0]["candidates"][0]["outcome"]["data"]["summary"]["mean_connection_flow_m3_s"];
        flows[5] = json!(num);
        flows[1] = json!(den);
        let out = analyze(&m, &r, &req).unwrap();
        let metric = &out["candidates"][0]["metrics"][0];
        assert_eq!(
            metric["scenario_pairs"][0]["candidate_status"],
            "passed_numerical_checks"
        );
        assert_eq!(
            metric["scenario_pairs"][0]["candidate_metric_status"],
            expected
        );
        assert!(metric["scenario_pairs"][0]["candidate"].is_null());
        assert!(metric["paired_difference_envelope"].is_null());
        assert_eq!(metric["complete"], false);
    }
    let mut r = original.clone();
    let flows = &mut r["scenarios"][0]["candidates"][0]["outcome"]["data"]["summary"]["mean_connection_flow_m3_s"];
    flows[5] = json!(f64::from_bits(1));
    flows[1] = json!(1e308);
    let out = analyze(&m, &r, &req).unwrap();
    assert_eq!(
        out["candidates"][0]["metrics"][0]["scenario_pairs"][0]["candidate_metric_status"],
        "ratio_underflow"
    );
    let mut r = original;
    r["scenarios"][0]["candidates"][0]["outcome"] = json!({"status":"failed","error":"failed"});
    r["scenarios"][0]["candidates"][0]["difference"] = Value::Null;
    let out = analyze(&m, &r, &req).unwrap();
    assert_eq!(
        out["candidates"][0]["metrics"][0]["scenario_pairs"][0]["candidate_metric_status"],
        "run_not_passed"
    );
}

#[test]
fn ratio_selection_requires_explicit_valid_denominator_and_floor() {
    let m = manifest();
    let r = report(&m);
    let req = ratio_selection();
    let mut invalid = req.clone();
    invalid.metrics[0].denominator_index = None;
    assert!(analyze(&m, &r, &invalid).is_err());
    let mut invalid = req.clone();
    invalid.metrics[0].denominator_index = Some(9);
    assert!(analyze(&m, &r, &invalid).is_err());
    let mut invalid = req.clone();
    invalid.metrics[0].index = 9;
    assert!(analyze(&m, &r, &invalid).is_err());
    for bad in [
        None,
        Some(0.),
        Some(-1.),
        Some(f64::INFINITY),
        Some(f64::NAN),
    ] {
        let mut invalid = req.clone();
        invalid.metrics[0].minimum_denominator_flow_m3_s = bad;
        assert!(analyze(&m, &r, &invalid).is_err());
    }
    let mut invalid = selection();
    invalid.metrics[0].denominator_index = Some(1);
    assert!(analyze(&m, &r, &invalid).is_err());
}
