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
