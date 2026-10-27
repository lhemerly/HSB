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
