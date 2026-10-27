use hemo_research::{Manifest, execute_service, run_bundle, sha256, verify_bundle};
use serde_json::{Value, json};
use std::{fs, process::Command};

fn fixture() -> Value {
    let cell = |v| {
        json!({"initial_volume_m3":v,"unstressed_volume_m3":0.0001,
        "pressure_law":{"kind":"vascular","compliance_m3_per_pa":1e-8,"reference_pressure_pa":0.}})
    };
    let edge = |from, to| json!({"from":from,"to":to,"forward_resistance_pa_s_per_m3":1e8,"reverse_resistance_pa_s_per_m3":1e8});
    json!({"schema_version":1,"case_kind":"synthetic","case_id":"fixture","source_description":"constructed test circuit","source_revision":"local fixture",
        "scenarios":[{"id":"s","compartments":[cell(0.0003),cell(0.0001)],"connections":[edge(0,1),edge(1,0)]}],
        "candidates":[{"id":"closed","connection_index":0,"restriction":{"kind":"closed"}},
                      {"id":"invalid","connection_index":99,"restriction":{"kind":"closed"}}],
        "plan":{"period_s":1.,"cycles":20,"samples_per_cycle":8,
            "integrator":{"relative_tolerance":1e-8,"absolute_tolerance_m3":1e-14,"initial_step_s":1e-4,"minimum_step_s":1e-10,"maximum_step_s":0.01,"maximum_attempts":100000},
            "limits":{"maximum_relative_volume_drift":1e-9,"maximum_periodic_volume_difference":0.1,"periodic_volume_floor_m3":1e-6,"node_balance_absolute_m3":1e-13,"node_balance_relative":1e-10}}})
}
fn encoded(v: &Value) -> Vec<u8> {
    serde_json::to_vec(v).unwrap()
}

#[test]
fn directional_bundle_matches_service_and_budget_is_charged() {
    let mut input = fixture();
    input["include_directional_transfers"] = json!(true);
    let manifest: Manifest = serde_json::from_value(input.clone()).unwrap();
    let service = execute_service(&manifest).unwrap();
    let tmp = tempfile::tempdir().unwrap();
    let path = tmp.path().join("directional");
    assert!(
        !run_bundle(&encoded(&input), &path, &"a".repeat(64), None)
            .unwrap()
            .request_failed
    );
    let report: Value =
        serde_json::from_slice(&fs::read(path.join("report.json")).unwrap()).unwrap();
    assert_eq!(report, service["report"]);
    let baseline = &report["scenarios"][0]["baseline"]["data"];
    assert!(baseline["trajectory"]["directional"]["cumulative_forward_m3"].is_array());
    let closed = &report["scenarios"][0]["candidates"][0]["outcome"]["data"];
    assert_eq!(closed["summary"]["directional"]["forward_m3_s"][0], 0.);
    assert_eq!(closed["summary"]["directional"]["reverse_m3_s"][0], 0.);
    assert!(report["scenarios"][0]["candidates"][1]["difference"].is_null());
    let selection_path = tmp.path().join("directional-selection.json");
    fs::write(
        &selection_path,
        serde_json::to_vec(&json!({"schema_version":1,"metrics":[
            {"id":"forward","kind":"forward_connection_flow","index":0},
            {"id":"reverse","kind":"reverse_connection_flow","index":0},
            {"id":"ratio","kind":"mean_connection_flow_ratio","index":1,"denominator_index":0,"minimum_denominator_flow_m3_s":1e-20}
        ]}))
        .unwrap(),
    )
    .unwrap();
    let output = tmp.path().join("sensitivity.json");
    hemo_research::sensitivity::analyze_bundle(
        &path,
        &selection_path,
        &output,
        &std::env::current_exe().unwrap(),
    )
    .unwrap();
    let result: Value = serde_json::from_slice(&fs::read(output).unwrap()).unwrap();
    for item in result["candidates"][0]["metrics"]
        .as_array()
        .unwrap()
        .iter()
        .take(2)
    {
        assert_eq!(item["complete"], true);
        assert_eq!(item["scenario_pairs"][0]["candidate"], 0.);
    }
    let ratio = &result["candidates"][0]["metrics"][2];
    assert_eq!(
        ratio["scenario_pairs"][0]["candidate_status"],
        "passed_numerical_checks"
    );
    assert_eq!(
        ratio["scenario_pairs"][0]["candidate_metric_status"],
        "denominator_below_threshold"
    );
    assert_eq!(ratio["complete"], false);
    assert!(ratio["paired_difference_envelope"].is_null());
    assert_eq!(result["candidates"][1]["metrics"][0]["complete"], false);
    assert!(result["candidates"][1]["metrics"][0]["paired_difference_envelope"].is_null());
    let mut oversized = fixture();
    oversized["include_directional_transfers"] = json!(true);
    oversized["plan"]["integrator"]["maximum_attempts"] = json!(800_000);
    let extra = oversized["scenarios"][0]["connections"][0].clone();
    for _ in 0..10 {
        oversized["scenarios"][0]["connections"]
            .as_array_mut()
            .unwrap()
            .push(extra.clone());
    }
    let over: Manifest = serde_json::from_value(oversized).unwrap();
    assert!(matches!(
        execute_service(&over),
        Err(hemo_core::Error::ResourceLimit(_))
    ));
    let mut full: Value = serde_json::from_str(include_str!(
        "../../../examples/synthetic-circuit-http-manifest.json"
    ))
    .unwrap();
    full["include_directional_transfers"] = json!(true);
    let full: Manifest = serde_json::from_value(full).unwrap();
    assert!(matches!(
        execute_service(&full),
        Err(hemo_core::Error::ResourceLimit(_))
    ));
}

#[test]
fn bundle_replay_integrity_and_candidate_failure_are_preserved() {
    let tmp = tempfile::tempdir().unwrap();
    let original = tmp.path().join("original");
    let replay = tmp.path().join("replay");
    let input = encoded(&fixture());
    let digest = "a".repeat(64);
    let result = run_bundle(&input, &original, &digest, None).unwrap();
    assert!(!result.request_failed);
    let record = verify_bundle(&original).unwrap();
    assert_eq!(record.executable_sha256, digest);
    assert_eq!(record.manifest_sha256, sha256(&input));
    let report: Value =
        serde_json::from_slice(&fs::read(original.join("report.json")).unwrap()).unwrap();
    assert_eq!(report["clinical_validation"], false);
    assert_eq!(
        report["scenarios"][0]["candidates"][1]["outcome"]["status"],
        "failed"
    );
    assert!(report["scenarios"][0]["candidates"][1]["difference"].is_null());
    let rerun = run_bundle(&input, &replay, &digest, Some(&record.report_sha256)).unwrap();
    assert_eq!(rerun.replay_matches, Some(true));
    assert_eq!(
        fs::read(original.join("report.json")).unwrap(),
        fs::read(replay.join("report.json")).unwrap()
    );
    assert_eq!(
        verify_bundle(&replay).unwrap().report_bitwise_matches,
        Some(true)
    );
    let before = fs::read(original.join("run.json")).unwrap();
    assert!(run_bundle(&input, &original, &digest, None).is_err());
    assert_eq!(fs::read(original.join("run.json")).unwrap(), before);
    let report_path = replay.join("report.json");
    let mut bytes = fs::read(&report_path).unwrap();
    bytes[0] ^= 1;
    fs::write(&report_path, bytes).unwrap();
    assert!(verify_bundle(&replay).is_err());
    fs::remove_file(original.join("manifest.json")).unwrap();
    assert!(verify_bundle(&original).is_err());
}

#[test]
fn request_rejection_and_exhausted_work_do_not_become_passes() {
    let tmp = tempfile::tempdir().unwrap();
    let digest = "b".repeat(64);
    let mut invalid = fixture();
    invalid["plan"]["cycles"] = json!(2);
    let path = tmp.path().join("invalid");
    assert!(
        run_bundle(&encoded(&invalid), &path, &digest, None)
            .unwrap()
            .request_failed
    );
    let record = verify_bundle(&path).unwrap();
    assert_eq!(record.status, "request_failed");
    let mut exhausted = fixture();
    exhausted["plan"]["integrator"]["maximum_attempts"] = json!(1);
    let path = tmp.path().join("exhausted");
    assert!(
        !run_bundle(&encoded(&exhausted), &path, &digest, None)
            .unwrap()
            .request_failed
    );
    let report: Value =
        serde_json::from_slice(&fs::read(path.join("report.json")).unwrap()).unwrap();
    assert_eq!(report["scenarios"][0]["baseline"]["status"], "failed");
    assert!(
        report["scenarios"][0]["candidates"]
            .as_array()
            .unwrap()
            .iter()
            .all(|c| c["difference"].is_null())
    );
}

#[test]
fn strict_input_limits_and_incompatible_executable_are_checked() {
    assert!(Manifest::parse(b"{").is_err());
    assert!(Manifest::parse(&vec![b' '; 1024 * 1024 + 1]).is_err());
    let mut v = fixture();
    v["case_kind"] = json!("patient");
    assert!(Manifest::parse(&encoded(&v)).is_err());
    let mut v = fixture();
    v["plan"]["surprise"] = json!(1);
    assert!(Manifest::parse(&encoded(&v)).is_err());
    let mut v = fixture();
    v["schema_version"] = json!(2);
    assert!(Manifest::parse(&encoded(&v)).is_err());
    let tmp = tempfile::tempdir().unwrap();
    let original = tmp.path().join("original");
    let replay = tmp.path().join("replay");
    run_bundle(&encoded(&fixture()), &original, &"a".repeat(64), None).unwrap();
    let status = Command::new(env!("CARGO_BIN_EXE_hemo-research"))
        .arg("replay")
        .arg(&original)
        .arg(&replay)
        .status()
        .unwrap();
    assert!(!status.success());
    assert!(!replay.exists());
}
