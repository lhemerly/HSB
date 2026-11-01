#![cfg(target_os = "linux")]
use std::{fs, os::unix::fs::PermissionsExt, path::Path, process::Command};

fn run(solver: &Path, case: &Path, data: &Path, config: &Path, out: &Path) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
        .arg("fit-0d")
        .arg("--solver")
        .arg(solver)
        .arg("--case")
        .arg(case)
        .arg("--data")
        .arg(data)
        .arg("--config")
        .arg(config)
        .arg("--output")
        .arg(out)
        .output()
        .unwrap()
}
#[test]
fn finite_grid_finds_target_and_refuses_incomplete_or_invalid_searches() {
    let d = tempfile::tempdir().unwrap();
    let case = d.path().join("case.json");
    fs::write(&case,br#"{"simulation_parameters":{"number_of_cardiac_cycles":1,"number_of_time_pts_per_cardiac_cycle":3,"output_variable_based":true,"output_all_cycles":true},"vessels":[{"R":10.0}]}"#).unwrap();
    let solver = d.path().join("solver");
    fs::write(&solver,"#!/bin/sh\nif grep -q '\"R\":10' \"$1\"; then V=10; elif grep -q '\"R\":20' \"$1\"; then V=20; else V=30; fi\nprintf 'name,time,y\\na,0,0\\na,1,%s\\na,2,%s\\n' \"$V\" \"$((2 * V))\" > \"$2\"\n").unwrap();
    fs::set_permissions(&solver, fs::Permissions::from_mode(0o700)).unwrap();
    let data = d.path().join("observations.csv");
    fs::write(&data, "time,value,stddev\n0,0,1\n1,20,2\n2,40,2\n").unwrap();
    let config = d.path().join("config.json");
    let mut cfg = serde_json::json!({"schema":"heart-svzerod-grid-fit-v1","pointer":"/vessels/0/R","candidates":[10.0,20.0,30.0],"field":"a","objective":"standardized_rmse","time_scale":1.0,"time_offset":0.0,"value_scale":1.0,"value_offset":0.0,"time_unit":"synthetic seconds","value_unit":"synthetic value","provenance":"synthetic test"});
    fs::write(&config, serde_json::to_vec(&cfg).unwrap()).unwrap();
    let out = d.path().join("fit");
    let result = run(&solver, &case, &data, &config, &out);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let fit: serde_json::Value =
        serde_json::from_slice(&fs::read(out.join("fit.json")).unwrap()).unwrap();
    assert_eq!(fit["status"], "completed");
    assert_eq!(fit["best_value"], 20.0);
    assert_eq!(fit["best_score"], 0.0);
    assert_eq!(fit["candidate_results"].as_array().unwrap().len(), 3);
    for i in 0..3 {
        assert!(
            out.join(format!("candidate-{i:03}/fit-comparison.json"))
                .exists()
        );
    }
    let bad = d.path().join("bad");
    cfg["candidates"] = serde_json::json!([10.0, 10.0]);
    fs::write(&config, serde_json::to_vec(&cfg).unwrap()).unwrap();
    assert!(!run(&solver, &case, &data, &config, &bad).status.success());
    assert!(!bad.exists());
    cfg["candidates"] = serde_json::json!([10.0, 20.0]);
    fs::write(&config, serde_json::to_vec(&cfg).unwrap()).unwrap();
    fs::write(&data, "time,value\n0,0\n1,20\n2,40\n").unwrap();
    assert!(!run(&solver, &case, &data, &config, &bad).status.success());
    assert!(!bad.exists());
    fs::write(&data, "time,value,stddev\n0,0,1\n1,20,2\n3,40,2\n").unwrap();
    assert!(!run(&solver, &case, &data, &config, &bad).status.success());
    assert!(!bad.join("fit.json").exists());
}

#[test]
fn joint_search_reports_correlated_near_best_candidates_and_bounds_work() {
    let d = tempfile::tempdir().unwrap();
    let case = d.path().join("case.json");
    fs::write(&case, br#"{"simulation_parameters":{"number_of_cardiac_cycles":1,"number_of_time_pts_per_cardiac_cycle":3,"output_variable_based":true,"output_all_cycles":true},"vessels":[{"R":10.0,"S":20.0}]}"#).unwrap();
    let solver = d.path().join("solver");
    fs::write(
        &solver,
        r##"#!/bin/sh
A=$(sed -n 's/.*"R":\([0-9]*\).*/\1/p' "$1")
B=$(sed -n 's/.*"S":\([0-9]*\).*/\1/p' "$1")
V=$((A+B))
printf 'name,time,y\na,0,0\na,1,%s\na,2,%s\n' "$V" "$((2 * V))" > "$2"
"##,
    )
    .unwrap();
    fs::set_permissions(&solver, fs::Permissions::from_mode(0o700)).unwrap();
    let data = d.path().join("data.csv");
    fs::write(&data, "time,value,stddev\n0,0,1\n1,30,1\n2,60,1\n").unwrap();
    let config = d.path().join("config.json");
    let mut cfg = serde_json::json!({"schema":"heart-svzerod-grid-fit-v2","pointer":"/vessels/0/R","candidates":[10.0,20.0,30.0],"second_parameter":{"pointer":"/vessels/0/S","candidates":[10.0,20.0,30.0]},"near_best_score_delta":0.0,"field":"a","objective":"standardized_rmse","time_scale":1.0,"time_offset":0.0,"value_scale":1.0,"value_offset":0.0,"time_unit":"synthetic time","value_unit":"synthetic value","provenance":"synthetic joint test"});
    fs::write(&config, serde_json::to_vec(&cfg).unwrap()).unwrap();
    let out = d.path().join("joint");
    let result = run(&solver, &case, &data, &config, &out);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(out.join("fit.json")).unwrap()).unwrap();
    assert_eq!(report["schema"], "heart-svzerod-grid-fit-result-v2");
    assert_eq!(report["candidate_results"].as_array().unwrap().len(), 9);
    assert_eq!(
        report["near_best"]["candidate_indices"],
        serde_json::json!([1, 3])
    );
    assert_eq!(report["exact_ties"], 2);
    assert_eq!(report["near_best"]["parameter_ranges"][0]["minimum"], 10.0);
    assert_eq!(report["near_best"]["parameter_ranges"][1]["maximum"], 20.0);
    let bad = d.path().join("bad");
    cfg["second_parameter"]["pointer"] = serde_json::json!("/vessels/0/R");
    fs::write(&config, serde_json::to_vec(&cfg).unwrap()).unwrap();
    assert!(!run(&solver, &case, &data, &config, &bad).status.success());
    assert!(!bad.exists());
    cfg["second_parameter"]["pointer"] = serde_json::json!("/vessels/0/S");
    cfg["second_parameter"]["candidates"] = serde_json::json!([1, 2, 3, 4, 5, 6, 7, 8, 9]);
    fs::write(&config, serde_json::to_vec(&cfg).unwrap()).unwrap();
    assert!(!run(&solver, &case, &data, &config, &bad).status.success());
    assert!(!bad.exists());
}
