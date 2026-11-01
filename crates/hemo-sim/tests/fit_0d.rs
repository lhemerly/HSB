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

#[test]
fn multiple_fields_change_joint_ranking_and_pool_standardized_residuals() {
    let d = tempfile::tempdir().unwrap();
    let case = d.path().join("case.json");
    fs::write(&case, br#"{"simulation_parameters":{"number_of_cardiac_cycles":1,"number_of_time_pts_per_cardiac_cycle":3,"output_variable_based":true,"output_all_cycles":true},"vessels":[{"R":10.0,"S":20.0}]}"#).unwrap();
    let solver = d.path().join("solver");
    fs::write(&solver, r##"#!/bin/sh
A=$(sed -n 's/.*"R":\([0-9]*\).*/\1/p' "$1")
B=$(sed -n 's/.*"S":\([0-9]*\).*/\1/p' "$1")
V=$((A+B))
printf 'name,time,y\na,0,0\na,1,%s\na,2,%s\nb,0,0\nb,1,%s\nb,2,%s\n' "$V" "$((2 * V))" "$B" "$((2 * B))" > "$2"
"##).unwrap();
    fs::set_permissions(&solver, fs::Permissions::from_mode(0o700)).unwrap();
    let data1 = d.path().join("a.csv");
    let data2 = d.path().join("b.csv");
    fs::write(&data1, "time,value,stddev\n0,0,1\n1,30,1\n2,60,1\n").unwrap();
    fs::write(&data2, "time,value,stddev\n0,0,2\n1,20,2\n").unwrap();
    let config = d.path().join("config.json");
    let cfg = serde_json::json!({"schema":"heart-svzerod-grid-fit-v3","pointer":"/vessels/0/R","candidates":[10.0,20.0,30.0],"second_parameter":{"pointer":"/vessels/0/S","candidates":[10.0,20.0,30.0]},"near_best_score_delta":0.0,"field":"a","objective":"standardized_rmse","time_scale":1.0,"time_offset":0.0,"value_scale":1.0,"value_offset":0.0,"time_unit":"synthetic time","value_unit":"synthetic value","provenance":"synthetic primary","additional_channels":[{"field":"b","time_scale":1.0,"time_offset":0.0,"value_scale":1.0,"value_offset":0.0,"time_unit":"synthetic time","value_unit":"synthetic value","provenance":"synthetic secondary"}]});
    fs::write(&config, serde_json::to_vec(&cfg).unwrap()).unwrap();
    let output = d.path().join("multi");
    let result = Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
        .arg("fit-0d")
        .arg("--solver")
        .arg(&solver)
        .arg("--case")
        .arg(&case)
        .arg("--data")
        .arg(&data1)
        .arg("--data")
        .arg(&data2)
        .arg("--config")
        .arg(&config)
        .arg("--output")
        .arg(&output)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(output.join("fit.json")).unwrap()).unwrap();
    assert_eq!(report["schema"], "heart-svzerod-grid-fit-result-v3");
    assert_eq!(
        report["near_best"]["candidate_indices"],
        serde_json::json!([1])
    );
    assert_eq!(report["best_value"], 10.0);
    assert_eq!(report["best_second_value"], 20.0);
    let alternative = report["candidate_results"][3]["score"].as_f64().unwrap();
    assert!(
        (alternative - 5.0_f64.sqrt()).abs() < 1e-12,
        "{alternative}"
    );
    assert_eq!(
        fs::read(output.join("observations-001.csv")).unwrap(),
        fs::read(&data2).unwrap()
    );
    let bad = d.path().join("bad");
    assert!(!run(&solver, &case, &data1, &config, &bad).status.success());
    assert!(!bad.exists());
    fs::write(&data2, "time,value\n0,0\n1,20\n").unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
        .arg("fit-0d")
        .arg("--solver")
        .arg(&solver)
        .arg("--case")
        .arg(&case)
        .arg("--data")
        .arg(&data1)
        .arg("--data")
        .arg(&data2)
        .arg("--config")
        .arg(&config)
        .arg("--output")
        .arg(&bad)
        .output()
        .unwrap();
    assert!(!result.status.success());
    assert!(!bad.exists());
}

#[test]
fn standalone_fit_compares_holdouts_and_reports_failure_without_losing_fit() {
    let d = tempfile::tempdir().unwrap();
    let case = d.path().join("case.json");
    fs::write(&case, br#"{"simulation_parameters":{"number_of_cardiac_cycles":1,"number_of_time_pts_per_cardiac_cycle":3,"output_variable_based":true,"output_all_cycles":true},"vessels":[{"R":10.0}]}"#).unwrap();
    let solver = d.path().join("solver");
    fs::write(&solver, "#!/bin/sh\nif grep -q '\"R\":10' \"$1\"; then V=10; else V=20; fi\nprintf 'name,time,y\\na,0,0\\na,1,%s\\na,2,%s\\n' \"$V\" \"$((2 * V))\" > \"$2\"\n").unwrap();
    fs::set_permissions(&solver, fs::Permissions::from_mode(0o700)).unwrap();
    let data = d.path().join("calibration.csv");
    let holdout = d.path().join("holdout.csv");
    let config = d.path().join("fit.json");
    let validation = d.path().join("validation.json");
    fs::write(&data, "time,value\n0,0\n1,20\n2,40\n").unwrap();
    fs::write(&holdout, "time,value\n0.5,10\n1.5,30\n").unwrap();
    fs::write(&config, serde_json::to_vec(&serde_json::json!({"schema":"heart-svzerod-grid-fit-v1","pointer":"/vessels/0/R","candidates":[10.0,20.0],"field":"a","objective":"rmse","time_scale":1.0,"time_offset":0.0,"value_scale":1.0,"value_offset":0.0,"time_unit":"s","value_unit":"units","provenance":"synthetic calibration"})).unwrap()).unwrap();
    fs::write(&validation, serde_json::to_vec(&serde_json::json!({"schema":"heart-svzerod-fit-validation-v1","channels":[{"field":"a","time_scale":1.0,"time_offset":0.0,"value_scale":1.0,"value_offset":0.0,"time_unit":"s","value_unit":"units","provenance":"synthetic holdout"}]})).unwrap()).unwrap();
    let execute = |out: &Path, data_file: &Path| {
        Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
            .args(["fit-0d", "--solver"])
            .arg(&solver)
            .arg("--case")
            .arg(&case)
            .arg("--data")
            .arg(&data)
            .arg("--config")
            .arg(&config)
            .arg("--output")
            .arg(out)
            .arg("--validation-config")
            .arg(&validation)
            .arg("--validation-data")
            .arg(data_file)
            .output()
            .unwrap()
    };
    let output = d.path().join("success");
    let result = execute(&output, &holdout);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(output.join("validation.json")).unwrap()).unwrap();
    assert_eq!(report["status"], "completed");
    assert_eq!(report["best_candidate"], "candidate-001");
    assert_eq!(
        report["validation"]["channels"][0]["root_mean_square_error"],
        0.0
    );
    assert!(output.join("fit.json").exists());
    let reuse = d.path().join("reuse");
    assert!(!execute(&reuse, &data).status.success());
    assert!(!reuse.exists());
    fs::write(&holdout, "time,value\n3,60\n").unwrap();
    let failed = d.path().join("failed-validation");
    assert!(!execute(&failed, &holdout).status.success());
    assert!(failed.join("fit.json").exists());
    assert!(failed.join("validation-failure.json").exists());
    assert!(!failed.join("validation.json").exists());
}
