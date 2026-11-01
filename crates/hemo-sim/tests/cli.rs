#![cfg(target_os = "linux")]
use std::{fs, os::unix::fs::PermissionsExt, process::Command};

#[test]
fn runs_trusted_solver_and_records_success_and_failure() {
    let dir = tempfile::tempdir().unwrap();
    let case = dir.path().join("case.json");
    fs::write(&case, br#"{"simulation_parameters":{"number_of_cardiac_cycles":1,"number_of_time_pts_per_cardiac_cycle":3,"output_variable_based":true,"output_all_cycles":true},"vessels":[{"R":10.0}]}"#).unwrap();
    let solver = dir.path().join("solver");
    fs::write(
        &solver,
        "#!/bin/sh\nif grep -q '12.5' \"$1\"; then\n  printf 'name,time,y\\na,0,1\\na,1,3\\na,2,5\\n' > \"$2\"\nelse\n  printf 'name,time,y\\na,0,1\\na,1,2\\na,2,3\\n' > \"$2\"\nfi\n",
    )
    .unwrap();
    fs::set_permissions(&solver, fs::Permissions::from_mode(0o700)).unwrap();
    let output = dir.path().join("run");
    let run = || {
        Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
            .arg("--solver")
            .arg(&solver)
            .arg("--case")
            .arg(&case)
            .arg("--output")
            .arg(&output)
            .args([
                "--units",
                "unverified",
                "--provenance",
                "synthetic test",
                "--set",
                "/vessels/0/R=12.5",
            ])
            .output()
            .unwrap()
    };
    let result = run();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let receipt: serde_json::Value =
        serde_json::from_slice(&fs::read(output.join("execution.json")).unwrap()).unwrap();
    assert_eq!(receipt["status"], "passed");
    assert_eq!(receipt["changes"][0]["pointer"], "/vessels/0/R");
    assert_eq!(receipt["changes"][0]["original"], 10.0);
    assert_eq!(receipt["changes"][0]["replacement"], 12.5);
    let original: serde_json::Value =
        serde_json::from_slice(&fs::read(output.join("source.json")).unwrap()).unwrap();
    let modified: serde_json::Value =
        serde_json::from_slice(&fs::read(output.join("case.json")).unwrap()).unwrap();
    assert_eq!(original["vessels"][0]["R"], 10.0);
    assert_eq!(modified["vessels"][0]["R"], 12.5);
    assert_eq!(receipt["result"]["summary"]["samples_per_field"], 3);
    let plot = fs::read(output.join("plot.html")).unwrap();
    assert!(
        plot.windows(b"trace-data".len())
            .any(|part| part == b"trace-data")
    );
    assert_eq!(
        fs::metadata(output.join("plot.html"))
            .unwrap()
            .permissions()
            .mode()
            & 0o777,
        0o600
    );
    assert_eq!(
        fs::metadata(&output).unwrap().permissions().mode() & 0o777,
        0o700
    );
    assert_eq!(
        fs::metadata(output.join("case.json"))
            .unwrap()
            .permissions()
            .mode()
            & 0o777,
        0o600
    );
    assert_eq!(
        fs::metadata(output.join("source.json"))
            .unwrap()
            .permissions()
            .mode()
            & 0o777,
        0o600
    );
    assert!(!run().status.success());

    let invalid = dir.path().join("invalid-change");
    let result = Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
        .arg("--solver")
        .arg(&solver)
        .arg("--case")
        .arg(&case)
        .arg("--output")
        .arg(&invalid)
        .args([
            "--units",
            "unverified",
            "--provenance",
            "synthetic test",
            "--set",
            "/vessels/0/R=NaN",
        ])
        .output()
        .unwrap();
    assert!(!result.status.success());
    assert!(!invalid.exists());

    let baseline = dir.path().join("baseline");
    let baseline_run = Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
        .arg("--solver")
        .arg(&solver)
        .arg("--case")
        .arg(&case)
        .arg("--output")
        .arg(&baseline)
        .args([
            "--units",
            "unverified",
            "--provenance",
            "synthetic baseline",
        ])
        .output()
        .unwrap();
    assert!(
        baseline_run.status.success(),
        "{}",
        String::from_utf8_lossy(&baseline_run.stderr)
    );
    let comparison = dir.path().join("comparison");
    let compare = |dest: &std::path::Path| {
        Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
            .arg("compare")
            .arg("--baseline")
            .arg(&baseline)
            .arg("--candidate")
            .arg(&output)
            .arg("--output")
            .arg(dest)
            .output()
            .unwrap()
    };
    let result = compare(&comparison);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let result: serde_json::Value =
        serde_json::from_slice(&fs::read(comparison.join("comparison.json")).unwrap()).unwrap();
    assert_eq!(result["fields"][0]["max_absolute_difference"], 2.0);
    assert_eq!(result["fields"][0]["mean_difference"], 1.0);
    assert_eq!(result["fields"][0]["final_difference"], 2.0);
    assert!(
        (result["fields"][0]["rms_difference"].as_f64().unwrap() - (5.0_f64 / 3.0).sqrt()).abs()
            < 1e-14
    );
    assert_eq!(
        fs::metadata(comparison.join("comparison.html"))
            .unwrap()
            .permissions()
            .mode()
            & 0o777,
        0o600
    );
    assert!(!compare(&comparison).status.success());

    let observations = dir.path().join("observations.csv");
    fs::write(&observations, "time,value,stddev\n1,16,2\n2,17,1\n5,33,4\n").unwrap();
    let data_output = dir.path().join("observation-comparison");
    let compare_data = |input: &std::path::Path, dest: &std::path::Path| {
        Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
            .arg("compare-data")
            .arg("--run")
            .arg(&baseline)
            .arg("--data")
            .arg(input)
            .arg("--field")
            .arg("a")
            .arg("--output")
            .arg(dest)
            .args([
                "--time-scale",
                "2",
                "--time-offset",
                "1",
                "--value-scale",
                "10",
                "--value-offset",
                "5",
                "--time-unit",
                "s",
                "--value-unit",
                "test units",
                "--role",
                "validation",
                "--provenance",
                "synthetic test",
            ])
            .output()
            .unwrap()
    };
    let compared = compare_data(&observations, &data_output);
    assert!(
        compared.status.success(),
        "{}",
        String::from_utf8_lossy(&compared.stderr)
    );
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(data_output.join("comparison.json")).unwrap()).unwrap();
    let metrics = &report["result"];
    assert_eq!(metrics["sample_count"], 3);
    assert_eq!(metrics["pairs"][1]["prediction"], 20.0);
    assert_eq!(metrics["pairs"][1]["residual"], 3.0);
    assert!((metrics["bias"].as_f64().unwrap() - 4.0 / 3.0).abs() < 1e-14);
    assert_eq!(metrics["mean_absolute_error"], 2.0);
    assert!(
        (metrics["root_mean_square_error"].as_f64().unwrap() - (14.0_f64 / 3.0).sqrt()).abs()
            < 1e-14
    );
    assert!(
        (metrics["standardized_rmse"].as_f64().unwrap() - (9.5_f64 / 3.0).sqrt()).abs() < 1e-14
    );
    assert_eq!(report["role_asserted"], "validation");
    assert_eq!(
        fs::read(data_output.join("observations.csv")).unwrap(),
        fs::read(&observations).unwrap()
    );
    assert_eq!(
        fs::metadata(data_output.join("comparison.json"))
            .unwrap()
            .permissions()
            .mode()
            & 0o777,
        0o600
    );
    assert!(!compare_data(&observations, &data_output).status.success());
    let bad_data = dir.path().join("out-of-range.csv");
    fs::write(&bad_data, "time,value\n0,1\n").unwrap();
    let bad_output = dir.path().join("bad-observation-comparison");
    assert!(!compare_data(&bad_data, &bad_output).status.success());
    assert!(!bad_output.exists());

    let roundoff_data = dir.path().join("roundoff.csv");
    fs::write(&roundoff_data, "time,value\n5.000000000000001,25\n").unwrap();
    let strict_output = dir.path().join("strict-roundoff");
    assert!(
        !compare_data(&roundoff_data, &strict_output)
            .status
            .success()
    );
    let snapped_output = dir.path().join("snapped-roundoff");
    let snapped = Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
        .args(["compare-data", "--run"])
        .arg(&baseline)
        .arg("--data")
        .arg(&roundoff_data)
        .args(["--field", "a", "--output"])
        .arg(&snapped_output)
        .args([
            "--time-scale",
            "2",
            "--time-offset",
            "1",
            "--value-scale",
            "10",
            "--value-offset",
            "5",
            "--time-unit",
            "s",
            "--value-unit",
            "test units",
            "--role",
            "unspecified",
            "--provenance",
            "roundoff test",
            "--endpoint-time-tolerance",
            "1e-12",
        ])
        .output()
        .unwrap();
    assert!(
        snapped.status.success(),
        "{}",
        String::from_utf8_lossy(&snapped.stderr)
    );
    let snapped_report: serde_json::Value =
        serde_json::from_slice(&fs::read(snapped_output.join("comparison.json")).unwrap()).unwrap();
    assert_eq!(snapped_report["endpoint_time_tolerance"], 1e-12);
    assert_eq!(snapped_report["result"]["endpoint_snap_count"], 1);
    assert_eq!(snapped_report["result"]["pairs"][0]["evaluation_time"], 5.0);

    fs::write(
        baseline.join("output.csv"),
        b"name,time,y\na,0,99\na,1,99\na,2,99\n",
    )
    .unwrap();
    let tampered_data_run = dir.path().join("tampered-data-run");
    assert!(
        !compare_data(&observations, &tampered_data_run)
            .status
            .success()
    );
    assert!(!tampered_data_run.exists());

    fs::write(output.join("case.json"), b"{}").unwrap();
    let tampered = dir.path().join("tampered");
    assert!(!compare(&tampered).status.success());
    assert!(!tampered.exists());

    fs::write(&solver, "#!/bin/sh\nexit 7\n").unwrap();
    let failed = dir.path().join("failed");
    let result = Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
        .arg("--solver")
        .arg(&solver)
        .arg("--case")
        .arg(&case)
        .arg("--output")
        .arg(&failed)
        .args(["--units", "unverified", "--provenance", "synthetic failure"])
        .output()
        .unwrap();
    assert!(!result.status.success());
    let receipt: serde_json::Value =
        serde_json::from_slice(&fs::read(failed.join("execution.json")).unwrap()).unwrap();
    assert_eq!(receipt["status"], "failed");
    assert_eq!(receipt["exit_code"], 7);
}
