#![cfg(target_os = "linux")]
use sha2::{Digest, Sha256};
use std::{
    fs,
    os::unix::fs::PermissionsExt,
    path::Path,
    process::{Command, Output},
};

fn compare(run: &Path, data: &Path, output: &Path, node: &str, axis: &str) -> Output {
    Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
        .arg("compare-1d-data")
        .arg("--run")
        .arg(run)
        .arg("--data")
        .arg(data)
        .args([
            "--segment",
            "seg0",
            "--node",
            node,
            "--field",
            "flow",
            "--output",
        ])
        .arg(output)
        .args([
            "--time-axis",
            axis,
            "--time-scale",
            "1000",
            "--time-offset",
            "2",
            "--value-scale",
            "2",
            "--value-offset",
            "1",
            "--time-unit",
            "ms",
            "--value-unit",
            "arbitrary",
            "--role",
            "validation",
            "--provenance",
            "synthetic test",
        ])
        .output()
        .unwrap()
}

#[test]
fn compares_interpolated_values_and_rejects_bad_or_tampered_runs() {
    let dir = tempfile::tempdir().unwrap();
    let case = dir.path().join("case.in");
    let solver = dir.path().join("solver");
    let run = dir.path().join("run");
    let data = dir.path().join("data.csv");
    fs::write(&case, "MODEL m_\nNODE 0 0 0 0\nNODE 1 0 0 1\nSEGMENT seg0 0 1 2 0 1 1 1 0 MAT1 NONE 0 0 0 RCR OUT\nDATATABLE OUT LIST\n0 1\nENDDATATABLE\nSOLVEROPTIONS 0.1 1 2 2 OUT FLOW 1e-8 1 1\nMATERIAL MAT1 OLUFSEN 1 1 0 1 1 1 1\nOUTPUT TEXT\n").unwrap();
    fs::write(&solver, "#!/bin/sh\nfor field in pressure flow area; do printf '1 3 5\\n2 4 6\\n1 3 5\\n' > m_seg0_${field}.dat; done\nprintf '  Time = 0.1, Mass = 0\\n  Time = 0.2, Mass = 0\\nCompleted!\\n'\n").unwrap();
    fs::set_permissions(&solver, fs::Permissions::from_mode(0o700)).unwrap();
    let output = Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
        .arg("run-1d")
        .arg("--solver")
        .arg(&solver)
        .arg("--case")
        .arg(&case)
        .arg("--output")
        .arg(&run)
        .args(["--units", "unverified", "--provenance", "synthetic"])
        .output()
        .unwrap();
    assert!(
        output.status.success(),
        "{}",
        String::from_utf8_lossy(&output.stderr)
    );
    fs::write(&data, "time,value,stddev\n52,1,2\n152,4,1\n").unwrap();
    let out = dir.path().join("comparison");
    let result = compare(&run, &data, &out, "1", "input-grid");
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(out.join("comparison.json")).unwrap()).unwrap();
    assert_eq!(report["result"]["pairs"][0]["prediction"], 7.0);
    assert_eq!(report["result"]["pairs"][1]["prediction"], 11.0);
    assert_eq!(report["result"]["bias"], 6.5);
    assert_eq!(report["result"]["pairs"][0]["standardized_residual"], 3.0);
    assert_eq!(report["log_checked_steps"], 2);
    assert!(
        !compare(&run, &data, &out, "1", "input-grid")
            .status
            .success()
    );
    let bad = dir.path().join("bad");
    assert!(
        !compare(&run, &data, &bad, "3", "input-grid")
            .status
            .success()
    );
    assert!(
        !compare(&run, &data, &bad, "1", "unspecified")
            .status
            .success()
    );
    fs::write(&data, "time,value\n203,1\n").unwrap();
    assert!(
        !compare(&run, &data, &bad, "1", "input-grid")
            .status
            .success()
    );
    fs::write(&data, "time,value\n52,1\n").unwrap();
    let receipt_path = run.join("execution.json");
    let original_receipt = fs::read(&receipt_path).unwrap();
    let mut old_receipt: serde_json::Value = serde_json::from_slice(&original_receipt).unwrap();
    old_receipt
        .as_object_mut()
        .unwrap()
        .remove("solver_log_sha256");
    fs::write(&receipt_path, serde_json::to_vec(&old_receipt).unwrap()).unwrap();
    assert!(
        !compare(&run, &data, &bad, "1", "input-grid")
            .status
            .success()
    );
    fs::write(&receipt_path, original_receipt).unwrap();
    let csv = run.join("results.csv");
    let original_csv = fs::read(&csv).unwrap();
    fs::write(&csv, b"changed").unwrap();
    assert!(
        !compare(&run, &data, &bad, "1", "input-grid")
            .status
            .success()
    );
    fs::write(&csv, original_csv).unwrap();
    let source = run.join("source.in");
    let original_source = fs::read(&source).unwrap();
    fs::write(&source, b"changed").unwrap();
    assert!(
        !compare(&run, &data, &bad, "1", "input-grid")
            .status
            .success()
    );
    fs::write(&source, original_source).unwrap();
    let log = run.join("solver.log");
    fs::write(
        &log,
        "Time = 0.1, Mass = 0\nTime = 0.1, Mass = 0\nCompleted!\n",
    )
    .unwrap();
    let rewrite_log_hash = || {
        let path = run.join("execution.json");
        let mut receipt: serde_json::Value =
            serde_json::from_slice(&fs::read(&path).unwrap()).unwrap();
        receipt["solver_log_sha256"] =
            serde_json::json!(format!("{:x}", Sha256::digest(fs::read(&log).unwrap())));
        fs::write(path, serde_json::to_vec(&receipt).unwrap()).unwrap();
    };
    rewrite_log_hash();
    assert!(
        !compare(&run, &data, &bad, "1", "input-grid")
            .status
            .success()
    );
    fs::write(
        &log,
        "Time = 0.1, Mass = 0\nError: Newton not converged\nTime = 0.2, Mass = 0\nCompleted!\n",
    )
    .unwrap();
    rewrite_log_hash();
    assert!(
        !compare(&run, &data, &bad, "1", "input-grid")
            .status
            .success()
    );
    assert!(!bad.exists());
}
