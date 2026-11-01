#![cfg(target_os = "linux")]
use std::{
    fs,
    os::unix::fs::PermissionsExt,
    path::Path,
    process::{Command, Output},
};

fn balance(run: &Path, cycle: &Path, out: &Path, inflow: &str, sign: &str, factor: &str) -> Output {
    Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
        .arg("cardiac-balance")
        .arg("--run")
        .arg(run)
        .arg("--cycle")
        .arg(cycle)
        .args([
            "--inflow-field",
            inflow,
            "--inflow-sign",
            sign,
            "--outflow-sign",
            "1",
            "--flow-time-to-volume",
            factor,
            "--provenance",
            "synthetic",
            "--output",
        ])
        .arg(out)
        .output()
        .unwrap()
}

#[test]
fn checks_balance_and_rejects_mismatches() {
    let dir = tempfile::tempdir().unwrap();
    let case = dir.path().join("case.json");
    let solver = dir.path().join("solver");
    let run = dir.path().join("run");
    let cycle = dir.path().join("cycle");
    fs::write(&case,r#"{"simulation_parameters":{"number_of_cardiac_cycles":1,"number_of_time_pts_per_cardiac_cycle":3,"output_variable_based":true,"output_all_cycles":true,"cardiac_period":2.0}}"#).unwrap();
    fs::write(&solver,"#!/bin/sh\nprintf 'name,time,y\\nv,0,100\\nv,1,101\\nv,2,100\\np,0,5\\np,1,10\\np,2,5\\nqi,0,2\\nqi,1,2\\nqi,2,-2\\nqo,0,1\\nqo,1,1\\nqo,2,1\\n' > \"$2\"\n").unwrap();
    fs::set_permissions(&solver, fs::Permissions::from_mode(0o700)).unwrap();
    let result = Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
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
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let result = Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
        .arg("cardiac-cycle")
        .arg("--run")
        .arg(&run)
        .args([
            "--chamber",
            "synthetic",
            "--volume-field",
            "v",
            "--pressure-field",
            "p",
            "--flow-field",
            "qo",
            "--start",
            "0",
            "--time-unit",
            "time",
            "--volume-unit",
            "volume",
            "--pressure-unit",
            "pressure",
            "--flow-unit",
            "flow",
            "--provenance",
            "synthetic",
            "--output",
        ])
        .arg(&cycle)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let out = dir.path().join("balance");
    let result = balance(&run, &cycle, &out, "qi", "1", "1");
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(out.join("cardiac-balance.json")).unwrap()).unwrap();
    assert_eq!(report["result"]["interval_count"], 2);
    assert_eq!(report["result"]["integrated_inflow_volume"], 2.0);
    assert_eq!(report["result"]["integrated_outflow_volume"], 2.0);
    assert_eq!(report["result"]["max_absolute_interval_residual"], 0.0);
    assert_eq!(
        fs::read_to_string(out.join("balance.csv"))
            .unwrap()
            .lines()
            .count(),
        3
    );
    assert!(!balance(&run, &cycle, &out, "qi", "1", "1").status.success());
    let bad = dir.path().join("bad");
    assert!(!balance(&run, &cycle, &bad, "qo", "1", "1").status.success());
    assert!(
        !balance(&run, &cycle, &bad, "missing", "1", "1")
            .status
            .success()
    );
    assert!(!balance(&run, &cycle, &bad, "qi", "0", "1").status.success());
    assert!(!balance(&run, &cycle, &bad, "qi", "1", "0").status.success());
    let reverse = dir.path().join("reverse");
    assert!(
        balance(&run, &cycle, &reverse, "qi", "-1", "1")
            .status
            .success()
    );
    let r: serde_json::Value =
        serde_json::from_slice(&fs::read(reverse.join("cardiac-balance.json")).unwrap()).unwrap();
    assert!(
        r["result"]["max_absolute_interval_residual"]
            .as_f64()
            .unwrap()
            > 0.0
    );
    let csv = cycle.join("cycle.csv");
    let old = fs::read(&csv).unwrap();
    fs::write(&csv, "changed").unwrap();
    assert!(!balance(&run, &cycle, &bad, "qi", "1", "1").status.success());
    fs::write(&csv, old).unwrap();
    fs::write(run.join("output.csv"), "changed").unwrap();
    assert!(!balance(&run, &cycle, &bad, "qi", "1", "1").status.success());
    assert!(!bad.exists());
}
