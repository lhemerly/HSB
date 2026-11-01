#![cfg(target_os = "linux")]
use std::{
    fs,
    os::unix::fs::PermissionsExt,
    path::Path,
    process::{Command, Output},
};

fn report(run: &Path, out: &Path, start: &str, volume: &str) -> Output {
    Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
        .arg("cardiac-cycle")
        .arg("--run")
        .arg(run)
        .args([
            "--chamber",
            "synthetic",
            "--volume-field",
            volume,
            "--pressure-field",
            "p",
            "--flow-field",
            "q",
            "--start",
            start,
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
        .arg(out)
        .output()
        .unwrap()
}

#[test]
fn reports_a_cycle_and_rejects_bad_windows_and_changed_runs() {
    let dir = tempfile::tempdir().unwrap();
    let case = dir.path().join("case.json");
    let solver = dir.path().join("solver");
    let run = dir.path().join("run");
    fs::write(&case,r#"{"simulation_parameters":{"number_of_cardiac_cycles":1,"number_of_time_pts_per_cardiac_cycle":3,"output_variable_based":true,"output_all_cycles":true,"cardiac_period":2.0}}"#).unwrap();
    fs::write(&solver,"#!/bin/sh\nprintf 'name,time,y\\nv,0,100\\nv,1,60\\nv,2,100\\np,0,5\\np,1,10\\np,2,5\\nq,0,1\\nq,1,-1\\nq,2,1\\n' > \"$2\"\n").unwrap();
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
    let out = dir.path().join("report");
    let result = report(&run, &out, "0", "v");
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let j: serde_json::Value =
        serde_json::from_slice(&fs::read(out.join("cardiac-cycle.json")).unwrap()).unwrap();
    assert_eq!(j["result"]["volume_swing"], 40.0);
    assert_eq!(j["result"]["volume_swing_fraction_percent"], 40.0);
    assert_eq!(j["result"]["forward_flow_integral"], 0.5);
    assert_eq!(j["result"]["reverse_flow_integral_magnitude"], 0.5);
    assert_eq!(
        fs::read_to_string(out.join("cycle.csv"))
            .unwrap()
            .lines()
            .count(),
        4
    );
    assert!(!report(&run, &out, "0", "v").status.success());
    let bad = dir.path().join("bad");
    assert!(!report(&run, &bad, "0.1", "v").status.success());
    assert!(!report(&run, &bad, "0", "missing").status.success());
    assert!(!report(&run, &bad, "0", "p").status.success());
    fs::write(run.join("output.csv"), "changed").unwrap();
    assert!(!report(&run, &bad, "0", "v").status.success());
    assert!(!bad.exists());
}
