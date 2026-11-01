#![cfg(target_os = "linux")]
use std::{fs, os::unix::fs::PermissionsExt, process::Command};

#[test]
fn failed_stage_is_retained_and_later_stages_are_not_run() {
    let tmp = tempfile::tempdir().unwrap();
    let solver = tmp.path().join("failing-solver");
    fs::write(&solver, "#!/bin/sh\nexit 7\n").unwrap();
    fs::set_permissions(&solver, fs::Permissions::from_mode(0o700)).unwrap();
    let output = tmp.path().join("suite with spaces");
    let run = || {
        Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
            .args(["demo-suite", "--solver-0d"])
            .arg(&solver)
            .arg("--solver-1d")
            .arg(&solver)
            .arg("--output")
            .arg(&output)
            .output()
            .unwrap()
    };
    assert!(!run().status.success());
    let bytes = fs::read(output.join("suite.json")).unwrap();
    let report: serde_json::Value = serde_json::from_slice(&bytes).unwrap();
    assert_eq!(report["status"], "failed");
    assert_eq!(report["stages"][0]["status"], "failed");
    for stage in &report["stages"].as_array().unwrap()[1..] {
        assert_eq!(stage["status"], "not_run");
    }
    let execution: serde_json::Value =
        serde_json::from_slice(&fs::read(output.join("baseline/execution.json")).unwrap()).unwrap();
    assert_eq!(execution["exit_code"], 7);
    assert!(!output.join("candidate").exists());
    assert!(output.join("index.html").exists());
    assert!(!run().status.success());
    assert_eq!(fs::read(output.join("suite.json")).unwrap(), bytes);
    assert!(!output.join("suite.next.json").exists());
}
