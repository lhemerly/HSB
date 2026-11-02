#![cfg(target_os = "linux")]
use serde_json::Value;
use std::{
    fs,
    path::{Path, PathBuf},
    process::{Command, Stdio},
    thread,
    time::{Duration, Instant},
};

fn fixture() -> (tempfile::TempDir, PathBuf, PathBuf, PathBuf) {
    let root = tempfile::tempdir().unwrap();
    let case = root.path().join("case with spaces");
    assert!(
        Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
            .args(["prepare-solid-demo", "--divisions", "2", "--output"])
            .arg(&case)
            .output()
            .unwrap()
            .status
            .success()
    );
    let solver = root.path().join("solver with spaces");
    let pid = root.path().join("child.pid");
    use std::os::unix::fs::PermissionsExt;
    let quoted = pid.to_str().unwrap().replace('\'', "'\\''");
    fs::write(
        &solver,
        format!("#!/bin/sh\necho $$ > '{quoted}'\nexec /bin/sleep 30\n"),
    )
    .unwrap();
    fs::set_permissions(&solver, fs::Permissions::from_mode(0o700)).unwrap();
    (root, case, solver, pid)
}
fn command(case: &Path, solver: &Path, root: &Path, output: &Path) -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_hemo-sim"));
    c.args(["solid-3d", "--case"])
        .arg(case.join("case.json"))
        .arg("--solver")
        .arg(solver)
        .arg("--runtime-prefix")
        .arg(root)
        .arg("--library-dir")
        .arg(root)
        .arg("--output")
        .arg(output)
        .stdout(Stdio::null())
        .stderr(Stdio::null());
    c
}
fn started(path: &Path) -> u32 {
    let start = Instant::now();
    loop {
        if let Ok(bytes) = fs::read_to_string(path) {
            return bytes.trim().parse().unwrap();
        }
        assert!(start.elapsed() < Duration::from_secs(5));
        thread::sleep(Duration::from_millis(10));
    }
}
fn live(pid: u32) -> bool {
    fs::read_to_string(format!("/proc/{pid}/stat"))
        .ok()
        .is_some_and(|s| {
            s.rsplit_once(')')
                .is_some_and(|(_, tail)| !matches!(tail.split_whitespace().next(), Some("Z" | "X")))
        })
}
#[test]
fn cancellation_reaps_native_child_and_retains_cancelled_receipt() {
    let (root, case, solver, pid) = fixture();
    let output = root.path().join("cancelled");
    let cancel = root.path().join("cancel");
    let mut child = command(&case, &solver, root.path(), &output)
        .arg("--cancel-file")
        .arg(&cancel)
        .spawn()
        .unwrap();
    let id = started(&pid);
    fs::write(cancel, b"cancel").unwrap();
    let start = Instant::now();
    loop {
        if let Some(status) = child.try_wait().unwrap() {
            assert!(!status.success());
            break;
        }
        assert!(start.elapsed() < Duration::from_secs(5));
        thread::sleep(Duration::from_millis(10));
    }
    assert!(!live(id));
    let record: Value =
        serde_json::from_slice(&fs::read(output.join("execution.json")).unwrap()).unwrap();
    assert_eq!(record["status"], "cancelled");
}
#[test]
fn terminating_runner_stops_native_compute_child() {
    let (root, case, solver, pid) = fixture();
    let output = root.path().join("interrupted");
    let mut child = command(&case, &solver, root.path(), &output)
        .spawn()
        .unwrap();
    let id = started(&pid);
    child.kill().unwrap();
    child.wait().unwrap();
    let start = Instant::now();
    while live(id) && start.elapsed() < Duration::from_secs(3) {
        thread::sleep(Duration::from_millis(10));
    }
    if live(id) {
        let _ = Command::new("/bin/kill")
            .arg("-KILL")
            .arg(id.to_string())
            .status();
        panic!("owned native child survived runner termination");
    }
}
