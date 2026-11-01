//! Bundled public data with an explicitly fake executable; no native physics claim.
use serde_json::Value;
use std::{
    fs,
    path::{Path, PathBuf},
    process::Command,
};

fn copy_tree(source: &Path, destination: &Path) {
    fs::create_dir(destination).unwrap();
    for item in fs::read_dir(source).unwrap() {
        let item = item.unwrap();
        let target = destination.join(item.file_name());
        if item.file_type().unwrap().is_dir() {
            copy_tree(&item.path(), &target);
        } else {
            fs::copy(item.path(), target).unwrap();
        }
    }
}

#[test]
#[cfg(target_os = "linux")]
fn pinned_lv_rejects_no_result_changed_input_and_existing_destination() {
    let root = tempfile::tempdir().unwrap();
    let case = root.path().join("case");
    copy_tree(
        &PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../examples/svmultiphysics-lv"),
        &case,
    );
    let output = root.path().join("run");
    let run = |source: &Path, target: &Path| {
        Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
            .args(["run-3d-lv", "--solver", "/usr/bin/true", "--case-dir"])
            .arg(source)
            .arg("--runtime-prefix")
            .arg(root.path())
            .arg("--library-dir")
            .arg(root.path())
            .arg("--output")
            .arg(target)
            .output()
            .unwrap()
    };
    assert!(!run(&case, &output).status.success());
    let before = fs::read(output.join("execution.json")).unwrap();
    let value: Value = serde_json::from_slice(&before).unwrap();
    assert_eq!(value["status"], "failed");
    assert_eq!(value["exit_code"], 0);
    assert_eq!(value["schema"], "heart-svmultiphysics-lv-cli-v1");
    assert!(!output.join("index.html").exists());
    assert!(!run(&case, &output).status.success());
    assert_eq!(fs::read(output.join("execution.json")).unwrap(), before);
    let changed = case.join("endo_pressure.dat");
    let mut bytes = fs::read(&changed).unwrap();
    bytes[0] = b'3';
    fs::write(changed, bytes).unwrap();
    let absent = root.path().join("changed-run");
    assert!(!run(&case, &absent).status.success());
    assert!(!absent.exists());
}
