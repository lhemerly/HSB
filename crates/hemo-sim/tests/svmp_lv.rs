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

#[test]
#[cfg(target_os = "linux")]
fn inflation_rejects_invalid_controls_and_retains_original_effective_inputs() {
    let root = tempfile::tempdir().unwrap();
    let case = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../../examples/svmultiphysics-lv");
    let run = |dt: &str, target: &Path| {
        Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
            .args(["inflate-lv", "--solver", "/usr/bin/true", "--case-dir"])
            .arg(&case)
            .arg("--runtime-prefix")
            .arg(root.path())
            .arg("--library-dir")
            .arg(root.path())
            .args([
                "--time-step",
                dt,
                "--end-pressure-pa",
                "500",
                "--young-modulus-pa",
                "20000",
                "--output",
            ])
            .arg(target)
            .output()
            .unwrap()
    };
    let bad = root.path().join("bad");
    assert!(!run("0.02", &bad).status.success());
    assert!(!bad.exists());
    let output = root.path().join("run");
    assert!(!run("0.005", &output).status.success());
    let receipt: Value =
        serde_json::from_slice(&fs::read(output.join("execution.json")).unwrap()).unwrap();
    assert_eq!(receipt["status"], "failed");
    assert_eq!(receipt["exit_code"], 0);
    assert_eq!(receipt["schema"], "heart-svmultiphysics-lv-inflation-v1");
    assert_eq!(
        fs::read(output.join("original-case/solver.xml")).unwrap(),
        fs::read(case.join("solver.xml")).unwrap()
    );
    let effective = fs::read_to_string(output.join("case/solver.xml")).unwrap();
    assert!(effective.contains("<Elasticity_modulus> 200000 </Elasticity_modulus>"));
    assert!(!output.join("index.html").exists());
}
