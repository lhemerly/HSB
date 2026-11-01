#![cfg(target_os = "linux")]
use std::{fs, path::Path, process::Command};

#[test]
fn coupled_admission_and_zero_exit_without_native_outputs_fail_closed() {
    let base =
        Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/svmultiphysics-lv-coupled");
    let tmp = tempfile::tempdir().unwrap();
    let case = tmp.path().join("input");
    fs::create_dir(&case).unwrap();
    let manifest: serde_json::Value = serde_json::from_str(include_str!(
        "../../../docs/evidence/svmultiphysics-lv-coupled-reference.json"
    ))
    .unwrap();
    for name in manifest["files"]
        .as_object()
        .unwrap()
        .keys()
        .map(String::as_str)
        .chain(std::iter::once("result_003.vtu"))
    {
        let dest = case.join(name);
        fs::create_dir_all(dest.parent().unwrap()).unwrap();
        fs::copy(base.join(name), dest).unwrap();
    }
    // The inert executable never loads this synthetic library fixture.
    let library = tmp.path().join("inert-library");
    fs::write(&library, b"admission fixture only").unwrap();
    let run = |out: &Path, include_library: bool| {
        let mut c = Command::new(env!("CARGO_BIN_EXE_hemo-sim"));
        c.args(["couple-lv", "--solver", "/usr/bin/true", "--case-dir"])
            .arg(&case)
            .arg("--runtime-prefix")
            .arg(tmp.path())
            .arg("--library-dir")
            .arg(tmp.path())
            .arg("--output")
            .arg(out);
        if include_library {
            c.arg("--zero-d-library").arg(&library);
        }
        c.output().unwrap()
    };
    let missing = tmp.path().join("missing-library");
    assert!(!run(&missing, false).status.success());
    assert!(!missing.exists());
    let empty = tmp.path().join("no-output");
    assert!(!run(&empty, true).status.success());
    let receipt: serde_json::Value =
        serde_json::from_slice(&fs::read(empty.join("execution.json")).unwrap()).unwrap();
    assert_eq!(receipt["status"], "failed");
    assert_eq!(receipt["exit_code"], 0);
    assert_eq!(receipt["benchmark_acceptance"], "not_evaluated");
    assert!(!run(&empty, true).status.success());
    assert_eq!(
        fs::read(empty.join("original-case/solver.xml")).unwrap(),
        fs::read(base.join("solver.xml")).unwrap()
    );
    assert!(
        fs::read_to_string(empty.join("case/solver.xml"))
            .unwrap()
            .contains("./libsvzero_interface.so")
    );
    fs::write(case.join("svzerod_3Dcoupling.json"), b"{}").unwrap();
    let changed = tmp.path().join("changed-circuit");
    assert!(!run(&changed, true).status.success());
    assert!(!changed.exists());
}
