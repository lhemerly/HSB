#![cfg(target_os = "linux")]
use std::{fs, path::Path, process::Command};

#[test]
#[ignore = "requires downloaded pinned public pipe; set HEART_SVMP_PIPE_CASE"]
fn zero_exit_without_output_and_changed_inputs_are_rejected() {
    let source = std::env::var_os("HEART_SVMP_PIPE_CASE").expect("HEART_SVMP_PIPE_CASE");
    let source = Path::new(&source);
    let manifest: serde_json::Value = serde_json::from_str(include_str!(
        "../../../docs/evidence/svmultiphysics-pipe-reference.json"
    ))
    .unwrap();
    let tmp = tempfile::tempdir().unwrap();
    let input = tmp.path().join("input");
    fs::create_dir(&input).unwrap();
    for name in manifest["files"]
        .as_object()
        .unwrap()
        .keys()
        .map(String::as_str)
        .chain(std::iter::once("result_005.vtu"))
    {
        let destination = input.join(name);
        fs::create_dir_all(destination.parent().unwrap()).unwrap();
        fs::copy(source.join(name), destination).unwrap();
    }
    let run = |out: &Path| {
        Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
            .args(["run-3d-pipe", "--solver", "/usr/bin/true", "--case-dir"])
            .arg(&input)
            .arg("--runtime-prefix")
            .arg(tmp.path())
            .arg("--library-dir")
            .arg(tmp.path())
            .arg("--output")
            .arg(out)
            .output()
            .unwrap()
    };
    let output = tmp.path().join("missing-result");
    assert!(!run(&output).status.success());
    let receipt: serde_json::Value =
        serde_json::from_slice(&fs::read(output.join("execution.json")).unwrap()).unwrap();
    assert_eq!(receipt["status"], "failed");
    assert_eq!(receipt["exit_code"], 0);
    assert_eq!(receipt["benchmark_acceptance"], "not_evaluated");
    assert!(!run(&output).status.success());
    let mut xml = fs::read(input.join("solver.xml")).unwrap();
    xml.push(b' ');
    fs::write(input.join("solver.xml"), xml).unwrap();
    let rejected = tmp.path().join("changed-input");
    assert!(!run(&rejected).status.success());
    assert!(!rejected.exists());
}
