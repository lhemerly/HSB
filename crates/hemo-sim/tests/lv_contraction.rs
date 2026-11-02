//! Admission/failure controls use /usr/bin/true; they make no native physics claim.
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{fs, path::Path, process::Command};

fn copy_tree(source: &Path, target: &Path) {
    fs::create_dir(target).unwrap();
    for item in fs::read_dir(source).unwrap() {
        let item = item.unwrap();
        let path = target.join(item.file_name());
        if item.file_type().unwrap().is_dir() {
            copy_tree(&item.path(), &path);
        } else {
            fs::copy(item.path(), path).unwrap();
        }
    }
}

#[test]
#[cfg(target_os = "linux")]
fn contraction_requires_build_identity_and_outputs_and_preserves_existing_runs() {
    let root = tempfile::tempdir().unwrap();
    let repo = Path::new(env!("CARGO_MANIFEST_DIR")).join("../..");
    let case = root.path().join("inputs");
    copy_tree(&repo.join("examples/svmultiphysics-active-lv/input"), &case);
    let manifest_bytes =
        fs::read(repo.join("docs/evidence/svmultiphysics-build-source-manifest.json")).unwrap();
    let manifest: Value = serde_json::from_slice(&manifest_bytes).unwrap();
    let files = manifest["files"].as_array().unwrap();
    let source = json!({
        "repository": manifest["repository"], "revision": manifest["revision"],
        "manifest_sha256": format!("{:x}", Sha256::digest(&manifest_bytes)),
        "files_verified": files.len(),
        "bytes_verified": files.iter().map(|v| v["size"].as_u64().unwrap()).sum::<u64>()
    });
    // Deliberately fabricated test receipt, bound to the fake executable.
    let build = root.path().join("fake-build.json");
    fs::write(
        &build,
        serde_json::to_vec(&json!({
            "schema":"heart-svmultiphysics-source-build-v1", "status":"completed",
            "source":source, "source_after_build":source,
            "solver_sha256":format!("{:x}",Sha256::digest(fs::read("/usr/bin/true").unwrap()))
        }))
        .unwrap(),
    )
    .unwrap();
    let run = |target: &Path, record: bool, fine: bool, profile: &str| {
        let mut command = Command::new(env!("CARGO_BIN_EXE_hemo-sim"));
        command
            .args(["contract-lv", "--solver", "/usr/bin/true", "--case-dir"])
            .arg(&case)
            .arg("--runtime-prefix")
            .arg(root.path())
            .arg("--library-dir")
            .arg(root.path())
            .arg("--output")
            .arg(target);
        if record {
            command.arg("--build-record").arg(&build);
        }
        if fine {
            command.args(["--time-step", "0.001"]);
        }
        command.args(["--loading-profile", profile]);
        command.output().unwrap()
    };
    let absent = root.path().join("no-record");
    let no_record = run(&absent, false, false, "upstream");
    assert!(!no_record.status.success());
    assert!(
        String::from_utf8_lossy(&no_record.stderr)
            .contains("requires the pinned native --build-record")
    );
    assert!(!absent.exists());

    let output = root.path().join("no-native-result");
    assert!(!run(&output, true, false, "upstream").status.success());
    let before = fs::read(output.join("execution.json")).unwrap();
    let receipt: Value = serde_json::from_slice(&before).unwrap();
    assert_eq!(receipt["schema"], "heart-native-lv-contraction-v1");
    assert_eq!(receipt["status"], "failed");
    assert_eq!(receipt["exit_code"], 0);
    assert!(!output.join("index.html").exists());
    assert_eq!(
        fs::read(output.join("original-case/solver.xml")).unwrap(),
        fs::read(case.join("solver.xml")).unwrap()
    );
    assert!(
        fs::read_to_string(output.join("case/solver.xml"))
            .unwrap()
            .contains("<Number_of_time_steps> 200 </Number_of_time_steps>")
    );
    assert!(!run(&output, true, false, "upstream").status.success());
    assert_eq!(fs::read(output.join("execution.json")).unwrap(), before);

    let fine = root.path().join("fine-no-native-result");
    assert!(!run(&fine, true, true, "upstream").status.success());
    let fine_receipt: Value =
        serde_json::from_slice(&fs::read(fine.join("execution.json")).unwrap()).unwrap();
    assert_eq!(fine_receipt["limits"]["cpu_seconds"], 5400);
    assert_eq!(fine_receipt["limits"]["wall_seconds"], 5700);
    assert!(
        fs::read_to_string(fine.join("case/solver.xml"))
            .unwrap()
            .contains("<Number_of_time_steps> 1000 </Number_of_time_steps>")
    );

    let corrected = root.path().join("published-no-native-result");
    assert!(
        !run(&corrected, true, false, "published-ode")
            .status
            .success()
    );
    let corrected_receipt: Value =
        serde_json::from_slice(&fs::read(corrected.join("execution.json")).unwrap()).unwrap();
    assert_eq!(
        corrected_receipt["experiment"]["loading_profile"],
        "published-ode"
    );
    let reference = fs::read(corrected.join("loading-reference.json")).unwrap();
    assert_eq!(
        corrected_receipt["loading_reference_sha256"],
        format!("{:x}", Sha256::digest(&reference))
    );
    for name in ["LV_stress.dat", "pressure.dat"] {
        assert_eq!(
            fs::read(corrected.join("case").join(name)).unwrap(),
            fs::read(
                repo.join("examples/svmultiphysics-active-lv/published-loads")
                    .join(name)
            )
            .unwrap()
        );
        assert_eq!(
            fs::read(corrected.join("original-case").join(name)).unwrap(),
            fs::read(case.join(name)).unwrap()
        );
    }
    assert_eq!(corrected_receipt["status"], "failed");
    assert!(!corrected.join("index.html").exists());

    for (input, name, admitted) in [
        (case.clone(), "mixed-wrong-case", false),
        (
            repo.join("examples/svmultiphysics-active-lv/mixed-input"),
            "mixed-no-native-result",
            true,
        ),
    ] {
        let target = root.path().join(name);
        let result = Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
            .args(["contract-lv", "--solver", "/usr/bin/true", "--case-dir"])
            .arg(input)
            .arg("--runtime-prefix")
            .arg(root.path())
            .arg("--library-dir")
            .arg(root.path())
            .arg("--build-record")
            .arg(&build)
            .args([
                "--formulation",
                "mixed",
                "--loading-profile",
                "published-ode",
            ])
            .arg("--output")
            .arg(&target)
            .output()
            .unwrap();
        assert!(!result.status.success());
        assert_eq!(target.exists(), admitted);
        if admitted {
            let receipt: Value =
                serde_json::from_slice(&fs::read(target.join("execution.json")).unwrap()).unwrap();
            assert_eq!(receipt["formulation"], "mixed");
            assert_eq!(receipt["experiment"]["formulation"], "mixed");
            assert_eq!(receipt["limits"]["cpu_seconds"], 3600);
            assert_eq!(receipt["status"], "failed");
            assert!(!target.join("index.html").exists());
        }
    }

    let waveform = case.join("LV_stress.dat");
    let mut bytes = fs::read(&waveform).unwrap();
    bytes[0] = b'9';
    fs::write(waveform, bytes).unwrap();
    let changed = root.path().join("changed-input");
    assert!(!run(&changed, true, false, "upstream").status.success());
    assert!(!changed.exists());
}
