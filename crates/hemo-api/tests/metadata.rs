use std::process::Command;

#[test]
fn metadata_is_available_without_storage_credentials_workers_or_listener() {
    let directory = tempfile::tempdir().unwrap();
    for argument in ["--help", "--version", "--print-openapi"] {
        let mut command = Command::new(env!("CARGO_BIN_EXE_hemo-api"));
        command
            .arg(argument)
            .env_clear()
            .current_dir(directory.path());
        for variable in [
            "HEMO_EXAM_NATIVE_CONFIG",
            "HEMO_EXAM_MESH_CONFIG",
            "HEMO_EXAM_RECONSTRUCTION_CONFIG",
            "HEMO_EXAM_MR_RECONSTRUCTION_CONFIG",
            "HEMO_EXAM_MR_WHOLE_RECONSTRUCTION_CONFIG",
        ] {
            command.env(variable, directory.path().join("absent runtime.json"));
        }
        let result = command.output().unwrap();
        assert!(
            result.status.success(),
            "{argument}: {}",
            String::from_utf8_lossy(&result.stderr)
        );
        if argument == "--help" {
            let text = std::str::from_utf8(&result.stdout).unwrap();
            for variable in [
                "HEMO_EXAM_RECONSTRUCTION_CONFIG",
                "HEMO_EXAM_MR_RECONSTRUCTION_CONFIG",
                "HEMO_EXAM_MR_WHOLE_RECONSTRUCTION_CONFIG",
            ] {
                assert!(text.contains(variable));
            }
        } else if argument == "--print-openapi" {
            let schema: serde_json::Value = serde_json::from_slice(&result.stdout).unwrap();
            assert_eq!(
                schema["components"]["schemas"]["ExamReconstructionProfile"]["enum"],
                serde_json::json!(["ct_whole_heart", "mr_cine_ventricles", "mr_3d_whole_heart"])
            );
            assert!(
                schema["paths"]
                    .get("/v1/exams/{id}/reconstructions")
                    .is_some()
            );
        }
        assert_eq!(std::fs::read_dir(directory.path()).unwrap().count(), 0);
    }
}
