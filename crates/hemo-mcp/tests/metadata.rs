use std::process::Command;

#[test]
fn metadata_does_not_open_storage_and_catalog_matches_discovery() {
    let directory = tempfile::tempdir().unwrap();
    for argument in ["--help", "--version", "--print-catalog"] {
        let output = Command::new(env!("CARGO_BIN_EXE_hemo-mcp"))
            .arg(argument)
            .env_clear()
            .env("HEMO_DATA_DIRECTORY", directory.path().join("absent store"))
            .env("HEMO_COMPARISON_RECOVERY", "invalid")
            .current_dir(directory.path())
            .output()
            .unwrap();
        assert!(output.status.success(), "{argument}");
        assert!(output.stderr.is_empty());
        if argument == "--print-catalog" {
            let catalog: serde_json::Value = serde_json::from_slice(&output.stdout).unwrap();
            assert_eq!(
                catalog,
                serde_json::json!({"tools":hemo_mcp::catalog::tools()})
            );
            let checked_in: serde_json::Value =
                serde_json::from_str(include_str!("../../../docs/mcp-tools.json")).unwrap();
            assert_eq!(catalog, checked_in);
        }
        assert_eq!(std::fs::read_dir(directory.path()).unwrap().count(), 0);
    }
}

#[test]
fn unsupported_arguments_fail_before_private_configuration_is_opened() {
    let directory = tempfile::tempdir().unwrap();
    for arguments in [vec!["--http"], vec!["--stdio", "--print-catalog"]] {
        let output = Command::new(env!("CARGO_BIN_EXE_hemo-mcp"))
            .args(arguments)
            .env_clear()
            .env("HEMO_DATA_DIRECTORY", directory.path().join("absent store"))
            .current_dir(directory.path())
            .output()
            .unwrap();
        assert_eq!(output.status.code(), Some(2));
        assert!(output.stdout.is_empty());
        assert_eq!(std::fs::read_dir(directory.path()).unwrap().count(), 0);
    }
}
