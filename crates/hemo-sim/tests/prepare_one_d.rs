use std::{fs, path::PathBuf, process::Command};

#[test]
fn measured_sections_prepare_equivalent_vessel_and_reject_invalid_input() {
    let tmp = tempfile::tempdir().unwrap();
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let geometry = tmp.path().join("geometry.json");
    let config = tmp.path().join("config.json");
    let template = root.join("examples/svoned/tube_rcr.in");
    fs::write(&geometry, r#"{"schema":"heart-vessel-preparation-v2","sections":[{"length_m":1,"area_m2":2},{"length_m":3,"area_m2":4}]}"#).unwrap();
    fs::write(&config, r#"{"schema":"heart-prepare-1d-v1","length_case_units_per_m":100,"area_case_units_per_m2":10000,"unit_assertion":"test","provenance":"test"}"#).unwrap();
    let run = |path: &std::path::Path| {
        Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
            .arg("prepare-1d")
            .arg("--geometry")
            .arg(&geometry)
            .arg("--template")
            .arg(&template)
            .arg("--config")
            .arg(&config)
            .arg("--output")
            .arg(path)
            .output()
            .unwrap()
    };
    let output = tmp.path().join("prepared");
    let result = run(&output);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(output.join("preparation.json")).unwrap()).unwrap();
    let expected = (4.0_f64 / (1.0 / 4.0 + 3.0 / 16.0)).sqrt();
    assert!((report["equivalent_area_m2"].as_f64().unwrap() - expected).abs() < 1e-14);
    assert_eq!(report["length_in_case_units"], 400.0);
    let case = fs::read_to_string(output.join("case.in")).unwrap();
    let line = case
        .lines()
        .find(|line| line.starts_with("SEGMENT "))
        .unwrap();
    let segment: Vec<_> = line.split_whitespace().collect();
    assert_eq!(segment[3].parse::<f64>().unwrap(), 400.0);
    assert!((segment[7].parse::<f64>().unwrap() - expected * 10000.0).abs() < 1e-9);
    assert_eq!(segment[7], segment[8]);
    assert!(case.contains("DATATABLE INLETDATA LIST\n0.0 100.0\n10.0 100.0\nENDDATATABLE"));
    assert!(!case.contains("# analytical solution"));
    assert!(!run(&output).status.success());
    fs::write(
        &geometry,
        r#"{"schema":"heart-vessel-preparation-v2","sections":[{"length_m":1,"area_m2":0}]}"#,
    )
    .unwrap();
    let bad = tmp.path().join("bad");
    assert!(!run(&bad).status.success());
    assert!(!bad.exists());
}
