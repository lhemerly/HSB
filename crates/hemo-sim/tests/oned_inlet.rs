use std::{
    fs,
    path::{Path, PathBuf},
    process::{Command, Output},
};

fn prepare(case: &Path, data: &Path, config: &Path, out: &Path) -> Output {
    Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
        .arg("prepare-1d-inlet")
        .arg("--case")
        .arg(case)
        .arg("--data")
        .arg(data)
        .arg("--config")
        .arg(config)
        .arg("--output")
        .arg(out)
        .output()
        .unwrap()
}

#[test]
fn prepares_explicit_transforms_and_rejects_invalid_or_ambiguous_inputs() {
    let tmp = tempfile::tempdir().unwrap();
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let source =
        fs::read_to_string(root.join("examples/svoned/tube_rcr_tolerance_1e-6.in")).unwrap();
    let case = tmp.path().join("source.in");
    let data = tmp.path().join("data.csv");
    let config = tmp.path().join("config.json");
    fs::write(&case, &source).unwrap();
    fs::write(&data, "time,value\n1000,2\n1500,-3\n2000,2\n").unwrap();
    let setup = r#"{"schema":"heart-1d-inlet-setup-v1","periodicity":"repeat","time_case_units_per_data_unit":0.001,"time_offset_case_units":-1,"flow_case_units_per_data_unit":-2,"flow_offset_case_units":1,"endpoint_tolerance_case_units":0,"data_time_unit":"ms","data_flow_unit":"mL/s","case_time_unit":"s","case_flow_unit":"cm3/s","provenance":"synthetic"}"#;
    fs::write(&config, setup).unwrap();
    let out = tmp.path().join("prepared");
    let result = prepare(&case, &data, &config, &out);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let prepared = fs::read_to_string(out.join("case.in")).unwrap();
    let table = prepared
        .split("DATATABLE INLETDATA LIST\n")
        .nth(1)
        .unwrap()
        .split("ENDDATATABLE")
        .next()
        .unwrap();
    let values: Vec<Vec<f64>> = table
        .lines()
        .map(|line| {
            line.split_whitespace()
                .map(|v| v.parse().unwrap())
                .collect()
        })
        .collect();
    assert_eq!(values, vec![vec![0., -3.], vec![0.5, 7.], vec![1., -3.]]);
    assert!(
        prepared.contains("DATATABLE OUTLETDATA LIST\n0.0 50.0\n0.0 0.001\n0.0 50.0\nENDDATATABLE")
    );
    assert!(!prepared.contains("# analytical solution"));
    assert_eq!(fs::read(out.join("source.in")).unwrap(), source.as_bytes());
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(out.join("inlet-preparation.json")).unwrap()).unwrap();
    assert_eq!(report["table"], "INLETDATA");
    assert_eq!(report["sample_count"], 3);
    assert_eq!(report["period_case_units"], 1.0);
    assert_eq!(report["endpoint_difference_case_units"], 0.0);
    assert!(!prepare(&case, &data, &config, &out).status.success());
    let bad = tmp.path().join("bad");
    for value in [
        "time,value\n1001,2\n2000,2\n",
        "time,value\n1000,2\n1000,3\n2000,2\n",
        "time,value\n1000,2\n1500,NaN\n2000,2\n",
        "time,value\n1000,2\n2000,3\n",
        "time,value,stddev\n1000,2,1\n2000,2,1\n",
    ] {
        fs::write(&data, value).unwrap();
        assert!(
            !prepare(&case, &data, &config, &bad).status.success(),
            "{value}"
        );
        assert!(!bad.exists());
    }
    fs::write(&data, "time,value\n1000,2\n2000,2\n").unwrap();
    fs::write(&case, source.replace("RCR OUTLETDATA", "RCR INLETDATA")).unwrap();
    assert!(!prepare(&case, &data, &config, &bad).status.success());
    fs::write(
        &case,
        format!("{source}\nDATATABLE INLETDATA LIST\n0 2\n1 2\nENDDATATABLE\n"),
    )
    .unwrap();
    assert!(!prepare(&case, &data, &config, &bad).status.success());
    fs::write(
        &case,
        source.replace("INLETDATA FLOW", "INLETDATA PRESSURE"),
    )
    .unwrap();
    assert!(!prepare(&case, &data, &config, &bad).status.success());
    fs::write(&case, source).unwrap();
    fs::write(&config, setup.replace("\"repeat\"", "\"once\"")).unwrap();
    assert!(!prepare(&case, &data, &config, &bad).status.success());
    assert!(!bad.exists());
}
