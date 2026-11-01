use std::{
    fs,
    path::{Path, PathBuf},
    process::{Command, Output},
};

fn prepare(case: &Path, config: &Path, output: &Path) -> Output {
    Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
        .arg("prepare-1d-outlet")
        .arg("--case")
        .arg(case)
        .arg("--config")
        .arg(config)
        .arg("--output")
        .arg(output)
        .output()
        .unwrap()
}

#[test]
fn isolates_one_shared_rcr_outlet_and_rejects_invalid_parameters() {
    let temp = tempfile::tempdir().unwrap();
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let source = fs::read_to_string(root.join("examples/svoned/bifurcation_RCR.in")).unwrap();
    let case = temp.path().join("case.in");
    let config = temp.path().join("config.json");
    fs::write(&case, &source).unwrap();
    let mut settings: serde_json::Value = serde_json::from_slice(
        &fs::read(root.join("examples/svoned/synthetic-outlet-config.json")).unwrap(),
    )
    .unwrap();
    settings["resistance_case_units_per_input_unit"] = serde_json::json!(2.0);
    settings["compliance_case_units_per_input_unit"] = serde_json::json!(3.0);
    settings["distal_pressure"] = serde_json::json!(4.0);
    settings["pressure_case_units_per_input_unit"] = serde_json::json!(5.0);
    settings["pressure_offset_case_units"] = serde_json::json!(-1.0);
    fs::write(&config, serde_json::to_vec(&settings).unwrap()).unwrap();
    let out = temp.path().join("out");
    let result = prepare(&case, &config, &out);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let prepared = fs::read_to_string(out.join("case.in")).unwrap();
    let segments: Vec<Vec<_>> = prepared
        .lines()
        .filter(|line| line.starts_with("SEGMENT "))
        .map(|line| line.split_whitespace().collect())
        .collect();
    assert_eq!(segments[1][16], "HEART_RCR_0");
    assert_eq!(segments[2][16], "RCR_VALS");
    let old = prepared
        .split("DATATABLE RCR_VALS LIST\n")
        .nth(1)
        .unwrap()
        .split("ENDDATATABLE")
        .next()
        .unwrap();
    assert_eq!(
        old.lines()
            .filter(|x| !x.trim().is_empty())
            .collect::<Vec<_>>(),
        vec!["0.0 6.8123e2", "0.0 3.6664e-5", "0.0 3.1013e4"]
    );
    let table = prepared
        .split("DATATABLE HEART_RCR_0 LIST\n")
        .nth(1)
        .unwrap()
        .split("ENDDATATABLE")
        .next()
        .unwrap();
    let actual: Vec<f64> = table
        .lines()
        .map(|line| line.split_whitespace().nth(1).unwrap().parse().unwrap())
        .collect();
    assert_eq!(actual, vec![1362.46, 0.000109992, 93039.0, 19.0]);
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(out.join("outlet-preparation.json")).unwrap()).unwrap();
    assert_eq!(
        report["change"]["original"]["distal_pressure_implicit_zero"],
        true
    );
    assert_eq!(report["change"]["original"]["distal_resistance"], 31013.0);
    assert_eq!(report["change"]["new_table"], "HEART_RCR_0");
    assert_eq!(fs::read(out.join("source.in")).unwrap(), source.as_bytes());
    assert!(!prepare(&case, &config, &out).status.success());
    let bad = temp.path().join("bad");
    for (field, value) in [
        ("segment", serde_json::json!("seg0")),
        ("segment", serde_json::json!("unknown")),
        ("proximal_resistance", serde_json::json!(0)),
        ("compliance", serde_json::json!(-1)),
        ("resistance_case_units_per_input_unit", serde_json::json!(0)),
        ("pressure_case_units_per_input_unit", serde_json::json!(-1)),
    ] {
        let mut c = settings.clone();
        c[field] = value;
        fs::write(&config, serde_json::to_vec(&c).unwrap()).unwrap();
        assert!(!prepare(&case, &config, &bad).status.success(), "{field}");
        assert!(!bad.exists());
    }
    fs::write(&config, serde_json::to_vec(&settings).unwrap()).unwrap();
    fs::write(
        &case,
        source.replace("seg2 2 8.5 10 1 2", "seg2 2 8.5 10 3 2"),
    )
    .unwrap();
    assert!(!prepare(&case, &config, &bad).status.success());
    fs::write(
        &case,
        source.replace("seg2 2 8.5 10 1 2", "seg2 2 8.5 10 03 2"),
    )
    .unwrap();
    assert!(!prepare(&case, &config, &bad).status.success());
    let twice = temp.path().join("twice");
    assert!(
        prepare(&out.join("case.in"), &config, &twice)
            .status
            .success()
    );
    let second: serde_json::Value =
        serde_json::from_slice(&fs::read(twice.join("outlet-preparation.json")).unwrap()).unwrap();
    assert_eq!(
        second["change"]["original"]["distal_pressure_implicit_zero"],
        false
    );
    assert_eq!(second["change"]["original"]["distal_pressure"], 19.0);
    assert_eq!(second["change"]["new_table"], "HEART_RCR_1");
    fs::write(
        &case,
        format!("{source}\nDATATABLE rcr_vals LIST\n0 1\n0 1\n0 1\nENDDATATABLE\n"),
    )
    .unwrap();
    assert!(!prepare(&case, &config, &bad).status.success());
    fs::write(
        &case,
        format!("{source}\nDATATABLE HEART_RCR_0 LIST\n0 1\n0 1\n0 1\nENDDATATABLE\n"),
    )
    .unwrap();
    let collision = temp.path().join("collision");
    assert!(prepare(&case, &config, &collision).status.success());
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(collision.join("outlet-preparation.json")).unwrap())
            .unwrap();
    assert_eq!(report["change"]["new_table"], "HEART_RCR_1");
}
