#![cfg(target_os = "linux")]
use std::{
    fs,
    os::unix::fs::PermissionsExt,
    path::{Path, PathBuf},
    process::{Command, Output},
};

fn run(mesh: &Path, config: &Path, out: &Path) -> Output {
    Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
        .arg("electrical")
        .arg("--mesh")
        .arg(mesh)
        .arg("--config")
        .arg(config)
        .arg("--output")
        .arg(out)
        .output()
        .unwrap()
}

#[test]
fn runs_mesh_with_explicit_bounds_and_rejects_bad_configuration() {
    let dir = tempfile::tempdir().unwrap();
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let mesh = root.join("examples/electrical/br77-slab-r2.vtu");
    let source = root.join("examples/electrical/br77-slab-r2.json");
    let config = dir.path().join("config.json");
    let mut c: serde_json::Value = serde_json::from_slice(&fs::read(source).unwrap()).unwrap();
    c["steps"] = serde_json::json!(4);
    c["sample_every_steps"] = serde_json::json!(2);
    c["pulse_steps"] = serde_json::json!(2);
    c["probe_nodes"] = serde_json::json!([0, 624]);
    fs::write(&config, serde_json::to_vec(&c).unwrap()).unwrap();
    let out = dir.path().join("run");
    let result = run(&mesh, &config, &out);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(out.join("run.json")).unwrap()).unwrap();
    assert_eq!(report["status"], "completed");
    assert_eq!(report["nodes"], 625);
    assert_eq!(report["tetrahedra"], 2304);
    assert_eq!(report["stimulated_cells"], 576);
    assert_eq!(report["samples_per_probe"], 3);
    assert_eq!(report["external_solver_run"], false);
    let requests = [
        hemo_io::vtu::PointArrayRequest {
            name: "activation_time_s",
            components: 1,
        },
        hemo_io::vtu::PointArrayRequest {
            name: "activated",
            components: 1,
        },
        hemo_io::vtu::PointArrayRequest {
            name: "final_voltage_mv",
            components: 1,
        },
    ];
    let exported = hemo_io::vtu::read_tetrahedral(
        &fs::read(out.join("activation.vtu")).unwrap(),
        &requests,
        Default::default(),
        || false,
    )
    .unwrap();
    let original =
        hemo_io::vtu::read_tetrahedral(&fs::read(&mesh).unwrap(), &[], Default::default(), || {
            false
        })
        .unwrap();
    assert_eq!(
        exported.positions_source_units(),
        original.positions_source_units()
    );
    assert_eq!(exported.cells(), original.cells());
    assert!(
        exported.point_arrays()[0]
            .values()
            .iter()
            .all(|v| *v == -1.0)
    );
    assert!(
        exported.point_arrays()[1]
            .values()
            .iter()
            .all(|v| *v == 0.0)
    );
    let trace = fs::read_to_string(out.join("trace.csv")).unwrap();
    let final_node_zero: f64 = trace
        .lines()
        .nth(5)
        .unwrap()
        .split(',')
        .nth(6)
        .unwrap()
        .parse()
        .unwrap();
    assert_eq!(exported.point_arrays()[2].values()[0], final_node_zero);
    assert_eq!(
        fs::read_to_string(out.join("trace.csv"))
            .unwrap()
            .lines()
            .count(),
        7
    );
    assert_eq!(
        fs::read_to_string(out.join("activation.csv"))
            .unwrap()
            .lines()
            .count(),
        626
    );
    assert_eq!(
        fs::metadata(&out).unwrap().permissions().mode() & 0o777,
        0o700
    );
    assert_eq!(
        fs::metadata(out.join("trace.csv"))
            .unwrap()
            .permissions()
            .mode()
            & 0o777,
        0o600
    );
    assert!(!run(&mesh, &config, &out).status.success());
    let bad = dir.path().join("bad");
    for (key, value) in [
        ("steps", serde_json::json!(0)),
        ("sample_every_steps", serde_json::json!(0)),
        ("pulse_steps", serde_json::json!(5)),
        ("probe_nodes", serde_json::json!([0, 0])),
        ("probe_nodes", serde_json::json!([625])),
        ("time_step_ms", serde_json::json!(0.1)),
        ("fiber", serde_json::json!([0, 0, 0])),
        ("stimulus_box_min_m", serde_json::json!([100, 100, 100])),
    ] {
        let mut invalid = c.clone();
        invalid[key] = value;
        fs::write(&config, serde_json::to_vec(&invalid).unwrap()).unwrap();
        assert!(!run(&mesh, &config, &bad).status.success(), "{key}");
        assert!(!bad.exists());
    }
    fs::write(&config, serde_json::to_vec(&c).unwrap()).unwrap();
    let invalid_mesh = dir.path().join("invalid.vtu");
    fs::write(&invalid_mesh, "invalid").unwrap();
    assert!(!run(&invalid_mesh, &config, &bad).status.success());
    assert!(!bad.exists());
}

#[test]
fn selects_and_records_the_electrical_gate_rate_variant() {
    let dir = tempfile::tempdir().unwrap();
    let root = PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("../..");
    let mesh = root.join("examples/electrical/br77-slab-r2.vtu");
    let source = root.join("examples/electrical/br77-slab-r2.json");
    let config = dir.path().join("config.json");
    let mut c: serde_json::Value = serde_json::from_slice(&fs::read(source).unwrap()).unwrap();
    c["steps"] = serde_json::json!(4);
    c["sample_every_steps"] = serde_json::json!(2);
    c["pulse_steps"] = serde_json::json!(2);
    c["probe_nodes"] = serde_json::json!([0]);
    fs::write(&config, serde_json::to_vec(&c).unwrap()).unwrap();
    let default_dir = dir.path().join("default");
    assert!(run(&mesh, &config, &default_dir).status.success());
    let default: serde_json::Value =
        serde_json::from_slice(&fs::read(default_dir.join("run.json")).unwrap()).unwrap();
    assert_eq!(default["equation_variant"], "cellml");
    c["equation_variant"] = serde_json::json!("ceps-rounded");
    fs::write(&config, serde_json::to_vec(&c).unwrap()).unwrap();
    let rounded_dir = dir.path().join("rounded");
    let result = run(&mesh, &config, &rounded_dir);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let rounded: serde_json::Value =
        serde_json::from_slice(&fs::read(rounded_dir.join("run.json")).unwrap()).unwrap();
    assert_eq!(rounded["equation_variant"], "ceps-rounded");
    assert_ne!(
        fs::read(default_dir.join("trace.csv")).unwrap(),
        fs::read(rounded_dir.join("trace.csv")).unwrap()
    );
    for invalid in [serde_json::json!("unknown"), serde_json::Value::Null] {
        c["equation_variant"] = invalid;
        fs::write(&config, serde_json::to_vec(&c).unwrap()).unwrap();
        let bad = dir.path().join("bad");
        assert!(!run(&mesh, &config, &bad).status.success());
        assert!(!bad.exists());
    }
}
