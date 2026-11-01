#![cfg(target_os = "linux")]
use sha2::{Digest, Sha256};
use std::{fs, path::Path, process::Command};
fn hash(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
fn run(mesh: &Path, electric: &Path, cfg: &Path, out: &Path) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
        .args(["electrical-dynamics", "--mesh"])
        .arg(mesh)
        .arg("--electrical-run")
        .arg(electric)
        .arg("--config")
        .arg(cfg)
        .arg("--output")
        .arg(out)
        .output()
        .unwrap()
}
#[test]
fn writes_dynamic_fields_and_rejects_unobserved_or_tampered_inputs() {
    let d = tempfile::tempdir().unwrap();
    let root = d.path();
    let mesh = root.join("mesh.vtu");
    let xml=br#"<?xml version="1.0"?><VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian"><UnstructuredGrid><Piece NumberOfPoints="4" NumberOfCells="1"><Points><DataArray type="Float64" NumberOfComponents="3" format="ascii">0 0 0 0.001 0 0 0 0.001 0 0 0 0.001</DataArray></Points><Cells><DataArray type="Int32" Name="connectivity" format="ascii">0 1 2 3</DataArray><DataArray type="Int32" Name="offsets" format="ascii">4</DataArray><DataArray type="UInt8" Name="types" format="ascii">10</DataArray></Cells></Piece></UnstructuredGrid></VTKFile>"#;
    fs::write(&mesh, xml).unwrap();
    let electric = root.join("electric");
    fs::create_dir(&electric).unwrap();
    // Simultaneous synthetic activation isolates the mechanical bridge.
    let ec = br#"{"mesh_scale_to_m":1.0}"#;
    let ac=b"node_id,x_m,y_m,z_m,activation_s\n0,0,0,0,0\n1,0.001,0,0,0\n2,0,0.001,0,0\n3,0,0,0.001,0\n";
    fs::write(electric.join("config.json"), ec).unwrap();
    fs::write(electric.join("activation.csv"), ac).unwrap();
    let receipt = serde_json::json!({"schema":"heart-br77-mesh-result-v1","status":"completed","mesh_sha256":hash(xml),"config_sha256":hash(ec),"activation_sha256":hash(ac),"end_time_s":0.002,"nodes":4,"tetrahedra":1});
    fs::write(
        electric.join("run.json"),
        serde_json::to_vec(&receipt).unwrap(),
    )
    .unwrap();
    let cfg = root.join("config.json");
    let mut config = serde_json::json!({"schema":"heart-electrical-dynamics-v1","dt_s":0.0001,"steps":10,"save_every_steps":5,"pulse_duration_s":0.1,"peak_tension_pa":1000.,"fiber":[1.,0.,0.],"young_modulus_pa":10000.,"poisson_ratio":0.3,"density_kg_m3":1000.,"clamp_box_min_m":[-1e-12,-1e-12,-1e-12],"clamp_box_max_m":[1e-12,0.0011,0.0011],"probe_nodes":[1],"absolute_force_tolerance_n":1e-12,"relative_energy_residual":0.1,"absolute_energy_residual_j":1e-13,"assume_no_reactivation_after_electrical_run":false,"provenance":"synthetic test"});
    fs::write(&cfg, serde_json::to_vec(&config).unwrap()).unwrap();
    let out = root.join("out");
    let result = run(&mesh, &electric, &cfg, &out);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(out.join("run.json")).unwrap()).unwrap();
    assert_eq!(report["status"], "completed");
    assert_eq!(report["frames"].as_array().unwrap().len(), 3);
    assert_eq!(report["extrapolates_beyond_electrical_run"], false);
    let requests = [
        hemo_io::vtu::PointArrayRequest {
            name: "displacement_m",
            components: 3,
        },
        hemo_io::vtu::PointArrayRequest {
            name: "velocity_m_s",
            components: 3,
        },
        hemo_io::vtu::PointArrayRequest {
            name: "acceleration_m_s2",
            components: 3,
        },
    ];
    let vtk = hemo_io::vtu::read_tetrahedral(
        &fs::read(out.join("frames/frame-002.vtu")).unwrap(),
        &requests,
        Default::default(),
        || false,
    )
    .unwrap();
    assert!(vtk.point_arrays()[0].values()[3].abs() > 0.0);
    assert!(vtk.point_arrays()[1].values()[3].is_finite());
    assert_eq!(
        fs::read_to_string(out.join("trace.csv"))
            .unwrap()
            .lines()
            .count(),
        4
    );
    assert_eq!(
        fs::read_to_string(out.join("diagnostics.csv"))
            .unwrap()
            .lines()
            .count(),
        11
    );
    config["relative_energy_residual"] = serde_json::json!(0.0);
    config["absolute_energy_residual_j"] = serde_json::json!(0.0);
    fs::write(&cfg, serde_json::to_vec(&config).unwrap()).unwrap();
    let rejected = root.join("zero-tolerance");
    let zero = run(&mesh, &electric, &cfg, &rejected);
    assert!(!zero.status.success());
    assert!(String::from_utf8_lossy(&zero.stderr).contains("energy acceptance"));
    assert!(!rejected.exists());
    config["relative_energy_residual"] = serde_json::json!(0.1);
    config["absolute_energy_residual_j"] = serde_json::json!(1e-13);
    config["surface_traction"] = serde_json::json!({
        "box_min_m": [-1e-12,-1e-12,-1e-12],
        "box_max_m": [0.0011,0.0011,1e-12],
        "traction_pa": [10.0,0.0,0.0],
        "ramp_duration_s": 0.0005
    });
    fs::write(&cfg, serde_json::to_vec(&config).unwrap()).unwrap();
    let loaded = root.join("loaded");
    let load_result = run(&mesh, &electric, &cfg, &loaded);
    assert!(
        load_result.status.success(),
        "{}",
        String::from_utf8_lossy(&load_result.stderr)
    );
    let loaded_receipt: serde_json::Value =
        serde_json::from_slice(&fs::read(loaded.join("run.json")).unwrap()).unwrap();
    assert_eq!(loaded_receipt["surface_traction"]["faces"], 1);
    assert!(
        (loaded_receipt["surface_traction"]["full_resultant_n"][0]
            .as_f64()
            .unwrap()
            - 5e-6)
            .abs()
            < 1e-18
    );
    assert!(
        loaded_receipt["total_external_work_j"]
            .as_f64()
            .unwrap()
            .abs()
            > 0.0
    );
    let diagnostics = fs::read_to_string(loaded.join("diagnostics.csv")).unwrap();
    for row in diagnostics.lines().skip(1) {
        let residual: f64 = row.split(',').nth(7).unwrap().parse().unwrap();
        assert!(residual <= 1e-12);
    }
    config["surface_traction"]["box_max_m"] = serde_json::json!([1e-12, 0.0011, 0.0011]);
    fs::write(&cfg, serde_json::to_vec(&config).unwrap()).unwrap();
    let clamped_load = root.join("clamped-load");
    assert!(!run(&mesh, &electric, &cfg, &clamped_load).status.success());
    assert!(!clamped_load.exists());
    config.as_object_mut().unwrap().remove("surface_traction");
    for limit in [0_u64, 1, 60_000_000_001] {
        config["maximum_total_cell_applications"] = serde_json::json!(limit);
        fs::write(&cfg, serde_json::to_vec(&config).unwrap()).unwrap();
        let denied = root.join(format!("denied-{limit}"));
        assert!(!run(&mesh, &electric, &cfg, &denied).status.success());
        assert!(!denied.exists());
    }
    config["maximum_total_cell_applications"] = serde_json::json!(60_000_000_000_u64);
    fs::write(&cfg, serde_json::to_vec(&config).unwrap()).unwrap();
    let larger_budget = root.join("larger-budget");
    assert!(run(&mesh, &electric, &cfg, &larger_budget).status.success());
    assert_eq!(
        fs::read(out.join("trace.csv")).unwrap(),
        fs::read(larger_budget.join("trace.csv")).unwrap()
    );
    config
        .as_object_mut()
        .unwrap()
        .remove("maximum_total_cell_applications");
    config["steps"] = serde_json::json!(25);
    fs::write(&cfg, serde_json::to_vec(&config).unwrap()).unwrap();
    let bad = root.join("bad");
    assert!(!run(&mesh, &electric, &cfg, &bad).status.success());
    assert!(!bad.exists());
    config["steps"] = serde_json::json!(10);
    fs::write(&cfg, serde_json::to_vec(&config).unwrap()).unwrap();
    fs::write(electric.join("activation.csv"), b"tampered").unwrap();
    assert!(!run(&mesh, &electric, &cfg, &bad).status.success());
    assert!(!bad.exists());
}
