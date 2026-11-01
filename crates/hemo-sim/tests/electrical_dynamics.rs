#![cfg(target_os = "linux")]
use sha2::{Digest, Sha256};
use std::{fs, os::unix::fs::PermissionsExt, path::Path, process::Command};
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
fn run_circulation(
    mesh: &Path,
    electric: &Path,
    cfg: &Path,
    out: &Path,
    circulation: &Path,
) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
        .args(["electrical-dynamics", "--mesh"])
        .arg(mesh)
        .arg("--electrical-run")
        .arg(electric)
        .arg("--config")
        .arg(cfg)
        .arg("--output")
        .arg(out)
        .arg("--circulation-run")
        .arg(circulation)
        .output()
        .unwrap()
}
fn run_measurement(
    mesh: &Path,
    electric: &Path,
    cfg: &Path,
    out: &Path,
    data: &Path,
) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
        .args(["electrical-dynamics", "--mesh"])
        .arg(mesh)
        .arg("--electrical-run")
        .arg(electric)
        .arg("--config")
        .arg(cfg)
        .arg("--output")
        .arg(out)
        .arg("--pressure-data")
        .arg(data)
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
    let solver = root.join("mock-solver");
    let circuit = root.join("circuit.json");
    let circulation = root.join("circulation");
    fs::write(&circuit, br#"{"simulation_parameters":{"number_of_cardiac_cycles":1,"number_of_time_pts_per_cardiac_cycle":3,"output_variable_based":true,"output_all_cycles":true}}"#).unwrap();
    fs::write(&solver, "#!/bin/sh\nprintf 'name,time,y\\npressure:synthetic,0,10\\npressure:synthetic,0.001,20\\npressure:synthetic,0.002,0\\n' > \"$2\"\n").unwrap();
    fs::set_permissions(&solver, fs::Permissions::from_mode(0o700)).unwrap();
    let source = Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
        .arg("--solver")
        .arg(&solver)
        .arg("--case")
        .arg(&circuit)
        .arg("--output")
        .arg(&circulation)
        .args([
            "--units",
            "unverified",
            "--provenance",
            "synthetic pressure source",
        ])
        .output()
        .unwrap();
    assert!(
        source.status.success(),
        "{}",
        String::from_utf8_lossy(&source.stderr)
    );
    config["circulation_traction"] = serde_json::json!({
        "box_min_m": [-1e-12,-1e-12,-1e-12], "box_max_m": [0.0011,0.0011,1e-12],
        "direction": [1.,0.,0.], "field": "pressure:synthetic",
        "time_scale_s_per_unit": 1., "time_offset_s": 0.,
        "pressure_scale_pa_per_unit": 2., "pressure_offset_pa": 0.,
        "source_time_unit_asserted": "synthetic seconds", "source_pressure_unit_asserted": "synthetic units"
    });
    fs::write(&cfg, serde_json::to_vec(&config).unwrap()).unwrap();
    let coupled = root.join("circulation-loaded");
    let observed = run_circulation(&mesh, &electric, &cfg, &coupled, &circulation);
    assert!(
        observed.status.success(),
        "{}",
        String::from_utf8_lossy(&observed.stderr)
    );
    let linked: serde_json::Value =
        serde_json::from_slice(&fs::read(coupled.join("run.json")).unwrap()).unwrap();
    assert_eq!(
        linked["circulation_traction"]["field"],
        "pressure:synthetic"
    );
    assert_eq!(linked["circulation_traction"]["faces"], 1);
    let load_rows: Vec<_> = fs::read_to_string(coupled.join("load_trace.csv"))
        .unwrap()
        .lines()
        .map(str::to_owned)
        .collect();
    assert_eq!(load_rows.len(), 12);
    let first_pressure: f64 = load_rows[1].split(',').nth(2).unwrap().parse().unwrap();
    let middle_pressure: f64 = load_rows[6].split(',').nth(2).unwrap().parse().unwrap();
    assert!((first_pressure - 20.).abs() < 1e-12 && (middle_pressure - 30.).abs() < 1e-12);
    let initial_vtk = hemo_io::vtu::read_tetrahedral(
        &fs::read(coupled.join("frames/frame-000.vtu")).unwrap(),
        &requests,
        Default::default(),
        || false,
    )
    .unwrap();
    assert!((initial_vtk.point_arrays()[2].values()[3] - 80.).abs() < 1e-9);
    let invalid_circulation = root.join("invalid-circulation");
    config["circulation_traction"]["time_scale_s_per_unit"] = serde_json::json!(0.1);
    fs::write(&cfg, serde_json::to_vec(&config).unwrap()).unwrap();
    assert!(
        !run_circulation(&mesh, &electric, &cfg, &invalid_circulation, &circulation)
            .status
            .success()
    );
    assert!(!invalid_circulation.exists());
    config["circulation_traction"]["time_scale_s_per_unit"] = serde_json::json!(1.0);
    config["circulation_traction"]["direction"] = serde_json::json!([2.0, 0.0, 0.0]);
    fs::write(&cfg, serde_json::to_vec(&config).unwrap()).unwrap();
    assert!(
        !run_circulation(&mesh, &electric, &cfg, &invalid_circulation, &circulation)
            .status
            .success()
    );
    config["circulation_traction"]["direction"] = serde_json::json!([1.0, 0.0, 0.0]);
    config["circulation_traction"]["field"] = serde_json::json!("pressure:missing");
    fs::write(&cfg, serde_json::to_vec(&config).unwrap()).unwrap();
    assert!(
        !run_circulation(&mesh, &electric, &cfg, &invalid_circulation, &circulation)
            .status
            .success()
    );
    config["circulation_traction"]["field"] = serde_json::json!("pressure:synthetic");
    config["surface_traction"] = serde_json::json!({"box_min_m":[0.,0.,0.],"box_max_m":[1.,1.,1.],"traction_pa":[1.,0.,0.],"ramp_duration_s":0.1});
    fs::write(&cfg, serde_json::to_vec(&config).unwrap()).unwrap();
    assert!(
        !run_circulation(&mesh, &electric, &cfg, &invalid_circulation, &circulation)
            .status
            .success()
    );
    config.as_object_mut().unwrap().remove("surface_traction");
    fs::write(&cfg, serde_json::to_vec(&config).unwrap()).unwrap();
    fs::write(circulation.join("output.csv"), b"tampered").unwrap();
    assert!(
        !run_circulation(&mesh, &electric, &cfg, &invalid_circulation, &circulation)
            .status
            .success()
    );
    assert!(!invalid_circulation.exists());
    config
        .as_object_mut()
        .unwrap()
        .remove("circulation_traction");
    let measurement = root.join("measurements.csv");
    let measurement_bytes = b"time,value,stddev\n0,10,1\n1,20,2\n2,0,3\n";
    fs::write(&measurement, measurement_bytes).unwrap();
    config["measurement_traction"] = serde_json::json!({
        "box_min_m": [-1e-12,-1e-12,-1e-12], "box_max_m": [0.0011,0.0011,1e-12],
        "direction": [1.,0.,0.], "time_scale_s_per_unit": 0.001, "time_offset_s": 0.,
        "pressure_scale_pa_per_unit": 2., "pressure_offset_pa": 0.,
        "source_time_unit_asserted": "synthetic ms", "source_pressure_unit_asserted": "synthetic pressure",
        "source_provenance_asserted": "fabricated test measurements"
    });
    fs::write(&cfg, serde_json::to_vec(&config).unwrap()).unwrap();
    let measured = root.join("measurement-loaded");
    let result = run_measurement(&mesh, &electric, &cfg, &measured, &measurement);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    for name in ["trace.csv", "diagnostics.csv", "load_trace.csv"] {
        assert_eq!(
            fs::read(measured.join(name)).unwrap(),
            fs::read(coupled.join(name)).unwrap()
        );
    }
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(measured.join("run.json")).unwrap()).unwrap();
    assert_eq!(
        report["measurement_traction"]["source_csv_sha256"],
        hash(measurement_bytes)
    );
    assert_eq!(report["measurement_traction"]["source_samples"], 3);
    assert_eq!(
        report["measurement_traction"]["source_standard_deviation_present"],
        true
    );
    assert_eq!(
        report["measurement_traction"]["source_standard_deviation_range"],
        serde_json::json!([1.0, 3.0])
    );
    assert_eq!(
        report["measurement_traction"]["pressure_sigma_multiplier"],
        0.0
    );
    for (label, multiplier, expected_pressure) in [("lower", -1.0, 18.0), ("upper", 1.0, 22.0)] {
        config["measurement_traction"]["pressure_sigma_multiplier"] = serde_json::json!(multiplier);
        fs::write(&cfg, serde_json::to_vec(&config).unwrap()).unwrap();
        let scenario = root.join(label);
        let output = run_measurement(&mesh, &electric, &cfg, &scenario, &measurement);
        assert!(
            output.status.success(),
            "{}",
            String::from_utf8_lossy(&output.stderr)
        );
        let receipt: serde_json::Value =
            serde_json::from_slice(&fs::read(scenario.join("run.json")).unwrap()).unwrap();
        assert_eq!(
            receipt["measurement_traction"]["pressure_sigma_multiplier"],
            multiplier
        );
        let trace = fs::read_to_string(scenario.join("load_trace.csv")).unwrap();
        let pressure: f64 = trace
            .lines()
            .nth(1)
            .unwrap()
            .split(',')
            .nth(2)
            .unwrap()
            .parse()
            .unwrap();
        assert!((pressure - expected_pressure).abs() < 1e-12);
    }
    let make_report = |output: &Path| {
        Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
            .arg("pressure-sensitivity")
            .arg("--lower")
            .arg(root.join("lower"))
            .arg("--nominal")
            .arg(&measured)
            .arg("--upper")
            .arg(root.join("upper"))
            .arg("--pressure-data")
            .arg(&measurement)
            .arg("--output")
            .arg(output)
            .output()
            .unwrap()
    };
    let sensitivity = root.join("sensitivity");
    let result = make_report(&sensitivity);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let summary: serde_json::Value =
        serde_json::from_slice(&fs::read(sensitivity.join("sensitivity.json")).unwrap()).unwrap();
    assert_eq!(
        summary["sigma_multipliers"],
        serde_json::json!({"lower":-1.0,"nominal":0.0,"upper":1.0})
    );
    assert!(
        summary["maximum_displacement_difference_m"]["lower"]["value"]
            .as_f64()
            .unwrap()
            > 0.0
    );
    assert_eq!(
        fs::read_to_string(sensitivity.join("probe_scenarios.csv"))
            .unwrap()
            .lines()
            .count(),
        4
    );
    fs::write(&measurement, b"time,value,stddev\n0,10,1\n1,20,2\n2,1,3\n").unwrap();
    let rejected_report = root.join("sensitivity-invalid");
    assert!(!make_report(&rejected_report).status.success());
    assert!(!rejected_report.exists());
    fs::write(&measurement, measurement_bytes).unwrap();
    fs::write(root.join("lower/trace.csv"), b"tampered").unwrap();
    assert!(!make_report(&rejected_report).status.success());
    assert!(!rejected_report.exists());
    config["measurement_traction"]["pressure_sigma_multiplier"] = serde_json::json!(3.01);
    fs::write(&cfg, serde_json::to_vec(&config).unwrap()).unwrap();
    assert!(
        !run_measurement(
            &mesh,
            &electric,
            &cfg,
            &root.join("excess-sigma"),
            &measurement
        )
        .status
        .success()
    );
    fs::write(&measurement, b"time,value\n0,10\n1,20\n2,0\n").unwrap();
    config["measurement_traction"]["pressure_sigma_multiplier"] = serde_json::json!(1.0);
    fs::write(&cfg, serde_json::to_vec(&config).unwrap()).unwrap();
    assert!(
        !run_measurement(
            &mesh,
            &electric,
            &cfg,
            &root.join("missing-sigma"),
            &measurement
        )
        .status
        .success()
    );
    config["measurement_traction"]["pressure_sigma_multiplier"] = serde_json::json!(0.0);
    fs::write(&cfg, serde_json::to_vec(&config).unwrap()).unwrap();
    let no_uncertainty = root.join("measurement-no-stddev");
    assert!(
        run_measurement(&mesh, &electric, &cfg, &no_uncertainty, &measurement)
            .status
            .success()
    );
    let no_uncertainty_report: serde_json::Value =
        serde_json::from_slice(&fs::read(no_uncertainty.join("run.json")).unwrap()).unwrap();
    assert_eq!(
        no_uncertainty_report["measurement_traction"]["source_standard_deviation_present"],
        false
    );
    assert!(
        no_uncertainty_report["measurement_traction"]["source_standard_deviation_range"].is_null()
    );
    assert_eq!(
        fs::read(no_uncertainty.join("load_trace.csv")).unwrap(),
        fs::read(coupled.join("load_trace.csv")).unwrap()
    );
    // Ten accumulated 0.1 ms steps may end microscopically above exactly 1 ms.
    fs::write(&measurement, b"time,value\n0,10\n1,20\n").unwrap();
    let exact_endpoint = root.join("measurement-exact-endpoint");
    assert!(
        run_measurement(&mesh, &electric, &cfg, &exact_endpoint, &measurement)
            .status
            .success()
    );
    fs::write(&measurement, b"time,value\n0,10\n0.9999999,20\n").unwrap();
    let short_endpoint = root.join("measurement-short-endpoint");
    assert!(
        !run_measurement(&mesh, &electric, &cfg, &short_endpoint, &measurement)
            .status
            .success()
    );
    assert!(!short_endpoint.exists());
    let invalid_measurement = root.join("invalid-measurement");
    assert!(
        !run(&mesh, &electric, &cfg, &invalid_measurement)
            .status
            .success()
    );
    for bad_data in [
        "time,value\n0,1\n0,2\n",
        "time,value,stddev\n0,1,0\n2,2,1\n",
        "time,value\n1,1\n2,2\n",
    ] {
        fs::write(&measurement, bad_data).unwrap();
        assert!(
            !run_measurement(&mesh, &electric, &cfg, &invalid_measurement, &measurement)
                .status
                .success()
        );
        assert!(!invalid_measurement.exists());
    }
    config
        .as_object_mut()
        .unwrap()
        .remove("measurement_traction");
    fs::write(&cfg, serde_json::to_vec(&config).unwrap()).unwrap();
    fs::write(electric.join("activation.csv"), b"tampered").unwrap();
    assert!(!run(&mesh, &electric, &cfg, &bad).status.success());
    assert!(!bad.exists());
}
