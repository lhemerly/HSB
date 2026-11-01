#![cfg(target_os = "linux")]
use std::{
    f64::consts::{PI, TAU},
    fs,
    os::unix::fs::PermissionsExt,
    process::Command,
};

fn cylinder_stl(n: usize) -> String {
    tapered_stl(n, 5.0, 5.0)
}

fn tapered_stl(n: usize, radius_first: f64, radius_last: f64) -> String {
    let mut vertices = Vec::new();
    for (z, radius) in [(0.0, radius_first), (40.0, radius_last)] {
        for i in 0..n {
            let t = TAU * i as f64 / n as f64;
            vertices.push([radius * t.cos(), radius * t.sin(), z]);
        }
    }
    let mut mesh = String::from("solid synthetic\n");
    for i in 0..n {
        let j = (i + 1) % n;
        for tri in [[i, j, j + n], [i, j + n, i + n]] {
            mesh.push_str("facet normal 0 0 0\nouter loop\n");
            for k in tri {
                let p = vertices[k];
                mesh.push_str(&format!("vertex {:.17} {:.17} {:.17}\n", p[0], p[1], p[2]));
            }
            mesh.push_str("endloop\nendfacet\n");
        }
    }
    mesh.push_str("endsolid synthetic\n");
    mesh
}

#[test]
fn prepares_case_from_surface_and_rejects_ambiguous_setup() {
    let dir = tempfile::tempdir().unwrap();
    let surface = dir.path().join("cylinder.stl");
    fs::write(&surface, cylinder_stl(32)).unwrap();
    let case_path = dir.path().join("source.json");
    let original: serde_json::Value =
        serde_json::from_str(include_str!("../../../examples/svzerod/rcr.json")).unwrap();
    fs::write(&case_path, serde_json::to_vec(&original).unwrap()).unwrap();
    let config_path = dir.path().join("setup.json");
    let mut config = serde_json::json!({
        "schema":"heart-vessel-setup-v1", "surface_format":"stl", "surface_scale_to_m":0.001,
        "plane_origin_m":[0,0,0.02], "plane_normal":[0,0,1], "section_tolerance_m":1e-10,
        "vessel_length_m":0.04,"viscosity_pa_s":0.004,"resistance_case_units_per_si":1e-6,
        "vessel_index":0,"area_relative_range":0.1,
        "anatomy_provenance":"synthetic cylinder","coordinate_frame":"synthetic mm, scaled to m",
        "acquisition_phase":"synthetic","resistance_units":"test case units"
    });
    fs::write(&config_path, serde_json::to_vec(&config).unwrap()).unwrap();
    let run = |out: &std::path::Path| {
        Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
            .arg("prepare-vessel")
            .arg("--surface")
            .arg(&surface)
            .arg("--config")
            .arg(&config_path)
            .arg("--case")
            .arg(&case_path)
            .arg("--output")
            .arg(out)
            .output()
            .unwrap()
    };
    let out = dir.path().join("prepared");
    let process = run(&out);
    assert!(
        process.status.success(),
        "{}",
        String::from_utf8_lossy(&process.stderr)
    );
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(out.join("geometry.json")).unwrap()).unwrap();
    let actual = report["section"]["area_m2"].as_f64().unwrap();
    let expected = 0.5 * 32.0 * 0.005_f64.powi(2) * (TAU / 32.0).sin();
    assert!((actual - expected).abs() < 1e-17);
    let expected_r = 8.0 * PI * 0.004 * 0.04 / (expected * expected);
    assert!(
        (report["resistance_si_pa_s_per_m3"].as_f64().unwrap() / expected_r - 1.0).abs() < 1e-12
    );
    let mut prepared: serde_json::Value =
        serde_json::from_slice(&fs::read(out.join("case.json")).unwrap()).unwrap();
    let case_r = prepared["vessels"][0]["zero_d_element_values"]["R_poiseuille"]
        .as_f64()
        .unwrap();
    assert!((case_r / (expected_r * 1e-6) - 1.0).abs() < 1e-12);
    prepared["vessels"][0]["zero_d_element_values"]["R_poiseuille"] =
        original["vessels"][0]["zero_d_element_values"]["R_poiseuille"].clone();
    assert_eq!(prepared, original);
    let range = &report["area_range_sensitivity"];
    assert!(
        (range["resistance_min_si"].as_f64().unwrap() / expected_r - 1.0 / 1.1_f64.powi(2)).abs()
            < 1e-12
    );
    assert!(
        (range["resistance_max_si"].as_f64().unwrap() / expected_r - 1.0 / 0.9_f64.powi(2)).abs()
            < 1e-12
    );
    for (filename, key) in [
        ("case-low-resistance.json", "resistance_min_case_units"),
        ("case-high-resistance.json", "resistance_max_case_units"),
    ] {
        let endpoint: serde_json::Value =
            serde_json::from_slice(&fs::read(out.join(filename)).unwrap()).unwrap();
        let value = endpoint["vessels"][0]["zero_d_element_values"]["R_poiseuille"]
            .as_f64()
            .unwrap();
        assert!((value / range[key].as_f64().unwrap() - 1.0).abs() < 1e-12);
    }
    assert_eq!(
        fs::metadata(out.join("geometry.json"))
            .unwrap()
            .permissions()
            .mode()
            & 0o777,
        0o600
    );
    assert!(!run(&out).status.success());
    config["plane_origin_m"] = serde_json::json!([0, 0, 0]);
    fs::write(&config_path, serde_json::to_vec(&config).unwrap()).unwrap();
    let bad = dir.path().join("bad");
    assert!(!run(&bad).status.success());
    assert!(!bad.exists());
    config["plane_origin_m"] = serde_json::json!([0, 0, 0.02]);
    config["area_relative_range"] = serde_json::json!(1.0);
    fs::write(&config_path, serde_json::to_vec(&config).unwrap()).unwrap();
    assert!(!run(&bad).status.success());
    assert!(!bad.exists());
}

#[test]
fn centerline_sections_converge_for_a_tapered_polygonal_tube() {
    let dir = tempfile::tempdir().unwrap();
    let surface = dir.path().join("tapered.stl");
    fs::write(&surface, tapered_stl(32, 5.0, 2.5)).unwrap();
    let case_path = dir.path().join("case.json");
    fs::write(
        &case_path,
        include_bytes!("../../../examples/svzerod/rcr.json"),
    )
    .unwrap();
    let config_path = dir.path().join("setup.json");
    let mut config = serde_json::json!({"schema":"heart-vessel-setup-v2", "surface_format":"stl", "surface_scale_to_m":0.001,
        "centerline_points_m":[[0,0,0],[0,0,0.04]],"maximum_segment_length_m":0.01,"section_tolerance_m":1e-10,
        "viscosity_pa_s":0.004,"resistance_case_units_per_si":1e-6,"vessel_index":0,"area_relative_range":0.1,
        "anatomy_provenance":"synthetic tapered tube","coordinate_frame":"synthetic frame","acquisition_phase":"synthetic","resistance_units":"test units"});
    let run = |dest: &std::path::Path| {
        Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
            .args(["prepare-vessel", "--surface"])
            .arg(&surface)
            .arg("--config")
            .arg(&config_path)
            .arg("--case")
            .arg(&case_path)
            .arg("--output")
            .arg(dest)
            .output()
            .unwrap()
    };
    let shape = 16.0 * (TAU / 32.0).sin();
    let r0: f64 = 0.005;
    let r1: f64 = 0.0025;
    let slope = (r1 - r0) / 0.04;
    let exact =
        8.0 * PI * 0.004 / (shape * shape) * (1.0 / r0.powi(3) - 1.0 / r1.powi(3)) / (3.0 * slope);
    let mut errors = Vec::new();
    for n in [4, 8, 16, 32] {
        config["maximum_segment_length_m"] = serde_json::json!(0.04 / n as f64 * (1.0 + 1e-10));
        fs::write(&config_path, serde_json::to_vec(&config).unwrap()).unwrap();
        let out = dir.path().join(format!("sections-{n}"));
        let result = run(&out);
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        let report: serde_json::Value =
            serde_json::from_slice(&fs::read(out.join("geometry.json")).unwrap()).unwrap();
        assert_eq!(report["schema"], "heart-vessel-preparation-v2");
        assert_eq!(report["sections"].as_array().unwrap().len(), n);
        let r = report["resistance_si_pa_s_per_m3"].as_f64().unwrap();
        errors.push((r - exact).abs() / exact);
        assert!((report["assumptions"]["vessel_length_m"].as_f64().unwrap() - 0.04).abs() < 1e-14);
        for key in ["case-low-resistance.json", "case-high-resistance.json"] {
            assert!(out.join(key).exists());
        }
    }
    assert!(errors.windows(2).all(|x| x[1] < x[0] / 3.5), "{errors:?}");
    assert!(errors[3] < 0.001, "{errors:?}");
    println!("Tapered-tube relative errors for 4, 8, 16, 32 sections: {errors:?}");
    let forward: serde_json::Value =
        serde_json::from_slice(&fs::read(dir.path().join("sections-32/geometry.json")).unwrap())
            .unwrap();
    config["centerline_points_m"] = serde_json::json!([[0, 0, 0.04], [0, 0, 0]]);
    fs::write(&config_path, serde_json::to_vec(&config).unwrap()).unwrap();
    let reverse_path = dir.path().join("reversed");
    let reversed = run(&reverse_path);
    assert!(
        reversed.status.success(),
        "{}",
        String::from_utf8_lossy(&reversed.stderr)
    );
    let reverse: serde_json::Value =
        serde_json::from_slice(&fs::read(reverse_path.join("geometry.json")).unwrap()).unwrap();
    assert!(
        (reverse["resistance_si_pa_s_per_m3"].as_f64().unwrap()
            / forward["resistance_si_pa_s_per_m3"].as_f64().unwrap()
            - 1.0)
            .abs()
            < 1e-12
    );
    config["centerline_points_m"] = serde_json::json!([[0, 0, 0], [0, 0, 0.04]]);
    config["maximum_segment_length_m"] = serde_json::json!(0.00001);
    fs::write(&config_path, serde_json::to_vec(&config).unwrap()).unwrap();
    let bad = dir.path().join("bad");
    assert!(!run(&bad).status.success());
    assert!(!bad.exists());
    config["maximum_segment_length_m"] = serde_json::json!(0.01);
    config["centerline_points_m"] = serde_json::json!([[0, 0, 0.01], [0, 0, 0.01]]);
    fs::write(&config_path, serde_json::to_vec(&config).unwrap()).unwrap();
    assert!(!run(&bad).status.success());
    assert!(!bad.exists());
}

#[test]
fn imports_and_selects_an_explicit_vtp_line() {
    let dir = tempfile::tempdir().unwrap();
    let surface = dir.path().join("tube.stl");
    fs::write(&surface, cylinder_stl(32)).unwrap();
    let centerline = dir.path().join("path.vtp");
    let data = br#"<VTKFile type="PolyData"><PolyData><Piece NumberOfPoints="5" NumberOfLines="1">
    <Points><DataArray type="Float64" NumberOfComponents="3">0 0 0 0 0 10 0 0 20 0 0 30 0 0 40</DataArray></Points>
    <Lines><DataArray type="Int32" Name="connectivity">0 1 2 3 4</DataArray><DataArray type="Int32" Name="offsets">5</DataArray></Lines>
    </Piece></PolyData></VTKFile>"#;
    fs::write(&centerline, data).unwrap();
    let listing = Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
        .arg("list-centerlines")
        .arg(&centerline)
        .output()
        .unwrap();
    assert!(listing.status.success());
    assert!(String::from_utf8_lossy(&listing.stdout).contains("   0  5"));
    let case = dir.path().join("case.json");
    fs::write(&case, include_bytes!("../../../examples/svzerod/rcr.json")).unwrap();
    let config_path = dir.path().join("config.json");
    let mut config = serde_json::json!({"schema":"heart-vessel-setup-v3","surface_format":"stl","surface_scale_to_m":0.001,
        "centerline_line_index":0,"centerline_start_index":0,"centerline_end_index":4,"centerline_stride":3,"centerline_scale_to_m":0.001,
        "maximum_segment_length_m":0.0100000001,"section_tolerance_m":1e-10,"viscosity_pa_s":0.004,
        "resistance_case_units_per_si":1e-6,"vessel_index":0,"area_relative_range":null,
        "anatomy_provenance":"synthetic tube and path","coordinate_frame":"synthetic millimetres","acquisition_phase":"synthetic","resistance_units":"test units"});
    fs::write(&config_path, serde_json::to_vec(&config).unwrap()).unwrap();
    let run = |out: &std::path::Path, include_line: bool| {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_hemo-sim"));
        cmd.arg("prepare-vessel")
            .arg("--surface")
            .arg(&surface)
            .arg("--config")
            .arg(&config_path)
            .arg("--case")
            .arg(&case)
            .arg("--output")
            .arg(out);
        if include_line {
            cmd.arg("--centerline").arg(&centerline);
        }
        cmd.output().unwrap()
    };
    let out = dir.path().join("prepared");
    let result = run(&out, true);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(out.join("geometry.json")).unwrap()).unwrap();
    assert_eq!(report["schema"], "heart-vessel-preparation-v3");
    assert_eq!(
        report["centerline_source"]["selected_indices"],
        serde_json::json!([0, 3, 4])
    );
    assert_eq!(
        report["centerline_source"]["selected_points_m"],
        serde_json::json!([[0., 0., 0.], [0., 0., 0.03], [0., 0., 0.04]])
    );
    assert_eq!(report["sections"].as_array().unwrap().len(), 4);
    assert!(!out.join("case-low-resistance.json").exists());
    let bad = dir.path().join("bad");
    assert!(!run(&bad, false).status.success());
    assert!(!bad.exists());
    config["centerline_end_index"] = serde_json::json!(5);
    fs::write(&config_path, serde_json::to_vec(&config).unwrap()).unwrap();
    assert!(!run(&bad, true).status.success());
    assert!(!bad.exists());
}
