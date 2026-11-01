#![cfg(target_os = "linux")]
use std::{
    f64::consts::{PI, TAU},
    fs,
    os::unix::fs::PermissionsExt,
    process::Command,
};

fn cylinder_stl(n: usize) -> String {
    let mut vertices = Vec::new();
    for z in [0.0, 40.0] {
        for i in 0..n {
            let t = TAU * i as f64 / n as f64;
            vertices.push([5.0 * t.cos(), 5.0 * t.sin(), z]);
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
