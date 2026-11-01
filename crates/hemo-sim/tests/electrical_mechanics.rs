#![cfg(target_os = "linux")]
use sha2::{Digest, Sha256};
use std::{fs, path::Path, process::Command};

fn hash(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}
fn run(mesh: &Path, electrical: &Path, config: &Path, out: &Path) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
        .args(["electrical-mechanics", "--mesh"])
        .arg(mesh)
        .arg("--electrical-run")
        .arg(electrical)
        .arg("--config")
        .arg(config)
        .arg("--output")
        .arg(out)
        .output()
        .unwrap()
}

#[test]
fn activation_drives_equilibrium_and_receipt_mismatches_fail() {
    let d = tempfile::tempdir().unwrap();
    let mesh = d.path().join("tetra.vtu");
    let xml=br#"<?xml version="1.0"?><VTKFile type="UnstructuredGrid" version="0.1" byte_order="LittleEndian"><UnstructuredGrid><Piece NumberOfPoints="4" NumberOfCells="1"><Points><DataArray type="Float64" NumberOfComponents="3" format="ascii">0 0 0 0.001 0 0 0 0.001 0 0 0 0.001</DataArray></Points><Cells><DataArray type="Int32" Name="connectivity" format="ascii">0 1 2 3</DataArray><DataArray type="Int32" Name="offsets" format="ascii">4</DataArray><DataArray type="UInt8" Name="types" format="ascii">10</DataArray></Cells></Piece></UnstructuredGrid></VTKFile>"#;
    fs::write(&mesh, xml).unwrap();
    let electrical = d.path().join("electrical");
    fs::create_dir(&electrical).unwrap();
    // A synthetic receipt deliberately supplies simultaneous activation, to isolate the solid bridge.
    let ec = br#"{"mesh_scale_to_m":1.0}"#;
    let ac=b"node_id,x_m,y_m,z_m,activation_s\n0,0,0,0,0\n1,0.001,0,0,0\n2,0,0.001,0,0\n3,0,0,0.001,0\n";
    fs::write(electrical.join("config.json"), ec).unwrap();
    fs::write(electrical.join("activation.csv"), ac).unwrap();
    let receipt = serde_json::json!({"schema":"heart-br77-mesh-result-v1","status":"completed","mesh_sha256":hash(xml),"config_sha256":hash(ec),"activation_sha256":hash(ac),"end_time_s":0.02,"nodes":4,"tetrahedra":1});
    fs::write(
        electrical.join("run.json"),
        serde_json::to_vec(&receipt).unwrap(),
    )
    .unwrap();
    let config = d.path().join("config.json");
    let mut c = serde_json::json!({"schema":"heart-electrical-mechanics-v1","sample_time_s":0.01,"pulse_duration_s":0.1,"peak_tension_pa":10000.0,"fiber":[1.,0.,0.],"young_modulus_pa":10000.,"poisson_ratio":0.3,"clamp_box_min_m":[-1e-12,-1e-12,-1e-12],"clamp_box_max_m":[1e-12,0.0011,0.0011],"provenance":"synthetic test"});
    fs::write(&config, serde_json::to_vec(&c).unwrap()).unwrap();
    let out = d.path().join("out");
    let result = run(&mesh, &electrical, &config, &out);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let csv = fs::read_to_string(out.join("displacement.csv")).unwrap();
    let ux: f64 = csv
        .lines()
        .nth(2)
        .unwrap()
        .split(',')
        .nth(4)
        .unwrap()
        .parse()
        .unwrap();
    let lambda = 1.0 + ux / 0.001;
    // Independent homogeneous deformation: P11=0 with F=diag(lambda,1,1).
    let mu = 10000.0 / (2.0 * 1.3);
    let bulk = 10000.0 / (3.0 * 0.4);
    let t = 10000.0 * (std::f64::consts::PI * 0.1).sin().powi(2);
    let stress = mu * lambda.powf(-2.0 / 3.0) * (lambda - (lambda * lambda + 2.0) / (3.0 * lambda))
        + bulk * (lambda - 1.0) / lambda
        + t * lambda;
    assert!(ux < 0.0 && stress.abs() < 0.01, "ux={ux}, stress={stress}");
    let vt = hemo_io::vtu::read_tetrahedral(
        &fs::read(out.join("mechanics.vtu")).unwrap(),
        &[hemo_io::vtu::PointArrayRequest {
            name: "displacement_m",
            components: 3,
        }],
        Default::default(),
        || false,
    )
    .unwrap();
    assert_eq!(vt.point_arrays()[0].values()[3], ux);
    fs::write(electrical.join("activation.csv"), b"corrupted").unwrap();
    let bad = d.path().join("bad");
    assert!(!run(&mesh, &electrical, &config, &bad).status.success());
    assert!(!bad.exists());
    fs::write(electrical.join("activation.csv"), ac).unwrap();
    c["sample_time_s"] = serde_json::json!(0.03);
    fs::write(&config, serde_json::to_vec(&c).unwrap()).unwrap();
    assert!(!run(&mesh, &electrical, &config, &bad).status.success());
    assert!(!bad.exists());
}
