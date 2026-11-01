#![cfg(target_os = "linux")]
use sha2::{Digest, Sha256};
use std::{fs, os::unix::fs::PermissionsExt, process::Command};
fn hash(b: &[u8]) -> String {
    format!("{:x}", Sha256::digest(b))
}
#[test]
fn fit_binds_preparation_and_segmentation_and_rejects_tampering() {
    let t = tempfile::tempdir().unwrap();
    let base = t.path();
    let prep = base.join("prep");
    let seg = base.join("seg");
    fs::create_dir(&prep).unwrap();
    fs::create_dir(&seg).unwrap();
    let source = serde_json::json!({"simulation_parameters":{"number_of_cardiac_cycles":1,"number_of_time_pts_per_cardiac_cycle":3,"output_variable_based":true,"output_all_cycles":true},"vessels":[{"zero_d_element_type":"BloodVessel","zero_d_element_values":{"R_poiseuille":10.0}}]});
    let original = serde_json::to_vec(&source).unwrap();
    let mut prepared = source;
    prepared["vessels"][0]["zero_d_element_values"]["R_poiseuille"] = serde_json::json!(12.5);
    let case = serde_json::to_vec(&prepared).unwrap();
    let setup = br#"{"schema":"heart-vessel-setup-v2","vessel_index":0}"#;
    let seg_config = br#"{"schema":"heart-seeded-segmentation-v1"}"#;
    let surface = b"synthetic VTP";
    let mask = b"synthetic NRRD";
    let seg_report = serde_json::json!({"schema":"heart-seeded-segmentation-result-v1","input":{"content_set_sha256":hash(b"synthetic DICOM")},"config_sha256":hash(seg_config),"surface":{"file":"surface.vtp","units":"metres","sha256":hash(surface)},"mask":{"file":"mask.nrrd","sha256":hash(mask)}});
    let geom = serde_json::json!({"schema":"heart-vessel-preparation-v2","surface_format":"vtp","surface_sha256":hash(surface),"setup_sha256":hash(setup),"source_case_sha256":hash(&original),"prepared_case_sha256":hash(&case),"changes":[{"pointer":"/vessels/0/zero_d_element_values/R_poiseuille","original":10.0,"replacement":12.5}],"resistance_in_case_units":12.5,"centerline_source":null});
    for (path, bytes) in [
        (
            prep.join("geometry.json"),
            serde_json::to_vec(&geom).unwrap(),
        ),
        (prep.join("setup.json"), setup.to_vec()),
        (prep.join("source-case.json"), original),
        (prep.join("case.json"), case),
        (
            seg.join("segmentation.json"),
            serde_json::to_vec(&seg_report).unwrap(),
        ),
        (seg.join("config.json"), seg_config.to_vec()),
        (seg.join("surface.vtp"), surface.to_vec()),
        (seg.join("mask.nrrd"), mask.to_vec()),
    ] {
        fs::write(path, bytes).unwrap();
    }
    let solver = base.join("solver");
    fs::write(
        &solver,
        "#!/bin/sh\nprintf 'name,time,y\na,0,0\na,1,1\na,2,2\n' > \"$2\"\n",
    )
    .unwrap();
    fs::set_permissions(&solver, fs::Permissions::from_mode(0o700)).unwrap();
    let data = base.join("data.csv");
    fs::write(&data, "time,value\n0,0\n1,1\n2,2\n").unwrap();
    let cfg = base.join("fit.json");
    fs::write(&cfg,serde_json::to_vec(&serde_json::json!({"schema":"heart-svzerod-grid-fit-v1","pointer":"/vessels/0/zero_d_element_values/R_poiseuille","candidates":[10,20],"field":"a","objective":"rmse","time_scale":1,"time_offset":0,"value_scale":1,"value_offset":0,"time_unit":"synthetic","value_unit":"synthetic","provenance":"synthetic fixture"})).unwrap()).unwrap();
    let out = base.join("out");
    let run = |path: &std::path::Path| {
        Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
            .arg("fit-0d")
            .arg("--solver")
            .arg(&solver)
            .arg("--prepared")
            .arg(&prep)
            .arg("--segmentation")
            .arg(&seg)
            .arg("--data")
            .arg(&data)
            .arg("--config")
            .arg(&cfg)
            .arg("--output")
            .arg(path)
            .output()
            .unwrap()
    };
    let result = run(&out);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(out.join("fit.json")).unwrap()).unwrap();
    assert_eq!(
        report["prepared_input_provenance"]["fit_varies_geometry_parameter"],
        true
    );
    assert_eq!(
        report["prepared_input_provenance"]["surface_sha256"],
        hash(surface)
    );
    assert_eq!(
        fs::read(out.join("input-provenance/segmentation.json")).unwrap(),
        fs::read(seg.join("segmentation.json")).unwrap()
    );
    fs::write(seg.join("mask.nrrd"), b"changed").unwrap();
    let bad = base.join("bad");
    assert!(!run(&bad).status.success());
    assert!(!bad.exists());
    fs::write(seg.join("mask.nrrd"), mask).unwrap();
    fs::remove_file(seg.join("segmentation.json")).unwrap();
    let labelmap = base.join("labelmap.nrrd");
    fs::write(&labelmap, b"synthetic original labelmap").unwrap();
    let import = serde_json::json!({"schema":"heart-imported-labelmap-result-v1","input":{"content_set_sha256":hash(b"synthetic DICOM")},"labelmap_sha256":hash(b"synthetic original labelmap"),"label":2,"surface":{"file":"surface.vtp","units":"metres","sha256":hash(surface)},"mask":{"file":"mask.nrrd","sha256":hash(mask)}});
    fs::write(
        seg.join("import.json"),
        serde_json::to_vec(&import).unwrap(),
    )
    .unwrap();
    assert!(!run(&bad).status.success());
    assert!(!bad.exists());
    let imported_out = base.join("imported-fit");
    let imported_run = |path: &std::path::Path| {
        Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
            .arg("fit-0d")
            .arg("--solver")
            .arg(&solver)
            .arg("--prepared")
            .arg(&prep)
            .arg("--segmentation")
            .arg(&seg)
            .arg("--labelmap")
            .arg(&labelmap)
            .arg("--data")
            .arg(&data)
            .arg("--config")
            .arg(&cfg)
            .arg("--output")
            .arg(path)
            .output()
            .unwrap()
    };
    let result = imported_run(&imported_out);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let imported_report: serde_json::Value =
        serde_json::from_slice(&fs::read(imported_out.join("fit.json")).unwrap()).unwrap();
    assert_eq!(
        imported_report["prepared_input_provenance"]["segmentation_record_kind"],
        "imported-labelmap"
    );
    assert_eq!(
        imported_report["prepared_input_provenance"]["labelmap_sha256"],
        hash(b"synthetic original labelmap")
    );
    assert_eq!(
        imported_report["prepared_input_provenance"]["selected_label_asserted"],
        2
    );
    assert!(imported_out.join("input-provenance/import.json").exists());
    fs::write(&labelmap, b"changed").unwrap();
    assert!(!imported_run(&bad).status.success());
    assert!(!bad.exists());
}
