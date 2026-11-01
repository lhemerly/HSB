#![cfg(target_os = "linux")]
use sha2::{Digest, Sha256};
use std::{fs, os::unix::fs::PermissionsExt, path::Path, process::Command};
fn hash(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}

#[test]
fn workflow_runs_existing_stages_and_records_failure() {
    let tmp = tempfile::tempdir().unwrap();
    let root = tmp.path();
    let seg = root.join("seg");
    fs::create_dir(&seg).unwrap();
    let surface = br#"<VTKFile type="PolyData" version="0.1" byte_order="LittleEndian"><PolyData><Piece NumberOfPoints="8" NumberOfPolys="12"><Points><DataArray type="Float64" NumberOfComponents="3" format="ascii">-0.005 -0.005 0 0.005 -0.005 0 0.005 0.005 0 -0.005 0.005 0 -0.005 -0.005 0.01 0.005 -0.005 0.01 0.005 0.005 0.01 -0.005 0.005 0.01</DataArray></Points><Polys><DataArray type="Int32" Name="connectivity" format="ascii">0 2 1 0 3 2 4 5 6 4 6 7 0 1 5 0 5 4 1 2 6 1 6 5 2 3 7 2 7 6 3 0 4 3 4 7</DataArray><DataArray type="Int32" Name="offsets" format="ascii">3 6 9 12 15 18 21 24 27 30 33 36</DataArray></Polys></Piece></PolyData></VTKFile>"#;
    let mask = b"synthetic mask";
    let seg_config = br#"{"schema":"heart-seeded-segmentation-v1"}"#;
    let seg_record = serde_json::json!({"schema":"heart-seeded-segmentation-result-v1","input":{"content_set_sha256":hash(b"synthetic DICOM")},"config_sha256":hash(seg_config),"surface":{"file":"surface.vtp","units":"metres","sha256":hash(surface)},"mask":{"file":"mask.nrrd","sha256":hash(mask)}});
    for (name, bytes) in [
        ("surface.vtp", surface.to_vec()),
        ("mask.nrrd", mask.to_vec()),
        ("config.json", seg_config.to_vec()),
        (
            "segmentation.json",
            serde_json::to_vec(&seg_record).unwrap(),
        ),
    ] {
        fs::write(seg.join(name), bytes).unwrap();
    }
    let setup = root.join("setup.json");
    fs::write(&setup,serde_json::to_vec(&serde_json::json!({"schema":"heart-vessel-setup-v2","surface_format":"vtp","surface_scale_to_m":1.0,"centerline_points_m":[[0,0,0.004],[0,0,0.006]],"maximum_segment_length_m":0.01,"section_tolerance_m":1e-10,"viscosity_pa_s":0.004,"resistance_case_units_per_si":1e-6,"vessel_index":0,"anatomy_provenance":"synthetic cube","coordinate_frame":"synthetic metres","acquisition_phase":"synthetic","resistance_units":"synthetic"})).unwrap()).unwrap();
    let case = root.join("case.json");
    fs::write(&case,br#"{"simulation_parameters":{"number_of_cardiac_cycles":1,"number_of_time_pts_per_cardiac_cycle":3,"output_variable_based":true,"output_all_cycles":true},"vessels":[{"zero_d_element_type":"BloodVessel","zero_d_element_values":{"R_poiseuille":10.0}}]}"#).unwrap();
    let solver = root.join("solver");
    fs::write(
        &solver,
        "#!/bin/sh\nprintf 'name,time,y\na,0,0\na,1,1\na,2,2\n' > \"$2\"\n",
    )
    .unwrap();
    fs::set_permissions(&solver, fs::Permissions::from_mode(0o700)).unwrap();
    let data = root.join("data.csv");
    fs::write(&data, "time,value\n0,0\n1,1\n2,2\n").unwrap();
    let fit = root.join("fit.json");
    fs::write(&fit,serde_json::to_vec(&serde_json::json!({"schema":"heart-svzerod-grid-fit-v1","pointer":"/vessels/0/zero_d_element_values/R_poiseuille","candidates":[10,20],"field":"a","objective":"rmse","time_scale":1,"time_offset":0,"value_scale":1,"value_offset":0,"time_unit":"synthetic","value_unit":"synthetic","provenance":"synthetic fixture"})).unwrap()).unwrap();
    let run = |dest: &Path, observation: &Path| {
        Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
            .args(["image-fit", "--segmentation"])
            .arg(&seg)
            .arg("--vessel-config")
            .arg(&setup)
            .arg("--case")
            .arg(&case)
            .arg("--solver")
            .arg(&solver)
            .arg("--fit-config")
            .arg(&fit)
            .arg("--data")
            .arg(observation)
            .arg("--output")
            .arg(dest)
            .output()
            .unwrap()
    };
    let output = root.join("completed");
    let result = run(&output, &data);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let receipt: serde_json::Value =
        serde_json::from_slice(&fs::read(output.join("workflow.json")).unwrap()).unwrap();
    assert_eq!(receipt["status"], "completed");
    assert_eq!(receipt["candidate_count"], 2);
    assert_eq!(receipt["best_candidate"], "candidate-000");
    assert_eq!(
        receipt["fit_sha256"],
        hash(&fs::read(output.join("fit/fit.json")).unwrap())
    );
    assert!(!output.join("workflow-failure.json").exists());
    let failed = root.join("failed");
    assert!(!run(&failed, &root.join("missing.csv")).status.success());
    let failure: serde_json::Value =
        serde_json::from_slice(&fs::read(failed.join("workflow-failure.json")).unwrap()).unwrap();
    assert_eq!(failure["stage"], "fit");
    assert!(!failed.join("workflow.json").exists());
    assert!(!run(&output, &data).status.success());
    assert!(output.join("workflow.json").exists());
}
