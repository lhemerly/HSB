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
    let validation_config = root.join("validation-config.json");
    let validation = serde_json::json!({"schema":"heart-image-fit-validation-v1","channels":[{"field":"a","time_scale":1.0,"time_offset":0.0,"value_scale":1.0,"value_offset":0.0,"time_unit":"synthetic","value_unit":"synthetic","provenance":"synthetic holdout"}]});
    fs::write(&validation_config, serde_json::to_vec(&validation).unwrap()).unwrap();
    let holdout = root.join("holdout.csv");
    fs::write(&holdout, "time,value,stddev\n0.5,0.5,1\n1.5,1.5,1\n").unwrap();
    let run_holdout = |dest: &Path, obs: &Path, config: &Path| {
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
            .arg(&data)
            .arg("--validation-config")
            .arg(config)
            .arg("--validation-data")
            .arg(obs)
            .arg("--output")
            .arg(dest)
            .output()
            .unwrap()
    };
    let valid = root.join("validated");
    let result = run_holdout(&valid, &holdout, &validation_config);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let receipt: serde_json::Value =
        serde_json::from_slice(&fs::read(valid.join("workflow.json")).unwrap()).unwrap();
    assert_eq!(
        receipt["validation"]["channels"][0]["observation_sha256"],
        hash(&fs::read(&holdout).unwrap())
    );
    assert_eq!(
        receipt["validation"]["channels"][0]["standardized_rmse"],
        0.0
    );
    let report: serde_json::Value = serde_json::from_slice(
        &fs::read(valid.join("validation/channel-000/comparison.json")).unwrap(),
    )
    .unwrap();
    assert_eq!(report["role_asserted"], "validation");
    assert_eq!(
        report["run_receipt_sha256"],
        receipt["best_run_receipt_sha256"]
    );
    let mut repeated_config = validation.clone();
    let repeated_channel = repeated_config["channels"][0].clone();
    repeated_config["channels"]
        .as_array_mut()
        .unwrap()
        .push(repeated_channel);
    fs::write(
        &validation_config,
        serde_json::to_vec(&repeated_config).unwrap(),
    )
    .unwrap();
    let repeated = root.join("repeated-holdout");
    let result = Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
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
        .arg(&data)
        .arg("--validation-config")
        .arg(&validation_config)
        .arg("--validation-data")
        .arg(&holdout)
        .arg("--validation-data")
        .arg(&holdout)
        .arg("--output")
        .arg(&repeated)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let repeated_receipt: serde_json::Value =
        serde_json::from_slice(&fs::read(repeated.join("workflow.json")).unwrap()).unwrap();
    assert_eq!(
        repeated_receipt["validation"]["duplicate_holdout_bytes"],
        true
    );
    fs::write(&validation_config, serde_json::to_vec(&validation).unwrap()).unwrap();
    let duplicate = root.join("duplicate-holdout");
    let copied_calibration = root.join("same-bytes-different-name.csv");
    fs::write(&copied_calibration, fs::read(&data).unwrap()).unwrap();
    assert!(
        !run_holdout(&duplicate, &copied_calibration, &validation_config)
            .status
            .success()
    );
    assert!(!duplicate.exists());
    let mut mismatch = validation.clone();
    let extra_channel = mismatch["channels"][0].clone();
    mismatch["channels"]
        .as_array_mut()
        .unwrap()
        .push(extra_channel);
    fs::write(&validation_config, serde_json::to_vec(&mismatch).unwrap()).unwrap();
    let mismatch_out = root.join("validation-count-mismatch");
    assert!(
        !run_holdout(&mismatch_out, &holdout, &validation_config)
            .status
            .success()
    );
    assert!(!mismatch_out.exists());
    let mut invalid = validation.clone();
    invalid["channels"][0]["time_scale"] = serde_json::json!(0.0);
    fs::write(&validation_config, serde_json::to_vec(&invalid).unwrap()).unwrap();
    let bad_config = root.join("bad-validation-config");
    assert!(
        !run_holdout(&bad_config, &holdout, &validation_config)
            .status
            .success()
    );
    assert!(!bad_config.exists());
    fs::write(&validation_config, serde_json::to_vec(&validation).unwrap()).unwrap();
    fs::write(&holdout, "time,value\n5,5\n").unwrap();
    let outside = root.join("outside-validation");
    assert!(
        !run_holdout(&outside, &holdout, &validation_config)
            .status
            .success()
    );
    let failure: serde_json::Value =
        serde_json::from_slice(&fs::read(outside.join("workflow-failure.json")).unwrap()).unwrap();
    assert_eq!(failure["stage"], "validation");
    assert!(!outside.join("workflow.json").exists());
}
