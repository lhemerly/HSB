#![cfg(target_os = "linux")]
use std::{fs, os::unix::fs::PermissionsExt, path::Path, process::Command};
fn prepare(case: &Path, data: &Path, cfg: &Path, out: &Path) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
        .arg("prepare-0d-inlet")
        .arg("--case")
        .arg(case)
        .arg("--data")
        .arg(data)
        .arg("--config")
        .arg(cfg)
        .arg("--output")
        .arg(out)
        .output()
        .unwrap()
}
#[test]
fn inlet_conversion_and_fit_provenance_reject_invalid_inputs() {
    let d = tempfile::tempdir().unwrap();
    let root = d.path();
    let case = root.join("case.json");
    let source = serde_json::json!({"simulation_parameters":{"number_of_cardiac_cycles":1,"number_of_time_pts_per_cardiac_cycle":3,"output_variable_based":true,"output_all_cycles":true},"boundary_conditions":[{"bc_name":"INFLOW","bc_type":"FLOW","bc_values":{"t":[0.0,1.0],"Q":[1.0,1.0]}}],"vessels":[{"boundary_conditions":{"inlet":"INFLOW"},"R":10.0}]});
    fs::write(&case, serde_json::to_vec(&source).unwrap()).unwrap();
    let data = root.join("waveform.csv");
    fs::write(&data, "time,value\n0,10\n250,30\n500,10\n750,-5\n1000,10\n").unwrap();
    let cfg = root.join("inlet.json");
    let c = serde_json::json!({"schema":"heart-0d-inlet-setup-v1","boundary_name":"INFLOW","periodicity":"repeat","time_case_units_per_data_unit":0.001,"time_offset_case_units":0.0,"flow_case_units_per_data_unit":1.0,"flow_offset_case_units":0.0,"endpoint_tolerance_case_units":0.0,"data_time_unit":"ms","data_flow_unit":"mL/s","case_time_unit":"s","case_flow_unit":"cm3/s","provenance":"synthetic test"});
    fs::write(&cfg, serde_json::to_vec(&c).unwrap()).unwrap();
    let inlet = root.join("inlet");
    let result = prepare(&case, &data, &cfg, &inlet);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let generated: serde_json::Value =
        serde_json::from_slice(&fs::read(inlet.join("case.json")).unwrap()).unwrap();
    assert_eq!(
        generated["boundary_conditions"][0]["bc_values"]["t"],
        serde_json::json!([0.0, 0.25, 0.5, 0.75, 1.0])
    );
    assert_eq!(
        generated["boundary_conditions"][0]["bc_values"]["Q"],
        serde_json::json!([10.0, 30.0, 10.0, -5.0, 10.0])
    );
    assert_eq!(generated["vessels"], source["vessels"]);
    let mut endpoint_cfg = c.clone();
    endpoint_cfg["schema"] = serde_json::json!("heart-0d-inlet-setup-v2");
    endpoint_cfg["solver_rho_infty"] = serde_json::json!(0.0);
    let endpoint_config = root.join("endpoint-config.json");
    fs::write(&endpoint_config, serde_json::to_vec(&endpoint_cfg).unwrap()).unwrap();
    let endpoint = root.join("endpoint");
    let result = prepare(&case, &data, &endpoint_config, &endpoint);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let endpoint_case: serde_json::Value =
        serde_json::from_slice(&fs::read(endpoint.join("case.json")).unwrap()).unwrap();
    assert_eq!(endpoint_case["simulation_parameters"]["rho_infty"], 0.0);
    assert_eq!(
        endpoint_case["boundary_conditions"],
        generated["boundary_conditions"]
    );
    let receipt: serde_json::Value =
        serde_json::from_slice(&fs::read(endpoint.join("inlet-preparation.json")).unwrap())
            .unwrap();
    assert_eq!(receipt["schema"], "heart-0d-inlet-preparation-v2");
    assert_eq!(receipt["integrator_override"]["previous_present"], false);
    assert_eq!(receipt["integrator_override"]["selected"], 0.0);
    let mut source_with_rho = source.clone();
    source_with_rho["simulation_parameters"]["rho_infty"] = serde_json::json!(0.5);
    let case_with_rho = root.join("case-with-rho.json");
    fs::write(
        &case_with_rho,
        serde_json::to_vec(&source_with_rho).unwrap(),
    )
    .unwrap();
    let replaced = root.join("replaced-rho");
    assert!(
        prepare(&case_with_rho, &data, &endpoint_config, &replaced)
            .status
            .success()
    );
    let replaced_receipt: serde_json::Value =
        serde_json::from_slice(&fs::read(replaced.join("inlet-preparation.json")).unwrap())
            .unwrap();
    assert_eq!(
        replaced_receipt["integrator_override"]["previous_present"],
        true
    );
    assert_eq!(replaced_receipt["integrator_override"]["previous"], 0.5);
    endpoint_cfg["solver_rho_infty"] = serde_json::json!(1.1);
    fs::write(&endpoint_config, serde_json::to_vec(&endpoint_cfg).unwrap()).unwrap();
    let invalid_endpoint = root.join("invalid-endpoint");
    assert!(
        !prepare(&case, &data, &endpoint_config, &invalid_endpoint)
            .status
            .success()
    );
    assert!(!invalid_endpoint.exists());
    let solver = root.join("solver");
    fs::write(
        &solver,
        "#!/bin/sh\nprintf 'name,time,y\na,0,0\na,0.5,1\na,1,2\n' > \"$2\"\n",
    )
    .unwrap();
    fs::set_permissions(&solver, fs::Permissions::from_mode(0o700)).unwrap();
    let obs = root.join("observations.csv");
    fs::write(&obs, "time,value\n0,0\n0.5,1\n1,2\n").unwrap();
    let fit_cfg = root.join("fit.json");
    fs::write(&fit_cfg,serde_json::to_vec(&serde_json::json!({"schema":"heart-svzerod-grid-fit-v1","pointer":"/vessels/0/R","candidates":[10,20],"field":"a","objective":"rmse","time_scale":1,"time_offset":0,"value_scale":1,"value_offset":0,"time_unit":"synthetic","value_unit":"synthetic","provenance":"synthetic"})).unwrap()).unwrap();
    let out = root.join("fit");
    let run = |out: &Path| {
        Command::new(env!("CARGO_BIN_EXE_hemo-sim"))
            .arg("fit-0d")
            .arg("--solver")
            .arg(&solver)
            .arg("--case")
            .arg(&case)
            .arg("--inlet")
            .arg(&inlet)
            .arg("--data")
            .arg(&obs)
            .arg("--config")
            .arg(&fit_cfg)
            .arg("--output")
            .arg(out)
            .output()
            .unwrap()
    };
    let result = run(&out);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let fit: serde_json::Value =
        serde_json::from_slice(&fs::read(out.join("fit.json")).unwrap()).unwrap();
    assert_eq!(
        fit["inlet_input_provenance"]["fit_varies_inlet_values"],
        false
    );
    assert_eq!(
        fit["inlet_input_provenance"]["fit_observation_matches_waveform"],
        serde_json::json!([false])
    );
    assert_eq!(
        fs::read(out.join("inlet-provenance/waveform.csv")).unwrap(),
        fs::read(&data).unwrap()
    );
    fs::write(inlet.join("waveform.csv"), "time,value\n0,1\n1,1\n").unwrap();
    let bad = root.join("bad");
    assert!(!run(&bad).status.success());
    assert!(!bad.exists());
    for wave in [
        "time,value\n0,10\n900,10\n",
        "time,value\n0,10\n1000,11\n",
        "time,value\n0,10\n0,10\n1000,10\n",
        "time,value,stddev\n0,10,1\n1000,10,1\n",
    ] {
        fs::write(&data, wave).unwrap();
        assert!(
            !prepare(&case, &data, &cfg, &bad).status.success(),
            "{wave}"
        );
        assert!(!bad.exists());
    }
    let mut shared = source.clone();
    shared["vessels"][0]["boundary_conditions"]["outlet"] = serde_json::json!("INFLOW");
    fs::write(&case, serde_json::to_vec(&shared).unwrap()).unwrap();
    fs::write(&data, "time,value\n0,10\n1000,10\n").unwrap();
    assert!(!prepare(&case, &data, &cfg, &bad).status.success());
}
