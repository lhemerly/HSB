#![cfg(target_os = "linux")]
use super::*;
use sha2::{Digest, Sha256};

async fn status(api: &Api, path: &str, working: &[&str], seconds: u64) -> Value {
    tokio::time::timeout(Duration::from_secs(seconds), async {
        loop {
            let value = decoded(
                api.router(),
                request("GET", path, Some(TOKEN), Body::empty()),
                StatusCode::OK,
            )
            .await;
            if !working.contains(&value["status"].as_str().unwrap()) {
                break value;
            }
            tokio::time::sleep(Duration::from_millis(100)).await;
        }
    })
    .await
    .unwrap()
}

async fn artifacts(api: &Api, path: &str, value: &Value) -> Vec<Value> {
    let mut checked = Vec::new();
    for entry in value["artifacts"].as_array().unwrap() {
        let url = format!("{path}/artifacts/{}", entry["artifact"].as_str().unwrap());
        decoded(
            api.router(),
            request("GET", &url, Some(FOREIGN), Body::empty()),
            StatusCode::NOT_FOUND,
        )
        .await;
        let response = api
            .router()
            .oneshot(request("GET", &url, Some(TOKEN), Body::empty()))
            .await
            .unwrap();
        assert_eq!(response.status(), StatusCode::OK);
        assert_eq!(response.headers()["cache-control"], "no-store");
        assert_eq!(response.headers()["x-content-type-options"], "nosniff");
        let bytes = to_bytes(response.into_body(), 500_000_000).await.unwrap();
        assert_eq!(bytes.len() as u64, entry["bytes"].as_u64().unwrap());
        assert_eq!(format!("{:x}", Sha256::digest(&bytes)), entry["sha256"]);
        checked.push(entry.clone());
    }
    checked
}

#[tokio::test]
#[ignore = "requires a private copy of retained public CT reconstruction, trusted meshing/native runtimes and explicit research setup"]
async fn corrected_ct_myocardium_owned_mesh_model_native_run_and_restart() {
    let root = std::path::PathBuf::from(
        std::env::var_os("HEART_CT_SIMULATION_API_OUTPUT").expect("set private retained CT copy"),
    );
    let meshing = hemo_exams::meshing::MeshingRuntime::load(
        std::env::var_os("HEART_MESH_RUNTIME_CONFIG").expect("set meshing runtime"),
    )
    .unwrap();
    let native = hemo_exams::solid::NativeRuntime::load(
        std::env::var_os("HEART_SOLID_RUNTIME_CONFIG").expect("set native runtime"),
    )
    .unwrap();
    let setup =
        std::fs::read(std::env::var_os("HEART_MODEL_SETUP").expect("set explicit research setup"))
            .unwrap();
    let api = api_with_runtimes(&root, true, Some(native), Some(meshing));
    let list = decoded(
        api.router(),
        request("GET", "/v1/exams", Some(TOKEN), Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(list.as_array().unwrap().len(), 1);
    let id = list[0]["exam_id"].as_str().unwrap();
    let exam_path = format!("/v1/exams/{id}");
    let exam = decoded(
        api.router(),
        request("GET", &exam_path, Some(TOKEN), Body::empty()),
        StatusCode::OK,
    )
    .await;
    let reconstructions = exam["reconstructions"].clone();
    let corrected = reconstructions.as_array().unwrap().last().unwrap();
    assert!(!corrected["parent_reconstruction_id"].is_null());
    assert_eq!(corrected["status"], "ready");
    let reconstruction_path = format!(
        "{exam_path}/reconstructions/{}",
        corrected["reconstruction_id"].as_str().unwrap()
    );
    let mut select = anatomy::json_request(
        "POST",
        &format!("{reconstruction_path}/anatomy"),
        json!({"label":44}),
        TOKEN,
    );
    select.headers_mut().insert(
        "x-hemo-exam-policy-ack",
        hemo_exams::POLICY_VERSION.parse().unwrap(),
    );
    let selected = decoded(api.router(), select, StatusCode::ACCEPTED).await;
    let anatomy_id = selected["anatomy"]["anatomy_id"].as_str().unwrap();
    let anatomy_path = format!("{exam_path}/anatomy/{anatomy_id}");
    let anatomy = tokio::time::timeout(Duration::from_secs(180), async {
        loop {
            let e = decoded(
                api.router(),
                request("GET", &exam_path, Some(TOKEN), Body::empty()),
                StatusCode::OK,
            )
            .await;
            let a = &e["anatomy"];
            if a["status"] != "processing" {
                break a.clone();
            }
            tokio::time::sleep(Duration::from_millis(100)).await;
        }
    })
    .await
    .unwrap();
    assert_eq!(anatomy["status"], "ready", "{anatomy}");
    assert_eq!(anatomy["review"], "pending");
    decoded(api.router(),anatomy::json_request("PUT",&format!("{anatomy_path}/review"),json!({"geometry_checked":true,"anatomical_label_checked":true,"limitations_acknowledged":true}),TOKEN),StatusCode::OK).await;
    let mesh = decoded(
        api.router(),
        meshing::mesh_request(id, anatomy_id),
        StatusCode::ACCEPTED,
    )
    .await;
    let mesh_path = format!("{exam_path}/meshes/{}", mesh["mesh_id"].as_str().unwrap());
    let mesh = status(&api, &mesh_path, &["processing"], 330).await;
    assert_eq!(mesh["status"], "ready", "{mesh}");
    assert!(mesh["summary"]["vertices"].as_u64().unwrap() > 100_000);
    assert!(mesh["summary"]["tetrahedra"].as_u64().unwrap() > 500_000);
    let model = decoded(
        api.router(),
        meshing::owned_model_request(id, anatomy_id, mesh["mesh_id"].as_str().unwrap(), &setup),
        StatusCode::ACCEPTED,
    )
    .await;
    let model_path = format!(
        "{exam_path}/solid-models/{}",
        model["model_id"].as_str().unwrap()
    );
    let model = status(&api, &model_path, &["preparing"], 180).await;
    assert_eq!(model["status"], "ready", "{model}");
    let run=decoded(api.router(),anatomy::json_request("POST",&format!("{model_path}/runs"),json!({"linear_backend":"petsc-gamg","resource_profile":"anatomy","acknowledge_research_only":true}),TOKEN),StatusCode::ACCEPTED).await;
    let run_path = format!("{model_path}/runs/{}", run["run_id"].as_str().unwrap());
    let run = status(&api, &run_path, &["running", "cancel_requested"], 720).await;
    assert_eq!(run["status"], "completed_unvalidated", "{run}");
    assert_eq!(run["physical_validation"], "not_evaluated");
    assert_eq!(run["clinical_validation"], false);
    assert_eq!(run["gpu_numerical_execution_verified"], false);
    api.shutdown().await.unwrap();
    drop(api);
    let api = super::api(&root, true);
    let retained = decoded(
        api.router(),
        request("GET", &run_path, Some(TOKEN), Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(retained, run);
    decoded(
        api.router(),
        request("GET", &run_path, Some(FOREIGN), Body::empty()),
        StatusCode::NOT_FOUND,
    )
    .await;
    let final_exam = decoded(
        api.router(),
        request("GET", &exam_path, Some(TOKEN), Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(reconstructions, final_exam["reconstructions"]);
    let mut checks = Vec::new();
    for r in reconstructions.as_array().unwrap() {
        let path = format!(
            "{exam_path}/reconstructions/{}",
            r["reconstruction_id"].as_str().unwrap()
        );
        checks.extend(artifacts(&api, &path, r).await);
    }
    checks.extend(artifacts(&api, &anatomy_path, &final_exam["anatomy"]).await);
    checks.extend(artifacts(&api, &mesh_path, &mesh).await);
    checks.extend(artifacts(&api, &model_path, &model).await);
    checks.extend(artifacts(&api, &run_path, &run).await);
    assert!(
        checks
            .iter()
            .any(|a| a["artifact"] == "native/1-procs/result_002.vtu")
    );
    let model_directory = root
        .join("exams")
        .join(id)
        .join(format!("solid-{}", model["model_id"].as_str().unwrap()));
    let report: Value =
        serde_json::from_slice(&std::fs::read(model_directory.join("anatomy.json")).unwrap())
            .unwrap();
    assert_eq!(
        report["surface_interfaces"]["area_summation"],
        "compensated Float64"
    );
    std::fs::write(root.join("simulation-control-private.json"),serde_json::to_vec_pretty(&json!({
        "schema":"heart-automatic-ct-native-api-control-v1","exam_id":id,"anatomy":final_exam["anatomy"],
        "reconstruction":corrected,"mesh":mesh,"model":model,"run":run,
        "artifacts_verified_after_restart":checks.len(),"artifact_download_bytes":checks.iter().map(|a|a["bytes"].as_u64().unwrap()).sum::<u64>(),
        "source_reconstruction_records_unchanged":true,"foreign_owner_not_found":true,
        "model_directory":model_directory,"http_router_library_observed":true,"network_listener_observed":false,
        "caller_review":"test-owned numerical research control; no independent anatomical validation",
        "physical_audits":"pending separate independent checks","clinical_validation":false
    })).unwrap()).unwrap();
}
