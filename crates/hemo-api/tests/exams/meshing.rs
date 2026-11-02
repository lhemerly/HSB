use super::*;
use sha2::{Digest, Sha256};
pub(super) fn mesh_request(exam: &str, anatomy: &str) -> Request<Body> {
    let mut r = super::anatomy::json_request(
        "POST",
        &format!("/v1/exams/{exam}/meshes"),
        json!({"anatomy_id":anatomy}),
        TOKEN,
    );
    r.headers_mut().insert(
        "x-hemo-exam-policy-ack",
        hemo_exams::POLICY_VERSION.parse().unwrap(),
    );
    r
}
pub(super) fn owned_model_request(
    exam: &str,
    anatomy: &str,
    mesh: &str,
    setup: &[u8],
) -> Request<Body> {
    let options = json!({"anatomy_id":anatomy,"mesh_id":mesh}).to_string();
    let mut body = Vec::new();
    for (name, bytes) in [("options", options.as_bytes()), ("setup", setup)] {
        body.extend_from_slice(
            format!("--mesh-model\r\nContent-Disposition: form-data; name=\"{name}\"\r\n\r\n")
                .as_bytes(),
        );
        body.extend_from_slice(bytes);
        body.extend_from_slice(b"\r\n");
    }
    body.extend_from_slice(b"--mesh-model--\r\n");
    let mut r = request(
        "POST",
        &format!("/v1/exams/{exam}/solid-models"),
        Some(TOKEN),
        Body::from(body),
    );
    r.headers_mut().insert(
        "content-type",
        "multipart/form-data; boundary=mesh-model".parse().unwrap(),
    );
    r.headers_mut().insert(
        "x-hemo-exam-policy-ack",
        hemo_exams::POLICY_VERSION.parse().unwrap(),
    );
    r
}
#[tokio::test]
async fn meshing_policy_precedes_body_and_capability_is_independent() {
    let root = tempfile::tempdir().unwrap();
    let runtime =
        hemo_exams::meshing::MeshingRuntime::new(hemo_exams::meshing::MeshingRuntimeConfig {
            runner: "/bin/false".into(),
            mesher: "/bin/true".into(),
        })
        .unwrap();
    let api = api_with_runtimes(root.path(), true, None, Some(runtime));
    let response = api
        .router()
        .oneshot(request("GET", "/v1/capabilities", None, Body::empty()))
        .await
        .unwrap();
    assert_eq!(response.status(), StatusCode::OK);
    let cap: Value =
        serde_json::from_slice(&to_bytes(response.into_body(), 100000).await.unwrap()).unwrap();
    let schema = hemo_api::openapi::document_with_meshing(Default::default(), true, false, true);
    contract::assert_valid(
        &schema["paths"]["/v1/capabilities"]["get"]["responses"]["200"]["content"]["application/json"]
            ["schema"],
        &cap,
    );
    assert_eq!(cap["exams"]["native_meshing_jobs"], true);
    assert_eq!(cap["exams"]["native_static_solid_jobs"], false);
    let polls = Arc::new(AtomicUsize::new(0));
    let observed = polls.clone();
    let body = Body::from_stream(futures_util::stream::poll_fn(move |_| {
        observed.fetch_add(1, Ordering::SeqCst);
        std::task::Poll::Ready(Some(Ok::<_, std::io::Error>(
            axum::body::Bytes::from_static(b"never polled"),
        )))
    }));
    let path = "/v1/exams/00000000-0000-4000-8000-000000000001/meshes";
    decoded(
        api.router(),
        request("POST", path, Some(TOKEN), body),
        StatusCode::PRECONDITION_REQUIRED,
    )
    .await;
    assert_eq!(polls.load(Ordering::SeqCst), 0);
    let e = decoded(
        api.router(),
        upload(&hemo_viewer::demo::demo_images()),
        StatusCode::CREATED,
    )
    .await;
    let id = e["exam_id"].as_str().unwrap();
    let r = mesh_request(id, "00000000-0000-4000-8000-000000000002");
    decoded(api.router(), r, StatusCode::NOT_FOUND).await;
}

#[tokio::test]
#[ignore = "requires a private copy of the completed public CT reconstruction control and a current meshing runtime"]
async fn public_ct_reconstruction_mesh_and_restart_downloads() {
    let root = std::path::PathBuf::from(
        std::env::var_os("HEART_RECONSTRUCTION_API_OUTPUT")
            .expect("set private retained control copy"),
    );
    let runtime = hemo_exams::meshing::MeshingRuntime::load(
        std::env::var_os("HEART_MESH_RUNTIME_CONFIG").expect("set current meshing runtime"),
    )
    .unwrap();
    let api = api_with_runtimes(&root, true, None, Some(runtime));
    let list = decoded(
        api.router(),
        request("GET", "/v1/exams", Some(TOKEN), Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(list.as_array().unwrap().len(), 1);
    let id = list[0]["exam_id"].as_str().unwrap();
    let exam_path = format!("/v1/exams/{id}");
    let mut exam = decoded(
        api.router(),
        request("GET", &exam_path, Some(TOKEN), Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert!(!exam["reconstructions"].as_array().unwrap().is_empty());
    let requested_label = std::env::var("HEART_MESH_RECONSTRUCTION_LABEL")
        .ok()
        .map(|v| v.parse::<u8>().unwrap());
    if let Some(label) = requested_label {
        let reconstruction =
            exam["reconstructions"].as_array().unwrap().last().unwrap()["reconstruction_id"]
                .as_str()
                .unwrap();
        let mut select = anatomy::json_request(
            "POST",
            &format!("{exam_path}/reconstructions/{reconstruction}/anatomy"),
            json!({"label":label}),
            TOKEN,
        );
        select.headers_mut().insert(
            "x-hemo-exam-policy-ack",
            hemo_exams::POLICY_VERSION.parse().unwrap(),
        );
        decoded(api.router(), select, StatusCode::ACCEPTED).await;
        exam = tokio::time::timeout(Duration::from_secs(180), async {
            loop {
                let e = decoded(
                    api.router(),
                    request("GET", &exam_path, Some(TOKEN), Body::empty()),
                    StatusCode::OK,
                )
                .await;
                if e["anatomy"]["status"] == "ready" {
                    break e;
                }
                assert_ne!(e["anatomy"]["status"], "failed");
                tokio::time::sleep(Duration::from_millis(50)).await;
            }
        })
        .await
        .unwrap();
    }
    assert_eq!(exam["anatomy"]["status"], "ready");
    let anatomy = exam["anatomy"]["anatomy_id"].as_str().unwrap();
    let review = format!("{exam_path}/anatomy/{anatomy}/review");
    decoded(api.router(), anatomy::json_request("PUT", &review,
        json!({"geometry_checked":true,"anatomical_label_checked":true,"limitations_acknowledged":true}), TOKEN), StatusCode::OK).await;
    let started = decoded(
        api.router(),
        mesh_request(id, anatomy),
        StatusCode::ACCEPTED,
    )
    .await;
    let path = format!(
        "{exam_path}/meshes/{}",
        started["mesh_id"].as_str().unwrap()
    );
    let ready = tokio::time::timeout(Duration::from_secs(330), async {
        loop {
            let value = decoded(
                api.router(),
                request("GET", &path, Some(TOKEN), Body::empty()),
                StatusCode::OK,
            )
            .await;
            if value["status"] != "processing" {
                break value;
            }
            tokio::time::sleep(Duration::from_millis(50)).await;
        }
    })
    .await
    .unwrap();
    assert_eq!(ready["status"], "ready", "{ready}");
    assert_eq!(ready["clinical_validation"], false);
    assert_eq!(ready["anatomy_id"], anatomy);
    if requested_label == Some(44) {
        assert!(ready["summary"]["vertices"].as_u64().unwrap() > 100_000);
        assert!(ready["summary"]["tetrahedra"].as_u64().unwrap() > 500_000);
    }
    drop(api);
    let api = super::api(&root, true);
    let reopened = decoded(
        api.router(),
        request("GET", &path, Some(TOKEN), Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(ready, reopened);
    decoded(
        api.router(),
        request("GET", &path, Some(FOREIGN), Body::empty()),
        StatusCode::NOT_FOUND,
    )
    .await;
    let mut bytes = 0usize;
    let mut correspondence = Value::Null;
    let mut conditioning = Value::Null;
    for entry in ready["artifacts"].as_array().unwrap() {
        let name = entry["artifact"].as_str().unwrap();
        let artifact_path = format!("{path}/artifacts/{name}");
        let response = api
            .router()
            .oneshot(request("GET", &artifact_path, Some(TOKEN), Body::empty()))
            .await
            .unwrap();
        assert_eq!(response.status(), StatusCode::OK);
        let data = to_bytes(response.into_body(), 500_000_000).await.unwrap();
        assert_eq!(data.len() as u64, entry["bytes"].as_u64().unwrap());
        assert_eq!(format!("{:x}", Sha256::digest(&data)), entry["sha256"]);
        if name == "meshing.json" {
            let receipt: Value = serde_json::from_slice(&data).unwrap();
            correspondence = receipt["result"]["anatomy_mesh_link"].clone();
            conditioning = receipt["conditioning"].clone();
            assert_eq!(correspondence["coordinate_maximum_difference_m"], 0);
            assert!(
                correspondence["relative_volume_difference"]
                    .as_f64()
                    .unwrap()
                    <= 1e-8
            );
        }
        bytes += data.len();
        decoded(
            api.router(),
            request("GET", &artifact_path, Some(FOREIGN), Body::empty()),
            StatusCode::NOT_FOUND,
        )
        .await;
    }
    assert!(!correspondence.is_null());
    if requested_label == Some(44) {
        assert_eq!(conditioning["method"], "verified_half_voxel_lattice");
        assert_eq!(
            conditioning["original_source_coordinates_restored_exactly"],
            true
        );
    }
    std::fs::write(
        root.join("mesh-control-private.json"),
        serde_json::to_vec_pretty(&json!({
            "schema":"heart-public-ct-reconstruction-meshing-api-control-v1", "mesh":ready,
        "anatomy_mesh_link":correspondence,"conditioning":conditioning,"selected_reconstruction_label":requested_label,"restart_all_artifact_hashes_verified":true,
            "artifact_download_bytes":bytes,"foreign_owner_not_found":true,
            "caller_review":"test-owned research control; not independent anatomical validation",
            "http_router_library_observed":true,"network_listener_observed":false,
            "simulation_or_clinical_validation":false
        }))
        .unwrap(),
    )
    .unwrap();
}

#[tokio::test]
#[ignore = "requires a private copy of the completed CT myocardium meshing control, current native runtime and explicit research setup"]
async fn public_ct_large_owned_model_preparation_and_restart() {
    let root = std::path::PathBuf::from(
        std::env::var_os("HEART_RECONSTRUCTION_API_OUTPUT")
            .expect("set private meshing control copy"),
    );
    let runtime = hemo_exams::solid::NativeRuntime::load(
        std::env::var_os("HEART_SOLID_RUNTIME_CONFIG").expect("set current native runtime"),
    )
    .unwrap();
    let setup =
        std::fs::read(std::env::var_os("HEART_MODEL_SETUP").expect("set explicit research setup"))
            .unwrap();
    let api = api_with_native(&root, true, Some(runtime));
    let list = decoded(
        api.router(),
        request("GET", "/v1/exams", Some(TOKEN), Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(list.as_array().unwrap().len(), 1);
    let id = list[0]["exam_id"].as_str().unwrap();
    let exam = decoded(
        api.router(),
        request(
            "GET",
            &format!("/v1/exams/{id}"),
            Some(TOKEN),
            Body::empty(),
        ),
        StatusCode::OK,
    )
    .await;
    let anatomy = exam["anatomy"]["anatomy_id"].as_str().unwrap();
    let mesh = exam["meshes"].as_array().unwrap().last().unwrap();
    assert_eq!(mesh["status"], "ready");
    let started = decoded(
        api.router(),
        owned_model_request(id, anatomy, mesh["mesh_id"].as_str().unwrap(), &setup),
        StatusCode::ACCEPTED,
    )
    .await;
    let path = format!(
        "/v1/exams/{id}/solid-models/{}",
        started["model_id"].as_str().unwrap()
    );
    let ready = tokio::time::timeout(Duration::from_secs(180), async {
        loop {
            let m = decoded(
                api.router(),
                request("GET", &path, Some(TOKEN), Body::empty()),
                StatusCode::OK,
            )
            .await;
            if m["status"] != "preparing" {
                break m;
            }
            tokio::time::sleep(Duration::from_millis(50)).await;
        }
    })
    .await
    .unwrap();
    assert_eq!(ready["status"], "ready", "{ready}");
    let case = ready["artifacts"]
        .as_array()
        .unwrap()
        .iter()
        .find(|a| a["artifact"] == "case.json")
        .unwrap();
    assert!(case["bytes"].as_u64().unwrap() > 16_000_000);
    drop(api);
    let api = super::api(&root, true);
    let reopened = decoded(
        api.router(),
        request("GET", &path, Some(TOKEN), Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(ready, reopened);
    decoded(
        api.router(),
        request("GET", &path, Some(FOREIGN), Body::empty()),
        StatusCode::NOT_FOUND,
    )
    .await;
    let mut bytes = 0usize;
    for entry in ready["artifacts"].as_array().unwrap() {
        let artifact_path = format!("{path}/artifacts/{}", entry["artifact"].as_str().unwrap());
        let response = api
            .router()
            .oneshot(request("GET", &artifact_path, Some(TOKEN), Body::empty()))
            .await
            .unwrap();
        assert_eq!(response.status(), StatusCode::OK);
        let data = to_bytes(response.into_body(), 500_000_000).await.unwrap();
        assert_eq!(data.len() as u64, entry["bytes"].as_u64().unwrap());
        assert_eq!(format!("{:x}", Sha256::digest(&data)), entry["sha256"]);
        bytes += data.len();
        decoded(
            api.router(),
            request("GET", &artifact_path, Some(FOREIGN), Body::empty()),
            StatusCode::NOT_FOUND,
        )
        .await;
    }
    std::fs::write(root.join("model-control-private.json"),serde_json::to_vec_pretty(&json!({
        "model":ready,"artifact_download_bytes":bytes,"restart_all_artifact_hashes_verified":true,
        "foreign_owner_not_found":true,"case_exceeds_old_16_mb_limit":true,
        "simulation_or_clinical_validation":false
    })).unwrap()).unwrap();
}
