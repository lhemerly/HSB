use super::*;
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
