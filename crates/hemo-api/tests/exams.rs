#[path = "exams/anatomy.rs"]
mod anatomy;
#[path = "exams/cine.rs"]
mod cine;
mod contract;
#[path = "exams/meshing.rs"]
mod meshing;
#[path = "exams/reconstruction.rs"]
mod reconstruction;
#[path = "exams/reconstruction_simulation.rs"]
mod reconstruction_simulation;
#[path = "exams/solid.rs"]
mod solid;
#[path = "exams/workbench.rs"]
mod workbench;
use axum::{
    Router,
    body::{Body, to_bytes},
    http::{Request, StatusCode},
};
use hemo_api::{Api, ApiOptions, auth::StaticTokens};
use hemo_dataset::{FileCheckpoints, FileDataset, FileOutbox};
use hemo_exams::{ExamStore, Options};
use hemo_lifecycle::{MonotonicClock, OwnerId};
use serde_json::{Value, json};
use std::{
    sync::{
        Arc,
        atomic::{AtomicUsize, Ordering},
    },
    time::Duration,
};
use tower::ServiceExt;

const TOKEN: &str = "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa";
const FOREIGN: &str = "bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb";
fn api(directory: &std::path::Path, enabled: bool) -> Api {
    api_with_native(directory, enabled, None)
}
fn api_with_native(
    directory: &std::path::Path,
    enabled: bool,
    native: Option<hemo_exams::solid::NativeRuntime>,
) -> Api {
    api_with_runtimes(directory, enabled, native, None)
}
fn api_with_runtimes(
    directory: &std::path::Path,
    enabled: bool,
    native: Option<hemo_exams::solid::NativeRuntime>,
    meshing: Option<hemo_exams::meshing::MeshingRuntime>,
) -> Api {
    api_with_all_runtimes(directory, enabled, native, meshing, None)
}
fn api_with_all_runtimes(
    directory: &std::path::Path,
    enabled: bool,
    native: Option<hemo_exams::solid::NativeRuntime>,
    meshing: Option<hemo_exams::meshing::MeshingRuntime>,
    reconstruction: Option<hemo_exams::reconstruction::Runtime>,
) -> Api {
    api_with_profile_catalog(
        directory,
        enabled,
        native,
        meshing,
        reconstruction.into_iter().collect(),
    )
}
fn api_with_profile_catalog(
    directory: &std::path::Path,
    enabled: bool,
    native: Option<hemo_exams::solid::NativeRuntime>,
    meshing: Option<hemo_exams::meshing::MeshingRuntime>,
    reconstructions: Vec<hemo_exams::reconstruction::Runtime>,
) -> Api {
    let api = Api::new(
        Arc::new(FileDataset::open(directory.join("dataset")).unwrap()),
        Arc::new(FileOutbox::open(directory.join("outbox")).unwrap()),
        Arc::new(FileCheckpoints::open(directory.join("checkpoints")).unwrap()),
        Arc::new(
            StaticTokens::new(vec![
                (
                    TOKEN.to_owned().into(),
                    OwnerId::from_uuid(uuid::Uuid::from_u128(1)),
                ),
                (
                    FOREIGN.to_owned().into(),
                    OwnerId::from_uuid(uuid::Uuid::from_u128(2)),
                ),
            ])
            .unwrap(),
        ),
        Arc::new(MonotonicClock::default()),
        ApiOptions::default(),
    )
    .unwrap();
    if enabled {
        let store = ExamStore::open(directory.join("exams"), Options::default()).unwrap();
        let store = if let Some(native) = native {
            store.with_native_runtime(native).unwrap()
        } else {
            store
        };
        let store = if let Some(runtime) = meshing {
            store.with_meshing_runtime(runtime).unwrap()
        } else {
            store
        };
        let mut store = store;
        for runtime in reconstructions {
            store = store.with_reconstruction_runtime(runtime).unwrap();
        }
        api.with_exam_store(Arc::new(store)).unwrap()
    } else {
        api
    }
}
fn request(method: &str, path: &str, token: Option<&str>, body: Body) -> Request<Body> {
    let mut r = Request::builder().method(method).uri(path);
    if let Some(token) = token {
        r = r.header("authorization", format!("Bearer {token}"));
    }
    r.body(body).unwrap()
}
fn upload(images: &[Vec<u8>]) -> Request<Body> {
    upload_source(images, json!({"kind":"synthetic"}))
}
fn upload_source(images: &[Vec<u8>], source: Value) -> Request<Body> {
    let mut body = Vec::new();
    let options = source.to_string();
    for (name, bytes) in std::iter::once(("options", options.as_bytes()))
        .chain(images.iter().map(|i| ("dicom", i.as_slice())))
    {
        body.extend_from_slice(format!("--exam-boundary\r\nContent-Disposition: form-data; name=\"{name}\"; filename=\"PATIENT-CANARY.dcm\"\r\n\r\n").as_bytes());
        body.extend_from_slice(bytes);
        body.extend_from_slice(b"\r\n");
    }
    body.extend_from_slice(b"--exam-boundary--\r\n");
    let mut r = request("POST", "/v1/exams", Some(TOKEN), Body::from(body));
    r.headers_mut().insert(
        "content-type",
        "multipart/form-data; boundary=exam-boundary"
            .parse()
            .unwrap(),
    );
    r.headers_mut().insert(
        "x-hemo-exam-policy-ack",
        hemo_exams::POLICY_VERSION.parse().unwrap(),
    );
    r
}
async fn decoded(app: Router, req: Request<Body>, expected: StatusCode) -> Value {
    let method = req.method().to_string();
    let path = req.uri().path().to_owned();
    let response = app.oneshot(req).await.unwrap();
    assert_eq!(response.headers()["cache-control"], "no-store");
    let headers = response.headers().clone();
    let status = response.status();
    let bytes = to_bytes(response.into_body(), 2_000_000).await.unwrap();
    assert_eq!(status, expected, "{}", String::from_utf8_lossy(&bytes));
    let value = serde_json::from_slice(&bytes).unwrap();
    contract::response(&method, &path, status.as_u16(), &headers, &value);
    value
}
async fn journey(api: &Api, images: &[Vec<u8>], dimensions: [usize; 3], source: Value) -> Value {
    let exam = decoded(
        api.router(),
        upload_source(images, source),
        StatusCode::CREATED,
    )
    .await;
    assert_eq!(exam["series"].as_array().unwrap().len(), 1);
    let id = exam["exam_id"].as_str().unwrap();
    let path = format!("/v1/exams/{id}");
    let preview = format!("{path}/preview");
    decoded(
        api.router(),
        request("GET", &path, Some(FOREIGN), Body::empty()),
        StatusCode::NOT_FOUND,
    )
    .await;
    let mut r = request(
        "POST",
        &preview,
        Some(TOKEN),
        Body::from(json!({"series_id":exam["series"][0]["series_id"]}).to_string()),
    );
    r.headers_mut()
        .insert("content-type", "application/json".parse().unwrap());
    decoded(api.router(), r, StatusCode::ACCEPTED).await;
    let result = tokio::time::timeout(Duration::from_secs(120), async {
        loop {
            let value = decoded(
                api.router(),
                request("GET", &path, Some(TOKEN), Body::empty()),
                StatusCode::OK,
            )
            .await;
            match value["status"].as_str().unwrap() {
                "preview_processing" => tokio::time::sleep(Duration::from_millis(10)).await,
                "preview_ready" => break value,
                _ => panic!("preview failed: {value}"),
            }
        }
    })
    .await
    .unwrap();
    assert_eq!(result["volume"]["dimensions"], json!(dimensions));
    assert_eq!(result["simulation_ready"], false);
    assert_eq!(result["anatomical_review_required"], true);
    assert!(!result.to_string().contains("ViewerCanary"));
    assert!(!result.to_string().contains("PATIENT-CANARY"));
    for name in ["preview.html", "volume.nrrd"] {
        let artifact = format!("{path}/artifacts/{name}");
        let foreign = api
            .router()
            .oneshot(request("GET", &artifact, Some(FOREIGN), Body::empty()))
            .await
            .unwrap();
        assert_eq!(foreign.status(), StatusCode::NOT_FOUND);
        let response = api
            .router()
            .oneshot(request("GET", &artifact, Some(TOKEN), Body::empty()))
            .await
            .unwrap();
        assert_eq!(response.status(), StatusCode::OK);
        assert_eq!(
            response.headers()["x-hemo-exam-policy"],
            hemo_exams::POLICY_VERSION
        );
        let bytes = to_bytes(response.into_body(), 500_000_000).await.unwrap();
        let info = result["artifacts"]
            .as_array()
            .unwrap()
            .iter()
            .find(|i| i["artifact"] == name)
            .unwrap();
        use sha2::{Digest, Sha256};
        assert_eq!(bytes.len() as u64, info["bytes"].as_u64().unwrap());
        assert_eq!(format!("{:x}", Sha256::digest(&bytes)), info["sha256"]);
        if name == "volume.nrrd" {
            assert!(bytes.starts_with(b"NRRD0005"));
        } else {
            assert!(bytes.starts_with(b"<!doctype html>"));
        }
    }
    decoded(
        api.router(),
        request("DELETE", &path, Some(FOREIGN), Body::empty()),
        StatusCode::NOT_FOUND,
    )
    .await;
    decoded(
        api.router(),
        request("DELETE", &path, Some(TOKEN), Body::empty()),
        StatusCode::OK,
    )
    .await;
    decoded(
        api.router(),
        request("GET", &path, Some(TOKEN), Body::empty()),
        StatusCode::NOT_FOUND,
    )
    .await;
    result
}
#[tokio::test]
async fn upload_to_owned_volume_artifacts_and_deletion() {
    let directory = tempfile::tempdir().unwrap();
    let api = api(directory.path(), true);
    let response = api
        .router()
        .oneshot(request("GET", "/v1/capabilities", None, Body::empty()))
        .await
        .unwrap();
    let caps: Value =
        serde_json::from_slice(&to_bytes(response.into_body(), 10000).await.unwrap()).unwrap();
    assert_eq!(caps["exams"]["enabled"], true);
    assert_eq!(caps["exams"]["patient_simulation"], false);
    journey(
        &api,
        &hemo_viewer::demo::demo_images(),
        [32, 32, 24],
        json!({"kind":"synthetic"}),
    )
    .await;
    assert_eq!(
        std::fs::read_dir(directory.path().join("exams"))
            .unwrap()
            .count(),
        1
    );
    assert_eq!(
        std::fs::read_dir(directory.path().join("outbox"))
            .unwrap()
            .count(),
        0
    );
}
#[tokio::test]
async fn authentication_policy_and_disabled_store_precede_body_polling() {
    let directory = tempfile::tempdir().unwrap();
    let api = api(directory.path(), false);
    for (token, ack, status) in [
        (None, false, StatusCode::UNAUTHORIZED),
        (Some(TOKEN), false, StatusCode::PRECONDITION_REQUIRED),
        (Some(TOKEN), true, StatusCode::SERVICE_UNAVAILABLE),
    ] {
        let count = Arc::new(AtomicUsize::new(0));
        let poll = count.clone();
        let body = Body::from_stream(futures_util::stream::poll_fn(move |_| {
            poll.fetch_add(1, Ordering::SeqCst);
            std::task::Poll::Ready(Some(Ok::<_, std::io::Error>(
                axum::body::Bytes::from_static(b"unread"),
            )))
        }));
        let mut r = request("POST", "/v1/exams", token, body);
        if ack {
            r.headers_mut().insert(
                "x-hemo-exam-policy-ack",
                hemo_exams::POLICY_VERSION.parse().unwrap(),
            );
        }
        decoded(api.router(), r, status).await;
        assert_eq!(count.load(Ordering::SeqCst), 0);
    }
}
#[tokio::test]
async fn rejected_upload_does_not_retain_a_case() {
    let directory = tempfile::tempdir().unwrap();
    let api = api(directory.path(), true);
    decoded(
        api.router(),
        upload(&[b"not DICOM".to_vec()]),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    decoded(api.router(), upload(&[]), StatusCode::UNPROCESSABLE_ENTITY).await;
    assert_eq!(
        std::fs::read_dir(directory.path().join("exams"))
            .unwrap()
            .count(),
        1
    );
}
#[tokio::test]
#[ignore = "requires the separately retrieved public CoA MRI anatomy file"]
async fn public_coa_mri_upload_to_volume() {
    let path = std::env::var_os("HEART_PUBLIC_MRI_DICOM")
        .expect("set HEART_PUBLIC_MRI_DICOM to CoA_1_bSSFP.dcm");
    let bytes = std::fs::read(path).unwrap();
    use sha2::{Digest, Sha256};
    let source_hash = format!("{:x}", Sha256::digest(&bytes));
    assert_eq!(
        source_hash, "5849c3d9e0b077c027c1d2356a54c020e2c2d03b77b42e19f3b0c37789841ebb",
        "requires the pinned public anatomy object"
    );
    let directory = tempfile::tempdir().unwrap();
    let api = api(directory.path(), true);
    let result = journey(&api, &[bytes], [560, 560, 200],json!({"kind":"public_research","reference":"https://doi.org/10.18742/RDM01-55","license":"CC BY-NC-SA 4.0"})).await;
    println!(
        "{}",
        json!({"source_sha256":source_hash,"dimensions":result["volume"]["dimensions"],"artifacts":result["artifacts"],"simulation_ready":false,"upload_preview_retrieval_foreign_owner_and_deletion_passed":true})
    );
}

#[tokio::test]
#[ignore = "requires the three separately retrieved public CoA MRI case-01 files"]
async fn public_coa_multiframe_objects_are_separate_selectable_groups() {
    let path = std::path::PathBuf::from(
        std::env::var_os("HEART_PUBLIC_MRI_DICOM")
            .expect("set HEART_PUBLIC_MRI_DICOM to CoA_1_bSSFP.dcm"),
    );
    let root = path.parent().unwrap();
    let images: Vec<_> = ["CoA_1_bSSFP.dcm", "CoA_1_Flow1_A.dcm", "CoA_1_Flow1_P.dcm"]
        .iter()
        .map(|name| std::fs::read(root.join(name)).unwrap())
        .collect();
    let directory = tempfile::tempdir().unwrap();
    let api = api(directory.path(), true);
    let exam=decoded(api.router(),upload_source(&images,json!({"kind":"public_research","reference":"https://doi.org/10.18742/RDM01-55","license":"CC BY-NC-SA 4.0"})),StatusCode::CREATED).await;
    assert_eq!(exam["input_files"], 3);
    assert_eq!(exam["series"].as_array().unwrap().len(), 3);
    for series in exam["series"].as_array().unwrap() {
        assert_eq!(series["files"], 1);
        assert_eq!(series["multi_frame_object"], true);
    }
    let ids: std::collections::HashSet<_> = exam["series"]
        .as_array()
        .unwrap()
        .iter()
        .map(|s| s["series_id"].as_str().unwrap())
        .collect();
    assert_eq!(ids.len(), 3);
    decoded(
        api.router(),
        request(
            "DELETE",
            &format!("/v1/exams/{}", exam["exam_id"].as_str().unwrap()),
            Some(TOKEN),
            Body::empty(),
        ),
        StatusCode::OK,
    )
    .await;
    println!(
        "{}",
        json!({"public_case_files":3,"separate_selectable_multiframe_groups":3,"source_deletion_passed":true,"phase_velocity_or_patient_simulation_validated":false})
    );
}
