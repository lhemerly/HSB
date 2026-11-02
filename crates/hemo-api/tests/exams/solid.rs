use super::*;
use hemo_io::{BufferMeshParser, GeometryUnits, Limits, MeshFormat, MeshParser, ParseOptions};
use sha2::{Digest, Sha256};
use std::{fs, path::PathBuf};

fn model_request(exam: &str, anatomy: &str, mesh: &[u8], setup: &[u8]) -> Request<Body> {
    let options = json!({"anatomy_id":anatomy}).to_string();
    let mut body = Vec::new();
    for (name, bytes) in [
        ("options", options.as_bytes()),
        ("mesh", mesh),
        ("setup", setup),
    ] {
        body.extend_from_slice(format!("--solid-boundary\r\nContent-Disposition: form-data; name=\"{name}\"; filename=\"ignored.vtu\"\r\n\r\n").as_bytes());
        body.extend_from_slice(bytes);
        body.extend_from_slice(b"\r\n");
    }
    body.extend_from_slice(b"--solid-boundary--\r\n");
    let mut r = request(
        "POST",
        &format!("/v1/exams/{exam}/solid-models"),
        Some(TOKEN),
        Body::from(body),
    );
    r.headers_mut().insert(
        "content-type",
        "multipart/form-data; boundary=solid-boundary"
            .parse()
            .unwrap(),
    );
    r.headers_mut().insert(
        "x-hemo-exam-policy-ack",
        hemo_exams::POLICY_VERSION.parse().unwrap(),
    );
    r
}
async fn wait(api: &Api, path: &str, key: &str, working: &[&str]) -> Value {
    tokio::time::timeout(Duration::from_secs(180), async {
        loop {
            let value = decoded(
                api.router(),
                request("GET", path, Some(TOKEN), Body::empty()),
                StatusCode::OK,
            )
            .await;
            if !working.contains(&value[key].as_str().unwrap()) {
                break value;
            }
            tokio::time::sleep(Duration::from_millis(20)).await;
        }
    })
    .await
    .unwrap()
}
async fn get_artifacts(api: &Api, path: &str, value: &Value) -> Vec<(String, String)> {
    let mut hashes = Vec::new();
    for info in value["artifacts"].as_array().unwrap() {
        let name = info["artifact"].as_str().unwrap();
        let url = format!("{path}/{name}");
        let foreign = api
            .router()
            .oneshot(request("GET", &url, Some(FOREIGN), Body::empty()))
            .await
            .unwrap();
        assert_eq!(foreign.status(), StatusCode::NOT_FOUND);
        let result = api
            .router()
            .oneshot(request("GET", &url, Some(TOKEN), Body::empty()))
            .await
            .unwrap();
        assert_eq!(result.status(), StatusCode::OK);
        assert_eq!(result.headers()["cache-control"], "no-store");
        assert_eq!(result.headers()["x-content-type-options"], "nosniff");
        let bytes = to_bytes(result.into_body(), 500_000_000).await.unwrap();
        let hash = format!("{:x}", Sha256::digest(&bytes));
        assert_eq!(hash, info["sha256"]);
        assert_eq!(bytes.len() as u64, info["bytes"].as_u64().unwrap());
        hashes.push((name.into(), hash));
    }
    hashes
}
fn one_voxel_mask() -> Vec<u8> {
    let mut mask=b"NRRD0005\ntype: uchar\ndimension: 3\nspace: left-posterior-superior\nsizes: 32 32 24\nspace directions: (1,0,0) (0,1,0) (0,0,1)\nspace units: \"mm\" \"mm\" \"mm\"\nencoding: raw\nspace origin: (0,0,0)\n\n".to_vec();
    let mut values = vec![0u8; 32 * 32 * 24];
    values[15 + 32 * (15 + 32 * 12)] = 1;
    mask.extend(values);
    mask
}
// Independent fixture meshing: fan each facet of the convex one-voxel surface
// to its interior centroid. This fixture mesher is not a product capability.
pub(super) fn fan_mesh(surface: &[u8]) -> (Vec<u8>, Vec<u8>) {
    let m = BufferMeshParser
        .parse(
            MeshFormat::Vtp,
            surface,
            ParseOptions {
                units: GeometryUnits::Metres,
                limits: Limits::default(),
            },
        )
        .unwrap();
    let mut p: Vec<[f64; 3]> = m.vertices().iter().map(|v| [v.x, v.y, v.z]).collect();
    let n = p.len();
    let center = std::array::from_fn(|a| p.iter().map(|v| v[a]).sum::<f64>() / n as f64);
    p.push(center);
    let mut xml = format!(
        "<VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\"><UnstructuredGrid><Piece NumberOfPoints=\"{}\" NumberOfCells=\"{}\"><Points><DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">",
        p.len(),
        m.triangles().len()
    );
    for v in &p {
        xml.push_str(&format!("{} {} {} ", v[0], v[1], v[2]));
    }
    xml.push_str("</DataArray></Points><Cells><DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">");
    for f in m.triangles() {
        xml.push_str(&format!("{} {} {} {n} ", f[0], f[1], f[2]));
    }
    xml.push_str("</DataArray><DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">");
    for i in 1..=m.triangles().len() {
        xml.push_str(&format!("{} ", i * 4));
    }
    xml.push_str("</DataArray><DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">");
    for _ in m.triangles() {
        xml.push_str("10 ");
    }
    xml.push_str("</DataArray></Cells></Piece></UnstructuredGrid></VTKFile>");
    let setup = json!({"schema":"heart-anatomy-solid-setup-v1","coordinate_units":"m","young_modulus_pa":100000,"poisson_ratio":0.3,"acknowledge_research_only":true,"assumptions":["Synthetic one-voxel convex geometry; arbitrary material, support and load; fixture-only meshing."],"boundaries":[{"selection":{"type":"faces","faces":[m.triangles()[0]]},"condition":{"type":"zero_displacement","directions":[true,true,true]}},{"selection":{"type":"remaining"},"condition":{"type":"normal_traction","outward_pa":1}}]});
    (xml.into_bytes(), serde_json::to_vec(&setup).unwrap())
}
#[tokio::test]
async fn solid_upload_requires_policy_before_polling_and_native_runtime_is_explicit() {
    let d = tempfile::tempdir().unwrap();
    let api = api(d.path(), true);
    let exam = decoded(
        api.router(),
        upload(&hemo_viewer::demo::demo_images()),
        StatusCode::CREATED,
    )
    .await;
    let id = exam["exam_id"].as_str().unwrap();
    let mut r = model_request(id, &uuid::Uuid::new_v4().to_string(), b"x", b"{}");
    r.headers_mut().remove("x-hemo-exam-policy-ack");
    let count = Arc::new(AtomicUsize::new(0));
    let poll = count.clone();
    *r.body_mut() = Body::from_stream(futures_util::stream::poll_fn(move |_| {
        poll.fetch_add(1, Ordering::SeqCst);
        std::task::Poll::Ready(Some(Ok::<_, std::io::Error>(
            axum::body::Bytes::from_static(b"unread"),
        )))
    }));
    decoded(api.router(), r, StatusCode::PRECONDITION_REQUIRED).await;
    assert_eq!(count.load(Ordering::SeqCst), 0);
    decoded(
        api.router(),
        model_request(id, &uuid::Uuid::new_v4().to_string(), b"x", b"{}"),
        StatusCode::SERVICE_UNAVAILABLE,
    )
    .await;
    let response = api
        .router()
        .oneshot(request("GET", "/v1/capabilities", None, Body::empty()))
        .await
        .unwrap();
    let body: Value =
        serde_json::from_slice(&to_bytes(response.into_body(), 1_000_000).await.unwrap()).unwrap();
    assert_eq!(body["exams"]["native_static_solid_jobs"], false);
}
#[tokio::test]
#[ignore = "requires trusted source-built native solver/runtime via HEART_EXAM_NATIVE_CONFIG"]
async fn native_synthetic_exam_model_and_run_api_path() {
    let native = hemo_exams::solid::NativeRuntime::load(
        std::env::var_os("HEART_EXAM_NATIVE_CONFIG").expect("set HEART_EXAM_NATIVE_CONFIG"),
    )
    .unwrap();
    let temporary = tempfile::tempdir().unwrap();
    let root = std::env::var_os("HEART_EXAM_API_OUTPUT")
        .map(PathBuf::from)
        .unwrap_or_else(|| temporary.path().to_path_buf());
    fs::create_dir_all(&root).unwrap();
    let api = api_with_native(&root, true, Some(native));
    let images = hemo_viewer::demo::demo_images();
    let exam = decoded(api.router(), upload(&images), StatusCode::CREATED).await;
    let id = exam["exam_id"].as_str().unwrap();
    let series = exam["series"][0]["series_id"].as_str().unwrap();
    decoded(
        api.router(),
        super::anatomy::anatomy_request(id, series, &one_voxel_mask()),
        StatusCode::ACCEPTED,
    )
    .await;
    let exam = super::anatomy::wait(&api, id).await;
    assert_eq!(exam["anatomy"]["status"], "ready");
    let anatomy = exam["anatomy"]["anatomy_id"].as_str().unwrap();
    let path = format!("/v1/exams/{id}/anatomy/{anatomy}/artifacts/surface.vtp");
    let response = api
        .router()
        .oneshot(request("GET", &path, Some(TOKEN), Body::empty()))
        .await
        .unwrap();
    let surface = to_bytes(response.into_body(), 10_000_000).await.unwrap();
    let (mesh, setup) = fan_mesh(&surface);
    decoded(
        api.router(),
        model_request(id, anatomy, &mesh, &setup),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    decoded(api.router(),super::anatomy::json_request("PUT",&format!("/v1/exams/{id}/anatomy/{anatomy}/review"),json!({"geometry_checked":true,"anatomical_label_checked":true,"limitations_acknowledged":true}),TOKEN),StatusCode::OK).await;
    let model = decoded(
        api.router(),
        model_request(id, anatomy, &mesh, &setup),
        StatusCode::ACCEPTED,
    )
    .await;
    let model_id = model["model_id"].as_str().unwrap();
    let path = format!("/v1/exams/{id}/solid-models/{model_id}");
    let model = wait(&api, &path, "status", &["preparing", "cancel_requested"]).await;
    assert_eq!(model["status"], "ready", "{model}");
    assert_eq!(model["clinical_validation"], false);
    let model_hashes = get_artifacts(&api, &format!("{path}/artifacts"), &model).await;
    let invalid = decoded(
        api.router(),
        model_request(id, anatomy, b"not a volume", &setup),
        StatusCode::ACCEPTED,
    )
    .await;
    let invalid_path = format!(
        "/v1/exams/{id}/solid-models/{}",
        invalid["model_id"].as_str().unwrap()
    );
    let failed = wait(
        &api,
        &invalid_path,
        "status",
        &["preparing", "cancel_requested"],
    )
    .await;
    assert_eq!(failed["status"], "failed");
    assert_eq!(failed["failure"], "invalid_model");
    assert!(
        !failed["artifacts"]
            .as_array()
            .unwrap()
            .iter()
            .any(|a| a["artifact"] == "case.json")
    );
    get_artifacts(&api, &format!("{invalid_path}/artifacts"), &failed).await;
    decoded(
        api.router(),
        request("DELETE", &invalid_path, Some(FOREIGN), Body::empty()),
        StatusCode::NOT_FOUND,
    )
    .await;
    decoded(
        api.router(),
        request("DELETE", &invalid_path, Some(TOKEN), Body::empty()),
        StatusCode::OK,
    )
    .await;
    let settings = json!({"linear_backend":"fsils","resource_profile":"standard","acknowledge_research_only":true});
    let run = decoded(
        api.router(),
        super::anatomy::json_request("POST", &format!("{path}/runs"), settings, TOKEN),
        StatusCode::ACCEPTED,
    )
    .await;
    let run_id = run["run_id"].as_str().unwrap();
    let run_path = format!("{path}/runs/{run_id}");
    let run = wait(&api, &run_path, "status", &["running", "cancel_requested"]).await;
    assert_eq!(run["status"], "completed_unvalidated", "{run}");
    assert_eq!(run["physical_validation"], "not_evaluated");
    assert_eq!(run["clinical_validation"], false);
    assert_eq!(run["gpu_numerical_execution_verified"], false);
    let run_hashes = get_artifacts(&api, &format!("{run_path}/artifacts"), &run).await;
    assert!(
        run_hashes
            .iter()
            .any(|(name, _)| name == "native/1-procs/result_002.vtu")
    );
    // An anatomy replacement cannot rewrite the model's retained source/review.
    decoded(
        api.router(),
        super::anatomy::anatomy_request(id, series, &one_voxel_mask()),
        StatusCode::ACCEPTED,
    )
    .await;
    let new = super::anatomy::wait(&api, id).await;
    assert_ne!(new["anatomy"]["anatomy_id"], anatomy);
    assert_eq!(
        get_artifacts(&api, &format!("{path}/artifacts"), &model).await,
        model_hashes
    );
    let response = api
        .router()
        .oneshot(request("GET", "/v1/capabilities", None, Body::empty()))
        .await
        .unwrap();
    let capabilities: Value =
        serde_json::from_slice(&to_bytes(response.into_body(), 1_000_000).await.unwrap()).unwrap();
    assert_eq!(capabilities["exams"]["native_static_solid_jobs"], true);
    api.shutdown().await.unwrap();
    drop(api);
    let restored = api_with_native(&root, true, None);
    let recovered = decoded(
        restored.router(),
        request("GET", &run_path, Some(TOKEN), Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(recovered["status"], "completed_unvalidated");
    assert_eq!(
        get_artifacts(&restored, &format!("{run_path}/artifacts"), &recovered).await,
        run_hashes
    );
    let evidence = json!({"schema":"heart-native-exam-api-integration-v1","scope":"synthetic one-voxel anatomy, fixture-only centroid-fan meshing, actual native static-solid solver, actual Axum router/store; no patient prediction or browser appearance validation","model":model,"run":run,"model_artifact_hashes":model_hashes,"run_artifact_hashes":run_hashes,"anatomy_replacement_preserves_model_snapshot":true});
    fs::write(
        root.join("native-exam-api-evidence.json"),
        serde_json::to_vec_pretty(&evidence).unwrap(),
    )
    .unwrap();
}

#[tokio::test]
#[ignore = "requires trusted native runtime and the pinned public MRI, mask, tetrahedral mesh and setup"]
async fn native_public_mri_model_api_retains_failed_and_cancelled_trials() {
    let env_path =
        |key| PathBuf::from(std::env::var_os(key).unwrap_or_else(|| panic!("set {key}")));
    let native =
        hemo_exams::solid::NativeRuntime::load(env_path("HEART_EXAM_NATIVE_CONFIG")).unwrap();
    let root = env_path("HEART_EXAM_API_OUTPUT");
    fs::create_dir_all(&root).unwrap();
    let api = api_with_native(&root, true, Some(native));
    let mut files: Vec<_> = fs::read_dir(env_path("HEART_PRECLINICAL_MRI_PHASE"))
        .unwrap()
        .map(|p| p.unwrap().path())
        .filter(|p| p.extension().is_some_and(|v| v == "dcm"))
        .collect();
    files.sort();
    assert_eq!(files.len(), 20);
    let images: Vec<_> = files.iter().map(|p| fs::read(p).unwrap()).collect();
    let mut hashes: Vec<_> = images.iter().map(Sha256::digest).collect();
    hashes.sort_unstable();
    let mut hash = Sha256::new();
    hash.update(b"heart-dicom-content-set-v1\0");
    hash.update((hashes.len() as u64).to_le_bytes());
    for h in hashes {
        hash.update(h);
    }
    assert_eq!(
        format!("{:x}", hash.finalize()),
        "7a41fc8f0ee65a2373e77d916125c5540a5f29894701f95d8a2cd7200950c435"
    );
    let mask = fs::read(env_path("HEART_PRECLINICAL_LABELMAP")).unwrap();
    assert_eq!(
        format!("{:x}", Sha256::digest(&mask)),
        "ba0bd926afffdf545e7ce8f588e442ff7b10826ea82b3587d331ac08e629929e"
    );
    let mesh = fs::read(env_path("HEART_PRECLINICAL_MESH")).unwrap();
    assert_eq!(
        format!("{:x}", Sha256::digest(&mesh)),
        "27be0a459b76bb9dceb94ab6f0f04c698de07e67bc99ed3631894b10152896e2"
    );
    let setup = fs::read(env_path("HEART_PRECLINICAL_SOLID_SETUP")).unwrap();
    assert_eq!(
        format!("{:x}", Sha256::digest(&setup)),
        "0f043493b9f250704c700248778c7ad7eed837cb2fd7c9782148ac9f212eca71"
    );
    let source = json!({"kind":"public_research","reference":"https://github.com/WrightGroupSRI/ep-dataset/tree/bc049db937a64261eb649b05369f9bcc8484a6ba; preclinical contour mask numerical test; 37 inner pixels outside outer; first/last planes discarded; no independent anatomy or pixel convention review"});
    let exam = decoded(
        api.router(),
        upload_source(&images, source.clone()),
        StatusCode::CREATED,
    )
    .await;
    let id = exam["exam_id"].as_str().unwrap();
    let series = exam["series"][0]["series_id"].as_str().unwrap();
    decoded(
        api.router(),
        super::anatomy::anatomy_request_source(id, series, &mask, 1, source),
        StatusCode::ACCEPTED,
    )
    .await;
    let exam = super::anatomy::wait(&api, id).await;
    let anatomy = exam["anatomy"]["anatomy_id"].as_str().unwrap();
    assert_eq!(exam["anatomy"]["status"], "ready");
    // This is a caller attestation for an explicitly flawed numerical fixture,
    // not independent expert anatomical acceptance.
    decoded(api.router(),super::anatomy::json_request("PUT",&format!("/v1/exams/{id}/anatomy/{anatomy}/review"),json!({"geometry_checked":true,"anatomical_label_checked":true,"limitations_acknowledged":true}),TOKEN),StatusCode::OK).await;
    let model = decoded(
        api.router(),
        model_request(id, anatomy, &mesh, &setup),
        StatusCode::ACCEPTED,
    )
    .await;
    let model_id = model["model_id"].as_str().unwrap();
    let path = format!("/v1/exams/{id}/solid-models/{model_id}");
    let model = wait(&api, &path, "status", &["preparing", "cancel_requested"]).await;
    assert_eq!(model["status"], "ready", "{model}");
    get_artifacts(&api, &format!("{path}/artifacts"), &model).await;
    let settings = json!({"linear_backend":"fsils","resource_profile":"standard","acknowledge_research_only":true});
    let run = decoded(
        api.router(),
        super::anatomy::json_request("POST", &format!("{path}/runs"), settings.clone(), TOKEN),
        StatusCode::ACCEPTED,
    )
    .await;
    let run_path = format!("{path}/runs/{}", run["run_id"].as_str().unwrap());
    let failed = wait(&api, &run_path, "status", &["running", "cancel_requested"]).await;
    assert_eq!(failed["status"], "failed", "{failed}");
    assert_eq!(failed["failure"], "solver_failed");
    assert_eq!(failed["physical_validation"], "not_evaluated");
    get_artifacts(&api, &format!("{run_path}/artifacts"), &failed).await;
    assert!(
        !failed["artifacts"]
            .as_array()
            .unwrap()
            .iter()
            .any(|a| a["artifact"] == "index.html"
                || a["artifact"] == "displacement.json"
                || a["artifact"].as_str().unwrap().ends_with("result_002.vtu"))
    );
    let second = decoded(
        api.router(),
        super::anatomy::json_request("POST", &format!("{path}/runs"), settings, TOKEN),
        StatusCode::ACCEPTED,
    )
    .await;
    let second_id = second["run_id"].as_str().unwrap();
    let second_path = format!("{path}/runs/{second_id}");
    let output = root
        .join("exams")
        .join(id)
        .join(format!("solid-{model_id}"))
        .join(format!("run-{second_id}"))
        .join("output");
    tokio::time::timeout(Duration::from_secs(30), async {
        loop {
            if output
                .join("solver.log")
                .metadata()
                .is_ok_and(|m| m.len() > 0)
            {
                break;
            }
            tokio::time::sleep(Duration::from_millis(20)).await;
        }
    })
    .await
    .unwrap();
    decoded(
        api.router(),
        request("DELETE", &second_path, Some(FOREIGN), Body::empty()),
        StatusCode::NOT_FOUND,
    )
    .await;
    decoded(
        api.router(),
        request("DELETE", &second_path, Some(TOKEN), Body::empty()),
        StatusCode::OK,
    )
    .await;
    let cancelled = wait(
        &api,
        &second_path,
        "status",
        &["running", "cancel_requested"],
    )
    .await;
    assert_eq!(cancelled["status"], "cancelled");
    get_artifacts(&api, &format!("{second_path}/artifacts"), &cancelled).await;
    let receipt: Value =
        serde_json::from_slice(&fs::read(output.join("execution.json")).unwrap()).unwrap();
    assert_eq!(receipt["status"], "cancelled");
    let retained = decoded(
        api.router(),
        request("GET", &run_path, Some(TOKEN), Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(retained, failed);
    let evidence = json!({"schema":"heart-public-mri-native-api-integration-v1","scope":"actual private API upload, contour-derived anatomy, explicit caller attestation, exact volume preparation and native failure/cancellation; no accepted image-derived mechanics or clinical validation","model":model,"failed_run":failed,"cancelled_run":cancelled,"first_failed_trial_preserved":true,"native_cancelled_receipt":true,"clinical_validation":false});
    fs::write(
        root.join("public-mri-native-api-evidence.json"),
        serde_json::to_vec_pretty(&evidence).unwrap(),
    )
    .unwrap();
    api.shutdown().await.unwrap();
}
