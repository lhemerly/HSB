#![cfg(target_os = "linux")]
use super::*;
use sha2::{Digest, Sha256};
#[path = "../../../hemo-exams/tests/common/reconstruction.rs"]
mod fixture;
fn post(path: &str, body: Value) -> Request<Body> {
    let mut r = request("POST", path, Some(TOKEN), Body::from(body.to_string()));
    r.headers_mut()
        .insert("content-type", "application/json".parse().unwrap());
    r.headers_mut().insert(
        "x-hemo-exam-policy-ack",
        hemo_exams::POLICY_VERSION.parse().unwrap(),
    );
    r
}
fn correction(path: &str, parent_hash: &str, labels: &[u8]) -> Request<Body> {
    let options=json!({"parent_labels_sha256":parent_hash,"source":{"kind":"synthetic","reference":"Deliberate test edit; no anatomical accuracy claim.","license":null}}).to_string();
    let mut body = Vec::new();
    for (name, bytes) in [("options", options.as_bytes()), ("labelmap", labels)] {
        body.extend_from_slice(
            format!(
                "--correction-boundary\r\nContent-Disposition: form-data; name=\"{name}\"\r\n\r\n"
            )
            .as_bytes(),
        );
        body.extend_from_slice(bytes);
        body.extend_from_slice(b"\r\n");
    }
    body.extend_from_slice(b"--correction-boundary--\r\n");
    let mut r = request("POST", path, Some(TOKEN), Body::from(body));
    r.headers_mut().insert(
        "content-type",
        "multipart/form-data; boundary=correction-boundary"
            .parse()
            .unwrap(),
    );
    r.headers_mut().insert(
        "x-hemo-exam-policy-ack",
        hemo_exams::POLICY_VERSION.parse().unwrap(),
    );
    r
}
async fn ready(api: &Api, path: &str, seconds: u64) -> Value {
    tokio::time::timeout(Duration::from_secs(seconds), async {
        loop {
            let v = decoded(
                api.router(),
                request("GET", path, Some(TOKEN), Body::empty()),
                StatusCode::OK,
            )
            .await;
            match v["status"].as_str().unwrap() {
                "processing" | "cancel_requested" => {
                    tokio::time::sleep(Duration::from_millis(100)).await
                }
                "ready" => break v,
                _ => panic!("reconstruction failed: {v}"),
            }
        }
    })
    .await
    .unwrap()
}
async fn artifact(api: &Api, path: &str) -> Vec<u8> {
    let r = api
        .router()
        .oneshot(request("GET", path, Some(TOKEN), Body::empty()))
        .await
        .unwrap();
    assert_eq!(r.status(), StatusCode::OK);
    assert_eq!(r.headers()["cache-control"], "no-store");
    to_bytes(r.into_body(), 500_000_000).await.unwrap().to_vec()
}
fn changed_labels(bytes: &[u8]) -> Vec<u8> {
    let map = hemo_viewer::labelmap::parse(bytes, 0.001, hemo_io::Limits::default()).unwrap();
    let count = map.dims.iter().product::<usize>();
    let mut values = (0..count)
        .map(|i| u8::try_from(map.value(i)).unwrap())
        .collect::<Vec<_>>();
    let at = values.iter().position(|&v| v == 46).unwrap();
    values[at] = 44;
    let vector = |v: [f64; 3]| {
        format!(
            "({:.17e},{:.17e},{:.17e})",
            v[0] * 1000.,
            v[1] * 1000.,
            v[2] * 1000.
        )
    };
    let d = map.dims;
    let mut out=format!("NRRD0005\ntype: uchar\ndimension: 3\nspace: left-posterior-superior\nsizes: {} {} {}\nspace directions: {} {} {}\nspace units: \"mm\" \"mm\" \"mm\"\nencoding: raw\nspace origin: {}\n\n",d[0],d[1],d[2],vector(map.axes_m[0]),vector(map.axes_m[1]),vector(map.axes_m[2]),vector(map.origin_m)).into_bytes();
    out.extend(values);
    out
}

#[tokio::test]
async fn complete_prediction_and_correction_api_has_owned_geometry_and_durable_lineage() {
    let dir = tempfile::tempdir().unwrap();
    let runtime = fixture::runtime(&dir.path().join("runtime"), "good");
    let api = api_with_all_runtimes(dir.path(), true, None, None, Some(runtime));
    let exam = decoded(
        api.router(),
        upload(&hemo_viewer::demo::demo_images()),
        StatusCode::CREATED,
    )
    .await;
    let id = exam["exam_id"].as_str().unwrap();
    let base = format!("/v1/exams/{id}/reconstructions");
    let created = decoded(
        api.router(),
        post(&base, json!({"series_id":exam["series"][0]["series_id"]})),
        StatusCode::ACCEPTED,
    )
    .await;
    let path = format!("{base}/{}", created["reconstruction_id"].as_str().unwrap());
    let initial = ready(&api, &path, 20).await;
    assert_eq!(initial["parts"].as_array().unwrap().len(), 5);
    assert!(
        initial["parts"]
            .as_array()
            .unwrap()
            .iter()
            .all(|p| p["status"] == "ready")
    );
    assert_eq!(initial["clinical_validation"], false);
    decoded(
        api.router(),
        request("GET", &path, Some(FOREIGN), Body::empty()),
        StatusCode::NOT_FOUND,
    )
    .await;
    let labels = artifact(&api, &format!("{path}/artifacts/labels.nrrd")).await;
    assert_eq!(
        format!("{:x}", Sha256::digest(&labels)),
        initial["labels_sha256"].as_str().unwrap()
    );
    for p in initial["parts"].as_array().unwrap() {
        let mesh = artifact(
            &api,
            &format!("{path}/artifacts/label-{}-surface.vtp", p["label"]),
        )
        .await;
        assert!(String::from_utf8_lossy(&mesh).contains("PolyData"));
    }
    let edited = changed_labels(&labels);
    decoded(
        api.router(),
        correction(&format!("{path}/corrections"), &"0".repeat(64), &edited),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    let corrected = decoded(
        api.router(),
        correction(
            &format!("{path}/corrections"),
            initial["labels_sha256"].as_str().unwrap(),
            &edited,
        ),
        StatusCode::ACCEPTED,
    )
    .await;
    let cpath = format!(
        "{base}/{}",
        corrected["reconstruction_id"].as_str().unwrap()
    );
    let c = ready(&api, &cpath, 20).await;
    assert_eq!(c["prediction_id"], created["reconstruction_id"]);
    assert_eq!(c["parent_reconstruction_id"], created["reconstruction_id"]);
    assert_eq!(c["parts"][2]["selected_voxels"], 63);
    assert_eq!(
        labels,
        artifact(&api, &format!("{path}/artifacts/labels.nrrd")).await
    );
    decoded(
        api.router(),
        request("DELETE", &path, Some(TOKEN), Body::empty()),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    decoded(
        api.router(),
        post(&format!("{cpath}/anatomy"), json!({"label":46})),
        StatusCode::ACCEPTED,
    )
    .await;
    let anatomy = tokio::time::timeout(Duration::from_secs(20), async {
        loop {
            let v = decoded(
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
            if v["anatomy"]["status"] == "ready" {
                break v["anatomy"].clone();
            }
            assert_ne!(v["anatomy"]["status"], "failed");
            tokio::time::sleep(Duration::from_millis(20)).await;
        }
    })
    .await
    .unwrap();
    assert_eq!(anatomy["review"], "pending");
    assert_eq!(
        anatomy["reconstruction_origin"]["reconstruction_id"],
        c["reconstruction_id"]
    );
    drop(api);
    let api = api_with_all_runtimes(dir.path(), true, None, None, None);
    let recovered = decoded(
        api.router(),
        request("GET", &cpath, Some(TOKEN), Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(recovered["status"], "ready");
    assert_eq!(
        labels,
        artifact(&api, &format!("{path}/artifacts/labels.nrrd")).await
    );
    decoded(
        api.router(),
        request("DELETE", &cpath, Some(TOKEN), Body::empty()),
        StatusCode::OK,
    )
    .await;
    decoded(
        api.router(),
        request("DELETE", &path, Some(TOKEN), Body::empty()),
        StatusCode::OK,
    )
    .await;
}

#[tokio::test]
async fn reconstruction_auth_policy_ownership_and_runtime_checks_precede_body_polling() {
    let dir = tempfile::tempdir().unwrap();
    let api = api(dir.path(), true);
    let e = decoded(
        api.router(),
        upload(&hemo_viewer::demo::demo_images()),
        StatusCode::CREATED,
    )
    .await;
    let base = format!(
        "/v1/exams/{}/reconstructions",
        e["exam_id"].as_str().unwrap()
    );
    for (token, ack, status) in [
        (None, false, StatusCode::UNAUTHORIZED),
        (Some(TOKEN), false, StatusCode::PRECONDITION_REQUIRED),
        (Some(FOREIGN), true, StatusCode::NOT_FOUND),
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
        let mut r = request("POST", &base, token, body);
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
#[ignore = "requires the separately installed pretrained model and public CT control"]
async fn public_ct_pretrained_prediction_correction_and_anatomy_api() {
    let runtime = hemo_exams::reconstruction::Runtime::load(
        std::env::var_os("HEART_RECONSTRUCTION_RUNTIME_CONFIG")
            .expect("set HEART_RECONSTRUCTION_RUNTIME_CONFIG"),
    )
    .unwrap();
    let input = std::path::PathBuf::from(
        std::env::var_os("HEART_RECONSTRUCTION_CT_DICOM")
            .expect("set HEART_RECONSTRUCTION_CT_DICOM"),
    );
    let root = std::path::PathBuf::from(
        std::env::var_os("HEART_RECONSTRUCTION_API_OUTPUT")
            .expect("set new HEART_RECONSTRUCTION_API_OUTPUT"),
    );
    std::fs::create_dir(&root).unwrap();
    let images = std::fs::read_dir(input)
        .unwrap()
        .map(|p| p.unwrap().path())
        .filter(|p| p.extension().is_some_and(|v| v == "dcm"))
        .map(|p| std::fs::read(p).unwrap())
        .collect::<Vec<_>>();
    assert_eq!(images.len(), 321);
    let api = api_with_all_runtimes(&root, true, None, None, Some(runtime));
    let exam=decoded(api.router(),upload_source(&images,json!({"kind":"public_research","reference":"Slicer CTACardio NRRD converted to explicit derived research DICOM for interchange testing; not original acquisition DICOM.","license":null})),StatusCode::CREATED).await;
    let id = exam["exam_id"].as_str().unwrap();
    let base = format!("/v1/exams/{id}/reconstructions");
    let started = decoded(
        api.router(),
        post(&base, json!({"series_id":exam["series"][0]["series_id"]})),
        StatusCode::ACCEPTED,
    )
    .await;
    let path = format!("{base}/{}", started["reconstruction_id"].as_str().unwrap());
    let start = std::time::Instant::now();
    let r = ready(&api, &path, 900).await;
    assert!(
        r["parts"]
            .as_array()
            .unwrap()
            .iter()
            .all(|p| p["status"] == "ready")
    );
    let labels = artifact(&api, &format!("{path}/artifacts/labels.nrrd")).await;
    assert_eq!(
        format!("{:x}", Sha256::digest(&labels)),
        "2032ec815aaa9d481e09a7645011803416768e6e20ac2a79d0ed3a041656c76b"
    );
    let edited = changed_labels(&labels);
    let c = decoded(
        api.router(),
        correction(
            &format!("{path}/corrections"),
            r["labels_sha256"].as_str().unwrap(),
            &edited,
        ),
        StatusCode::ACCEPTED,
    )
    .await;
    let cpath = format!("{base}/{}", c["reconstruction_id"].as_str().unwrap());
    let c = ready(&api, &cpath, 180).await;
    assert_eq!(c["parts"][2]["selected_voxels"], 85385);
    assert_eq!(
        labels,
        artifact(&api, &format!("{path}/artifacts/labels.nrrd")).await
    );
    decoded(
        api.router(),
        post(&format!("{cpath}/anatomy"), json!({"label":46})),
        StatusCode::ACCEPTED,
    )
    .await;
    let final_exam = tokio::time::timeout(Duration::from_secs(180), async {
        loop {
            let e = decoded(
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
            if e["anatomy"]["status"] == "ready" {
                break e;
            }
            assert_ne!(e["anatomy"]["status"], "failed");
            tokio::time::sleep(Duration::from_millis(100)).await;
        }
    })
    .await
    .unwrap();
    assert_eq!(final_exam["anatomy"]["review"], "pending");
    assert_eq!(final_exam["simulation_ready"], false);
    let receipt = json!({"schema":"heart-public-ct-reconstruction-api-control-v1","source_slices":images.len(),"source_was_derived_dicom":true,"prediction":r,"correction":c,"selected_anatomy":final_exam["anatomy"],"elapsed_s":start.elapsed().as_secs_f64(),"original_prediction_unchanged":true,"surface_downloads_verified":false,"http_router_library_observed":true,"network_listener_observed":false,"browser_observed":false,"medical_accuracy_verified":false});
    std::fs::write(
        root.join("control-private.json"),
        serde_json::to_vec_pretty(&receipt).unwrap(),
    )
    .unwrap();
}

#[tokio::test]
#[ignore = "requires a completed retained public CT reconstruction API control"]
async fn public_ct_reconstruction_restart_and_all_artifact_downloads() {
    let root = std::path::PathBuf::from(
        std::env::var_os("HEART_RECONSTRUCTION_API_OUTPUT")
            .expect("set retained HEART_RECONSTRUCTION_API_OUTPUT"),
    );
    let api = api_with_all_runtimes(&root, true, None, None, None);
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
    let mut downloads = 0;
    let mut bytes = 0usize;
    for r in exam["reconstructions"].as_array().unwrap() {
        assert_eq!(r["status"], "ready");
        let path = format!(
            "/v1/exams/{id}/reconstructions/{}",
            r["reconstruction_id"].as_str().unwrap()
        );
        for entry in r["artifacts"].as_array().unwrap() {
            let data = artifact(
                &api,
                &format!("{path}/artifacts/{}", entry["artifact"].as_str().unwrap()),
            )
            .await;
            assert_eq!(
                format!("{:x}", Sha256::digest(&data)),
                entry["sha256"].as_str().unwrap()
            );
            assert_eq!(data.len() as u64, entry["bytes"].as_u64().unwrap());
            downloads += 1;
            bytes += data.len();
        }
        decoded(
            api.router(),
            request(
                "GET",
                &format!("{path}/artifacts/labels.nrrd"),
                Some(FOREIGN),
                Body::empty(),
            ),
            StatusCode::NOT_FOUND,
        )
        .await;
    }
    let a = &exam["anatomy"];
    assert_eq!(a["status"], "ready");
    assert_eq!(a["review"], "pending");
    let path = format!(
        "/v1/exams/{id}/anatomy/{}",
        a["anatomy_id"].as_str().unwrap()
    );
    for entry in a["artifacts"].as_array().unwrap() {
        let data = artifact(
            &api,
            &format!("{path}/artifacts/{}", entry["artifact"].as_str().unwrap()),
        )
        .await;
        assert_eq!(
            format!("{:x}", Sha256::digest(&data)),
            entry["sha256"].as_str().unwrap()
        );
        downloads += 1;
        bytes += data.len();
    }
    std::fs::write(root.join("artifact-verification.json"),serde_json::to_vec_pretty(&json!({"schema":"heart-reconstruction-api-artifact-verification-v1","restart_observed":true,"revisions":exam["reconstructions"].as_array().unwrap().len(),"artifacts_verified":downloads,"artifact_bytes_verified":bytes,"foreign_artifact_access_rejected":true,"anatomy_review":"pending","http_router_library_observed":true,"network_listener_observed":false})).unwrap()).unwrap();
}

#[tokio::test]
async fn mr_reconstruction_reports_coverage_and_requires_acquisition_attestation() {
    use hemo_exams::reconstruction::Profile;
    let root = tempfile::tempdir().unwrap();
    let runtime = fixture::runtime_profile(
        &root.path().join("runtime"),
        "good",
        Profile::MrCineVentricles,
    );
    let api = api_with_all_runtimes(root.path(), true, None, None, Some(runtime));
    let response = api
        .router()
        .oneshot(request("GET", "/v1/capabilities", None, Body::empty()))
        .await
        .unwrap();
    assert_eq!(response.status(), StatusCode::OK);
    let caps: Value =
        serde_json::from_slice(&to_bytes(response.into_body(), 1_000_000).await.unwrap()).unwrap();
    let spec = decoded(
        api.router(),
        request("GET", "/v1/openapi.json", None, Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(
        spec["paths"]["/v1/capabilities"]["get"]["responses"]["200"]["content"]["application/json"]
            ["schema"]["const"],
        caps
    );
    assert_eq!(caps["exams"]["automatic_ct_reconstruction"], false);
    assert_eq!(caps["exams"]["automatic_mr_cine_reconstruction"], true);
    let exam = decoded(
        api.router(),
        upload(&fixture::mr_images()),
        StatusCode::CREATED,
    )
    .await;
    let id = exam["exam_id"].as_str().unwrap();
    let base = format!("/v1/exams/{id}/reconstructions");
    let series = &exam["series"][0]["series_id"];
    decoded(
        api.router(),
        post(&base, json!({"series_id":series})),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    let started = decoded(
        api.router(),
        post(&base, json!({"series_id":series,"mr_short_axis_cine":true})),
        StatusCode::ACCEPTED,
    )
    .await;
    let path = format!("{base}/{}", started["reconstruction_id"].as_str().unwrap());
    let r = ready(&api, &path, 30).await;
    assert_eq!(r["runtime"]["profile"], "mr_cine_ventricles");
    assert_eq!(
        r["parts"][0]["proposed_structure"],
        "left_ventricle_myocardium"
    );
    assert_eq!(r["parts"][1]["status"], "not_predicted");
    assert_eq!(r["parts"][3]["status"], "not_predicted");
    decoded(
        api.router(),
        post(&format!("{path}/anatomy"), json!({"label":45})),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    let exam = decoded(
        api.router(),
        upload(&hemo_viewer::demo::demo_images()),
        StatusCode::CREATED,
    )
    .await;
    decoded(
        api.router(),
        post(
            &format!(
                "/v1/exams/{}/reconstructions",
                exam["exam_id"].as_str().unwrap()
            ),
            json!({"series_id":exam["series"][0]["series_id"]}),
        ),
        StatusCode::SERVICE_UNAVAILABLE,
    )
    .await;
}

#[tokio::test]
#[ignore = "requires the separately installed ACDC model and original Sunnybrook SC-N-03 cine"]
async fn public_mr_pretrained_prediction_correction_anatomy_and_restart_api() {
    let runtime = hemo_exams::reconstruction::Runtime::load(
        std::env::var_os("HEART_MR_RECONSTRUCTION_RUNTIME_CONFIG")
            .expect("set HEART_MR_RECONSTRUCTION_RUNTIME_CONFIG"),
    )
    .unwrap();
    let input = std::path::PathBuf::from(
        std::env::var_os("HEART_MR_RECONSTRUCTION_DICOM")
            .expect("set HEART_MR_RECONSTRUCTION_DICOM"),
    );
    let root = std::path::PathBuf::from(
        std::env::var_os("HEART_MR_RECONSTRUCTION_API_OUTPUT")
            .expect("set new HEART_MR_RECONSTRUCTION_API_OUTPUT"),
    );
    std::fs::create_dir(&root).unwrap();
    let mut files: Vec<_> = std::fs::read_dir(input)
        .unwrap()
        .map(|p| p.unwrap().path())
        .filter(|p| p.extension().is_some_and(|v| v == "dcm"))
        .collect();
    files.sort();
    let images: Vec<_> = files.iter().map(|p| std::fs::read(p).unwrap()).collect();
    assert_eq!(images.len(), 400);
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
        "bc73a22da146a0ad572e7d4b425f979333ff3b3939abac494a9c3708a470f392"
    );
    let api = api_with_all_runtimes(&root, true, None, None, Some(runtime));
    let exam=decoded(api.router(),upload_source(&images,json!({"kind":"public_research","reference":"Sunnybrook SC-N-03 original human short-axis cine MRI; phase-20 procedural control","license":"CC0-1.0","cine_grouping":"nominal_cardiac_cycle_bins"})),StatusCode::CREATED).await;
    assert_eq!(exam["series"].as_array().unwrap().len(), 20);
    let series = exam["series"]
        .as_array()
        .unwrap()
        .iter()
        .find(|s| s["cardiac_phase"]["index"] == 20)
        .expect("phase20");
    let id = exam["exam_id"].as_str().unwrap();
    let base = format!("/v1/exams/{id}/reconstructions");
    let started = decoded(
        api.router(),
        post(
            &base,
            json!({"series_id":series["series_id"],"mr_short_axis_cine":true}),
        ),
        StatusCode::ACCEPTED,
    )
    .await;
    let path = format!("{base}/{}", started["reconstruction_id"].as_str().unwrap());
    let start = std::time::Instant::now();
    let r = ready(&api, &path, 300).await;
    for p in r["parts"].as_array().unwrap() {
        assert_eq!(
            p["status"],
            if [45, 47].contains(&(p["label"].as_u64().unwrap() as u32)) {
                "not_predicted"
            } else {
                "ready"
            }
        );
    }
    let labels = artifact(&api, &format!("{path}/artifacts/labels.nrrd")).await;
    let edited = changed_labels(&labels);
    let c = decoded(
        api.router(),
        correction(
            &format!("{path}/corrections"),
            r["labels_sha256"].as_str().unwrap(),
            &edited,
        ),
        StatusCode::ACCEPTED,
    )
    .await;
    let cpath = format!("{base}/{}", c["reconstruction_id"].as_str().unwrap());
    let c = ready(&api, &cpath, 90).await;
    assert_eq!(
        labels,
        artifact(&api, &format!("{path}/artifacts/labels.nrrd")).await
    );
    assert_eq!(
        c["parts"][2]["selected_voxels"].as_u64().unwrap() + 1,
        r["parts"][2]["selected_voxels"].as_u64().unwrap()
    );
    decoded(
        api.router(),
        post(&format!("{cpath}/anatomy"), json!({"label":44})),
        StatusCode::ACCEPTED,
    )
    .await;
    let ep = format!("/v1/exams/{id}");
    let final_exam = tokio::time::timeout(Duration::from_secs(90), async {
        loop {
            let e = decoded(
                api.router(),
                request("GET", &ep, Some(TOKEN), Body::empty()),
                StatusCode::OK,
            )
            .await;
            if e["anatomy"]["status"] == "ready" {
                break e;
            }
            assert_ne!(e["anatomy"]["status"], "failed");
            tokio::time::sleep(Duration::from_millis(100)).await;
        }
    })
    .await
    .unwrap();
    assert_eq!(
        final_exam["anatomy"]["structure"],
        "left_ventricle_myocardium"
    );
    assert_eq!(final_exam["anatomy"]["review"], "pending");
    assert_eq!(final_exam["simulation_ready"], false);
    let private = json!({"schema":"heart-public-mr-reconstruction-api-control-v1","source_slices":400,"selected_slices":20,"prediction":r,"correction":c,"selected_anatomy":final_exam["anatomy"],"elapsed_s":start.elapsed().as_secs_f64(),"original_prediction_unchanged":true,"http_router_library_observed":true,"network_listener_observed":false,"medical_accuracy_verified":false});
    std::fs::write(
        root.join("control-private.json"),
        serde_json::to_vec_pretty(&private).unwrap(),
    )
    .unwrap();
    drop(api);
    let api = api_with_all_runtimes(&root, true, None, None, None);
    let reopened = decoded(
        api.router(),
        request("GET", &ep, Some(TOKEN), Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(reopened, final_exam);
    let mut downloads = 0;
    let mut bytes = 0;
    for r in reopened["reconstructions"].as_array().unwrap() {
        let path = format!("{base}/{}", r["reconstruction_id"].as_str().unwrap());
        for a in r["artifacts"].as_array().unwrap() {
            let b = artifact(
                &api,
                &format!("{path}/artifacts/{}", a["artifact"].as_str().unwrap()),
            )
            .await;
            assert_eq!(
                format!("{:x}", Sha256::digest(&b)),
                a["sha256"].as_str().unwrap()
            );
            assert_eq!(b.len() as u64, a["bytes"].as_u64().unwrap());
            downloads += 1;
            bytes += b.len();
        }
        decoded(
            api.router(),
            request(
                "GET",
                &format!("{path}/artifacts/labels.nrrd"),
                Some(FOREIGN),
                Body::empty(),
            ),
            StatusCode::NOT_FOUND,
        )
        .await;
    }
    let a = &reopened["anatomy"];
    let path = format!("{ep}/anatomy/{}", a["anatomy_id"].as_str().unwrap());
    for entry in a["artifacts"].as_array().unwrap() {
        let b = artifact(
            &api,
            &format!("{path}/artifacts/{}", entry["artifact"].as_str().unwrap()),
        )
        .await;
        assert_eq!(
            format!("{:x}", Sha256::digest(&b)),
            entry["sha256"].as_str().unwrap()
        );
        assert_eq!(b.len() as u64, entry["bytes"].as_u64().unwrap());
        downloads += 1;
        bytes += b.len();
    }
    assert_eq!(downloads, 31);
    let receipt = json!({"schema":"heart-public-mr-reconstruction-downloads-v1","downloads":downloads,"bytes":bytes,"restart_preserved_records":true,"all_artifact_hashes_match":true,"foreign_label_downloads_return_404":true,"review":"pending","clinical_validation":false});
    std::fs::write(
        root.join("artifact-verification.json"),
        serde_json::to_vec_pretty(&receipt).unwrap(),
    )
    .unwrap();
}

#[tokio::test]
async fn whole_heart_mr_profile_selection_and_seven_region_contract() {
    use hemo_exams::reconstruction::Profile;
    let root = tempfile::tempdir().unwrap();
    let cine =
        fixture::runtime_profile(&root.path().join("cine"), "good", Profile::MrCineVentricles);
    let whole =
        fixture::runtime_profile(&root.path().join("whole"), "good", Profile::Mr3dWholeHeart);
    let api = api_with_profile_catalog(root.path(), true, None, None, vec![cine, whole]);
    let response = api
        .router()
        .oneshot(request("GET", "/v1/capabilities", None, Body::empty()))
        .await
        .unwrap();
    let caps: Value =
        serde_json::from_slice(&to_bytes(response.into_body(), 1_000_000).await.unwrap()).unwrap();
    assert_eq!(
        caps["exams"]["reconstruction_profiles"],
        json!(["mr_cine_ventricles", "mr_3d_whole_heart"])
    );
    assert_eq!(
        caps["exams"]["automatic_mr_whole_heart_reconstruction"],
        true
    );
    let spec = decoded(
        api.router(),
        request("GET", "/v1/openapi.json", None, Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(
        spec["paths"]["/v1/capabilities"]["get"]["responses"]["200"]["content"]["application/json"]
            ["schema"]["const"],
        caps
    );
    let e = decoded(
        api.router(),
        upload(&fixture::mr_images()),
        StatusCode::CREATED,
    )
    .await;
    let id = e["exam_id"].as_str().unwrap();
    let base = format!("/v1/exams/{id}/reconstructions");
    let series = &e["series"][0]["series_id"];
    decoded(
        api.router(),
        post(&base, json!({"series_id":series,"mr_short_axis_cine":true})),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    decoded(
        api.router(),
        post(
            &base,
            json!({"series_id":series,"profile":"ct_whole_heart"}),
        ),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    let r = decoded(
        api.router(),
        post(
            &base,
            json!({"series_id":series,"profile":"mr_3d_whole_heart"}),
        ),
        StatusCode::ACCEPTED,
    )
    .await;
    let path = format!("{base}/{}", r["reconstruction_id"].as_str().unwrap());
    let r = ready(&api, &path, 30).await;
    assert_eq!(r["parts"].as_array().unwrap().len(), 7);
    assert!(
        r["parts"]
            .as_array()
            .unwrap()
            .iter()
            .all(|p| p["status"] == "ready")
    );
    assert_eq!(
        r["parts"][6]["proposed_structure"],
        "pulmonary_artery_blood_pool"
    );
    let surface = artifact(&api, &format!("{path}/artifacts/label-50-surface.vtp")).await;
    assert!(!surface.is_empty());
    decoded(
        api.router(),
        post(&format!("{path}/anatomy"), json!({"label":50})),
        StatusCode::ACCEPTED,
    )
    .await;
}

#[tokio::test]
#[ignore = "requires pinned LinFlo-Net runtime and original public CoA case-01 MRI"]
async fn public_whole_heart_mr_prediction_correction_and_anatomy_api() {
    let runtime = hemo_exams::reconstruction::Runtime::load(
        std::env::var_os("HEART_WHOLE_MR_RUNTIME_CONFIG")
            .expect("set HEART_WHOLE_MR_RUNTIME_CONFIG"),
    )
    .unwrap();
    let input = std::env::var_os("HEART_WHOLE_MR_DICOM").expect("set HEART_WHOLE_MR_DICOM");
    let data = std::fs::read(input).unwrap();
    assert_eq!(
        format!("{:x}", Sha256::digest(&data)),
        "5849c3d9e0b077c027c1d2356a54c020e2c2d03b77b42e19f3b0c37789841ebb"
    );
    let root = std::path::PathBuf::from(
        std::env::var_os("HEART_WHOLE_MR_API_OUTPUT").expect("set new HEART_WHOLE_MR_API_OUTPUT"),
    );
    std::fs::create_dir(&root).unwrap();
    let api = api_with_all_runtimes(&root, true, None, None, Some(runtime));
    let exam=decoded(api.router(),upload_source(&[data],json!({"kind":"public_research","reference":"https://doi.org/10.18742/RDM01-55; original CoA case-01 3D bSSFP MRI; reconstruction integration control","license":"CC BY-NC-SA 4.0"})),StatusCode::CREATED).await;
    let id = exam["exam_id"].as_str().unwrap();
    let ep = format!("/v1/exams/{id}");
    let base = format!("{ep}/reconstructions");
    let r = decoded(
        api.router(),
        post(
            &base,
            json!({"series_id":exam["series"][0]["series_id"],"profile":"mr_3d_whole_heart"}),
        ),
        StatusCode::ACCEPTED,
    )
    .await;
    let path = format!("{base}/{}", r["reconstruction_id"].as_str().unwrap());
    let start = std::time::Instant::now();
    let r = ready(&api, &path, 900).await;
    assert_eq!(r["dimensions"], json!([560, 560, 200]));
    assert_eq!(r["parts"].as_array().unwrap().len(), 7);
    for p in r["parts"].as_array().unwrap() {
        assert!(p["selected_voxels"].as_u64().unwrap() > 0);
        assert_eq!(p["status"], "ready");
    }
    let labels = artifact(&api, &format!("{path}/artifacts/labels.nrrd")).await;
    let edited = changed_labels(&labels);
    let c = decoded(
        api.router(),
        correction(
            &format!("{path}/corrections"),
            r["labels_sha256"].as_str().unwrap(),
            &edited,
        ),
        StatusCode::ACCEPTED,
    )
    .await;
    let cp = format!("{base}/{}", c["reconstruction_id"].as_str().unwrap());
    let c = ready(&api, &cp, 600).await;
    assert_eq!(
        labels,
        artifact(&api, &format!("{path}/artifacts/labels.nrrd")).await
    );
    assert_eq!(c["runtime"], r["runtime"]);
    decoded(
        api.router(),
        post(&format!("{cp}/anatomy"), json!({"label":44})),
        StatusCode::ACCEPTED,
    )
    .await;
    let final_exam = tokio::time::timeout(Duration::from_secs(300), async {
        loop {
            let e = decoded(
                api.router(),
                request("GET", &ep, Some(TOKEN), Body::empty()),
                StatusCode::OK,
            )
            .await;
            if e["anatomy"]["status"] == "ready" {
                break e;
            }
            assert_ne!(e["anatomy"]["status"], "failed");
            tokio::time::sleep(Duration::from_millis(100)).await;
        }
    })
    .await
    .unwrap();
    assert_eq!(
        final_exam["anatomy"]["structure"],
        "left_ventricle_myocardium"
    );
    assert_eq!(final_exam["anatomy"]["review"], "pending");
    assert_eq!(final_exam["simulation_ready"], false);
    let receipt = json!({"schema":"heart-public-whole-mr-reconstruction-api-control-v1","source_files":1,"source_frames":200,"prediction":r,"correction":c,"selected_anatomy":final_exam["anatomy"],"elapsed_s":start.elapsed().as_secs_f64(),"original_prediction_unchanged":true,"http_router_library_observed":true,"network_listener_observed":false,"medical_accuracy_verified":false});
    std::fs::write(
        root.join("control-private.json"),
        serde_json::to_vec_pretty(&receipt).unwrap(),
    )
    .unwrap();
    drop(api);
    let api = api_with_all_runtimes(&root, true, None, None, None);
    let reopened = decoded(
        api.router(),
        request("GET", &ep, Some(TOKEN), Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(reopened, final_exam);
    let mut downloads = 0;
    let mut bytes = 0;
    for r in reopened["reconstructions"].as_array().unwrap() {
        let path = format!("{base}/{}", r["reconstruction_id"].as_str().unwrap());
        for a in r["artifacts"].as_array().unwrap() {
            let b = artifact(
                &api,
                &format!("{path}/artifacts/{}", a["artifact"].as_str().unwrap()),
            )
            .await;
            assert_eq!(
                format!("{:x}", Sha256::digest(&b)),
                a["sha256"].as_str().unwrap()
            );
            assert_eq!(b.len() as u64, a["bytes"].as_u64().unwrap());
            downloads += 1;
            bytes += b.len();
        }
        decoded(
            api.router(),
            request(
                "GET",
                &format!("{path}/artifacts/labels.nrrd"),
                Some(FOREIGN),
                Body::empty(),
            ),
            StatusCode::NOT_FOUND,
        )
        .await;
    }
    let a = &reopened["anatomy"];
    for entry in a["artifacts"].as_array().unwrap() {
        let b = artifact(
            &api,
            &format!(
                "{ep}/anatomy/{}/artifacts/{}",
                a["anatomy_id"].as_str().unwrap(),
                entry["artifact"].as_str().unwrap()
            ),
        )
        .await;
        assert_eq!(
            format!("{:x}", Sha256::digest(&b)),
            entry["sha256"].as_str().unwrap()
        );
        assert_eq!(b.len() as u64, entry["bytes"].as_u64().unwrap());
        downloads += 1;
        bytes += b.len();
    }
    assert_eq!(downloads, 55);
    std::fs::write(root.join("artifact-verification.json"),serde_json::to_vec_pretty(&json!({"schema":"heart-public-whole-mr-reconstruction-downloads-v1","downloads":downloads,"bytes":bytes,"restart_preserved_records":true,"all_artifact_hashes_match":true,"foreign_label_downloads_return_404":true,"review":"pending","clinical_validation":false})).unwrap()).unwrap();
}
