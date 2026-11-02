use super::*;
use hemo_io::{
    Limits,
    dicom::{DicomSeriesParser, NativeDicomParser},
};
use sha2::{Digest, Sha256};

pub(super) fn anatomy_request(id: &str, series: &str, mask: &[u8]) -> Request<Body> {
    anatomy_request_source(id, series, mask, 1, json!({"kind":"synthetic"}))
}
pub(super) fn anatomy_request_source(
    id: &str,
    series: &str,
    mask: &[u8],
    label: u32,
    source: Value,
) -> Request<Body> {
    let options=json!({"series_id":series,"label":label,"labelmap_scale_to_m":0.001,"structure":"other","source":source}).to_string();
    let mut body = Vec::new();
    for (name, bytes) in [("options", options.as_bytes()), ("labelmap", mask)] {
        body.extend_from_slice(format!("--anatomy-boundary\r\nContent-Disposition: form-data; name=\"{name}\"; filename=\"PATIENT-IDENTIFIER.nrrd\"\r\n\r\n").as_bytes());
        body.extend_from_slice(bytes);
        body.extend_from_slice(b"\r\n");
    }
    body.extend_from_slice(b"--anatomy-boundary--\r\n");
    let mut r = request(
        "POST",
        &format!("/v1/exams/{id}/anatomy"),
        Some(TOKEN),
        Body::from(body),
    );
    r.headers_mut().insert(
        "content-type",
        "multipart/form-data; boundary=anatomy-boundary"
            .parse()
            .unwrap(),
    );
    r.headers_mut().insert(
        "x-hemo-exam-policy-ack",
        hemo_exams::POLICY_VERSION.parse().unwrap(),
    );
    r
}
pub(super) fn json_request(method: &str, path: &str, value: Value, token: &str) -> Request<Body> {
    let mut r = request(method, path, Some(token), Body::from(value.to_string()));
    r.headers_mut()
        .insert("content-type", "application/json".parse().unwrap());
    r
}
fn demo_mask() -> Vec<u8> {
    let images = hemo_viewer::demo::demo_images();
    let refs: Vec<_> = images.iter().map(Vec::as_slice).collect();
    let volume = NativeDicomParser
        .parse_series(&refs, Limits::default())
        .unwrap();
    let mut bytes=b"NRRD0005\ntype: uchar\ndimension: 3\nspace: left-posterior-superior\nsizes: 32 32 24\nspace directions: (1,0,0) (0,1,0) (0,0,1)\nspace units: \"mm\" \"mm\" \"mm\"\nencoding: raw\nspace origin: (0,0,0)\n\n".to_vec();
    bytes.extend(volume.voxels().iter().map(|&v| u8::from(v == 250.)));
    bytes
}

#[tokio::test]
async fn multi_region_anatomy_retains_numeric_interface_provenance() {
    let directory = tempfile::tempdir().unwrap();
    let api = api(directory.path(), true);
    let exam = decoded(
        api.router(),
        upload(&hemo_viewer::demo::demo_images()),
        StatusCode::CREATED,
    )
    .await;
    let id = exam["exam_id"].as_str().unwrap();
    let series = exam["series"][0]["series_id"].as_str().unwrap();
    let mut mask = demo_mask();
    let offset = mask.windows(2).position(|w| w == b"\n\n").unwrap() + 2;
    mask[offset..].fill(0);
    for z in 11..14 {
        for y in 15..18 {
            for x in 15..18 {
                mask[offset + x + 32 * (y + 32 * z)] = 1;
            }
        }
    }
    mask[offset + 16 + 32 * (16 + 32 * 12)] = 2;
    decoded(
        api.router(),
        anatomy_request(id, series, &mask),
        StatusCode::ACCEPTED,
    )
    .await;
    let exam = wait(&api, id).await;
    let a = &exam["anatomy"];
    assert_eq!(a["status"], "ready");
    assert_eq!(a["review"], "pending");
    let regions = &a["summary"]["surface_interfaces"];
    let groups = regions["regions"].as_array().unwrap();
    assert_eq!(
        groups
            .iter()
            .map(|g| g["adjacent_label"].as_i64().unwrap())
            .collect::<Vec<_>>(),
        [0, 2]
    );
    assert_eq!(regions["unclassified_triangles"], 0);
    let count: u64 = groups
        .iter()
        .map(|g| g["triangles"].as_u64().unwrap())
        .sum();
    assert_eq!(a["summary"]["surface_triangles"], count);
    let path = format!(
        "/v1/exams/{id}/anatomy/{}/artifacts/anatomy.json",
        a["anatomy_id"].as_str().unwrap()
    );
    let response = api
        .router()
        .oneshot(request("GET", &path, Some(TOKEN), Body::empty()))
        .await
        .unwrap();
    let report: Value =
        serde_json::from_slice(&to_bytes(response.into_body(), 1000000).await.unwrap()).unwrap();
    assert_eq!(report["surface_interfaces"]["selected_label"], 1);
    assert_eq!(
        report["surface_interfaces"]["anatomical_labels_inferred"],
        false
    );
    assert_eq!(
        report["source_labelmap_sha256"],
        format!("{:x}", Sha256::digest(&mask))
    );
}
pub(super) async fn wait(api: &Api, id: &str) -> Value {
    tokio::time::timeout(Duration::from_secs(120), async {
        loop {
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
            match exam["anatomy"]["status"].as_str().unwrap() {
                "processing" | "cancel_requested" => {
                    tokio::time::sleep(Duration::from_millis(10)).await
                }
                _ => break exam,
            }
        }
    })
    .await
    .unwrap()
}
async fn artifacts(api: &Api, id: &str, anatomy: &Value) -> Vec<(String, String)> {
    let revision = anatomy["anatomy_id"].as_str().unwrap();
    let mut hashes = Vec::new();
    for info in anatomy["artifacts"].as_array().unwrap() {
        let name = info["artifact"].as_str().unwrap();
        let path = format!("/v1/exams/{id}/anatomy/{revision}/artifacts/{name}");
        let response = api
            .router()
            .oneshot(request("GET", &path, Some(FOREIGN), Body::empty()))
            .await
            .unwrap();
        assert_eq!(response.status(), StatusCode::NOT_FOUND);
        let response = api
            .router()
            .oneshot(request("GET", &path, Some(TOKEN), Body::empty()))
            .await
            .unwrap();
        assert_eq!(response.status(), StatusCode::OK);
        assert_eq!(response.headers()["cache-control"], "no-store");
        let bytes = to_bytes(response.into_body(), 100_000_000).await.unwrap();
        let hash = format!("{:x}", Sha256::digest(&bytes));
        assert_eq!(bytes.len() as u64, info["bytes"].as_u64().unwrap());
        assert_eq!(hash, info["sha256"]);
        hashes.push((name.to_owned(), hash));
        if name == "anatomy.json" {
            let report: Value = serde_json::from_slice(&bytes).unwrap();
            assert_eq!(report["anatomy_id"], revision);
            assert_eq!(
                report["source_labelmap_sha256"],
                anatomy["source_labelmap_sha256"]
            );
            assert_eq!(
                report["dicom_source_sha256"],
                anatomy["dicom_source_sha256"]
            );
            assert_eq!(
                report["source_provenance_caller_asserted"],
                anatomy["source"]
            );
        }
        if name == "preview.html" {
            assert!(String::from_utf8_lossy(&bytes).contains("Heart · selected label mask"));
        }
        assert!(!String::from_utf8_lossy(&bytes).contains("PATIENT-IDENTIFIER"));
    }
    hashes
}
#[tokio::test]
async fn exam_anatomy_upload_review_artifacts_replacement_and_deletion() {
    let d = tempfile::tempdir().unwrap();
    let api = api(d.path(), true);
    let exam = decoded(
        api.router(),
        upload(&hemo_viewer::demo::demo_images()),
        StatusCode::CREATED,
    )
    .await;
    let id = exam["exam_id"].as_str().unwrap();
    let series = exam["series"][0]["series_id"].as_str().unwrap();
    let mask = demo_mask();
    let processing = decoded(
        api.router(),
        anatomy_request(id, series, &mask),
        StatusCode::ACCEPTED,
    )
    .await;
    assert_eq!(processing["anatomy"]["status"], "processing");
    let ready = wait(&api, id).await;
    assert_eq!(ready["anatomy"]["status"], "ready");
    assert_eq!(ready["anatomy"]["summary"]["selected_voxels"], 4184);
    assert_eq!(ready["anatomical_review_required"], true);
    assert_eq!(ready["simulation_ready"], false);
    let revision = ready["anatomy"]["anatomy_id"].as_str().unwrap();
    artifacts(&api, id, &ready["anatomy"]).await;
    let review = format!("/v1/exams/{id}/anatomy/{revision}/review");
    let checks = json!({"geometry_checked":true,"anatomical_label_checked":true,"limitations_acknowledged":true});
    decoded(
        api.router(),
        json_request("PUT", &review, checks.clone(), FOREIGN),
        StatusCode::NOT_FOUND,
    )
    .await;
    let mut missing = checks.clone();
    missing["geometry_checked"] = json!(false);
    decoded(
        api.router(),
        json_request("PUT", &review, missing, TOKEN),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    let reviewed = decoded(
        api.router(),
        json_request("PUT", &review, checks.clone(), TOKEN),
        StatusCode::OK,
    )
    .await;
    assert_eq!(reviewed["anatomical_review_required"], false);
    assert_eq!(reviewed["anatomy"]["review"], "caller_attested");
    assert_eq!(reviewed["simulation_ready"], false);
    let next = decoded(
        api.router(),
        anatomy_request(id, series, &mask),
        StatusCode::ACCEPTED,
    )
    .await;
    assert_ne!(next["anatomy"]["anatomy_id"], revision);
    assert_eq!(next["anatomical_review_required"], true);
    wait(&api, id).await;
    decoded(
        api.router(),
        json_request("PUT", &review, checks, TOKEN),
        StatusCode::NOT_FOUND,
    )
    .await;
    decoded(
        api.router(),
        request(
            "DELETE",
            &format!("/v1/exams/{id}"),
            Some(TOKEN),
            Body::empty(),
        ),
        StatusCode::OK,
    )
    .await;
    assert_eq!(
        std::fs::read_dir(d.path().join("exams")).unwrap().count(),
        1
    );
}
#[tokio::test]
async fn anatomy_policy_and_foreign_owner_checked_before_body_polling() {
    let d = tempfile::tempdir().unwrap();
    let api = api(d.path(), true);
    let exam = decoded(
        api.router(),
        upload(&hemo_viewer::demo::demo_images()),
        StatusCode::CREATED,
    )
    .await;
    let id = exam["exam_id"].as_str().unwrap();
    for (token, ack, status) in [
        (TOKEN, false, StatusCode::PRECONDITION_REQUIRED),
        (FOREIGN, true, StatusCode::NOT_FOUND),
    ] {
        let count = Arc::new(AtomicUsize::new(0));
        let polled = count.clone();
        let body = Body::from_stream(futures_util::stream::poll_fn(move |_| {
            polled.fetch_add(1, Ordering::SeqCst);
            std::task::Poll::Ready(Some(Ok::<_, std::io::Error>(
                axum::body::Bytes::from_static(b"never read"),
            )))
        }));
        let mut r = request(
            "POST",
            &format!("/v1/exams/{id}/anatomy"),
            Some(token),
            body,
        );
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
#[ignore = "requires the separately downloaded public CT and independently written research labelmap"]
async fn public_ct_anatomy_upload_to_surface() {
    let root = std::path::PathBuf::from(
        std::env::var_os("HEART_PUBLIC_CT_DIRECTORY").expect("set HEART_PUBLIC_CT_DIRECTORY"),
    );
    let mut files: Vec<_> = std::fs::read_dir(&root)
        .unwrap()
        .map(|r| r.unwrap().path())
        .filter(|p| p.extension().is_some_and(|e| e == "dcm"))
        .collect();
    files.sort();
    assert_eq!(files.len(), 107);
    let images: Vec<_> = files
        .into_iter()
        .map(|p| std::fs::read(p).unwrap())
        .collect();
    let mask = std::fs::read(
        std::env::var_os("HEART_PUBLIC_CT_LABELMAP").expect("set HEART_PUBLIC_CT_LABELMAP"),
    )
    .unwrap();
    assert_eq!(
        format!("{:x}", Sha256::digest(&mask)),
        "4fd2a87ed6d9d3863230d3eb27101048782435502f75cbe322262928036fd931"
    );
    let d = tempfile::tempdir().unwrap();
    let api = api(d.path(), true);
    let exam = decoded(
        api.router(),
        upload_source(
            &images,
            json!({"kind":"public_research","reference":"https://zenodo.org/records/18225140"}),
        ),
        StatusCode::CREATED,
    )
    .await;
    let id = exam["exam_id"].as_str().unwrap();
    let series = exam["series"][0]["series_id"].as_str().unwrap();
    // The label is a prior numerical component, not an anatomical annotation.
    decoded(
        api.router(),
        anatomy_request_source(id, series, &mask,3,json!({"kind":"public_research","reference":"https://zenodo.org/records/18225140; numerical component written with pynrrd"})),
        StatusCode::ACCEPTED,
    )
    .await;
    let ready = wait(&api, id).await;
    assert_eq!(ready["anatomy"]["status"], "ready");
    assert_eq!(ready["anatomy"]["review"], "pending");
    assert_eq!(ready["simulation_ready"], false);
    let hashes = artifacts(&api, id, &ready["anatomy"]).await;
    decoded(
        api.router(),
        request(
            "DELETE",
            &format!("/v1/exams/{id}"),
            Some(TOKEN),
            Body::empty(),
        ),
        StatusCode::OK,
    )
    .await;
    println!(
        "{}",
        json!({"dicom_instances":107,"labelmap_sha256":ready["anatomy"]["source_labelmap_sha256"],"summary":ready["anatomy"]["summary"],"artifacts_sha256":hashes,"source_and_labelmap_alignment_and_deletion_passed":true,"anatomical_review_or_simulation_validated":false})
    );
}

#[tokio::test]
#[ignore = "requires the pinned public preclinical MRI phase and its retained contour-derived mask"]
async fn public_preclinical_mri_contours_upload_to_surface() {
    let root = std::path::PathBuf::from(
        std::env::var_os("HEART_PRECLINICAL_MRI_PHASE").expect("set HEART_PRECLINICAL_MRI_PHASE"),
    );
    let mut paths: Vec<_> = std::fs::read_dir(root)
        .unwrap()
        .map(|r| r.unwrap().path())
        .filter(|p| p.extension().is_some_and(|e| e == "dcm"))
        .collect();
    paths.sort();
    assert_eq!(paths.len(), 20);
    let images: Vec<_> = paths
        .into_iter()
        .map(|p| std::fs::read(p).unwrap())
        .collect();
    let mut source_hashes: Vec<_> = images.iter().map(Sha256::digest).collect();
    source_hashes.sort_unstable();
    let mut hash = Sha256::new();
    hash.update(b"heart-dicom-content-set-v1\0");
    hash.update((source_hashes.len() as u64).to_le_bytes());
    for h in source_hashes {
        hash.update(h);
    }
    let content_set = format!("{:x}", hash.finalize());
    assert_eq!(
        content_set,
        "7a41fc8f0ee65a2373e77d916125c5540a5f29894701f95d8a2cd7200950c435"
    );
    let mask = std::fs::read(
        std::env::var_os("HEART_PRECLINICAL_LABELMAP").expect("set HEART_PRECLINICAL_LABELMAP"),
    )
    .unwrap();
    assert_eq!(
        format!("{:x}", Sha256::digest(&mask)),
        "ba0bd926afffdf545e7ce8f588e442ff7b10826ea82b3587d331ac08e629929e"
    );
    let d = tempfile::tempdir().unwrap();
    let api = api(d.path(), true);
    let source = json!({"kind":"public_research","reference":"https://github.com/WrightGroupSRI/ep-dataset/tree/bc049db937a64261eb649b05369f9bcc8484a6ba"});
    let exam = decoded(
        api.router(),
        upload_source(&images, source.clone()),
        StatusCode::CREATED,
    )
    .await;
    let id = exam["exam_id"].as_str().unwrap();
    let series = exam["series"][0]["series_id"].as_str().unwrap();
    let mut label_source = source;
    label_source["reference"] = json!(
        "https://github.com/WrightGroupSRI/ep-dataset/tree/bc049db937a64261eb649b05369f9bcc8484a6ba; outer-minus-inner contour mask; 37 inner pixels outside outer contours; first/last planes discarded; zero-based pixel convention and anatomy unverified"
    );
    decoded(
        api.router(),
        anatomy_request_source(id, series, &mask, 1, label_source),
        StatusCode::ACCEPTED,
    )
    .await;
    let ready = wait(&api, id).await;
    assert_eq!(ready["anatomy"]["status"], "ready");
    assert_eq!(ready["anatomy"]["summary"]["selected_voxels"], 16643);
    assert_eq!(ready["anatomy"]["review"], "pending");
    assert_eq!(ready["anatomical_review_required"], true);
    assert_eq!(ready["simulation_ready"], false);
    let hashes = artifacts(&api, id, &ready["anatomy"]).await;
    assert!(hashes.iter().any(|(name, hash)| name == "surface.vtp"
        && hash == "3a229fa6228e4e5b0a1c4328d82fd3126affb58aacc5ff5bf08efc940c3ad6f9"));
    assert!(hashes.iter().any(|(name, hash)| name == "mask.nrrd"
        && hash == "97b7af24b485929e9a41c211ba6de6c625153416833112a812ca9fb38c64d7cd"));
    decoded(
        api.router(),
        request(
            "DELETE",
            &format!("/v1/exams/{id}"),
            Some(TOKEN),
            Body::empty(),
        ),
        StatusCode::OK,
    )
    .await;
    println!(
        "{}",
        json!({"dicom_instances":20,"content_set_sha256":content_set,"labelmap_sha256":ready["anatomy"]["source_labelmap_sha256"],"summary":ready["anatomy"]["summary"],"artifacts_sha256":hashes,"surface_and_mask_byte_identical_to_retained_cli":true,"ownership_artifacts_and_deletion_passed":true,"review":"pending","limitations":["37 rasterized inner pixels outside outer contours","First and last planes discarded","Pixel-coordinate convention and anatomical validity unverified"],"simulation_or_clinical_validation":false})
    );
}
