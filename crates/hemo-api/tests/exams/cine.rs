use super::*;
use sha2::{Digest, Sha256};
use std::{fs, path::PathBuf};

#[tokio::test]
async fn classic_cine_upload_exposes_timing_and_keeps_legacy_metadata_readable() {
    let images: Vec<_> = hemo_viewer::demo::demo_images()
        .into_iter()
        .enumerate()
        .map(|(i, mut b)| {
            let offset = b.windows(4).position(|w| w == [0x20, 0, 0x0e, 0]).unwrap();
            let value = if i < 12 { b"40" } else { b"80" };
            let mut element = vec![0x18, 0, 0x60, 0x10, b'D', b'S', 2, 0];
            element.extend_from_slice(value);
            b.splice(offset..offset, element);
            b
        })
        .collect();
    let directory = tempfile::tempdir().unwrap();
    let api = api(directory.path(), true);
    let exam = decoded(api.router(), upload(&images), StatusCode::CREATED).await;
    let groups = exam["series"].as_array().unwrap();
    assert_eq!(groups.len(), 2);
    assert_eq!(groups[0]["trigger_time_ms"], 40.);
    assert_eq!(groups[1]["trigger_time_ms"], 80.);
    assert!(
        groups
            .iter()
            .all(|g| g["files"] == 12 && g["temporal_position"].is_null())
    );
    assert!(exam["selected_series"].is_null());
    let old:hemo_exams::Series=serde_json::from_value(json!({"series_id":"legacy","modality":"CT","files":1,"matrix":[32,32],"multi_frame_object":false})).unwrap();
    assert!(old.temporal_position.is_none() && old.trigger_time_ms.is_none());
}

#[tokio::test]
#[ignore = "requires the publisher Sunnybrook SC-N-02 cine case"]
async fn public_human_cine_upload_selection_preview_and_deletion() {
    let root = PathBuf::from(
        std::env::var_os("HEART_SUNNYBROOK_CASE").expect("set HEART_SUNNYBROOK_CASE"),
    );
    let output = PathBuf::from(
        std::env::var_os("HEART_SUNNYBROOK_API_EVIDENCE")
            .expect("set HEART_SUNNYBROOK_API_EVIDENCE"),
    );
    let mut files: Vec<_> = fs::read_dir(root)
        .unwrap()
        .map(|p| p.unwrap().path())
        .filter(|p| p.extension().is_some_and(|e| e == "dcm"))
        .collect();
    files.sort();
    assert_eq!(files.len(), 180);
    let images: Vec<_> = files.iter().map(|p| fs::read(p).unwrap()).collect();
    let mut hashes: Vec<_> = images.iter().map(Sha256::digest).collect();
    hashes.sort_unstable();
    let mut h = Sha256::new();
    h.update(b"heart-dicom-content-set-v1\0");
    h.update((hashes.len() as u64).to_le_bytes());
    for b in hashes {
        h.update(b);
    }
    assert_eq!(
        format!("{:x}", h.finalize()),
        "7d16bfdf8c1d0aeb45aa9516e71c1b3a6b7cdbff881d8d2c24705a3c011084ca"
    );
    let directory = tempfile::tempdir().unwrap();
    let api = api(directory.path(), true);
    let exam=decoded(api.router(),upload_source(&images,json!({"kind":"public_research","reference":"Sunnybrook Cardiac MR Database, SourceForge DICOMPart3, SC-N-02; raw human cine images; image compatibility test only","license":"CC0-1.0"})),StatusCode::CREATED).await;
    let id = exam["exam_id"].as_str().unwrap();
    let path = format!("/v1/exams/{id}");
    let groups = exam["series"].as_array().unwrap();
    assert_eq!(groups.len(), 20);
    assert!(
        groups
            .iter()
            .all(|g| g["files"] == 9 && g["multi_frame_object"] == false)
    );
    let times: Vec<_> = groups
        .iter()
        .map(|g| g["trigger_time_ms"].as_f64().unwrap())
        .collect();
    assert!(times.windows(2).all(|w| w[0] < w[1]));
    decoded(
        api.router(),
        request("GET", &path, Some(FOREIGN), Body::empty()),
        StatusCode::NOT_FOUND,
    )
    .await;
    let mut phases = Vec::new();
    for time in [929., 10.] {
        let group = groups
            .iter()
            .find(|g| g["trigger_time_ms"].as_f64() == Some(time))
            .unwrap();
        let mut req = request(
            "POST",
            &format!("{path}/preview"),
            Some(TOKEN),
            Body::from(json!({"series_id":group["series_id"]}).to_string()),
        );
        req.headers_mut()
            .insert("content-type", "application/json".parse().unwrap());
        decoded(api.router(), req, StatusCode::ACCEPTED).await;
        let ready = tokio::time::timeout(Duration::from_secs(120), async {
            loop {
                let e = decoded(
                    api.router(),
                    request("GET", &path, Some(TOKEN), Body::empty()),
                    StatusCode::OK,
                )
                .await;
                match e["status"].as_str().unwrap() {
                    "preview_processing" => tokio::time::sleep(Duration::from_millis(10)).await,
                    "preview_ready" => break e,
                    _ => panic!("phase failed: {e}"),
                }
            }
        })
        .await
        .unwrap();
        assert_eq!(ready["selected_series"], group["series_id"]);
        assert_eq!(ready["volume"]["dimensions"], json!([256, 256, 9]));
        let mut artifacts = Vec::new();
        let mut voxel_sha256 = None;
        for name in ["volume.nrrd", "preview.html"] {
            let url = format!("{path}/artifacts/{name}");
            let foreign = api
                .router()
                .oneshot(request("GET", &url, Some(FOREIGN), Body::empty()))
                .await
                .unwrap();
            assert_eq!(foreign.status(), StatusCode::NOT_FOUND);
            let response = api
                .router()
                .oneshot(request("GET", &url, Some(TOKEN), Body::empty()))
                .await
                .unwrap();
            assert_eq!(response.status(), StatusCode::OK);
            let bytes = to_bytes(response.into_body(), 500_000_000).await.unwrap();
            let digest = format!("{:x}", Sha256::digest(&bytes));
            if name == "volume.nrrd" {
                let split = bytes.windows(2).position(|w| w == b"\n\n").unwrap() + 2;
                let header = std::str::from_utf8(&bytes[..split]).unwrap();
                assert!(
                    header.contains("type: float")
                        && header.contains("encoding: raw")
                        && header.contains("endian: little")
                );
                assert_eq!(bytes.len() - split, 256 * 256 * 9 * 4);
                voxel_sha256 = Some(format!("{:x}", Sha256::digest(&bytes[split..])));
            }
            let info = ready["artifacts"]
                .as_array()
                .unwrap()
                .iter()
                .find(|i| i["artifact"] == name)
                .unwrap();
            assert_eq!(info["sha256"], digest);
            assert_eq!(info["bytes"], bytes.len());
            artifacts.push(json!({"artifact":name,"sha256":digest,"bytes":bytes.len()}));
        }
        phases.push(json!({"trigger_time_ms":time,"dimensions":[256,256,9],"voxel_f32_le_sha256":voxel_sha256,"artifacts":artifacts}));
    }
    assert_ne!(
        phases[0]["artifacts"][0]["sha256"],
        phases[1]["artifacts"][0]["sha256"]
    );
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
    let result = json!({"schema":"heart-sunnybrook-cine-api-integration-v1","scope":"actual owned API/router/store upload of a public human cine study, phase selection, private preview/NRRD hashes and deletion; no browser/network or simulation acceptance","source_case":"SC-N-02","input_files":180,"groups":20,"files_per_group":9,"phase_previews":phases,"phase_outputs_differ":true,"owner_artifacts_and_deletion_checked":true,"clinical_validation":false});
    let mut out = fs::OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(output)
        .unwrap();
    std::io::Write::write_all(
        &mut out,
        serde_json::to_string_pretty(&result).unwrap().as_bytes(),
    )
    .unwrap();
}
