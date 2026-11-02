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
async fn cycle_interpretation_requires_valid_classic_cardiac_metadata() {
    let root = tempfile::tempdir().unwrap();
    let api = api(root.path(), true);
    let images = hemo_viewer::demo::demo_images();
    decoded(
        api.router(),
        upload_source(
            &images,
            json!({"kind":"synthetic","cine_grouping":"nominal_cardiac_cycle_bins"}),
        ),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    decoded(
        api.router(),
        upload_source(
            &images,
            json!({"kind":"synthetic","cine_grouping":"guess_from_filenames"}),
        ),
        StatusCode::BAD_REQUEST,
    )
    .await;
    let studies = decoded(
        api.router(),
        request("GET", "/v1/exams", Some(TOKEN), Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(studies.as_array().unwrap().len(), 0);
}

#[tokio::test]
#[ignore = "requires the publisher Sunnybrook SC-N-02 cine case"]
async fn public_human_cine_upload_selection_preview_and_deletion() {
    public_cine_api(false).await;
}

#[tokio::test]
#[ignore = "requires the publisher Sunnybrook SC-N-03 variable-RR cine case"]
async fn public_variable_rr_cine_upload_selection_preview_and_deletion() {
    public_cine_api(true).await;
}

async fn public_cine_api(variable_rr: bool) {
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
    let expected_files = if variable_rr { 400 } else { 180 };
    let slices = if variable_rr { 20 } else { 9 };
    assert_eq!(files.len(), expected_files);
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
        if variable_rr {
            "bc73a22da146a0ad572e7d4b425f979333ff3b3939abac494a9c3708a470f392"
        } else {
            "7d16bfdf8c1d0aeb45aa9516e71c1b3a6b7cdbff881d8d2c24705a3c011084ca"
        }
    );
    let directory = tempfile::tempdir().unwrap();
    let api = api(directory.path(), true);
    let mut source = json!({"kind":"public_research","reference":format!("Sunnybrook Cardiac MR Database, SourceForge DICOMPart3, {}; raw human cine images; image compatibility test only",if variable_rr {"SC-N-03"} else {"SC-N-02"}),"license":"CC0-1.0"});
    if variable_rr {
        source["cine_grouping"] = json!("nominal_cardiac_cycle_bins");
    }
    let exam = decoded(
        api.router(),
        upload_source(&images, source),
        StatusCode::CREATED,
    )
    .await;
    assert_eq!(
        exam["cine_grouping"],
        if variable_rr {
            "nominal_cardiac_cycle_bins"
        } else {
            "exact_timing"
        }
    );
    let id = exam["exam_id"].as_str().unwrap();
    let path = format!("/v1/exams/{id}");
    let groups = exam["series"].as_array().unwrap();
    assert_eq!(groups.len(), 20);
    assert!(
        groups
            .iter()
            .all(|g| g["files"] == slices && g["multi_frame_object"] == false)
    );
    let times: Vec<_> = groups
        .iter()
        .map(|g| {
            if variable_rr {
                g["cardiac_phase"]["index"].as_f64().unwrap()
            } else {
                g["trigger_time_ms"].as_f64().unwrap()
            }
        })
        .collect();
    assert!(times.windows(2).all(|w| w[0] < w[1]));
    decoded(
        api.router(),
        request("GET", &path, Some(FOREIGN), Body::empty()),
        StatusCode::NOT_FOUND,
    )
    .await;
    let mut phases = Vec::new();
    for time in if variable_rr { [20., 1.] } else { [929., 10.] } {
        let group = groups
            .iter()
            .find(|g| {
                if variable_rr {
                    g["cardiac_phase"]["index"].as_f64() == Some(time)
                } else {
                    g["trigger_time_ms"].as_f64() == Some(time)
                }
            })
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
        assert_eq!(ready["volume"]["dimensions"], json!([256, 256, slices]));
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
                assert_eq!(bytes.len() - split, 256 * 256 * slices * 4);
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
        phases.push(json!({"trigger_time_ms":group["trigger_time_ms"],"cardiac_phase":group["cardiac_phase"],"dimensions":[256,256,slices],"voxel_f32_le_sha256":voxel_sha256,"artifacts":artifacts}));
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
    let result = json!({"schema":"heart-sunnybrook-cine-api-integration-v1","scope":"actual owned API/router/store upload of a public human cine study, phase selection, private preview/NRRD hashes and deletion; no browser/network or simulation acceptance","source_case":if variable_rr {"SC-N-03"} else {"SC-N-02"},"cine_grouping":exam["cine_grouping"],"input_files":expected_files,"groups":20,"files_per_group":slices,"phase_previews":phases,"phase_outputs_differ":true,"owner_artifacts_and_deletion_checked":true,"clinical_validation":false});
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

#[tokio::test]
#[ignore = "requires SC-N-03 original cine and the independently audited expert phase-20 mask"]
async fn public_variable_rr_expert_anatomy_import_preserves_timing() {
    public_expert_anatomy(false).await;
}

#[tokio::test]
#[ignore = "requires SC-N-03 cine and the independently audited wall/blood-pool labelmap"]
async fn public_expert_wall_blood_interfaces_preserve_surface_and_timing() {
    public_expert_anatomy(true).await;
}

async fn public_expert_anatomy(interfaces: bool) {
    let root = PathBuf::from(
        std::env::var_os("HEART_SUNNYBROOK_CASE").expect("set HEART_SUNNYBROOK_CASE"),
    );
    let mask = fs::read(
        std::env::var_os("HEART_SUNNYBROOK_LABELMAP").expect("set HEART_SUNNYBROOK_LABELMAP"),
    )
    .unwrap();
    assert_eq!(
        format!("{:x}", Sha256::digest(&mask)),
        if interfaces {
            "5c8b40c856be29c968d0c756891f1580683b4f28a1ce7228e10d40263ac37426"
        } else {
            "231597d903224d5d0ba80a8c0bff05301dd8675b3e17edc5d47611062554079c"
        }
    );
    let destination = PathBuf::from(
        std::env::var_os("HEART_SUNNYBROOK_ANATOMY_OUTPUT")
            .expect("set new private HEART_SUNNYBROOK_ANATOMY_OUTPUT"),
    );
    assert!(!destination.exists());
    let mut files: Vec<_> = fs::read_dir(root)
        .unwrap()
        .map(|p| p.unwrap().path())
        .filter(|p| p.extension().is_some_and(|e| e == "dcm"))
        .collect();
    files.sort();
    assert_eq!(files.len(), 400);
    let images: Vec<_> = files.iter().map(|p| fs::read(p).unwrap()).collect();
    let temp = tempfile::tempdir().unwrap();
    let api = api(temp.path(), true);
    let exam=decoded(api.router(),upload_source(&images,json!({"kind":"public_research","reference":"Sunnybrook SC-N-03 original human cine; nominal-cycle association explicitly selected","license":"CC0-1.0","cine_grouping":"nominal_cardiac_cycle_bins"})),StatusCode::CREATED).await;
    let id = exam["exam_id"].as_str().unwrap();
    let group = exam["series"]
        .as_array()
        .unwrap()
        .iter()
        .find(|g| g["cardiac_phase"]["index"] == 20)
        .unwrap();
    let series = group["series_id"].as_str().unwrap();
    decoded(api.router(),super::anatomy::anatomy_request_source(id,series,&mask,1,json!({"kind":"public_research","reference":"SC-N-03 publisher expert manual contours, phase 20; one-based pixel centers, explicit included contour edges, all acquired slices; unannotated planes explicitly background; independent raster arithmetic only, no anatomical review","license":"CC0-1.0"})),StatusCode::ACCEPTED).await;
    let ready = super::anatomy::wait(&api, id).await;
    let a = &ready["anatomy"];
    assert_eq!(a["status"], "ready");
    assert_eq!(a["review"], "pending");
    assert_eq!(a["cine_grouping"], "nominal_cardiac_cycle_bins");
    assert_eq!(a["cardiac_phase"], group["cardiac_phase"]);
    assert_eq!(a["summary"]["selected_voxels"], 4451);
    if interfaces {
        let regions = a["summary"]["surface_interfaces"]["regions"]
            .as_array()
            .unwrap();
        assert_eq!(
            regions
                .iter()
                .map(|v| v["adjacent_label"].as_i64().unwrap())
                .collect::<Vec<_>>(),
            [0, 2]
        );
        assert!(
            regions.iter().all(
                |v| v["triangles"].as_u64().unwrap() > 0 && v["area_m2"].as_f64().unwrap() > 0.
            )
        );
    } else {
        assert!(a["summary"]["surface_interfaces"].is_null());
    }
    assert_eq!(a["summary"]["closed_surface"], true);
    assert_eq!(ready["simulation_ready"], false);
    let mut selected_hashes: Vec<_> = files
        .iter()
        .zip(&images)
        .filter(|(p, _)| {
            p.file_stem()
                .unwrap()
                .to_str()
                .unwrap()
                .rsplit('-')
                .next()
                .unwrap()
                .parse::<u32>()
                .unwrap()
                % 20
                == 0
        })
        .map(|(_, b)| format!("{:x}", Sha256::digest(b)))
        .collect();
    selected_hashes.sort();
    let mut stored: Vec<_> = a["dicom_source_sha256"]
        .as_array()
        .unwrap()
        .iter()
        .map(|x| x.as_str().unwrap().to_owned())
        .collect();
    stored.sort();
    assert_eq!(stored, selected_hashes);
    fs::create_dir(&destination).unwrap();
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        fs::set_permissions(&destination, fs::Permissions::from_mode(0o700)).unwrap();
    }
    let revision = a["anatomy_id"].as_str().unwrap();
    for artifact in a["artifacts"].as_array().unwrap() {
        let name = artifact["artifact"].as_str().unwrap();
        if name == "surface.vtp" {
            assert_eq!(
                artifact["sha256"],
                "ee157274a0ec90be9ba7d5bde101787908499e2eab5d31773ba4a865811e7433"
            );
        }
        let path = format!("/v1/exams/{id}/anatomy/{revision}/artifacts/{name}");
        let foreign = api
            .router()
            .oneshot(request("GET", &path, Some(FOREIGN), Body::empty()))
            .await
            .unwrap();
        assert_eq!(foreign.status(), StatusCode::NOT_FOUND);
        let response = api
            .router()
            .oneshot(request("GET", &path, Some(TOKEN), Body::empty()))
            .await
            .unwrap();
        assert_eq!(response.status(), StatusCode::OK);
        let bytes = to_bytes(response.into_body(), 100_000_000).await.unwrap();
        assert_eq!(artifact["sha256"], format!("{:x}", Sha256::digest(&bytes)));
        assert_eq!(artifact["bytes"], bytes.len());
        if name == "anatomy.json" {
            let report: Value = serde_json::from_slice(&bytes).unwrap();
            assert_eq!(report["cine_grouping"], a["cine_grouping"]);
            assert_eq!(report["cardiac_phase"], a["cardiac_phase"]);
            assert_eq!(report["dicom_source_sha256"], a["dicom_source_sha256"]);
        }
        fs::write(destination.join(name), bytes).unwrap();
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            fs::set_permissions(destination.join(name), fs::Permissions::from_mode(0o600)).unwrap();
        }
    }
    let result = json!({"schema":"heart-sunnybrook-variable-rr-anatomy-api-v1","source_case":"SC-N-03","original_images":400,"selected_images":20,"cine_grouping":a["cine_grouping"],"cardiac_phase":a["cardiac_phase"],"summary":a["summary"],"artifacts":a["artifacts"],"matched_original_source_hashes_pass":true,"private_artifact_hashes_and_ownership_pass":true,"review":"pending","simulation_ready":false,"clinical_validation":false});
    fs::write(
        destination.join("api-evidence.json"),
        serde_json::to_vec_pretty(&result).unwrap(),
    )
    .unwrap();
}
