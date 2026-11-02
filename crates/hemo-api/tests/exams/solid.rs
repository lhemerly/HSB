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
pub(super) fn plane_setup(surface: &[u8]) -> Vec<u8> {
    let mesh = BufferMeshParser
        .parse(
            MeshFormat::Vtp,
            surface,
            ParseOptions {
                units: GeometryUnits::Metres,
                limits: Limits::default(),
            },
        )
        .unwrap();
    let p = mesh.triangles()[0].map(|i| mesh.vertices()[i as usize]);
    let normal = (p[1] - p[0]).cross(&(p[2] - p[0]));
    serde_json::to_vec(&json!({"schema":"heart-anatomy-solid-setup-v1","coordinate_units":"m","young_modulus_pa":100000,"poisson_ratio":0.3,"acknowledge_research_only":true,"assumptions":["Synthetic one-voxel control; arbitrary material, first-surface-triangle support plane and unit traction; no physiological meaning."],"boundaries":[{"selection":{"type":"plane","origin_m":[p[0].x,p[0].y,p[0].z],"normal":[normal.x,normal.y,normal.z],"tolerance_m":1e-9},"condition":{"type":"zero_displacement","directions":[true,true,true]}},{"selection":{"type":"remaining"},"condition":{"type":"normal_traction","outward_pa":1}}]})).unwrap()
}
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
    synthetic_native_api(SyntheticMode::Static).await;
}

#[tokio::test]
#[ignore = "requires trusted transient-capable native runner and PETSc via HEART_EXAM_NATIVE_CONFIG"]
async fn native_transient_synthetic_frame_sequence_and_restart() {
    synthetic_native_api(SyntheticMode::Transient).await;
}

#[tokio::test]
#[ignore = "requires current active-fiber-capable native runner and PETSc"]
async fn native_active_uniform_frame_sequence_and_restart() {
    synthetic_native_api(SyntheticMode::ActiveUniform).await;
}

#[tokio::test]
#[ignore = "requires current active-fiber-capable native runner and PETSc"]
async fn native_active_cell_fiber_frame_sequence_and_restart() {
    synthetic_native_api(SyntheticMode::ActiveCells).await;
}

#[tokio::test]
#[ignore = "requires current periodic-active native runner, PETSc and operator anatomy time budget"]
async fn native_active_cycle_frame_sequence_and_restart() {
    synthetic_native_api(SyntheticMode::ActiveCycle).await;
}

#[derive(Clone, Copy, PartialEq)]
enum SyntheticMode {
    Static,
    Transient,
    ActiveUniform,
    ActiveCells,
    ActiveCycle,
}

#[tokio::test]
#[ignore = "requires retained completed native-exam-api-evidence.json under HEART_EXAM_RESTART_ROOT; no native solver is launched"]
async fn retained_native_model_and_run_artifacts_after_restart() {
    let root = PathBuf::from(
        std::env::var_os("HEART_EXAM_RESTART_ROOT").expect("set HEART_EXAM_RESTART_ROOT"),
    );
    let evidence_path = [
        "native-exam-api-evidence.json",
        "human-cine-native-api-evidence.json",
    ]
    .into_iter()
    .map(|name| root.join(name))
    .find(|path| path.is_file())
    .expect("retained native control evidence");
    let evidence: Value = serde_json::from_slice(&fs::read(evidence_path).unwrap()).unwrap();
    let mut exams: Vec<_> = fs::read_dir(root.join("exams"))
        .unwrap()
        .filter(|e| e.as_ref().unwrap().file_type().unwrap().is_dir())
        .map(|e| e.unwrap().file_name().to_str().unwrap().to_owned())
        .collect();
    exams.sort();
    assert_eq!(exams.len(), 1);
    let id = &exams[0];
    let api = api_with_native(&root, true, None);
    let model_path = format!(
        "/v1/exams/{id}/solid-models/{}",
        evidence["model"]["model_id"].as_str().unwrap()
    );
    let model = decoded(
        api.router(),
        request("GET", &model_path, Some(TOKEN), Body::empty()),
        StatusCode::OK,
    )
    .await;
    let expected_model: Vec<(String, String)> =
        serde_json::from_value(evidence["model_artifact_hashes"].clone()).unwrap();
    assert_eq!(
        get_artifacts(&api, &format!("{model_path}/artifacts"), &model).await,
        expected_model
    );
    let run_path = format!(
        "{model_path}/runs/{}",
        evidence["run"]["run_id"].as_str().unwrap()
    );
    let run = decoded(
        api.router(),
        request("GET", &run_path, Some(TOKEN), Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(run["status"], "completed_unvalidated");
    let expected_run: Vec<(String, String)> =
        serde_json::from_value(evidence["run_artifact_hashes"].clone()).unwrap();
    assert_eq!(
        get_artifacts(&api, &format!("{run_path}/artifacts"), &run).await,
        expected_run
    );
    api.shutdown().await.unwrap();
    fs::write(root.join("restart-all-artifacts-probe.json"),serde_json::to_vec_pretty(&json!({"schema":"heart-native-model-and-run-restart-probe-v1","passed":true,"model_artifacts_verified_after_restart":expected_model.len(),"run_artifacts_verified_after_restart":expected_run.len(),"foreign_owner_not_found":true,"native_solver_launched":false,"scope":"Reopen retained completed exam without native runtime, verify owned model/run metadata and every artifact size/hash, reject foreign artifact requests; no new simulation or clinical validation."})).unwrap()).unwrap();
}

async fn synthetic_native_api(mode: SyntheticMode) {
    let transient = mode != SyntheticMode::Static;
    let active = matches!(
        mode,
        SyntheticMode::ActiveUniform | SyntheticMode::ActiveCells | SyntheticMode::ActiveCycle
    );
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
    let (mut mesh, mut setup) = fan_mesh(&surface);
    if transient {
        let mut value: Value = serde_json::from_slice(&setup).unwrap();
        value["constitutive_model"] = json!("neo_hookean_st91");
        value["dynamics"] = json!({"density_kg_m3":1000,"time_step_seconds":0.00001,"number_of_steps":12,"output_interval_steps":4,"pressure_ramp_seconds":0.00008});
        value["assumptions"] = json!([
            "Synthetic one-voxel transient numerical control; asserted stress-free reference, arbitrary material/supports, positive 1000 Pa follower-pressure ramp and reference density 1000 kg/m3. No patient or physiological validation."
        ]);
        for b in value["boundaries"].as_array_mut().unwrap() {
            if b["condition"]["type"] == "normal_traction" {
                b["condition"] = json!({"type":"follower_pressure","pressure_pa":1000});
            }
        }
        setup = serde_json::to_vec(&value).unwrap();
    }
    if active {
        let mut value: Value = serde_json::from_slice(&setup).unwrap();
        value["dynamics"]["output_interval_steps"] = json!(2);
        let fibers = if mode == SyntheticMode::ActiveCells {
            let parsed = hemo_io::vtu::read_tetrahedral(
                &mesh,
                &[],
                hemo_io::vtu::VtuLimits::default(),
                || false,
            )
            .unwrap();
            let mut array = String::from(
                "<CellData><DataArray type=\"Float64\" Name=\"API_CELL_FIBERS\" NumberOfComponents=\"3\" format=\"ascii\">",
            );
            for i in 0..parsed.cells().len() {
                array.push_str(if i % 2 == 0 { "1 0 0 " } else { "0 1 0 " });
            }
            array.push_str("</DataArray></CellData>");
            mesh = String::from_utf8(mesh)
                .unwrap()
                .replace("</Piece>", &format!("{array}</Piece>"))
                .into_bytes();
            json!({"type":"mesh_cell_data_lps","array":"API_CELL_FIBERS"})
        } else {
            json!({"type":"uniform_lps","direction":[1,0,0]})
        };
        value["active_fiber_stress"] =
            json!({"peak_second_piola_stress_pa":1000,"ramp_seconds":0.00008,"fibers":fibers});
        if mode == SyntheticMode::ActiveCycle {
            value["active_fiber_stress"]
                .as_object_mut()
                .unwrap()
                .remove("ramp_seconds");
            value["active_fiber_stress"]["cycle_period_seconds"] = json!(0.00012);
            value["dynamics"]["nonlinear_relative_tolerance"] = json!(1e-8);
        }
        value["assumptions"].as_array_mut().unwrap().push(json!("Prescribed ramped PK2 fiber stress and caller-defined laboratory directions; active numerical control without biological fiber inference or electrical activation."));
        setup = serde_json::to_vec(&value).unwrap();
    }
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
    let settings = json!({"linear_backend":if transient {"petsc-gamg"}else{"fsils"},"resource_profile":if mode==SyntheticMode::ActiveCycle {"anatomy"} else {"standard"},"acknowledge_research_only":true});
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

    assert!(run_hashes.iter().any(|(name, _)| name
        == if transient {
            "native/1-procs/result_012.vtu"
        } else {
            "native/1-procs/result_002.vtu"
        }));
    if transient {
        let saved: Vec<_> = run_hashes
            .iter()
            .filter(|(name, _)| name.starts_with("native/"))
            .map(|(name, _)| name.as_str())
            .collect();
        let expected = if active {
            vec![
                "native/1-procs/result_002.vtu",
                "native/1-procs/result_004.vtu",
                "native/1-procs/result_006.vtu",
                "native/1-procs/result_008.vtu",
                "native/1-procs/result_010.vtu",
                "native/1-procs/result_012.vtu",
            ]
        } else {
            vec![
                "native/1-procs/result_004.vtu",
                "native/1-procs/result_008.vtu",
                "native/1-procs/result_012.vtu",
            ]
        };
        assert_eq!(saved, expected);
        let report = decoded(
            api.router(),
            request(
                "GET",
                &format!("{run_path}/artifacts/displacement.json"),
                Some(TOKEN),
                Body::empty(),
            ),
            StatusCode::OK,
        )
        .await;
        assert_eq!(
            report["frames"].as_array().unwrap().len(),
            if active { 6 } else { 3 }
        );
        assert_eq!(report["time_units"], "s");
        for (frame, step) in report["frames"].as_array().unwrap().iter().zip(if active {
            vec![2, 4, 6, 8, 10, 12]
        } else {
            vec![4, 8, 12]
        }) {
            assert_eq!(frame["step"], step);
            assert!(
                frame["minimum_deformed_relative_jacobian"]
                    .as_f64()
                    .unwrap()
                    > 0.
            );
            assert!(
                frame["reference_consistent_mass_kinetic_energy_j"]
                    .as_f64()
                    .unwrap()
                    >= 0.
            );
        }
        if active {
            assert_eq!(report["fiber_binding"]["normalization_performed"], false);
            assert_eq!(report["fiber_binding"]["basis"], "LPS");
            assert_eq!(
                report["active_fiber_stress"]["peak_second_piola_stress_pa"],
                1000.
            );
            for frame in report["frames"].as_array().unwrap() {
                assert!(
                    frame["prescribed_fiber_second_piola_coefficient_pa"]
                        .as_f64()
                        .unwrap()
                        >= 0.
                );
            }
            if mode == SyntheticMode::ActiveCycle {
                let frames = report["frames"].as_array().unwrap();
                assert_eq!(
                    frames[2]["prescribed_fiber_second_piola_coefficient_pa"],
                    1000.
                );
                assert!(
                    frames.last().unwrap()["prescribed_fiber_second_piola_coefficient_pa"]
                        .as_f64()
                        .unwrap()
                        < 1e-10
                );
                let execution = decoded(
                    api.router(),
                    request(
                        "GET",
                        &format!("{run_path}/artifacts/execution.json"),
                        Some(TOKEN),
                        Body::empty(),
                    ),
                    StatusCode::OK,
                )
                .await;
                assert_eq!(execution["limits"]["cpu_seconds"], 7200);
                assert_eq!(execution["limits"]["wall_seconds"], 7500);
            }
        }
        decoded(
            api.router(),
            request(
                "GET",
                &format!("{run_path}/artifacts/native/1-procs/result_001.vtu"),
                Some(TOKEN),
                Body::empty(),
            ),
            StatusCode::NOT_FOUND,
        )
        .await;
    }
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
    let evidence = json!({"schema":"heart-native-exam-api-integration-v1","transient":transient,"active":active,"scope":"synthetic one-voxel anatomy, fixture-only centroid-fan meshing, actual native solid solver and Axum router/store, complete saved-frame hashes after restart; no patient prediction or browser appearance validation","model":model,"run":run,"model_artifact_hashes":model_hashes,"run_artifact_hashes":run_hashes,"anatomy_replacement_preserves_model_snapshot":true});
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

#[tokio::test]
#[ignore = "requires original SC-N-03 cine, audited expert mask/mesh/setup and trusted PETSc native runtime"]
async fn native_public_human_cine_small_load_api() {
    native_public_human_cine_api(HumanControl::SmallLoad).await;
}

#[tokio::test]
#[ignore = "requires SC-N-03 wall/blood labels, exact mesh/interface setup and trusted source-built interface-capable native runner"]
async fn native_public_human_cine_interface_pressure_api() {
    native_public_human_cine_api(HumanControl::InterfacePressure).await;
}

#[tokio::test]
#[ignore = "requires original SC-N-03 cine, expert wall/blood labelmap, baseline mesh/setup and trusted native/meshing runtimes"]
async fn native_public_human_cine_generated_mesh_api() {
    native_public_human_cine_api(HumanControl::GeneratedMesh).await;
}

#[tokio::test]
#[ignore = "requires pinned SC-N-03 images/mask/mesh, explicit cycle setup and long-run native runtime"]
async fn native_public_human_cine_prescribed_cycle_api() {
    native_public_human_cine_api(HumanControl::UniformCycle).await;
}

#[derive(Clone, Copy, PartialEq)]
enum HumanControl {
    SmallLoad,
    InterfacePressure,
    GeneratedMesh,
    UniformCycle,
    ProposedFiberRamp,
}

#[tokio::test]
#[ignore = "requires pinned SC-N-03 data, an audited proposed fiber mesh/receipt, explicit setup and trusted native runtime"]
async fn native_public_human_cine_proposed_fiber_field_api() {
    native_public_human_cine_api(HumanControl::ProposedFiberRamp).await;
}

async fn native_public_human_cine_api(mode: HumanControl) {
    let interfaces = mode != HumanControl::SmallLoad;
    let generate = mode == HumanControl::GeneratedMesh;
    let cycle = mode == HumanControl::UniformCycle;
    let proposed = mode == HumanControl::ProposedFiberRamp;
    let env_path =
        |key| PathBuf::from(std::env::var_os(key).unwrap_or_else(|| panic!("set {key}")));
    let root = env_path("HEART_EXAM_API_OUTPUT");
    assert!(!root.exists());
    fs::create_dir(&root).unwrap();
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        fs::set_permissions(&root, fs::Permissions::from_mode(0o700)).unwrap();
    }
    let native =
        hemo_exams::solid::NativeRuntime::load(env_path("HEART_EXAM_NATIVE_CONFIG")).unwrap();
    let meshing = generate.then(|| {
        hemo_exams::meshing::MeshingRuntime::load(env_path("HEART_EXAM_MESH_CONFIG")).unwrap()
    });
    let api = api_with_runtimes(&root, true, Some(native), meshing);
    let mut files: Vec<_> = fs::read_dir(env_path("HEART_SUNNYBROOK_CASE"))
        .unwrap()
        .map(|p| p.unwrap().path())
        .filter(|p| p.extension().is_some_and(|e| e == "dcm"))
        .collect();
    files.sort();
    assert_eq!(files.len(), 400);
    let images: Vec<_> = files.iter().map(|p| fs::read(p).unwrap()).collect();
    let mut hashes: Vec<_> = images.iter().map(Sha256::digest).collect();
    hashes.sort_unstable();
    let mut source_hash = Sha256::new();
    source_hash.update(b"heart-dicom-content-set-v1\0");
    source_hash.update(400u64.to_le_bytes());
    for h in hashes {
        source_hash.update(h);
    }
    assert_eq!(
        format!("{:x}", source_hash.finalize()),
        "bc73a22da146a0ad572e7d4b425f979333ff3b3939abac494a9c3708a470f392"
    );
    let mask = fs::read(env_path("HEART_SUNNYBROOK_LABELMAP")).unwrap();
    let mesh = fs::read(env_path("HEART_SUNNYBROOK_MESH")).unwrap();
    let setup = fs::read(env_path("HEART_SUNNYBROOK_SETUP")).unwrap();
    let proposal: Option<Value> = proposed.then(|| {
        serde_json::from_slice(&fs::read(env_path("HEART_FIBER_PROPOSAL_RECEIPT")).unwrap())
            .unwrap()
    });
    if let Some(p) = &proposal {
        assert_eq!(
            p["original_source_vtu_sha256"],
            "ba0b85a4a726e194a1730c978e13ead4d37222e4ba77b1e81fa09a4285a4cddb"
        );
        assert_eq!(
            p["source_positions_and_connectivity_bitwise_unchanged"],
            true
        );
        assert_eq!(p["passed"], true);
    }
    for (data, expected) in [
        (
            &mask,
            if interfaces {
                "5c8b40c856be29c968d0c756891f1580683b4f28a1ce7228e10d40263ac37426"
            } else {
                "231597d903224d5d0ba80a8c0bff05301dd8675b3e17edc5d47611062554079c"
            },
        ),
        (
            &mesh,
            if let Some(p) = &proposal {
                p["annotated_mesh_sha256"].as_str().unwrap()
            } else {
                "ba0b85a4a726e194a1730c978e13ead4d37222e4ba77b1e81fa09a4285a4cddb"
            },
        ),
        (
            &setup,
            if proposed {
                include_str!("../../../../examples/native-solid/mr-myocardium-proposed-fiber-ramp-setup.sha256").trim()
            } else if interfaces {
                if cycle {
                    include_str!(
                        "../../../../examples/native-solid/mr-myocardium-active-cycle-setup.sha256"
                    )
                    .trim()
                } else {
                    "7db11f5dbce3263c1d385da49fd775bb897605cf48ec67cba711023ae07d8b3c"
                }
            } else {
                "b1f09d172827b671c2a490dcfd3719bcc81ca215df03625fb9584f7363beb03b"
            },
        ),
    ] {
        assert_eq!(format!("{:x}", Sha256::digest(data)), expected);
    }
    let exam=decoded(api.router(),upload_source(&images,json!({"kind":"public_research","reference":"Sunnybrook SC-N-03 original human cine; explicit nominal-cycle association; small-load research control only","license":"CC0-1.0","cine_grouping":"nominal_cardiac_cycle_bins"})),StatusCode::CREATED).await;
    let id = exam["exam_id"].as_str().unwrap();
    let group = exam["series"]
        .as_array()
        .unwrap()
        .iter()
        .find(|g| g["cardiac_phase"]["index"] == 20)
        .unwrap();
    let series = group["series_id"].as_str().unwrap();
    decoded(api.router(),super::anatomy::anatomy_request_source(id,series,&mask,1,json!({"kind":"public_research","reference":"Publisher expert manual phase-20 contours; one-based pixels, explicit included edges; all acquired planes retained; missing contour pairs explicitly background. Numerical fixture review, not independent anatomical or medical validation.","license":"CC0-1.0"})),StatusCode::ACCEPTED).await;
    let ready = super::anatomy::wait(&api, id).await;
    let a = &ready["anatomy"];
    assert_eq!(a["status"], "ready");
    assert_eq!(a["review"], "pending");
    assert_eq!(a["cardiac_phase"], group["cardiac_phase"]);
    let revision = a["anatomy_id"].as_str().unwrap();
    decoded(
        api.router(),
        model_request(id, revision, &mesh, &setup),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    // Attest only the explicitly documented public research fixture checks.
    // This exercises the caller gate; it does not represent independent clinical review.
    let reviewed=decoded(api.router(),super::anatomy::json_request("PUT",&format!("/v1/exams/{id}/anatomy/{revision}/review"),json!({"geometry_checked":true,"anatomical_label_checked":true,"limitations_acknowledged":true}),TOKEN),StatusCode::OK).await;
    assert_eq!(reviewed["anatomy"]["review"], "caller_attested");
    let generated_mesh = if generate {
        let request = super::meshing::mesh_request(id, revision);
        let m = decoded(api.router(), request, StatusCode::ACCEPTED).await;
        let path = format!("/v1/exams/{id}/meshes/{}", m["mesh_id"].as_str().unwrap());
        let m = wait(&api, &path, "status", &["processing", "cancel_requested"]).await;
        assert_eq!(m["status"], "ready", "{m}");
        get_artifacts(&api, &format!("{path}/artifacts"), &m).await;
        let info = m["artifacts"]
            .as_array()
            .unwrap()
            .iter()
            .find(|i| i["artifact"] == "mesh.vtu")
            .unwrap();
        assert_eq!(info["sha256"], format!("{:x}", Sha256::digest(&mesh)));
        Some(m)
    } else {
        None
    };
    let model_upload = if let Some(m) = &generated_mesh {
        super::meshing::owned_model_request(id, revision, m["mesh_id"].as_str().unwrap(), &setup)
    } else {
        model_request(id, revision, &mesh, &setup)
    };
    let model = decoded(api.router(), model_upload, StatusCode::ACCEPTED).await;
    let model_id = model["model_id"].as_str().unwrap();
    let model_path = format!("/v1/exams/{id}/solid-models/{model_id}");
    let model = wait(
        &api,
        &model_path,
        "status",
        &["preparing", "cancel_requested"],
    )
    .await;
    assert_eq!(model["status"], "ready", "{model}");
    let model_hashes = get_artifacts(&api, &format!("{model_path}/artifacts"), &model).await;
    if let Some(m) = &generated_mesh {
        assert_eq!(model["source_mesh_id"], m["mesh_id"]);
    }
    for name in ["anatomy.json", "review.json", "preparation.json"] {
        let response = api
            .router()
            .oneshot(request(
                "GET",
                &format!("{model_path}/artifacts/{name}"),
                Some(TOKEN),
                Body::empty(),
            ))
            .await
            .unwrap();
        let value: Value =
            serde_json::from_slice(&to_bytes(response.into_body(), 10_000_000).await.unwrap())
                .unwrap();
        let context = if name == "preparation.json" {
            &value["anatomy_context"]
        } else {
            &value
        };
        assert_eq!(context["cine_grouping"], "nominal_cardiac_cycle_bins");
        assert_eq!(context["cardiac_phase"], group["cardiac_phase"]);
        if interfaces {
            if name == "review.json" {
                assert!(
                    context["summary"]["surface_interfaces"]["regions"]
                        .as_array()
                        .unwrap()
                        .iter()
                        .any(|v| v["adjacent_label"] == 2)
                );
            } else {
                assert_eq!(
                    context["surface_interfaces"]["schema"],
                    "heart-labelmap-surface-interfaces-v1"
                );
            }
            if name == "preparation.json" {
                assert_eq!(
                    value["boundary_selections"][1]["selector"],
                    json!({"type":"surface_interface","adjacent_label":2})
                );
            }
        }
    }
    let run=decoded(api.router(),super::anatomy::json_request("POST",&format!("{model_path}/runs"),json!({"linear_backend":if cycle || proposed {"petsc-gamg"}else{"petsc-ilu"},"resource_profile":"anatomy","acknowledge_research_only":true}),TOKEN),StatusCode::ACCEPTED).await;
    let run_id = run["run_id"].as_str().unwrap();
    let run_path = format!("{model_path}/runs/{run_id}");
    let run = tokio::time::timeout(Duration::from_secs(if cycle { 7600 } else { 720 }), async {
        loop {
            let value = decoded(
                api.router(),
                request("GET", &run_path, Some(TOKEN), Body::empty()),
                StatusCode::OK,
            )
            .await;
            if ![Some("running"), Some("cancel_requested")].contains(&value["status"].as_str()) {
                break value;
            }
            tokio::time::sleep(Duration::from_millis(100)).await;
        }
    })
    .await
    .unwrap();
    assert_eq!(run["status"], "completed_unvalidated", "{run}");
    assert_eq!(run["physical_validation"], "not_evaluated");
    assert_eq!(run["clinical_validation"], false);
    assert_eq!(run["gpu_numerical_execution_verified"], false);
    let run_hashes = get_artifacts(&api, &format!("{run_path}/artifacts"), &run).await;
    if cycle {
        let receipt = decoded(
            api.router(),
            request(
                "GET",
                &format!("{run_path}/artifacts/execution.json"),
                Some(TOKEN),
                Body::empty(),
            ),
            StatusCode::OK,
        )
        .await;
        assert_eq!(receipt["nonlinear_stopping"]["status"], "converged");
        assert_eq!(receipt["dynamics"]["number_of_steps"], 100);
        assert_eq!(receipt["limits"]["cpu_seconds"], 7200);
        assert_eq!(receipt["limits"]["wall_seconds"], 7500);
        let frames = receipt["results"].as_array().unwrap();
        assert_eq!(frames.len(), 50);
        assert!(
            (frames[24]["prescribed_fiber_second_piola_coefficient_pa"]
                .as_f64()
                .unwrap()
                - 1000.)
                .abs()
                < 1e-10
        );
        assert!(
            frames.last().unwrap()["prescribed_fiber_second_piola_coefficient_pa"]
                .as_f64()
                .unwrap()
                < 1e-10
        );
        assert!((frames.last().unwrap()["time_seconds"].as_f64().unwrap() - 1.).abs() < 1e-12);
    }
    assert!(
        run_hashes
            .iter()
            .any(|(name, _)| name == "native/1-procs/result_002.vtu")
    );
    api.shutdown().await.unwrap();
    drop(api);
    let recovered = api_with_native(&root, true, None);
    let retained_model = decoded(
        recovered.router(),
        request("GET", &model_path, Some(TOKEN), Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(
        get_artifacts(
            &recovered,
            &format!("{model_path}/artifacts"),
            &retained_model
        )
        .await,
        model_hashes
    );
    let retained = decoded(
        recovered.router(),
        request("GET", &run_path, Some(TOKEN), Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(retained["status"], "completed_unvalidated");
    assert_eq!(
        get_artifacts(&recovered, &format!("{run_path}/artifacts"), &retained).await,
        run_hashes
    );
    if let Some(m) = &generated_mesh {
        let path = format!("/v1/exams/{id}/meshes/{}", m["mesh_id"].as_str().unwrap());
        let retained = decoded(
            recovered.router(),
            request("GET", &path, Some(TOKEN), Body::empty()),
            StatusCode::OK,
        )
        .await;
        assert_eq!(retained["status"], "ready");
        get_artifacts(&recovered, &format!("{path}/artifacts"), &retained).await;
        decoded(
            recovered.router(),
            request("DELETE", &path, Some(TOKEN), Body::empty()),
            StatusCode::OK,
        )
        .await;
        let retained_model = decoded(
            recovered.router(),
            request("GET", &model_path, Some(TOKEN), Body::empty()),
            StatusCode::OK,
        )
        .await;
        assert_eq!(
            get_artifacts(
                &recovered,
                &format!("{model_path}/artifacts"),
                &retained_model
            )
            .await,
            model_hashes
        );
    }
    let evidence = json!({"proposed_fiber_field":proposed,"fiber_proposal":proposal,"prescribed_cycle":cycle,"generated_mesh":generated_mesh,"generated_mesh_deleted_after_recovery_preserves_model":generate,"schema":"heart-public-human-cine-native-api-v1","scope":"Original human cine to explicit nominal phase, supplied expert-contour raster, exact external mesh, caller research-fixture attestation, arbitrary small-load native control and owned artifacts/recovery; no independent anatomical/medical or browser/network acceptance.","source_case":"SC-N-03","source_images":400,"selected_phase_images":20,"cardiac_phase":group["cardiac_phase"],"cine_grouping":"nominal_cardiac_cycle_bins","model":model,"run":run,"model_artifact_hashes":model_hashes,"run_artifact_hashes":run_hashes,"timing_context_in_immutable_snapshots_pass":true,"interface_pressure_selected":interfaces,"owner_artifacts_and_restart_recovery_pass":true,"review":"caller_attested_research_fixture","independent_anatomical_review":false,"clinical_validation":false});
    fs::write(
        root.join("human-cine-native-api-evidence.json"),
        serde_json::to_vec_pretty(&evidence).unwrap(),
    )
    .unwrap();
}
