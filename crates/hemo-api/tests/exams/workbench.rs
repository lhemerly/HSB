use super::*;
#[tokio::test]
async fn study_list_is_owned_and_contains_summaries_only() {
    let d = tempfile::tempdir().unwrap();
    let api = api(d.path(), true);
    decoded(
        api.router(),
        request("GET", "/v1/exams", None, Body::empty()),
        StatusCode::UNAUTHORIZED,
    )
    .await;
    let exam = decoded(
        api.router(),
        upload(&hemo_viewer::demo::demo_images()),
        StatusCode::CREATED,
    )
    .await;
    let own = decoded(
        api.router(),
        request("GET", "/v1/exams", Some(TOKEN), Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(own.as_array().unwrap().len(), 1);
    assert_eq!(own[0]["exam_id"], exam["exam_id"]);
    assert!(own[0].get("source_sha256").is_none());
    assert!(own[0].get("solid_models").is_none());
    let foreign = decoded(
        api.router(),
        request("GET", "/v1/exams", Some(FOREIGN), Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(foreign, json!([]));
}
#[tokio::test]
async fn workbench_assets_have_correct_types_and_distinct_page_nonces() {
    let d = tempfile::tempdir().unwrap();
    let api = api(d.path(), true);
    let mut nonces = Vec::new();
    for _ in 0..2 {
        let result = api
            .router()
            .oneshot(request("GET", "/workbench", None, Body::empty()))
            .await
            .unwrap();
        assert_eq!(result.status(), StatusCode::OK);
        assert_eq!(result.headers()["content-type"], "text/html; charset=utf-8");
        assert_eq!(result.headers()["cache-control"], "no-store");
        assert_eq!(result.headers()["referrer-policy"], "no-referrer");
        let csp = result.headers()["content-security-policy"]
            .to_str()
            .unwrap()
            .to_owned();
        let html = String::from_utf8(
            to_bytes(result.into_body(), 1_000_000)
                .await
                .unwrap()
                .to_vec(),
        )
        .unwrap();
        let nonce = html
            .split("data-frame-nonce=\"")
            .nth(1)
            .unwrap()
            .split('"')
            .next()
            .unwrap();
        assert_eq!(nonce.len(), 64);
        assert!(csp.contains(&format!("'nonce-{nonce}'")));
        assert!(csp.contains("frame-ancestors 'none'"));
        assert!(html.contains("sandbox=\"allow-scripts allow-downloads\""));
        assert!(!html.contains("allow-same-origin"));
        assert!(!html.contains("__FRAME_NONCE__"));
        nonces.push(nonce.to_owned());
    }
    assert_ne!(nonces[0], nonces[1]);
    for (path, media) in [
        ("/workbench/app.js", "text/javascript; charset=utf-8"),
        ("/workbench/client.mjs", "text/javascript; charset=utf-8"),
        ("/workbench/style.css", "text/css; charset=utf-8"),
    ] {
        let r = api
            .router()
            .oneshot(request("GET", path, None, Body::empty()))
            .await
            .unwrap();
        assert_eq!(r.status(), StatusCode::OK);
        assert_eq!(r.headers()["content-type"], media);
        assert_eq!(r.headers()["x-content-type-options"], "nosniff");
        assert!(!to_bytes(r.into_body(), 1_000_000).await.unwrap().is_empty());
    }
}

#[tokio::test]
#[ignore = "requires Node22 and a trusted native runtime via HEART_EXAM_NATIVE_CONFIG"]
async fn actual_workbench_client_runs_against_owned_router_and_native_solver() {
    use std::{
        fs,
        io::{BufRead, BufReader, Write},
        process::{Command, Stdio},
        sync::mpsc,
        time::Instant,
    };
    #[derive(serde::Deserialize)]
    struct Message {
        kind: String,
        id: Option<u64>,
        path: Option<String>,
        method: Option<String>,
        headers: Option<Vec<(String, String)>>,
        body: Option<Vec<u8>>,
        evidence: Option<Value>,
        surface: Option<Vec<u8>>,
    }
    let temporary = tempfile::tempdir().unwrap();
    let root = std::env::var_os("HEART_WORKBENCH_OUTPUT")
        .map(std::path::PathBuf::from)
        .unwrap_or_else(|| temporary.path().to_path_buf());
    fs::create_dir_all(root.join("fixtures")).unwrap();
    for (i, bytes) in hemo_viewer::demo::demo_images().iter().enumerate() {
        fs::write(root.join("fixtures").join(format!("{i:04}.dcm")), bytes).unwrap();
    }
    let mut mask=b"NRRD0005\ntype: uchar\ndimension: 3\nspace: left-posterior-superior\nsizes: 32 32 24\nspace directions: (1,0,0) (0,1,0) (0,0,1)\nspace units: \"mm\" \"mm\" \"mm\"\nencoding: raw\nspace origin: (0,0,0)\n\n".to_vec();
    let mut values = vec![0u8; 32 * 32 * 24];
    values[15 + 32 * (15 + 32 * 12)] = 1;
    mask.extend(values);
    fs::write(root.join("fixtures/mask.nrrd"), mask).unwrap();
    let native = hemo_exams::solid::NativeRuntime::load(
        std::env::var_os("HEART_EXAM_NATIVE_CONFIG").expect("set HEART_EXAM_NATIVE_CONFIG"),
    )
    .unwrap();
    let meshing = std::env::var_os("HEART_EXAM_MESH_CONFIG")
        .map(|p| hemo_exams::meshing::MeshingRuntime::load(p).unwrap());
    let api = api_with_runtimes(&root, true, Some(native), meshing);
    let script = std::path::Path::new(env!("CARGO_MANIFEST_DIR"))
        .join("../../scripts/check_workbench_native_protocol.mjs");
    let mut child = Command::new("node")
        .arg(script)
        .arg(&root)
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::inherit())
        .spawn()
        .unwrap();
    let mut input = child.stdin.take().unwrap();
    let output = child.stdout.take().unwrap();
    let (tx, rx) = mpsc::channel();
    let reader = std::thread::spawn(move || {
        for line in BufReader::new(output).lines() {
            if tx.send(line).is_err() {
                break;
            }
        }
    });
    let start = Instant::now();
    let mut evidence = None;
    loop {
        if start.elapsed() > Duration::from_secs(180) {
            let _ = child.kill();
            let _ = child.wait();
            panic!("owned client/native integration deadline");
        }
        let line = match rx.try_recv() {
            Ok(line) => line.unwrap(),
            Err(mpsc::TryRecvError::Empty) => {
                tokio::time::sleep(Duration::from_millis(5)).await;
                continue;
            }
            Err(mpsc::TryRecvError::Disconnected) => break,
        };
        assert!(line.len() <= 16_000_000);
        let message: Message = serde_json::from_str(&line).unwrap();
        if message.kind == "done" {
            evidence = message.evidence;
            continue;
        }
        if message.kind == "setup_fixture" {
            let setup = super::solid::plane_setup(&message.surface.unwrap());
            let bytes = serde_json::to_vec(
                &json!({"setup":serde_json::from_slice::<Value>(&setup).unwrap()}),
            )
            .unwrap();
            let result = json!({"id":message.id.unwrap(),"status":200,"headers":[["content-type","application/json"]],"body":bytes});
            serde_json::to_writer(&mut input, &result).unwrap();
            input.write_all(b"\n").unwrap();
            input.flush().unwrap();
            continue;
        }
        if message.kind == "mesh_fixture" {
            let (mesh, setup) = super::solid::fan_mesh(&message.surface.unwrap());
            let bytes = serde_json::to_vec(
                &json!({"mesh":mesh,"setup":serde_json::from_slice::<Value>(&setup).unwrap()}),
            )
            .unwrap();
            let result = json!({"id":message.id.unwrap(),"status":200,"headers":[["content-type","application/json"]],"body":bytes});
            serde_json::to_writer(&mut input, &result).unwrap();
            input.write_all(b"\n").unwrap();
            input.flush().unwrap();
            continue;
        }
        assert_eq!(message.kind, "request");
        let path = message.path.unwrap();
        assert!(path.starts_with("/v1/") || path.starts_with("/workbench/"));
        let mut builder = Request::builder()
            .method(message.method.unwrap().as_str())
            .uri(&path);
        for (k, v) in message.headers.unwrap() {
            builder = builder.header(k, v);
        }
        let response = api
            .router()
            .oneshot(builder.body(Body::from(message.body.unwrap())).unwrap())
            .await
            .unwrap();
        let status = response.status().as_u16();
        let headers: Vec<_> = response
            .headers()
            .iter()
            .map(|(k, v)| (k.as_str().to_owned(), v.to_str().unwrap().to_owned()))
            .collect();
        let bytes = to_bytes(response.into_body(), 8_000_000).await.unwrap();
        let result = json!({"id":message.id.unwrap(),"status":status,"headers":headers,"body":bytes.to_vec()});
        serde_json::to_writer(&mut input, &result).unwrap();
        input.write_all(b"\n").unwrap();
        input.flush().unwrap();
    }
    reader.join().unwrap();
    assert!(child.wait().unwrap().success());
    let evidence = evidence.expect("client evidence");
    assert_eq!(evidence["native_run"]["status"], "completed_unvalidated");
    fs::write(
        root.join("workbench-native-protocol.json"),
        serde_json::to_vec_pretty(&evidence).unwrap(),
    )
    .unwrap();
    api.shutdown().await.unwrap();
}
