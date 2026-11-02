#![cfg(target_os = "linux")]
use hemo_exams::{
    Error, ExamStore, Options, Source, SourceKind,
    anatomy::{Import, Structure},
    meshing::{Input, MeshingRuntime, MeshingRuntimeConfig, Status},
};
use std::{
    fs,
    path::{Path, PathBuf},
};
use uuid::Uuid;
use zeroize::Zeroizing;
fn source() -> Source {
    Source {
        kind: SourceKind::Synthetic,
        reference: None,
        license: None,
    }
}
fn script(path: &Path, text: &str) {
    use std::os::unix::fs::PermissionsExt;
    fs::write(path, text).unwrap();
    fs::set_permissions(path, fs::Permissions::from_mode(0o700)).unwrap();
}
fn fixture(root: &Path, runner: PathBuf, mesher: PathBuf) -> (ExamStore, Uuid, Uuid, Uuid) {
    let runtime = MeshingRuntime::new(MeshingRuntimeConfig { runner, mesher }).unwrap();
    let store = ExamStore::open(root.join("exams"), Options::default())
        .unwrap()
        .with_meshing_runtime(runtime)
        .unwrap();
    let owner = Uuid::new_v4();
    let images = hemo_viewer::demo::demo_images();
    let refs: Vec<_> = images.iter().map(Vec::as_slice).collect();
    let e = store.create(owner, source(), &refs).unwrap();
    let mut mask=b"NRRD0005\ntype: uchar\ndimension: 3\nspace: left-posterior-superior\nsizes: 32 32 24\nspace directions: (1,0,0) (0,1,0) (0,0,1)\nspace units: \"mm\" \"mm\" \"mm\"\nencoding: raw\nspace origin: (0,0,0)\n\n".to_vec();
    let mut values = vec![0u8; 32 * 32 * 24];
    values[15 + 32 * (15 + 32 * 12)] = 1;
    mask.extend(values);
    let (e, j) = store
        .start_anatomy(
            e.exam_id,
            owner,
            Import {
                series_id: e.series[0].series_id.clone(),
                label: 1,
                scale_to_m: 0.001,
                structure: Structure::Other,
                source: source(),
            },
            Zeroizing::new(mask),
        )
        .unwrap();
    let anatomy = e.anatomy.unwrap().anatomy_id;
    j.run();
    (store, owner, e.exam_id, anatomy)
}
#[test]
fn independent_runtime_review_ownership_cancellation_and_recovery() {
    let root = tempfile::tempdir().unwrap();
    let runner = root.path().join("runner");
    script(&runner, "#!/bin/sh\nexit 1\n");
    let (store, owner, exam, a) = fixture(root.path(), runner, "/bin/true".into());
    assert!(store.meshing_enabled());
    assert!(!store.native_enabled());
    assert!(matches!(
        store.start_mesh(exam, Uuid::new_v4(), Input { anatomy_id: a }),
        Err(Error::NotFound)
    ));
    assert!(matches!(
        store.start_mesh(exam, owner, Input { anatomy_id: a }),
        Err(Error::Invalid(_))
    ));
    store
        .review_anatomy(exam, owner, a, true, true, true)
        .unwrap();
    let (m, job) = store
        .start_mesh(exam, owner, Input { anatomy_id: a })
        .unwrap();
    assert!(matches!(store.delete(exam, owner), Err(Error::Busy)));
    assert!(matches!(
        store.delete_mesh(exam, owner, m.mesh_id),
        Err(Error::Busy)
    ));
    store.cancel(exam, owner).unwrap();
    assert_eq!(
        store.mesh(exam, owner, m.mesh_id).unwrap().status,
        Status::Processing
    );
    assert_eq!(
        store.cancel_mesh(exam, owner, m.mesh_id).unwrap().status,
        Status::CancelRequested
    );
    drop(job);
    assert_eq!(
        store.mesh(exam, owner, m.mesh_id).unwrap().status,
        Status::Cancelled
    );
    let (n, job) = store
        .start_mesh(exam, owner, Input { anatomy_id: a })
        .unwrap();
    drop(job);
    assert_eq!(
        store.mesh(exam, owner, n.mesh_id).unwrap().status,
        Status::Failed
    );
    drop(store);
    let path = root
        .path()
        .join("exams")
        .join(exam.to_string())
        .join("exam.json");
    let mut record: serde_json::Value = serde_json::from_slice(&fs::read(&path).unwrap()).unwrap();
    record["exam"]["meshes"][1]["status"] = "processing".into();
    record["exam"]["meshes"][1]["failure"] = serde_json::Value::Null;
    fs::write(path, serde_json::to_vec(&record).unwrap()).unwrap();
    let store = ExamStore::open(root.path().join("exams"), Options::default()).unwrap();
    let n = store.mesh(exam, owner, n.mesh_id).unwrap();
    assert_eq!(n.status, Status::Failed);
    assert_eq!(serde_json::to_value(n.failure).unwrap(), "interrupted");
    assert!(n.artifacts.is_empty());
    assert!(
        store
            .mesh_artifact(exam, owner, n.mesh_id, "mesh.vtu")
            .is_err()
    );
    store.delete_mesh(exam, owner, n.mesh_id).unwrap();
}
#[test]
fn changed_runner_and_invalid_native_output_are_not_ready() {
    let root = tempfile::tempdir().unwrap();
    let runner = root.path().join("runner");
    script(&runner, "#!/bin/sh\nexit 0\n");
    let (store, owner, exam, a) = fixture(root.path(), runner.clone(), "/bin/true".into());
    store
        .review_anatomy(exam, owner, a, true, true, true)
        .unwrap();
    let (m, job) = store
        .start_mesh(exam, owner, Input { anatomy_id: a })
        .unwrap();
    job.run();
    let m = store.mesh(exam, owner, m.mesh_id).unwrap();
    assert_eq!(m.status, Status::Failed);
    assert!(m.artifacts.iter().any(|a| a.artifact == "driver.log"));
    assert!(!m.artifacts.iter().any(|a| a.artifact == "mesh.vtu"));
    let (n, job) = store
        .start_mesh(exam, owner, Input { anatomy_id: a })
        .unwrap();
    script(&runner, "#!/bin/sh\nexit 9\n");
    job.run();
    let n = store.mesh(exam, owner, n.mesh_id).unwrap();
    assert_eq!(n.status, Status::Failed);
    assert_eq!(serde_json::to_value(n.failure).unwrap(), "runtime_changed");
}
#[test]
fn legacy_exam_without_meshes_still_opens() {
    let root = tempfile::tempdir().unwrap();
    let (store, owner, exam, _) = fixture(root.path(), "/bin/true".into(), "/bin/true".into());
    drop(store);
    let path = root
        .path()
        .join("exams")
        .join(exam.to_string())
        .join("exam.json");
    let mut record: serde_json::Value = serde_json::from_slice(&fs::read(&path).unwrap()).unwrap();
    record["exam"].as_object_mut().unwrap().remove("meshes");
    fs::write(path, serde_json::to_vec(&record).unwrap()).unwrap();
    let store = ExamStore::open(root.path().join("exams"), Options::default()).unwrap();
    assert!(store.get(exam, owner).unwrap().meshes.is_empty());
}
#[test]
#[ignore = "requires current HEART_MESH_RUNNER; exercises actual nested native-child cancellation"]
fn cancellation_kills_the_nested_mesher() {
    let root = tempfile::tempdir().unwrap();
    let mesher = root.path().join("slow mesher");
    script(
        &mesher,
        "#!/bin/sh\necho $$ > mesher.pid\nexec /bin/sleep 30\n",
    );
    let runner = std::env::var_os("HEART_MESH_RUNNER").expect("set HEART_MESH_RUNNER");
    let (store, owner, exam, a) = fixture(root.path(), runner.into(), mesher);
    store
        .review_anatomy(exam, owner, a, true, true, true)
        .unwrap();
    let (m, job) = store
        .start_mesh(exam, owner, Input { anatomy_id: a })
        .unwrap();
    let pid_file = root
        .path()
        .join("exams")
        .join(exam.to_string())
        .join(format!("mesh-{}", m.mesh_id))
        .join("output/mesher.pid");
    let work = std::thread::spawn(move || job.run());
    let start = std::time::Instant::now();
    while !pid_file.exists() {
        assert!(start.elapsed().as_secs() < 10);
        std::thread::sleep(std::time::Duration::from_millis(10));
    }
    let pid = fs::read_to_string(pid_file).unwrap();
    store.cancel_mesh(exam, owner, m.mesh_id).unwrap();
    work.join().unwrap();
    assert_eq!(
        store.mesh(exam, owner, m.mesh_id).unwrap().status,
        Status::Cancelled
    );
    let status = PathBuf::from(format!("/proc/{}/status", pid.trim()));
    let start = std::time::Instant::now();
    loop {
        let text = fs::read_to_string(&status).unwrap_or_default();
        if text.is_empty()
            || text
                .lines()
                .any(|l| l.starts_with("State:") && l.contains('Z'))
        {
            break;
        }
        assert!(
            start.elapsed().as_secs() < 2,
            "nested mesher survived cancellation"
        );
        std::thread::sleep(std::time::Duration::from_millis(10));
    }
}
