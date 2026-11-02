#![cfg(target_os = "linux")]
use hemo_exams::{
    Error, ExamStore, Options, Source, SourceKind,
    anatomy::{Import, Structure},
    solid::{ModelStatus, NativeRuntime, NativeRuntimeConfig},
};
use std::{fs, path::Path};
use uuid::Uuid;
use zeroize::Zeroizing;

fn source() -> Source {
    Source {
        kind: SourceKind::Synthetic,
        reference: None,
        license: None,
    }
}
fn fixture(root: &Path, script: &str) -> (ExamStore, Uuid, hemo_exams::Exam, std::path::PathBuf) {
    let runner = root.join("runner with spaces");
    fs::write(&runner, script).unwrap();
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        fs::set_permissions(&runner, fs::Permissions::from_mode(0o700)).unwrap();
    }
    let build = root.join("build.json");
    fs::write(&build, b"{}").unwrap();
    let native = NativeRuntime::new(NativeRuntimeConfig {
        anatomy_time_budget: None,
        runner: runner.clone(),
        solver: "/bin/true".into(),
        build_record: build,
        runtime_prefix: root.into(),
        library_directories: vec![root.into()],
    })
    .unwrap();
    let store = ExamStore::open(root.join("exams"), Options::default())
        .unwrap()
        .with_native_runtime(native)
        .unwrap();
    let owner = Uuid::new_v4();
    let images = hemo_viewer::demo::demo_images();
    let refs: Vec<_> = images.iter().map(Vec::as_slice).collect();
    let exam = store.create(owner, source(), &refs).unwrap();
    let mut map=b"NRRD0005\ntype: uchar\ndimension: 3\nspace: left-posterior-superior\nsizes: 32 32 24\nspace directions: (1,0,0) (0,1,0) (0,0,1)\nspace units: \"mm\" \"mm\" \"mm\"\nencoding: raw\nspace origin: (0,0,0)\n\n".to_vec();
    let mut values = vec![0u8; 32 * 32 * 24];
    values[15 + 32 * (15 + 32 * 12)] = 1;
    map.extend(values);
    let (_, job) = store
        .start_anatomy(
            exam.exam_id,
            owner,
            Import {
                series_id: exam.series[0].series_id.clone(),
                label: 1,
                scale_to_m: 0.001,
                structure: Structure::Other,
                source: source(),
            },
            Zeroizing::new(map),
        )
        .unwrap();
    job.run();
    let exam = store.get(exam.exam_id, owner).unwrap();
    (store, owner, exam, runner)
}
fn start(
    store: &ExamStore,
    owner: Uuid,
    exam: &hemo_exams::Exam,
) -> hemo_exams::Result<(hemo_exams::solid::Model, hemo_exams::solid::SolidJob)> {
    store.start_solid_model(
        exam.exam_id,
        owner,
        exam.anatomy.as_ref().unwrap().anatomy_id,
        Zeroizing::new(b"not-a-mesh".to_vec()),
        Zeroizing::new(b"{}".to_vec()),
    )
}
#[test]
fn admission_dropped_jobs_ownership_and_runtime_identity() {
    let d = tempfile::tempdir().unwrap();
    let (store, owner, exam, runner) = fixture(d.path(), "#!/bin/sh\nexit 1\n");
    let id = exam.exam_id;
    let a = exam.anatomy.as_ref().unwrap().anatomy_id;
    assert!(matches!(
        start(&store, Uuid::new_v4(), &exam),
        Err(Error::NotFound)
    ));
    assert!(matches!(
        start(&store, owner, &exam),
        Err(Error::Invalid(_))
    ));
    store
        .review_anatomy(id, owner, a, true, true, true)
        .unwrap();
    let (m, job) = start(&store, owner, &exam).unwrap();
    assert!(matches!(store.delete(id, owner), Err(Error::Busy)));
    assert!(matches!(
        store.delete_solid_model(id, owner, m.model_id),
        Err(Error::Busy)
    ));
    assert!(matches!(
        store.solid_model(id, Uuid::new_v4(), m.model_id),
        Err(Error::NotFound)
    ));
    drop(job);
    assert_eq!(
        store.solid_model(id, owner, m.model_id).unwrap().status,
        ModelStatus::Failed
    );
    let (m, job) = start(&store, owner, &exam).unwrap();
    fs::write(runner, b"#!/bin/sh\nexit 2\n").unwrap();
    job.run();
    let failed = store.solid_model(id, owner, m.model_id).unwrap();
    assert_eq!(failed.status, ModelStatus::Failed);
    assert!(matches!(
        failed.failure,
        Some(hemo_exams::solid::Failure::RuntimeChanged)
    ));
    let (snapshot, _) = store
        .solid_artifact(id, owner, m.model_id, None, "anatomy.json")
        .unwrap();
    let report: serde_json::Value = serde_json::from_slice(&snapshot).unwrap();
    assert_eq!(report["exam_id"], id.to_string());
    assert_eq!(report["anatomy_id"], a.to_string());
    assert!(matches!(
        store.solid_artifact(id, owner, m.model_id, None, "../exam.json"),
        Err(Error::NotFound)
    ));
    drop(store);
    let store = ExamStore::open(d.path().join("exams"), Options::default()).unwrap();
    assert!(!store.native_enabled());
    assert!(matches!(
        start(&store, owner, &exam),
        Err(Error::NativeUnavailable)
    ));
    store.delete_solid_model(id, owner, m.model_id).unwrap();
    assert!(
        !d.path()
            .join("exams")
            .join(id.to_string())
            .join(format!("solid-{}", m.model_id))
            .exists()
    );
}
#[test]
fn cancellation_and_restart_never_publish_a_success() {
    let d = tempfile::tempdir().unwrap();
    let (store, owner, exam, _) = fixture(d.path(), "#!/bin/sh\nexec /bin/sleep 30\n");
    let id = exam.exam_id;
    store
        .review_anatomy(
            id,
            owner,
            exam.anatomy.as_ref().unwrap().anatomy_id,
            true,
            true,
            true,
        )
        .unwrap();
    let (m, job) = start(&store, owner, &exam).unwrap();
    let model_id = m.model_id;
    let worker = std::thread::spawn(move || job.run());
    let log = d
        .path()
        .join("exams")
        .join(id.to_string())
        .join(format!("solid-{model_id}"))
        .join("preparation.log");
    let began = std::time::Instant::now();
    while !log.exists() {
        assert!(began.elapsed() < std::time::Duration::from_secs(5));
        std::thread::sleep(std::time::Duration::from_millis(10));
    }
    store.cancel(id, owner).unwrap();
    assert!(matches!(store.delete(id, owner), Err(Error::Busy)));
    store.cancel_solid(id, owner, model_id, None).unwrap();
    worker.join().unwrap();
    let m = store.solid_model(id, owner, model_id).unwrap();
    assert_eq!(m.status, ModelStatus::Cancelled);
    assert!(!m.artifacts.iter().any(|a| a.artifact == "case.json"));
    drop(store);
    let metadata = d
        .path()
        .join("exams")
        .join(id.to_string())
        .join("exam.json");
    let mut record: serde_json::Value =
        serde_json::from_slice(&fs::read(&metadata).unwrap()).unwrap();
    record["exam"]["solid_models"][0]["status"] = serde_json::json!("preparing");
    fs::write(&metadata, serde_json::to_vec(&record).unwrap()).unwrap();
    let store = ExamStore::open(d.path().join("exams"), Options::default()).unwrap();
    let m = store.solid_model(id, owner, model_id).unwrap();
    assert_eq!(m.status, ModelStatus::Failed);
    assert!(matches!(
        m.failure,
        Some(hemo_exams::solid::Failure::Interrupted)
    ));
    assert!(m.artifacts.is_empty());
    store.delete(id, owner).unwrap();
}
