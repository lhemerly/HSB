use hemo_exams::{Artifact, Error, ExamStore, Options, Source, SourceKind, Status};
use uuid::Uuid;

fn source() -> Source {
    Source {
        kind: SourceKind::Synthetic,
        reference: None,
        license: None,
    }
}
#[test]
fn owned_preview_is_durable_private_and_deletable() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path().join("exams");
    let owner = Uuid::new_v4();
    let other = Uuid::new_v4();
    let store = ExamStore::open(&root, Options::default()).unwrap();
    assert!(matches!(
        ExamStore::open(&root, Options::default()),
        Err(Error::Busy)
    ));
    let images = hemo_viewer::demo::demo_images();
    let refs: Vec<_> = images.iter().map(Vec::as_slice).collect();
    let exam = store.create(owner, source(), &refs).unwrap();
    let id = exam.exam_id;
    assert_eq!(exam.series.len(), 1);
    assert!(matches!(store.get(id, other), Err(Error::NotFound)));
    assert!(matches!(store.delete(id, other), Err(Error::NotFound)));
    let (_, job) = store
        .start_preview(id, owner, &exam.series[0].series_id)
        .unwrap();
    assert!(matches!(store.delete(id, owner), Err(Error::Busy)));
    assert!(matches!(
        store.start_preview(id, owner, &exam.series[0].series_id),
        Err(Error::Busy)
    ));
    job.run();
    let ready = store.get(id, owner).unwrap();
    assert!(ready.status == Status::PreviewReady);
    assert_eq!(ready.volume.as_ref().unwrap().dimensions, [32, 32, 24]);
    assert!(!ready.simulation_ready);
    assert!(ready.anatomical_review_required);
    let json = serde_json::to_string(&ready).unwrap();
    assert!(!json.contains("ViewerCanary"));
    assert!(!json.contains("1.2.3.4"));
    assert!(matches!(
        store.artifact(id, other, Artifact::Preview),
        Err(Error::NotFound)
    ));
    let (html, _) = store.artifact(id, owner, Artifact::Preview).unwrap();
    assert!(html.starts_with(b"<!doctype html>"));
    assert!(!String::from_utf8_lossy(&html).contains("ViewerCanary"));
    let (nrrd, _) = store.artifact(id, owner, Artifact::Volume).unwrap();
    assert!(nrrd.starts_with(b"NRRD0005"));
    drop(store);
    let store = ExamStore::open(&root, Options::default()).unwrap();
    assert!(store.get(id, owner).unwrap().status == Status::PreviewReady);
    let record: serde_json::Value = serde_json::from_slice(
        &std::fs::read(root.join(id.to_string()).join("exam.json")).unwrap(),
    )
    .unwrap();
    let artifact_path = root
        .join(id.to_string())
        .join(record["artifact_directory"].as_str().unwrap())
        .join("preview.html");
    std::fs::write(artifact_path, b"changed").unwrap();
    assert!(matches!(
        store.artifact(id, owner, Artifact::Preview),
        Err(Error::State)
    ));
    store.delete(id, owner).unwrap();
    assert!(!root.join(id.to_string()).exists());
    assert!(matches!(store.get(id, owner), Err(Error::NotFound)));
}

#[test]
fn failed_upload_cancel_and_interruption_release_capacity_and_artifacts() {
    let directory = tempfile::tempdir().unwrap();
    let root = directory.path().join("exams");
    let owner = Uuid::new_v4();
    let store = ExamStore::open(
        &root,
        Options {
            maximum_exams: 1,
            ..Options::default()
        },
    )
    .unwrap();
    assert!(store.create(owner, source(), &[b"not DICOM"]).is_err());
    let images = hemo_viewer::demo::demo_images();
    let refs: Vec<_> = images.iter().map(Vec::as_slice).collect();
    assert!(store.create(owner, source(), &[refs[0], refs[0]]).is_err());
    let exam = store.create(owner, source(), &refs).unwrap();
    let id = exam.exam_id;
    assert!(matches!(
        store.create(owner, source(), &refs),
        Err(Error::Capacity)
    ));
    let (_, job) = store
        .start_preview(id, owner, &exam.series[0].series_id)
        .unwrap();
    assert!(store.cancel(id, owner).unwrap().status == Status::CancelRequested);
    job.run();
    assert!(store.get(id, owner).unwrap().status == Status::Cancelled);
    let (_, job) = store
        .start_preview(id, owner, &exam.series[0].series_id)
        .unwrap();
    drop(job);
    assert!(store.get(id, owner).unwrap().status == Status::PreviewFailed);
    let orphan = root.join(id.to_string()).join(Uuid::new_v4().to_string());
    std::fs::create_dir(&orphan).unwrap();
    drop(store);
    let store = ExamStore::open(&root, Options::default()).unwrap();
    assert!(!orphan.exists());
    let raw = root.join(id.to_string()).join("raw/000000.dcm");
    std::fs::write(raw, b"changed source").unwrap();
    let (_, job) = store
        .start_preview(id, owner, &exam.series[0].series_id)
        .unwrap();
    job.run();
    let failed = store.get(id, owner).unwrap();
    assert!(failed.status == Status::PreviewFailed);
    assert!(failed.artifacts.is_empty());
    store.delete(id, owner).unwrap();
    store.create(owner, source(), &refs).unwrap();
}
