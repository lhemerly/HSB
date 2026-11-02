use hemo_exams::{
    Error, ExamStore, Options, Source, SourceKind,
    anatomy::{AnatomyArtifact, AnatomyReview, Import, Status, Structure},
};
use hemo_io::{
    Limits,
    dicom::{DicomSeriesParser, NativeDicomParser},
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
fn setup(root: &std::path::Path) -> (ExamStore, Uuid, hemo_exams::Exam, Vec<u8>) {
    let store = ExamStore::open(root, Options::default()).unwrap();
    let owner = Uuid::new_v4();
    let images = hemo_viewer::demo::demo_images();
    let refs: Vec<_> = images.iter().map(Vec::as_slice).collect();
    let exam = store.create(owner, source(), &refs).unwrap();
    let v = NativeDicomParser
        .parse_series(&refs, Limits::default())
        .unwrap();
    // Independently authored full-grid label bytes for the known synthetic object.
    let mut mask=b"NRRD0005\ntype: uchar\ndimension: 3\nspace: left-posterior-superior\nsizes: 32 32 24\nspace directions: (1,0,0) (0,1,0) (0,0,1)\nspace units: \"mm\" \"mm\" \"mm\"\nencoding: raw\nspace origin: (0,0,0)\n\n".to_vec();
    mask.extend(v.voxels().iter().map(|&v| u8::from(v == 250.0)));
    (store, owner, exam, mask)
}
fn input(series: &str) -> Import {
    Import {
        series_id: series.into(),
        label: 1,
        scale_to_m: 0.001,
        structure: Structure::Other,
        source: source(),
    }
}
#[test]
fn versioned_anatomy_survives_preview_and_recovery_and_replacement_resets_review() {
    let d = tempfile::tempdir().unwrap();
    let root = d.path().join("exams");
    let (store, owner, exam, mask) = setup(&root);
    let id = exam.exam_id;
    let series = &exam.series[0].series_id;
    let (processing, job) = store
        .start_anatomy(id, owner, input(series), Zeroizing::new(mask.clone()))
        .unwrap();
    let revision = processing.anatomy.unwrap().anatomy_id;
    assert!(matches!(store.delete(id, owner), Err(Error::Busy)));
    assert!(matches!(
        store.start_preview(id, owner, series),
        Err(Error::Busy)
    ));
    store.cancel(id, owner).unwrap(); // Preview cancellation cannot cancel anatomy work.
    job.run();
    let ready = store.get(id, owner).unwrap();
    let a = ready.anatomy.unwrap();
    assert!(a.status == Status::Ready);
    assert!(a.review == AnatomyReview::Pending);
    assert_eq!(a.summary.unwrap().selected_voxels, 4184);
    assert!(ready.anatomical_review_required);
    assert!(!ready.simulation_ready);
    for artifact in [
        AnatomyArtifact::Source,
        AnatomyArtifact::Mask,
        AnatomyArtifact::Surface,
        AnatomyArtifact::Preview,
        AnatomyArtifact::Report,
    ] {
        assert!(matches!(
            store.anatomy_artifact(id, Uuid::new_v4(), revision, artifact),
            Err(Error::NotFound)
        ));
        let (bytes, info) = store
            .anatomy_artifact(id, owner, revision, artifact)
            .unwrap();
        assert_eq!(bytes.len(), info.bytes);
    }
    assert!(
        store
            .review_anatomy(id, owner, revision, true, false, true)
            .is_err()
    );
    assert!(matches!(
        store.review_anatomy(id, owner, Uuid::new_v4(), true, true, true),
        Err(Error::NotFound)
    ));
    // A failed metadata commit must not grant review in memory.
    let case = root.join(id.to_string());
    let metadata = case.join("exam.json");
    let backup = case.join("saved-exam.json");
    std::fs::rename(&metadata, &backup).unwrap();
    std::fs::create_dir(&metadata).unwrap();
    assert!(
        store
            .review_anatomy(id, owner, revision, true, true, true)
            .is_err()
    );
    assert!(store.get(id, owner).unwrap().anatomical_review_required);
    assert!(
        store
            .start_anatomy(id, owner, input(series), Zeroizing::new(mask.clone()))
            .is_err()
    );
    store
        .anatomy_artifact(id, owner, revision, AnatomyArtifact::Surface)
        .unwrap();
    assert!(store.start_preview(id, owner, series).is_err());
    store
        .anatomy_artifact(id, owner, revision, AnatomyArtifact::Surface)
        .unwrap();
    std::fs::remove_dir(&metadata).unwrap();
    std::fs::rename(&backup, &metadata).unwrap();
    let reviewed = store
        .review_anatomy(id, owner, revision, true, true, true)
        .unwrap();
    assert!(!reviewed.anatomical_review_required);
    assert!(!reviewed.simulation_ready);
    let (_, job) = store.start_preview(id, owner, series).unwrap();
    job.run();
    store
        .anatomy_artifact(id, owner, revision, AnatomyArtifact::Surface)
        .unwrap();
    drop(store);
    let store = ExamStore::open(&root, Options::default()).unwrap();
    assert!(!store.get(id, owner).unwrap().anatomical_review_required);
    let (replacement, job) = store
        .start_anatomy(id, owner, input(series), Zeroizing::new(mask))
        .unwrap();
    let next = replacement.anatomy.unwrap().anatomy_id;
    assert_ne!(revision, next);
    assert!(replacement.anatomical_review_required);
    assert!(matches!(
        store.anatomy_artifact(id, owner, revision, AnatomyArtifact::Surface),
        Err(Error::NotFound)
    ));
    assert!(
        store
            .cancel_anatomy(id, owner, next)
            .unwrap()
            .anatomy
            .unwrap()
            .status
            == Status::CancelRequested
    );
    job.run();
    assert!(store.get(id, owner).unwrap().anatomy.unwrap().status == Status::Cancelled);
    store.delete(id, owner).unwrap();
    assert!(!root.join(id.to_string()).exists());
}
#[test]
fn misalignment_dropped_jobs_and_crash_recovery_never_publish_anatomy() {
    let d = tempfile::tempdir().unwrap();
    let root = d.path().join("exams");
    let (store, owner, exam, mask) = setup(&root);
    let id = exam.exam_id;
    let series = &exam.series[0].series_id;
    let prefix = b"space origin: (0,0,0)";
    let pos = mask
        .windows(prefix.len())
        .position(|b| b == prefix)
        .unwrap();
    let mut shifted = mask.clone();
    shifted.splice(
        pos..pos + prefix.len(),
        b"space origin: (0.1,0,0)".iter().copied(),
    );
    let (_, job) = store
        .start_anatomy(id, owner, input(series), Zeroizing::new(shifted))
        .unwrap();
    job.run();
    let a = store.get(id, owner).unwrap().anatomy.unwrap();
    assert!(a.status == Status::Failed);
    assert!(a.artifacts.is_empty());
    let (processing, job) = store
        .start_anatomy(id, owner, input(series), Zeroizing::new(mask))
        .unwrap();
    let revision = processing.anatomy.unwrap().anatomy_id;
    drop(job);
    assert!(store.get(id, owner).unwrap().anatomy.unwrap().status == Status::Failed);
    drop(store);
    let case = root.join(id.to_string());
    let path = case.join("exam.json");
    let mut record: serde_json::Value =
        serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
    record["exam"]["anatomy"]["status"] = serde_json::json!("processing");
    std::fs::write(&path, serde_json::to_vec(&record).unwrap()).unwrap();
    let orphan = case.join(format!(".anatomy-job-{revision}"));
    std::fs::create_dir(&orphan).unwrap();
    let store = ExamStore::open(&root, Options::default()).unwrap();
    assert!(!orphan.exists());
    let a = store.get(id, owner).unwrap().anatomy.unwrap();
    assert!(a.status == Status::Failed);
    assert!(a.artifacts.is_empty());
    assert!(
        store
            .anatomy_artifact(id, owner, revision, AnatomyArtifact::Surface)
            .is_err()
    );
}

#[test]
fn previously_stored_exams_without_anatomy_metadata_still_open() {
    let d = tempfile::tempdir().unwrap();
    let root = d.path().join("exams");
    let (store, owner, exam, _) = setup(&root);
    drop(store);
    let path = root.join(exam.exam_id.to_string()).join("exam.json");
    let mut record: serde_json::Value =
        serde_json::from_slice(&std::fs::read(&path).unwrap()).unwrap();
    record["exam"].as_object_mut().unwrap().remove("anatomy");
    record["exam"]
        .as_object_mut()
        .unwrap()
        .remove("retention_policy_version");
    std::fs::write(path, serde_json::to_vec(&record).unwrap()).unwrap();
    let store = ExamStore::open(&root, Options::default()).unwrap();
    assert!(store.get(exam.exam_id, owner).unwrap().anatomy.is_none());
    assert_eq!(
        store
            .get(exam.exam_id, owner)
            .unwrap()
            .retention_policy_version,
        "private-exams-v1"
    );
}
