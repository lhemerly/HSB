#![cfg(target_os = "linux")]
#[path = "common/reconstruction.rs"]
mod fixture;
use hemo_exams::reconstruction::{CorrectionInput, Failure, Input, PartStatus, Status};
use hemo_exams::{Error, ExamStore, Options, Source, SourceKind};
use std::fs;
use uuid::Uuid;
use zeroize::Zeroizing;
fn source() -> Source {
    Source {
        kind: SourceKind::Synthetic,
        reference: None,
        license: None,
    }
}
fn create(store: &ExamStore, owner: Uuid) -> hemo_exams::Exam {
    let images = hemo_viewer::demo::demo_images();
    store
        .create(
            owner,
            source(),
            &images.iter().map(Vec::as_slice).collect::<Vec<_>>(),
        )
        .unwrap()
}

#[test]
fn predictions_corrections_and_anatomy_preserve_immutable_lineage_and_reset_review() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("exams");
    let owner = Uuid::new_v4();
    let other = Uuid::new_v4();
    let runtime = fixture::runtime(&dir.path().join("runtime"), "good");
    let store = ExamStore::open(&root, Options::default())
        .unwrap()
        .with_reconstruction_runtime(runtime)
        .unwrap();
    let e = create(&store, owner);
    let (r, job) = store
        .start_reconstruction(
            e.exam_id,
            owner,
            Input {
                profile: None,
                mr_short_axis_cine: false,
                series_id: e.series[0].series_id.clone(),
            },
        )
        .unwrap();
    assert!(matches!(store.delete(e.exam_id, owner), Err(Error::Busy)));
    assert!(matches!(
        store.cancel(e.exam_id, owner).unwrap().status,
        hemo_exams::Status::Uploaded
    ));
    job.run();
    let ready = store
        .reconstruction(e.exam_id, owner, r.reconstruction_id)
        .unwrap();
    assert_eq!(ready.status, Status::Ready);
    assert_eq!(ready.parts.len(), 5);
    assert!(
        ready
            .parts
            .iter()
            .all(|p| p.status == PartStatus::Ready && p.selected_voxels == 64)
    );
    assert!(ready.anatomical_review_required);
    assert!(!ready.clinical_validation);
    assert!(matches!(
        store.reconstruction(e.exam_id, other, r.reconstruction_id),
        Err(Error::NotFound)
    ));
    assert!(matches!(
        store.reconstruction_artifact(e.exam_id, owner, r.reconstruction_id, "../source.json"),
        Err(Error::NotFound)
    ));
    let (original, info) = store
        .reconstruction_artifact(e.exam_id, owner, r.reconstruction_id, "labels.nrrd")
        .unwrap();
    let mut corrected = original.to_vec();
    let data = corrected.windows(2).position(|v| v == b"\n\n").unwrap() + 2;
    corrected[data + 8 + 32 * (12 + 32 * 4)] = 46;
    assert!(matches!(
        store.start_reconstruction_correction(
            e.exam_id,
            owner,
            r.reconstruction_id,
            CorrectionInput {
                parent_labels_sha256: "0".repeat(64),
                source: source()
            },
            Zeroizing::new(corrected.clone())
        ),
        Err(Error::Invalid(_))
    ));
    let (c, job) = store
        .start_reconstruction_correction(
            e.exam_id,
            owner,
            r.reconstruction_id,
            CorrectionInput {
                parent_labels_sha256: info.sha256.clone(),
                source: source(),
            },
            Zeroizing::new(corrected),
        )
        .unwrap();
    job.run();
    let c = store
        .reconstruction(e.exam_id, owner, c.reconstruction_id)
        .unwrap();
    assert_eq!(c.status, Status::Ready);
    assert_eq!(c.prediction_id, r.reconstruction_id);
    assert_eq!(c.parent_reconstruction_id, Some(r.reconstruction_id));
    assert_eq!(
        c.parts
            .iter()
            .find(|p| p.label == 46)
            .unwrap()
            .selected_voxels,
        65
    );
    assert!(matches!(
        store.delete_reconstruction(e.exam_id, owner, r.reconstruction_id),
        Err(Error::Invalid(_))
    ));
    assert_eq!(
        &*original,
        &*store
            .reconstruction_artifact(e.exam_id, owner, r.reconstruction_id, "labels.nrrd")
            .unwrap()
            .0
    );
    let (_, job) = store
        .start_anatomy_from_reconstruction(e.exam_id, owner, r.reconstruction_id, 46)
        .unwrap();
    job.run();
    let a = store.get(e.exam_id, owner).unwrap().anatomy.unwrap();
    store
        .review_anatomy(e.exam_id, owner, a.anatomy_id, true, true, true)
        .unwrap();
    let (_, job) = store
        .start_anatomy_from_reconstruction(e.exam_id, owner, c.reconstruction_id, 46)
        .unwrap();
    job.run();
    let a = store.get(e.exam_id, owner).unwrap().anatomy.unwrap();
    assert!(a.review == hemo_exams::anatomy::AnatomyReview::Pending);
    assert_eq!(
        a.reconstruction_origin.as_ref().unwrap().reconstruction_id,
        c.reconstruction_id
    );
    assert_eq!(a.summary.unwrap().selected_voxels, 65);
    assert!(!store.get(e.exam_id, owner).unwrap().simulation_ready);
    drop(store);
    let store = ExamStore::open(&root, Options::default()).unwrap();
    assert_eq!(
        store
            .reconstruction(e.exam_id, owner, c.reconstruction_id)
            .unwrap()
            .status,
        Status::Ready
    );
    assert_eq!(
        &*original,
        &*store
            .reconstruction_artifact(e.exam_id, owner, r.reconstruction_id, "labels.nrrd")
            .unwrap()
            .0
    );
    store
        .delete_reconstruction(e.exam_id, owner, c.reconstruction_id)
        .unwrap();
    store
        .delete_reconstruction(e.exam_id, owner, r.reconstruction_id)
        .unwrap();
    assert!(store.get(e.exam_id, owner).unwrap().anatomy.is_some());
    store.delete(e.exam_id, owner).unwrap();
}

#[test]
fn invalid_outputs_empty_detection_and_runtime_changes_never_expose_ready_geometry() {
    for (mode, expected) in [
        ("invalid-label", Failure::InvalidOutput),
        ("shift", Failure::InvalidOutput),
        ("bad-receipt", Failure::InvalidOutput),
        ("empty", Failure::HeartNotDetected),
        ("mutate", Failure::RuntimeChanged),
    ] {
        let dir = tempfile::tempdir().unwrap();
        let runtime = fixture::runtime(&dir.path().join("runtime"), mode);
        let store = ExamStore::open(dir.path().join("exams"), Options::default())
            .unwrap()
            .with_reconstruction_runtime(runtime)
            .unwrap();
        let owner = Uuid::new_v4();
        let e = create(&store, owner);
        let (r, job) = store
            .start_reconstruction(
                e.exam_id,
                owner,
                Input {
                    profile: None,
                    mr_short_axis_cine: false,
                    series_id: e.series[0].series_id.clone(),
                },
            )
            .unwrap();
        job.run();
        let r = store
            .reconstruction(e.exam_id, owner, r.reconstruction_id)
            .unwrap();
        assert_eq!(r.status, Status::Failed, "{mode}");
        assert_eq!(
            serde_json::to_value(r.failure).unwrap(),
            serde_json::to_value(expected).unwrap(),
            "{mode}"
        );
        assert!(r.parts.is_empty());
        assert!(
            store
                .reconstruction_artifact(e.exam_id, owner, r.reconstruction_id, "labels.nrrd")
                .is_err()
        );
        assert!(
            !dir.path()
                .join("exams")
                .join(e.exam_id.to_string())
                .join(format!("reconstruction-{}", r.reconstruction_id))
                .join(".work")
                .exists()
        );
    }
}

#[test]
fn cancelled_model_kills_nested_worker_and_interrupted_metadata_recovers() {
    let dir = tempfile::tempdir().unwrap();
    let root = dir.path().join("exams");
    let runtime = fixture::runtime(&dir.path().join("runtime"), "slow");
    let store = ExamStore::open(&root, Options::default())
        .unwrap()
        .with_reconstruction_runtime(runtime)
        .unwrap();
    let owner = Uuid::new_v4();
    let e = create(&store, owner);
    let (r, job) = store
        .start_reconstruction(
            e.exam_id,
            owner,
            Input {
                profile: None,
                mr_short_axis_cine: false,
                series_id: e.series[0].series_id.clone(),
            },
        )
        .unwrap();
    let handle = std::thread::spawn(move || job.run());
    let pid_path = root
        .join(e.exam_id.to_string())
        .join(format!("reconstruction-{}", r.reconstruction_id))
        .join(".work/nested.pid");
    let start = std::time::Instant::now();
    while !pid_path.exists() {
        assert!(start.elapsed().as_secs() < 10);
        std::thread::sleep(std::time::Duration::from_millis(20));
    }
    let pid = fs::read_to_string(pid_path).unwrap();
    store
        .cancel_reconstruction(e.exam_id, owner, r.reconstruction_id)
        .unwrap();
    handle.join().unwrap();
    assert_eq!(
        store
            .reconstruction(e.exam_id, owner, r.reconstruction_id)
            .unwrap()
            .status,
        Status::Cancelled
    );
    let start = std::time::Instant::now();
    loop {
        let state = fs::read_to_string(format!("/proc/{}/stat", pid.trim())).ok();
        if state
            .as_ref()
            .is_none_or(|s| s.split_whitespace().nth(2) == Some("Z"))
        {
            break;
        }
        assert!(
            start.elapsed().as_secs() < 3,
            "nested worker survived cancellation"
        );
        std::thread::sleep(std::time::Duration::from_millis(20));
    }
    let metadata = root.join(e.exam_id.to_string()).join("exam.json");
    drop(store);
    let mut record: serde_json::Value =
        serde_json::from_slice(&fs::read(&metadata).unwrap()).unwrap();
    record["exam"]["reconstructions"][0]["status"] = serde_json::json!("processing");
    fs::write(&metadata, serde_json::to_vec(&record).unwrap()).unwrap();
    let store = ExamStore::open(&root, Options::default()).unwrap();
    let r = store
        .reconstruction(e.exam_id, owner, r.reconstruction_id)
        .unwrap();
    assert_eq!(r.status, Status::Failed);
    assert!(matches!(r.failure, Some(Failure::Interrupted)));
    store.delete(e.exam_id, owner).unwrap();
}

#[test]
fn mr_profiles_preserve_partial_coverage_and_user_supplied_atria() {
    use hemo_exams::{anatomy::Structure, reconstruction::Profile};
    let dir = tempfile::tempdir().unwrap();
    let ct = fixture::runtime(&dir.path().join("ct"), "good");
    let mr = fixture::runtime_profile(&dir.path().join("mr"), "good", Profile::MrCineVentricles);
    let store = ExamStore::open(dir.path().join("exams"), Options::default())
        .unwrap()
        .with_reconstruction_runtime(ct)
        .unwrap()
        .with_reconstruction_runtime(mr)
        .unwrap();
    assert!(store.reconstruction_for_modality("CT") && store.reconstruction_for_modality("MR"));
    let owner = Uuid::new_v4();
    let images = fixture::mr_images();
    let e = store
        .create(
            owner,
            source(),
            &images.iter().map(Vec::as_slice).collect::<Vec<_>>(),
        )
        .unwrap();
    let input = |attested| Input {
        profile: None,
        series_id: e.series[0].series_id.clone(),
        mr_short_axis_cine: attested,
    };
    assert!(matches!(
        store.start_reconstruction(e.exam_id, owner, input(false)),
        Err(Error::Invalid(_))
    ));
    let (r, job) = store
        .start_reconstruction(e.exam_id, owner, input(true))
        .unwrap();
    job.run();
    let r = store
        .reconstruction(e.exam_id, owner, r.reconstruction_id)
        .unwrap();
    assert_eq!(r.status, Status::Ready);
    assert_eq!(r.runtime.profile, Profile::MrCineVentricles);
    assert!(matches!(
        r.parts[0].proposed_structure,
        Structure::LeftVentricleMyocardium
    ));
    for p in &r.parts {
        assert_eq!(
            p.status,
            if [45, 47].contains(&p.label) {
                PartStatus::NotPredicted
            } else {
                PartStatus::Ready
            }
        );
    }
    assert!(
        store
            .start_anatomy_from_reconstruction(e.exam_id, owner, r.reconstruction_id, 45)
            .is_err()
    );
    let (_, job) = store
        .start_anatomy_from_reconstruction(e.exam_id, owner, r.reconstruction_id, 44)
        .unwrap();
    job.run();
    let a = store.get(e.exam_id, owner).unwrap().anatomy.unwrap();
    assert!(matches!(a.structure, Structure::LeftVentricleMyocardium));
    assert!(matches!(
        a.review,
        hemo_exams::anatomy::AnatomyReview::Pending
    ));
    let (labels, info) = store
        .reconstruction_artifact(e.exam_id, owner, r.reconstruction_id, "labels.nrrd")
        .unwrap();
    let mut edited = labels.to_vec();
    let start = edited.windows(2).position(|w| w == b"\n\n").unwrap() + 2;
    // The fixture reserves this empty box for the absent left atrium.
    for z in 4..8 {
        for y in 4..8 {
            for x in 12..16 {
                edited[start + x + 32 * (y + 32 * z)] = 45;
            }
        }
    }
    let (c, job) = store
        .start_reconstruction_correction(
            e.exam_id,
            owner,
            r.reconstruction_id,
            CorrectionInput {
                parent_labels_sha256: info.sha256,
                source: source(),
            },
            Zeroizing::new(edited),
        )
        .unwrap();
    job.run();
    let c = store
        .reconstruction(e.exam_id, owner, c.reconstruction_id)
        .unwrap();
    assert_eq!(c.status, Status::Ready);
    assert_eq!(c.parts[1].status, PartStatus::Ready);
    assert_eq!(c.parts[3].status, PartStatus::NotPredicted);
    assert_eq!(
        store
            .reconstruction_artifact(e.exam_id, owner, r.reconstruction_id, "labels.nrrd")
            .unwrap()
            .0
            .as_slice(),
        labels.as_slice()
    );
    drop(store);
    let store = ExamStore::open(dir.path().join("exams"), Options::default()).unwrap();
    assert_eq!(
        store
            .reconstruction(e.exam_id, owner, c.reconstruction_id)
            .unwrap()
            .runtime
            .profile,
        Profile::MrCineVentricles
    );
    // Old persisted CT identities have no profile or MR attestation.
    let mut legacy = serde_json::to_value(&r).unwrap();
    legacy["runtime"].as_object_mut().unwrap().remove("profile");
    legacy.as_object_mut().unwrap().remove("mr_short_axis_cine");
    let legacy: hemo_exams::reconstruction::Reconstruction =
        serde_json::from_value(legacy).unwrap();
    assert_eq!(legacy.runtime.profile, Profile::CtWholeHeart);
    assert!(!legacy.mr_short_axis_cine);
}

#[test]
fn mr_models_cannot_silently_predict_unsupported_classes_or_replace_a_modality_runtime() {
    use hemo_exams::reconstruction::Profile;
    let dir = tempfile::tempdir().unwrap();
    let ct = fixture::runtime(&dir.path().join("ct"), "good");
    let ct2 = fixture::runtime(&dir.path().join("ct2"), "good");
    assert!(
        ExamStore::open(dir.path().join("duplicate"), Options::default())
            .unwrap()
            .with_reconstruction_runtime(ct)
            .unwrap()
            .with_reconstruction_runtime(ct2)
            .is_err()
    );
    let mr = fixture::runtime_profile(
        &dir.path().join("mr"),
        "unsupported-label",
        Profile::MrCineVentricles,
    );
    let store = ExamStore::open(dir.path().join("exams"), Options::default())
        .unwrap()
        .with_reconstruction_runtime(mr)
        .unwrap();
    let owner = Uuid::new_v4();
    let images = fixture::mr_images();
    let e = store
        .create(
            owner,
            source(),
            &images.iter().map(Vec::as_slice).collect::<Vec<_>>(),
        )
        .unwrap();
    let (r, job) = store
        .start_reconstruction(
            e.exam_id,
            owner,
            Input {
                profile: None,
                series_id: e.series[0].series_id.clone(),
                mr_short_axis_cine: true,
            },
        )
        .unwrap();
    job.run();
    let r = store
        .reconstruction(e.exam_id, owner, r.reconstruction_id)
        .unwrap();
    assert_eq!(r.status, Status::Failed);
    assert!(matches!(r.failure, Some(Failure::InvalidOutput)));
}

#[test]
fn whole_heart_mr_requires_explicit_profile_and_preserves_vessel_semantics() {
    use hemo_exams::{anatomy::Structure, reconstruction::Profile};
    let dir = tempfile::tempdir().unwrap();
    let cine =
        fixture::runtime_profile(&dir.path().join("cine"), "good", Profile::MrCineVentricles);
    let whole =
        fixture::runtime_profile(&dir.path().join("whole"), "good", Profile::Mr3dWholeHeart);
    let store = ExamStore::open(dir.path().join("exams"), Options::default())
        .unwrap()
        .with_reconstruction_runtime(cine)
        .unwrap()
        .with_reconstruction_runtime(whole)
        .unwrap();
    assert_eq!(
        store.reconstruction_profiles(),
        vec![Profile::MrCineVentricles, Profile::Mr3dWholeHeart]
    );
    let owner = Uuid::new_v4();
    let images = fixture::mr_images();
    let e = store
        .create(
            owner,
            source(),
            &images.iter().map(Vec::as_slice).collect::<Vec<_>>(),
        )
        .unwrap();
    let input = |profile, cine| Input {
        series_id: e.series[0].series_id.clone(),
        profile,
        mr_short_axis_cine: cine,
    };
    assert!(matches!(
        store.start_reconstruction(e.exam_id, owner, input(None, true)),
        Err(Error::Invalid(_))
    ));
    assert!(matches!(
        store.start_reconstruction(e.exam_id, owner, input(Some(Profile::CtWholeHeart), false)),
        Err(Error::Invalid(_))
    ));
    assert!(matches!(
        store.start_reconstruction(e.exam_id, owner, input(Some(Profile::Mr3dWholeHeart), true)),
        Err(Error::Invalid(_))
    ));
    let (r, job) = store
        .start_reconstruction(
            e.exam_id,
            owner,
            input(Some(Profile::Mr3dWholeHeart), false),
        )
        .unwrap();
    job.run();
    let r = store
        .reconstruction(e.exam_id, owner, r.reconstruction_id)
        .unwrap();
    assert_eq!(r.status, Status::Ready);
    assert_eq!(r.parts.len(), 7);
    assert!(
        r.parts
            .iter()
            .all(|p| p.status == PartStatus::Ready && p.selected_voxels == 64)
    );
    assert!(matches!(
        r.parts[0].proposed_structure,
        Structure::LeftVentricleMyocardium
    ));
    assert!(matches!(r.parts[5].proposed_structure, Structure::Aorta));
    assert!(matches!(
        r.parts[6].proposed_structure,
        Structure::PulmonaryArteryBloodPool
    ));
    let (_, job) = store
        .start_anatomy_from_reconstruction(e.exam_id, owner, r.reconstruction_id, 50)
        .unwrap();
    job.run();
    assert!(matches!(
        store
            .get(e.exam_id, owner)
            .unwrap()
            .anatomy
            .unwrap()
            .structure,
        Structure::PulmonaryArteryBloodPool
    ));
    let (_, job) = store
        .start_reconstruction(
            e.exam_id,
            owner,
            input(Some(Profile::MrCineVentricles), true),
        )
        .unwrap();
    job.run();
    // Both profiles coexist. Existing cine output still has five assessment parts.
    let e = store.get(e.exam_id, owner).unwrap();
    assert_eq!(e.reconstructions[1].parts.len(), 5);
    drop(store);
    let store = ExamStore::open(dir.path().join("exams"), Options::default()).unwrap();
    let r = store
        .reconstruction(e.exam_id, owner, r.reconstruction_id)
        .unwrap();
    assert_eq!(r.runtime.profile, Profile::Mr3dWholeHeart);
}
