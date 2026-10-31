mod common;
use common::*;
use hemo_dataset::*;
use hemo_lifecycle::*;
use std::result::Result;
use std::{
    sync::{
        Arc, Mutex,
        atomic::{AtomicBool, AtomicUsize, Ordering},
    },
    time::Duration,
};
use uuid::Uuid;

fn options() -> SessionOptions {
    SessionOptions {
        idle_ttl: Duration::from_millis(10),
        completed_ttl: Duration::from_millis(20),
        maximum_entries: 16,
        maintenance_batch: 2,
    }
}
fn receipt(status: SessionStatus) -> Receipt {
    match status.state {
        SessionState::Published {
            receipt,
            cleanup_pending: false,
            ..
        } => receipt,
        other => panic!("not published: {other:?}"),
    }
}
struct FaultRepository {
    inner: FileDataset,
    fail_before: AtomicBool,
    fail_after: AtomicBool,
    wrong_receipt: AtomicBool,
    calls: Mutex<Vec<Uuid>>,
}
impl DatasetRepository for FaultRepository {
    fn put(&self, case: &DeidentifiedCase) -> Result<Receipt, StoreError> {
        self.calls.lock().unwrap().push(case.id());
        if self.fail_before.load(Ordering::SeqCst) {
            return Err(std::io::Error::from(std::io::ErrorKind::Interrupted).into());
        }
        let mut receipt = self.inner.put(case)?;
        if self.fail_after.swap(false, Ordering::SeqCst) {
            return Err(std::io::Error::from(std::io::ErrorKind::Interrupted).into());
        }
        if self.wrong_receipt.swap(false, Ordering::SeqCst) {
            receipt.sha256 = "incorrect".into();
        }
        Ok(receipt)
    }
    fn get_json(&self, id: Uuid) -> Result<Vec<u8>, StoreError> {
        self.inner.get_json(id)
    }
    fn list(&self, after: Option<Uuid>, limit: usize) -> Result<Vec<Uuid>, StoreError> {
        self.inner.list(after, limit)
    }
}
fn repo(path: &std::path::Path) -> Arc<FaultRepository> {
    Arc::new(FaultRepository {
        inner: FileDataset::open(path).unwrap(),
        fail_before: AtomicBool::new(false),
        fail_after: AtomicBool::new(false),
        wrong_receipt: AtomicBool::new(false),
        calls: Mutex::new(Vec::new()),
    })
}
struct FaultOutbox {
    inner: FileOutbox,
    fail_stage: AtomicBool,
    fail_cleanup: AtomicBool,
    stages: AtomicUsize,
}
impl PublicationOutbox for FaultOutbox {
    fn stage(&self, case: &DeidentifiedCase) -> Result<Receipt, StoreError> {
        self.stages.fetch_add(1, Ordering::SeqCst);
        if self.fail_stage.swap(false, Ordering::SeqCst) {
            return Err(std::io::Error::from(std::io::ErrorKind::Interrupted).into());
        }
        self.inner.stage(case)
    }
    fn list(&self, a: Option<Uuid>, n: usize) -> Result<Vec<Uuid>, StoreError> {
        self.inner.list(a, n)
    }
    fn load(&self, id: Uuid) -> Result<DeidentifiedCase, StoreError> {
        self.inner.load(id)
    }
    fn complete(&self, id: Uuid) -> Result<(), StoreError> {
        if self.fail_cleanup.swap(false, Ordering::SeqCst) {
            return Err(std::io::Error::from(std::io::ErrorKind::Interrupted).into());
        }
        self.inner.complete(id)
    }
}
#[test]
fn ownership_idle_refresh_exact_expiry_and_receipt_tombstone() {
    let d = tempfile::tempdir().unwrap();
    let repository = repo(&d.path().join("dataset"));
    let outbox = Arc::new(FileOutbox::open(d.path().join("outbox")).unwrap());
    let clock = Arc::new(ManualClock::default());
    let registry = SessionRegistry::new(
        repository.clone(),
        outbox.clone(),
        Arc::new(hemo_dataset::FileCheckpoints::open(d.path().join("checkpoints")).unwrap()),
        clock.clone(),
        options(),
    )
    .unwrap();
    let owner = OwnerId::default();
    let id = registry.insert(owner, twin(), context()).unwrap();
    assert!(matches!(
        registry.read(id, OwnerId::default(), |_| ()),
        Err(SessionError::NotFound)
    ));
    clock.set_ms(9);
    registry.read(id, owner, |_| ()).unwrap();
    assert_eq!(
        registry.status(id, owner).unwrap().expires_at,
        Duration::from_millis(19)
    );
    clock.set_ms(18);
    assert!(matches!(
        registry.status(id, owner).unwrap().state,
        SessionState::Active
    ));
    clock.set_ms(19);
    assert!(matches!(
        registry.prepare_simulation(id, owner),
        Err(SessionError::Expired)
    ));
    let published = receipt(registry.status(id, owner).unwrap());
    assert_ne!(published.case_id, id);
    assert_eq!(
        receipt(registry.close(id, owner, CloseReason::Explicit).unwrap()),
        published
    );
    assert_eq!(repository.list(None, 100).unwrap(), vec![published.case_id]);
    assert!(outbox.list(None, 100).unwrap().is_empty());
    clock.set_ms(39);
    registry.sweep().unwrap();
    assert!(matches!(
        registry.status(id, owner),
        Err(SessionError::NotFound)
    ));
    assert_eq!(repository.list(None, 100).unwrap().len(), 1);
}
#[test]
fn dropped_workers_release_reservations_and_close_cancels_live_work() {
    let d = tempfile::tempdir().unwrap();
    let registry = SessionRegistry::new(
        repo(&d.path().join("d")),
        Arc::new(FileOutbox::open(d.path().join("o")).unwrap()),
        Arc::new(hemo_dataset::FileCheckpoints::open(d.path().join("checkpoints")).unwrap()),
        Arc::new(ManualClock::default()),
        options(),
    )
    .unwrap();
    let owner = OwnerId::default();
    let id = registry.insert(owner, twin(), context()).unwrap();
    drop(registry.prepare_simulation(id, owner).unwrap());
    let completed = registry
        .prepare_simulation(id, owner)
        .unwrap()
        .execute(request());
    drop(completed);
    let job = registry.prepare_simulation(id, owner).unwrap();
    receipt(registry.close(id, owner, CloseReason::Explicit).unwrap());
    assert!(job.is_cancelled());
    assert!(matches!(
        registry.commit_simulation(job.execute(request())),
        Err(SessionError::Closed)
    ));
}
#[test]
fn after_effect_failure_and_receipt_mismatch_retry_identical_case_bytes() {
    for wrong in [false, true] {
        let d = tempfile::tempdir().unwrap();
        let repository = repo(&d.path().join("d"));
        repository.fail_after.store(!wrong, Ordering::SeqCst);
        repository.wrong_receipt.store(wrong, Ordering::SeqCst);
        let outbox = Arc::new(FileOutbox::open(d.path().join("o")).unwrap());
        let registry = SessionRegistry::new(
            repository.clone(),
            outbox.clone(),
            Arc::new(hemo_dataset::FileCheckpoints::open(d.path().join("checkpoints")).unwrap()),
            Arc::new(ManualClock::default()),
            options(),
        )
        .unwrap();
        let owner = OwnerId::default();
        let id = registry.insert(owner, twin(), context()).unwrap();
        let case_id = match registry
            .close(id, owner, CloseReason::Explicit)
            .unwrap()
            .state
        {
            SessionState::Closing {
                case_id: Some(id),
                staged: true,
                last_failure: Some(_),
                ..
            } => id,
            other => panic!("{other:?}"),
        };
        let bytes = repository.get_json(case_id).unwrap();
        assert_eq!(outbox.list(None, 100).unwrap(), vec![case_id]);
        let result = receipt(registry.close(id, owner, CloseReason::Explicit).unwrap());
        assert_eq!(result.case_id, case_id);
        assert_eq!(bytes, repository.get_json(case_id).unwrap());
        assert_eq!(repository.list(None, 100).unwrap().len(), 1);
        assert_eq!(*repository.calls.lock().unwrap(), vec![case_id, case_id]);
        assert!(outbox.list(None, 100).unwrap().is_empty());
    }
}
#[test]
fn staging_and_cleanup_failures_keep_distinct_retry_states() {
    let d = tempfile::tempdir().unwrap();
    let repository = repo(&d.path().join("d"));
    let outbox = Arc::new(FaultOutbox {
        inner: FileOutbox::open(d.path().join("o")).unwrap(),
        fail_stage: AtomicBool::new(true),
        fail_cleanup: AtomicBool::new(true),
        stages: AtomicUsize::new(0),
    });
    let registry = SessionRegistry::new(
        repository.clone(),
        outbox.clone(),
        Arc::new(hemo_dataset::FileCheckpoints::open(d.path().join("checkpoints")).unwrap()),
        Arc::new(ManualClock::default()),
        options(),
    )
    .unwrap();
    let owner = OwnerId::default();
    let id = registry.insert(owner, twin(), context()).unwrap();
    let case_id = match registry
        .close(id, owner, CloseReason::Explicit)
        .unwrap()
        .state
    {
        SessionState::Closing {
            case_id: Some(id),
            staged: false,
            last_failure: Some(PublicationFailure::Stage),
            ..
        } => id,
        other => panic!("{other:?}"),
    };
    assert!(repository.list(None, 100).unwrap().is_empty());
    assert!(matches!(
        registry.read(id, owner, |_| ()),
        Err(SessionError::Closed)
    ));
    assert!(matches!(
        registry
            .close(id, owner, CloseReason::Explicit)
            .unwrap()
            .state,
        SessionState::Published {
            cleanup_pending: true,
            ..
        }
    ));
    assert_eq!(outbox.list(None, 100).unwrap(), vec![case_id]);
    assert_eq!(
        receipt(registry.close(id, owner, CloseReason::Explicit).unwrap()).case_id,
        case_id
    );
    assert!(outbox.list(None, 100).unwrap().is_empty());
    assert_eq!(outbox.stages.load(Ordering::SeqCst), 2);
    assert_eq!(repository.calls.lock().unwrap().len(), 1);
}
#[test]
fn restart_recovers_durable_prepared_records_without_raw_session_identity() {
    let d = tempfile::tempdir().unwrap();
    let repository = repo(&d.path().join("d"));
    repository.fail_before.store(true, Ordering::SeqCst);
    let path = d.path().join("o");
    let outbox = Arc::new(FileOutbox::open(&path).unwrap());
    let clock = Arc::new(ManualClock::default());
    let registry = SessionRegistry::new(
        repository.clone(),
        outbox.clone(),
        Arc::new(hemo_dataset::FileCheckpoints::open(d.path().join("checkpoints")).unwrap()),
        clock.clone(),
        options(),
    )
    .unwrap();
    let owner = OwnerId::default();
    let id = registry.insert(owner, twin(), context()).unwrap();
    registry.close(id, owner, CloseReason::Explicit).unwrap();
    let case_id = outbox.list(None, 100).unwrap()[0];
    let stored = std::fs::read_to_string(path.join(format!("{case_id}.json"))).unwrap();
    assert!(!stored.contains(&id.to_string()));
    assert!(!stored.contains(&owner.as_uuid().to_string()));
    drop(registry);
    drop(outbox);
    repository.fail_before.store(false, Ordering::SeqCst);
    let restarted = SessionRegistry::new(
        repository.clone(),
        Arc::new(FileOutbox::open(&path).unwrap()),
        Arc::new(hemo_dataset::FileCheckpoints::open(d.path().join("checkpoints")).unwrap()),
        clock,
        options(),
    )
    .unwrap();
    let outcomes = restarted.recover_pending(None, 100).unwrap();
    assert_eq!(outcomes.len(), 1);
    assert_eq!(outcomes[0].receipt.as_ref().unwrap().case_id, case_id);
    assert!(!outcomes[0].cleanup_pending);
    assert!(matches!(
        restarted.status(id, owner),
        Err(SessionError::NotFound)
    ));
    assert!(restarted.recover_pending(None, 100).unwrap().is_empty());
    assert_eq!(repository.list(None, 100).unwrap(), vec![case_id]);
}
#[test]
fn failing_closures_do_not_starve_later_expirations() {
    let d = tempfile::tempdir().unwrap();
    let repository = repo(&d.path().join("d"));
    repository.fail_before.store(true, Ordering::SeqCst);
    let outbox = Arc::new(FileOutbox::open(d.path().join("o")).unwrap());
    let clock = Arc::new(ManualClock::default());
    let registry = SessionRegistry::new(
        repository.clone(),
        outbox.clone(),
        Arc::new(hemo_dataset::FileCheckpoints::open(d.path().join("checkpoints")).unwrap()),
        clock.clone(),
        SessionOptions {
            maintenance_batch: 1,
            ..options()
        },
    )
    .unwrap();
    let owner = OwnerId::default();
    for _ in 0..3 {
        registry.insert(owner, twin(), context()).unwrap();
    }
    clock.set_ms(10);
    for _ in 0..3 {
        assert_eq!(registry.sweep().unwrap().len(), 1);
    }
    assert_eq!(outbox.list(None, 100).unwrap().len(), 3);
    let calls = repository.calls.lock().unwrap();
    assert_eq!(
        calls.iter().collect::<std::collections::HashSet<_>>().len(),
        3
    );
}
#[test]
fn automatic_reaper_expires_and_publishes_without_client_activity() {
    let d = tempfile::tempdir().unwrap();
    let repository = repo(&d.path().join("d"));
    let clock = Arc::new(ManualClock::default());
    let registry = Arc::new(
        SessionRegistry::new(
            repository.clone(),
            Arc::new(FileOutbox::open(d.path().join("o")).unwrap()),
            Arc::new(hemo_dataset::FileCheckpoints::open(d.path().join("checkpoints")).unwrap()),
            clock.clone(),
            options(),
        )
        .unwrap(),
    );
    registry
        .insert(OwnerId::default(), twin(), context())
        .unwrap();
    let reaper = registry.start_reaper(Duration::from_millis(1)).unwrap();
    clock.set_ms(10);
    let limit = std::time::Instant::now() + Duration::from_secs(3);
    while repository.list(None, 100).unwrap().is_empty() && std::time::Instant::now() < limit {
        std::thread::sleep(Duration::from_millis(1));
    }
    reaper.stop().unwrap();
    assert_eq!(repository.list(None, 100).unwrap().len(), 1);
}

#[test]
fn blocked_publication_does_not_lock_other_sessions_or_duplicate_close() {
    struct Blocking {
        inner: FileDataset,
        entered: std::sync::mpsc::Sender<()>,
        release: Mutex<std::sync::mpsc::Receiver<()>>,
        calls: AtomicUsize,
    }
    impl DatasetRepository for Blocking {
        fn put(&self, c: &DeidentifiedCase) -> Result<Receipt, StoreError> {
            self.calls.fetch_add(1, Ordering::SeqCst);
            self.entered.send(()).unwrap();
            self.release.lock().unwrap().recv().unwrap();
            self.inner.put(c)
        }
        fn get_json(&self, id: Uuid) -> Result<Vec<u8>, StoreError> {
            self.inner.get_json(id)
        }
        fn list(&self, a: Option<Uuid>, n: usize) -> Result<Vec<Uuid>, StoreError> {
            self.inner.list(a, n)
        }
    }
    let d = tempfile::tempdir().unwrap();
    let (entered, notification) = std::sync::mpsc::channel();
    let (release, resume) = std::sync::mpsc::channel();
    let repository = Arc::new(Blocking {
        inner: FileDataset::open(d.path().join("d")).unwrap(),
        entered,
        release: Mutex::new(resume),
        calls: AtomicUsize::new(0),
    });
    let registry = Arc::new(
        SessionRegistry::new(
            repository.clone(),
            Arc::new(FileOutbox::open(d.path().join("o")).unwrap()),
            Arc::new(hemo_dataset::FileCheckpoints::open(d.path().join("checkpoints")).unwrap()),
            Arc::new(ManualClock::default()),
            options(),
        )
        .unwrap(),
    );
    let owner = OwnerId::default();
    let id = registry.insert(owner, twin(), context()).unwrap();
    let other = registry.insert(owner, twin(), context()).unwrap();
    let worker = {
        let registry = registry.clone();
        std::thread::spawn(move || registry.close(id, owner, CloseReason::Explicit).unwrap())
    };
    notification.recv_timeout(Duration::from_secs(3)).unwrap();
    assert!(matches!(
        registry
            .close(id, owner, CloseReason::Explicit)
            .unwrap()
            .state,
        SessionState::Closing {
            in_progress: true,
            staged: true,
            ..
        }
    ));
    registry.read(other, owner, |_| ()).unwrap();
    release.send(()).unwrap();
    receipt(worker.join().unwrap());
    assert_eq!(repository.calls.load(Ordering::SeqCst), 1);
}

#[test]
fn projection_uses_only_current_revision_and_labels_sampled_window_means() {
    use hemo_core::{
        Length, Pressure,
        uom::si::{length::meter, pressure::pascal},
        wall::ElasticWall,
    };
    use hemo_geom::extraction::{CenterlineOptions, VoronoiCenterlines};
    use hemo_intervene::{CpuDeformer, revision::*};
    let mut twin = twin();
    let completion = twin.prepare_simulation().unwrap().execute(request());
    let result = twin.commit_simulation(completion).unwrap();
    let public = projection::project(&twin, context()).unwrap();
    let json = serde_json::to_value(public).unwrap();
    assert_eq!(json["schema_version"], 2);
    assert_eq!(json["simulations"][0]["window"]["duration_ms"], 10);
    assert_eq!(json["simulations"][0]["window"]["samples"], 6);
    assert_eq!(json["simulations"][0]["mean_flow_location"], "inlet");
    assert_eq!(json["simulations"][0]["hyperemic"], false);
    assert!(json["simulations"][0]["branch_results"][0]["peak_wss_pa"].is_null());
    let integral: f64 = result
        .frames
        .windows(2)
        .map(|f| {
            0.5 * (f[1].time_seconds - f[0].time_seconds)
                * (f[0].branches[0].inlet_pressure.value + f[1].branches[0].inlet_pressure.value)
        })
        .sum();
    let expected =
        (hemo_core::pressure_to_mmhg(Pressure::new::<pascal>(integral / 0.01)) / 5.0).round() * 5.0;
    assert_eq!(
        json["simulations"][0]["branch_results"][0]["mean_inlet_pressure_mmhg"]
            .as_f64()
            .unwrap(),
        expected
    );
    let text = json.to_string();
    assert!(!text.contains(&twin.id().as_uuid().to_string()));
    assert!(!text.contains(&twin.active_revision().id().as_uuid().to_string()));
    let engine = InterventionEngine::new(
        &CpuDeformer,
        &VoronoiCenterlines,
        RevisionOptions {
            centerlines: CenterlineOptions {
                sample_spacing_m: 0.002,
                ..Default::default()
            },
            ..Default::default()
        },
    )
    .unwrap();
    twin.apply_interventions(
        &engine,
        &[Intervention::Stent {
            interval: BranchInterval::new(0, 0.3, 0.7).unwrap(),
            target_radius: Length::new::<meter>(0.0018),
            blend: Length::new::<meter>(0.0),
            effective_wall: ElasticWall::new(
                Pressure::new::<pascal>(1_200_000.0),
                Length::new::<meter>(0.0002),
                0.5,
            )
            .unwrap(),
        }],
    )
    .unwrap();
    let json = serde_json::to_value(projection::project(&twin, context()).unwrap()).unwrap();
    assert!(json["simulations"].as_array().unwrap().is_empty());
    assert_eq!(json["interventions"][0]["start_percent"], 30);
    assert_eq!(json["interventions"][0]["end_percent"], 70);
}

#[test]
fn comparison_study_admission_and_projection_are_all_or_nothing() {
    use hemo_core::boundary::FlowRestriction;
    use hemo_geom::extraction::{CenterlineOptions, VoronoiCenterlines};
    use hemo_intervene::{
        CpuDeformer,
        revision::{Intervention, InterventionEngine, RevisionOptions},
    };
    use hemo_twin_state::comparison::AssumptionScenario;
    let source = twin();
    let engine = InterventionEngine::new(
        &CpuDeformer,
        &VoronoiCenterlines,
        RevisionOptions {
            centerlines: CenterlineOptions {
                sample_spacing_m: 0.002,
                ..Default::default()
            },
            ..Default::default()
        },
    )
    .unwrap();
    let action = Intervention::Occlude {
        branch_id: 0,
        restriction: FlowRestriction::ResistanceMultiplier(10.0),
    };
    let scenarios = || {
        let mut other = source.configuration().clone();
        other.assembly.reference_pressure =
            hemo_core::Pressure::new::<hemo_core::uom::si::pressure::pascal>(11_000.0);
        vec![
            AssumptionScenario {
                name: "PrivateMarkerOne".into(),
                configuration: source.configuration().clone(),
            },
            AssumptionScenario {
                name: "PrivateMarkerTwo".into(),
                configuration: other,
            },
        ]
    };
    let mut invalid = context();
    invalid.cardiac_output =
        hemo_core::VolumeRate::new::<hemo_core::uom::si::volume_rate::cubic_meter_per_second>(0.0);
    assert!(
        projection::prepare_comparison_study(
            &source,
            invalid,
            &engine,
            std::slice::from_ref(&action),
            scenarios()
        )
        .is_err()
    );
    assert_eq!(source.generation(), 0);
    assert!(!source.simulation_in_progress());
    let mut study =
        projection::prepare_comparison_study(&source, context(), &engine, &[action], scenarios())
            .unwrap()
            .execute(request())
            .unwrap();
    let cases = projection::project_comparison_study(&study, context()).unwrap();
    assert_eq!(cases.scenarios.len(), 2);
    let mut ids = std::collections::BTreeSet::new();
    for pair in &cases.scenarios {
        assert!(ids.insert(pair.baseline.id()));
        assert!(ids.insert(pair.candidate.id()));
        let a = serde_json::to_string(&pair.baseline).unwrap();
        let b = serde_json::to_string(&pair.candidate).unwrap();
        for text in [&a, &b] {
            assert!(!text.contains("PrivateMarker"));
            assert!(!text.contains(&source.id().as_uuid().to_string()));
        }
    }
    let retained = cases.into_study().unwrap();
    assert_eq!(retained.pairs().len(), 2);
    let journal_bytes = serde_json::to_string(&retained).unwrap();
    assert!(!journal_bytes.contains("PrivateMarker"));
    assert!(!journal_bytes.contains(&source.id().as_uuid().to_string()));
    let directory = tempfile::tempdir().unwrap();
    let studies =
        hemo_dataset::study::FileStudyJournal::open(directory.path().join("studies")).unwrap();
    let pairs =
        hemo_dataset::comparison::FilePairJournal::open(directory.path().join("pairs")).unwrap();
    let dataset = FileDataset::open(directory.path().join("public")).unwrap();
    let receipt =
        hemo_dataset::study::publish_study(&studies, &pairs, &dataset, &retained).unwrap();
    assert_eq!(receipt.study.study_id, retained.id());
    assert_eq!(receipt.pairs.len(), 2);
    assert_eq!(dataset.list(None, 10).unwrap().len(), 4);
    let second = &mut study.scenarios[1].comparison;
    second.source_generation += 1;
    assert!(matches!(
        projection::project_comparison_study(&study, context()),
        Err(hemo_core::Error::InvalidInput(
            "comparison study scenario mismatch"
        ))
    ));
    study.scenarios[1].comparison.source_generation -= 1;
    let original_baseline = study.scenarios[1].comparison.baseline.clone();
    study.scenarios[1].comparison.baseline = study.scenarios[0].comparison.baseline.clone();
    assert!(matches!(
        projection::project_comparison_study(&study, context()),
        Err(hemo_core::Error::InvalidInput(
            "comparison study scenario identity reused"
        ))
    ));
    study.scenarios[1].comparison.baseline = original_baseline;
    study.scenarios[1].comparison.window_start_s = -1.0;
    assert!(matches!(
        projection::project_comparison_study(&study, context()),
        Err(hemo_core::Error::InvalidInput(
            "comparison observation window"
        ))
    ));
    assert!(projection::project_comparison_study(&study, invalid).is_err());
    assert_eq!(source.generation(), 0);
    assert!(source.latest_result().is_none());
}

#[test]
fn comparison_retention_admission_and_projection_keep_both_cases_separate() {
    use hemo_core::boundary::FlowRestriction;
    use hemo_dataset::comparison::PairJournal;
    use hemo_geom::extraction::{CenterlineOptions, VoronoiCenterlines};
    use hemo_intervene::{
        CpuDeformer,
        revision::{Intervention, InterventionEngine, RevisionOptions},
    };
    let mut source = twin();
    let engine = InterventionEngine::new(
        &CpuDeformer,
        &VoronoiCenterlines,
        RevisionOptions {
            centerlines: CenterlineOptions {
                sample_spacing_m: 0.002,
                ..Default::default()
            },
            ..Default::default()
        },
    )
    .unwrap();
    let action = Intervention::Occlude {
        branch_id: 0,
        restriction: FlowRestriction::ResistanceMultiplier(10.0),
    };
    let mut invalid = context();
    invalid.cardiac_output =
        hemo_core::VolumeRate::new::<hemo_core::uom::si::volume_rate::cubic_meter_per_second>(0.0);
    assert!(matches!(
        projection::prepare_comparison(&source, invalid, &engine, std::slice::from_ref(&action)),
        Err(hemo_twin_state::TwinError::Model(
            hemo_core::Error::InvalidInput(_)
        ))
    ));
    assert_eq!(source.generation(), 0);
    assert!(!source.simulation_in_progress());
    let job =
        projection::prepare_comparison(&source, context(), &engine, std::slice::from_ref(&action))
            .unwrap();
    let original_revision = source.active_revision().id();
    source.apply_interventions(&engine, &[action]).unwrap();
    assert_ne!(source.active_revision().id(), original_revision);
    let mut result = job.execute(request()).unwrap();
    assert_eq!(result.baseline_revision.id(), original_revision);
    assert_eq!(result.source_generation, 0);
    let cases = projection::project_comparison(&result, context()).unwrap();
    assert_ne!(cases.baseline.id(), cases.candidate.id());
    let a = serde_json::to_value(&cases.baseline).unwrap();
    let b = serde_json::to_value(&cases.candidate).unwrap();
    assert_eq!(a["schema_version"], 2);
    assert_eq!(b["schema_version"], 2);
    assert_eq!(a["inputs"], b["inputs"]);
    assert!(a["interventions"].as_array().unwrap().is_empty());
    assert_eq!(b["interventions"][0]["kind"], "occlusion");
    for (case, run) in [(&a, &result.baseline), (&b, &result.candidate)] {
        let integral: f64 = run
            .frames
            .windows(2)
            .map(|f| {
                0.5 * (f[1].time_seconds - f[0].time_seconds)
                    * (f[0].branches[0].inlet_pressure.value
                        + f[1].branches[0].inlet_pressure.value)
            })
            .sum();
        let pressure =
            hemo_core::Pressure::new::<hemo_core::uom::si::pressure::pascal>(integral / 0.01);
        let generalized = (hemo_core::pressure_to_mmhg(pressure) / 5.0).round() * 5.0;
        assert_eq!(
            case["simulations"][0]["branch_results"][0]["mean_inlet_pressure_mmhg"]
                .as_f64()
                .unwrap(),
            generalized
        );
    }
    for case in [&a, &b] {
        assert_eq!(case["simulations"].as_array().unwrap().len(), 1);
        assert_eq!(case["simulations"][0]["window"]["duration_ms"], 10);
        assert_eq!(case["simulations"][0]["window"]["samples"], 6);
        assert_eq!(case["simulations"][0]["mean_flow_location"], "inlet");
        assert_eq!(case["simulations"][0]["hyperemic"], false);
        let text = case.to_string();
        for private in [
            result.source_twin.as_uuid(),
            result.source_revision.as_uuid(),
            result.baseline.twin_id.as_uuid(),
            result.candidate.twin_id.as_uuid(),
            result.baseline.run_id,
            result.candidate.run_id,
            result.candidate_revision.id().as_uuid(),
        ] {
            assert!(!text.contains(&private.to_string()));
        }
    }
    let base_id = cases.baseline.id();
    let candidate_id = cases.candidate.id();
    let pair = cases.into_pair().unwrap();
    let directory = tempfile::tempdir().unwrap();
    let private = directory.path().join("private");
    let public = directory.path().join("public");
    let journal = hemo_dataset::comparison::FilePairJournal::open(&private).unwrap();
    let dataset = FileDataset::open(&public).unwrap();
    let receipt = hemo_dataset::comparison::publish_pair(&journal, &dataset, &pair).unwrap();
    assert_eq!(receipt.baseline.case_id, base_id);
    assert_eq!(receipt.candidate.case_id, candidate_id);
    drop(journal);
    let journal = hemo_dataset::comparison::FilePairJournal::open(&private).unwrap();
    assert_eq!(
        hemo_dataset::comparison::recover_pair(&journal, &dataset, pair.id()).unwrap(),
        receipt
    );
    assert_eq!(journal.list(None, 10).unwrap(), vec![pair.id()]);
    result.window_start_s = -1.0;
    assert!(matches!(
        projection::project_comparison(&result, context()),
        Err(hemo_core::Error::InvalidInput(
            "comparison observation window"
        ))
    ));
    result.window_start_s = 0.0;
    result.candidate = result.baseline.clone();
    assert!(matches!(
        projection::project_comparison(&result, context()),
        Err(hemo_core::Error::InvalidInput(
            "comparison scenario provenance"
        ))
    ));
}
