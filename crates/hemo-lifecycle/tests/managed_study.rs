#[allow(dead_code)]
mod common;
use common::{ManualClock, context, request, twin};
use hemo_core::{Pressure, boundary::FlowRestriction, uom::si::pressure::pascal};
use hemo_dataset::{
    DatasetRepository, DeidentifiedCase, FileCheckpoints, FileDataset, FileOutbox, Receipt,
    StoreError,
    comparison::{FilePairJournal, PairJournalLease},
    policy::{COMPARISON_POLICY_VERSION, STUDY_POLICY_VERSION},
    study::{DeidentifiedStudy, FileStudyJournal, StudyJournal, StudyReceipt},
};
use hemo_geom::extraction::{CenterlineOptions, VoronoiCenterlines};
use hemo_intervene::{
    CpuDeformer,
    revision::{Intervention, InterventionEngine, RevisionOptions},
};
use hemo_lifecycle::{comparison_recovery::ComparisonPublisher, study_recovery::StudyPublisher, *};
use hemo_twin_state::comparison::AssumptionScenario;
use std::{
    result::Result,
    sync::{
        Arc,
        atomic::{AtomicBool, AtomicUsize, Ordering},
    },
    time::Duration,
};
use uuid::Uuid;

fn engine() -> InterventionEngine<'static> {
    InterventionEngine::new(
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
    .unwrap()
}
fn action() -> Intervention {
    Intervention::Occlude {
        branch_id: 0,
        restriction: FlowRestriction::ResistanceMultiplier(10.0),
    }
}
fn scenarios() -> Vec<AssumptionScenario> {
    let first = twin().configuration().clone();
    let mut second = first.clone();
    second.assembly.reference_pressure = Pressure::new::<pascal>(11_000.0);
    vec![
        AssumptionScenario {
            name: "base".into(),
            configuration: first,
        },
        AssumptionScenario {
            name: "high".into(),
            configuration: second,
        },
    ]
}
fn options() -> SessionOptions {
    SessionOptions {
        idle_ttl: Duration::from_millis(10),
        completed_ttl: Duration::from_secs(1),
        maximum_entries: 10,
        maintenance_batch: 4,
    }
}
struct FaultJournal {
    inner: FileStudyJournal,
    fail: AtomicBool,
    after_write: bool,
}
impl StudyJournal for FaultJournal {
    fn claim_coordinator(&self) -> Result<PairJournalLease, StoreError> {
        self.inner.claim_coordinator()
    }
    fn stage(&self, study: &DeidentifiedStudy) -> Result<StudyReceipt, StoreError> {
        if self.fail.load(Ordering::Acquire) {
            if self.after_write {
                self.inner.stage(study)?;
            }
            return Err(std::io::Error::from(std::io::ErrorKind::Interrupted).into());
        }
        self.inner.stage(study)
    }
    fn load(&self, id: Uuid) -> Result<DeidentifiedStudy, StoreError> {
        self.inner.load(id)
    }
    fn list(&self, after: Option<Uuid>, limit: usize) -> Result<Vec<Uuid>, StoreError> {
        self.inner.list(after, limit)
    }
}
fn setup(
    root: &std::path::Path,
    fail: bool,
    after_write: bool,
) -> (
    SessionRegistry,
    Arc<FileDataset>,
    Arc<ManualClock>,
    Arc<FaultJournal>,
) {
    let repo = Arc::new(FileDataset::open(root.join("public")).unwrap());
    let repository: Arc<dyn DatasetRepository> = repo.clone();
    let pairs = Arc::new(
        ComparisonPublisher::new(
            Arc::new(FilePairJournal::open(root.join("pairs")).unwrap()),
            repository.clone(),
        )
        .unwrap(),
    );
    let journal = Arc::new(FaultJournal {
        inner: FileStudyJournal::open(root.join("studies")).unwrap(),
        fail: AtomicBool::new(fail),
        after_write,
    });
    let studies = Arc::new(StudyPublisher::new(journal.clone(), pairs.clone()).unwrap());
    let clock = Arc::new(ManualClock::default());
    let registry = SessionRegistry::new_with_studies(
        repository,
        Arc::new(FileOutbox::open(root.join("outbox")).unwrap()),
        Arc::new(FileCheckpoints::open(root.join("checkpoints")).unwrap()),
        clock.clone(),
        options(),
        pairs,
        studies,
    )
    .unwrap();
    (registry, repo, clock, journal)
}

#[test]
fn pending_study_is_owner_scoped_and_recovers_after_expiry() {
    for after_write in [false, true] {
        let root = tempfile::tempdir().unwrap();
        let (registry, repo, clock, journal) = setup(root.path(), true, after_write);
        let owner = OwnerId::default();
        let other = OwnerId::default();
        let id = registry.insert(owner, twin(), context()).unwrap();
        assert!(matches!(
            registry.prepare_study(id, other, &engine(), &[], scenarios(), STUDY_POLICY_VERSION),
            Err(SessionError::NotFound)
        ));
        assert!(matches!(
            registry.prepare_study(
                id,
                owner,
                &engine(),
                &[],
                scenarios(),
                COMPARISON_POLICY_VERSION
            ),
            Err(SessionError::Model(hemo_core::Error::InvalidInput(_)))
        ));
        let job = registry
            .prepare_study(
                id,
                owner,
                &engine(),
                &[action()],
                scenarios(),
                STUDY_POLICY_VERSION,
            )
            .unwrap();
        let job_id = match registry.study_status(id, owner).unwrap() {
            ManagedStudyStatus::Running { job_id } => job_id,
            _ => panic!("expected running"),
        };
        assert!(matches!(
            registry.cancel_study_for_job(id, owner, Uuid::new_v4()),
            Err(SessionError::NotFound)
        ));
        assert!(matches!(
            registry.prepare_comparison(id, owner, &engine(), &[], COMPARISON_POLICY_VERSION),
            Err(SessionError::Twin(hemo_twin_state::TwinError::Busy))
        ));
        let study_id = match registry.commit_study(job.execute(request())).unwrap() {
            ManagedStudyOutcome::Pending { study_id } => study_id,
            _ => panic!("expected pending"),
        };
        assert_eq!(
            registry.status(id, owner).unwrap().study,
            Some(ManagedStudyStatus::Pending { study_id })
        );
        assert!(matches!(
            registry.study_status(id, other),
            Err(SessionError::NotFound)
        ));
        assert!(matches!(
            registry.read_study(id, owner, study_id),
            Err(SessionError::StudyRetentionPending)
        ));
        assert!(matches!(
            registry.release_study(id, owner, study_id),
            Err(SessionError::StudyRetentionPending)
        ));
        assert!(matches!(
            registry.retry_study_for(id, owner, Uuid::new_v4()),
            Err(SessionError::NotFound)
        ));
        assert!(matches!(
            registry.cancel_study_for_job(id, owner, job_id),
            Err(SessionError::NotFound)
        ));
        assert!(matches!(
            registry.prepare_simulation(id, owner),
            Err(SessionError::StudyRetentionPending)
        ));
        assert!(matches!(
            registry.close(id, owner, CloseReason::Explicit),
            Err(SessionError::StudyRetentionPending)
        ));
        assert!(repo.list(None, 10).unwrap().is_empty());
        clock.set_ms(11);
        assert!(matches!(
            registry.retry_study_for(id, owner, study_id).unwrap(),
            ManagedStudyOutcome::Pending { .. }
        ));
        journal.fail.store(false, Ordering::Release);
        for _ in 0..8 {
            registry.sweep().unwrap();
            if registry.study_status(id, owner).unwrap()
                == (ManagedStudyStatus::Published { study_id })
            {
                break;
            }
        }
        assert_eq!(
            registry.study_status(id, owner).unwrap(),
            ManagedStudyStatus::Published { study_id }
        );
        assert_eq!(
            registry.status(id, owner).unwrap().expires_at,
            Duration::from_millis(1011)
        );
        let (first, receipt) = registry.read_study(id, owner, study_id).unwrap();
        let (second, again) = registry.read_study(id, owner, study_id).unwrap();
        assert!(Arc::ptr_eq(&first, &second));
        assert_eq!(receipt, again);
        assert_eq!(receipt.study.study_id, study_id);
        assert_eq!(receipt.pairs.len(), 2);
        assert_eq!(first.scenarios.len(), 2);
        assert_eq!(repo.list(None, 10).unwrap().len(), 4);
        assert!(matches!(
            registry.release_study(id, owner, Uuid::new_v4()),
            Err(SessionError::NotFound)
        ));
        registry.release_study(id, owner, study_id).unwrap();
        assert_eq!(
            registry.study_status(id, owner).unwrap(),
            ManagedStudyStatus::Idle
        );
        assert!(registry.close(id, owner, CloseReason::Explicit).is_ok());
    }
}

#[test]
fn study_cancellation_mutation_and_abandoned_leases_are_isolated() {
    let root = tempfile::tempdir().unwrap();
    let (registry, repo, _, _) = setup(root.path(), false, false);
    let owner = OwnerId::default();
    let id = registry.insert(owner, twin(), context()).unwrap();
    let job = registry
        .prepare_study(id, owner, &engine(), &[], scenarios(), STUDY_POLICY_VERSION)
        .unwrap();
    let old_id = match registry.study_status(id, owner).unwrap() {
        ManagedStudyStatus::Running { job_id } => job_id,
        _ => unreachable!(),
    };
    assert!(registry.cancel_study_for_job(id, owner, old_id).unwrap());
    let replacement = registry
        .prepare_study(id, owner, &engine(), &[], scenarios(), STUDY_POLICY_VERSION)
        .unwrap();
    let handle = replacement.cancellation_handle();
    assert!(matches!(
        registry.cancel_study_for_job(id, owner, old_id),
        Err(SessionError::NotFound)
    ));
    assert!(matches!(
        registry.commit_study(job.execute(request())),
        Err(SessionError::Twin(
            hemo_twin_state::TwinError::StaleSimulation
        ))
    ));
    assert!(!handle.is_cancelled());
    let config = registry
        .read(id, owner, |t| t.configuration().clone())
        .unwrap();
    registry.reconfigure(id, owner, config).unwrap();
    assert!(handle.is_cancelled());
    assert!(matches!(
        registry.commit_study(replacement.execute(request())),
        Err(SessionError::Twin(
            hemo_twin_state::TwinError::StaleSimulation
        ))
    ));
    let abandoned = registry
        .prepare_study(id, owner, &engine(), &[], scenarios(), STUDY_POLICY_VERSION)
        .unwrap();
    let completion = abandoned.execute(request());
    drop(completion);
    assert_eq!(
        registry.study_status(id, owner).unwrap(),
        ManagedStudyStatus::Idle
    );
    let fresh = registry
        .prepare_study(id, owner, &engine(), &[], scenarios(), STUDY_POLICY_VERSION)
        .unwrap();
    drop(fresh);
    assert_eq!(
        registry.study_status(id, owner).unwrap(),
        ManagedStudyStatus::Idle
    );
    assert!(repo.list(None, 10).unwrap().is_empty());
    let running = registry
        .prepare_study(id, owner, &engine(), &[], scenarios(), STUDY_POLICY_VERSION)
        .unwrap();
    let handle = running.cancellation_handle();
    registry.close(id, owner, CloseReason::Explicit).unwrap();
    assert!(handle.is_cancelled());
    assert!(matches!(
        registry.commit_study(running.execute(request())),
        Err(SessionError::Closed)
    ));
}

#[test]
fn pending_study_does_not_starve_other_expired_sessions() {
    let root = tempfile::tempdir().unwrap();
    let (registry, repo, clock, journal) = setup(root.path(), true, false);
    let owner = OwnerId::default();
    let pending = registry.insert(owner, twin(), context()).unwrap();
    let other = registry.insert(owner, twin(), context()).unwrap();
    let completion = registry
        .prepare_study(
            pending,
            owner,
            &engine(),
            &[],
            scenarios(),
            STUDY_POLICY_VERSION,
        )
        .unwrap()
        .execute(request());
    let study_id = match registry.commit_study(completion).unwrap() {
        ManagedStudyOutcome::Pending { study_id } => study_id,
        _ => unreachable!(),
    };
    clock.set_ms(11);
    registry.sweep().unwrap();
    assert_eq!(
        registry.study_status(pending, owner).unwrap(),
        ManagedStudyStatus::Pending { study_id }
    );
    assert!(matches!(
        registry.status(other, owner).unwrap().state,
        SessionState::Published { .. }
    ));
    assert_eq!(repo.list(None, 10).unwrap().len(), 1);
    journal.fail.store(false, Ordering::Release);
    for _ in 0..8 {
        registry.sweep().unwrap();
        if registry.study_status(pending, owner).unwrap()
            == (ManagedStudyStatus::Published { study_id })
        {
            break;
        }
    }
    assert_eq!(
        registry.study_status(pending, owner).unwrap(),
        ManagedStudyStatus::Published { study_id }
    );
    assert_eq!(repo.list(None, 10).unwrap().len(), 5);
}

#[test]
fn registry_rejects_a_mismatched_pair_publisher() {
    let root = tempfile::tempdir().unwrap();
    let repository: Arc<dyn DatasetRepository> =
        Arc::new(FileDataset::open(root.path().join("public")).unwrap());
    let a = Arc::new(
        ComparisonPublisher::new(
            Arc::new(FilePairJournal::open(root.path().join("pairs-a")).unwrap()),
            repository.clone(),
        )
        .unwrap(),
    );
    let b = Arc::new(
        ComparisonPublisher::new(
            Arc::new(FilePairJournal::open(root.path().join("pairs-b")).unwrap()),
            repository.clone(),
        )
        .unwrap(),
    );
    let studies = Arc::new(
        StudyPublisher::new(
            Arc::new(FileStudyJournal::open(root.path().join("studies")).unwrap()),
            a.clone(),
        )
        .unwrap(),
    );
    let outbox = Arc::new(FileOutbox::open(root.path().join("outbox")).unwrap());
    let checkpoints = Arc::new(FileCheckpoints::open(root.path().join("checkpoints")).unwrap());
    let clock = Arc::new(ManualClock::default());
    assert!(matches!(
        SessionRegistry::new_with_studies(
            repository.clone(),
            outbox.clone(),
            checkpoints.clone(),
            clock.clone(),
            options(),
            b,
            studies.clone()
        ),
        Err(SessionError::Model(hemo_core::Error::InvalidInput(
            "study pair publisher mismatch"
        )))
    ));
    let registry = SessionRegistry::new_with_studies(
        repository,
        outbox,
        checkpoints,
        clock,
        options(),
        a,
        studies,
    )
    .unwrap();
    assert!(registry.studies_enabled());
}

#[test]
fn mapped_assumptions_are_derived_under_the_session_lock() {
    let root = tempfile::tempdir().unwrap();
    let (registry, _, _, _) = setup(root.path(), false, false);
    let registry = Arc::new(registry);
    let owner = OwnerId::default();
    let id = registry.insert(owner, twin(), context()).unwrap();
    let (entered_tx, entered_rx) = std::sync::mpsc::channel();
    let (release_tx, release_rx) = std::sync::mpsc::channel();
    let preparing = registry.clone();
    let worker = std::thread::spawn(move || {
        preparing.prepare_study_mapped(
            id,
            owner,
            &engine(),
            &[],
            |source| {
                let configuration = source.configuration().clone();
                entered_tx.send(()).unwrap();
                release_rx.recv().unwrap();
                Ok(vec![AssumptionScenario {
                    name: "mapped".into(),
                    configuration,
                }])
            },
            STUDY_POLICY_VERSION,
        )
    });
    entered_rx.recv_timeout(Duration::from_secs(2)).unwrap();
    let mut config = twin().configuration().clone();
    config.assembly.reference_pressure = Pressure::new::<pascal>(12_000.0);
    let changing = registry.clone();
    let (done_tx, done_rx) = std::sync::mpsc::channel();
    let mutation = std::thread::spawn(move || {
        let result = changing.reconfigure(id, owner, config);
        done_tx.send(result).unwrap();
    });
    assert!(matches!(
        done_rx.recv_timeout(Duration::from_millis(50)),
        Err(std::sync::mpsc::RecvTimeoutError::Timeout)
    ));
    release_tx.send(()).unwrap();
    let job = worker.join().unwrap().unwrap();
    done_rx
        .recv_timeout(Duration::from_secs(2))
        .unwrap()
        .unwrap();
    mutation.join().unwrap();
    assert!(job.cancellation_handle().is_cancelled());
    assert!(matches!(
        registry.commit_study(job.execute(request())),
        Err(SessionError::Twin(
            hemo_twin_state::TwinError::StaleSimulation
        ))
    ));
}

#[test]
fn published_study_is_repeatable_until_identity_pinned_release() {
    let root = tempfile::tempdir().unwrap();
    let (registry, repo, _, _) = setup(root.path(), false, false);
    let owner = OwnerId::default();
    let id = registry.insert(owner, twin(), context()).unwrap();
    let completion = registry
        .prepare_study(
            id,
            owner,
            &engine(),
            &[action()],
            scenarios(),
            STUDY_POLICY_VERSION,
        )
        .unwrap()
        .execute(request());
    let (result, receipt) = match registry.commit_study(completion).unwrap() {
        ManagedStudyOutcome::Published { result, receipt } => (result, receipt),
        _ => panic!("expected publication"),
    };
    let study_id = receipt.study.study_id;
    assert_eq!(result.scenarios.len(), 2);
    assert_eq!(receipt.pairs.len(), 2);
    assert_eq!(
        registry.study_status(id, owner).unwrap(),
        ManagedStudyStatus::Published { study_id }
    );
    assert_eq!(repo.list(None, 10).unwrap().len(), 4);
    let (again, second_receipt) = registry.read_study(id, owner, study_id).unwrap();
    assert!(Arc::ptr_eq(&result, &again));
    assert_eq!(receipt, second_receipt);
    assert!(
        matches!(registry.retry_study_for(id, owner, study_id).unwrap(), ManagedStudyOutcome::Published { receipt: r, .. } if r == receipt)
    );
    registry.release_study(id, owner, study_id).unwrap();
    assert!(matches!(
        registry.read_study(id, owner, study_id),
        Err(SessionError::NotFound)
    ));
    let pair = registry
        .prepare_comparison(id, owner, &engine(), &[], COMPARISON_POLICY_VERSION)
        .unwrap();
    drop(pair);
    assert_eq!(repo.list(None, 10).unwrap().len(), 4);
}

struct LateFailureRepository {
    inner: FileDataset,
    calls: AtomicUsize,
    fail: AtomicBool,
}
impl DatasetRepository for LateFailureRepository {
    fn put(&self, case: &DeidentifiedCase) -> Result<Receipt, StoreError> {
        let index = self.calls.fetch_add(1, Ordering::AcqRel);
        let receipt = self.inner.put(case)?;
        if index == 2 && self.fail.swap(false, Ordering::AcqRel) {
            return Err(std::io::Error::from(std::io::ErrorKind::Interrupted).into());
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

#[test]
fn late_after_effect_failure_retries_the_same_study_and_cases() {
    let root = tempfile::tempdir().unwrap();
    let repo = Arc::new(LateFailureRepository {
        inner: FileDataset::open(root.path().join("public")).unwrap(),
        calls: AtomicUsize::new(0),
        fail: AtomicBool::new(true),
    });
    let repository: Arc<dyn DatasetRepository> = repo.clone();
    let pairs = Arc::new(
        ComparisonPublisher::new(
            Arc::new(FilePairJournal::open(root.path().join("pairs")).unwrap()),
            repository.clone(),
        )
        .unwrap(),
    );
    let studies = Arc::new(
        StudyPublisher::new(
            Arc::new(FileStudyJournal::open(root.path().join("studies")).unwrap()),
            pairs.clone(),
        )
        .unwrap(),
    );
    let registry = SessionRegistry::new_with_studies(
        repository,
        Arc::new(FileOutbox::open(root.path().join("outbox")).unwrap()),
        Arc::new(FileCheckpoints::open(root.path().join("checkpoints")).unwrap()),
        Arc::new(ManualClock::default()),
        options(),
        pairs,
        studies,
    )
    .unwrap();
    let owner = OwnerId::default();
    let id = registry.insert(owner, twin(), context()).unwrap();
    let completion = registry
        .prepare_study(id, owner, &engine(), &[], scenarios(), STUDY_POLICY_VERSION)
        .unwrap()
        .execute(request());
    let study_id = match registry.commit_study(completion).unwrap() {
        ManagedStudyOutcome::Pending { study_id } => study_id,
        _ => panic!("expected pending"),
    };
    let initial = repo.list(None, 10).unwrap();
    assert_eq!(initial.len(), 3);
    let mut outcome = None;
    for _ in 0..8 {
        if let ManagedStudyOutcome::Published { receipt, .. } =
            registry.retry_study_for(id, owner, study_id).unwrap()
        {
            outcome = Some(receipt);
            break;
        }
    }
    let receipt = outcome.expect("study recovered");
    assert_eq!(receipt.study.study_id, study_id);
    let all = repo.list(None, 10).unwrap();
    assert_eq!(all.len(), 4);
    assert!(initial.iter().all(|id| all.contains(id)));
    assert_eq!(receipt.pairs.len(), 2);
}

#[test]
fn staged_pending_study_recovers_after_registry_restart() {
    let root = tempfile::tempdir().unwrap();
    let (registry, repo, _, journal) = setup(root.path(), true, true);
    let owner = OwnerId::default();
    let id = registry.insert(owner, twin(), context()).unwrap();
    let completion = registry
        .prepare_study(id, owner, &engine(), &[], scenarios(), STUDY_POLICY_VERSION)
        .unwrap()
        .execute(request());
    let study_id = match registry.commit_study(completion).unwrap() {
        ManagedStudyOutcome::Pending { study_id } => study_id,
        _ => panic!("expected pending"),
    };
    let staged = journal.load(study_id).unwrap();
    let original_ids: Vec<_> = staged
        .pairs()
        .iter()
        .flat_map(|p| [p.baseline().id(), p.candidate().id()])
        .collect();
    assert!(repo.list(None, 10).unwrap().is_empty());
    drop(registry);
    drop(journal);
    let pair_journal = Arc::new(FilePairJournal::open(root.path().join("pairs")).unwrap());
    let studies = Arc::new(FileStudyJournal::open(root.path().join("studies")).unwrap());
    let repository: Arc<dyn DatasetRepository> = repo.clone();
    let pairs = Arc::new(ComparisonPublisher::new(pair_journal, repository).unwrap());
    let publisher = StudyPublisher::new(studies, pairs).unwrap();
    for _ in 0..10 {
        if publisher.status().unwrap().is_ready() {
            break;
        }
        let batch = publisher.recover_next(1).unwrap();
        assert!(batch.pairs.iter().all(|p| p.result.is_ok()));
        assert!(batch.studies.iter().all(|s| s.result.is_ok()));
    }
    assert!(publisher.status().unwrap().is_ready());
    let recovered = repo.list(None, 10).unwrap();
    assert_eq!(recovered.len(), 4);
    assert!(original_ids.iter().all(|id| recovered.contains(id)));
}

#[test]
fn reaper_retries_pending_study_and_preserves_read_grace() {
    let root = tempfile::tempdir().unwrap();
    let (registry, repo, clock, journal) = setup(root.path(), true, false);
    let registry = Arc::new(registry);
    let owner = OwnerId::default();
    let id = registry.insert(owner, twin(), context()).unwrap();
    let completion = registry
        .prepare_study(id, owner, &engine(), &[], scenarios(), STUDY_POLICY_VERSION)
        .unwrap()
        .execute(request());
    let study_id = match registry.commit_study(completion).unwrap() {
        ManagedStudyOutcome::Pending { study_id } => study_id,
        _ => unreachable!(),
    };
    clock.set_ms(11);
    let reaper = registry.start_reaper(Duration::from_millis(10)).unwrap();
    let until = std::time::Instant::now() + Duration::from_secs(3);
    while reaper.health().pending_failure_observations == 0 && std::time::Instant::now() < until {
        std::thread::sleep(Duration::from_millis(10));
    }
    assert!(reaper.health().pending_failure_observations > 0);
    assert_eq!(
        registry.study_status(id, owner).unwrap(),
        ManagedStudyStatus::Pending { study_id }
    );
    journal.fail.store(false, Ordering::Release);
    while registry.study_status(id, owner).unwrap() != (ManagedStudyStatus::Published { study_id })
        && std::time::Instant::now() < until
    {
        std::thread::sleep(Duration::from_millis(10));
    }
    assert_eq!(
        registry.study_status(id, owner).unwrap(),
        ManagedStudyStatus::Published { study_id }
    );
    assert_eq!(
        registry.status(id, owner).unwrap().expires_at,
        Duration::from_millis(1011)
    );
    assert_eq!(
        registry
            .read_study(id, owner, study_id)
            .unwrap()
            .1
            .pairs
            .len(),
        2
    );
    assert_eq!(repo.list(None, 10).unwrap().len(), 4);
    reaper.stop().unwrap();
}
