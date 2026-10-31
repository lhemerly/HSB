#[allow(dead_code)]
mod common;
use common::{ManualClock, context, request, twin};
use hemo_core::boundary::FlowRestriction;
use hemo_dataset::{
    DatasetRepository, DeidentifiedCase, FileCheckpoints, FileDataset, FileOutbox, Receipt,
    StoreError, comparison::FilePairJournal, policy::COMPARISON_POLICY_VERSION,
};
use hemo_geom::extraction::{CenterlineOptions, VoronoiCenterlines};
use hemo_intervene::{
    CpuDeformer,
    revision::{Intervention, InterventionEngine, RevisionOptions},
};
use hemo_lifecycle::{comparison_recovery::ComparisonPublisher, *};
use std::{
    sync::{
        Arc,
        atomic::{AtomicBool, AtomicUsize, Ordering},
    },
    time::Duration,
};
use uuid::Uuid;

struct FaultRepository {
    inner: FileDataset,
    fail_candidate: AtomicBool,
    calls: AtomicUsize,
}
impl DatasetRepository for FaultRepository {
    fn put(&self, case: &DeidentifiedCase) -> std::result::Result<Receipt, StoreError> {
        let n = self.calls.fetch_add(1, Ordering::AcqRel);
        if n == 1 && self.fail_candidate.swap(false, Ordering::AcqRel) {
            return Err(std::io::Error::from(std::io::ErrorKind::Interrupted).into());
        }
        self.inner.put(case)
    }
    fn get_json(&self, id: Uuid) -> std::result::Result<Vec<u8>, StoreError> {
        self.inner.get_json(id)
    }
    fn list(
        &self,
        after: Option<Uuid>,
        limit: usize,
    ) -> std::result::Result<Vec<Uuid>, StoreError> {
        self.inner.list(after, limit)
    }
}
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
fn options() -> SessionOptions {
    SessionOptions {
        idle_ttl: Duration::from_millis(10),
        completed_ttl: Duration::from_secs(1),
        maximum_entries: 10,
        maintenance_batch: 4,
    }
}
fn setup(
    root: &std::path::Path,
    fail: bool,
) -> (SessionRegistry, Arc<FaultRepository>, Arc<ManualClock>) {
    let repo = Arc::new(FaultRepository {
        inner: FileDataset::open(root.join("public")).unwrap(),
        fail_candidate: AtomicBool::new(fail),
        calls: AtomicUsize::new(0),
    });
    let repository: Arc<dyn DatasetRepository> = repo.clone();
    let publisher = Arc::new(
        ComparisonPublisher::new(
            Arc::new(FilePairJournal::open(root.join("pairs")).unwrap()),
            repository.clone(),
        )
        .unwrap(),
    );
    let clock = Arc::new(ManualClock::default());
    let registry = SessionRegistry::new_with_comparisons(
        repository,
        Arc::new(FileOutbox::open(root.join("outbox")).unwrap()),
        Arc::new(FileCheckpoints::open(root.join("checkpoints")).unwrap()),
        clock.clone(),
        options(),
        publisher,
    )
    .unwrap();
    (registry, repo, clock)
}
#[test]
fn managed_comparison_retains_exact_pending_pair_and_retries_after_expiry() {
    let root = tempfile::tempdir().unwrap();
    let (registry, repo, clock) = setup(root.path(), true);
    let owner = OwnerId::default();
    let other = OwnerId::default();
    let id = registry.insert(owner, twin(), context()).unwrap();
    assert!(matches!(
        registry.prepare_comparison(id, other, &engine(), &[], "wrong"),
        Err(SessionError::NotFound)
    ));
    assert!(matches!(
        registry.prepare_comparison(id, owner, &engine(), &[], "wrong"),
        Err(SessionError::Model(hemo_core::Error::InvalidInput(_)))
    ));
    let job = registry
        .prepare_comparison(id, owner, &engine(), &[action()], COMPARISON_POLICY_VERSION)
        .unwrap();
    assert!(matches!(
        registry.comparison_status(id, owner).unwrap(),
        ManagedComparisonStatus::Running { .. }
    ));
    assert!(matches!(
        registry.prepare_comparison(id, owner, &engine(), &[], COMPARISON_POLICY_VERSION),
        Err(SessionError::Twin(hemo_twin_state::TwinError::Busy))
    ));
    let completion = job.execute(request());
    let outcome = registry.commit_comparison(completion).unwrap();
    let pair_id = match outcome {
        ManagedComparisonOutcome::Pending { pair_id } => pair_id,
        _ => panic!("expected pending"),
    };
    assert_eq!(
        registry.comparison_status(id, owner).unwrap(),
        ManagedComparisonStatus::Pending { pair_id }
    );
    assert!(matches!(
        registry.comparison_status(id, other),
        Err(SessionError::NotFound)
    ));
    assert!(matches!(
        registry.retry_comparison(id, other),
        Err(SessionError::NotFound)
    ));
    assert!(matches!(
        registry.close(id, owner, CloseReason::Explicit),
        Err(SessionError::ComparisonRetentionPending)
    ));
    assert!(matches!(
        registry.cancel_comparison(id, owner),
        Err(SessionError::ComparisonRetentionPending)
    ));
    assert!(matches!(
        registry.release_comparison(id, owner, pair_id),
        Err(SessionError::ComparisonRetentionPending)
    ));
    assert!(matches!(
        registry.prepare_simulation(id, owner),
        Err(SessionError::ComparisonRetentionPending)
    ));
    assert_eq!(repo.list(None, 10).unwrap().len(), 1);
    clock.set_ms(11);
    let outcome = registry.retry_comparison(id, owner).unwrap();
    match outcome {
        ManagedComparisonOutcome::Published { result, receipt } => {
            assert_eq!(receipt.pair.pair_id, pair_id);
            assert_eq!(result.source_twin.as_uuid(), id);
            assert_ne!(receipt.baseline.case_id, receipt.candidate.case_id);
        }
        ManagedComparisonOutcome::Pending { .. } => panic!("expected successful retry"),
    }
    assert_eq!(repo.list(None, 10).unwrap().len(), 2);
    assert_eq!(
        registry.comparison_status(id, owner).unwrap(),
        ManagedComparisonStatus::Published { pair_id }
    );
    assert_eq!(
        registry.status(id, owner).unwrap().expires_at,
        Duration::from_millis(1011)
    );
    assert!(matches!(registry.retry_comparison(id, owner).unwrap(),
        ManagedComparisonOutcome::Published { receipt, .. } if receipt.pair.pair_id == pair_id));
    registry.release_comparison(id, owner, pair_id).unwrap();
    assert_eq!(
        registry.comparison_status(id, owner).unwrap(),
        ManagedComparisonStatus::Idle
    );
    assert!(registry.close(id, owner, CloseReason::Explicit).is_ok());
}

#[test]
fn published_comparison_can_be_read_again_until_pair_specific_release() {
    let root = tempfile::tempdir().unwrap();
    let (registry, repo, clock) = setup(root.path(), false);
    let owner = OwnerId::default();
    let other = OwnerId::default();
    let id = registry.insert(owner, twin(), context()).unwrap();
    let completion = registry
        .prepare_comparison(id, owner, &engine(), &[action()], COMPARISON_POLICY_VERSION)
        .unwrap()
        .execute(request());
    let (result, receipt) = match registry.commit_comparison(completion).unwrap() {
        ManagedComparisonOutcome::Published { result, receipt } => (result, receipt),
        _ => panic!("expected direct publication"),
    };
    let pair_id = receipt.pair.pair_id;
    // A lost original response can be recovered without publishing a new pair.
    for _ in 0..2 {
        match registry.retry_comparison(id, owner).unwrap() {
            ManagedComparisonOutcome::Published {
                result: again,
                receipt: again_receipt,
            } => {
                assert!(Arc::ptr_eq(&result, &again));
                assert_eq!(receipt, again_receipt);
            }
            _ => panic!("expected repeatable result"),
        }
    }
    assert_eq!(repo.list(None, 10).unwrap().len(), 2);
    assert_eq!(
        registry.status(id, owner).unwrap().expires_at,
        Duration::from_secs(1)
    );
    registry.read_status(id, owner, |_| ()).unwrap();
    assert_eq!(
        registry.status(id, owner).unwrap().expires_at,
        Duration::from_secs(1)
    );
    assert!(matches!(
        registry.retry_comparison(id, other),
        Err(SessionError::NotFound)
    ));
    assert!(matches!(
        registry.release_comparison(id, other, pair_id),
        Err(SessionError::NotFound)
    ));
    assert!(matches!(
        registry.release_comparison(id, owner, Uuid::new_v4()),
        Err(SessionError::NotFound)
    ));
    assert!(matches!(
        registry.prepare_comparison(id, owner, &engine(), &[], COMPARISON_POLICY_VERSION),
        Err(SessionError::Twin(hemo_twin_state::TwinError::Busy))
    ));
    registry.release_comparison(id, owner, pair_id).unwrap();
    let next = registry
        .prepare_comparison(id, owner, &engine(), &[], COMPARISON_POLICY_VERSION)
        .unwrap()
        .execute(request());
    let next_pair = match registry.commit_comparison(next).unwrap() {
        ManagedComparisonOutcome::Published { receipt, .. } => receipt.pair.pair_id,
        _ => panic!("expected second publication"),
    };
    assert_ne!(next_pair, pair_id);
    assert!(matches!(
        registry.release_comparison(id, owner, pair_id),
        Err(SessionError::NotFound)
    ));
    assert_eq!(
        registry.comparison_status(id, owner).unwrap(),
        ManagedComparisonStatus::Published { pair_id: next_pair }
    );
    clock.set_ms(1001);
    assert!(matches!(
        registry.retry_comparison(id, owner),
        Err(SessionError::Expired)
    ));
    assert!(matches!(
        registry.comparison_status(id, owner),
        Err(SessionError::Closed)
    ));
    assert_eq!(repo.list(None, 10).unwrap().len(), 5); // two pairs and the session case
}

#[test]
fn managed_comparison_cancels_stale_work_and_dropped_reservations() {
    let root = tempfile::tempdir().unwrap();
    let (registry, repo, _) = setup(root.path(), false);
    let owner = OwnerId::default();
    let id = registry.insert(owner, twin(), context()).unwrap();
    let abandoned = registry
        .prepare_comparison(id, owner, &engine(), &[], COMPARISON_POLICY_VERSION)
        .unwrap();
    let cancel = abandoned.cancellation_handle();
    drop(abandoned);
    assert!(cancel.is_cancelled());
    let job = registry
        .prepare_comparison(id, owner, &engine(), &[], COMPARISON_POLICY_VERSION)
        .unwrap();
    let cancel = job.cancellation_handle();
    let completion = job.execute(request());
    let run = registry
        .prepare_simulation(id, owner)
        .unwrap()
        .execute(request());
    registry.commit_simulation(run).unwrap();
    assert!(cancel.is_cancelled());
    assert!(matches!(
        registry.commit_comparison(completion),
        Err(SessionError::Twin(
            hemo_twin_state::TwinError::StaleSimulation
        ))
    ));
    assert!(repo.list(None, 10).unwrap().is_empty());
    let job = registry
        .prepare_comparison(id, owner, &engine(), &[], COMPARISON_POLICY_VERSION)
        .unwrap();
    let cancel = job.cancellation_handle();
    assert!(registry.close(id, owner, CloseReason::Explicit).is_ok());
    assert!(cancel.is_cancelled());
    drop(job);
}

#[test]
fn managed_comparison_rejects_wrong_repository_and_expired_completion() {
    let root = tempfile::tempdir().unwrap();
    let repo: Arc<dyn DatasetRepository> =
        Arc::new(FileDataset::open(root.path().join("public-a")).unwrap());
    let other: Arc<dyn DatasetRepository> =
        Arc::new(FileDataset::open(root.path().join("public-b")).unwrap());
    let publisher = Arc::new(
        ComparisonPublisher::new(
            Arc::new(FilePairJournal::open(root.path().join("pairs")).unwrap()),
            other,
        )
        .unwrap(),
    );
    assert!(matches!(
        SessionRegistry::new_with_comparisons(
            repo,
            Arc::new(FileOutbox::open(root.path().join("outbox-a")).unwrap()),
            Arc::new(FileCheckpoints::open(root.path().join("checkpoints-a")).unwrap()),
            Arc::new(ManualClock::default()),
            options(),
            publisher
        ),
        Err(SessionError::Model(hemo_core::Error::InvalidInput(
            "comparison repository mismatch"
        )))
    ));
    let (registry, repo, clock) = setup(&root.path().join("other"), false);
    let owner = OwnerId::default();
    let id = registry.insert(owner, twin(), context()).unwrap();
    let job = registry
        .prepare_comparison(id, owner, &engine(), &[], COMPARISON_POLICY_VERSION)
        .unwrap();
    let cancellation = job.cancellation_handle();
    let completion = job.execute(request());
    clock.set_ms(11);
    assert!(matches!(
        registry.commit_comparison(completion),
        Err(SessionError::Expired)
    ));
    assert!(cancellation.is_cancelled());
    // Expiry publishes the pre-existing session case, but no pair cases.
    assert_eq!(repo.list(None, 10).unwrap().len(), 1);
}

#[test]
fn managed_comparison_drop_of_completion_releases_reservation() {
    let root = tempfile::tempdir().unwrap();
    let (registry, repo, _) = setup(root.path(), false);
    let owner = OwnerId::default();
    let id = registry.insert(owner, twin(), context()).unwrap();
    let job = registry
        .prepare_comparison(id, owner, &engine(), &[], COMPARISON_POLICY_VERSION)
        .unwrap();
    let cancellation = job.cancellation_handle();
    let completion = job.execute(request());
    drop(completion);
    assert!(cancellation.is_cancelled());
    assert_eq!(
        registry.comparison_status(id, owner).unwrap(),
        ManagedComparisonStatus::Idle
    );
    let replacement = registry
        .prepare_comparison(id, owner, &engine(), &[], COMPARISON_POLICY_VERSION)
        .unwrap();
    assert!(registry.cancel_comparison(id, owner).unwrap());
    assert!(replacement.cancellation_handle().is_cancelled());
    assert!(repo.list(None, 10).unwrap().is_empty());
}

#[test]
fn pending_comparison_does_not_block_expiry_of_other_sessions() {
    let root = tempfile::tempdir().unwrap();
    let (registry, repo, clock) = setup(root.path(), true);
    let owner = OwnerId::default();
    let pending = registry.insert(owner, twin(), context()).unwrap();
    let other = registry.insert(owner, twin(), context()).unwrap();
    let completion = registry
        .prepare_comparison(
            pending,
            owner,
            &engine(),
            &[action()],
            COMPARISON_POLICY_VERSION,
        )
        .unwrap()
        .execute(request());
    let pair_id = match registry.commit_comparison(completion).unwrap() {
        ManagedComparisonOutcome::Pending { pair_id } => pair_id,
        _ => panic!("expected pending"),
    };
    clock.set_ms(11);
    let swept = registry.sweep().unwrap();
    assert!(swept.iter().any(|status| status.session_id == other
        && matches!(status.state, SessionState::Published { .. })));
    assert_eq!(
        registry.comparison_status(pending, owner).unwrap(),
        ManagedComparisonStatus::Published { pair_id }
    );
    assert_eq!(repo.list(None, 10).unwrap().len(), 3);
    // A completed background result survives subsequent source-state changes.
    let run = registry
        .prepare_simulation(pending, owner)
        .unwrap()
        .execute(request());
    registry.commit_simulation(run).unwrap();
    registry.read_status(pending, owner, |_| ()).unwrap();
    assert_eq!(
        registry.status(pending, owner).unwrap().expires_at,
        Duration::from_millis(1011)
    );
    assert_eq!(
        registry.comparison_status(pending, owner).unwrap(),
        ManagedComparisonStatus::Published { pair_id }
    );
    assert!(!registry.cancel_comparison(pending, owner).unwrap());
    assert!(matches!(
        registry.retry_comparison(pending, owner).unwrap(),
        ManagedComparisonOutcome::Published { receipt, .. } if receipt.pair.pair_id == pair_id
    ));
    assert!(registry.close(pending, owner, CloseReason::Expired).is_ok());
}

#[test]
fn managed_comparison_keeps_identity_after_failure_before_journal_stage() {
    use hemo_dataset::comparison::{DeidentifiedPair, PairJournal, PairJournalLease, PairReceipt};
    struct FaultJournal {
        inner: FilePairJournal,
        fail: AtomicBool,
    }
    impl PairJournal for FaultJournal {
        fn claim_coordinator(&self) -> std::result::Result<PairJournalLease, StoreError> {
            self.inner.claim_coordinator()
        }
        fn stage(&self, pair: &DeidentifiedPair) -> std::result::Result<PairReceipt, StoreError> {
            if self.fail.swap(false, Ordering::AcqRel) {
                return Err(std::io::Error::from(std::io::ErrorKind::Interrupted).into());
            }
            self.inner.stage(pair)
        }
        fn load(&self, id: Uuid) -> std::result::Result<DeidentifiedPair, StoreError> {
            self.inner.load(id)
        }
        fn list(
            &self,
            after: Option<Uuid>,
            limit: usize,
        ) -> std::result::Result<Vec<Uuid>, StoreError> {
            self.inner.list(after, limit)
        }
    }
    let root = tempfile::tempdir().unwrap();
    let repo = Arc::new(FileDataset::open(root.path().join("public")).unwrap());
    let repository: Arc<dyn DatasetRepository> = repo.clone();
    let journal = Arc::new(FaultJournal {
        inner: FilePairJournal::open(root.path().join("pairs")).unwrap(),
        fail: AtomicBool::new(true),
    });
    let publisher =
        Arc::new(ComparisonPublisher::new(journal.clone(), repository.clone()).unwrap());
    let registry = SessionRegistry::new_with_comparisons(
        repository,
        Arc::new(FileOutbox::open(root.path().join("outbox")).unwrap()),
        Arc::new(FileCheckpoints::open(root.path().join("checkpoints")).unwrap()),
        Arc::new(ManualClock::default()),
        options(),
        publisher,
    )
    .unwrap();
    let owner = OwnerId::default();
    let id = registry.insert(owner, twin(), context()).unwrap();
    let completion = registry
        .prepare_comparison(id, owner, &engine(), &[action()], COMPARISON_POLICY_VERSION)
        .unwrap()
        .execute(request());
    let pair_id = match registry.commit_comparison(completion).unwrap() {
        ManagedComparisonOutcome::Pending { pair_id } => pair_id,
        _ => panic!("expected pending"),
    };
    assert!(journal.list(None, 10).unwrap().is_empty());
    assert!(repo.list(None, 10).unwrap().is_empty());
    assert!(matches!(
        registry.close(id, owner, CloseReason::Explicit),
        Err(SessionError::ComparisonRetentionPending)
    ));
    match registry.retry_comparison(id, owner).unwrap() {
        ManagedComparisonOutcome::Published { receipt, .. } => {
            assert_eq!(receipt.pair.pair_id, pair_id)
        }
        _ => panic!("expected published retry"),
    }
    assert_eq!(journal.list(None, 10).unwrap(), vec![pair_id]);
    assert_eq!(repo.list(None, 10).unwrap().len(), 2);
}

#[test]
fn managed_comparison_waits_for_startup_pair_recovery() {
    use hemo_dataset::comparison::{DeidentifiedPair, stage_pair_verified};
    let root = tempfile::tempdir().unwrap();
    let repo: Arc<dyn DatasetRepository> =
        Arc::new(FileDataset::open(root.path().join("public")).unwrap());
    let journal = Arc::new(FilePairJournal::open(root.path().join("pairs")).unwrap());
    let source = twin();
    let pair = DeidentifiedPair::new(
        projection::project(&source, context()).unwrap(),
        projection::project(&source, context()).unwrap(),
    )
    .unwrap();
    stage_pair_verified(journal.as_ref(), &pair).unwrap();
    let publisher = Arc::new(ComparisonPublisher::new(journal, repo.clone()).unwrap());
    let registry = SessionRegistry::new_with_comparisons(
        repo,
        Arc::new(FileOutbox::open(root.path().join("outbox")).unwrap()),
        Arc::new(FileCheckpoints::open(root.path().join("checkpoints")).unwrap()),
        Arc::new(ManualClock::default()),
        options(),
        publisher.clone(),
    )
    .unwrap();
    let owner = OwnerId::default();
    let id = registry.insert(owner, source, context()).unwrap();
    assert!(matches!(
        registry.prepare_comparison(id, owner, &engine(), &[], COMPARISON_POLICY_VERSION),
        Err(SessionError::ComparisonRecoveryRequired)
    ));
    registry.sweep().unwrap();
    assert_eq!(
        publisher.status().unwrap(),
        hemo_lifecycle::comparison_recovery::RecoveryStatus::Ready
    );
    let job = registry
        .prepare_comparison(id, owner, &engine(), &[], COMPARISON_POLICY_VERSION)
        .unwrap();
    assert!(registry.cancel_comparison(id, owner).unwrap());
    assert!(job.cancellation_handle().is_cancelled());
}

#[test]
fn shutdown_attempts_other_sessions_when_one_comparison_is_pending() {
    let root = tempfile::tempdir().unwrap();
    let (registry, repo, _) = setup(root.path(), true);
    let owner = OwnerId::default();
    let pending = registry.insert(owner, twin(), context()).unwrap();
    let other = registry.insert(owner, twin(), context()).unwrap();
    let completion = registry
        .prepare_comparison(
            pending,
            owner,
            &engine(),
            &[action()],
            COMPARISON_POLICY_VERSION,
        )
        .unwrap()
        .execute(request());
    assert!(matches!(
        registry.commit_comparison(completion).unwrap(),
        ManagedComparisonOutcome::Pending { .. }
    ));
    assert!(matches!(
        registry.close_all(),
        Err(SessionError::ComparisonRetentionPending)
    ));
    assert!(matches!(
        registry.status(other, owner).unwrap().state,
        SessionState::Published { .. }
    ));
    assert_eq!(repo.list(None, 10).unwrap().len(), 2);
    assert!(matches!(
        registry.retry_comparison(pending, owner).unwrap(),
        ManagedComparisonOutcome::Published { .. }
    ));
    assert!(registry.close_all().is_ok());
}

#[test]
fn reaper_retries_pending_and_preserves_result_for_owner_grace_period() {
    use hemo_dataset::comparison::{DeidentifiedPair, PairJournal, PairJournalLease, PairReceipt};
    struct BlockingJournal {
        inner: FilePairJournal,
        fail: AtomicBool,
    }
    impl PairJournal for BlockingJournal {
        fn claim_coordinator(&self) -> std::result::Result<PairJournalLease, StoreError> {
            self.inner.claim_coordinator()
        }
        fn stage(&self, pair: &DeidentifiedPair) -> std::result::Result<PairReceipt, StoreError> {
            if self.fail.load(Ordering::Acquire) {
                return Err(std::io::Error::from(std::io::ErrorKind::Interrupted).into());
            }
            self.inner.stage(pair)
        }
        fn load(&self, id: Uuid) -> std::result::Result<DeidentifiedPair, StoreError> {
            self.inner.load(id)
        }
        fn list(
            &self,
            after: Option<Uuid>,
            limit: usize,
        ) -> std::result::Result<Vec<Uuid>, StoreError> {
            self.inner.list(after, limit)
        }
    }
    let root = tempfile::tempdir().unwrap();
    let repo = Arc::new(FileDataset::open(root.path().join("public")).unwrap());
    let repository: Arc<dyn DatasetRepository> = repo.clone();
    let journal = Arc::new(BlockingJournal {
        inner: FilePairJournal::open(root.path().join("pairs")).unwrap(),
        fail: AtomicBool::new(true),
    });
    let publisher =
        Arc::new(ComparisonPublisher::new(journal.clone(), repository.clone()).unwrap());
    let clock = Arc::new(ManualClock::default());
    let registry = Arc::new(
        SessionRegistry::new_with_comparisons(
            repository,
            Arc::new(FileOutbox::open(root.path().join("outbox")).unwrap()),
            Arc::new(FileCheckpoints::open(root.path().join("checkpoints")).unwrap()),
            clock.clone(),
            options(),
            publisher,
        )
        .unwrap(),
    );
    let owner = OwnerId::default();
    let other_owner = OwnerId::default();
    let pending = registry.insert(owner, twin(), context()).unwrap();
    let other = registry.insert(owner, twin(), context()).unwrap();
    let completion = registry
        .prepare_comparison(
            pending,
            owner,
            &engine(),
            &[action()],
            COMPARISON_POLICY_VERSION,
        )
        .unwrap()
        .execute(request());
    let pair_id = match registry.commit_comparison(completion).unwrap() {
        ManagedComparisonOutcome::Pending { pair_id } => pair_id,
        _ => panic!("expected pending"),
    };
    clock.set_ms(11);
    let reaper = registry.start_reaper(Duration::from_millis(10)).unwrap();
    let until = std::time::Instant::now() + Duration::from_secs(3);
    while reaper.health().pending_failure_observations == 0 && std::time::Instant::now() < until {
        std::thread::sleep(Duration::from_millis(10));
    }
    assert!(reaper.health().pending_failure_observations > 0);
    assert_eq!(
        registry.comparison_status(pending, owner).unwrap(),
        ManagedComparisonStatus::Pending { pair_id }
    );
    assert!(matches!(
        registry.status(other, owner).unwrap().state,
        SessionState::Published { .. }
    ));
    assert!(matches!(
        registry.comparison_status(pending, other_owner),
        Err(SessionError::NotFound)
    ));
    journal.fail.store(false, Ordering::Release);
    while registry.comparison_status(pending, owner).unwrap()
        != (ManagedComparisonStatus::Published { pair_id })
        && std::time::Instant::now() < until
    {
        std::thread::sleep(Duration::from_millis(10));
    }
    assert_eq!(
        registry.comparison_status(pending, owner).unwrap(),
        ManagedComparisonStatus::Published { pair_id }
    );
    let status = registry.status(pending, owner).unwrap();
    assert_eq!(
        status.comparison,
        Some(ManagedComparisonStatus::Published { pair_id })
    );
    assert_eq!(status.expires_at, Duration::from_millis(1011));
    clock.set_ms(1010);
    assert!(
        matches!(registry.retry_comparison(pending, owner).unwrap(), ManagedComparisonOutcome::Published { receipt, .. } if receipt.pair.pair_id == pair_id)
    );
    assert_eq!(repo.list(None, 10).unwrap().len(), 3);
    reaper.stop().unwrap();
}

#[test]
fn reaper_recovers_startup_pairs_without_any_live_session() {
    use hemo_dataset::comparison::{DeidentifiedPair, stage_pair_verified};
    use hemo_lifecycle::comparison_recovery::RecoveryStatus;
    let root = tempfile::tempdir().unwrap();
    let repo = Arc::new(FileDataset::open(root.path().join("public")).unwrap());
    let repository: Arc<dyn DatasetRepository> = repo.clone();
    let journal = Arc::new(FilePairJournal::open(root.path().join("pairs")).unwrap());
    let source = twin();
    let pair = DeidentifiedPair::new(
        projection::project(&source, context()).unwrap(),
        projection::project(&source, context()).unwrap(),
    )
    .unwrap();
    stage_pair_verified(journal.as_ref(), &pair).unwrap();
    let publisher = Arc::new(ComparisonPublisher::new(journal, repository.clone()).unwrap());
    let registry = Arc::new(
        SessionRegistry::new_with_comparisons(
            repository,
            Arc::new(FileOutbox::open(root.path().join("outbox")).unwrap()),
            Arc::new(FileCheckpoints::open(root.path().join("checkpoints")).unwrap()),
            Arc::new(ManualClock::default()),
            options(),
            publisher.clone(),
        )
        .unwrap(),
    );
    let reaper = registry.start_reaper(Duration::from_millis(10)).unwrap();
    let until = std::time::Instant::now() + Duration::from_secs(3);
    while publisher.status().unwrap() != RecoveryStatus::Ready && std::time::Instant::now() < until
    {
        std::thread::sleep(Duration::from_millis(10));
    }
    assert_eq!(publisher.status().unwrap(), RecoveryStatus::Ready);
    assert_eq!(repo.list(None, 10).unwrap().len(), 2);
    reaper.stop().unwrap();
}
