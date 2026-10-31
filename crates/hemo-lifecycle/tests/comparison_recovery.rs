#[allow(dead_code)]
mod common;
use common::{context, twin};
use hemo_dataset::{
    DatasetRepository, DeidentifiedCase, FileDataset, Receipt, StoreError,
    comparison::{
        DeidentifiedPair, FilePairJournal, PairJournal, PairJournalLease, PairReceipt,
        stage_pair_verified,
    },
};
use hemo_lifecycle::{comparison_recovery::*, projection};
use std::sync::{
    Arc,
    atomic::{AtomicBool, Ordering},
};
use uuid::Uuid;

fn pair() -> DeidentifiedPair {
    let source = twin();
    DeidentifiedPair::new(
        projection::project(&source, context()).unwrap(),
        projection::project(&source, context()).unwrap(),
    )
    .unwrap()
}
struct FaultDataset {
    inner: FileDataset,
    failed_id: Uuid,
    fail: AtomicBool,
}
impl DatasetRepository for FaultDataset {
    fn put(&self, case: &DeidentifiedCase) -> Result<Receipt, StoreError> {
        if case.id() == self.failed_id && self.fail.load(Ordering::Acquire) {
            return Err(std::io::Error::from(std::io::ErrorKind::Interrupted).into());
        }
        self.inner.put(case)
    }
    fn get_json(&self, id: Uuid) -> Result<Vec<u8>, StoreError> {
        self.inner.get_json(id)
    }
    fn list(&self, after: Option<Uuid>, limit: usize) -> Result<Vec<Uuid>, StoreError> {
        self.inner.list(after, limit)
    }
}

#[test]
fn recovery_blocks_submission_and_retries_the_first_failed_pair_without_skipping() {
    let root = tempfile::tempdir().unwrap();
    let journal = Arc::new(FilePairJournal::open(root.path().join("private")).unwrap());
    let first = pair();
    let second = pair();
    let mut ordered = [&first, &second];
    ordered.sort_by_key(|p| p.id());
    for p in ordered {
        stage_pair_verified(journal.as_ref(), p).unwrap();
    }
    let dataset = Arc::new(FaultDataset {
        inner: FileDataset::open(root.path().join("public")).unwrap(),
        failed_id: ordered[1].candidate().id(),
        fail: AtomicBool::new(true),
    });
    let manager = ComparisonPublisher::new(journal.clone(), dataset.clone()).unwrap();
    assert!(matches!(
        ComparisonPublisher::new(journal.clone(), dataset.clone()),
        Err(StoreError::Busy)
    ));
    assert_eq!(
        manager.status().unwrap(),
        RecoveryStatus::Recovering { after: None }
    );
    assert!(matches!(
        manager.submit(&pair()),
        Err(ComparisonPublisherError::RecoveryRequired)
    ));
    let outcomes = manager.recover_next(10).unwrap();
    assert_eq!(outcomes.len(), 2);
    assert_eq!(outcomes[0].pair_id, ordered[0].id());
    assert!(outcomes[0].result.is_ok());
    assert_eq!(outcomes[1].pair_id, ordered[1].id());
    assert!(outcomes[1].result.is_err());
    assert_eq!(
        manager.status().unwrap(),
        RecoveryStatus::Recovering {
            after: Some(ordered[0].id())
        }
    );
    dataset.fail.store(false, Ordering::Release);
    let retry = manager.recover_next(1).unwrap();
    assert_eq!(retry.len(), 1);
    assert_eq!(retry[0].pair_id, ordered[1].id());
    assert!(retry[0].result.is_ok());
    assert_eq!(manager.status().unwrap(), RecoveryStatus::Ready);
    assert_eq!(dataset.list(None, 10).unwrap().len(), 4);
    let third = pair();
    let receipt = manager.submit(&third).unwrap();
    assert_eq!(receipt.pair.pair_id, third.id());
    drop(manager);
    let manager = ComparisonPublisher::new(journal.clone(), dataset.clone()).unwrap();
    assert_eq!(
        manager.status().unwrap(),
        RecoveryStatus::Recovering { after: None }
    );
    let mut recovered = Vec::new();
    while manager.status().unwrap() != RecoveryStatus::Ready {
        for outcome in manager.recover_next(1).unwrap() {
            assert!(outcome.result.is_ok());
            recovered.push(outcome.pair_id);
        }
    }
    assert_eq!(recovered.len(), 3);
    assert_eq!(dataset.list(None, 10).unwrap().len(), 6);
    assert!(matches!(
        manager.recover_next(0),
        Err(ComparisonPublisherError::Storage(StoreError::SizeLimit))
    ));
}

struct FaultJournal {
    inner: FilePairJournal,
    fail: AtomicBool,
}
impl PairJournal for FaultJournal {
    fn claim_coordinator(&self) -> Result<PairJournalLease, StoreError> {
        self.inner.claim_coordinator()
    }
    fn stage(&self, pair: &DeidentifiedPair) -> Result<PairReceipt, StoreError> {
        if self.fail.swap(false, Ordering::AcqRel) {
            return Err(std::io::Error::from(std::io::ErrorKind::Interrupted).into());
        }
        self.inner.stage(pair)
    }
    fn load(&self, id: Uuid) -> Result<DeidentifiedPair, StoreError> {
        self.inner.load(id)
    }
    fn list(&self, after: Option<Uuid>, limit: usize) -> Result<Vec<Uuid>, StoreError> {
        self.inner.list(after, limit)
    }
}
#[test]
fn uncertain_pre_stage_failure_requires_original_pair_for_retry() {
    let root = tempfile::tempdir().unwrap();
    let journal = Arc::new(FaultJournal {
        inner: FilePairJournal::open(root.path().join("private")).unwrap(),
        fail: AtomicBool::new(true),
    });
    let dataset = Arc::new(FileDataset::open(root.path().join("public")).unwrap());
    let manager = ComparisonPublisher::new(journal.clone(), dataset.clone()).unwrap();
    let pair = pair();
    assert!(
        matches!(manager.submit(&pair), Err(ComparisonPublisherError::Pending { pair_id, .. }) if pair_id == pair.id())
    );
    assert_eq!(
        manager.status().unwrap(),
        RecoveryStatus::Recovering { after: None }
    );
    assert!(manager.recover_next(5).unwrap().is_empty());
    assert_eq!(manager.status().unwrap(), RecoveryStatus::Ready);
    assert!(dataset.list(None, 10).unwrap().is_empty());
    let receipt = manager.submit(&pair).unwrap();
    assert_eq!(receipt.pair.pair_id, pair.id());
    assert_eq!(dataset.list(None, 10).unwrap().len(), 2);
}
