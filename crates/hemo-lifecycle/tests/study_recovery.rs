#[allow(dead_code)]
mod common;
use common::{context, twin};
use hemo_dataset::{
    DatasetRepository, DeidentifiedCase, FileDataset, Receipt, StoreError,
    comparison::{DeidentifiedPair, FilePairJournal, PairJournalLease},
    study::{
        DeidentifiedStudy, FileStudyJournal, StudyJournal, StudyReceipt, stage_study_verified,
    },
};
use hemo_lifecycle::{comparison_recovery::*, projection, study_recovery::*};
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
fn study() -> DeidentifiedStudy {
    DeidentifiedStudy::new(vec![pair(), pair()]).unwrap()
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
fn startup_recovery_resumes_pairs_before_advancing_studies() {
    let root = tempfile::tempdir().unwrap();
    let journal = Arc::new(FileStudyJournal::open(root.path().join("studies")).unwrap());
    let pair_journal = Arc::new(FilePairJournal::open(root.path().join("pairs")).unwrap());
    let first = study();
    let second = study();
    let mut ordered = [&first, &second];
    ordered.sort_by_key(|s| s.id());
    for s in ordered {
        stage_study_verified(journal.as_ref(), s).unwrap();
    }
    let dataset = Arc::new(FaultDataset {
        inner: FileDataset::open(root.path().join("public")).unwrap(),
        failed_id: ordered[1].pairs()[1].candidate().id(),
        fail: AtomicBool::new(true),
    });
    let pairs = Arc::new(ComparisonPublisher::new(pair_journal.clone(), dataset.clone()).unwrap());
    let publisher = StudyPublisher::new(journal.clone(), pairs.clone()).unwrap();
    assert!(matches!(
        StudyPublisher::new(journal.clone(), pairs.clone()),
        Err(StoreError::Busy)
    ));
    assert!(!publisher.status().unwrap().is_ready());
    assert!(matches!(
        publisher.submit(&study()),
        Err(StudyPublisherError::RecoveryRequired)
    ));
    let batch = publisher.recover_next(10).unwrap();
    assert!(batch.pairs.is_empty());
    assert_eq!(batch.studies.len(), 2);
    assert_eq!(batch.studies[0].study_id, ordered[0].id());
    assert!(batch.studies[0].result.is_ok());
    assert_eq!(batch.studies[1].study_id, ordered[1].id());
    assert!(batch.studies[1].result.is_err());
    let status = publisher.status().unwrap();
    assert_eq!(
        status.studies,
        RecoveryStatus::Recovering {
            after: Some(ordered[0].id())
        }
    );
    assert_eq!(status.pairs, RecoveryStatus::Recovering { after: None });
    dataset.fail.store(false, Ordering::Release);
    let mut studies_seen = Vec::new();
    for _ in 0..20 {
        if publisher.status().unwrap().is_ready() {
            break;
        }
        let batch = publisher.recover_next(1).unwrap();
        for pair in batch.pairs {
            assert!(pair.result.is_ok());
        }
        for s in batch.studies {
            assert!(s.result.is_ok());
            studies_seen.push(s.study_id);
        }
    }
    assert!(publisher.status().unwrap().is_ready());
    assert_eq!(studies_seen, vec![ordered[1].id()]);
    assert_eq!(dataset.list(None, 100).unwrap().len(), 8);
    let third = study();
    let receipt = publisher.submit(&third).unwrap();
    assert_eq!(receipt.study.study_id, third.id());
    assert_eq!(dataset.list(None, 100).unwrap().len(), 12);
    drop(publisher);
    drop(pairs);
    let pairs = Arc::new(ComparisonPublisher::new(pair_journal.clone(), dataset.clone()).unwrap());
    let publisher = StudyPublisher::new(journal.clone(), pairs).unwrap();
    assert!(!publisher.status().unwrap().is_ready());
    for _ in 0..30 {
        if publisher.status().unwrap().is_ready() {
            break;
        }
        let batch = publisher.recover_next(1).unwrap();
        assert!(batch.pairs.iter().all(|p| p.result.is_ok()));
        assert!(batch.studies.iter().all(|s| s.result.is_ok()));
    }
    assert!(publisher.status().unwrap().is_ready());
    assert_eq!(dataset.list(None, 100).unwrap().len(), 12);
    assert!(matches!(
        publisher.recover_next(0),
        Err(StudyPublisherError::Operation(
            StudyOperationError::Storage(StoreError::SizeLimit)
        ))
    ));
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
        if self.fail.swap(false, Ordering::AcqRel) {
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

#[test]
fn uncertain_study_staging_retains_retry_identity() {
    for after_write in [false, true] {
        let root = tempfile::tempdir().unwrap();
        let journal = Arc::new(FaultJournal {
            inner: FileStudyJournal::open(root.path().join("studies")).unwrap(),
            fail: AtomicBool::new(true),
            after_write,
        });
        let pair_journal = Arc::new(FilePairJournal::open(root.path().join("pairs")).unwrap());
        let dataset = Arc::new(FileDataset::open(root.path().join("public")).unwrap());
        let pairs = Arc::new(ComparisonPublisher::new(pair_journal, dataset.clone()).unwrap());
        let publisher = StudyPublisher::new(journal, pairs).unwrap();
        let input = study();
        assert!(
            matches!(publisher.submit(&input), Err(StudyPublisherError::Pending { study_id, .. }) if study_id == input.id())
        );
        assert!(dataset.list(None, 10).unwrap().is_empty());
        let batch = publisher.recover_next(10).unwrap();
        assert_eq!(batch.studies.len(), usize::from(after_write));
        assert!(batch.studies.iter().all(|s| s.result.is_ok()));
        assert!(publisher.status().unwrap().is_ready());
        if !after_write {
            assert!(dataset.list(None, 10).unwrap().is_empty());
            assert_eq!(publisher.submit(&input).unwrap().study.study_id, input.id());
        }
        assert_eq!(dataset.list(None, 10).unwrap().len(), 4);
    }
}

#[test]
fn pending_pair_recovery_blocks_study_submissions() {
    let root = tempfile::tempdir().unwrap();
    let journal = Arc::new(FileStudyJournal::open(root.path().join("studies")).unwrap());
    let pair_journal = Arc::new(FilePairJournal::open(root.path().join("pairs")).unwrap());
    let existing = pair();
    let dataset = Arc::new(FaultDataset {
        inner: FileDataset::open(root.path().join("public")).unwrap(),
        failed_id: existing.candidate().id(),
        fail: AtomicBool::new(true),
    });
    let pairs = Arc::new(ComparisonPublisher::new(pair_journal, dataset.clone()).unwrap());
    assert!(matches!(
        pairs.submit(&existing),
        Err(ComparisonPublisherError::Pending { .. })
    ));
    let publisher = StudyPublisher::new(journal, pairs).unwrap();
    assert_eq!(publisher.status().unwrap().studies, RecoveryStatus::Ready);
    assert!(!publisher.status().unwrap().is_ready());
    let next = study();
    assert!(matches!(
        publisher.submit(&next),
        Err(StudyPublisherError::RecoveryRequired)
    ));
    dataset.fail.store(false, Ordering::Release);
    let batch = publisher.recover_next(1).unwrap();
    assert_eq!(batch.pairs.len(), 1);
    assert!(batch.pairs[0].result.is_ok());
    assert!(batch.studies.is_empty());
    assert!(publisher.status().unwrap().is_ready());
    assert_eq!(publisher.submit(&next).unwrap().study.study_id, next.id());
    assert_eq!(dataset.list(None, 20).unwrap().len(), 6);
}

struct BadPageJournal {
    inner: FileStudyJournal,
    bad: AtomicBool,
}
impl StudyJournal for BadPageJournal {
    fn claim_coordinator(&self) -> Result<PairJournalLease, StoreError> {
        self.inner.claim_coordinator()
    }
    fn stage(&self, study: &DeidentifiedStudy) -> Result<StudyReceipt, StoreError> {
        self.inner.stage(study)
    }
    fn load(&self, id: Uuid) -> Result<DeidentifiedStudy, StoreError> {
        self.inner.load(id)
    }
    fn list(&self, after: Option<Uuid>, limit: usize) -> Result<Vec<Uuid>, StoreError> {
        let mut ids = self.inner.list(after, limit)?;
        if self.bad.load(Ordering::Acquire) && limit > 1 {
            ids.reverse();
        }
        Ok(ids)
    }
}

#[test]
fn malformed_study_page_does_not_advance_or_publish() {
    let root = tempfile::tempdir().unwrap();
    let journal = Arc::new(BadPageJournal {
        inner: FileStudyJournal::open(root.path().join("studies")).unwrap(),
        bad: AtomicBool::new(true),
    });
    stage_study_verified(journal.as_ref(), &study()).unwrap();
    stage_study_verified(journal.as_ref(), &study()).unwrap();
    let pair_journal = Arc::new(FilePairJournal::open(root.path().join("pairs")).unwrap());
    let dataset = Arc::new(FileDataset::open(root.path().join("public")).unwrap());
    let pairs = Arc::new(ComparisonPublisher::new(pair_journal, dataset.clone()).unwrap());
    let publisher = StudyPublisher::new(journal.clone(), pairs).unwrap();
    assert!(matches!(
        publisher.recover_next(2),
        Err(StudyPublisherError::Operation(
            StudyOperationError::Storage(StoreError::InvalidRecord)
        ))
    ));
    assert_eq!(
        publisher.status().unwrap().studies,
        RecoveryStatus::Recovering { after: None }
    );
    assert!(dataset.list(None, 20).unwrap().is_empty());
    journal.bad.store(false, Ordering::Release);
    let batch = publisher.recover_next(2).unwrap();
    assert_eq!(batch.studies.len(), 2);
    assert!(batch.studies.iter().all(|s| s.result.is_ok()));
    assert!(publisher.status().unwrap().is_ready());
    assert_eq!(dataset.list(None, 20).unwrap().len(), 8);
}
