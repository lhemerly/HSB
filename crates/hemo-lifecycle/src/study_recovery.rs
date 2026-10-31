//! Bounded coordination of private study recovery and shared pair publication.
//! This component does not provide authentication, consent or a transport API.
use crate::comparison_recovery::{
    ComparisonPublisher, ComparisonPublisherError, ComparisonRecoveryOutcome, RecoveryStatus,
};
use hemo_dataset::{
    StoreError,
    comparison::PairJournalLease,
    study::{DeidentifiedStudy, PublishedStudyReceipt, StudyJournal, stage_study_verified},
};
use std::sync::{Arc, Mutex};
use uuid::Uuid;

/// A study scan and its shared pair publisher must both be ready for submission.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct StudyRecoveryStatus {
    pub studies: RecoveryStatus,
    pub pairs: RecoveryStatus,
}
impl StudyRecoveryStatus {
    pub fn is_ready(self) -> bool {
        self.studies == RecoveryStatus::Ready && self.pairs == RecoveryStatus::Ready
    }
}

#[derive(Debug, thiserror::Error)]
pub enum StudyOperationError {
    #[error(transparent)]
    Storage(#[from] StoreError),
    #[error(transparent)]
    Pair(#[from] ComparisonPublisherError),
}

#[derive(Debug, thiserror::Error)]
pub enum StudyPublisherError {
    #[error("study and pair journal recovery must finish before submission")]
    RecoveryRequired,
    #[error("study publisher lock failed")]
    Lock,
    #[error(
        "study publication outcome is uncertain; retain the original study and inspect recovery"
    )]
    Pending {
        study_id: Uuid,
        #[source]
        source: StudyOperationError,
    },
    #[error(transparent)]
    Operation(#[from] StudyOperationError),
}

pub struct StudyRecoveryOutcome {
    pub study_id: Uuid,
    pub result: Result<PublishedStudyReceipt, StudyOperationError>,
}

/// A call recovers up to `limit` existing pair records first. It advances the
/// study scan only when pair recovery is ready, then attempts at most `limit`
/// studies, each containing at most eight pairs.
pub struct StudyRecoveryBatch {
    pub pairs: Vec<ComparisonRecoveryOutcome>,
    pub studies: Vec<StudyRecoveryOutcome>,
}

/// Holds the study lease and shares the sole pair publisher and its pair lease.
/// All study writers must honor the study lease. The existing pair publisher
/// can continue serving its own owner-scoped comparisons.
pub struct StudyPublisher {
    journal: Arc<dyn StudyJournal>,
    pairs: Arc<ComparisonPublisher>,
    _lease: PairJournalLease,
    state: Mutex<RecoveryStatus>,
}
impl StudyPublisher {
    pub fn uses_pair_publisher(&self, publisher: &Arc<ComparisonPublisher>) -> bool {
        Arc::ptr_eq(&self.pairs, publisher)
    }
    pub fn new(
        journal: Arc<dyn StudyJournal>,
        pairs: Arc<ComparisonPublisher>,
    ) -> Result<Self, StoreError> {
        let lease = journal.claim_coordinator()?;
        let first = journal.list(None, 1)?;
        if first.len() > 1 {
            return Err(StoreError::InvalidRecord);
        }
        let state = if first.is_empty() {
            RecoveryStatus::Ready
        } else {
            RecoveryStatus::Recovering { after: None }
        };
        Ok(Self {
            journal,
            pairs,
            _lease: lease,
            state: Mutex::new(state),
        })
    }

    pub fn status(&self) -> Result<StudyRecoveryStatus, StudyPublisherError> {
        let state = self.state.lock().map_err(|_| StudyPublisherError::Lock)?;
        let pairs = self.pairs.status().map_err(StudyOperationError::from)?;
        Ok(StudyRecoveryStatus {
            studies: *state,
            pairs,
        })
    }

    fn publish(
        &self,
        study: &DeidentifiedStudy,
    ) -> Result<PublishedStudyReceipt, StudyOperationError> {
        let receipt = stage_study_verified(self.journal.as_ref(), study)?;
        let mut pairs = Vec::with_capacity(study.pairs().len());
        for pair in study.pairs() {
            pairs.push(self.pairs.submit(pair)?);
        }
        Ok(PublishedStudyReceipt {
            study: receipt,
            pairs,
        })
    }

    /// A failed call can have staged the study or published individual cases.
    /// Keep the original study for retry even if no journal entry is found.
    pub fn submit(
        &self,
        study: &DeidentifiedStudy,
    ) -> Result<PublishedStudyReceipt, StudyPublisherError> {
        let mut state = self.state.lock().map_err(|_| StudyPublisherError::Lock)?;
        if *state != RecoveryStatus::Ready
            || self.pairs.status().map_err(StudyOperationError::from)? != RecoveryStatus::Ready
        {
            return Err(StudyPublisherError::RecoveryRequired);
        }
        match self.publish(study) {
            Ok(receipt) => Ok(receipt),
            Err(source) => {
                *state = RecoveryStatus::Recovering { after: None };
                Err(StudyPublisherError::Pending {
                    study_id: study.id(),
                    source,
                })
            }
        }
    }

    pub fn recover_next(&self, limit: usize) -> Result<StudyRecoveryBatch, StudyPublisherError> {
        if !(1..=1000).contains(&limit) {
            return Err(StudyOperationError::Storage(StoreError::SizeLimit).into());
        }
        let mut state = self.state.lock().map_err(|_| StudyPublisherError::Lock)?;
        let mut batch = StudyRecoveryBatch {
            pairs: Vec::new(),
            studies: Vec::new(),
        };
        if self.pairs.status().map_err(StudyOperationError::from)? != RecoveryStatus::Ready {
            batch.pairs = self
                .pairs
                .recover_next(limit)
                .map_err(StudyOperationError::from)?;
            if self.pairs.status().map_err(StudyOperationError::from)? != RecoveryStatus::Ready {
                return Ok(batch);
            }
        }
        let RecoveryStatus::Recovering { mut after } = *state else {
            return Ok(batch);
        };
        let ids = self
            .journal
            .list(after, limit)
            .map_err(StudyOperationError::from)?;
        if ids.len() > limit
            || ids
                .iter()
                .any(|id| after.is_some_and(|cursor| *id <= cursor))
            || ids.windows(2).any(|w| w[0] >= w[1])
        {
            return Err(StudyOperationError::Storage(StoreError::InvalidRecord).into());
        }
        for id in ids {
            let result = self
                .journal
                .load(id)
                .map_err(StudyOperationError::from)
                .and_then(|study| {
                    if study.id() != id {
                        return Err(StudyOperationError::Storage(StoreError::InvalidRecord));
                    }
                    self.publish(&study)
                });
            let success = result.is_ok();
            batch.studies.push(StudyRecoveryOutcome {
                study_id: id,
                result,
            });
            if !success {
                return Ok(batch);
            }
            after = Some(id);
            *state = RecoveryStatus::Recovering { after };
        }
        let next = self
            .journal
            .list(after, 1)
            .map_err(StudyOperationError::from)?;
        if next.len() > 1
            || next
                .iter()
                .any(|id| after.is_some_and(|cursor| *id <= cursor))
        {
            return Err(StudyOperationError::Storage(StoreError::InvalidRecord).into());
        }
        if next.is_empty() {
            *state = RecoveryStatus::Ready;
        }
        Ok(batch)
    }
}
