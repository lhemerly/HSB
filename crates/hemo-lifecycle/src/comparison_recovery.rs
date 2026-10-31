//! Single-owner reconciliation for a private de-identified comparison journal.
//! This is a host component, not an authenticated session or transport API.
use hemo_dataset::{
    DatasetRepository, StoreError,
    comparison::{
        DeidentifiedPair, PairJournal, PairJournalLease, PublishedPairReceipt, publish_pair,
        recover_pair,
    },
};
use std::sync::{Arc, Mutex};
use uuid::Uuid;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum RecoveryStatus {
    Ready,
    /// All IDs through this cursor succeeded during the current scan.
    Recovering {
        after: Option<Uuid>,
    },
}

#[derive(Debug, thiserror::Error)]
pub enum ComparisonPublisherError {
    #[error("comparison journal recovery must finish before submission")]
    RecoveryRequired,
    #[error("comparison publisher lock failed")]
    Lock,
    #[error(
        "comparison publication outcome is uncertain; retain the original pair and inspect recovery"
    )]
    Pending {
        pair_id: Uuid,
        #[source]
        source: StoreError,
    },
    #[error(transparent)]
    Storage(#[from] StoreError),
}

pub struct ComparisonRecoveryOutcome {
    pub pair_id: Uuid,
    pub result: Result<PublishedPairReceipt, StoreError>,
}

/// Owns one journal's coordination lease for its lifetime. All journal writers
/// must honor that lease. Publication is serialized with startup reconciliation.
pub struct ComparisonPublisher {
    journal: Arc<dyn PairJournal>,
    dataset: Arc<dyn DatasetRepository>,
    _lease: PairJournalLease,
    state: Mutex<RecoveryStatus>,
}
impl ComparisonPublisher {
    pub fn new(
        journal: Arc<dyn PairJournal>,
        dataset: Arc<dyn DatasetRepository>,
    ) -> Result<Self, StoreError> {
        let lease = journal.claim_coordinator()?;
        let state = if journal.list(None, 1)?.is_empty() {
            RecoveryStatus::Ready
        } else {
            RecoveryStatus::Recovering { after: None }
        };
        Ok(Self {
            journal,
            dataset,
            _lease: lease,
            state: Mutex::new(state),
        })
    }
    /// Compare the actual shared repository allocation used by this publisher.
    pub fn uses_dataset(&self, dataset: &Arc<dyn DatasetRepository>) -> bool {
        Arc::ptr_eq(&self.dataset, dataset)
    }
    pub fn status(&self) -> Result<RecoveryStatus, ComparisonPublisherError> {
        Ok(*self
            .state
            .lock()
            .map_err(|_| ComparisonPublisherError::Lock)?)
    }
    /// On any storage failure, retain the original pair for a later identical
    /// retry. If staging took effect, the recovery scan can also find it.
    pub fn submit(
        &self,
        pair: &DeidentifiedPair,
    ) -> Result<PublishedPairReceipt, ComparisonPublisherError> {
        let mut state = self
            .state
            .lock()
            .map_err(|_| ComparisonPublisherError::Lock)?;
        if *state != RecoveryStatus::Ready {
            return Err(ComparisonPublisherError::RecoveryRequired);
        }
        match publish_pair(self.journal.as_ref(), self.dataset.as_ref(), pair) {
            Ok(receipt) => Ok(receipt),
            Err(source) => {
                *state = RecoveryStatus::Recovering { after: None };
                Err(ComparisonPublisherError::Pending {
                    pair_id: pair.id(),
                    source,
                })
            }
        }
    }
    /// Reconcile the next sorted page, stopping at the first failure. A full
    /// successful scan is required before new submissions are admitted. The
    /// journal is permanent, so startup scans include previously published pairs.
    pub fn recover_next(
        &self,
        limit: usize,
    ) -> Result<Vec<ComparisonRecoveryOutcome>, ComparisonPublisherError> {
        if !(1..=1000).contains(&limit) {
            return Err(StoreError::SizeLimit.into());
        }
        let mut state = self
            .state
            .lock()
            .map_err(|_| ComparisonPublisherError::Lock)?;
        let RecoveryStatus::Recovering { mut after } = *state else {
            return Ok(Vec::new());
        };
        let ids = self.journal.list(after, limit)?;
        if ids.len() > limit
            || ids
                .iter()
                .any(|id| after.is_some_and(|cursor| *id <= cursor))
            || ids.windows(2).any(|w| w[0] >= w[1])
        {
            return Err(StoreError::InvalidRecord.into());
        }
        let mut outcomes = Vec::with_capacity(ids.len());
        for id in ids {
            let result = recover_pair(self.journal.as_ref(), self.dataset.as_ref(), id);
            let success = result.is_ok();
            outcomes.push(ComparisonRecoveryOutcome {
                pair_id: id,
                result,
            });
            if !success {
                return Ok(outcomes);
            }
            after = Some(id);
            *state = RecoveryStatus::Recovering { after };
        }
        let next = self.journal.list(after, 1)?;
        if next.len() > 1
            || next
                .iter()
                .any(|id| after.is_some_and(|cursor| *id <= cursor))
        {
            return Err(StoreError::InvalidRecord.into());
        }
        if next.is_empty() {
            *state = RecoveryStatus::Ready;
        }
        Ok(outcomes)
    }
}
