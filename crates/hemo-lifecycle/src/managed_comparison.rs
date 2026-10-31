//! Owner-scoped comparison reservations and retention retry.
use super::*;
use crate::comparison_recovery::{ComparisonPublisher, RecoveryStatus};
use hemo_dataset::comparison::{DeidentifiedPair, PublishedPairReceipt};
use hemo_twin_state::comparison::{ComparisonCancellation, ComparisonJob, ComparisonResult};

pub(super) enum ComparisonSlot {
    Running {
        token: Uuid,
        generation: u64,
        cancellation: ComparisonCancellation,
    },
    Pending {
        pair: Box<DeidentifiedPair>,
        result: Box<ComparisonResult>,
    },
    Completed {
        result: Arc<ComparisonResult>,
        receipt: PublishedPairReceipt,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ManagedComparisonStatus {
    Idle,
    Running { job_id: Uuid },
    Pending { pair_id: Uuid },
    Published { pair_id: Uuid },
}

/// Results are released only after both generalized cases and the private pair
/// association have been verified as durable. Pending retains the same IDs.
pub enum ManagedComparisonOutcome {
    Published {
        result: Arc<ComparisonResult>,
        receipt: PublishedPairReceipt,
    },
    Pending {
        pair_id: Uuid,
    },
}

struct ComparisonLease(ComparisonCancellation);
impl Drop for ComparisonLease {
    fn drop(&mut self) {
        self.0.cancel();
    }
}

pub struct ManagedComparisonJob {
    id: Uuid,
    owner: OwnerId,
    token: Uuid,
    job: Option<ComparisonJob>,
    lease: Option<ComparisonLease>,
}
impl ManagedComparisonJob {
    pub fn cancellation_handle(&self) -> ComparisonCancellation {
        self.job
            .as_ref()
            .expect("owned comparison job")
            .cancellation_handle()
    }
    pub fn execute(mut self, request: SimulationRequest) -> ManagedComparisonCompletion {
        let result = self
            .job
            .take()
            .expect("owned comparison job")
            .execute(request);
        ManagedComparisonCompletion {
            id: self.id,
            owner: self.owner,
            token: self.token,
            result: Some(result),
            lease: self.lease.take(),
        }
    }
}

pub struct ManagedComparisonCompletion {
    id: Uuid,
    owner: OwnerId,
    token: Uuid,
    result: Option<std::result::Result<ComparisonResult, TwinError>>,
    lease: Option<ComparisonLease>,
}

impl Drop for Active {
    fn drop(&mut self) {
        if let Some(ComparisonSlot::Running { cancellation, .. }) = self.comparison.take() {
            cancellation.cancel();
        }
        if let Some(super::managed_study::StudySlot::Running { cancellation, .. }) =
            self.study.take()
        {
            cancellation.cancel();
        }
    }
}

impl SessionRegistry {
    /// Reserve one isolated comparison under the owning session. The separate
    /// acknowledgment covers the private association between generalized cases.
    pub fn prepare_comparison(
        &self,
        id: Uuid,
        owner: OwnerId,
        engine: &InterventionEngine<'_>,
        actions: &[Intervention],
        acknowledgment: &str,
    ) -> Result<ManagedComparisonJob> {
        let entry = self.entry(id, owner)?;
        hemo_dataset::policy::check_comparison_acknowledgment(acknowledgment)?;
        let publisher = self
            .comparison_publisher
            .as_ref()
            .ok_or(SessionError::ComparisonsUnavailable)?;
        if !matches!(publisher.status(), Ok(RecoveryStatus::Ready)) {
            return Err(SessionError::ComparisonRecoveryRequired);
        }
        let mut guard = lock(&entry)?;
        if matches!(guard.state, State::Active(_)) && self.clock.now() >= guard.expires {
            drop(guard);
            self.close(id, owner, CloseReason::Expired)?;
            return Err(SessionError::Expired);
        }
        let next_expiry = deadline(self.clock.now(), self.options.idle_ttl)?;
        let State::Active(active) = &mut guard.state else {
            return Err(SessionError::Closed);
        };
        if matches!(&active.comparison, Some(ComparisonSlot::Running { cancellation, .. }) if cancellation.is_cancelled())
        {
            active.comparison = None;
        }
        if matches!(&active.study, Some(super::managed_study::StudySlot::Running { cancellation, .. }) if cancellation.is_cancelled())
        {
            active.study = None;
        }
        if active.study.is_some() {
            return Err(TwinError::Busy.into());
        }
        if active.comparison.is_some() {
            return Err(TwinError::Busy.into());
        }
        self.persist_active(active)?;
        let job =
            crate::projection::prepare_comparison(&active.twin, active.context, engine, actions)?;
        let cancellation = job.cancellation_handle();
        let token = Uuid::new_v4();
        active.comparison = Some(ComparisonSlot::Running {
            token,
            generation: active.twin.generation(),
            cancellation: cancellation.clone(),
        });
        guard.expires = next_expiry;
        Ok(ManagedComparisonJob {
            id,
            owner,
            token,
            job: Some(job),
            lease: Some(ComparisonLease(cancellation)),
        })
    }

    /// Owner-scoped status. Pending pair IDs are never returned to another owner.
    pub fn comparison_status(&self, id: Uuid, owner: OwnerId) -> Result<ManagedComparisonStatus> {
        let entry = self.entry(id, owner)?;
        let guard = lock(&entry)?;
        let State::Active(active) = &guard.state else {
            return Err(SessionError::Closed);
        };
        Ok(match &active.comparison {
            None => ManagedComparisonStatus::Idle,
            Some(ComparisonSlot::Running { cancellation, .. }) if cancellation.is_cancelled() => {
                ManagedComparisonStatus::Idle
            }
            Some(ComparisonSlot::Running { token, .. }) => {
                ManagedComparisonStatus::Running { job_id: *token }
            }
            Some(ComparisonSlot::Pending { pair, .. }) => {
                ManagedComparisonStatus::Pending { pair_id: pair.id() }
            }
            Some(ComparisonSlot::Completed { receipt, .. }) => ManagedComparisonStatus::Published {
                pair_id: receipt.pair.pair_id,
            },
        })
    }

    /// Accept only the matching still-current reservation, then retain the exact
    /// pair until publication succeeds. Expired or stale completions cannot publish.
    pub fn commit_comparison(
        &self,
        mut completion: ManagedComparisonCompletion,
    ) -> Result<ManagedComparisonOutcome> {
        let entry = self.entry(completion.id, completion.owner)?;
        let publisher = self
            .comparison_publisher
            .as_ref()
            .ok_or(SessionError::ComparisonsUnavailable)?;
        let mut guard = lock(&entry)?;
        if matches!(guard.state, State::Active(_)) && self.clock.now() >= guard.expires {
            drop(guard);
            self.close(completion.id, completion.owner, CloseReason::Expired)?;
            return Err(SessionError::Expired);
        }
        let next_expiry = deadline(self.clock.now(), self.options.idle_ttl)?;
        let State::Active(active) = &mut guard.state else {
            return Err(SessionError::Closed);
        };
        match &active.comparison {
            Some(ComparisonSlot::Running {
                token,
                generation,
                cancellation,
            }) if *token == completion.token
                && *generation == active.twin.generation()
                && !cancellation.is_cancelled() => {}
            _ => return Err(TwinError::StaleSimulation.into()),
        }
        let result = match completion
            .result
            .take()
            .expect("owned comparison completion")
        {
            Ok(result) => result,
            Err(error) => {
                active.comparison = None;
                return Err(error.into());
            }
        };
        if result.source_twin != active.twin.id()
            || result.source_revision != active.twin.active_revision().id()
            || result.source_generation != active.twin.generation()
        {
            active.comparison = None;
            return Err(TwinError::StaleSimulation.into());
        }
        let pair =
            match crate::projection::project_comparison(&result, active.context).and_then(|cases| {
                cases
                    .into_pair()
                    .map_err(|_| Error::Numerical("comparison pair identity"))
            }) {
                Ok(pair) => pair,
                Err(error) => {
                    active.comparison = None;
                    return Err(error.into());
                }
            };
        active.comparison = Some(ComparisonSlot::Pending {
            pair: Box::new(pair),
            result: Box::new(result),
        });
        let outcome = retry_pending(active, publisher);
        drop(completion.lease.take());
        guard.expires = next_expiry;
        if matches!(outcome, ManagedComparisonOutcome::Published { .. }) {
            self.extend_comparison_grace(&mut guard);
        }
        Ok(outcome)
    }

    /// Retry the same pending pair or read an already verified result. Reads
    /// do not consume the result or create new case or pair IDs.
    pub fn retry_comparison(&self, id: Uuid, owner: OwnerId) -> Result<ManagedComparisonOutcome> {
        self.retry_comparison_inner(id, owner, None)
    }

    /// Retry only if the current pair is the one the owner intended to retry.
    pub fn retry_comparison_for_pair(
        &self,
        id: Uuid,
        owner: OwnerId,
        pair_id: Uuid,
    ) -> Result<ManagedComparisonOutcome> {
        self.retry_comparison_inner(id, owner, Some(pair_id))
    }

    fn retry_comparison_inner(
        &self,
        id: Uuid,
        owner: OwnerId,
        expected_pair: Option<Uuid>,
    ) -> Result<ManagedComparisonOutcome> {
        let entry = self.entry(id, owner)?;
        let publisher = self
            .comparison_publisher
            .as_ref()
            .ok_or(SessionError::ComparisonsUnavailable)?;
        let mut guard = lock(&entry)?;
        if let Some(expected) = expected_pair {
            let current = match &guard.state {
                State::Active(active) => match &active.comparison {
                    Some(ComparisonSlot::Pending { pair, .. }) => Some(pair.id()),
                    Some(ComparisonSlot::Completed { receipt, .. }) => Some(receipt.pair.pair_id),
                    _ => None,
                },
                _ => return Err(SessionError::Closed),
            };
            if current != Some(expected) {
                return Err(SessionError::NotFound);
            }
        }
        if self.clock.now() >= guard.expires
            && matches!(&guard.state, State::Active(active) if matches!(active.comparison, Some(ComparisonSlot::Completed { .. })))
        {
            drop(guard);
            self.close(id, owner, CloseReason::Expired)?;
            return Err(SessionError::Expired);
        }
        let next_expiry = if self.clock.now() < guard.expires {
            Some(deadline(self.clock.now(), self.options.idle_ttl)?)
        } else {
            None
        };
        let State::Active(active) = &mut guard.state else {
            return Err(SessionError::Closed);
        };
        let was_pending = matches!(active.comparison, Some(ComparisonSlot::Pending { .. }));
        let outcome = match &active.comparison {
            Some(ComparisonSlot::Pending { .. }) => retry_pending(active, publisher),
            Some(ComparisonSlot::Completed { result, receipt }) => {
                ManagedComparisonOutcome::Published {
                    result: Arc::clone(result),
                    receipt: receipt.clone(),
                }
            }
            _ => return Err(Error::InvalidInput("no pending comparison").into()),
        };
        if let Some(expiry) = next_expiry {
            guard.expires = guard.expires.max(expiry);
        }
        if was_pending && matches!(outcome, ManagedComparisonOutcome::Published { .. }) {
            self.extend_comparison_grace(&mut guard);
        }
        Ok(outcome)
    }

    /// Read a specific completed pair without retrying storage or consuming it.
    pub fn read_comparison(
        &self,
        id: Uuid,
        owner: OwnerId,
        pair_id: Uuid,
    ) -> Result<(Arc<ComparisonResult>, PublishedPairReceipt)> {
        let entry = self.entry(id, owner)?;
        let mut guard = lock(&entry)?;
        let State::Active(active) = &guard.state else {
            return Err(SessionError::Closed);
        };
        let (result, receipt) = match &active.comparison {
            Some(ComparisonSlot::Pending { pair, .. }) if pair.id() == pair_id => {
                return Err(SessionError::ComparisonRetentionPending);
            }
            Some(ComparisonSlot::Completed { result, receipt })
                if receipt.pair.pair_id == pair_id =>
            {
                (Arc::clone(result), receipt.clone())
            }
            _ => return Err(SessionError::NotFound),
        };
        if self.clock.now() >= guard.expires {
            return Err(SessionError::Expired);
        }
        guard.expires = guard
            .expires
            .max(deadline(self.clock.now(), self.options.idle_ttl)?);
        Ok((result, receipt))
    }

    /// Release a verified in-memory result after the owner has received it.
    /// The pair identity prevents an old acknowledgment from releasing a newer
    /// result. Durable cases and their private association are not deleted.
    pub fn release_comparison(&self, id: Uuid, owner: OwnerId, pair_id: Uuid) -> Result<()> {
        let entry = self.entry(id, owner)?;
        let mut guard = lock(&entry)?;
        let State::Active(active) = &mut guard.state else {
            return Err(SessionError::Closed);
        };
        match &active.comparison {
            Some(ComparisonSlot::Completed { receipt, .. }) if receipt.pair.pair_id == pair_id => {
                active.comparison = None;
                Ok(())
            }
            Some(ComparisonSlot::Pending { pair, .. }) if pair.id() == pair_id => {
                Err(SessionError::ComparisonRetentionPending)
            }
            _ => Err(SessionError::NotFound),
        }
    }

    fn extend_comparison_grace(&self, guard: &mut Entry) {
        // Overflow must not discard an already verified result.
        let grace = self
            .clock
            .now()
            .checked_add(self.options.completed_ttl)
            .unwrap_or(Duration::MAX);
        guard.expires = guard.expires.max(grace);
    }

    pub(super) fn maintain_comparison(&self, id: Uuid, owner: OwnerId) -> Result<SessionStatus> {
        let publisher = self
            .comparison_publisher
            .as_ref()
            .ok_or(SessionError::ComparisonsUnavailable)?;
        let entry = self.entry(id, owner)?;
        let mut guard = lock(&entry)?;
        let State::Active(active) = &mut guard.state else {
            return Ok(guard.status());
        };
        if matches!(active.comparison, Some(ComparisonSlot::Pending { .. }))
            && matches!(
                retry_pending(active, publisher),
                ManagedComparisonOutcome::Published { .. }
            )
        {
            self.extend_comparison_grace(&mut guard);
        }
        Ok(guard.status())
    }

    pub fn cancel_comparison(&self, id: Uuid, owner: OwnerId) -> Result<bool> {
        self.cancel_comparison_inner(id, owner, None)
    }

    /// A delayed cancellation cannot target a replacement reservation.
    pub fn cancel_comparison_for_job(
        &self,
        id: Uuid,
        owner: OwnerId,
        job_id: Uuid,
    ) -> Result<bool> {
        self.cancel_comparison_inner(id, owner, Some(job_id))
    }

    fn cancel_comparison_inner(
        &self,
        id: Uuid,
        owner: OwnerId,
        expected_job: Option<Uuid>,
    ) -> Result<bool> {
        let entry = self.entry(id, owner)?;
        let mut guard = lock(&entry)?;
        let State::Active(active) = &mut guard.state else {
            return Err(SessionError::Closed);
        };
        if let Some(expected) = expected_job {
            if !matches!(&active.comparison, Some(ComparisonSlot::Running { token, .. }) if *token == expected)
            {
                return Err(SessionError::NotFound);
            }
        }
        if matches!(active.comparison, Some(ComparisonSlot::Pending { .. })) {
            return Err(SessionError::ComparisonRetentionPending);
        }
        if matches!(active.comparison, Some(ComparisonSlot::Running { .. })) {
            let Some(ComparisonSlot::Running { cancellation, .. }) = active.comparison.take()
            else {
                unreachable!()
            };
            cancellation.cancel();
            Ok(true)
        } else {
            Ok(false)
        }
    }
}

fn retry_pending(active: &mut Active, publisher: &ComparisonPublisher) -> ManagedComparisonOutcome {
    let pair_id = match &active.comparison {
        Some(ComparisonSlot::Pending { pair, .. }) => pair.id(),
        _ => unreachable!(),
    };
    if matches!(publisher.status(), Ok(RecoveryStatus::Recovering { .. })) {
        // One bounded page per retry; a failed pair remains in the scan.
        if publisher.recover_next(32).is_err()
            || !matches!(publisher.status(), Ok(RecoveryStatus::Ready))
        {
            return ManagedComparisonOutcome::Pending { pair_id };
        }
    }
    let receipt = match &active.comparison {
        Some(ComparisonSlot::Pending { pair, .. }) => publisher.submit(pair),
        _ => unreachable!(),
    };
    match receipt {
        Ok(receipt) => {
            let Some(ComparisonSlot::Pending { result, .. }) = active.comparison.take() else {
                unreachable!()
            };
            let result = Arc::from(result);
            active.comparison = Some(ComparisonSlot::Completed {
                result: Arc::clone(&result),
                receipt: receipt.clone(),
            });
            ManagedComparisonOutcome::Published { result, receipt }
        }
        Err(_) => ManagedComparisonOutcome::Pending { pair_id },
    }
}
