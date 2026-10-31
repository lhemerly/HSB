//! Owner-scoped study reservations and multi-pair retention retry.
use super::*;
use crate::study_recovery::StudyPublisher;
use hemo_dataset::study::{DeidentifiedStudy, PublishedStudyReceipt};
use hemo_twin_state::comparison::{
    AssumptionScenario, ComparisonStudyCancellation, ComparisonStudyJob, ComparisonStudyResult,
};

pub(super) enum StudySlot {
    Running {
        token: Uuid,
        generation: u64,
        cancellation: ComparisonStudyCancellation,
    },
    Pending {
        study: Box<DeidentifiedStudy>,
        result: Box<ComparisonStudyResult>,
    },
    Completed {
        result: Arc<ComparisonStudyResult>,
        receipt: PublishedStudyReceipt,
    },
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ManagedStudyStatus {
    Idle,
    Running { job_id: Uuid },
    Pending { study_id: Uuid },
    Published { study_id: Uuid },
}

pub enum ManagedStudyOutcome {
    Published {
        result: Arc<ComparisonStudyResult>,
        receipt: PublishedStudyReceipt,
    },
    Pending {
        study_id: Uuid,
    },
}

pub(super) fn status(active: &Active) -> ManagedStudyStatus {
    match &active.study {
        None => ManagedStudyStatus::Idle,
        Some(StudySlot::Running { cancellation, .. }) if cancellation.is_cancelled() => {
            ManagedStudyStatus::Idle
        }
        Some(StudySlot::Running { token, .. }) => ManagedStudyStatus::Running { job_id: *token },
        Some(StudySlot::Pending { study, .. }) => ManagedStudyStatus::Pending {
            study_id: study.id(),
        },
        Some(StudySlot::Completed { receipt, .. }) => ManagedStudyStatus::Published {
            study_id: receipt.study.study_id,
        },
    }
}

struct StudyLease(ComparisonStudyCancellation);
impl Drop for StudyLease {
    fn drop(&mut self) {
        self.0.cancel();
    }
}

pub struct ManagedStudyJob {
    id: Uuid,
    owner: OwnerId,
    token: Uuid,
    job: Option<ComparisonStudyJob>,
    lease: Option<StudyLease>,
}
impl ManagedStudyJob {
    pub fn cancellation_handle(&self) -> ComparisonStudyCancellation {
        self.job
            .as_ref()
            .expect("owned study job")
            .cancellation_handle()
    }
    pub fn execute(mut self, request: SimulationRequest) -> ManagedStudyCompletion {
        let result = self.job.take().expect("owned study job").execute(request);
        ManagedStudyCompletion {
            id: self.id,
            owner: self.owner,
            token: self.token,
            result: Some(result),
            lease: self.lease.take(),
        }
    }
}

pub struct ManagedStudyCompletion {
    id: Uuid,
    owner: OwnerId,
    token: Uuid,
    result: Option<std::result::Result<ComparisonStudyResult, TwinError>>,
    lease: Option<StudyLease>,
}

impl SessionRegistry {
    /// Reserve a study only after the separate multi-pair disclosure is accepted.
    pub fn prepare_study(
        &self,
        id: Uuid,
        owner: OwnerId,
        engine: &InterventionEngine<'_>,
        actions: &[Intervention],
        scenarios: Vec<AssumptionScenario>,
        acknowledgment: &str,
    ) -> Result<ManagedStudyJob> {
        self.prepare_study_mapped(
            id,
            owner,
            engine,
            actions,
            |_| Ok(scenarios),
            acknowledgment,
        )
    }

    /// Derive assumptions while holding the source session lock, so they
    /// cannot be applied to a different source generation.
    pub fn prepare_study_mapped(
        &self,
        id: Uuid,
        owner: OwnerId,
        engine: &InterventionEngine<'_>,
        actions: &[Intervention],
        map: impl FnOnce(&DigitalTwin) -> std::result::Result<Vec<AssumptionScenario>, TwinError>,
        acknowledgment: &str,
    ) -> Result<ManagedStudyJob> {
        let entry = self.entry(id, owner)?;
        hemo_dataset::policy::check_study_acknowledgment(acknowledgment)?;
        let publisher = self
            .study_publisher
            .as_ref()
            .ok_or(SessionError::StudiesUnavailable)?;
        if !publisher.status().is_ok_and(|s| s.is_ready()) {
            return Err(SessionError::StudyRecoveryRequired);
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
        if matches!(&active.study, Some(StudySlot::Running { cancellation, .. }) if cancellation.is_cancelled())
        {
            active.study = None;
        }
        if matches!(&active.comparison, Some(super::managed_comparison::ComparisonSlot::Running { cancellation, .. }) if cancellation.is_cancelled())
        {
            active.comparison = None;
        }
        if active.study.is_some() || active.comparison.is_some() {
            return Err(TwinError::Busy.into());
        }
        self.persist_active(active)?;
        let scenarios = map(&active.twin)?;
        let job = crate::projection::prepare_comparison_study(
            &active.twin,
            active.context,
            engine,
            actions,
            scenarios,
        )?;
        let cancellation = job.cancellation_handle();
        let token = Uuid::new_v4();
        active.study = Some(StudySlot::Running {
            token,
            generation: active.twin.generation(),
            cancellation: cancellation.clone(),
        });
        guard.expires = next_expiry;
        Ok(ManagedStudyJob {
            id,
            owner,
            token,
            job: Some(job),
            lease: Some(StudyLease(cancellation)),
        })
    }

    pub fn study_status(&self, id: Uuid, owner: OwnerId) -> Result<ManagedStudyStatus> {
        let entry = self.entry(id, owner)?;
        let guard = lock(&entry)?;
        let State::Active(active) = &guard.state else {
            return Err(SessionError::Closed);
        };
        Ok(status(active))
    }

    /// Retain the exact de-identified study in memory until every pair is verified.
    pub fn commit_study(
        &self,
        mut completion: ManagedStudyCompletion,
    ) -> Result<ManagedStudyOutcome> {
        let entry = self.entry(completion.id, completion.owner)?;
        let publisher = self
            .study_publisher
            .as_ref()
            .ok_or(SessionError::StudiesUnavailable)?;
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
        match &active.study {
            Some(StudySlot::Running {
                token,
                generation,
                cancellation,
            }) if *token == completion.token
                && *generation == active.twin.generation()
                && !cancellation.is_cancelled() => {}
            _ => return Err(TwinError::StaleSimulation.into()),
        }
        let result = match completion.result.take().expect("owned study completion") {
            Ok(result) => result,
            Err(error) => {
                active.study = None;
                return Err(error.into());
            }
        };
        if result.scenarios.is_empty()
            || result.scenarios.iter().any(|s| {
                s.comparison.source_twin != active.twin.id()
                    || s.comparison.source_revision != active.twin.active_revision().id()
                    || s.comparison.source_generation != active.twin.generation()
            })
        {
            active.study = None;
            return Err(TwinError::StaleSimulation.into());
        }
        let study = match crate::projection::project_comparison_study(&result, active.context)
            .map_err(SessionError::from)
            .and_then(|cases| cases.into_study().map_err(SessionError::from))
        {
            Ok(study) => study,
            Err(error) => {
                active.study = None;
                return Err(error);
            }
        };
        active.study = Some(StudySlot::Pending {
            study: Box::new(study),
            result: Box::new(result),
        });
        let outcome = retry_pending(active, publisher);
        drop(completion.lease.take());
        guard.expires = next_expiry;
        if matches!(outcome, ManagedStudyOutcome::Published { .. }) {
            self.extend_study_grace(&mut guard);
        }
        Ok(outcome)
    }

    pub fn retry_study_for(
        &self,
        id: Uuid,
        owner: OwnerId,
        study_id: Uuid,
    ) -> Result<ManagedStudyOutcome> {
        let entry = self.entry(id, owner)?;
        let publisher = self
            .study_publisher
            .as_ref()
            .ok_or(SessionError::StudiesUnavailable)?;
        let mut guard = lock(&entry)?;
        let current = match &guard.state {
            State::Active(active) => match &active.study {
                Some(StudySlot::Pending { study, .. }) => Some(study.id()),
                Some(StudySlot::Completed { receipt, .. }) => Some(receipt.study.study_id),
                _ => None,
            },
            _ => return Err(SessionError::Closed),
        };
        if current != Some(study_id) {
            return Err(SessionError::NotFound);
        }
        if self.clock.now() >= guard.expires
            && matches!(&guard.state, State::Active(active) if matches!(active.study, Some(StudySlot::Completed { .. })))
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
        let was_pending = matches!(active.study, Some(StudySlot::Pending { .. }));
        let outcome = match &active.study {
            Some(StudySlot::Pending { .. }) => retry_pending(active, publisher),
            Some(StudySlot::Completed { result, receipt }) => ManagedStudyOutcome::Published {
                result: Arc::clone(result),
                receipt: receipt.clone(),
            },
            _ => return Err(Error::InvalidInput("no pending study").into()),
        };
        if let Some(expiry) = next_expiry {
            guard.expires = guard.expires.max(expiry);
        }
        if was_pending && matches!(outcome, ManagedStudyOutcome::Published { .. }) {
            self.extend_study_grace(&mut guard);
        }
        Ok(outcome)
    }

    pub fn read_study(
        &self,
        id: Uuid,
        owner: OwnerId,
        study_id: Uuid,
    ) -> Result<(Arc<ComparisonStudyResult>, PublishedStudyReceipt)> {
        let entry = self.entry(id, owner)?;
        let mut guard = lock(&entry)?;
        let State::Active(active) = &guard.state else {
            return Err(SessionError::Closed);
        };
        let (result, receipt) = match &active.study {
            Some(StudySlot::Pending { study, .. }) if study.id() == study_id => {
                return Err(SessionError::StudyRetentionPending);
            }
            Some(StudySlot::Completed { result, receipt })
                if receipt.study.study_id == study_id =>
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

    pub fn release_study(&self, id: Uuid, owner: OwnerId, study_id: Uuid) -> Result<()> {
        let entry = self.entry(id, owner)?;
        let mut guard = lock(&entry)?;
        let State::Active(active) = &mut guard.state else {
            return Err(SessionError::Closed);
        };
        match &active.study {
            Some(StudySlot::Completed { receipt, .. }) if receipt.study.study_id == study_id => {
                active.study = None;
                Ok(())
            }
            Some(StudySlot::Pending { study, .. }) if study.id() == study_id => {
                Err(SessionError::StudyRetentionPending)
            }
            _ => Err(SessionError::NotFound),
        }
    }

    pub fn cancel_study_for_job(&self, id: Uuid, owner: OwnerId, job_id: Uuid) -> Result<bool> {
        let entry = self.entry(id, owner)?;
        let mut guard = lock(&entry)?;
        let State::Active(active) = &mut guard.state else {
            return Err(SessionError::Closed);
        };
        if !matches!(&active.study, Some(StudySlot::Running { token, .. }) if *token == job_id) {
            return Err(SessionError::NotFound);
        }
        let Some(StudySlot::Running { cancellation, .. }) = active.study.take() else {
            unreachable!()
        };
        cancellation.cancel();
        Ok(true)
    }

    fn extend_study_grace(&self, guard: &mut Entry) {
        let grace = self
            .clock
            .now()
            .checked_add(self.options.completed_ttl)
            .unwrap_or(Duration::MAX);
        guard.expires = guard.expires.max(grace);
    }

    pub(super) fn maintain_study(&self, id: Uuid, owner: OwnerId) -> Result<SessionStatus> {
        let publisher = self
            .study_publisher
            .as_ref()
            .ok_or(SessionError::StudiesUnavailable)?;
        let entry = self.entry(id, owner)?;
        let mut guard = lock(&entry)?;
        let State::Active(active) = &mut guard.state else {
            return Ok(guard.status());
        };
        if matches!(active.study, Some(StudySlot::Pending { .. }))
            && matches!(
                retry_pending(active, publisher),
                ManagedStudyOutcome::Published { .. }
            )
        {
            self.extend_study_grace(&mut guard);
        }
        Ok(guard.status())
    }
}

fn retry_pending(active: &mut Active, publisher: &StudyPublisher) -> ManagedStudyOutcome {
    let study_id = match &active.study {
        Some(StudySlot::Pending { study, .. }) => study.id(),
        _ => unreachable!(),
    };
    if !publisher.status().is_ok_and(|s| s.is_ready())
        && (publisher.recover_next(32).is_err() || !publisher.status().is_ok_and(|s| s.is_ready()))
    {
        return ManagedStudyOutcome::Pending { study_id };
    }
    let receipt = match &active.study {
        Some(StudySlot::Pending { study, .. }) => publisher.submit(study),
        _ => unreachable!(),
    };
    match receipt {
        Ok(receipt) => {
            let Some(StudySlot::Pending { result, .. }) = active.study.take() else {
                unreachable!()
            };
            let result = Arc::from(result);
            active.study = Some(StudySlot::Completed {
                result: Arc::clone(&result),
                receipt: receipt.clone(),
            });
            ManagedStudyOutcome::Published { result, receipt }
        }
        Err(_) => ManagedStudyOutcome::Pending { study_id },
    }
}
