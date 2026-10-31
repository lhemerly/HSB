#[path = "managed_comparison.rs"]
mod managed_comparison;
#[path = "managed_study.rs"]
mod managed_study;
use crate::projection::{CaseContext, project};
use hemo_core::Error;
use hemo_dataset::{
    Checkpoint, CheckpointReceipt, CheckpointStore, DatasetRepository, DeidentifiedCase,
    PublicationOutbox, Receipt, StoreError, checkpoint_verified, publish_verified, stage_verified,
};
use hemo_intervene::revision::{BranchInterval, Intervention, InterventionEngine, RevisionId};
use hemo_twin_state::{
    DigitalTwin, SimulationJob, SimulationRequest, TwinError,
    assembly::NetworkConfiguration,
    twin::{
        CancellationHandle, RegionId, SimulationCompletion, SimulationIdentity, SimulationProgress,
        SimulationResult,
    },
};
pub use managed_comparison::{
    ManagedComparisonCompletion, ManagedComparisonJob, ManagedComparisonOutcome,
    ManagedComparisonStatus,
};
pub use managed_study::{
    ManagedStudyCompletion, ManagedStudyJob, ManagedStudyOutcome, ManagedStudyStatus,
};
use std::{
    collections::HashMap,
    sync::{
        Arc, Condvar, Mutex, MutexGuard,
        atomic::{AtomicBool, AtomicU64, Ordering},
    },
    thread::{self, JoinHandle},
    time::{Duration, Instant},
};
use uuid::Uuid;

pub trait Clock: Send + Sync {
    fn now(&self) -> Duration;
}
pub struct MonotonicClock(Instant);
impl Default for MonotonicClock {
    fn default() -> Self {
        Self(Instant::now())
    }
}
impl Clock for MonotonicClock {
    fn now(&self) -> Duration {
        self.0.elapsed()
    }
}
/// Trusted service adapters derive this identity from authentication, never
/// from an unverified request-body claim. This module does not authenticate HTTP.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct OwnerId(Uuid);
impl Default for OwnerId {
    fn default() -> Self {
        Self(Uuid::new_v4())
    }
}
impl OwnerId {
    pub fn from_uuid(id: Uuid) -> Self {
        Self(id)
    }
    pub fn as_uuid(self) -> Uuid {
        self.0
    }
}
#[derive(Debug, thiserror::Error)]
pub enum SessionError {
    #[error(transparent)]
    Twin(#[from] TwinError),
    #[error(transparent)]
    Model(#[from] Error),
    #[error("session not found")]
    NotFound,
    #[error("session expired")]
    Expired,
    #[error("session is closing or closed")]
    Closed,
    #[error("session registry lock failed")]
    Lock,
    #[error(
        "scientific checkpoint pending; operation may have taken effect; inspect session status"
    )]
    RetentionPending,
    #[error("scientific recovery must finish before creating sessions")]
    RecoveryRequired,
    #[error("managed comparisons are not configured")]
    ComparisonsUnavailable,
    #[error("comparison retention is pending")]
    ComparisonRetentionPending,
    #[error("comparison journal recovery must finish before starting a comparison")]
    ComparisonRecoveryRequired,
    #[error("managed studies are not configured")]
    StudiesUnavailable,
    #[error("study journal recovery must finish before starting a study")]
    StudyRecoveryRequired,
    #[error("study retention is pending")]
    StudyRetentionPending,
    #[error("scientific storage initialization failed")]
    Storage(#[from] StoreError),
}
pub type Result<T> = std::result::Result<T, SessionError>;
#[derive(Debug, Clone, Copy)]
pub struct SessionOptions {
    pub idle_ttl: Duration,
    pub completed_ttl: Duration,
    /// Includes active sessions, failed/pending closures and receipt tombstones.
    pub maximum_entries: usize,
    pub maintenance_batch: usize,
}
impl Default for SessionOptions {
    fn default() -> Self {
        Self {
            idle_ttl: Duration::from_secs(900),
            completed_ttl: Duration::from_secs(300),
            maximum_entries: 1024,
            maintenance_batch: 32,
        }
    }
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum CloseReason {
    Explicit,
    Expired,
    Shutdown,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum PublicationFailure {
    Projection,
    Stage,
    Publish,
    ReceiptVerification,
    Cleanup,
}
#[derive(Debug, Clone)]
pub enum SessionState {
    Active,
    Closing {
        reason: CloseReason,
        case_id: Option<Uuid>,
        staged: bool,
        in_progress: bool,
        last_failure: Option<PublicationFailure>,
    },
    Published {
        reason: CloseReason,
        receipt: Receipt,
        cleanup_pending: bool,
    },
}
#[derive(Debug, Clone)]
pub struct SessionStatus {
    pub session_id: Uuid,
    pub created_at: Duration,
    pub expires_at: Duration,
    pub state: SessionState,
    pub checkpoint: Option<CheckpointStatus>,
    pub comparison: Option<ManagedComparisonStatus>,
    pub study: Option<ManagedStudyStatus>,
}
#[derive(Debug, Clone)]
pub struct CheckpointStatus {
    pub case_id: Uuid,
    pub pending: bool,
    pub last_durable: Option<CheckpointReceipt>,
}
#[derive(Debug, Clone, Copy)]
pub struct ActiveObservation {
    pub revision: RevisionId,
    pub generation: u64,
    pub expires_at: Duration,
    pub in_flight: Option<SimulationIdentity>,
    pub latest_run_id: Option<Uuid>,
}
struct Active {
    twin: DigitalTwin,
    context: CaseContext,
    checkpoint: Checkpoint,
    last_durable: Option<CheckpointReceipt>,
    checkpoint_pending: bool,
    projection_pending: bool,
    comparison: Option<managed_comparison::ComparisonSlot>,
    study: Option<managed_study::StudySlot>,
}
struct Closing {
    raw: Option<Box<Active>>,
    case: Option<Arc<DeidentifiedCase>>,
    reason: CloseReason,
    staged: bool,
    busy: bool,
    failure: Option<PublicationFailure>,
}
enum State {
    Active(Box<Active>),
    Closing(Closing),
    Published {
        reason: CloseReason,
        receipt: Receipt,
        cleanup_pending: bool,
    },
}
struct Entry {
    id: Uuid,
    owner: OwnerId,
    created: Duration,
    expires: Duration,
    state: State,
}
impl Entry {
    fn status(&self) -> SessionStatus {
        let state = match &self.state {
            State::Active(_) => SessionState::Active,
            State::Closing(c) => SessionState::Closing {
                reason: c.reason,
                case_id: c.case.as_ref().map(|c| c.id()),
                staged: c.staged,
                in_progress: c.busy,
                last_failure: c.failure,
            },
            State::Published {
                reason,
                receipt,
                cleanup_pending,
            } => SessionState::Published {
                reason: *reason,
                receipt: receipt.clone(),
                cleanup_pending: *cleanup_pending,
            },
        };
        SessionStatus {
            session_id: self.id,
            created_at: self.created,
            expires_at: self.expires,
            state,
            comparison: match &self.state {
                State::Active(a) => {
                    Some(match &a.comparison {
                        None => ManagedComparisonStatus::Idle,
                        Some(managed_comparison::ComparisonSlot::Running {
                            cancellation, ..
                        }) if cancellation.is_cancelled() => ManagedComparisonStatus::Idle,
                        Some(managed_comparison::ComparisonSlot::Running { token, .. }) => {
                            ManagedComparisonStatus::Running { job_id: *token }
                        }
                        Some(managed_comparison::ComparisonSlot::Pending { pair, .. }) => {
                            ManagedComparisonStatus::Pending { pair_id: pair.id() }
                        }
                        Some(managed_comparison::ComparisonSlot::Completed { receipt, .. }) => {
                            ManagedComparisonStatus::Published {
                                pair_id: receipt.pair.pair_id,
                            }
                        }
                    })
                }
                _ => None,
            },
            study: match &self.state {
                State::Active(active) => Some(managed_study::status(active)),
                _ => None,
            },
            checkpoint: match &self.state {
                State::Active(a) => Some(CheckpointStatus {
                    case_id: a.checkpoint.case().id(),
                    pending: a.checkpoint_pending,
                    last_durable: a.last_durable.clone(),
                }),
                _ => None,
            },
        }
    }
}
pub struct SessionRegistry {
    entries: Mutex<HashMap<Uuid, Arc<Mutex<Entry>>>>,
    repository: Arc<dyn DatasetRepository>,
    outbox: Arc<dyn PublicationOutbox>,
    checkpoints: Arc<dyn CheckpointStore>,
    _checkpoint_ownership: hemo_dataset::CheckpointLease,
    recovery_required: AtomicBool,
    clock: Arc<dyn Clock>,
    options: SessionOptions,
    maintenance_cursor: Mutex<Option<Uuid>>,
    comparison_publisher: Option<Arc<crate::comparison_recovery::ComparisonPublisher>>,
    study_publisher: Option<Arc<crate::study_recovery::StudyPublisher>>,
}
fn lock<T>(m: &Mutex<T>) -> Result<MutexGuard<'_, T>> {
    m.lock().map_err(|_| SessionError::Lock)
}
fn deadline(now: Duration, ttl: Duration) -> Result<Duration> {
    now.checked_add(ttl)
        .ok_or_else(|| Error::InvalidInput("session clock overflow").into())
}
impl SessionRegistry {
    /// Whether the host configured the optional comparison publisher.
    /// Recovery may still be required before a new comparison can start.
    pub fn comparisons_enabled(&self) -> bool {
        self.comparison_publisher.is_some()
    }

    pub fn new(
        repository: Arc<dyn DatasetRepository>,
        outbox: Arc<dyn PublicationOutbox>,
        checkpoints: Arc<dyn CheckpointStore>,
        clock: Arc<dyn Clock>,
        options: SessionOptions,
    ) -> Result<Self> {
        if options.idle_ttl.is_zero()
            || options.completed_ttl.is_zero()
            || !(1..=100_000).contains(&options.maximum_entries)
            || !(1..=1000).contains(&options.maintenance_batch)
        {
            return Err(Error::InvalidInput("invalid session limits").into());
        }
        let checkpoint_ownership = checkpoints.claim_registry()?;
        let recovery_required =
            !checkpoints.list(None, 1)?.is_empty() || !outbox.list(None, 1)?.is_empty();
        Ok(Self {
            entries: Mutex::new(HashMap::new()),
            repository,
            outbox,
            checkpoints,
            _checkpoint_ownership: checkpoint_ownership,
            recovery_required: AtomicBool::new(recovery_required),
            clock,
            options,
            maintenance_cursor: Mutex::new(None),
            comparison_publisher: None,
            study_publisher: None,
        })
    }
    /// Enable the optional native managed-comparison path using the same
    /// repository allocation as ordinary retained cases.
    pub fn new_with_comparisons(
        repository: Arc<dyn DatasetRepository>,
        outbox: Arc<dyn PublicationOutbox>,
        checkpoints: Arc<dyn CheckpointStore>,
        clock: Arc<dyn Clock>,
        options: SessionOptions,
        publisher: Arc<crate::comparison_recovery::ComparisonPublisher>,
    ) -> Result<Self> {
        if !publisher.uses_dataset(&repository) {
            return Err(Error::InvalidInput("comparison repository mismatch").into());
        }
        let mut registry = Self::new(repository, outbox, checkpoints, clock, options)?;
        registry.comparison_publisher = Some(publisher);
        Ok(registry)
    }
    /// Enable managed studies only when both publishers share the same pair
    /// coordinator and repository used by this registry.
    pub fn new_with_studies(
        repository: Arc<dyn DatasetRepository>,
        outbox: Arc<dyn PublicationOutbox>,
        checkpoints: Arc<dyn CheckpointStore>,
        clock: Arc<dyn Clock>,
        options: SessionOptions,
        pairs: Arc<crate::comparison_recovery::ComparisonPublisher>,
        studies: Arc<crate::study_recovery::StudyPublisher>,
    ) -> Result<Self> {
        if !studies.uses_pair_publisher(&pairs) {
            return Err(Error::InvalidInput("study pair publisher mismatch").into());
        }
        let mut registry =
            Self::new_with_comparisons(repository, outbox, checkpoints, clock, options, pairs)?;
        registry.study_publisher = Some(studies);
        Ok(registry)
    }
    pub fn studies_enabled(&self) -> bool {
        self.study_publisher.is_some()
    }
    pub fn insert(&self, owner: OwnerId, twin: DigitalTwin, context: CaseContext) -> Result<Uuid> {
        let checkpoint = Checkpoint::new(project(&twin, context)?);
        let id = twin.id().as_uuid();
        let now = self.clock.now();
        let expires = deadline(now, self.options.idle_ttl)?;
        let mut entries = lock(&self.entries)?;
        if self.recovery_required.load(Ordering::Acquire) {
            return Err(SessionError::RecoveryRequired);
        }
        if entries.len() >= self.options.maximum_entries {
            return Err(Error::ResourceLimit("session registry capacity").into());
        }
        if entries.contains_key(&id) {
            return Err(Error::InvalidInput("duplicate twin session").into());
        }
        let entry = Arc::new(Mutex::new(Entry {
            id,
            owner,
            created: now,
            expires,
            state: State::Active(Box::new(Active {
                twin,
                context,
                checkpoint,
                last_durable: None,
                checkpoint_pending: true,
                projection_pending: false,
                comparison: None,
                study: None,
            })),
        }));
        let mut guard = lock(&entry)?;
        // Lock this new entry before publishing membership: expiry/close must
        // not replace Active before the initial checkpoint attempt begins.
        entries.insert(id, entry.clone());
        drop(entries);
        // An uncertain failed write retains its live state for the reaper
        // rather than abandoning an orphan snapshot.
        let State::Active(active) = &mut guard.state else {
            unreachable!()
        };
        self.persist_active(active)?;
        guard.expires = deadline(self.clock.now(), self.options.idle_ttl)?;
        Ok(id)
    }
    fn persist_active(&self, active: &mut Active) -> Result<()> {
        if !active.checkpoint_pending {
            return Ok(());
        }
        if active.projection_pending {
            let case = project(&active.twin, active.context)
                .map_err(|_| SessionError::RetentionPending)?;
            active.checkpoint = active
                .checkpoint
                .next(case)
                .map_err(|_| SessionError::RetentionPending)?;
            active.projection_pending = false;
        }
        let receipt = checkpoint_verified(
            self.checkpoints.as_ref(),
            &active.checkpoint,
            active.last_durable.as_ref(),
        )
        .map_err(|_| SessionError::RetentionPending)?;
        active.last_durable = Some(receipt);
        active.checkpoint_pending = false;
        Ok(())
    }
    /// Retry exactly the pending de-identified snapshot, without renewing TTL.
    /// A failure remains visible in the returned status; no new mutation runs.
    pub fn retry_checkpoint(&self, id: Uuid, owner: OwnerId) -> Result<SessionStatus> {
        let entry = self.entry(id, owner)?;
        let mut guard = lock(&entry)?;
        if matches!(guard.state, State::Active(_)) && self.clock.now() >= guard.expires {
            drop(guard);
            return self.close(id, owner, CloseReason::Expired);
        }
        if let State::Active(active) = &mut guard.state {
            let _ = self.persist_active(active);
        }
        Ok(guard.status())
    }
    pub fn idle_ttl(&self) -> Duration {
        self.options.idle_ttl
    }
    fn entry(&self, id: Uuid, owner: OwnerId) -> Result<Arc<Mutex<Entry>>> {
        let entry = lock(&self.entries)?
            .get(&id)
            .cloned()
            .ok_or(SessionError::NotFound)?;
        if lock(&entry)?.owner != owner {
            return Err(SessionError::NotFound);
        }
        Ok(entry)
    }
    fn active<T>(
        &self,
        id: Uuid,
        owner: OwnerId,
        operation: impl FnOnce(&mut DigitalTwin) -> std::result::Result<T, TwinError>,
    ) -> Result<T> {
        self.active_with_context(id, owner, false, |twin, _| operation(twin))
    }
    fn mutate<T>(
        &self,
        id: Uuid,
        owner: OwnerId,
        operation: impl FnOnce(&mut DigitalTwin) -> std::result::Result<T, TwinError>,
    ) -> Result<T> {
        self.active_with_context(id, owner, true, |twin, _| operation(twin))
    }
    fn active_with_context<T>(
        &self,
        id: Uuid,
        owner: OwnerId,
        durable: bool,
        operation: impl FnOnce(&mut DigitalTwin, CaseContext) -> std::result::Result<T, TwinError>,
    ) -> Result<T> {
        let entry = self.entry(id, owner)?;
        let mut guard = lock(&entry)?;
        if matches!(guard.state, State::Active(_)) && self.clock.now() >= guard.expires {
            drop(guard);
            self.close(id, owner, CloseReason::Expired)?;
            return Err(SessionError::Expired);
        }
        let State::Active(active) = &mut guard.state else {
            return Err(SessionError::Closed);
        };
        if durable {
            if matches!(active.study, Some(managed_study::StudySlot::Pending { .. })) {
                return Err(SessionError::StudyRetentionPending);
            }
            if matches!(
                active.comparison,
                Some(managed_comparison::ComparisonSlot::Pending { .. })
            ) {
                return Err(SessionError::ComparisonRetentionPending);
            }
            self.persist_active(active)?;
            if active.checkpoint.sequence() == u64::MAX {
                return Err(Error::ResourceLimit("scientific checkpoint sequence").into());
            }
        }
        let generation = active.twin.generation();
        let result = operation(&mut active.twin, active.context)?;
        if active.twin.generation() != generation {
            if matches!(active.study, Some(managed_study::StudySlot::Running { .. })) {
                if let Some(managed_study::StudySlot::Running { cancellation, .. }) =
                    active.study.take()
                {
                    cancellation.cancel();
                }
            }
            if matches!(
                active.comparison,
                Some(managed_comparison::ComparisonSlot::Running { .. })
            ) {
                if let Some(managed_comparison::ComparisonSlot::Running { cancellation, .. }) =
                    active.comparison.take()
                {
                    cancellation.cancel();
                }
            }
            active.checkpoint_pending = true;
            active.projection_pending = true;
            self.persist_active(active)?;
        }
        guard.expires = guard
            .expires
            .max(deadline(self.clock.now(), self.options.idle_ttl)?);
        Ok(result)
    }
    pub fn read<T>(
        &self,
        id: Uuid,
        owner: OwnerId,
        read: impl FnOnce(&DigitalTwin) -> T,
    ) -> Result<T> {
        self.active(id, owner, |t| Ok(read(t)))
    }
    /// Owned scientific context, with the same expiry and lease semantics as read.
    pub fn read_with_context<T>(
        &self,
        id: Uuid,
        owner: OwnerId,
        read: impl FnOnce(&DigitalTwin, CaseContext) -> T,
    ) -> Result<T> {
        self.active_with_context(id, owner, false, |t, context| Ok(read(t, context)))
    }
    /// Nonblocking liveness/provenance check for already authenticated stream
    /// adapters. None means a lock is busy: do not emit unverifiable samples.
    /// Does not refresh TTL or perform publication IO; the reaper finalizes an
    /// expired entry. An observer alone cannot keep a session alive.
    pub fn observe(&self, id: Uuid, owner: OwnerId) -> Result<Option<ActiveObservation>> {
        use std::sync::TryLockError;
        let entries = match self.entries.try_lock() {
            Ok(g) => g,
            Err(TryLockError::WouldBlock) => return Ok(None),
            Err(_) => return Err(SessionError::Lock),
        };
        let entry = entries.get(&id).ok_or(SessionError::NotFound)?.clone();
        drop(entries);
        let guard = match entry.try_lock() {
            Ok(g) => g,
            Err(TryLockError::WouldBlock) => return Ok(None),
            Err(_) => return Err(SessionError::Lock),
        };
        if guard.owner != owner {
            return Err(SessionError::NotFound);
        }
        let active = match &guard.state {
            State::Active(active) => active,
            State::Closing(closing) if closing.reason == CloseReason::Expired => {
                return Err(SessionError::Expired);
            }
            State::Published {
                reason: CloseReason::Expired,
                ..
            } => return Err(SessionError::Expired),
            _ => return Err(SessionError::Closed),
        };
        if self.clock.now() >= guard.expires {
            return Err(SessionError::Expired);
        }
        Ok(Some(ActiveObservation {
            revision: active.twin.active_revision().id(),
            generation: active.twin.generation(),
            expires_at: guard.expires,
            in_flight: active.twin.simulation_identity(),
            latest_run_id: active.twin.latest_result().map(|r| r.run_id),
        }))
    }
    /// Status inspection does not keep an idle session alive.
    pub fn status(&self, id: Uuid, owner: OwnerId) -> Result<SessionStatus> {
        let entry = self.entry(id, owner)?;
        let guard = lock(&entry)?;
        if matches!(guard.state, State::Active(_)) && self.clock.now() >= guard.expires {
            drop(guard);
            return self.close(id, owner, CloseReason::Expired);
        }
        Ok(guard.status())
    }
    /// Read live state and its retention receipt under one lock. Active reads
    /// refresh the lease; closed states do not. This prevents a transport from
    /// combining a newer checkpoint/status with an older twin revision.
    pub fn read_status<T>(
        &self,
        id: Uuid,
        owner: OwnerId,
        read: impl FnOnce(&DigitalTwin) -> T,
    ) -> Result<(SessionStatus, Option<T>)> {
        let entry = self.entry(id, owner)?;
        let mut guard = lock(&entry)?;
        if matches!(guard.state, State::Active(_)) && self.clock.now() >= guard.expires {
            drop(guard);
            return Ok((self.close(id, owner, CloseReason::Expired)?, None));
        }
        let value = if let State::Active(a) = &guard.state {
            Some(read(&a.twin))
        } else {
            None
        };
        if value.is_some() {
            guard.expires = guard
                .expires
                .max(deadline(self.clock.now(), self.options.idle_ttl)?);
        }
        Ok((guard.status(), value))
    }
    pub fn intervene(
        &self,
        id: Uuid,
        owner: OwnerId,
        engine: &InterventionEngine<'_>,
        actions: &[Intervention],
    ) -> Result<RevisionId> {
        self.intervene_with(id, owner, engine, |_| Ok(actions.to_vec()))
    }
    /// Derive material-relative actions and commit them under one session lock.
    /// The mapper must remain bounded and must not re-enter this registry.
    pub fn intervene_with(
        &self,
        id: Uuid,
        owner: OwnerId,
        engine: &InterventionEngine<'_>,
        map: impl FnOnce(&DigitalTwin) -> std::result::Result<Vec<Intervention>, TwinError>,
    ) -> Result<RevisionId> {
        self.active_with_context(id, owner, true, |t, context| {
            let actions = map(t)?;
            if t.active_revision()
                .history()
                .len()
                .saturating_add(actions.len())
                > 256
            {
                return Err(Error::ResourceLimit("scientific intervention history").into());
            }
            t.apply_interventions_validated(engine, &actions, |candidate| {
                crate::projection::validate_revision_retention(candidate, context)
            })
        })
    }
    pub fn select_revision(&self, id: Uuid, owner: OwnerId, revision: RevisionId) -> Result<()> {
        self.mutate(id, owner, |t| t.select_revision(revision))
    }
    pub fn reconfigure(
        &self,
        id: Uuid,
        owner: OwnerId,
        config: NetworkConfiguration,
    ) -> Result<()> {
        self.mutate(id, owner, |t| t.reconfigure(config))
    }
    /// Build and validate a configuration against the live twin under its lock.
    pub fn reconfigure_with(
        &self,
        id: Uuid,
        owner: OwnerId,
        map: impl FnOnce(&DigitalTwin) -> std::result::Result<NetworkConfiguration, TwinError>,
    ) -> Result<u64> {
        self.mutate(id, owner, |t| {
            let config = map(t)?;
            t.reconfigure(config)?;
            Ok(t.generation())
        })
    }
    pub fn add_region(
        &self,
        id: Uuid,
        owner: OwnerId,
        interval: BranchInterval,
    ) -> Result<RegionId> {
        self.active(id, owner, |t| t.add_region(interval))
    }
    pub fn prepare_simulation(&self, id: Uuid, owner: OwnerId) -> Result<SessionJob> {
        self.mutate(id, owner, |t| {
            let job = t.prepare_simulation()?;
            let cancellation = job.cancellation_handle();
            Ok(SessionJob {
                id,
                owner,
                job: Some(job),
                lease: Some(WorkerLease(cancellation)),
            })
        })
    }
    pub fn commit_simulation(
        &self,
        mut completion: SessionCompletion,
    ) -> Result<Arc<SimulationResult>> {
        let result = self.mutate(completion.id, completion.owner, |t| {
            t.commit_simulation(completion.completion.take().expect("owned completion"))
        });
        // Dropping the lease also safely releases an abandoned reservation. It
        // only touches its own atomic flag, never an entry mutex or a newer job.
        drop(completion.lease.take());
        result
    }
    pub fn cancel_simulation(&self, id: Uuid, owner: OwnerId) -> Result<bool> {
        self.active(id, owner, |t| Ok(t.cancel_simulation()))
    }
    pub fn close(&self, id: Uuid, owner: OwnerId, reason: CloseReason) -> Result<SessionStatus> {
        let entry = self.entry(id, owner)?;
        let (case, staged) = {
            let mut guard = lock(&entry)?;
            if let State::Published {
                receipt,
                cleanup_pending,
                ..
            } = &guard.state
            {
                if !cleanup_pending {
                    return Ok(guard.status());
                }
                let case_id = receipt.case_id;
                drop(guard);
                let cleaned = self.cleanup_case(case_id);
                let mut guard = lock(&entry)?;
                if let State::Published {
                    cleanup_pending, ..
                } = &mut guard.state
                {
                    *cleanup_pending = !cleaned;
                }
                return Ok(guard.status());
            }
            if let State::Active(active) = &mut guard.state {
                if matches!(active.study, Some(managed_study::StudySlot::Pending { .. })) {
                    return Err(SessionError::StudyRetentionPending);
                }
                if let Some(managed_study::StudySlot::Running { cancellation, .. }) =
                    active.study.take()
                {
                    cancellation.cancel();
                }
                if matches!(
                    active.comparison,
                    Some(managed_comparison::ComparisonSlot::Pending { .. })
                ) {
                    return Err(SessionError::ComparisonRetentionPending);
                }
                if let Some(managed_comparison::ComparisonSlot::Running { cancellation, .. }) =
                    active.comparison.take()
                {
                    cancellation.cancel();
                }
                active.twin.cancel_simulation();
            }
            if matches!(guard.state, State::Active(_)) {
                let State::Active(raw) = std::mem::replace(
                    &mut guard.state,
                    State::Closing(Closing {
                        raw: None,
                        case: None,
                        reason,
                        staged: false,
                        busy: false,
                        failure: None,
                    }),
                ) else {
                    unreachable!()
                };
                let State::Closing(closing) = &mut guard.state else {
                    unreachable!()
                };
                closing.raw = Some(raw);
            }
            let State::Closing(closing) = &mut guard.state else {
                unreachable!()
            };
            if closing.busy {
                return Ok(guard.status());
            }
            if closing.case.is_none() {
                let raw = closing
                    .raw
                    .as_ref()
                    .expect("raw state until projection succeeds");
                match project(&raw.twin, raw.context) {
                    Ok(case) => {
                        closing.case = Some(Arc::new(case.with_identity_of(raw.checkpoint.case())))
                    }
                    Err(_) => {
                        closing.failure = Some(PublicationFailure::Projection);
                        return Ok(guard.status());
                    }
                }
            }
            closing.busy = true;
            (
                closing.case.as_ref().expect("prepared case").clone(),
                closing.staged,
            )
        };
        let _lease = PublicationLease(entry.clone());
        if !staged {
            if stage_verified(self.outbox.as_ref(), &case).is_err() {
                let mut guard = lock(&entry)?;
                if let State::Closing(c) = &mut guard.state {
                    c.busy = false;
                    c.failure = Some(PublicationFailure::Stage);
                }
                return Ok(guard.status());
            }
            let raw = {
                let mut guard = lock(&entry)?;
                let State::Closing(c) = &mut guard.state else {
                    unreachable!()
                };
                c.staged = true;
                c.raw.take()
            };
            drop(raw); // Only durable de-identified retry data remains owned here.
        }
        match publish_verified(self.repository.as_ref(), &case) {
            Ok(receipt) => {
                let cleanup_pending = !self.cleanup_case(case.id());
                let mut guard = lock(&entry)?;
                let State::Closing(c) = &guard.state else {
                    unreachable!()
                };
                let reason = c.reason;
                guard.state = State::Published {
                    reason,
                    receipt,
                    cleanup_pending,
                };
                guard.expires = deadline(self.clock.now(), self.options.completed_ttl)?;
                Ok(guard.status())
            }
            Err(error) => {
                let mut guard = lock(&entry)?;
                if let State::Closing(c) = &mut guard.state {
                    c.busy = false;
                    c.failure = Some(if matches!(error, StoreError::InvalidReceipt) {
                        PublicationFailure::ReceiptVerification
                    } else {
                        PublicationFailure::Publish
                    });
                }
                Ok(guard.status())
            }
        }
    }
    fn cleanup_case(&self, id: Uuid) -> bool {
        // Preserve the authoritative final outbox record until the mutable
        // checkpoint is durably gone. A crash cannot resurrect an older case.
        self.checkpoints
            .complete(id)
            .and_then(|_| self.outbox.complete(id))
            .is_ok()
    }
    /// Bounded maintenance pass: busy per-session mutations are skipped, while
    /// published receipt tombstones are removed only after successful cleanup.
    pub fn sweep(&self) -> Result<Vec<SessionStatus>> {
        let now = self.clock.now();
        let entries = lock(&self.entries)?.values().cloned().collect::<Vec<_>>();
        #[derive(Clone, Copy)]
        enum Maintenance {
            Close(CloseReason),
            Checkpoint,
            Comparison,
            Study,
        }
        let mut due = Vec::new();
        let mut remove = Vec::new();
        for entry in entries {
            if let Ok(guard) = entry.try_lock() {
                match &guard.state {
                    State::Published {
                        cleanup_pending: false,
                        ..
                    } if now >= guard.expires => remove.push(guard.id),
                    State::Active(a)
                        if matches!(a.study, Some(managed_study::StudySlot::Pending { .. })) =>
                    {
                        due.push((guard.id, guard.owner, Maintenance::Study));
                    }
                    State::Active(a)
                        if matches!(
                            a.comparison,
                            Some(managed_comparison::ComparisonSlot::Pending { .. })
                        ) =>
                    {
                        due.push((guard.id, guard.owner, Maintenance::Comparison));
                    }
                    State::Active(_) if now >= guard.expires => {
                        due.push((
                            guard.id,
                            guard.owner,
                            Maintenance::Close(CloseReason::Expired),
                        ));
                    }
                    State::Active(a) if a.checkpoint_pending => {
                        due.push((guard.id, guard.owner, Maintenance::Checkpoint));
                    }
                    State::Closing(c) if !c.busy => {
                        due.push((guard.id, guard.owner, Maintenance::Close(c.reason)));
                    }
                    State::Published {
                        cleanup_pending: true,
                        reason,
                        ..
                    } => due.push((guard.id, guard.owner, Maintenance::Close(*reason))),
                    _ => {}
                }
            }
        }
        {
            let mut entries = lock(&self.entries)?;
            for id in remove {
                entries.remove(&id);
            }
        }
        due.sort_by_key(|(id, _, _)| *id);
        let selected = {
            let mut cursor = lock(&self.maintenance_cursor)?;
            let split = cursor.map_or(0, |last| due.partition_point(|(id, _, _)| *id <= last));
            let selected = due[split..]
                .iter()
                .chain(&due[..split])
                .take(self.options.maintenance_batch)
                .copied()
                .collect::<Vec<_>>();
            if let Some((id, _, _)) = selected.last() {
                *cursor = Some(*id);
            }
            selected
        };
        let statuses = selected
            .into_iter()
            .map(|(id, owner, task)| match task {
                Maintenance::Close(reason) => self.close(id, owner, reason),
                Maintenance::Checkpoint => self.retry_checkpoint(id, owner),
                Maintenance::Comparison => self.maintain_comparison(id, owner),
                Maintenance::Study => self.maintain_study(id, owner),
            })
            .collect::<Result<Vec<_>>>()?;
        // Startup scans also progress when no active comparison/session exists.
        // Failures remain reflected in publisher recovery status and are retried.
        if let Some(publisher) = &self.comparison_publisher {
            if matches!(
                publisher.status(),
                Ok(crate::comparison_recovery::RecoveryStatus::Recovering { .. })
            ) {
                let _ = publisher.recover_next(self.options.maintenance_batch);
            }
        }
        if let Some(publisher) = &self.study_publisher {
            if publisher.status().is_ok_and(|s| !s.is_ready()) {
                let _ = publisher.recover_next(self.options.maintenance_batch);
            }
        }
        Ok(statuses)
    }
    pub fn close_all(&self) -> Result<Vec<SessionStatus>> {
        let entries = lock(&self.entries)?.values().cloned().collect::<Vec<_>>();
        let ids = entries
            .iter()
            .map(|entry| {
                let e = lock(entry)?;
                Ok((e.id, e.owner))
            })
            .collect::<Result<Vec<_>>>()?;
        let mut statuses = Vec::with_capacity(ids.len());
        let mut first_error = None;
        for (id, owner) in ids {
            match self.close(id, owner, CloseReason::Shutdown) {
                Ok(status) => statuses.push(status),
                Err(error) => {
                    if first_error.is_none() {
                        first_error = Some(error);
                    }
                }
            }
        }
        match first_error {
            Some(error) => Err(error),
            None => Ok(statuses),
        }
    }
    /// On restart, recover independent prepared cases. No live session identity
    /// or raw anatomy is present in the outbox. Invalid entries remain visible.
    pub fn recover_pending(
        &self,
        after: Option<Uuid>,
        limit: usize,
    ) -> std::result::Result<Vec<RecoveryOutcome>, StoreError> {
        // Startup-only: serialize with admission and reject recovery of live
        // checkpoints. Production hosts hold the store's exclusive OS lease.
        let entries = self.entries.lock().map_err(|_| StoreError::Conflict)?;
        if !entries.is_empty() {
            return Err(StoreError::Conflict);
        }
        let ids = self
            .outbox
            .list(after, limit)?
            .into_iter()
            .chain(self.checkpoints.list(after, limit)?)
            .collect::<std::collections::BTreeSet<_>>();
        let outcomes = ids
            .into_iter()
            .take(limit)
            .map(|id| {
                let result = (|| {
                    let case = match self.outbox.load(id) {
                        Ok(case) => case,
                        Err(StoreError::NotFound) => {
                            let checkpoint = self.checkpoints.load(id)?;
                            stage_verified(self.outbox.as_ref(), checkpoint.case())?;
                            checkpoint.case().clone()
                        }
                        Err(e) => return Err(e),
                    };
                    publish_verified(self.repository.as_ref(), &case)
                })();
                match result {
                    Ok(receipt) => RecoveryOutcome {
                        case_id: id,
                        receipt: Some(receipt),
                        cleanup_pending: !self.cleanup_case(id),
                        error: None,
                    },
                    Err(error) => RecoveryOutcome {
                        case_id: id,
                        receipt: None,
                        cleanup_pending: false,
                        error: Some(error),
                    },
                }
            })
            .collect();
        if self.outbox.list(None, 1)?.is_empty() && self.checkpoints.list(None, 1)?.is_empty() {
            self.recovery_required.store(false, Ordering::Release);
        }
        Ok(outcomes)
    }
    pub fn start_reaper(self: &Arc<Self>, interval: Duration) -> Result<ReaperHandle> {
        if interval.is_zero() {
            return Err(Error::InvalidInput("reaper interval").into());
        }
        let weak = Arc::downgrade(self);
        let stop = Arc::new((Mutex::new(false), Condvar::new()));
        let signal = stop.clone();
        let health = Arc::new(ReaperCounters::default());
        let counters = health.clone();
        let worker = thread::spawn(move || {
            loop {
                let (mutex, wake) = &*signal;
                let Ok(guard) = mutex.lock() else {
                    break;
                };
                let Ok((guard, _)) = wake.wait_timeout_while(guard, interval, |stop| !*stop) else {
                    break;
                };
                if *guard {
                    break;
                }
                drop(guard);
                let Some(registry) = weak.upgrade() else {
                    break;
                };
                match registry.sweep() {
                    Ok(statuses) => {
                        let pending = statuses
                            .iter()
                            .filter(|s| {
                                s.checkpoint.as_ref().is_some_and(|c| c.pending)
                                    || matches!(s.study, Some(ManagedStudyStatus::Pending { .. }))
                                    || matches!(
                                        s.comparison,
                                        Some(ManagedComparisonStatus::Pending { .. })
                                    )
                                    || matches!(
                                        s.state,
                                        SessionState::Closing {
                                            last_failure: Some(_),
                                            ..
                                        } | SessionState::Published {
                                            cleanup_pending: true,
                                            ..
                                        }
                                    )
                            })
                            .count();
                        let recovery_pending =
                            registry.comparison_publisher.as_ref().is_some_and(|p| {
                                !matches!(
                                    p.status(),
                                    Ok(crate::comparison_recovery::RecoveryStatus::Ready)
                                )
                            });
                        let study_recovery_pending = registry
                            .study_publisher
                            .as_ref()
                            .is_some_and(|p| !p.status().is_ok_and(|s| s.is_ready()));
                        counters.pending_failures.fetch_add(
                            pending as u64
                                + u64::from(recovery_pending)
                                + u64::from(study_recovery_pending),
                            Ordering::Relaxed,
                        );
                    }
                    Err(_) => {
                        counters.failed_passes.fetch_add(1, Ordering::Relaxed);
                    }
                }
                counters.passes.fetch_add(1, Ordering::Release);
            }
        });
        Ok(ReaperHandle {
            stop,
            worker: Some(worker),
            health,
        })
    }
}
struct PublicationLease(Arc<Mutex<Entry>>);
impl Drop for PublicationLease {
    fn drop(&mut self) {
        if let Ok(mut entry) = self.0.lock()
            && let State::Closing(c) = &mut entry.state
        {
            c.busy = false;
        }
    }
}
struct WorkerLease(CancellationHandle);
impl Drop for WorkerLease {
    fn drop(&mut self) {
        self.0.cancel();
    }
}
pub struct SessionJob {
    id: Uuid,
    owner: OwnerId,
    job: Option<SimulationJob>,
    lease: Option<WorkerLease>,
}
impl SessionJob {
    pub fn model_kind(&self) -> hemo_twin_state::assembly::ModelKind {
        self.job.as_ref().expect("owned job").model_kind()
    }
    /// Cancels this reservation only, including after a newer job has started.
    pub fn cancellation_handle(&self) -> CancellationHandle {
        self.job.as_ref().expect("owned job").cancellation_handle()
    }
    pub fn identity(&self) -> SimulationIdentity {
        self.job.as_ref().expect("owned job").identity()
    }
    pub fn is_cancelled(&self) -> bool {
        self.job.as_ref().is_none_or(SimulationJob::is_cancelled)
    }
    pub fn execute(self, request: SimulationRequest) -> SessionCompletion {
        self.execute_observed(request, |_| {})
    }
    pub fn execute_observed(
        mut self,
        request: SimulationRequest,
        observer: impl FnMut(SimulationProgress<'_>),
    ) -> SessionCompletion {
        let completion = self
            .job
            .take()
            .expect("owned job")
            .execute_observed(request, observer);
        SessionCompletion {
            id: self.id,
            owner: self.owner,
            completion: Some(completion),
            lease: self.lease.take(),
        }
    }
}
pub struct SessionCompletion {
    id: Uuid,
    owner: OwnerId,
    completion: Option<SimulationCompletion>,
    lease: Option<WorkerLease>,
}
#[derive(Debug)]
pub struct RecoveryOutcome {
    pub case_id: Uuid,
    pub receipt: Option<Receipt>,
    pub cleanup_pending: bool,
    pub error: Option<StoreError>,
}
pub struct ReaperHandle {
    stop: Arc<(Mutex<bool>, Condvar)>,
    worker: Option<JoinHandle<()>>,
    health: Arc<ReaperCounters>,
}
#[derive(Default)]
struct ReaperCounters {
    passes: AtomicU64,
    failed_passes: AtomicU64,
    pending_failures: AtomicU64,
}
#[derive(Debug, Clone, Copy)]
pub struct ReaperHealth {
    pub passes: u64,
    pub failed_passes: u64,
    pub pending_failure_observations: u64,
    pub stopped: bool,
}
impl ReaperHandle {
    pub fn health(&self) -> ReaperHealth {
        ReaperHealth {
            passes: self.health.passes.load(Ordering::Acquire),
            failed_passes: self.health.failed_passes.load(Ordering::Relaxed),
            pending_failure_observations: self.health.pending_failures.load(Ordering::Relaxed),
            stopped: self.worker.as_ref().is_none_or(JoinHandle::is_finished),
        }
    }
    /// Joins after any current storage call finishes; not a hard I/O deadline.
    pub fn stop(mut self) -> std::thread::Result<()> {
        self.signal();
        self.worker.take().expect("owned worker").join()
    }
    fn signal(&self) {
        let (lock, wake) = &*self.stop;
        if let Ok(mut flag) = lock.lock() {
            *flag = true;
            wake.notify_all();
        }
    }
}
impl Drop for ReaperHandle {
    fn drop(&mut self) {
        self.signal();
    }
}
