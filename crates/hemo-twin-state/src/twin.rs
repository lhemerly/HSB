//! Revision ownership and optimistic, cancellable simulation transactions.
use crate::assembly::{
    AssembledNetwork, ModelKind, NetworkConfiguration, NetworkFrame, TerminalArchive, assemble,
};
use hemo_core::uom::si::time::second;
use hemo_core::{Error, Time, error::positive};
use hemo_dataset::policy;
use hemo_intervene::revision::{
    AnatomyRevision, BranchInterval, Intervention, InterventionEngine, RevisionId,
};
use hemo_solver_1d::network::AdvanceBudget;
use std::{
    collections::HashMap,
    sync::{
        Arc,
        atomic::{AtomicBool, Ordering},
    },
};
use uuid::Uuid;

#[derive(Debug, thiserror::Error, PartialEq)]
pub enum TwinError {
    #[error(transparent)]
    Model(#[from] Error),
    #[error("unknown anatomy revision")]
    UnknownRevision,
    #[error("a simulation is already in progress")]
    Busy,
    #[error("simulation belongs to a different or superseded twin state")]
    StaleSimulation,
}
pub type Result<T> = std::result::Result<T, TwinError>;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct TwinId(Uuid);
impl TwinId {
    pub fn as_uuid(self) -> Uuid {
        self.0
    }
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash)]
pub struct RegionId(Uuid);
impl RegionId {
    pub fn as_uuid(self) -> Uuid {
        self.0
    }
}
#[derive(Debug, Clone, Copy)]
pub struct RegionOfInterest {
    pub id: RegionId,
    pub anatomy_revision: RevisionId,
    pub interval: BranchInterval,
}
#[derive(Debug, Clone, Copy)]
pub struct TwinLimits {
    pub maximum_revisions: usize,
    pub maximum_regions: usize,
    pub maximum_samples: usize,
    /// Total branch plus compartment records across all output frames in one run.
    pub maximum_frame_records: usize,
    pub maximum_solver_steps: usize,
    pub maximum_solver_attempts: usize,
}
impl Default for TwinLimits {
    fn default() -> Self {
        Self {
            maximum_revisions: 32,
            maximum_regions: 128,
            maximum_samples: 10_000,
            maximum_frame_records: 1_000_000,
            maximum_solver_steps: 1_000_000,
            maximum_solver_attempts: 2_000_000,
        }
    }
}
impl TwinLimits {
    fn validate(self) -> Result<()> {
        if !(1..=1024).contains(&self.maximum_revisions)
            || !(1..=10_000).contains(&self.maximum_regions)
            || !(2..=100_000).contains(&self.maximum_samples)
            || !(1..=2_000_000).contains(&self.maximum_frame_records)
            || self.maximum_solver_steps == 0
            || self.maximum_solver_attempts < self.maximum_solver_steps
        {
            return Err(Error::InvalidInput("invalid twin limits").into());
        }
        Ok(())
    }
}
pub struct DigitalTwin {
    id: TwinId,
    root_revision: RevisionId,
    active_revision: RevisionId,
    revisions: HashMap<RevisionId, AnatomyRevision>,
    configuration: NetworkConfiguration,
    terminal_archive: TerminalArchive,
    network: AssembledNetwork,
    generation: u64,
    regions: HashMap<RegionId, RegionOfInterest>,
    latest_result: Option<Arc<SimulationResult>>,
    in_flight: Option<JobTicket>,
    run_sequence: u64,
    limits: TwinLimits,
}
impl DigitalTwin {
    /// API callers must also check policy acknowledgment before expensive raw
    /// ingestion. This second gate prevents bypass through a different adapter.
    pub fn new(
        root: AnatomyRevision,
        configuration: NetworkConfiguration,
        acknowledged_policy: &str,
        limits: TwinLimits,
    ) -> Result<Self> {
        policy::check_acknowledgment(acknowledged_policy)?;
        limits.validate()?;
        if root.parent_id().is_some() {
            return Err(Error::InvalidInput("twin must start with a root revision").into());
        }
        let network = assemble(&root, &configuration)?;
        let terminal_archive = TerminalArchive::new(&root, &configuration)?;
        let revision = root.id();
        Ok(Self {
            id: TwinId(Uuid::new_v4()),
            root_revision: revision,
            active_revision: revision,
            revisions: HashMap::from([(revision, root)]),
            configuration,
            terminal_archive,
            network,
            generation: 0,
            regions: HashMap::new(),
            latest_result: None,
            in_flight: None,
            run_sequence: 0,
            limits,
        })
    }
    pub fn id(&self) -> TwinId {
        self.id
    }
    pub fn generation(&self) -> u64 {
        self.generation
    }
    pub fn acknowledged_policy(&self) -> &'static str {
        policy::POLICY_VERSION
    }
    pub fn active_revision(&self) -> &AnatomyRevision {
        &self.revisions[&self.active_revision]
    }
    pub fn revision(&self, id: RevisionId) -> Option<&AnatomyRevision> {
        self.revisions.get(&id)
    }
    pub fn revision_ids(&self) -> Vec<RevisionId> {
        let mut ids = self.revisions.keys().copied().collect::<Vec<_>>();
        ids.sort_by_key(|id| id.as_uuid());
        ids
    }
    pub fn configuration(&self) -> &NetworkConfiguration {
        &self.configuration
    }
    pub fn network(&self) -> &AssembledNetwork {
        &self.network
    }
    /// Construct an independent, resting scenario from the current revision and
    /// configuration. The returned twin has its own identity and no live jobs.
    pub(crate) fn comparison_snapshot(&self) -> Result<Self> {
        let network = assemble(self.active_revision(), &self.configuration)?;
        Ok(Self {
            id: TwinId(Uuid::new_v4()),
            root_revision: self.root_revision,
            active_revision: self.active_revision,
            revisions: self.revisions.clone(),
            configuration: self.configuration.clone(),
            terminal_archive: self.terminal_archive.clone(),
            network,
            generation: 0,
            regions: HashMap::new(),
            latest_result: None,
            in_flight: None,
            run_sequence: 0,
            limits: self.limits,
        })
    }
    pub fn latest_result(&self) -> Option<&Arc<SimulationResult>> {
        self.latest_result.as_ref()
    }
    pub fn regions(&self) -> impl Iterator<Item = &RegionOfInterest> {
        self.regions.values()
    }
    pub fn add_region(&mut self, interval: BranchInterval) -> Result<RegionId> {
        self.active_revision()
            .centerlines()
            .branch_length_m(interval.branch_id())?;
        if self.regions.len() >= self.limits.maximum_regions {
            return Err(Error::ResourceLimit("twin region count").into());
        }
        let id = RegionId(Uuid::new_v4());
        self.regions.insert(
            id,
            RegionOfInterest {
                id,
                anatomy_revision: self.active_revision,
                interval,
            },
        );
        Ok(id)
    }
    pub fn remove_region(&mut self, id: RegionId) -> bool {
        self.regions.remove(&id).is_some()
    }
    fn next_generation(&self) -> Result<u64> {
        self.generation
            .checked_add(1)
            .ok_or_else(|| Error::ResourceLimit("twin state generation").into())
    }
    /// New anatomy and a newly assembled, resting network are committed together.
    /// A failed geometry operation or assembly leaves the current state/job intact.
    pub fn apply_interventions(
        &mut self,
        engine: &InterventionEngine<'_>,
        actions: &[Intervention],
    ) -> Result<RevisionId> {
        self.apply_interventions_validated(engine, actions, |_| Ok(()))
    }
    /// Allow the owning lifecycle to validate scientific retention before any
    /// anatomy/network/job state changes. The callback sees an immutable candidate.
    pub fn apply_interventions_validated(
        &mut self,
        engine: &InterventionEngine<'_>,
        actions: &[Intervention],
        validate: impl FnOnce(&AnatomyRevision) -> hemo_core::Result<()>,
    ) -> Result<RevisionId> {
        if self.revisions.len() >= self.limits.maximum_revisions {
            return Err(Error::ResourceLimit("twin revision count").into());
        }
        let generation = self.next_generation()?;
        let revised = engine.apply_batch(self.active_revision(), actions)?;
        validate(&revised)?;
        let configuration = self
            .terminal_archive
            .for_revision(&self.configuration, &revised)?;
        let network = assemble(&revised, &configuration)?;
        let id = revised.id();
        self.cancel_simulation();
        self.revisions.insert(id, revised);
        self.active_revision = id;
        self.network = network;
        self.configuration = configuration;
        self.generation = generation;
        self.latest_result = None;
        self.regions.clear();
        Ok(id)
    }
    /// Selecting another retained revision resets flow to its configured initial
    /// state; no pressure/flow array is silently transferred between anatomies.
    pub fn select_revision(&mut self, id: RevisionId) -> Result<()> {
        if id == self.active_revision {
            return Ok(());
        }
        let anatomy = self.revisions.get(&id).ok_or(TwinError::UnknownRevision)?;
        let configuration = self
            .terminal_archive
            .for_revision(&self.configuration, anatomy)?;
        let network = assemble(anatomy, &configuration)?;
        let generation = self.next_generation()?;
        self.cancel_simulation();
        self.active_revision = id;
        self.network = network;
        self.configuration = configuration;
        self.generation = generation;
        self.latest_result = None;
        self.regions.clear();
        Ok(())
    }
    pub fn remove_revision(&mut self, id: RevisionId) -> Result<()> {
        if !self.revisions.contains_key(&id) {
            return Err(TwinError::UnknownRevision);
        }
        if id == self.root_revision
            || id == self.active_revision
            || self.revisions.values().any(|r| r.parent_id() == Some(id))
        {
            return Err(
                Error::InvalidInput("cannot remove active, root or parent revision").into(),
            );
        }
        self.revisions.remove(&id);
        Ok(())
    }
    pub fn reconfigure(&mut self, configuration: NetworkConfiguration) -> Result<()> {
        let terminal_archive = self
            .terminal_archive
            .updated(self.active_revision(), &configuration)?;
        let network = assemble(self.active_revision(), &configuration)?;
        let generation = self.next_generation()?;
        self.cancel_simulation();
        self.configuration = configuration;
        self.terminal_archive = terminal_archive;
        self.network = network;
        self.generation = generation;
        self.latest_result = None;
        Ok(())
    }
    /// Snapshot for an external worker. The job owns its numerical state, so the
    /// twin need not be locked while it executes. Only one job may be reserved.
    pub fn prepare_simulation(&mut self) -> Result<SimulationJob> {
        if self
            .in_flight
            .as_ref()
            .is_some_and(|ticket| ticket.cancelled.load(Ordering::Acquire))
        {
            self.in_flight = None;
        }
        if self.in_flight.is_some() {
            return Err(TwinError::Busy);
        }
        self.next_generation()?;
        let sequence = self
            .run_sequence
            .checked_add(1)
            .ok_or(Error::ResourceLimit("simulation sequence overflow"))?;
        let ticket = JobTicket {
            id: Uuid::new_v4(),
            twin: self.id,
            revision: self.active_revision,
            generation: self.generation,
            sequence,
            cancelled: Arc::new(AtomicBool::new(false)),
        };
        self.in_flight = Some(ticket.clone());
        self.run_sequence = sequence;
        Ok(SimulationJob {
            ticket,
            network: self.network.clone(),
            limits: self.limits,
        })
    }
    pub fn cancel_simulation(&mut self) -> bool {
        if let Some(ticket) = self.in_flight.take() {
            ticket.cancelled.store(true, Ordering::Release);
            true
        } else {
            false
        }
    }
    pub fn simulation_in_progress(&self) -> bool {
        self.in_flight.is_some()
    }
    pub fn simulation_identity(&self) -> Option<SimulationIdentity> {
        self.in_flight
            .as_ref()
            .filter(|t| !t.cancelled.load(Ordering::Acquire))
            .map(JobTicket::identity)
    }
    pub fn commit_simulation(
        &mut self,
        completion: SimulationCompletion,
    ) -> Result<Arc<SimulationResult>> {
        let current = self
            .in_flight
            .as_ref()
            .is_some_and(|ticket| ticket.id == completion.ticket.id);
        if !current
            || completion.ticket.twin != self.id
            || completion.ticket.revision != self.active_revision
            || completion.ticket.generation != self.generation
        {
            return Err(TwinError::StaleSimulation);
        }
        let generation = self.next_generation()?;
        self.in_flight = None;
        completion.ticket.check()?;
        let completed = completion.outcome?;
        self.network = completed.network;
        self.generation = generation;
        self.latest_result = Some(completed.result.clone());
        Ok(completed.result)
    }
}
impl Drop for DigitalTwin {
    fn drop(&mut self) {
        self.cancel_simulation();
    }
}
#[derive(Clone)]
struct JobTicket {
    id: Uuid,
    twin: TwinId,
    revision: RevisionId,
    generation: u64,
    sequence: u64,
    cancelled: Arc<AtomicBool>,
}
impl JobTicket {
    fn identity(&self) -> SimulationIdentity {
        SimulationIdentity {
            twin_id: self.twin,
            anatomy_revision: self.revision,
            source_generation: self.generation,
            run_id: self.id,
            run_sequence: self.sequence,
        }
    }
    fn check(&self) -> hemo_core::Result<()> {
        if self.cancelled.load(Ordering::Acquire) {
            Err(Error::Cancelled)
        } else {
            Ok(())
        }
    }
}
#[derive(Debug, Clone, Copy)]
pub struct SimulationRequest {
    pub duration: Time,
    pub sample_interval: Time,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct SimulationIdentity {
    pub twin_id: TwinId,
    pub anatomy_revision: RevisionId,
    pub source_generation: u64,
    pub run_id: Uuid,
    /// Monotonic reservation order, including cancelled/failed runs. Distinct
    /// from the state generation, which changes only on committed mutations.
    pub run_sequence: u64,
}
/// Borrowed progress from an uncommitted worker snapshot. Consumers must wait
/// for commit confirmation before treating these samples as the twin result.
pub struct SimulationProgress<'a> {
    pub identity: SimulationIdentity,
    pub frame_index: usize,
    pub frame: &'a NetworkFrame,
}
#[derive(Debug)]
pub struct SimulationResult {
    pub twin_id: TwinId,
    pub anatomy_revision: RevisionId,
    /// Twin state generation after this successful commit.
    pub generation: u64,
    pub run_id: Uuid,
    pub run_sequence: u64,
    pub model_kind: ModelKind,
    pub frames: Vec<NetworkFrame>,
    pub accepted_steps: usize,
    pub attempted_steps: usize,
    pub external_volume_in_m3: f64,
    pub distal_volume_out_m3: f64,
    /// Balance of the arterial network (including any RCR capacitors).
    pub summed_volume_balance_error_m3: f64,
    /// Combined 0D plus 1D final minus initial volume; absent for open reservoirs.
    pub total_circulation_volume_change_m3: Option<f64>,
}
pub struct SimulationJob {
    ticket: JobTicket,
    network: AssembledNetwork,
    limits: TwinLimits,
}
/// A worker owner may cancel without locking the twin. A subsequent prepare
/// reaps the cancelled reservation; a cancelled completion cannot commit.
#[derive(Clone)]
pub struct CancellationHandle(Arc<AtomicBool>);
impl CancellationHandle {
    pub fn cancel(&self) {
        self.0.store(true, Ordering::Release);
    }
    pub fn is_cancelled(&self) -> bool {
        self.0.load(Ordering::Acquire)
    }
}
pub struct SimulationCompletion {
    ticket: JobTicket,
    outcome: Result<CompletedRun>,
}
struct CompletedRun {
    network: AssembledNetwork,
    result: Arc<SimulationResult>,
}
impl SimulationCompletion {
    pub fn error(&self) -> Option<&TwinError> {
        self.outcome.as_ref().err()
    }
}
impl SimulationJob {
    pub fn model_kind(&self) -> ModelKind {
        self.network.model_kind()
    }
    pub fn identity(&self) -> SimulationIdentity {
        self.ticket.identity()
    }
    pub fn cancellation_handle(&self) -> CancellationHandle {
        CancellationHandle(self.ticket.cancelled.clone())
    }
    pub fn is_cancelled(&self) -> bool {
        self.ticket.cancelled.load(Ordering::Acquire)
    }
    pub fn execute(self, request: SimulationRequest) -> SimulationCompletion {
        self.execute_observed(request, |_| {})
    }
    /// The observer runs synchronously between completed output intervals,
    /// outside the twin lock. It must be fast and must not block on transport.
    /// No scheduler, channel implementation or network type crosses this port.
    pub fn execute_observed(
        mut self,
        request: SimulationRequest,
        mut observer: impl FnMut(SimulationProgress<'_>),
    ) -> SimulationCompletion {
        let result = self.run(request, &mut observer);
        let outcome = result.map(|result| CompletedRun {
            network: self.network,
            result: Arc::new(result),
        });
        SimulationCompletion {
            ticket: self.ticket,
            outcome,
        }
    }
    fn run(
        &mut self,
        request: SimulationRequest,
        observer: &mut impl FnMut(SimulationProgress<'_>),
    ) -> Result<SimulationResult> {
        self.ticket.check()?;
        positive(
            request.duration.value,
            "simulation duration must be positive",
        )?;
        positive(
            request.sample_interval.value,
            "simulation sampling interval must be positive",
        )?;
        let intervals = (request.duration.value / request.sample_interval.value)
            .ceil()
            .max(1.0);
        if !intervals.is_finite()
            || intervals >= self.limits.maximum_samples as f64
            || (intervals as usize + 1).saturating_mul(self.network.frame_record_count())
                > self.limits.maximum_frame_records
        {
            return Err(Error::ResourceLimit("simulation output budget").into());
        }
        let start = self.network.network().time_seconds();
        let end = start + request.duration.value;
        if !end.is_finite() || end <= start {
            return Err(Error::InvalidInput("simulation target time").into());
        }
        let initial_total = self.network.circulation().map(|c| c.total_volume().value);
        let mut result = SimulationResult {
            twin_id: self.ticket.twin,
            anatomy_revision: self.ticket.revision,
            generation: self.ticket.generation + 1,
            run_id: self.ticket.id,
            run_sequence: self.ticket.sequence,
            model_kind: self.network.model_kind(),
            total_circulation_volume_change_m3: initial_total.map(|_| 0.0),
            frames: Vec::with_capacity(intervals as usize + 1),
            accepted_steps: 0,
            attempted_steps: 0,
            external_volume_in_m3: 0.0,
            distal_volume_out_m3: 0.0,
            summed_volume_balance_error_m3: 0.0,
        };
        result.frames.push(self.network.frame()?);
        observer(SimulationProgress {
            identity: self.identity(),
            frame_index: 0,
            frame: &result.frames[0],
        });
        for i in 1..=intervals as usize {
            self.ticket.check()?;
            let target = if i == intervals as usize {
                end
            } else {
                (start + i as f64 * request.sample_interval.value).min(end)
            };
            let ticket = &self.ticket;
            let advance = self.network.advance_bounded(
                Time::new::<second>(target - self.network.network().time_seconds()),
                || ticket.check(),
                AdvanceBudget {
                    maximum_steps: self.limits.maximum_solver_steps - result.accepted_steps,
                    maximum_attempts: self.limits.maximum_solver_attempts - result.attempted_steps,
                },
            )?;
            result.accepted_steps = result
                .accepted_steps
                .checked_add(advance.steps)
                .ok_or(Error::ResourceLimit("simulation step counter"))?;
            result.attempted_steps = result
                .attempted_steps
                .checked_add(advance.attempts)
                .ok_or(Error::ResourceLimit("simulation attempt counter"))?;
            result.external_volume_in_m3 += advance.external_volume_in.value;
            result.distal_volume_out_m3 += advance.distal_volume_out.value;
            result.summed_volume_balance_error_m3 += advance.volume_balance_error.value;
            if [
                result.external_volume_in_m3,
                result.distal_volume_out_m3,
                result.summed_volume_balance_error_m3,
            ]
            .iter()
            .any(|v| !v.is_finite())
            {
                return Err(Error::Numerical("simulation ledger overflow").into());
            }
            result.frames.push(self.network.frame()?);
            self.ticket.check()?;
            observer(SimulationProgress {
                identity: self.identity(),
                frame_index: i,
                frame: &result.frames[i],
            });
        }
        result.total_circulation_volume_change_m3 = initial_total.map(|initial| {
            self.network
                .circulation()
                .expect("unchanged model")
                .total_volume()
                .value
                - initial
        });
        if result
            .total_circulation_volume_change_m3
            .is_some_and(|v| !v.is_finite())
        {
            return Err(Error::Numerical("circulation ledger overflow").into());
        }
        self.ticket.check()?;
        Ok(result)
    }
}
