//! Bounded, per-subscribed-session scientific frame buffers. No socket IO or
//! serialization while holding a buffer lock; workers never wait for clients.
use hemo_lifecycle::{ActiveObservation, OwnerId};
use hemo_twin_state::{
    assembly::NetworkFrame,
    twin::{SimulationIdentity, SimulationProgress, SimulationResult},
};
use serde::Serialize;
use std::{
    collections::{HashMap, VecDeque},
    sync::{Arc, Mutex, Weak},
};
use uuid::Uuid;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub(super) struct Identity {
    pub twin_id: Uuid,
    pub revision_id: Uuid,
    pub source_generation: u64,
    pub run_id: Uuid,
    pub run_sequence: u64,
}
impl From<SimulationIdentity> for Identity {
    fn from(i: SimulationIdentity) -> Self {
        Self {
            twin_id: i.twin_id.as_uuid(),
            revision_id: i.anatomy_revision.as_uuid(),
            source_generation: i.source_generation,
            run_id: i.run_id,
            run_sequence: i.run_sequence,
        }
    }
}
impl Identity {
    fn result(r: &SimulationResult) -> Self {
        Self {
            twin_id: r.twin_id.as_uuid(),
            revision_id: r.anatomy_revision.as_uuid(),
            source_generation: r.generation - 1,
            run_id: r.run_id,
            run_sequence: r.run_sequence,
        }
    }
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "snake_case")]
pub(super) enum Phase {
    Running,
    Committed,
    Failed,
}
#[derive(Clone)]
pub(super) struct Sample {
    pub index: usize,
    pub frame: Arc<NetworkFrame>,
}
pub(super) struct Batch {
    pub identity: Identity,
    pub phase: Phase,
    pub committed_generation: Option<u64>,
    pub error_code: Option<&'static str>,
    pub frames: Vec<Sample>,
    pub skipped: usize,
    pub caught_up: bool,
}
struct Run {
    identity: Identity,
    phase: Phase,
    committed_generation: Option<u64>,
    error_code: Option<&'static str>,
    frames: VecDeque<Sample>,
}
struct Channel {
    run: Mutex<Option<Run>>,
}
struct Entry {
    channel: Weak<Channel>,
    subscribers: usize,
}
type Key = (Uuid, OwnerId);
pub(crate) struct Hub {
    entries: Mutex<HashMap<Key, Entry>>,
    capacity: usize,
}
impl Hub {
    pub fn new(capacity: usize) -> Self {
        Self {
            entries: Mutex::new(HashMap::new()),
            capacity,
        }
    }
    pub(super) fn subscribe(self: &Arc<Self>, id: Uuid, owner: OwnerId) -> Option<Subscription> {
        let mut entries = self.entries.lock().ok()?;
        let key = (id, owner);
        let entry = entries.entry(key).or_insert_with(|| Entry {
            channel: Weak::new(),
            subscribers: 0,
        });
        let channel = entry.channel.upgrade().unwrap_or_else(|| {
            Arc::new(Channel {
                run: Mutex::new(None),
            })
        });
        entry.channel = Arc::downgrade(&channel);
        entry.subscribers += 1;
        Some(Subscription {
            channel,
            hub: self.clone(),
            key,
        })
    }
    fn channel(&self, key: Key) -> Option<Arc<Channel>> {
        self.entries.lock().ok()?.get(&key)?.channel.upgrade()
    }
    fn update(&self, owner: OwnerId, identity: Identity, update: impl FnOnce(&mut Run)) {
        let Some(channel) = self.channel((identity.twin_id, owner)) else {
            return;
        };
        let Ok(mut slot) = channel.run.lock() else {
            return;
        };
        if slot
            .as_ref()
            .is_some_and(|r| r.identity.run_sequence > identity.run_sequence)
        {
            return;
        }
        if slot
            .as_ref()
            .is_none_or(|r| r.identity.run_sequence < identity.run_sequence)
        {
            *slot = Some(Run {
                identity,
                phase: Phase::Running,
                committed_generation: None,
                error_code: None,
                frames: VecDeque::with_capacity(self.capacity),
            });
        }
        let run = slot.as_mut().expect("initialized run");
        // Same sequence must never be reused for another reservation/identity.
        if run.identity != identity {
            return;
        }
        update(run);
        while run.frames.len() > self.capacity {
            run.frames.pop_front();
        }
    }
    pub fn begin(&self, owner: OwnerId, identity: SimulationIdentity) {
        self.update(owner, identity.into(), |_| {});
    }
    pub fn progress(&self, owner: OwnerId, progress: SimulationProgress<'_>) {
        self.update(owner, progress.identity.into(), |run| {
            if run.phase == Phase::Running
                && run
                    .frames
                    .back()
                    .is_none_or(|s| s.index < progress.frame_index)
            {
                run.frames.push_back(Sample {
                    index: progress.frame_index,
                    frame: Arc::new(progress.frame.clone()),
                });
            }
        });
    }
    pub fn committed(&self, owner: OwnerId, result: &SimulationResult) {
        self.seed(
            owner,
            Identity::result(result),
            result.generation,
            result.frames.len() - 1,
            result.frames.last().expect("completed run frames").clone(),
        );
    }
    pub(super) fn seed(
        &self,
        owner: OwnerId,
        identity: Identity,
        generation: u64,
        frame_index: usize,
        frame: NetworkFrame,
    ) {
        self.update(owner, identity, |run| {
            if run.phase == Phase::Failed {
                return;
            }
            run.phase = Phase::Committed;
            run.committed_generation = Some(generation);
            if run.frames.back().is_none_or(|s| s.index < frame_index) {
                run.frames.push_back(Sample {
                    index: frame_index,
                    frame: Arc::new(frame),
                });
            }
        });
    }
    pub fn failed(&self, owner: OwnerId, identity: SimulationIdentity, code: &'static str) {
        self.update(owner, identity.into(), |run| {
            if run.phase != Phase::Committed {
                run.phase = Phase::Failed;
                run.error_code = Some(code);
                run.frames.clear();
            }
        });
    }
}
pub(super) struct Subscription {
    channel: Arc<Channel>,
    hub: Arc<Hub>,
    key: Key,
}
impl Drop for Subscription {
    fn drop(&mut self) {
        if let Ok(mut entries) = self.hub.entries.lock()
            && let Some(entry) = entries.get_mut(&self.key)
        {
            entry.subscribers -= 1;
            if entry.subscribers == 0 {
                entries.remove(&self.key);
            }
        }
    }
}
#[derive(Default)]
pub(super) struct Cursor {
    run: Option<Uuid>,
    next_index: usize,
    phase: Option<Phase>,
}
impl Cursor {
    pub fn reset(&mut self) {
        *self = Self::default();
    }
}
impl Subscription {
    pub fn batch(
        &self,
        observation: ActiveObservation,
        cursor: &mut Cursor,
        maximum: usize,
    ) -> Option<Batch> {
        let slot = self.channel.run.lock().ok()?;
        let run = slot.as_ref()?;
        let valid = run.identity.revision_id == observation.revision.as_uuid()
            && match run.phase {
                Phase::Running => observation
                    .in_flight
                    .is_some_and(|i| Identity::from(i) == run.identity),
                Phase::Committed => {
                    observation.latest_run_id == Some(run.identity.run_id)
                        && run.committed_generation == Some(observation.generation)
                }
                Phase::Failed => {
                    // Checkpoint verification can fail after the numerical
                    // result commits. Deliver its terminal request error for
                    // that exact result without accepting stale worker errors.
                    let retention_after_commit = run.error_code == Some("retention_pending")
                        && observation.latest_run_id == Some(run.identity.run_id)
                        && run.identity.source_generation.checked_add(1)
                            == Some(observation.generation);
                    (observation.generation == run.identity.source_generation
                        || retention_after_commit)
                        && observation
                            .in_flight
                            .is_none_or(|i| i.run_sequence <= run.identity.run_sequence)
                }
            };
        if !valid {
            return None;
        }
        if cursor.run != Some(run.identity.run_id) {
            cursor.run = Some(run.identity.run_id);
            cursor.next_index = 0;
            cursor.phase = None;
        }
        let frames = run
            .frames
            .iter()
            .filter(|s| s.index >= cursor.next_index)
            .take(maximum)
            .cloned()
            .collect::<Vec<_>>();
        if frames.is_empty() && cursor.phase == Some(run.phase) {
            return None;
        }
        let skipped = frames
            .first()
            .map_or(0, |s| s.index.saturating_sub(cursor.next_index));
        if let Some(last) = frames.last() {
            cursor.next_index = last.index + 1;
        }
        cursor.phase = Some(run.phase);
        Some(Batch {
            identity: run.identity,
            phase: run.phase,
            committed_generation: run.committed_generation,
            error_code: run.error_code,
            frames,
            skipped,
            caught_up: run
                .frames
                .back()
                .is_none_or(|s| s.index < cursor.next_index),
        })
    }
}
/// Covers unwind/early return without falsely broadcasting a successful run.
pub(crate) struct RunLease {
    hub: Arc<Hub>,
    owner: OwnerId,
    identity: SimulationIdentity,
    finished: bool,
}
impl RunLease {
    pub fn new(hub: Arc<Hub>, owner: OwnerId, identity: SimulationIdentity) -> Self {
        hub.begin(owner, identity);
        Self {
            hub,
            owner,
            identity,
            finished: false,
        }
    }
    pub fn committed(mut self, result: &SimulationResult) {
        self.hub.committed(self.owner, result);
        self.finished = true;
    }
    pub fn failed(mut self, code: &'static str) {
        self.hub.failed(self.owner, self.identity, code);
        self.finished = true;
    }
}
impl Drop for RunLease {
    fn drop(&mut self) {
        if !self.finished {
            self.hub.failed(self.owner, self.identity, "worker_aborted");
        }
    }
}

pub(super) fn seed_snapshot(result: &SimulationResult) -> (Identity, u64, usize, NetworkFrame) {
    (
        Identity::result(result),
        result.generation,
        result.frames.len() - 1,
        result.frames.last().expect("completed frames").clone(),
    )
}

#[cfg(test)]
#[allow(dead_code)]
#[path = "../../../hemo-lifecycle/tests/common/mod.rs"]
mod fixtures;
#[cfg(test)]
mod tests {
    use super::*;
    fn observation(t: &hemo_twin_state::DigitalTwin) -> ActiveObservation {
        ActiveObservation {
            revision: t.active_revision().id(),
            generation: t.generation(),
            expires_at: std::time::Duration::from_secs(900),
            in_flight: t.simulation_identity(),
            latest_run_id: t.latest_result().map(|r| r.run_id),
        }
    }
    fn emit(h: &Hub, owner: OwnerId, identity: SimulationIdentity, index: usize) {
        h.progress(
            owner,
            SimulationProgress {
                identity,
                frame_index: index,
                frame: &NetworkFrame {
                    time_seconds: index as f64,
                    branches: vec![],
                    circuit: None,
                },
            },
        );
    }
    #[test]
    fn bounded_history_reports_exact_gaps_and_releases_the_last_subscription() {
        let hub = Arc::new(Hub::new(3));
        let owner = OwnerId::default();
        let mut twin = fixtures::twin();
        let job = twin.prepare_simulation().unwrap();
        let identity = job.identity();
        let sub = hub.subscribe(twin.id().as_uuid(), owner).unwrap();
        let second = hub.subscribe(twin.id().as_uuid(), owner).unwrap();
        for i in 0..10 {
            emit(&hub, owner, identity, i);
        }
        let mut cursor = Cursor::default();
        let first = sub.batch(observation(&twin), &mut cursor, 2).unwrap();
        assert_eq!(first.skipped, 7);
        assert_eq!(
            first.frames.iter().map(|s| s.index).collect::<Vec<_>>(),
            vec![7, 8]
        );
        assert!(!first.caught_up);
        let last = sub.batch(observation(&twin), &mut cursor, 2).unwrap();
        assert_eq!(last.frames[0].index, 9);
        assert_eq!(last.skipped, 0);
        assert!(last.caught_up);
        assert!(sub.batch(observation(&twin), &mut cursor, 2).is_none());
        drop(sub);
        assert_eq!(hub.entries.lock().unwrap().len(), 1);
        drop(second);
        assert!(hub.entries.lock().unwrap().is_empty());
        emit(&hub, owner, identity, 11);
        assert!(hub.entries.lock().unwrap().is_empty());
    }
    #[test]
    fn a_late_cancelled_worker_cannot_replace_a_new_reservation_or_cross_owners() {
        let hub = Arc::new(Hub::new(4));
        let owner = OwnerId::default();
        let mut twin = fixtures::twin();
        let sub = hub.subscribe(twin.id().as_uuid(), owner).unwrap();
        let foreign = hub
            .subscribe(twin.id().as_uuid(), OwnerId::default())
            .unwrap();
        let old = twin.prepare_simulation().unwrap();
        twin.cancel_simulation();
        let current = twin.prepare_simulation().unwrap();
        emit(&hub, owner, current.identity(), 0);
        hub.begin(owner, old.identity());
        emit(&hub, owner, old.identity(), 10);
        hub.failed(owner, old.identity(), "late_error");
        let batch = sub
            .batch(observation(&twin), &mut Cursor::default(), 8)
            .unwrap();
        assert_eq!(batch.identity.run_id, current.identity().run_id);
        assert_eq!(batch.phase, Phase::Running);
        assert_eq!(batch.frames[0].index, 0);
        assert!(
            foreign
                .batch(observation(&twin), &mut Cursor::default(), 8)
                .is_none()
        );
    }
    #[test]
    fn failure_discards_provisional_frames_and_revision_mismatch_is_suppressed() {
        let hub = Arc::new(Hub::new(4));
        let owner = OwnerId::default();
        let mut twin = fixtures::twin();
        let sub = hub.subscribe(twin.id().as_uuid(), owner).unwrap();
        let job = twin.prepare_simulation().unwrap();
        let identity = job.identity();
        emit(&hub, owner, identity, 0);
        hub.failed(owner, identity, "numerical_failure");
        emit(&hub, owner, identity, 1);
        let batch = sub
            .batch(observation(&twin), &mut Cursor::default(), 8)
            .unwrap();
        assert_eq!(batch.phase, Phase::Failed);
        assert!(batch.frames.is_empty());
        assert_eq!(batch.error_code, Some("numerical_failure"));
        let mut state = observation(&twin);
        state.generation += 1;
        assert!(sub.batch(state, &mut Cursor::default(), 8).is_none());
    }
}
