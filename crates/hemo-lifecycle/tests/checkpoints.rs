mod common;
use common::*;
use hemo_dataset::*;
use hemo_geom::extraction::VoronoiCenterlines;
use hemo_intervene::{CpuDeformer, revision::*};
use hemo_lifecycle::*;
use std::result::Result;
use std::sync::{
    Arc, Mutex,
    atomic::{AtomicBool, Ordering},
};
use std::time::Duration;
use uuid::Uuid;

struct FaultCheckpoints {
    inner: FileCheckpoints,
    before: AtomicBool,
    after: AtomicBool,
    wrong: AtomicBool,
    cleanup: AtomicBool,
    calls: Mutex<Vec<Vec<u8>>>,
}
impl FaultCheckpoints {
    fn open(path: &std::path::Path) -> Self {
        Self {
            inner: FileCheckpoints::open(path).unwrap(),
            before: false.into(),
            after: false.into(),
            wrong: false.into(),
            cleanup: false.into(),
            calls: Mutex::new(Vec::new()),
        }
    }
}
fn failure() -> StoreError {
    std::io::Error::from(std::io::ErrorKind::Interrupted).into()
}
impl CheckpointStore for FaultCheckpoints {
    fn claim_registry(&self) -> Result<CheckpointLease, StoreError> {
        self.inner.claim_registry()
    }
    fn save(
        &self,
        c: &Checkpoint,
        p: Option<&CheckpointReceipt>,
    ) -> Result<CheckpointReceipt, StoreError> {
        self.calls
            .lock()
            .unwrap()
            .push(serde_json::to_vec(c).unwrap());
        if self.before.load(Ordering::SeqCst) {
            return Err(failure());
        }
        let mut receipt = self.inner.save(c, p)?;
        if self.after.swap(false, Ordering::SeqCst) {
            return Err(failure());
        }
        if self.wrong.swap(false, Ordering::SeqCst) {
            receipt.case.sha256 = "wrong".into();
        }
        Ok(receipt)
    }
    fn load(&self, id: Uuid) -> Result<Checkpoint, StoreError> {
        self.inner.load(id)
    }
    fn list(&self, a: Option<Uuid>, n: usize) -> Result<Vec<Uuid>, StoreError> {
        self.inner.list(a, n)
    }
    fn complete(&self, id: Uuid) -> Result<(), StoreError> {
        if self.cleanup.load(Ordering::SeqCst) {
            Err(failure())
        } else {
            self.inner.complete(id)
        }
    }
}
struct Harness {
    _dir: tempfile::TempDir,
    registry: SessionRegistry,
    checkpoints: Arc<FaultCheckpoints>,
    dataset: Arc<FileDataset>,
    outbox: Arc<FileOutbox>,
    clock: Arc<ManualClock>,
    owner: OwnerId,
}
impl Harness {
    fn new() -> Self {
        let dir = tempfile::tempdir().unwrap();
        let checkpoints = Arc::new(FaultCheckpoints::open(&dir.path().join("checkpoints")));
        let dataset = Arc::new(FileDataset::open(dir.path().join("dataset")).unwrap());
        let outbox = Arc::new(FileOutbox::open(dir.path().join("outbox")).unwrap());
        let clock = Arc::new(ManualClock::default());
        let registry = SessionRegistry::new(
            dataset.clone(),
            outbox.clone(),
            checkpoints.clone(),
            clock.clone(),
            SessionOptions {
                idle_ttl: Duration::from_secs(1),
                ..Default::default()
            },
        )
        .unwrap();
        Self {
            _dir: dir,
            registry,
            checkpoints,
            dataset,
            outbox,
            clock,
            owner: OwnerId::default(),
        }
    }
    fn insert(&self) -> Uuid {
        self.registry.insert(self.owner, twin(), context()).unwrap()
    }
    fn status(&self, id: Uuid) -> CheckpointStatus {
        self.registry
            .status(id, self.owner)
            .unwrap()
            .checkpoint
            .unwrap()
    }
    fn occlude(&self, id: Uuid) -> hemo_lifecycle::Result<RevisionId> {
        let engine =
            InterventionEngine::new(&CpuDeformer, &VoronoiCenterlines, Default::default()).unwrap();
        self.registry.intervene(
            id,
            self.owner,
            &engine,
            &[Intervention::Occlude {
                branch_id: 0,
                restriction: FlowRestriction::ResistanceMultiplier(2.0),
            }],
        )
    }
}

#[test]
fn acknowledged_mutations_checkpoint_only_current_revision_and_matching_completed_run() {
    let h = Harness::new();
    let id = h.insert();
    let first = h.status(id);
    assert!(!first.pending);
    assert_eq!(first.last_durable.as_ref().unwrap().sequence, 0);
    assert_ne!(first.case_id, id);
    assert_ne!(first.case_id, h.owner.as_uuid());
    assert!(h.dataset.list(None, 100).unwrap().is_empty());
    h.registry.read(id, h.owner, |_| ()).unwrap();
    assert_eq!(h.checkpoints.calls.lock().unwrap().len(), 1);
    let mut invalid = request();
    invalid.duration = hemo_core::Time::new::<hemo_core::uom::si::time::second>(-1.0);
    let failed = h
        .registry
        .prepare_simulation(id, h.owner)
        .unwrap()
        .execute(invalid);
    assert!(h.registry.commit_simulation(failed).is_err());
    assert_eq!(h.checkpoints.calls.lock().unwrap().len(), 1);
    let job = h.registry.prepare_simulation(id, h.owner).unwrap();
    let completed = job.execute(request());
    h.registry.commit_simulation(completed).unwrap();
    let run = h.status(id);
    assert_eq!(run.last_durable.as_ref().unwrap().sequence, 1);
    assert_eq!(
        h.checkpoints
            .load(run.case_id)
            .unwrap()
            .case()
            .simulations()
            .len(),
        1
    );
    h.occlude(id).unwrap();
    let revised = h.status(id);
    assert_eq!(revised.case_id, first.case_id);
    assert_eq!(revised.last_durable.as_ref().unwrap().sequence, 2);
    let snapshot = h.checkpoints.load(first.case_id).unwrap();
    assert!(snapshot.case().simulations().is_empty());
    let text = String::from_utf8(serde_json::to_vec(&snapshot).unwrap()).unwrap();
    for excluded in [
        id.to_string(),
        h.owner.as_uuid().to_string(),
        "position_m".into(),
        "vertices".into(),
    ] {
        assert!(!text.contains(&excluded));
    }
    let closed = h
        .registry
        .close(id, h.owner, CloseReason::Explicit)
        .unwrap();
    let SessionState::Published {
        receipt,
        cleanup_pending: false,
        ..
    } = closed.state
    else {
        panic!("{closed:?}")
    };
    assert_eq!(receipt, revised.last_durable.unwrap().case);
    assert!(h.checkpoints.list(None, 100).unwrap().is_empty());
}

#[test]
fn failed_checkpoint_reports_live_effect_and_retries_exact_bytes_without_reapplying() {
    for mode in 0..3 {
        let h = Harness::new();
        let id = h.insert();
        let first = h.status(id);
        match mode {
            0 => h.checkpoints.before.store(true, Ordering::SeqCst),
            1 => h.checkpoints.after.store(true, Ordering::SeqCst),
            _ => h.checkpoints.wrong.store(true, Ordering::SeqCst),
        };
        assert!(matches!(h.occlude(id), Err(SessionError::RetentionPending)));
        let pending = h.status(id);
        assert!(pending.pending);
        assert_eq!(pending.last_durable, first.last_durable);
        assert_eq!(
            h.registry
                .read(id, h.owner, |t| t.active_revision().history().len())
                .unwrap(),
            1
        );
        h.checkpoints.before.store(true, Ordering::SeqCst);
        assert!(matches!(h.occlude(id), Err(SessionError::RetentionPending)));
        assert_eq!(
            h.registry
                .read(id, h.owner, |t| t.active_revision().history().len())
                .unwrap(),
            1
        );
        let expires = h.registry.status(id, h.owner).unwrap().expires_at;
        h.clock.set_ms(100);
        h.checkpoints.before.store(false, Ordering::SeqCst);
        let retried = h.registry.retry_checkpoint(id, h.owner).unwrap();
        assert_eq!(retried.expires_at, expires);
        let ready = retried.checkpoint.unwrap();
        assert!(!ready.pending);
        assert_eq!(ready.last_durable.unwrap().sequence, 1);
        let calls = h.checkpoints.calls.lock().unwrap();
        assert!(calls[1..].windows(2).all(|p| p[0] == p[1]));
    }
}

#[test]
fn failed_create_retains_reserved_state_and_reaper_repairs_without_claiming_success() {
    let h = Harness::new();
    h.checkpoints.before.store(true, Ordering::SeqCst);
    let twin = twin();
    let id = twin.id().as_uuid();
    assert!(matches!(
        h.registry.insert(h.owner, twin, context()),
        Err(SessionError::RetentionPending)
    ));
    let pending = h.status(id);
    assert!(pending.pending);
    assert!(pending.last_durable.is_none());
    assert!(h.checkpoints.list(None, 100).unwrap().is_empty());
    h.checkpoints.before.store(false, Ordering::SeqCst);
    let statuses = h.registry.sweep().unwrap();
    assert_eq!(statuses.len(), 1);
    assert!(!h.status(id).pending);
    assert_eq!(h.status(id).last_durable.unwrap().sequence, 0);
    let calls = h.checkpoints.calls.lock().unwrap();
    assert_eq!(calls[0], calls[1]);
}

#[test]
fn restart_recovers_latest_active_snapshot_and_admission_waits_for_recovery() {
    let h = Harness::new();
    let id = h.insert();
    h.occlude(id).unwrap();
    let completed = h
        .registry
        .prepare_simulation(id, h.owner)
        .unwrap()
        .execute(request());
    h.registry.commit_simulation(completed).unwrap();
    let checkpoint = h.status(id).last_durable.unwrap();
    assert!(matches!(
        SessionRegistry::new(
            h.dataset.clone(),
            h.outbox.clone(),
            h.checkpoints.clone(),
            h.clock.clone(),
            Default::default()
        ),
        Err(SessionError::Storage(StoreError::Busy))
    ));
    assert!(h.dataset.list(None, 100).unwrap().is_empty());
    assert!(matches!(
        h.registry.recover_pending(None, 100),
        Err(StoreError::Conflict)
    ));
    let Harness {
        _dir,
        registry,
        checkpoints,
        dataset,
        outbox,
        clock,
        owner,
    } = h;
    drop(registry);
    let restarted = SessionRegistry::new(
        dataset.clone(),
        outbox.clone(),
        checkpoints.clone(),
        clock,
        SessionOptions::default(),
    )
    .unwrap();
    assert!(matches!(
        restarted.insert(owner, twin(), context()),
        Err(SessionError::RecoveryRequired)
    ));
    let outcomes = restarted.recover_pending(None, 100).unwrap();
    assert_eq!(outcomes.len(), 1);
    assert_eq!(outcomes[0].receipt.as_ref().unwrap(), &checkpoint.case);
    assert!(!outcomes[0].cleanup_pending);
    assert!(restarted.recover_pending(None, 100).unwrap().is_empty());
    assert!(matches!(
        restarted.status(id, owner),
        Err(SessionError::NotFound)
    ));
    assert!(checkpoints.list(None, 100).unwrap().is_empty());
    assert!(outbox.list(None, 100).unwrap().is_empty());
    assert_eq!(
        dataset.list(None, 100).unwrap(),
        vec![checkpoint.case.case_id]
    );
    restarted.insert(owner, twin(), context()).unwrap();
}

#[test]
fn final_outbox_takes_precedence_and_survives_checkpoint_cleanup_failure() {
    let h = Harness::new();
    let id = h.insert();
    let initial = h.status(id).last_durable.unwrap();
    h.checkpoints.before.store(true, Ordering::SeqCst);
    assert!(matches!(h.occlude(id), Err(SessionError::RetentionPending)));
    h.checkpoints.cleanup.store(true, Ordering::SeqCst);
    let closed = h
        .registry
        .close(id, h.owner, CloseReason::Explicit)
        .unwrap();
    let SessionState::Published {
        receipt,
        cleanup_pending: true,
        ..
    } = closed.state
    else {
        panic!("{closed:?}")
    };
    assert_ne!(receipt.sha256, initial.case.sha256);
    assert_eq!(
        h.checkpoints
            .load(initial.case.case_id)
            .unwrap()
            .receipt()
            .unwrap(),
        initial
    );
    assert_eq!(h.outbox.list(None, 100).unwrap(), vec![receipt.case_id]);
    let Harness {
        _dir,
        registry,
        checkpoints,
        dataset,
        outbox,
        clock,
        ..
    } = h;
    drop(registry);
    checkpoints.cleanup.store(false, Ordering::SeqCst);
    let restarted = SessionRegistry::new(
        dataset.clone(),
        outbox.clone(),
        checkpoints.clone(),
        clock,
        SessionOptions::default(),
    )
    .unwrap();
    let outcomes = restarted.recover_pending(None, 100).unwrap();
    assert_eq!(outcomes[0].receipt.as_ref().unwrap(), &receipt);
    assert!(!outcomes[0].cleanup_pending);
    assert!(checkpoints.list(None, 100).unwrap().is_empty());
    assert!(outbox.list(None, 100).unwrap().is_empty());
    assert_eq!(dataset.list(None, 100).unwrap(), vec![receipt.case_id]);
}

#[test]
fn recovery_pages_merge_checkpoint_and_final_outbox_without_duplicates() {
    let h = Harness::new();
    let mut case_ids = Vec::new();
    for i in 0..4 {
        let id = h.insert();
        let c = h.status(id).case_id;
        case_ids.push(c);
        if i % 2 == 0 {
            h.checkpoints.cleanup.store(true, Ordering::SeqCst);
            h.registry
                .close(id, h.owner, CloseReason::Explicit)
                .unwrap();
        }
    }
    case_ids.sort();
    let Harness {
        _dir,
        registry,
        checkpoints,
        dataset,
        outbox,
        clock,
        owner,
    } = h;
    drop(registry);
    checkpoints.cleanup.store(false, Ordering::SeqCst);
    let restarted = SessionRegistry::new(
        dataset.clone(),
        outbox.clone(),
        checkpoints.clone(),
        clock,
        SessionOptions::default(),
    )
    .unwrap();
    let mut after = None;
    let mut recovered = Vec::new();
    for expected in &case_ids {
        assert!(matches!(
            restarted.insert(owner, twin(), context()),
            Err(SessionError::RecoveryRequired)
        ));
        let page = restarted.recover_pending(after, 1).unwrap();
        assert_eq!(page.len(), 1);
        assert!(page[0].error.is_none() && !page[0].cleanup_pending);
        assert_eq!(&page[0].case_id, expected);
        after = Some(page[0].case_id);
        recovered.push(page[0].case_id);
    }
    assert_eq!(recovered, case_ids);
    assert_eq!(dataset.list(None, 100).unwrap(), case_ids);
    assert!(checkpoints.list(None, 100).unwrap().is_empty());
    assert!(outbox.list(None, 100).unwrap().is_empty());
    restarted.insert(owner, twin(), context()).unwrap();
}

fn graft_action(twin: &hemo_twin_state::DigitalTwin) -> Intervention {
    use hemo_core::{
        Length, Pressure,
        uom::si::{length::meter, pressure::pascal},
        wall::ElasticWall,
    };
    use hemo_geom::Vector3;
    use hemo_intervene::graft::{BypassPlan, LandingSite};
    let graph = twin.active_revision().centerlines();
    let a = graph.sample(0, 0.25).unwrap().position_m;
    let b = graph.sample(0, 0.75).unwrap().position_m;
    Intervention::BypassGraft {
        plan: BypassPlan {
            proximal: LandingSite {
                branch_id: 0,
                normalized_s: 0.25,
            },
            distal: LandingSite {
                branch_id: 0,
                normalized_s: 0.75,
            },
            control_points_m: [
                a + Vector3::new(0.012, 0.0, 0.0),
                b + Vector3::new(0.012, 0.0, 0.0),
            ],
            lumen_radius: Length::new::<meter>(0.0005),
        },
        effective_wall: ElasticWall::new(
            Pressure::new::<pascal>(600_000.0),
            Length::new::<meter>(0.0002),
            0.5,
        )
        .unwrap(),
    }
}
#[test]
fn bypass_checkpoints_and_publication_keep_current_loop_and_split_annotations() {
    let h = Harness::new();
    let id = h.insert();
    h.occlude(id).unwrap();
    let action = h.registry.read(id, h.owner, graft_action).unwrap();
    let e = InterventionEngine::new(&CpuDeformer, &VoronoiCenterlines, Default::default()).unwrap();
    h.registry.intervene(id, h.owner, &e, &[action]).unwrap();
    let status = h.status(id);
    assert!(!status.pending);
    let checkpoint = h.checkpoints.load(status.case_id).unwrap();
    let json = serde_json::to_value(checkpoint.case()).unwrap();
    assert_eq!(json["vessels"].as_array().unwrap().len(), 4);
    assert_eq!(json["interventions"].as_array().unwrap().len(), 4);
    assert_eq!(
        json["interventions"]
            .as_array()
            .unwrap()
            .iter()
            .filter(|i| i["kind"] == "bypass_graft")
            .count(),
        1
    );
    let old = h.registry.prepare_simulation(id, h.owner).unwrap();
    h.registry
        .commit_simulation(old.execute(request()))
        .unwrap();
    let status = h
        .registry
        .close(id, h.owner, CloseReason::Explicit)
        .unwrap();
    let SessionState::Published { receipt, .. } = status.state else {
        panic!("not published")
    };
    let case: serde_json::Value =
        serde_json::from_slice(&h.dataset.get_json(receipt.case_id).unwrap()).unwrap();
    assert_eq!(
        case["simulations"][0]["branch_results"]
            .as_array()
            .unwrap()
            .len(),
        4
    );
    let vessels = case["vessels"].as_array().unwrap();
    let junctions = vessels
        .iter()
        .flat_map(|b| {
            [
                b["start_junction"].as_u64().unwrap(),
                b["end_junction"].as_u64().unwrap(),
            ]
        })
        .collect::<std::collections::BTreeSet<_>>();
    assert_eq!(vessels.len() + 1 - junctions.len(), 1);
    let serialized = case.to_string();
    assert!(!serialized.contains("control_points"));
    assert!(!serialized.contains("position_m"));
    assert!(!serialized.contains(&id.to_string()));
    assert!(h.checkpoints.list(None, 10).unwrap().is_empty());
}
#[test]
fn split_history_retention_limit_is_checked_before_bypass_state_commit() {
    let h = Harness::new();
    let id = h.insert();
    let e = InterventionEngine::new(&CpuDeformer, &VoronoiCenterlines, Default::default()).unwrap();
    let action = Intervention::Occlude {
        branch_id: 0,
        restriction: FlowRestriction::ResistanceMultiplier(1.0),
    };
    for count in [64, 22] {
        h.registry
            .intervene(id, h.owner, &e, &vec![action.clone(); count])
            .unwrap();
    }
    let before = h.status(id);
    let revision = h
        .registry
        .read(id, h.owner, |t| t.active_revision().id())
        .unwrap();
    let graft = h.registry.read(id, h.owner, graft_action).unwrap();
    assert!(h.registry.intervene(id, h.owner, &e, &[graft]).is_err());
    let after = h.status(id);
    assert!(!after.pending);
    assert_eq!(before.last_durable, after.last_durable);
    h.registry
        .read(id, h.owner, |t| {
            assert_eq!(t.active_revision().id(), revision);
            assert_eq!(t.active_revision().history().len(), 86);
            assert_eq!(t.active_revision().centerlines().branches().len(), 1);
        })
        .unwrap();
}

fn resection_action() -> Intervention {
    Intervention::Resection {
        planes: vec![
            hemo_geom::surface_ops::ClipPlane::new(
                hemo_geom::Point3::new(0.0, 0.0, 0.02513),
                hemo_geom::Vector3::z(),
            )
            .unwrap(),
        ],
    }
}
#[test]
fn resection_checkpoints_and_publication_keep_individual_case_annotations_without_cut_geometry() {
    let h = Harness::new();
    let id = h.insert();
    h.occlude(id).unwrap();
    let root = h
        .registry
        .read(id, h.owner, |t| t.active_revision().root_id())
        .unwrap();
    let e = InterventionEngine::new(&CpuDeformer, &VoronoiCenterlines, Default::default()).unwrap();
    let revision = h
        .registry
        .intervene(id, h.owner, &e, &[resection_action()])
        .unwrap();
    let status = h.status(id);
    assert!(!status.pending);
    let checkpoint = h.checkpoints.load(status.case_id).unwrap();
    let json = serde_json::to_value(checkpoint.case()).unwrap();
    assert_eq!(json["vessels"].as_array().unwrap().len(), 1);
    let annotations = json["interventions"].as_array().unwrap();
    assert_eq!(annotations.len(), 2);
    assert_eq!(
        annotations
            .iter()
            .filter(|i| i["kind"] == "resection")
            .count(),
        1
    );
    assert!(json["simulations"].as_array().unwrap().is_empty());
    let job = h.registry.prepare_simulation(id, h.owner).unwrap();
    h.registry
        .commit_simulation(job.execute(request()))
        .unwrap();
    let status = h
        .registry
        .close(id, h.owner, CloseReason::Explicit)
        .unwrap();
    let SessionState::Published { receipt, .. } = status.state else {
        panic!("not published")
    };
    let case: serde_json::Value =
        serde_json::from_slice(&h.dataset.get_json(receipt.case_id).unwrap()).unwrap();
    assert_eq!(
        case["simulations"][0]["branch_results"]
            .as_array()
            .unwrap()
            .len(),
        1
    );
    let serialized = case.to_string();
    for excluded in [
        "planes",
        "point_m",
        "normal",
        "terminal_id",
        "boundary_patches",
        "positions",
        "vertices",
        "triangles",
    ] {
        assert!(!serialized.contains(excluded), "{excluded}");
    }
    for identifier in [
        id.to_string(),
        root.as_uuid().to_string(),
        revision.as_uuid().to_string(),
    ] {
        assert!(!serialized.contains(&identifier));
    }
    assert!(h.checkpoints.list(None, 10).unwrap().is_empty());
}
#[test]
fn resection_retention_limit_rejects_before_revision_or_checkpoint_commit() {
    let h = Harness::new();
    let id = h.insert();
    let e = InterventionEngine::new(&CpuDeformer, &VoronoiCenterlines, Default::default()).unwrap();
    let action = Intervention::Occlude {
        branch_id: 0,
        restriction: FlowRestriction::ResistanceMultiplier(1.0),
    };
    for _ in 0..4 {
        h.registry
            .intervene(id, h.owner, &e, &vec![action.clone(); 64])
            .unwrap();
    }
    let before = h.status(id);
    let revision = h
        .registry
        .read(id, h.owner, |t| t.active_revision().id())
        .unwrap();
    let pending = h.registry.prepare_simulation(id, h.owner).unwrap();
    assert!(
        h.registry
            .intervene(id, h.owner, &e, &[resection_action()])
            .is_err()
    );
    let after = h.status(id);
    assert_eq!(before.last_durable, after.last_durable);
    assert!(!after.pending);
    h.registry
        .read(id, h.owner, |t| {
            assert_eq!(t.active_revision().id(), revision);
            assert!(t.active_revision().lumen().is_none());
            assert!(t.simulation_in_progress());
        })
        .unwrap();
    h.registry
        .commit_simulation(pending.execute(request()))
        .unwrap();
}
