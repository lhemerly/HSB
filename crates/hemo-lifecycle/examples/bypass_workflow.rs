//! Synthetic bypass through revision, flow, checkpoint and final-case boundaries.
#[path = "../tests/common/mod.rs"]
mod common;
use common::*;
use hemo_core::{
    uom::si::{length::meter, pressure::pascal},
    wall::ElasticWall,
    *,
};
use hemo_dataset::*;
use hemo_geom::{Vector3, extraction::VoronoiCenterlines};
use hemo_intervene::{
    CpuDeformer,
    graft::{BypassPlan, LandingSite},
    revision::*,
};
use hemo_lifecycle::*;
use hemo_twin_state::twin::SimulationResult;
use serde_json::{Value, json};
use std::{path::PathBuf, sync::Arc, time::Instant};
fn run_json(r: &SimulationResult) -> Value {
    json!({"anatomy_revision":r.anatomy_revision.as_uuid().to_string(),"generation":r.generation,
        "frames":r.frames.iter().map(|f|json!({"time_seconds":f.time_seconds,"branches":f.branches.iter().map(|b|json!({
            "branch_id":b.branch_id,"inlet_pressure_pa":b.inlet_pressure.value,"outlet_pressure_pa":b.outlet_pressure.value,
            "inlet_flow_m3_s":b.inlet_flow.value,"outlet_flow_m3_s":b.outlet_flow.value,"volume_m3":b.lumen_volume.value
        })).collect::<Vec<_>>()})).collect::<Vec<_>>(),
        "accepted_steps":r.accepted_steps,"attempted_steps":r.attempted_steps,"external_volume_in_m3":r.external_volume_in_m3,
        "distal_volume_out_m3":r.distal_volume_out_m3,"volume_balance_error_m3":r.summed_volume_balance_error_m3})
}
fn anatomy(t: &hemo_twin_state::DigitalTwin) -> Value {
    let a = t.active_revision();
    json!({"id":a.id().as_uuid().to_string(),"root":a.root_id().as_uuid().to_string(),"parent":a.parent_id().map(|id|id.as_uuid().to_string()),
        "initial_stored_volume_m3":t.network().network().stored_volume().value,
        "graph":a.centerlines(),"history":a.history(),"surface":{"vertices_m":a.surface().mesh().vertices().iter().map(|p|[p.x,p.y,p.z]).collect::<Vec<_>>(),"triangles":a.surface().mesh().triangles(),"boundary_loops":a.surface().boundary_loops()},
        "terminals":t.configuration().boundaries.entries().keys().map(|p|json!({"branch_id":p.branch_id,"at_end":p.end==hemo_solver_1d::coupling::VesselEnd::End})).collect::<Vec<_>>(),
        "walls":a.centerlines().branches().iter().map(|b|json!({"branch_id":b.id,"midpoint_wall":a.section(b.id,0.5).unwrap().wall})).collect::<Vec<_>>()})
}
fn main() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let directory = PathBuf::from(
        std::env::args()
            .nth(1)
            .ok_or("usage: bypass_workflow NEW_DIRECTORY")?,
    );
    let expand_after_bypass = match std::env::args().nth(2).as_deref() {
        None => false,
        Some("--post-bypass") => true,
        _ => return Err("unknown workflow option".into()),
    };
    if directory.exists() {
        return Err("output directory must be new".into());
    }
    let dataset = Arc::new(FileDataset::open(directory.join("dataset"))?);
    let outbox = Arc::new(FileOutbox::open(directory.join("outbox"))?);
    let checkpoints = Arc::new(FileCheckpoints::open(directory.join("checkpoints"))?);
    let clock = Arc::new(ManualClock::default());
    clock.set_ms(0);
    let registry = SessionRegistry::new(
        dataset.clone(),
        outbox.clone(),
        checkpoints.clone(),
        clock,
        Default::default(),
    )?;
    let owner = OwnerId::default();
    let session = registry.insert(owner, twin(), context())?;
    let root = registry.read(session, owner, anatomy)?;
    let engine = InterventionEngine::new(&CpuDeformer, &VoronoiCenterlines, Default::default())?;
    let wall = |e| {
        ElasticWall::new(
            Pressure::new::<pascal>(e),
            Length::new::<meter>(0.0002),
            0.5,
        )
    };
    // A material-only stent annotation spans both future landing coordinates.
    registry.intervene(
        session,
        owner,
        &engine,
        &[Intervention::Stent {
            interval: BranchInterval::new(0, 0.1, 0.9)?,
            target_radius: Length::new::<meter>(0.0005),
            blend: Length::new::<meter>(0.0),
            effective_wall: wall(900_000.0)?,
        }],
    )?;
    let before = registry.read(session, owner, anatomy)?;
    let baseline = registry.commit_simulation(
        registry
            .prepare_simulation(session, owner)?
            .execute(request()),
    )?;
    let baseline_final_stored_volume = registry.read(session, owner, |t| {
        t.network().network().stored_volume().value
    })?;
    let action = registry.read(session, owner, |t| -> hemo_core::Result<Intervention> {
        let graph = t.active_revision().centerlines();
        let a = graph.sample(0, 0.25)?.position_m;
        let b = graph.sample(0, 0.75)?.position_m;
        Ok(Intervention::BypassGraft {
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
            effective_wall: wall(600_000.0)?,
        })
    })??;
    let old_job = registry.prepare_simulation(session, owner)?;
    let started = Instant::now();
    let mut revision =
        registry.intervene(session, owner, &engine, std::slice::from_ref(&action))?;
    let intervention_seconds = started.elapsed().as_secs_f64();
    let old_job_rejected = registry
        .commit_simulation(old_job.execute(request()))
        .is_err();
    if !old_job_rejected {
        return Err("old job unexpectedly committed".into());
    }
    let mut expansion_stages = Vec::new();
    if expand_after_bypass {
        let graft = registry.read(session, owner, |t| {
            t.active_revision()
                .history()
                .last()
                .unwrap()
                .bypass
                .as_ref()
                .unwrap()
                .graft_branch_id
        })?;
        for action in [
            Intervention::Stent {
                interval: BranchInterval::new(graft, 0.2, 0.8)?,
                target_radius: Length::new::<meter>(0.0008),
                blend: Length::new::<meter>(0.0),
                effective_wall: wall(900_000.0)?,
            },
            Intervention::Angioplasty {
                branch_id: 1,
                center_s: 0.5,
                balloon_length: Length::new::<meter>(0.006),
                nominal_radius: Length::new::<meter>(0.0016),
                blend: Length::new::<meter>(0.0),
                retained_fraction: 0.5,
            },
        ] {
            let before = registry.read(session, owner, anatomy)?;
            let started = Instant::now();
            revision =
                registry.intervene(session, owner, &engine, std::slice::from_ref(&action))?;
            expansion_stages.push(json!({"before":before,"action":action,"elapsed_seconds":started.elapsed().as_secs_f64(),"after":registry.read(session, owner, anatomy)?}));
        }
    }
    let after = registry.read(session, owner, anatomy)?;
    let result = registry.commit_simulation(
        registry
            .prepare_simulation(session, owner)?
            .execute(request()),
    )?;
    let revised_final_stored_volume = registry.read(session, owner, |t| {
        t.network().network().stored_volume().value
    })?;
    let status = registry.status(session, owner)?;
    let checkpoint = status.checkpoint.ok_or("missing checkpoint")?;
    if checkpoint.pending {
        return Err("pending checkpoint".into());
    }
    let saved = checkpoints.load(checkpoint.case_id)?;
    let saved_bytes = serde_json::to_vec(saved.case())?;
    let final_status = registry.close(session, owner, CloseReason::Explicit)?;
    let SessionState::Published {
        receipt,
        cleanup_pending: false,
        ..
    } = final_status.state
    else {
        return Err("final publication incomplete".into());
    };
    let bytes = dataset.get_json(receipt.case_id)?;
    if bytes != saved_bytes
        || !outbox.list(None, 10)?.is_empty()
        || !checkpoints.list(None, 10)?.is_empty()
    {
        return Err("retention mismatch".into());
    }
    let case: Value = serde_json::from_slice(&bytes)?;
    if String::from_utf8_lossy(&bytes).contains(&session.to_string())
        || String::from_utf8_lossy(&bytes).contains(&owner.as_uuid().to_string())
    {
        return Err("identity leak".into());
    }
    drop(registry);
    drop(dataset);
    drop(outbox);
    drop(checkpoints);
    let reopened = FileDataset::open(directory.join("dataset"))?;
    if reopened.get_json(receipt.case_id)? != bytes {
        return Err("reopened case mismatch".into());
    }
    println!(
        "{}",
        json!({"schema":"hemo-bypass-revision-workflow-v1","data_kind":"synthetic","external_publication":false,
        "root":root,"before":before,"after":after,"expansion_stages":expansion_stages,"action":action,"revision":revision.as_uuid().to_string(),
        "baseline":run_json(&baseline),"revised":run_json(&result),"intervention_seconds":intervention_seconds,
        "baseline_final_stored_volume_m3":baseline_final_stored_volume,"revised_final_stored_volume_m3":revised_final_stored_volume,
        "old_job_rejected":old_job_rejected,"checkpoint_sequence":saved.sequence(),"checkpoint_equals_final":true,"reopened_case_identical":true,
        "receipt":receipt,"case":case,"policy":policy::current_policy(),
        "limitations":["Synthetic prescribed-inflow 1D model; no patient calibration, trained 3D fields, hyperemia or clinical outcome.",
            "Bypass graph positions preserve the extracted host and prescribed spline; radii are measured against the final wall, not independent section areas.",
            "Guided post-bypass refresh keeps supplied junction positions and branch identities; it is not independent anatomical or clinical validation.",
            "Local individual-case storage only; no external dataset hosting or publication."]})
    );
    Ok(())
}
