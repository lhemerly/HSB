//! Synthetic resection through native revision, flow, selection and retention.
#[path = "../tests/common/mod.rs"]
mod common;
use common::*;
use hemo_core::{
    uom::si::{length::meter, pressure::pascal},
    wall::ElasticWall,
    *,
};
use hemo_dataset::*;
use hemo_geom::{Point3, Vector3, extraction::VoronoiCenterlines, surface_ops::ClipPlane};
use hemo_intervene::{
    CpuDeformer,
    graft::{BypassPlan, LandingSite},
    revision::*,
};
use hemo_lifecycle::*;
use hemo_twin_state::{DigitalTwin, assembly::TerminalCondition};
use serde_json::{Value, json};
use std::{path::PathBuf, sync::Arc, time::Instant};

fn anatomy(t: &DigitalTwin) -> Value {
    let a = t.active_revision();
    json!({"id":a.id().as_uuid(),"root":a.root_id().as_uuid(),"parent":a.parent_id().map(|id|id.as_uuid()),
        "initial_stored_volume_m3":t.network().network().stored_volume().value,
        "graph":a.centerlines(),"history":a.history(),
        "surface":{"vertices_m":a.surface().mesh().vertices().iter().map(|p|[p.x,p.y,p.z]).collect::<Vec<_>>(),"triangles":a.surface().mesh().triangles(),"boundary_loops":a.surface().boundary_loops()},
        "terminals":a.terminals().collect::<Vec<_>>(),
        "conditions":t.configuration().boundaries.entries().iter().map(|(p,c)|json!({"branch_id":p.branch_id,"at_end":p.end==hemo_solver_1d::coupling::VesselEnd::End,"closed":matches!(c,TerminalCondition::Closed),"condition":format!("{c:?}")})).collect::<Vec<_>>(),
        "lumen":a.lumen().map(|l|json!({"solid":l.solid().mesh(),"face_roles":l.face_roles()})),
        "walls":a.centerlines().branches().iter().map(|b|json!({"branch_id":b.id,"midpoint_wall":a.section(b.id,0.5).unwrap().wall})).collect::<Vec<_>>()})
}
fn main() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let directory = PathBuf::from(
        std::env::args()
            .nth(1)
            .ok_or("usage: resection_workflow NEW_DIRECTORY distal|middle|graft")?,
    );
    let mode = std::env::args().nth(2).ok_or("missing resection mode")?;
    let option = std::env::args().nth(3);
    if !matches!(
        option.as_deref(),
        None | Some("--expand") | Some("--bypass") | Some("--bypass-contact")
    ) {
        return Err("unknown workflow option".into());
    }
    let expand = option.as_deref() == Some("--expand");
    let contact = option.as_deref() == Some("--bypass-contact");
    let bypass = option.as_deref() == Some("--bypass") || contact;
    let z_plane = |z, sign| ClipPlane::new(Point3::new(0.0, 0.0, z), Vector3::z() * sign);
    let planes = match mode.as_str() {
        "distal" => vec![z_plane(0.02513, 1.0)?],
        "middle" => vec![z_plane(0.02513, 1.0)?, z_plane(0.01487, -1.0)?],
        "graft" => vec![ClipPlane::new(Point3::new(0.006, 0.0, 0.0), Vector3::x())?],
        _ => return Err("unknown resection mode".into()),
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
    let engine = InterventionEngine::new(&CpuDeformer, &VoronoiCenterlines, Default::default())?;
    let wall = |e| {
        ElasticWall::new(
            Pressure::new::<pascal>(e),
            Length::new::<meter>(0.0002),
            0.5,
        )
    };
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
    let graft = registry.read(session, owner, |t| -> hemo_core::Result<Intervention> {
        let a = t
            .active_revision()
            .centerlines()
            .sample(0, 0.25)?
            .position_m;
        let b = t
            .active_revision()
            .centerlines()
            .sample(0, 0.75)?
            .position_m;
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
    let host = registry.intervene(session, owner, &engine, &[graft])?;
    let before = registry.read(session, owner, anatomy)?;
    let old_job = registry.prepare_simulation(session, owner)?;
    let action = Intervention::Resection { planes };
    let started = Instant::now();
    let mut revision = registry.intervene(session, owner, &engine, &[action])?;
    let intervention_seconds = started.elapsed().as_secs_f64();
    let old_job_rejected = registry
        .commit_simulation(old_job.execute(request()))
        .is_err();
    if !old_job_rejected {
        return Err("stale job committed".into());
    }
    let after_resection = registry.read(session, owner, anatomy)?;
    let mut expansion_stages = Vec::new();
    if expand {
        let graft_id = registry.read(session, owner, |t| {
            t.active_revision().history()[1]
                .bypass
                .as_ref()
                .unwrap()
                .graft_branch_id
        })?;
        let host_id = registry.read(session, owner, |t| {
            t.active_revision()
                .centerlines()
                .branches()
                .iter()
                .find(|b| b.id != graft_id)
                .unwrap()
                .id
        })?;
        let length = registry.read(session, owner, |t| {
            t.active_revision().centerlines().branch_length_m(host_id)
        })??;
        let actions = [
            Intervention::Stent {
                interval: BranchInterval::new(graft_id, 0.1, 0.9)?,
                target_radius: Length::new::<meter>(0.0008),
                blend: Length::new::<meter>(0.0),
                effective_wall: wall(1_200_000.0)?,
            },
            Intervention::Angioplasty {
                branch_id: host_id,
                center_s: 0.5,
                balloon_length: Length::new::<meter>((length * 0.6).min(0.006)),
                nominal_radius: Length::new::<meter>(0.0018),
                blend: Length::new::<meter>(0.0),
                retained_fraction: 0.8,
            },
        ];
        for action in actions {
            let job = registry.prepare_simulation(session, owner)?;
            revision = registry.intervene(session, owner, &engine, &[action])?;
            if registry.commit_simulation(job.execute(request())).is_ok() {
                return Err("stale pre-expansion job committed".into());
            }
            expansion_stages.push(registry.read(session, owner, anatomy)?);
        }
    }
    let mut bypass_stages = Vec::new();
    if bypass {
        let action = registry.read(session, owner, |t| -> hemo_core::Result<Intervention> {
            let a = t.active_revision();
            let graph = a.centerlines();
            let old_graft = a.history()[1].bypass.as_ref().unwrap().graft_branch_id;
            let host_id = graph
                .branches()
                .iter()
                .filter(|b| b.id != old_graft)
                .max_by(|a, b| {
                    graph
                        .branch_length_m(a.id)
                        .unwrap()
                        .total_cmp(&graph.branch_length_m(b.id).unwrap())
                })
                .unwrap()
                .id;
            let join = mode == "middle";
            let contact = contact && join;
            let proximal = LandingSite {
                branch_id: host_id,
                normalized_s: if contact { 0.32 } else { 0.25 },
            };
            let distal = LandingSite {
                branch_id: if join { old_graft } else { host_id },
                normalized_s: if contact { 0.66 } else { 0.75 },
            };
            let a = graph
                .sample(proximal.branch_id, proximal.normalized_s)?
                .position_m;
            let b = graph
                .sample(distal.branch_id, distal.normalized_s)?
                .position_m;
            let controls = if join {
                [
                    a + Vector3::new(0.003, if contact { -0.003 } else { 0.0 }, 0.0),
                    b + Vector3::new(-0.003, if contact { -0.003 } else { 0.0 }, 0.0),
                ]
            } else {
                [
                    a + Vector3::new(-0.012, 0.0, 0.0),
                    b + Vector3::new(-0.012, 0.0, 0.0),
                ]
            };
            Ok(Intervention::BypassGraft {
                plan: BypassPlan {
                    proximal,
                    distal,
                    control_points_m: controls,
                    lumen_radius: Length::new::<meter>(0.00025),
                },
                effective_wall: wall(1_200_000.0)?,
            })
        })??;
        let job = registry.prepare_simulation(session, owner)?;
        revision = registry.intervene(session, owner, &engine, &[action])?;
        if registry.commit_simulation(job.execute(request())).is_ok() {
            return Err("stale pre-bypass job committed".into());
        }
        bypass_stages.push(registry.read(session, owner, anatomy)?);
    }
    let after = registry.read(session, owner, anatomy)?;
    let result = registry.commit_simulation(
        registry
            .prepare_simulation(session, owner)?
            .execute(request()),
    )?;
    let final_stored_volume = registry.read(session, owner, |t| {
        t.network().network().stored_volume().value
    })?;
    registry.select_revision(session, owner, host)?;
    let restored = registry.read(session, owner, anatomy)?;
    if before["conditions"] != restored["conditions"]
        || before["terminals"] != restored["terminals"]
    {
        return Err("terminal restoration mismatch".into());
    }
    registry.select_revision(session, owner, revision)?;
    let selected = registry.read(session, owner, anatomy)?;
    if after != selected {
        return Err("reselected revision mismatch".into());
    }
    // Only the current revision's completed run is eligible for publication.
    let published_run = registry.commit_simulation(
        registry
            .prepare_simulation(session, owner)?
            .execute(request()),
    )?;
    let checkpoint = registry
        .status(session, owner)?
        .checkpoint
        .ok_or("missing checkpoint")?;
    if checkpoint.pending {
        return Err("pending checkpoint".into());
    }
    let saved = checkpoints.load(checkpoint.case_id)?;
    let saved_bytes = serde_json::to_vec(saved.case())?;
    let status = registry.close(session, owner, CloseReason::Explicit)?;
    let SessionState::Published {
        receipt,
        cleanup_pending: false,
        ..
    } = status.state
    else {
        return Err("incomplete publication".into());
    };
    let bytes = dataset.get_json(receipt.case_id)?;
    if bytes != saved_bytes
        || !outbox.list(None, 10)?.is_empty()
        || !checkpoints.list(None, 10)?.is_empty()
    {
        return Err("retention mismatch".into());
    }
    let text = String::from_utf8_lossy(&bytes);
    for id in [
        session.to_string(),
        owner.as_uuid().to_string(),
        revision.as_uuid().to_string(),
        host.as_uuid().to_string(),
    ] {
        if text.contains(&id) {
            return Err("identity leak".into());
        }
    }
    let case: Value = serde_json::from_slice(&bytes)?;
    let reopened = FileDataset::open(directory.join("dataset"))?;
    if reopened.get_json(receipt.case_id)? != bytes {
        return Err("reopened case mismatch".into());
    }
    println!(
        "{}",
        json!({"schema":"hemo-resection-revision-workflow-v1","data_kind":"synthetic","mode":mode,"external_publication":false,
        "bypass_contact_fixture":contact,"before":before,"after":after,"after_resection":after_resection,"expansion_stages":expansion_stages,"bypass_stages":bypass_stages,"restored":restored,"selected":selected,
        "intervention_seconds":intervention_seconds,"old_job_rejected":old_job_rejected,
        "run":{"anatomy_revision":result.anatomy_revision.as_uuid(),"accepted_steps":result.accepted_steps,"attempted_steps":result.attempted_steps,
            "external_volume_in_m3":result.external_volume_in_m3,"distal_volume_out_m3":result.distal_volume_out_m3,
            "volume_balance_error_m3":result.summed_volume_balance_error_m3,"final_stored_volume_m3":final_stored_volume,
            "frames":result.frames.iter().map(|f|json!({"time_seconds":f.time_seconds,"branches":f.branches.iter().map(|b|json!({"branch_id":b.branch_id,"inlet_pressure_pa":b.inlet_pressure.value,"outlet_pressure_pa":b.outlet_pressure.value,"inlet_flow_m3_s":b.inlet_flow.value,"volume_m3":b.lumen_volume.value})).collect::<Vec<_>>()})).collect::<Vec<_>>()},
        "published_run":published_run.run_id,"checkpoint_sequence":saved.sequence(),"checkpoint_equals_final":true,"reopened_case_identical":true,
        "receipt":receipt,"case":case,"policy":policy::current_policy()})
    );
    Ok(())
}
