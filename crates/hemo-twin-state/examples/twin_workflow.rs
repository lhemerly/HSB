//! Synthetic root -> simulation -> stent -> fresh simulation, through public APIs.
#[path = "../../hemo-intervene/tests/common/mod.rs"]
mod common;
use hemo_core::uom::si::{length::meter, pressure::pascal, time::second};
use hemo_core::{
    Length, Pressure, Time,
    boundary::{Compliance, Resistance, WindkesselRcr},
    wall::ElasticWall,
    waveform::Waveform,
};
use hemo_dataset::policy::{self, POLICY_VERSION};
use hemo_geom::{
    Vector3,
    extraction::{CenterlineOptions, CenterlineRequest, VoronoiCenterlines},
};
use hemo_intervene::{CpuDeformer, revision::*};
use hemo_solver_1d::coupling::VesselEnd;
use hemo_twin_state::{DigitalTwin, SimulationRequest, assembly::*, twin::SimulationResult};
use serde_json::{Value, json};
use std::time::Instant;

fn summarize(result: &SimulationResult, elapsed: f64) -> Value {
    json!({
        "anatomy_revision":result.anatomy_revision.as_uuid().to_string(),
        "state_generation":result.generation,"run_id":result.run_id.to_string(),
        "frames":result.frames.iter().map(|f|json!({"time_seconds":f.time_seconds,"branches":f.branches.iter().map(|b|json!({
            "branch_id":b.branch_id,"inlet_pressure_pa":b.inlet_pressure.value,"outlet_pressure_pa":b.outlet_pressure.value,
            "inlet_flow_m3_s":b.inlet_flow.value,"outlet_flow_m3_s":b.outlet_flow.value,"lumen_volume_m3":b.lumen_volume.value
        })).collect::<Vec<_>>()})).collect::<Vec<_>>(),
        "accepted_steps":result.accepted_steps,"attempted_steps":result.attempted_steps,
        "external_volume_in_m3":result.external_volume_in_m3,"distal_volume_out_m3":result.distal_volume_out_m3,
        "volume_balance_error_m3":result.summed_volume_balance_error_m3,"execution_wall_seconds":elapsed
    })
}
fn run(twin: &mut DigitalTwin) -> Result<Value, Box<dyn std::error::Error>> {
    let job = twin.prepare_simulation()?;
    let start = Instant::now();
    let completion = job.execute(SimulationRequest {
        duration: Time::new::<second>(0.03),
        sample_interval: Time::new::<second>(0.001),
    });
    let result = twin.commit_simulation(completion)?;
    Ok(summarize(&result, start.elapsed().as_secs_f64()))
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let wall = |e| {
        ElasticWall::new(
            Pressure::new::<pascal>(e),
            Length::new::<meter>(0.0002),
            0.5,
        )
    };
    let (surface, _, _) = common::fixture(25, 16, 1, Vector3::zeros());
    let request = CenterlineRequest::from_inlet_boundary(&surface, 0)?;
    let extraction = CenterlineOptions {
        sample_spacing_m: 0.002,
        ..Default::default()
    };
    let root = AnatomyRevision::extract(surface, request, wall(300_000.0)?, extraction)?;
    let configuration = NetworkConfiguration {
        boundaries: BoundaryConditions::new(vec![
            (
                BranchPort {
                    branch_id: 0,
                    end: VesselEnd::Start,
                },
                TerminalCondition::Flow(Waveform::new(
                    vec![0.0, 0.01, 0.02, 0.03],
                    vec![0.0, 1e-7, 0.0, 0.0],
                    false,
                )?),
            ),
            (
                BranchPort {
                    branch_id: 0,
                    end: VesselEnd::End,
                },
                TerminalCondition::Rcr {
                    parameters: WindkesselRcr {
                        proximal: Resistance::from_si(1e9)?,
                        distal: Resistance::from_si(4e9)?,
                        compliance: Compliance::from_si(2e-10)?,
                        venous_pressure: Pressure::new::<pascal>(10_000.0),
                    },
                    initial_capacitor_pressure: Pressure::new::<pascal>(10_000.0),
                },
            ),
        ])?,
        assembly: AssemblyOptions::default(),
    };
    let mut twin = DigitalTwin::new(root, configuration, POLICY_VERSION, Default::default())?;
    let baseline = run(&mut twin)?;
    let stale = twin.prepare_simulation()?;
    let engine = InterventionEngine::new(
        &CpuDeformer,
        &VoronoiCenterlines,
        RevisionOptions {
            centerlines: extraction,
            ..Default::default()
        },
    )?;
    twin.apply_interventions(
        &engine,
        &[Intervention::Stent {
            interval: BranchInterval::new(0, 0.3, 0.7)?,
            target_radius: Length::new::<meter>(0.0018),
            blend: Length::new::<meter>(0.0),
            effective_wall: wall(1_200_000.0)?,
        }],
    )?;
    let old_worker_cancelled = stale.is_cancelled();
    let post_stent = run(&mut twin)?;
    println!(
        "{}",
        serde_json::to_string_pretty(&json!({
            "schema":"hemo-twin-workflow-v1","data_kind":"synthetic","clinical_prediction":false,"published_case":false,
            "policy":policy::current_policy(),"twin_id":twin.id().as_uuid().to_string(),
            "baseline":baseline,"post_stent":post_stent,"old_worker_cancelled":old_worker_cancelled,
            "retained_anatomy_revisions":twin.revision_ids().len(),"limitations":[
                "Circular midpoint sections and supplied effective material properties.",
                "Fresh resting initial state for each anatomy revision; no state transfer or cardiac limit cycle.",
                "No trained 3D inference, WSS, hyperemia or FFR results.",
                "Dataset finalization, TTL registry and public API are not exercised."
            ]
        }))?
    );
    Ok(())
}
