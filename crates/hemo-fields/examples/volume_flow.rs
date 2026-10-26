//! One-way circulation samples -> prescribed 3D inlet velocities. No 3D solve.
#[path = "../../hemo-coupling/tests/common/mod.rs"]
mod circulation_fixture;
#[path = "../tests/support/flow_profiles.rs"]
mod flow_profiles;
#[allow(dead_code)]
#[path = "../tests/support/mod.rs"]
mod support;

use hemo_core::{
    Time, VolumeRate,
    uom::si::{time::second, volume_rate::cubic_meter_per_second},
};
use hemo_fields::{
    flow_conditions::{FlowPrescription, PortFlowProfile},
    ports::{BoundaryPartition, BoundaryRole},
};
use serde_json::json;

fn trace(value: &FlowPrescription<'_>) -> serde_json::Value {
    json!({
        "requested_outward_flow_m3_s":value.requested_outward_flow().value,
        "achieved_outward_flow_m3_s":value.achieved_outward_flow().value,
        "maximum_speed_m_s":value.maximum_speed().value,
        "velocity_m_s":value.velocity().iter().map(|v|v.map(|q|q.value)).collect::<Vec<_>>(),
    })
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let output = std::env::args()
        .nth(1)
        .ok_or("usage: volume_flow NEW.json")?;
    let mesh = support::grid(4);
    let partition = BoundaryPartition::new(
        &mesh,
        flow_profiles::roles(&mesh),
        Default::default(),
        || false,
    )?;
    let nodes = flow_profiles::nodes(&partition, 90);
    let profile =
        PortFlowProfile::new(&partition, 90, nodes.clone(), Default::default(), || false)?;
    let mut requests = Vec::new();
    for q in [-2e-6, 0., 2e-6] {
        requests.push(trace(
            &profile.prescribe(VolumeRate::new::<cubic_meter_per_second>(q), || false)?,
        ));
    }
    let mut runs = Vec::new();
    for reversed in [false, true] {
        let mut model = circulation_fixture::passive([120., 60.], 0.0001, reversed);
        let mut samples = Vec::new();
        for index in 0..21 {
            let port = model
                .port_states()?
                .into_iter()
                .find(|p| p.network_node == 1)
                .ok_or("missing source port")?;
            let prescription = profile.prescribe(-port.outward_flow, || false)?;
            samples.push(json!({
                "time_s":model.time_seconds(),"source_network_node":port.network_node,
                "source_outward_flow_m3_s":port.outward_flow.value,
                "source_vessel_pressure_pa":port.vessel_pressure.value,
                "source_compartment_pressure_pa":port.compartment_pressure.value,
                "prescription":trace(&prescription),
            }));
            if index < 20 {
                model.advance(Time::new::<second>(0.01))?;
            }
        }
        runs.push(json!({"reversed_1d_segment":reversed,"samples":samples}));
    }
    let limits = profile.limits();
    let record = json!({
        "schema":"hemo-volume-flow-boundary-workflow-v1",
        "scope":"One-way interface from actual synthetic 0D/1D port observations to sparse 3D nodal velocity prescriptions. No 3D pressure or interior solution, no feedback or patient/anatomy matching.",
        "positions_m":mesh.vertices_m().iter().map(|p|[p.x,p.y,p.z]).collect::<Vec<_>>(),
        "cells":mesh.cells(),
        "boundary":mesh.boundary_faces().iter().zip(partition.roles()).map(|(f,r)|json!({
            "vertices":f.vertices(),"cell":f.cell(),"area_m2":f.area_m2(),"outward_normal":f.outward_normal(),
            "role":match r {BoundaryRole::Wall=>json!({"kind":"wall"}),BoundaryRole::Symmetry=>json!({"kind":"symmetry"}),BoundaryRole::Port(id)=>json!({"kind":"port","id":id})},
        })).collect::<Vec<_>>(),
        "port_id":profile.port_id(),"vertex_ids":profile.vertex_ids(),
        "input_shape":nodes.iter().map(|n|json!({"vertex":n.vertex,"shape":n.shape})).collect::<Vec<_>>(),
        "normalized_shape":profile.normalized_shape(),"normal_flux_area_m2":profile.normal_flux_area_m2(),
        "maximum_symmetry_normal_component":profile.maximum_symmetry_normal_component(),
        "limits":{"maximum_speed_m_s":limits.maximum_speed.value,"minimum_flux_efficiency":limits.minimum_flux_efficiency,
            "relative_flow_tolerance":limits.relative_flow_tolerance,"symmetry_normal_tolerance":limits.symmetry_normal_tolerance},
        "requests":requests,"circulation_runs":runs,
        "circulation_fixture":{"source":"crates/hemo-coupling/tests/common/mod.rs::passive","initial_pressures_mm_hg":[120.,60.],"maximum_step_s":0.0001,"sample_step_s":0.01},
        "full_coupling_complete":false,"scientific_acceptance":false,
    });
    let file = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(output)?;
    serde_json::to_writer_pretty(file, &record)?;
    println!("wrote three signed-flow requests and 42 circulation-driven prescriptions");
    Ok(())
}
