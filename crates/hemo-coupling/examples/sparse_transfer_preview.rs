//! Fixed aligned-channel single- versus two-solve coupling fixture.
use hemo_coupling::sparse_pressure_reservoir::{
    Limits,
    circulation::{Binding, MultiscaleState},
};
use hemo_solver_3d::voxel::{CollisionMode, sparse::pressure::Acceptance};
use serde_json::json;
use std::{
    fs::{self, OpenOptions},
    io::Write,
    path::Path,
    time::Instant,
};
#[path = "../../hemo-solver-3d/examples/support/sparse_pressure_channel.rs"]
mod compact;
#[allow(dead_code)]
#[path = "support/pressure_channel_circulation.rs"]
mod fixture;
fn write(path: &Path, bytes: &[u8]) -> std::io::Result<()> {
    let mut f = OpenOptions::new().create_new(true).write(true).open(path)?;
    f.write_all(bytes)?;
    f.flush()
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 3 || !["preview", "two"].contains(&args[1].as_str()) {
        return Err("usage: sparse_transfer_preview preview|two NEW_DIR".into());
    }
    let out = Path::new(&args[2]);
    fs::create_dir(out)?;
    let (channel, circulation) = fixture::parts(12, 123, 140., 0.000125, false, 1060., None);
    let flow = compact::build(
        channel.config().clone(),
        channel.shifted_populations().to_vec(),
        0,
        CollisionMode::RestMassCorrection,
    )?;
    let topology = flow.domain().base();
    let mut initial = Vec::new();
    for x in flow.sparse().shifted_populations() {
        initial.extend_from_slice(&x.to_le_bytes());
    }
    write(&out.join("initial.f32"), &initial)?;
    let mut sources = Vec::new();
    for x in topology.pull_sources() {
        sources.extend_from_slice(&x.to_le_bytes());
    }
    write(&out.join("pull.u32"), &sources)?;
    let mut marker = vec![u32::MAX; topology.fluid_cells()];
    for n in flow.domain().nodes() {
        marker[n.compact_index] = n.port_id;
    }
    let mut nodes = Vec::new();
    for x in marker {
        nodes.extend_from_slice(&x.to_le_bytes());
    }
    write(&out.join("ports.u32"), &nodes)?;
    let pre = flow.preview_next_transfer(|| false)?;
    let preview=pre.ports.iter().map(|p|json!({"port_id":p.port_id,"mass_kg":p.outward_mass_kg,"nominal_m3_s":p.outward_nominal_m3_s})).collect::<Vec<_>>();
    let state = MultiscaleState::new(
        flow,
        circulation,
        vec![
            Binding {
                port_id: 1,
                compartment: 0,
            },
            Binding {
                port_id: 2,
                compartment: 1,
            },
        ],
        1e-5,
        || false,
    )?;
    let limits = Limits {
        pressure_tolerance_pa: 1e-5,
        probe_mass_tolerance_kg: 1e-13,
        global_relative_mass_tolerance: 1e-9,
        maximum_relative_collision_source: Some(1e-8),
        solver: Acceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_balance_residual: 1e-8,
        },
    };
    let start = Instant::now();
    let trial = if args[1] == "preview" {
        state.trial_cpu_preview(123, limits, fixture::budget(), |_| false)?
    } else {
        state.trial_cpu(123, limits, fixture::budget(), |_| false)?
    };
    let duration = start.elapsed().as_secs_f64();
    let history:Vec<_>=trial.steps().iter().map(|s|json!({"time":s.exchange.end_time_s,"ports":s.exchange.ports.iter().map(|p|json!([p.port_id,p.outward_mass_kg,p.outward_nominal_m3_s])).collect::<Vec<_>>(),"collision":s.exchange.collision_mass_change_kg,"pressures":s.pressures_pa.iter().map(|p|json!([p.port_id,p.gauge_pa])).collect::<Vec<_>>(),"volumes":s.compartment_volumes_m3,"network_steps":s.network.steps,"network_attempts":s.network.attempts,"pressure_residual":s.pressure_residual_pa,"global_mass_residual":s.global_mass_residual_kg,"probe_difference":s.probe_transfer_max_difference_kg,"work":s.pressure_transfer_work_j})).collect();
    let final_state = trial.commit();
    write(
        &out.join("final.bin"),
        &final_state.to_checkpoint_bytes(|| false)?,
    )?;
    let mut file = OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(out.join("history.json"))?;
    serde_json::to_writer(&mut file, &history)?;
    let info = json!({"schema":"sparse-transfer-preview-fixture-v1","mode":args[1],"cells":topology_count(&state),"density":1060.,"spacing":0.0036/12.,"timestep":0.12/123.,"preview_end_time":pre.end_time_s,"preview":preview,"solve_seconds":duration});
    let mut file = OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(out.join("report.json"))?;
    serde_json::to_writer_pretty(&mut file, &info)?;
    println!("{duration}");
    Ok(())
}
fn topology_count(state: &MultiscaleState) -> usize {
    state.fluid().flow().domain().base().fluid_cells()
}
