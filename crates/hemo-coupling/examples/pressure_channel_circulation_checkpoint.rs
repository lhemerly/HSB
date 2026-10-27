//! Separate-process synthetic checkpoint writer and reader.
#[allow(dead_code)]
#[path = "support/pressure_channel_circulation.rs"]
mod fixture;
use hemo_coupling::pressure_reservoir::circulation::MultiscaleState;
use serde_json::json;
use std::{
    fs::{self, File},
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};
fn save(path: &Path, bytes: &[u8]) -> std::io::Result<()> {
    let mut f = BufWriter::new(File::options().write(true).create_new(true).open(path)?);
    f.write_all(bytes)?;
    f.flush()
}
fn run(
    mode: &str,
    seed: &Path,
    checkpoint: &Path,
    out: &Path,
) -> Result<(), Box<dyn std::error::Error>> {
    let begin = Instant::now();
    let count = 12 * 12 * 12 * 19 * 4;
    let mut bytes = Vec::new();
    File::open(seed)?
        .take((count + 1) as u64)
        .read_to_end(&mut bytes)?;
    if bytes.len() != count {
        return Err("seed size".into());
    }
    let values: Vec<f32> = bytes
        .as_chunks::<4>()
        .0
        .iter()
        .map(|x| f32::from_le_bytes(*x))
        .collect();
    let template = fixture::build(12, 123, 140., 0.0005, false, 1060., Some(values));
    let state = match mode {
        "whole" | "first" => template.clone(),
        "resume" => {
            MultiscaleState::from_checkpoint_bytes(&fs::read(checkpoint)?, &template, 1e-5)?
        }
        _ => return Err("invalid mode".into()),
    };
    let steps = match mode {
        "whole" => 123,
        "first" => 61,
        "resume" => 62,
        _ => unreachable!(),
    };
    let trial = state.trial_cpu(steps, fixture::limits(), fixture::budget(), |_| false)?;
    let records:Vec<_>=trial.steps.iter().map(|s| {let x=&s.channel;json!({"time_s":x.end_time_s,"pressure_pa":x.reservoir_pressure_pa,"volume_m3":x.reservoir_volume_m3,
      "inlet_outward_mass_kg":x.exchange.inlet_outward_mass_kg,"outlet_outward_mass_kg":x.exchange.outlet_outward_mass_kg,
      "inlet_outward_nominal_m3_s":x.exchange.inlet_outward_nominal_m3_s,"outlet_outward_nominal_m3_s":x.exchange.outlet_outward_nominal_m3_s,
      "collision_mass_change_kg":x.exchange.collision_mass_change_kg,"channel_initial_mass_kg":x.channel_initial_mass_kg,"channel_final_mass_kg":x.channel_final_mass_kg,
      "channel_mass_residual_kg":x.channel_mass_residual_kg,"channel_maximum_mach":x.channel_maximum_mach,"pressure_roundtrip_max_pa":x.pressure_roundtrip_max_pa,
      "probe_transfer_max_difference_kg":x.probe_transfer_max_difference_kg,"global_mass_residual_kg":x.global_mass_residual_kg,"pressure_transfer_work_j":x.pressure_transfer_work_j,
      "network_steps":s.network.steps,"network_attempts":s.network.attempts,"network_external_volume_in_m3":s.network.external_volume_in.value,
      "network_volume_balance_error_m3":s.network.volume_balance_error.value,"circulation_source_residual_m3":s.circulation_source_residual_m3,
      "initial_circulation_volume_m3":s.initial_circulation_volume_m3,"final_circulation_volume_m3":s.final_circulation_volume_m3,
      "final_vessel_volume_m3":s.final_vessel_volume_m3,"final_circuit_volume_m3":s.final_circuit_volume_m3,
      "ports":s.port_states.iter().map(|p|json!({"node":p.network_node,"compartment":p.compartment,"vessel_pressure_pa":p.vessel_pressure.value,
        "compartment_pressure_pa":p.compartment_pressure.value,"outward_flow_m3_s":p.outward_flow.value,"blocked":p.blocked})).collect::<Vec<_>>()})}).collect();
    let state = trial.commit();
    let checkpoint = state.to_checkpoint_bytes()?;
    let mut populations =
        Vec::with_capacity(state.channel().channel().shifted_populations().len() * 4);
    for x in state.channel().channel().shifted_populations() {
        populations.extend_from_slice(&x.to_le_bytes());
    }
    let cells: Vec<_> = state.circulation().network().segments()[0]
        .vessel()
        .cells()
        .map(|c| json!({"area_m2":c.area.value,"flow_m3_s":c.flow.value}))
        .collect();
    let ledger = state.collision_source_ledger();
    let report = json!({"schema":"pressure-channel-circulation-checkpoint-fixture-v1","mode":mode,"records":records,
      "time_s":state.channel().time_s(),"network_time_s":state.circulation().time_seconds(),"volumes_m3":state.circulation().volumes_m3(),"vessel_volume_m3":state.circulation().network().vessel_volume().value,
      "final_cells":cells,"collision_source_reference_mass_kg":ledger.reference_channel_mass_kg,"collision_source_accumulated_kg":ledger.accumulated_absolute_collision_kg,"wall_s":begin.elapsed().as_secs_f64(),"clinical_acceptance":false});
    fs::create_dir(out)?;
    save(&out.join("state.bin"), &checkpoint)?;
    save(&out.join("channel.f32"), &populations)?;
    serde_json::to_writer_pretty(
        File::options()
            .write(true)
            .create_new(true)
            .open(out.join("report.json"))?,
        &report,
    )?;
    Ok(())
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().collect();
    if a.len() != 5 {
        return Err("usage: fixture whole|first|resume SEED CHECKPOINT OUTPUT".into());
    }
    run(&a[1], Path::new(&a[2]), Path::new(&a[3]), Path::new(&a[4]))
}
