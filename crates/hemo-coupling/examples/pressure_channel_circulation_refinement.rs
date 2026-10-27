//! Reproducible synthetic three-domain staggered-coupling fixture.
#[allow(dead_code)]
#[path = "support/pressure_channel_circulation.rs"]
mod fixture;
use serde_json::json;
use std::{
    fs::{self, File},
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};
fn save(path: &Path, values: &[f32]) -> std::io::Result<()> {
    let mut f = BufWriter::new(File::options().write(true).create_new(true).open(path)?);
    for x in values {
        f.write_all(&x.to_le_bytes())?;
    }
    f.flush()
}
fn run(
    n: usize,
    steps: usize,
    step: f64,
    seed: &Path,
    out: &Path,
) -> Result<(), Box<dyn std::error::Error>> {
    let t = Instant::now();
    if !matches!((n, steps), (12, 123) | (24, 492) | (24, 984) | (24, 1968)) {
        return Err("unsupported grid or step count".into());
    }
    let count = n * n * n * 19 * 4;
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
        .map(|v| f32::from_le_bytes(*v))
        .collect();
    let state = fixture::build(n, steps, 140., step, false, 1060., Some(values.clone()));
    let initial_circuit_volume = state.circulation().volumes_m3().to_vec();
    let initial_vessel_volume = state.circulation().network().vessel_volume().value;
    let trial = state.trial_cpu(steps, fixture::limits(), fixture::budget(), |_| false)?;
    let records:Vec<_>=trial.steps.iter().map(|s| {
        let x=&s.channel;json!({"time_s":x.end_time_s,"pressure_pa":x.reservoir_pressure_pa,"volume_m3":x.reservoir_volume_m3,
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
            "compartment_pressure_pa":p.compartment_pressure.value,"outward_flow_m3_s":p.outward_flow.value,"blocked":p.blocked})).collect::<Vec<_>>()})
    }).collect();
    let committed = trial.commit();
    let ledger = committed.collision_source_ledger();
    let final_cells: Vec<_> = committed.circulation().network().segments()[0]
        .vessel()
        .cells()
        .map(|c| json!({"area_m2":c.area.value,"flow_m3_s":c.flow.value}))
        .collect();
    fs::create_dir(out)?;
    save(&out.join("initial.f32"), &values)?;
    save(
        &out.join("final.f32"),
        committed.channel().channel().shifted_populations(),
    )?;
    let report = json!({"schema":"pressure-channel-circulation-fixture-v1","n":n,"steps":steps,"spacing_m":0.0036/n as f64,"timestep_s":0.12/steps as f64,"density_kg_m3":1060.,
       "maximum_circuit_step_s":step,"initial_circuit_volume_m3":initial_circuit_volume,"initial_vessel_volume_m3":initial_vessel_volume,
       "initial_pressure_pa":state.channel().pressures_pa()?,"collision_source_reference_mass_kg":ledger.reference_channel_mass_kg,
       "collision_source_accumulated_kg":ledger.accumulated_absolute_collision_kg,"final_cells":final_cells,"records":records,"wall_s":t.elapsed().as_secs_f64(),"clinical_acceptance":false});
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
    if a.len() != 6 {
        return Err(
            "usage: pressure_channel_circulation_refinement N STEPS MAX_STEP_S SEED OUTPUT".into(),
        );
    }
    run(
        a[1].parse()?,
        a[2].parse()?,
        a[3].parse()?,
        Path::new(&a[4]),
        Path::new(&a[5]),
    )
}
