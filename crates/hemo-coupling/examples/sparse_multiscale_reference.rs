//! Fixed synthetic compact 3D/0D/1D reference cases.
use hemo_coupling::sparse_pressure_reservoir::{
    Limits,
    circulation::{Binding, MultiscaleState},
};
use hemo_solver_3d::voxel::{CollisionMode, sparse::pressure::Acceptance};
use serde_json::json;
use std::{
    fs::{self, OpenOptions},
    io::{BufWriter, Write},
    path::Path,
};

#[allow(dead_code)]
#[path = "support/pressure_channel_circulation.rs"]
mod circulation_fixture;
#[path = "../../hemo-solver-3d/examples/support/sparse_pressure_channel.rs"]
mod compact_fixture;

fn save(path: &Path, values: &[f32]) -> std::io::Result<()> {
    let mut file = BufWriter::new(OpenOptions::new().write(true).create_new(true).open(path)?);
    for x in values {
        file.write_all(&x.to_le_bytes())?;
    }
    file.flush()
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 3 {
        return Err("usage: sparse_multiscale_reference N STEPS NEW_DIRECTORY".into());
    }
    let n: usize = args[0].to_str().ok_or("N")?.parse()?;
    let steps: usize = args[1].to_str().ok_or("steps")?.parse()?;
    if ![(12, 123), (24, 492), (24, 984), (24, 1968)].contains(&(n, steps)) {
        return Err("unsupported fixed case".into());
    }
    let out = Path::new(&args[2]);
    fs::create_dir(out)?;
    let (channel, circulation) =
        circulation_fixture::parts(n, steps, 140., 0.000125, false, 1060., None);
    let compact = compact_fixture::build(
        channel.config().clone(),
        channel.shifted_populations().to_vec(),
        0,
        CollisionMode::RestMassCorrection,
    )?;
    save(
        &out.join("initial.f32"),
        compact.sparse().shifted_populations(),
    )?;
    let initial_mass = compact.interior_mass_kg()?;
    let state = MultiscaleState::new(
        compact,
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
    let initial_circuit = state.circulation().volumes_m3().to_vec();
    let initial_vessel = state.circulation().network().vessel_volume().value;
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
    let trial = match state.trial_cpu(steps, limits, circulation_fixture::budget(), |_| false) {
        Ok(x) => x,
        Err(e) => {
            let f = OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(out.join("failure.json"))?;
            serde_json::to_writer_pretty(
                f,
                &json!({"status":"failed","cause":format!("{:?}",e.cause),"completed_steps":e.completed_steps}),
            )?;
            return Err("coupled trial failed".into());
        }
    };
    let records:Vec<_>=trial.steps().iter().map(|s|json!({"time_s":s.exchange.end_time_s,"pressure_pa":s.pressures_pa.iter().map(|p|p.gauge_pa).collect::<Vec<_>>(),"volume_m3":s.compartment_volumes_m3,
        "port_mass_kg":s.exchange.ports.iter().map(|p|p.outward_mass_kg).collect::<Vec<_>>(),"port_nominal_m3_s":s.exchange.ports.iter().map(|p|p.outward_nominal_m3_s).collect::<Vec<_>>(),
        "collision_mass_change_kg":s.exchange.collision_mass_change_kg,"pressure_residual_pa":s.pressure_residual_pa,"probe_transfer_max_difference_kg":s.probe_transfer_max_difference_kg,"global_mass_residual_kg":s.global_mass_residual_kg,
        "network_steps":s.network.steps,"network_attempts":s.network.attempts,"network_external_volume_in_m3":s.network.external_volume_in.value,"network_volume_balance_error_m3":s.network.volume_balance_error.value,
        "circulation_source_residual_m3":s.circulation_source_residual_m3,"initial_circulation_volume_m3":s.initial_circulation_volume_m3,"final_circulation_volume_m3":s.final_circulation_volume_m3,"final_vessel_volume_m3":s.final_vessel_volume_m3,"final_circuit_volume_m3":s.final_circuit_volume_m3,
        "initial_interior_mass_kg":s.initial_interior_mass_kg,"final_interior_mass_kg":s.final_interior_mass_kg,"interior_mass_residual_kg":s.interior_mass_residual_kg,"maximum_mach":s.maximum_mach,
        "ports":s.port_states.iter().map(|p|json!({"node":p.network_node,"compartment":p.compartment,"vessel_pressure_pa":p.vessel_pressure.value,"compartment_pressure_pa":p.compartment_pressure.value,"outward_flow_m3_s":p.outward_flow.value,"blocked":p.blocked})).collect::<Vec<_>>() })).collect();
    let final_state = trial.commit();
    save(
        &out.join("final.f32"),
        final_state.fluid().flow().sparse().shifted_populations(),
    )?;
    let final_cells: Vec<_> = final_state.circulation().network().segments()[0]
        .vessel()
        .cells()
        .map(|c| json!({"area_m2":c.area.value,"flow_m3_s":c.flow.value}))
        .collect();
    let result = json!({"schema":"sparse-multiscale-reference-case-v1","n":n,"steps":steps,"spacing_m":0.0036/n as f64,"timestep_s":0.12/steps as f64,"initial_circuit_volume_m3":initial_circuit,
        "initial_vessel_volume_m3":initial_vessel,"initial_interior_mass_kg":initial_mass,"relative_absolute_collision_source":final_state.fluid().relative_absolute_collision_source(),"final_cells":final_cells,"records":records,"clinical_validation":false});
    let file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out.join("report.json"))?;
    serde_json::to_writer_pretty(file, &result)?;
    println!("{n}/{steps} complete");
    Ok(())
}
