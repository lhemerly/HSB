//! Fixed synthetic compact channel / two-reservoir reference cases.
use hemo_core::{
    Pressure, Volume,
    boundary::Compliance,
    uom::si::{pressure::pascal, volume::cubic_meter},
};
use hemo_coupling::sparse_pressure_reservoir::{Limits, Reservoir, State};
use hemo_solver_0d::circuit::{Compartment, PressureLaw};
use hemo_solver_3d::{
    Config,
    pressure_channel::PressureChannelState,
    voxel::{CollisionMode, sparse::pressure::Acceptance},
};
use serde_json::json;
use std::{
    fs::{self, OpenOptions},
    io::{BufWriter, Write},
    path::Path,
};

#[path = "../../hemo-solver-3d/examples/support/sparse_pressure_channel.rs"]
mod fixture;
fn save(path: &Path, values: &[f32]) -> std::io::Result<()> {
    let mut file = BufWriter::new(OpenOptions::new().write(true).create_new(true).open(path)?);
    for value in values {
        file.write_all(&value.to_le_bytes())?;
    }
    file.flush()
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 3 {
        return Err("usage: sparse_reservoir_reference N STEPS NEW_DIRECTORY".into());
    }
    let n: usize = args[0].to_str().ok_or("N")?.parse()?;
    let steps: usize = args[1].to_str().ok_or("steps")?.parse()?;
    if ![(8, 91), (16, 363), (32, 1450), (16, 726), (16, 1452)].contains(&(n, steps)) {
        return Err("unsupported fixed case".into());
    }
    let out = Path::new(&args[2]);
    fs::create_dir(out)?;
    let h = 0.004 / n as f64;
    let dt = 0.2 / steps as f64;
    let config = Config {
        dimensions: [n, n, n],
        spacing_m: h,
        timestep_s: dt,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: true,
    };
    let pin = 50. * (n - 1) as f64 * h;
    let scale = config.density_kg_m3 * (h / dt).powi(2) / 3.;
    let densities: Vec<_> = (0..n * n * n)
        .map(|i| 1. + pin * (1. - 2. * (i % n) as f64 / (n - 1) as f64) / scale)
        .collect();
    let initial =
        PressureChannelState::initialize(config.clone(), &densities, &vec![[0.; 3]; n * n * n])?;
    let flow = fixture::build(
        config,
        initial.shifted_populations().to_vec(),
        0,
        CollisionMode::RestMassCorrection,
    )?;
    save(
        &out.join("initial.f32"),
        flow.sparse().shifted_populations(),
    )?;
    let compartment = Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(1e-4),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(5e-7)?,
            reference_pressure: Pressure::new::<pascal>(0.),
        },
    };
    let volumes = [1e-4 + 5e-7 * pin, 1e-4 - 5e-7 * pin];
    let reservoirs = vec![
        Reservoir {
            port_id: 1,
            compartment,
            volume: Volume::new::<cubic_meter>(volumes[0]),
        },
        Reservoir {
            port_id: 2,
            compartment,
            volume: Volume::new::<cubic_meter>(volumes[1]),
        },
    ];
    let initial = State::new(flow, reservoirs, 1e-5, || false)?;
    let initial_mass = initial.flow().interior_mass_kg()?;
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
    let trial = match initial.trial_cpu(steps, limits, |_| false) {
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
    let records:Vec<_>=trial.steps().iter().map(|s|json!({"time_s":s.exchange.end_time_s,"pressure_pa":s.reservoir_pressures_pa.iter().map(|p|p.gauge_pa).collect::<Vec<_>>(),"volume_m3":s.reservoir_volumes_m3,
        "port_mass_kg":s.exchange.ports.iter().map(|p|p.outward_mass_kg).collect::<Vec<_>>(),"port_nominal_m3_s":s.exchange.ports.iter().map(|p|p.outward_nominal_m3_s).collect::<Vec<_>>(),
        "collision_mass_change_kg":s.exchange.collision_mass_change_kg,"pressure_residual_pa":s.pressure_residual_pa,"probe_transfer_max_difference_kg":s.probe_transfer_max_difference_kg,"global_mass_residual_kg":s.global_mass_residual_kg})).collect();
    let final_state = trial.commit();
    save(
        &out.join("final.f32"),
        final_state.flow().sparse().shifted_populations(),
    )?;
    let result = json!({"schema":"sparse-reservoir-reference-case-v1","n":n,"steps":steps,"spacing_m":h,"timestep_s":dt,"initial_volume_m3":volumes,"initial_interior_mass_kg":initial_mass,
        "relative_absolute_collision_source":final_state.relative_absolute_collision_source(),"records":records,"clinical_validation":false});
    let f = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out.join("report.json"))?;
    serde_json::to_writer_pretty(f, &result)?;
    println!("{n}/{steps} complete");
    Ok(())
}
