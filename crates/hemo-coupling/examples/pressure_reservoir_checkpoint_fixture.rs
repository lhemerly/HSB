//! Separate-process checkpoint fixture for the fixed synthetic holdout.
use hemo_core::{
    Pressure, Volume,
    boundary::Compliance,
    uom::si::{pressure::pascal, volume::cubic_meter},
};
use hemo_coupling::pressure_reservoir::{
    CoupledState, CouplingLimits, checkpoint::MAX_CHECKPOINT_BYTES,
};
use hemo_solver_0d::circuit::{Compartment, PressureLaw};
use hemo_solver_3d::{
    Config,
    pressure_channel::{ChannelAcceptance, CollisionMode, PressureChannelState},
};
use serde_json::json;
use std::{
    fs::{self, File},
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};
const N: usize = 24;
const STEPS: usize = 492;
fn reservoir(c: f64) -> Compartment {
    Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(1e-4),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(c).unwrap(),
            reference_pressure: Pressure::new::<pascal>(0.),
        },
    }
}
fn initial() -> Result<CoupledState, Box<dyn std::error::Error>> {
    let h = 0.0036 / N as f64;
    let dt = 0.12 / STEPS as f64;
    let cfg = Config {
        dimensions: [N, N, N],
        spacing_m: h,
        timestep_s: dt,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: true,
    };
    let length = (N - 1) as f64 * h;
    let left = 0.3 - 70. * length;
    let right = 0.3 + 70. * length;
    let scale = cfg.density_kg_m3 * (h / dt).powi(2) / 3.;
    let densities: Vec<_> = (0..N * N * N)
        .map(|i| 1. + (left + 140. * (i % N) as f64 * h) / scale)
        .collect();
    let channel = PressureChannelState::initialize(cfg, &densities, &vec![[0.; 3]; N * N * N])?
        .with_collision_mode(CollisionMode::RestMassCorrection);
    let volumes = [
        Volume::new::<cubic_meter>(1e-4 + 3.5e-7 * left),
        Volume::new::<cubic_meter>(1e-4 + 7.5e-7 * right),
    ];
    Ok(CoupledState::new(
        channel,
        [reservoir(3.5e-7), reservoir(7.5e-7)],
        volumes,
        1e-5,
    )?)
}
fn limits() -> CouplingLimits {
    CouplingLimits {
        pressure_tolerance_pa: 1e-5,
        probe_mass_tolerance_kg: 1e-13,
        global_relative_mass_tolerance: 1e-9,
        maximum_relative_collision_source: Some(1e-8),
        channel: ChannelAcceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_balance_residual: 1e-8,
        },
    }
}
fn save(path: &Path, values: &[f32]) -> std::io::Result<()> {
    let mut f = BufWriter::new(File::options().write(true).create_new(true).open(path)?);
    for v in values {
        f.write_all(&v.to_le_bytes())?;
    }
    f.flush()
}
fn run(kind: &str, input: Option<&Path>, out: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let start = Instant::now();
    let state = match kind {
        "continuous" | "write" => initial()?,
        "resume" => {
            let mut bytes = Vec::new();
            File::open(input.ok_or("checkpoint required")?)?
                .take((MAX_CHECKPOINT_BYTES + 1) as u64)
                .read_to_end(&mut bytes)?;
            let state = CoupledState::from_checkpoint_bytes(&bytes, 1e-5)?;
            if state.channel().steps() != STEPS / 2
                || state.channel().collision_mode() != CollisionMode::RestMassCorrection
                || state.channel().config().dimensions != [N, N, N]
            {
                return Err("checkpoint fixture mismatch".into());
            }
            state
        }
        _ => return Err("unsupported mode".into()),
    };
    let count = if kind == "continuous" {
        STEPS
    } else {
        STEPS / 2
    };
    let trial = state
        .trial_cpu(count, limits(), || false)
        .map_err(|e| format!("coupling: {e}"))?;
    let rows:Vec<_>=trial.steps.iter().map(|s|json!({"time_s":s.end_time_s,"pressure_pa":s.reservoir_pressure_pa,"volume_m3":s.reservoir_volume_m3,
  "inlet_outward_mass_kg":s.exchange.inlet_outward_mass_kg,"outlet_outward_mass_kg":s.exchange.outlet_outward_mass_kg,
  "inlet_outward_nominal_m3_s":s.exchange.inlet_outward_nominal_m3_s,"outlet_outward_nominal_m3_s":s.exchange.outlet_outward_nominal_m3_s,
  "collision_mass_change_kg":s.exchange.collision_mass_change_kg,"channel_initial_mass_kg":s.channel_initial_mass_kg,
  "channel_final_mass_kg":s.channel_final_mass_kg,"channel_mass_residual_kg":s.channel_mass_residual_kg,"channel_maximum_mach":s.channel_maximum_mach,
  "pressure_roundtrip_max_pa":s.pressure_roundtrip_max_pa,"probe_transfer_max_difference_kg":s.probe_transfer_max_difference_kg,
  "global_mass_residual_kg":s.global_mass_residual_kg,"pressure_transfer_work_j":s.pressure_transfer_work_j})).collect();
    let final_state = trial.commit();
    fs::create_dir(out)?;
    save(
        &out.join("initial.f32"),
        state.channel().shifted_populations(),
    )?;
    save(
        &out.join("final.f32"),
        final_state.channel().shifted_populations(),
    )?;
    if kind == "write" {
        let mut f = File::options()
            .write(true)
            .create_new(true)
            .open(out.join("checkpoint.bin"))?;
        f.write_all(&final_state.to_checkpoint_bytes()?)?;
        f.flush()?;
    }
    let ledger = final_state.collision_source_ledger();
    let report = json!({"schema":"pressure-reservoir-checkpoint-fixture-v1","kind":kind,"initial_step":state.channel().steps(),
  "final_step":final_state.channel().steps(),"initial_time_s":state.time_s(),"final_time_s":final_state.time_s(),"records":rows,
  "collision_source_reference_mass_kg":ledger.reference_channel_mass_kg,"collision_source_accumulated_kg":ledger.accumulated_absolute_collision_kg,
  "wall_s":start.elapsed().as_secs_f64(),"clinical_acceptance":false});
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
    if a.len() != 3 && a.len() != 4 {
        return Err("usage: fixture continuous|write OUTPUT | resume OUTPUT CHECKPOINT".into());
    }
    run(&a[1], a.get(3).map(Path::new), Path::new(&a[2]))
}
