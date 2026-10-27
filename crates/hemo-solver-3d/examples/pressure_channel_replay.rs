//! Replay archived pressure experiments through the reusable CPU adapter.
use hemo_solver_3d::{
    Config, Q,
    pressure_channel::{ChannelAcceptance, PressureChannelState, PressureSample},
};
use serde_json::json;
use std::{
    fs::{self, File},
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};

fn read_f32(path: &Path, limit: usize) -> Result<Vec<f32>, Box<dyn std::error::Error>> {
    let mut bytes = Vec::new();
    File::open(path)?
        .take((limit + 1) as u64)
        .read_to_end(&mut bytes)?;
    if bytes.len() != limit || bytes.len() % 4 != 0 {
        return Err("input length".into());
    }
    Ok(bytes
        .as_chunks::<4>()
        .0
        .iter()
        .map(|v| f32::from_le_bytes(*v))
        .collect())
}
fn save(path: &Path, values: &[f32]) -> std::io::Result<()> {
    let mut w = BufWriter::new(File::options().write(true).create_new(true).open(path)?);
    for v in values {
        w.write_all(&v.to_le_bytes())?;
    }
    w.flush()
}
fn run(
    input: &Path,
    schedule_path: &Path,
    n: usize,
    total: usize,
    steps: usize,
    out: &Path,
) -> Result<(), Box<dyn std::error::Error>> {
    if ![(8, 91), (16, 363), (32, 1450), (16, 726), (16, 1452)].contains(&(n, total))
        || steps == 0
        || steps > total
    {
        return Err("unsupported case".into());
    }
    let start = Instant::now();
    let cfg = Config {
        dimensions: [n, n, n],
        spacing_m: 0.004 / n as f64,
        timestep_s: 0.2 / total as f64,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: true,
    };
    let input = read_f32(input, n * n * n * Q * 4)?;
    let schedule = read_f32(schedule_path, steps * 4)?;
    let scale = cfg.density_kg_m3 * (cfg.spacing_m / cfg.timestep_s).powi(2) / 3.;
    let target: Vec<_> = schedule
        .iter()
        .map(|&d| PressureSample {
            inlet_pa: f64::from(d) * scale,
            outlet_pa: -f64::from(d) * scale,
        })
        .collect();
    let state = PressureChannelState::from_shifted(cfg, input.clone(), 0)?;
    let trial = state
        .trial_cpu(&target, || false)
        .map_err(|e| format!("trial: {e}"))?;
    let d = trial.diagnostics().clone();
    let state = trial.commit(ChannelAcceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_balance_residual: 1e-8,
    })?;
    fs::create_dir(out)?;
    save(&out.join("initial.f32"), &input)?;
    save(&out.join("pressure_schedule.f32"), &schedule)?;
    save(&out.join("final.f32"), state.shifted_populations())?;
    let records:Vec<_>=d.exchanges.iter().map(|e|json!({"end_time_s":e.end_time_s,"inlet_outward_mass_kg":e.inlet_outward_mass_kg,
        "outlet_outward_mass_kg":e.outlet_outward_mass_kg,"inlet_outward_nominal_m3_s":e.inlet_outward_nominal_m3_s,
        "outlet_outward_nominal_m3_s":e.outlet_outward_nominal_m3_s,"collision_mass_change_kg":e.collision_mass_change_kg})).collect();
    let report = json!({"schema":"pressure-channel-adapter-replay-v1","n":n,"total_steps":total,"steps":state.steps(),"time_s":state.time_s(),
        "spacing_m":state.config().spacing_m,"timestep_s":state.config().timestep_s,"density_scale_kg_m3":state.config().density_kg_m3,
        "initial_interior_mass_kg":d.initial_interior_mass_kg,"final_interior_mass_kg":d.final_interior_mass_kg,
        "mass_balance_residual_kg":d.mass_balance_residual_kg,"maximum_mach":d.maximum_mach,"exchanges":records,
        "wall_s":start.elapsed().as_secs_f64(),"clinical_acceptance":false});
    serde_json::to_writer_pretty(
        File::options()
            .create_new(true)
            .write(true)
            .open(out.join("report.json"))?,
        &report,
    )?;
    Ok(())
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().collect();
    if a.len() != 7 {
        return Err("usage: pressure_channel_replay INPUT SCHEDULE N TOTAL STEPS OUTPUT".into());
    }
    run(
        Path::new(&a[1]),
        Path::new(&a[2]),
        a[3].parse()?,
        a[4].parse()?,
        a[5].parse()?,
        Path::new(&a[6]),
    )
}
