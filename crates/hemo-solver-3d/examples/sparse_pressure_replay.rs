//! Replay archived aligned pressure-channel cases through compact pressure nodes.
use hemo_solver_3d::{
    Config, Q,
    voxel::{
        CollisionMode,
        sparse::pressure::{Acceptance, PortPressure},
    },
};
use serde_json::{Value, json};
use std::{
    fs::{self, File, OpenOptions},
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};
#[path = "support/sparse_pressure_channel.rs"]
mod support;
fn read(p: &Path, limit: u64) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let mut b = Vec::new();
    File::open(p)?.take(limit + 1).read_to_end(&mut b)?;
    if b.len() as u64 > limit {
        return Err("input limit".into());
    }
    Ok(b)
}
fn save(p: &Path, v: &[f32]) -> Result<(), Box<dyn std::error::Error>> {
    let mut f = BufWriter::new(OpenOptions::new().write(true).create_new(true).open(p)?);
    for &x in v {
        f.write_all(&x.to_le_bytes())?;
    }
    f.flush()?;
    Ok(())
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 2 {
        return Err("usage: sparse_pressure_replay ARCHIVED_CASE NEW_OUTPUT_DIR".into());
    }
    let input = Path::new(&args[0]);
    let out = Path::new(&args[1]);
    fs::create_dir(out)?;
    let start = Instant::now();
    let archived: Value = serde_json::from_slice(&read(&input.join("report.json"), 10_000_000)?)?;
    let n = archived["n"].as_u64().ok_or("n")? as usize;
    let total = archived["total_steps"].as_u64().ok_or("total")? as usize;
    let steps = archived["steps"].as_u64().ok_or("steps")? as usize;
    if ![
        (8, 91, 91),
        (16, 363, 363),
        (32, 1450, 1450),
        (16, 363, 182),
    ]
    .contains(&(n, total, steps))
    {
        return Err("undeclared case".into());
    }
    let data = read(&input.join("initial.f32"), 10_000_000)?;
    if data.len() != n * n * n * Q * 4 {
        return Err("initial length".into());
    }
    let shifted = data
        .chunks_exact(4)
        .map(|c| f32::from_le_bytes(c.try_into().expect("four")))
        .collect();
    let data = read(&input.join("pressure_schedule.f32"), 100_000)?;
    if data.len() != steps * 4 {
        return Err("schedule length".into());
    }
    let schedule: Vec<f32> = data
        .chunks_exact(4)
        .map(|c| f32::from_le_bytes(c.try_into().expect("four")))
        .collect();
    let cfg = Config {
        dimensions: [n; 3],
        spacing_m: 0.004 / n as f64,
        timestep_s: 0.2 / total as f64,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: true,
    };
    let scale = cfg.density_kg_m3 * (cfg.spacing_m / cfg.timestep_s).powi(2) / 3.;
    let mut state = support::build(cfg.clone(), shifted, 0, CollisionMode::Legacy)?;
    let chosen = [0, steps / 2, steps - 1];
    let mut exchanges = Vec::with_capacity(steps);
    let mut initial_mass = 0.;
    let mut final_mass = 0.;
    let mut max_mach = 0f64;
    let mut max_residual = 0f64;
    for (step, &d) in schedule.iter().enumerate() {
        if chosen.contains(&step) {
            save(
                &out.join(format!("step-{step}-before.f32")),
                state.sparse().shifted_populations(),
            )?;
        }
        let pressure = vec![
            PortPressure {
                port_id: 1,
                gauge_pa: f64::from(d) * scale,
            },
            PortPressure {
                port_id: 2,
                gauge_pa: -f64::from(d) * scale,
            },
        ];
        let trial = state.trial_cpu(&[pressure], || false)?;
        let diag = trial.diagnostics();
        if step == 0 {
            initial_mass = diag.initial_interior_mass_kg;
        }
        final_mass = diag.final_interior_mass_kg;
        max_mach = max_mach.max(diag.maximum_mach);
        max_residual =
            max_residual.max(diag.mass_balance_residual_kg.abs() / diag.initial_interior_mass_kg);
        let x = &diag.exchanges[0];
        exchanges.push(json!({"end_time_s":x.end_time_s,"inlet_outward_mass_kg":x.ports[0].outward_mass_kg,"outlet_outward_mass_kg":x.ports[1].outward_mass_kg,"collision_mass_change_kg":x.collision_mass_change_kg,"initial_interior_mass_kg":diag.initial_interior_mass_kg,"final_interior_mass_kg":diag.final_interior_mass_kg,"mass_balance_residual_kg":diag.mass_balance_residual_kg}));
        state = trial.commit(Acceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_balance_residual: 1e-8,
        })?;
        if chosen.contains(&step) {
            save(
                &out.join(format!("step-{step}-after.f32")),
                state.sparse().shifted_populations(),
            )?;
        }
    }
    save(&out.join("final.f32"), state.sparse().shifted_populations())?;
    let report = json!({"schema":"sparse-pressure-replay-v1","n":n,"total_steps":total,"steps":steps,"spacing_m":cfg.spacing_m,"timestep_s":cfg.timestep_s,"density_kg_m3":cfg.density_kg_m3,"viscosity_pa_s":cfg.dynamic_viscosity_pa_s,"initial_interior_mass_kg":initial_mass,"final_interior_mass_kg":final_mass,"maximum_mach":max_mach,"maximum_relative_step_residual":max_residual,"selected_steps":chosen,"exchanges":exchanges,"wall_s":start.elapsed().as_secs_f64()});
    serde_json::to_writer_pretty(
        BufWriter::new(
            OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(out.join("report.json"))?,
        ),
        &report,
    )?;
    println!("n={n} steps={steps} max_mach={max_mach} max_relative_step_residual={max_residual}");
    Ok(())
}
