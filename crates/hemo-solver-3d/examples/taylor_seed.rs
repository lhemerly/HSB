//! Synthetic Taylor-Green initial populations for analytical verification.
use hemo_solver_3d::{Config, State};
use serde_json::json;
use std::{
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
};

fn run(n: usize, total: usize, kind: &str, out: &Path) -> Result<(), Box<dyn std::error::Error>> {
    if ![(8, 23), (16, 91), (32, 363), (16, 182), (16, 364)].contains(&(n, total))
        || !["equilibrium", "continuity"].contains(&kind)
    {
        return Err("unsupported Taylor-Green seed".into());
    }
    let cfg = Config {
        dimensions: [n, n, n],
        spacing_m: 0.004 / n as f64,
        timestep_s: 0.05 / total as f64,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let a = 0.004f64;
    let k = 2. * std::f64::consts::PI / 0.004;
    let scale = cfg.timestep_s / cfg.spacing_m;
    let nu = cfg.dynamic_viscosity_pa_s / cfg.density_kg_m3;
    let mut density = Vec::with_capacity(n * n * n);
    let mut velocity = Vec::with_capacity(n * n * n);
    let mut max_correction = 0f64;
    for _z in 0..n {
        for y in 0..n {
            for x in 0..n {
                let px = 2. * std::f64::consts::PI * (x as f64 + 0.5) / n as f64;
                let py = 2. * std::f64::consts::PI * (y as f64 + 0.5) / n as f64;
                let mut u = [a * px.sin() * py.cos(), -a * px.cos() * py.sin(), 0.];
                let rho = 1. + 0.75 * scale.powi(2) * a * a * ((2. * px).cos() + (2. * py).cos());
                if kind == "continuity" {
                    let gx = -1.5 * scale.powi(2) * a * a * k * (2. * px).sin();
                    let gy = -1.5 * scale.powi(2) * a * a * k * (2. * py).sin();
                    let delta = [-nu * gx / rho, -nu * gy / rho];
                    max_correction = max_correction.max(delta[0].hypot(delta[1]));
                    u[0] += delta[0];
                    u[1] += delta[1];
                }
                density.push(rho);
                velocity.push(u);
            }
        }
    }
    let state = State::initialize(cfg, &density, &velocity)?;
    let mut f = BufWriter::new(
        File::options()
            .write(true)
            .create_new(true)
            .open(out.join("initial.f32"))?,
    );
    for v in state.populations() {
        f.write_all(&v.to_le_bytes())?;
    }
    f.flush()?;
    let report = json!({"schema":"hemo-taylor-seed-v1","n":n,"total_steps":total,"kind":kind,"maximum_velocity_perturbation_m_s":max_correction,"density_kg_m3":1060.,"amplitude_m_s":a,"duration_s":0.05,"clinical_acceptance":false});
    serde_json::to_writer_pretty(
        File::options()
            .write(true)
            .create_new(true)
            .open(out.join("report.json"))?,
        &report,
    )?;
    println!("{}", serde_json::to_string(&report)?);
    Ok(())
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.len() != 4 {
        return Err("usage: taylor_seed N TOTAL_STEPS equilibrium|continuity NEW_OUTPUT".into());
    }
    let out = Path::new(&args[3]);
    fs::create_dir(out)?;
    match run(args[0].parse()?, args[1].parse()?, &args[2], out) {
        Ok(()) => Ok(()),
        Err(e) => {
            serde_json::to_writer_pretty(
                File::options()
                    .write(true)
                    .create_new(true)
                    .open(out.join("failure.json"))?,
                &json!({"status":"failed","error":e.to_string()}),
            )?;
            Err(e)
        }
    }
}
