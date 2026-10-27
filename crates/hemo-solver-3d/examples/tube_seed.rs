//! Synthetic initial populations for the circular-tube verification experiment.
use hemo_solver_3d::{Config, State};
use serde_json::json;
use std::{
    fs::{self, File},
    io::{BufWriter, Write},
    path::Path,
};
fn run(n: usize, total: usize, kind: &str, out: &Path) -> Result<(), Box<dyn std::error::Error>> {
    if ![(12, 62), (24, 245), (48, 979)].contains(&(n, total))
        || !["rest", "nonuniform"].contains(&kind)
    {
        return Err("unsupported seed configuration".into());
    }
    let cfg = Config {
        dimensions: [n, n, n],
        spacing_m: 0.004 / n as f64,
        timestep_s: 0.06 / total as f64,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 100. / 1060.,
        wall_y: false,
    };
    let mut density = Vec::with_capacity(n * n * n);
    let mut velocity = Vec::with_capacity(n * n * n);
    for z in 0..n {
        for y in 0..n {
            for x in 0..n {
                let a = [x, y, z].map(|v| 2. * std::f64::consts::PI * (v as f64 + 0.5) / n as f64);
                density.push(if kind == "nonuniform" {
                    1. + 0.001 * (a[0] + 2. * a[1] - a[2]).sin()
                } else {
                    1.
                });
                velocity.push(if kind == "nonuniform" {
                    [
                        0.0002 * a[1].sin(),
                        0.00015 * a[2].cos(),
                        0.0001 * a[0].sin(),
                    ]
                } else {
                    [0.; 3]
                });
            }
        }
    }
    let state = State::initialize(cfg, &density, &velocity)?;
    let mut file = BufWriter::new(
        File::options()
            .write(true)
            .create_new(true)
            .open(out.join("initial.f32"))?,
    );
    for x in state.populations() {
        file.write_all(&x.to_le_bytes())?;
    }
    file.flush()?;
    let report = json!({"schema":"hemo-tube-seed-v1","n":n,"total_steps":total,"kind":kind,"density_kg_m3":1060.,"dynamic_viscosity_pa_s":0.004,"acceleration_x_m_s2":100./1060.,"duration_s":0.06,"physical_velocity_m_s":"rest or synthetic nonuniform perturbation","clinical_acceptance":false});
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
        return Err("usage: tube_seed N TOTAL_STEPS rest|nonuniform NEW_OUTPUT".into());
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
