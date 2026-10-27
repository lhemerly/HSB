//! Matched zero-drift control for an already-observed synthetic ABC case.
use hemo_solver_3d::{Config, State};
use serde_json::json;
use std::{
    f64::consts::PI,
    fs::{self, OpenOptions},
    io::{BufWriter, Write},
    path::Path,
    time::Instant,
};
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() != 3 {
        return Err("usage: zero_drift_abc_seed N STEPS NEW_OUTPUT".into());
    }
    let n: usize = a[0].parse()?;
    let steps: usize = a[1].parse()?;
    if ![(12, 41), (24, 164), (48, 653)].contains(&(n, steps)) {
        return Err("undeclared case".into());
    }
    let dir = Path::new(&a[2]);
    fs::create_dir(dir)?;
    let begin = Instant::now();
    let cfg = Config {
        dimensions: [n; 3],
        spacing_m: 0.004 / n as f64,
        timestep_s: 0.04 / steps as f64,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let mut velocities = Vec::with_capacity(n * n * n);
    let mut magnitudes = Vec::with_capacity(n * n * n);
    for z in 0..n {
        for y in 0..n {
            for x in 0..n {
                let [xx, yy, zz] = [x, y, z].map(|i| 2. * PI * (i as f64 + 0.5) / n as f64);
                let b = [
                    0.003 * zz.sin() + 0.005 * yy.cos(),
                    0.004 * xx.sin() + 0.003 * zz.cos(),
                    0.005 * yy.sin() + 0.004 * xx.cos(),
                ];
                magnitudes.push(b.iter().map(|v| v * v).sum::<f64>());
                velocities.push(b);
            }
        }
    }
    let mean = magnitudes.iter().sum::<f64>() / magnitudes.len() as f64;
    let scale = cfg.timestep_s / cfg.spacing_m;
    let density: Vec<_> = magnitudes
        .iter()
        .map(|v| 1. - 1.5 * scale * scale * (v - mean))
        .collect();
    let state = State::initialize(cfg, &density, &velocities)?;
    let mut f = BufWriter::new(
        OpenOptions::new()
            .create_new(true)
            .write(true)
            .open(dir.join("initial.f32"))?,
    );
    for v in state.populations() {
        f.write_all(&v.to_le_bytes())?;
    }
    f.flush()?;
    let report = json!({"schema":"zero-drift-abc-seed-v1","n":n,"steps":steps,"duration_s":0.04,"mean_drift_m_s":[0.,0.,0.],"wall_seconds":begin.elapsed().as_secs_f64()});
    serde_json::to_writer_pretty(
        OpenOptions::new()
            .create_new(true)
            .write(true)
            .open(dir.join("report.json"))?,
        &report,
    )?;
    println!("{report}");
    Ok(())
}
