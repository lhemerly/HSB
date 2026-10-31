//! Bounded synthetic periodic-flow fixture for the independent audit.
use hemo_solver_3d::periodic_flow::{PeriodicFlow, PeriodicFlowConfig};
use serde_json::json;
use std::{
    env,
    error::Error,
    f64::consts::PI,
    fs::{self, OpenOptions},
    io::Write,
    path::Path,
};
fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<_> = env::args().collect();
    if args.len() != 5 {
        return Err("usage: periodic_flow_reference tg|shear N STEPS NEW_DIR".into());
    }
    let kind = &args[1];
    let n: usize = args[2].parse()?;
    let steps: usize = args[3].parse()?;
    if !["tg", "shear"].contains(&kind.as_str())
        || ![12, 24].contains(&n)
        || !(1..=1024).contains(&steps)
    {
        return Err("invalid fixture".into());
    }
    let dir = Path::new(&args[4]);
    fs::create_dir(dir)?;
    let l = 0.004;
    let rho = 1060.;
    let nu = 0.004 / rho;
    let duration = 0.032;
    let amp = 0.02;
    let mut initial = Vec::new();
    for z in 0..n {
        for y in 0..n {
            for x in 0..n {
                let [x, y, z] = [x, y, z].map(|i| 2. * PI * (i as f64 + 0.5) / n as f64);
                initial.push(if kind == "tg" {
                    [
                        amp * x.sin() * y.cos() * z.cos(),
                        -amp * x.cos() * y.sin() * z.cos(),
                        0.,
                    ]
                } else {
                    [amp * y.sin(), 0., 0.]
                });
            }
        }
    }
    let config = PeriodicFlowConfig {
        cells_per_axis: n,
        box_length_m: l,
        density_kg_m3: rho,
        kinematic_viscosity_m2_s: nu,
    };
    let mut state = PeriodicFlow::new(config, &initial, || false)?;
    for _ in 0..steps {
        state.advance(duration / steps as f64, || false)?;
    }
    let velocity = state.velocity(|| false)?;
    let pressure = state.pressure(|| false)?;
    for (name, data) in [
        ("initial.f64", initial.as_slice()),
        ("velocity.f64", velocity.as_slice()),
    ] {
        let mut file = OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(dir.join(name))?;
        for v in data {
            for x in v {
                file.write_all(&x.to_le_bytes())?;
            }
        }
    }
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(dir.join("pressure.f64"))?;
    for x in &pressure.pressure_pa {
        file.write_all(&x.to_le_bytes())?;
    }
    let report = json!({"schema":"periodic-flow-fixture-v1","kind":kind,"n":n,"steps":steps,"duration_s":duration,"time_s":state.time_s(),"amplitude_m_s":amp,"box_length_m":l,"density_kg_m3":rho,"kinematic_viscosity_m2_s":nu,"spectral_divergence":pressure.diagnostics.normalized_spectral_divergence,"projection_change":pressure.diagnostics.relative_velocity_change});
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(dir.join("report.json"))?;
    writeln!(file, "{}", serde_json::to_string_pretty(&report)?)?;
    Ok(())
}
