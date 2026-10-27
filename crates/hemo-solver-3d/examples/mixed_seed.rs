//! Import fixed synthetic periodic fields into the standard D3Q19 initializer.
use hemo_solver_3d::{Config, DIRECTIONS, Q, State, WEIGHTS};
use serde_json::json;
use std::{
    fs::{self, File},
    io::{BufWriter, Read, Write},
    path::Path,
};

fn run(
    n: usize,
    steps: usize,
    fields: &Path,
    out: &Path,
) -> Result<(), Box<dyn std::error::Error>> {
    if ![(12, 41), (24, 164), (48, 653), (24, 328), (24, 656)].contains(&(n, steps)) {
        return Err("unsupported mixed-flow seed".into());
    }
    let expected = n * n * n * 7 * 8;
    let mut bytes = Vec::with_capacity(expected + 1);
    File::open(fields)?
        .take((expected + 1) as u64)
        .read_to_end(&mut bytes)?;
    if bytes.len() != expected {
        return Err("input field length".into());
    }
    let values: Vec<f64> = bytes
        .as_chunks::<8>()
        .0
        .iter()
        .map(|b| f64::from_le_bytes(*b))
        .collect();
    let mut density = Vec::with_capacity(n * n * n);
    let mut velocity = Vec::with_capacity(n * n * n);
    let mut correction = Vec::with_capacity(n * n * n);
    for cell in values.as_chunks::<7>().0 {
        if cell.iter().any(|v| !v.is_finite()) {
            return Err("nonfinite input".into());
        }
        density.push(cell[0]);
        velocity.push([cell[1], cell[2], cell[3]]);
        correction.push([cell[4], cell[5], cell[6]]);
    }
    let cfg = Config {
        dimensions: [n, n, n],
        spacing_m: 0.004 / n as f64,
        timestep_s: 0.04 / steps as f64,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let equilibrium = State::initialize(cfg.clone(), &density, &velocity)?;
    let mut corrected = equilibrium.populations().to_vec();
    let scale = cfg.timestep_s / cfg.spacing_m;
    for idx in 0..density.len() {
        for q in 0..Q {
            let dot = (0..3)
                .map(|axis| DIRECTIONS[q][axis] as f64 * correction[idx][axis])
                .sum::<f64>();
            let increment = 3. * f64::from(WEIGHTS[q]) * density[idx] * scale * dot;
            corrected[idx * Q + q] = (f64::from(corrected[idx * Q + q]) + increment) as f32;
        }
    }
    State::from_populations(cfg, corrected.clone(), 0)?;
    fs::create_dir(out)?;
    for (name, populations) in [
        ("equilibrium.f32", equilibrium.populations()),
        ("corrected.f32", corrected.as_slice()),
    ] {
        let mut file = BufWriter::new(
            File::options()
                .create_new(true)
                .write(true)
                .open(out.join(name))?,
        );
        for v in populations {
            file.write_all(&v.to_le_bytes())?;
        }
        file.flush()?;
    }
    serde_json::to_writer_pretty(
        File::options()
            .create_new(true)
            .write(true)
            .open(out.join("report.json"))?,
        &json!({"schema":"mixed-flow-seed-v1","n":n,"steps":steps,"duration_s":0.04,"clinical_acceptance":false}),
    )?;
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.len() != 4 {
        return Err("usage: mixed_seed N STEPS FIELD_FILE NEW_OUTPUT".into());
    }
    run(
        args[0].parse()?,
        args[1].parse()?,
        Path::new(&args[2]),
        Path::new(&args[3]),
    )
}
