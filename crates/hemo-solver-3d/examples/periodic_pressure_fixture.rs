//! Bounded binary input/output fixture for the optional periodic pressure query.
use hemo_solver_3d::{
    MAX_CELLS,
    periodic_pressure::{PeriodicPressureConfig, recover_periodic_pressure},
};
use serde_json::json;
use std::{
    env,
    fs::OpenOptions,
    io::{Read, Write},
    path::Path,
    time::Instant,
};

fn write_f64(
    path: &Path,
    values: impl IntoIterator<Item = f64>,
) -> Result<(), Box<dyn std::error::Error>> {
    let mut file = OpenOptions::new().write(true).create_new(true).open(path)?;
    for value in values {
        file.write_all(&value.to_le_bytes())?;
    }
    file.sync_all()?;
    Ok(())
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = env::args().collect();
    if args.len() != 6 {
        return Err("usage: periodic_pressure_fixture N LENGTH DENSITY INPUT OUTPUT_DIR".into());
    }
    let n: usize = args[1].parse()?;
    let length: f64 = args[2].parse()?;
    let density: f64 = args[3].parse()?;
    let count = n
        .checked_mul(n)
        .and_then(|x| x.checked_mul(n))
        .filter(|&x| x <= MAX_CELLS)
        .ok_or("cell limit")?;
    if !(8..=128).contains(&n) {
        return Err("grid limit".into());
    }
    let expected = count.checked_mul(24).ok_or("byte limit")?;
    let input = std::fs::File::open(&args[4])?;
    if input.metadata()?.len() != expected as u64 {
        return Err("input byte length".into());
    }
    let mut bytes = Vec::with_capacity(expected);
    input.take(expected as u64 + 1).read_to_end(&mut bytes)?;
    if bytes.len() != expected {
        return Err("input length changed".into());
    }
    let velocity: Vec<_> = bytes
        .chunks_exact(24)
        .map(|x| {
            std::array::from_fn(|axis| {
                f64::from_le_bytes(x[axis * 8..axis * 8 + 8].try_into().unwrap())
            })
        })
        .collect();
    let start = Instant::now();
    let result = recover_periodic_pressure(
        PeriodicPressureConfig {
            cells_per_axis: n,
            box_length_m: length,
            density_kg_m3: density,
        },
        &velocity,
        || false,
    )?;
    let elapsed = start.elapsed().as_secs_f64();
    let output = Path::new(&args[5]);
    std::fs::create_dir_all(output)?;
    write_f64(
        &output.join("pressure.f64"),
        result.pressure_pa.iter().copied(),
    )?;
    write_f64(
        &output.join("velocity.f64"),
        result
            .projected_velocity_m_s
            .iter()
            .flat_map(|x| x.iter().copied()),
    )?;
    let d = result.diagnostics;
    println!(
        "{}",
        json!({"schema":"hemo-periodic-pressure-fixture-v1","n":n,"length_m":length,"density_kg_m3":density,
        "solve_seconds":elapsed,"normalized_spectral_divergence":d.normalized_spectral_divergence,
        "relative_poisson_residual":d.relative_poisson_residual,"relative_velocity_change":d.relative_velocity_change,
        "max_velocity_imaginary_m_s":d.max_velocity_imaginary_m_s,"max_pressure_imaginary_pa":d.max_pressure_imaginary_pa})
    );
    Ok(())
}
