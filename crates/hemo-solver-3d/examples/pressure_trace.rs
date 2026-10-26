//! Exploratory CPU replay of frozen Beltrami initial states, not a new acceptance gate.
use hemo_solver_3d::{Acceptance, Config, Q, State};
use serde_json::{Value, json};
use std::{
    fs::{self, File},
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};

fn write(path: &Path, values: impl Iterator<Item = f64>) -> std::io::Result<()> {
    let mut f = BufWriter::new(
        std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)?,
    );
    for value in values {
        f.write_all(&value.to_le_bytes())?;
    }
    f.flush()
}
fn save(path: &Path, value: &Value) -> std::io::Result<()> {
    let f = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)?;
    serde_json::to_writer_pretty(f, value)?;
    Ok(())
}

fn run(
    input: &Path,
    n: usize,
    steps: usize,
    out: &Path,
) -> Result<Value, Box<dyn std::error::Error>> {
    let started = Instant::now();
    if ![(8, 23), (16, 91), (32, 363)].contains(&(n, steps)) {
        return Err("unsupported trace configuration".into());
    }
    let expected = n * n * n * Q * 4;
    let mut bytes = Vec::with_capacity(expected + 1);
    File::open(input)?
        .take(expected as u64 + 1)
        .read_to_end(&mut bytes)?;
    if bytes.len() != expected {
        return Err("initial population length".into());
    }
    let values = bytes
        .as_chunks::<4>()
        .0
        .iter()
        .map(|b| f32::from_le_bytes(*b))
        .collect();
    let config = Config {
        dimensions: [n, n, n],
        spacing_m: 0.004 / n as f64,
        timestep_s: 0.05 / steps as f64,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let mut state = State::from_populations(config, values, 0)?;
    let mut schedule: Vec<_> = (0..=40).map(|i| (i * steps + 20) / 40).collect();
    schedule.dedup();
    let mut frames = Vec::new();
    let mut previous = 0;
    for step in schedule {
        if step > previous {
            let trial = state.trial_cpu(step - previous, || false)?;
            state = trial.commit(Acceptance {
                maximum_mach: 0.15,
                maximum_relative_mass_drift: 0.002,
            })?;
        }
        let fields = state.fields()?;
        let velocity = format!("velocity-{step:04}.f64");
        let density = format!("density-{step:04}.f64");
        write(
            &out.join(&velocity),
            fields.velocity_m_s.iter().flat_map(|v| v.iter().copied()),
        )?;
        write(&out.join(&density), fields.density_kg_m3.into_iter())?;
        frames.push(json!({"step":step,"time_s":step as f64*0.05/steps as f64,"velocity":velocity,"density":density}));
        previous = step;
    }
    Ok(
        json!({"schema":"hemo-beltrami-pressure-trace-v1","n":n,"steps":steps,"frames":frames,
        "wall_seconds":started.elapsed().as_secs_f64(),"exploratory":true,"benchmark_passed":false,"clinical_acceptance":false}),
    )
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.len() != 4 {
        return Err("usage: pressure_trace INITIAL.f32 N STEPS NEW_OUTPUT_DIRECTORY".into());
    }
    let n: usize = args[1].parse()?;
    let steps: usize = args[2].parse()?;
    let out = Path::new(&args[3]);
    fs::create_dir(out)?;
    match run(Path::new(&args[0]), n, steps, out) {
        Ok(report) => {
            save(&out.join("trace.json"), &report)?;
            println!("{}", serde_json::to_string(&report)?);
            Ok(())
        }
        Err(error) => {
            save(
                &out.join("failure.json"),
                &json!({"status":"failed","error":error.to_string()}),
            )?;
            Err(error)
        }
    }
}
