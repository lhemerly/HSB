//! New synthetic translating Beltrami case, not a clinical pressure model.
#[cfg(feature = "gpu")]
use hemo_solver_3d::gpu::GpuSolver;
use hemo_solver_3d::{Acceptance, Config, State};
use serde_json::{Value, json};
use std::{
    f64::consts::PI,
    fs::{self, File, OpenOptions},
    io::{BufWriter, Write},
    path::Path,
    time::Instant,
};
const H: f64 = 0.004;
const RHO: f64 = 1060.;
const MU: f64 = 0.004;
const DURATION: f64 = 0.04;
const DRIFT: [f64; 3] = [0.003, -0.002, 0.001];
const ABC: [f64; 3] = [0.003, 0.004, 0.005];
fn write_f32(path: &Path, values: &[f32]) -> std::io::Result<()> {
    let mut f = BufWriter::new(File::create(path)?);
    for x in values {
        f.write_all(&x.to_le_bytes())?;
    }
    f.flush()
}
fn write_f64(path: &Path, values: impl Iterator<Item = f64>) -> std::io::Result<()> {
    let mut f = BufWriter::new(File::create(path)?);
    for x in values {
        f.write_all(&x.to_le_bytes())?;
    }
    f.flush()
}
fn write_report(path: &Path, value: &Value) -> std::io::Result<()> {
    let f = OpenOptions::new().write(true).create_new(true).open(path)?;
    serde_json::to_writer_pretty(f, value)?;
    Ok(())
}
fn execute(
    n: usize,
    steps: usize,
    backend: &str,
    out: &Path,
) -> Result<Value, Box<dyn std::error::Error>> {
    if ![12, 24, 48].contains(&n) || steps == 0 || !["cpu", "vulkan"].contains(&backend) {
        return Err("unsupported benchmark parameters".into());
    }
    let start = Instant::now();
    let cfg = Config {
        dimensions: [n, n, n],
        spacing_m: H / n as f64,
        timestep_s: DURATION / steps as f64,
        density_kg_m3: RHO,
        dynamic_viscosity_pa_s: MU,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let mut velocity = Vec::with_capacity(n * n * n);
    let mut magnitudes = Vec::with_capacity(n * n * n);
    for z in 0..n {
        for y in 0..n {
            for x in 0..n {
                let [xx, yy, zz] = [x, y, z].map(|i| 2. * PI * (i as f64 + 0.5) / n as f64);
                let b = [
                    ABC[0] * zz.sin() + ABC[2] * yy.cos(),
                    ABC[1] * xx.sin() + ABC[0] * zz.cos(),
                    ABC[2] * yy.sin() + ABC[1] * xx.cos(),
                ];
                magnitudes.push(b.iter().map(|v| v * v).sum::<f64>());
                velocity.push(std::array::from_fn(|j| DRIFT[j] + b[j]));
            }
        }
    }
    let mean = magnitudes.iter().sum::<f64>() / magnitudes.len() as f64;
    let scale = cfg.timestep_s / cfg.spacing_m;
    let density: Vec<_> = magnitudes
        .iter()
        .map(|v| 1. - 1.5 * scale * scale * (v - mean))
        .collect();
    let initial = State::initialize(cfg.clone(), &density, &velocity)?;
    write_f32(&out.join("initial.f32"), initial.populations())?;
    let initial_fields = initial.fields()?;
    write_f64(
        &out.join("initial_velocity.f64"),
        initial_fields
            .velocity_m_s
            .iter()
            .flat_map(|v| v.iter().copied()),
    )?;
    write_f64(
        &out.join("initial_density.f64"),
        initial_fields.density_kg_m3.iter().copied(),
    )?;
    let setup_seconds = start.elapsed().as_secs_f64();
    let (trial, identity, timing) = if backend == "cpu" {
        let timer = Instant::now();
        let trial = initial.trial_cpu(steps, || false)?;
        (
            trial,
            json!({"kind":"CPU","threads":4,"precision":"f32"}),
            json!({"solver_setup_s":0.,"input_setup_s":0.,"solve_s":timer.elapsed().as_secs_f64(),"readback_s":0.,"device_s":null,"allocated_gpu_buffer_bytes":0}),
        )
    } else {
        #[cfg(not(feature = "gpu"))]
        return Err("Vulkan support disabled".into());
        #[cfg(feature = "gpu")]
        {
            let timer = Instant::now();
            let gpu = GpuSolver::new_vulkan()?;
            let setup = timer.elapsed().as_secs_f64();
            let i = gpu.identity().clone();
            let (trial, t) = gpu.trial(&initial, steps, || false)?;
            (
                trial,
                json!({"kind":"hardware GPU","precision":"f32","name":i.name,"api":i.backend,"device_type":i.device_type,
                "vendor":i.vendor,"device":i.device,"driver":i.driver,"driver_info":i.driver_info,"timestamp_queries":i.timestamp_queries}),
                json!({"solver_setup_s":setup,"input_setup_s":t.input_setup_seconds,"solve_s":t.solve_seconds,"readback_s":t.readback_seconds,
                "device_s":t.device_seconds,"allocated_gpu_buffer_bytes":t.allocated_buffer_bytes,"chunks":t.chunks}),
            )
        }
    };
    let d = *trial.diagnostics();
    write_f32(&out.join("trial.f32"), trial.state().populations())?;
    let state = trial.commit(Acceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_drift: 0.002,
    })?;
    let fields = state.fields()?;
    write_f64(
        &out.join("velocity.f64"),
        fields.velocity_m_s.iter().flat_map(|v| v.iter().copied()),
    )?;
    write_f64(
        &out.join("density.f64"),
        fields.density_kg_m3.iter().copied(),
    )?;
    let timer = Instant::now();
    let result = state.diagnostic_periodic_pressure(|| false)?;
    let diagnostic_seconds = timer.elapsed().as_secs_f64();
    write_f64(
        &out.join("projected_velocity.f64"),
        result
            .projected_velocity_m_s
            .iter()
            .flat_map(|v| v.iter().copied()),
    )?;
    write_f64(
        &out.join("pressure.f64"),
        result.pressure_pa.iter().copied(),
    )?;
    let pd = result.diagnostics;
    Ok(
        json!({"schema":"hemo-translated-abc-pressure-v1","status":"numerical_trial_committed","case":"translated-abc",
        "dimensions":[n,n,n],"steps":steps,"spacing_m":cfg.spacing_m,"timestep_s":cfg.timestep_s,
        "physical_time_s":steps as f64*cfg.timestep_s,"density_kg_m3":RHO,"dynamic_viscosity_pa_s":MU,
        "drift_m_s":DRIFT,"amplitudes_m_s":ABC,"backend":identity,"timing":timing,"initial_setup_s":setup_seconds,
        "diagnostic_seconds_cpu":diagnostic_seconds,"total_seconds":start.elapsed().as_secs_f64(),
        "diagnostics":{"steps":d.steps,"maximum_mach":d.maximum_mach,"initial_mass_lattice":d.initial_mass_lattice,
            "final_mass_lattice":d.final_mass_lattice,"relative_mass_drift":(d.final_mass_lattice/d.initial_mass_lattice-1.).abs()},
        "pressure_diagnostic":{"divergence":pd.normalized_spectral_divergence,"poisson_residual":pd.relative_poisson_residual,
            "velocity_change":pd.relative_velocity_change,"max_velocity_imaginary":pd.max_velocity_imaginary_m_s,
            "max_pressure_imaginary":pd.max_pressure_imaginary_pa},"clinical_acceptance":false}),
    )
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.len() != 5 || args[0] != "translated-abc" {
        return Err(
            "usage: translated_abc_pressure translated-abc N STEPS cpu|vulkan NEW_OUTPUT_DIR"
                .into(),
        );
    }
    let n = args[1].parse::<usize>()?;
    let steps = args[2].parse::<usize>()?;
    let out = Path::new(&args[4]);
    fs::create_dir(out)?;
    match execute(n, steps, &args[3], out) {
        Ok(result) => {
            write_report(&out.join("report.json"), &result)?;
            println!("{result}");
            Ok(())
        }
        Err(error) => {
            write_report(
                &out.join("failure.json"),
                &json!({"status":"failed","n":n,"steps":steps,"backend":args[3],"error":error.to_string()}),
            )?;
            Err(error)
        }
    }
}
