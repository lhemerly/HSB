//! Validate reusable CPU and Vulkan pressure-channel trials against fixtures.
use hemo_solver_3d::{
    Config, Q,
    pressure_channel::{
        ChannelAcceptance, CollisionMode, PressureChannelState, PressureSample,
        gpu::PressureChannelGpu,
    },
};
use serde_json::{Value, json};
use std::{
    fs::{self, File},
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};

fn read_f32(path: &Path, limit: usize) -> Result<Vec<f32>, Box<dyn std::error::Error>> {
    let mut b = Vec::new();
    File::open(path)?
        .take((limit + 1) as u64)
        .read_to_end(&mut b)?;
    if b.len() != limit || b.len() % 4 != 0 {
        return Err("input length".into());
    }
    Ok(b.as_chunks::<4>()
        .0
        .iter()
        .map(|v| f32::from_le_bytes(*v))
        .collect())
}
fn save(path: &Path, values: &[f32]) -> std::io::Result<()> {
    let mut w = BufWriter::new(File::options().create_new(true).write(true).open(path)?);
    for v in values {
        w.write_all(&v.to_le_bytes())?;
    }
    w.flush()
}
fn config(dims: [usize; 3], dt: f64) -> Config {
    Config {
        dimensions: dims,
        spacing_m: 0.0005,
        timestep_s: dt,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: true,
    }
}
fn generate(out: &Path) -> Result<(), Box<dyn std::error::Error>> {
    let c = config([8, 6, 5], 0.2 / 91.);
    let cells = c.cells()?;
    let rho: Vec<_> = (0..cells)
        .map(|i| 1. + 0.0002 * (i as f64 * 0.13).sin())
        .collect();
    let u: Vec<_> = (0..cells)
        .map(|i| {
            [
                0.0002 * (i as f64 * 0.2).sin(),
                0.0001 * (i as f64 * 0.11).cos(),
                0.00008 * (i as f64 * 0.07).sin(),
            ]
        })
        .collect();
    let state = PressureChannelState::initialize(c.clone(), &rho, &u)?;
    let scale = c.density_kg_m3 * (c.spacing_m / c.timestep_s).powi(2) / 3.;
    let mut pairs = Vec::new();
    for i in 0..70 {
        pairs.push((0.04 * (i as f64 * 0.09).sin() / scale) as f32);
        pairs.push((-0.025 * (i as f64 * 0.07).cos() / scale) as f32);
    }
    fs::create_dir(out)?;
    save(&out.join("initial.f32"), state.shifted_populations())?;
    save(&out.join("schedule.f32"), &pairs)?;
    serde_json::to_writer_pretty(
        File::create(out.join("report.json"))?,
        &json!({"dimensions":[8,6,5],"timestep_s":c.timestep_s,"spacing_m":c.spacing_m,"steps":70,"clinical_acceptance":false}),
    )?;
    Ok(())
}
fn run(
    input: &Path,
    schedule: &Path,
    dims: [usize; 3],
    dt: f64,
    steps: usize,
    backend: &str,
    out: &Path,
) -> Result<(), Box<dyn std::error::Error>> {
    let start = Instant::now();
    let mut c = config(dims, dt);
    if dims[0] == dims[1] && dims[1] == dims[2] {
        c.spacing_m = 0.004 / dims[0] as f64;
    }
    let cells = c.cells()?;
    let g = read_f32(input, cells * Q * 4)?;
    let pairs = read_f32(schedule, steps * 8)?;
    let scale = c.density_kg_m3 * (c.spacing_m / c.timestep_s).powi(2) / 3.;
    let samples: Vec<_> = pairs
        .as_chunks::<2>()
        .0
        .iter()
        .map(|p| PressureSample {
            inlet_pa: f64::from(p[0]) * scale,
            outlet_pa: f64::from(p[1]) * scale,
        })
        .collect();
    let state = PressureChannelState::from_shifted(c, g.clone(), 0)?.with_collision_mode(
        if backend.ends_with("-corrected") {
            CollisionMode::RestMassCorrection
        } else {
            CollisionMode::Legacy
        },
    );
    let before = state.shifted_populations().to_vec();
    let (trial, identity, timing): (
        hemo_solver_3d::pressure_channel::PressureChannelTrial,
        Value,
        Value,
    ) = match backend {
        "cpu" | "cpu-corrected" => {
            let solve = Instant::now();
            let t = state
                .trial_cpu(&samples, || false)
                .map_err(|e| format!("CPU: {e}"))?;
            (
                t,
                json!({"kind":"CPU","threads":4}),
                json!({"solve_s":solve.elapsed().as_secs_f64()}),
            )
        }
        "vulkan" | "vulkan-corrected" => {
            let setup = Instant::now();
            let gpu = PressureChannelGpu::new_vulkan()?;
            let setup_s = setup.elapsed().as_secs_f64();
            let id = gpu.identity().clone();
            let (t, timing) = gpu
                .trial(&state, &samples, || false)
                .map_err(|e| format!("GPU: {e}"))?;
            (
                t,
                json!({"kind":"hardware GPU","name":id.name,"api":id.backend,"device_type":id.device_type,"vendor":id.vendor,"device":id.device,
                "driver":id.driver,"driver_info":id.driver_info,"timestamp_queries":id.timestamp_queries}),
                json!({"solver_setup_s":setup_s,"input_setup_s":timing.input_setup_seconds,"solve_s":timing.solve_seconds,
               "readback_s":timing.readback_seconds,"device_s":timing.device_seconds,"allocated_gpu_buffer_bytes":timing.allocated_buffer_bytes,"chunks":timing.chunks}),
            )
        }
        _ => return Err("unsupported backend".into()),
    };
    if state.shifted_populations() != before {
        return Err("committed state mutated".into());
    }
    let diag = trial.diagnostics().clone();
    let state = trial.commit(ChannelAcceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_balance_residual: 1e-8,
    })?;
    fs::create_dir(out)?;
    save(&out.join("initial.f32"), &g)?;
    save(&out.join("schedule.f32"), &pairs)?;
    save(&out.join("final.f32"), state.shifted_populations())?;
    let x:Vec<_>=diag.exchanges.iter().map(|e|json!({"end_time_s":e.end_time_s,"inlet_outward_mass_kg":e.inlet_outward_mass_kg,"outlet_outward_mass_kg":e.outlet_outward_mass_kg,
        "inlet_outward_nominal_m3_s":e.inlet_outward_nominal_m3_s,"outlet_outward_nominal_m3_s":e.outlet_outward_nominal_m3_s,"collision_mass_change_kg":e.collision_mass_change_kg})).collect();
    let report = json!({"schema":"pressure-channel-gpu-replay-v1","dimensions":dims,"steps":state.steps(),"time_s":state.time_s(),"spacing_m":state.config().spacing_m,
       "timestep_s":state.config().timestep_s,"density_scale_kg_m3":state.config().density_kg_m3,"initial_interior_mass_kg":diag.initial_interior_mass_kg,
       "final_interior_mass_kg":diag.final_interior_mass_kg,"mass_balance_residual_kg":diag.mass_balance_residual_kg,
       "maximum_mach":diag.maximum_mach,"exchanges":x,"backend":identity,"collision_mode":format!("{:?}",state.collision_mode()),"timing":timing,"total_wall_s":start.elapsed().as_secs_f64(),"clinical_acceptance":false});
    serde_json::to_writer_pretty(File::create(out.join("report.json"))?, &report)?;
    Ok(())
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().collect();
    if a.len() == 3 && a[1] == "generate" {
        return generate(Path::new(&a[2]));
    }
    if a.len() != 10 {
        return Err("usage: pressure_channel_gpu_replay INPUT SCHEDULE NX NY NZ DT STEPS cpu|vulkan OUTPUT | generate OUTPUT".into());
    }
    run(
        Path::new(&a[1]),
        Path::new(&a[2]),
        [a[3].parse()?, a[4].parse()?, a[5].parse()?],
        a[6].parse()?,
        a[7].parse()?,
        &a[8],
        Path::new(&a[9]),
    )
}
