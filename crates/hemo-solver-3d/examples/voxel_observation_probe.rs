//! Synthetic saved-state observation probe; does not commit the trial.
#[cfg(feature = "gpu")]
use hemo_solver_3d::voxel::gpu::VoxelGpu;
use hemo_solver_3d::{
    Config, Q,
    voxel::{
        Domain, VoxelState,
        observe::{Axis, Normal, PressureGauge},
    },
};
use serde_json::{Value, json};
use std::{
    fs::{self, File},
    io::{BufWriter, Read, Write},
    path::Path,
};

fn read_exact(path: &Path, length: usize) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let mut data = Vec::new();
    File::open(path)?
        .take((length + 1) as u64)
        .read_to_end(&mut data)?;
    if data.len() != length {
        return Err("fixture length".into());
    }
    Ok(data)
}
fn write_f32(path: &Path, values: &[f32]) -> std::io::Result<()> {
    let mut f = BufWriter::new(File::options().write(true).create_new(true).open(path)?);
    for v in values {
        f.write_all(&v.to_le_bytes())?;
    }
    f.flush()
}
fn observations(
    state: &VoxelState,
    out: &Path,
    tag: &str,
) -> Result<Value, Box<dyn std::error::Error>> {
    let mut gauges = Vec::new();
    for (name, gauge) in [
        ("mean", PressureGauge::MeanFluid),
        ("fixed", PressureGauge::ReferenceDensityKgM3(1059.)),
    ] {
        let field = state.pressure(gauge)?;
        let mut f = BufWriter::new(
            File::options()
                .write(true)
                .create_new(true)
                .open(out.join(format!("{tag}-{name}.f64")))?,
        );
        for value in field.values_pa {
            f.write_all(&value.unwrap_or(0.).to_le_bytes())?;
        }
        f.flush()?;
        gauges.push(json!({"name":name,"reference_density_kg_m3":field.reference_density_kg_m3}));
    }
    let mut planes = Vec::new();
    for (axis, name, dim) in [(Axis::X, "x", 0), (Axis::Y, "y", 1), (Axis::Z, "z", 2)] {
        for layer in 0..state.domain().config().dimensions[dim] {
            for (normal, direction) in [
                (Normal::Positive, "positive"),
                (Normal::Negative, "negative"),
            ] {
                let p = state.plane_transfer(axis, layer, normal)?;
                planes.push(json!({"axis":name,"layer":layer,"normal":direction,"time_s":p.time_s,
                    "forward_open":p.forward_open_links,"reverse_open":p.reverse_open_links,
                    "forward_blocked":p.forward_blocked_links,"reverse_blocked":p.reverse_blocked_links,
                    "mass_kg":p.mass_kg,"mass_rate_kg_s":p.mass_rate_kg_s,"nominal_volume_rate_m3_s":p.nominal_volume_rate_m3_s}));
            }
        }
    }
    Ok(json!({"time_s":state.time_s(),"gauges":gauges,"planes":planes}))
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 5 {
        return Err("usage: voxel_observation_probe CASE INPUT_DIR BACKEND OUTPUT_DIR".into());
    }
    let (n, total, time, saved_steps, force) = match args[1].as_str() {
        "irregular" => (8, 91, 0.2, 1, 100. / 1060.),
        "taylor" => (16, 91, 0.05, 91, 0.),
        "tube" => (24, 245, 0.06, 245, 100. / 1060.),
        _ => return Err("unknown case".into()),
    };
    let input = Path::new(&args[2]);
    let out = Path::new(&args[4]);
    let raw = read_exact(&input.join("shifted.f32"), n * n * n * Q * 4)?;
    let shifted = raw
        .as_chunks::<4>()
        .0
        .iter()
        .map(|b| f32::from_le_bytes(*b))
        .collect();
    let mask = read_exact(&input.join("mask.u8"), n * n * n)?;
    let cfg = Config {
        dimensions: [n, n, n],
        spacing_m: 0.004 / n as f64,
        timestep_s: time / total as f64,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: force,
        wall_y: false,
    };
    let state = VoxelState::from_shifted(Domain::new(cfg, mask.clone())?, shifted, saved_steps)?;
    let (trial, device) = match args[3].as_str() {
        "cpu" => (
            state.trial_cpu(1, || false)?,
            json!({"kind":"cpu","allocated_gpu_buffer_bytes":0}),
        ),
        "vulkan" => {
            #[cfg(not(feature = "gpu"))]
            {
                return Err("GPU feature disabled".into());
            }
            #[cfg(feature = "gpu")]
            {
                let gpu = VoxelGpu::new_vulkan()?;
                let id = gpu.identity();
                let (trial, t) = gpu.trial(&state, 1, || false)?;
                (
                    trial,
                    json!({"kind":"vulkan","name":id.name,"backend":id.backend,"device_type":id.device_type,
                    "vendor":id.vendor,"device":id.device,"allocated_gpu_buffer_bytes":t.allocated_buffer_bytes,
                    "device_s":t.device_seconds,"solve_s":t.solve_seconds}),
                )
            }
        }
        _ => return Err("unknown backend".into()),
    };
    fs::create_dir(out)?;
    fs::write(out.join("mask.u8"), &mask)?;
    write_f32(&out.join("before.f32"), state.shifted_populations())?;
    write_f32(&out.join("after.f32"), trial.state().shifted_populations())?;
    let before = observations(&state, out, "before")?;
    let after = observations(trial.state(), out, "after")?;
    let report = json!({"case":args[1],"backend":args[3],"device":device,"before":before,"after":after,
        "spacing_m":0.004/n as f64,"timestep_s":time/total as f64,"density_kg_m3":1060.,"n":n});
    fs::write(out.join("report.json"), serde_json::to_vec_pretty(&report)?)?;
    Ok(())
}
