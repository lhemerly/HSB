//! Previously observed periodic Beltrami cases, legacy vs rest correction.
#[cfg(feature = "gpu")]
use hemo_solver_3d::voxel::gpu::VoxelGpu;
use hemo_solver_3d::{
    Acceptance, Config, Q,
    voxel::{CollisionMode, Domain, VoxelState},
};
use serde_json::{Value, json};
use std::{
    fs::{self, OpenOptions},
    io::{BufWriter, Write},
    path::Path,
    time::Instant,
};
fn save_f32(path: &Path, v: &[f32]) -> std::io::Result<()> {
    let mut f = BufWriter::new(OpenOptions::new().create_new(true).write(true).open(path)?);
    for x in v {
        f.write_all(&x.to_le_bytes())?;
    }
    f.flush()
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().skip(1).collect();
    if a.len() != 7 {
        return Err(
            "usage: voxel_correction_beltrami INPUT N TOTAL STEPS cpu|vulkan legacy|corrected OUT"
                .into(),
        );
    }
    let n: usize = a[1].parse()?;
    let total: usize = a[2].parse()?;
    let steps: usize = a[3].parse()?;
    let backend = &a[4];
    if ![(8, 23), (16, 91), (32, 363), (16, 182), (16, 364)].contains(&(n, total))
        || !(steps == 1 || steps == total)
        || !["cpu", "vulkan"].contains(&backend.as_str())
    {
        return Err("undeclared case".into());
    }
    let mode = match a[5].as_str() {
        "legacy" => CollisionMode::Legacy,
        "corrected" => CollisionMode::RestMassCorrection,
        _ => return Err("mode".into()),
    };
    let dir = Path::new(&a[6]);
    fs::create_dir(dir)?;
    let begin = Instant::now();
    let bytes = fs::read(&a[0])?;
    if bytes.len() != n * n * n * Q * 4 {
        return Err("input length".into());
    }
    let values: Vec<f32> = bytes
        .chunks_exact(4)
        .map(|v| f32::from_le_bytes(v.try_into().unwrap()))
        .collect();
    let cfg = Config {
        dimensions: [n; 3],
        spacing_m: 0.004 / n as f64,
        timestep_s: 0.05 / total as f64,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let state = VoxelState::from_lattice_populations(
        Domain::new(cfg.clone(), vec![1; n * n * n])?,
        values,
        0,
    )?
    .with_collision_mode(mode);
    save_f32(
        &dir.join("initial-shifted.f32"),
        state.shifted_populations(),
    )?;
    let run = Instant::now();
    let (trial, hardware, timing): (hemo_solver_3d::voxel::VoxelTrial, Value, Value) = if backend
        == "cpu"
    {
        (
            state.trial_cpu(steps, || false)?,
            json!(null),
            json!({"trial_wall_seconds":run.elapsed().as_secs_f64()}),
        )
    } else {
        #[cfg(feature = "gpu")]
        {
            let gpu = VoxelGpu::new_vulkan()?;
            let id = gpu.identity().clone();
            let (trial, t) = gpu.trial(&state, steps, || false)?;
            (
                trial,
                json!({"name":id.name,"backend":id.backend,"device_type":id.device_type,"vendor":id.vendor,"device":id.device,"driver":id.driver,"driver_info":id.driver_info,"timestamp_queries":id.timestamp_queries}),
                json!({"input_setup_seconds":t.input_setup_seconds,"solve_seconds":t.solve_seconds,"readback_seconds":t.readback_seconds,"device_seconds":t.device_seconds,"allocated_buffer_bytes":t.allocated_buffer_bytes,"chunks":t.chunks,"trial_wall_seconds":run.elapsed().as_secs_f64()}),
            )
        }
        #[cfg(not(feature = "gpu"))]
        {
            return Err("vulkan feature not compiled".into());
        }
    };
    let diag = *trial.diagnostics();
    let result = trial.state();
    save_f32(&dir.join("final-shifted.f32"), result.shifted_populations())?;
    let mut rho = BufWriter::new(
        OpenOptions::new()
            .create_new(true)
            .write(true)
            .open(dir.join("density.f64"))?,
    );
    let mut u = BufWriter::new(
        OpenOptions::new()
            .create_new(true)
            .write(true)
            .open(dir.join("velocity.f64"))?,
    );
    for c in result.fields()? {
        let f = c.ok_or("unexpected solid")?;
        rho.write_all(&f.density_kg_m3.to_le_bytes())?;
        for v in f.velocity_m_s {
            u.write_all(&v.to_le_bytes())?;
        }
    }
    rho.flush()?;
    u.flush()?;
    let committed = trial
        .commit(Acceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_drift: 0.002,
        })
        .is_ok();
    let report = json!({"schema":"voxel-correction-beltrami-v1","n":n,"total_steps":total,"steps":steps,"backend":backend,"mode":a[5],"spacing_m":cfg.spacing_m,"timestep_s":cfg.timestep_s,"physical_time_s":steps as f64*cfg.timestep_s,"density_scale_kg_m3":cfg.density_kg_m3,"dynamic_viscosity_pa_s":cfg.dynamic_viscosity_pa_s,"maximum_mach":diag.maximum_mach,"initial_mass_lattice":diag.initial_mass_lattice,"final_mass_lattice":diag.final_mass_lattice,"commit_passed":committed,"timing":timing,"hardware":hardware,"total_seconds":begin.elapsed().as_secs_f64()});
    serde_json::to_writer_pretty(
        OpenOptions::new()
            .create_new(true)
            .write(true)
            .open(dir.join("report.json"))?,
        &report,
    )?;
    println!("{report}");
    if !committed {
        return Err("commit failed".into());
    }
    Ok(())
}
