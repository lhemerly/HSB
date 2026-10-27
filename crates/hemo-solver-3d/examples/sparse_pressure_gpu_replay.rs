//! Archived aligned pressure case replay through compact hardware Vulkan.
use hemo_solver_3d::{
    Config, Q,
    voxel::{
        CollisionMode,
        sparse::pressure::{Acceptance, PortPressure, PressureState, gpu::PressureGpu},
    },
};
use serde_json::{Value, json};
use std::{
    fs::{self, File, OpenOptions},
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};
#[path = "support/sparse_pressure_channel.rs"]
mod support;
fn read(p: &Path, limit: u64) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let mut b = Vec::new();
    File::open(p)?.take(limit + 1).read_to_end(&mut b)?;
    if b.len() as u64 > limit {
        return Err("input limit".into());
    }
    Ok(b)
}
fn save(p: &Path, v: &[f32]) -> Result<(), Box<dyn std::error::Error>> {
    let mut f = BufWriter::new(OpenOptions::new().write(true).create_new(true).open(p)?);
    for &x in v {
        f.write_all(&x.to_le_bytes())?;
    }
    f.flush()?;
    Ok(())
}
fn accept() -> Acceptance {
    Acceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_balance_residual: 1e-8,
    }
}
fn advance(
    gpu: &PressureGpu,
    state: &PressureState,
    schedule: &[Vec<PortPressure>],
) -> Result<(PressureState, Value), Box<dyn std::error::Error>> {
    let begin = Instant::now();
    let (trial, t) = gpu.trial(state, schedule, || false)?;
    let d = trial.diagnostics().clone();
    let result = trial.commit(accept())?;
    let exchanges:Vec<_>=d.exchanges.iter().map(|e|json!({"end_time_s":e.end_time_s,"inlet_outward_mass_kg":e.ports[0].outward_mass_kg,"outlet_outward_mass_kg":e.ports[1].outward_mass_kg,"collision_mass_change_kg":e.collision_mass_change_kg})).collect();
    Ok((
        result,
        json!({"initial_interior_mass_kg":d.initial_interior_mass_kg,"final_interior_mass_kg":d.final_interior_mass_kg,"mass_balance_residual_kg":d.mass_balance_residual_kg,"maximum_mach":d.maximum_mach,"exchanges":exchanges,"wall_s":begin.elapsed().as_secs_f64(),"gpu":{"setup_s":t.input_setup_seconds,"solve_s":t.solve_seconds,"readback_s":t.readback_seconds,"device_s":t.device_seconds,"allocated_buffer_bytes":t.allocated_buffer_bytes,"chunks":t.chunks,"chunk_capacity":t.chunk_capacity}}),
    ))
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 2 {
        return Err("usage: sparse_pressure_gpu_replay ARCHIVED_CASE NEW_OUTPUT_DIR".into());
    }
    let input = Path::new(&args[0]);
    let out = Path::new(&args[1]);
    fs::create_dir(out)?;
    let begin = Instant::now();
    let old: Value = serde_json::from_slice(&read(&input.join("report.json"), 10_000_000)?)?;
    let n = old["n"].as_u64().ok_or("n")? as usize;
    let total = old["total_steps"].as_u64().ok_or("total")? as usize;
    let steps = old["steps"].as_u64().ok_or("steps")? as usize;
    if ![
        (8, 91, 91),
        (16, 363, 363),
        (32, 1450, 1450),
        (16, 363, 182),
    ]
    .contains(&(n, total, steps))
    {
        return Err("undeclared case".into());
    }
    let raw = read(&input.join("initial.f32"), 10_000_000)?;
    if raw.len() != n * n * n * Q * 4 {
        return Err("initial length".into());
    }
    let initial = raw
        .chunks_exact(4)
        .map(|v| f32::from_le_bytes(v.try_into().expect("four")))
        .collect();
    let raw = read(&input.join("pressure_schedule.f32"), 100_000)?;
    if raw.len() != steps * 4 {
        return Err("schedule length".into());
    }
    let ds: Vec<f32> = raw
        .chunks_exact(4)
        .map(|v| f32::from_le_bytes(v.try_into().expect("four")))
        .collect();
    let cfg = Config {
        dimensions: [n; 3],
        spacing_m: 0.004 / n as f64,
        timestep_s: 0.2 / total as f64,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: true,
    };
    let scale = cfg.density_kg_m3 * (cfg.spacing_m / cfg.timestep_s).powi(2) / 3.;
    let schedule: Vec<_> = ds
        .iter()
        .map(|&d| {
            vec![
                PortPressure {
                    port_id: 1,
                    gauge_pa: f64::from(d) * scale,
                },
                PortPressure {
                    port_id: 2,
                    gauge_pa: -f64::from(d) * scale,
                },
            ]
        })
        .collect();
    let initial = support::build(cfg.clone(), initial, 0, CollisionMode::Legacy)?;
    let gpu = PressureGpu::new_vulkan()?;
    let id = gpu.identity();
    let identity = json!({"name":id.name,"backend":id.backend,"device_type":id.device_type,"vendor":id.vendor,"device":id.device,"driver":id.driver,"driver_info":id.driver_info,"timestamp_queries":id.timestamp_queries});
    let (full, full_report) = advance(&gpu, &initial, &schedule)?;
    let (prefix, _) = advance(&gpu, &initial, &schedule[..3])?;
    let (split, _) = advance(&gpu, &prefix, &schedule[3..])?;
    if full.sparse().shifted_populations() != split.sparse().shifted_populations() {
        return Err("split mismatch".into());
    }
    save(&out.join("full.f32"), full.sparse().shifted_populations())?;
    save(&out.join("split.f32"), split.sparse().shifted_populations())?;
    let selected = [0, steps / 2, steps - 1];
    let mut cursor = 0usize;
    let mut replay = initial.clone();
    let mut selected_reports = Vec::new();
    for &s in &selected {
        if cursor < s {
            replay = advance(&gpu, &replay, &schedule[cursor..s])?.0;
        }
        save(
            &out.join(format!("step-{s}-before.f32")),
            replay.sparse().shifted_populations(),
        )?;
        let (after, diagnostic) = advance(&gpu, &replay, &schedule[s..s + 1])?;
        save(
            &out.join(format!("step-{s}-after.f32")),
            after.sparse().shifted_populations(),
        )?;
        selected_reports.push(json!({"step":s,"trial":diagnostic}));
        replay = after;
        cursor = s + 1;
    }
    if replay.sparse().shifted_populations() != full.sparse().shifted_populations() {
        return Err("sample replay mismatch".into());
    }
    let report = json!({"schema":"sparse-pressure-gpu-replay-v1","n":n,"total_steps":total,"steps":steps,"spacing_m":cfg.spacing_m,"timestep_s":cfg.timestep_s,"density_kg_m3":cfg.density_kg_m3,"viscosity_pa_s":cfg.dynamic_viscosity_pa_s,"identity":identity,"full":full_report,"split_equal":true,"selected":selected_reports,"wall_s":begin.elapsed().as_secs_f64()});
    serde_json::to_writer_pretty(
        BufWriter::new(
            OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(out.join("report.json"))?,
        ),
        &report,
    )?;
    println!("n={n} steps={steps} split=exact");
    Ok(())
}
