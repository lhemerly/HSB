//! Matched replay of archived synthetic pressure domains with collision correction.
use hemo_solver_3d::{
    Config, Q,
    voxel::{
        CollisionMode,
        sparse::{
            SparseDomain, SparseState,
            pressure::{
                Acceptance, BoundaryNode, PortPressure, PressureDomain, PressureState,
                gpu::PressureGpu,
            },
        },
    },
};
use serde_json::{Value, json};
use std::{
    error::Error,
    fs::{self, File, OpenOptions},
    io::{BufWriter, Read, Write},
    path::Path,
};

fn read(path: &Path) -> Result<Vec<u8>, Box<dyn Error>> {
    let mut bytes = Vec::new();
    File::open(path)?
        .take(100 * 1024 * 1024 + 1)
        .read_to_end(&mut bytes)?;
    if bytes.len() > 100 * 1024 * 1024 {
        return Err("input limit".into());
    }
    Ok(bytes)
}
fn u32_values(path: &Path) -> Result<Vec<u32>, Box<dyn Error>> {
    let bytes = read(path)?;
    if bytes.len() % 4 != 0 {
        return Err("u32 length".into());
    }
    Ok(bytes
        .chunks_exact(4)
        .map(|b| u32::from_le_bytes(b.try_into().unwrap()))
        .collect())
}
fn f32_values(path: &Path) -> Result<Vec<f32>, Box<dyn Error>> {
    let bytes = read(path)?;
    if bytes.len() % 4 != 0 {
        return Err("f32 length".into());
    }
    Ok(bytes
        .chunks_exact(4)
        .map(|b| f32::from_le_bytes(b.try_into().unwrap()))
        .collect())
}
fn save(path: &Path, values: &[f32]) -> Result<(), Box<dyn Error>> {
    let mut f = BufWriter::new(OpenOptions::new().create_new(true).write(true).open(path)?);
    for x in values {
        f.write_all(&x.to_le_bytes())?;
    }
    f.flush()?;
    Ok(())
}
fn advance(
    state: &PressureState,
    schedule: &[Vec<PortPressure>],
    gpu: Option<&PressureGpu>,
) -> Result<(PressureState, Value), Box<dyn Error>> {
    let (trial, timing) = if let Some(gpu) = gpu {
        let (trial, timing) = gpu.trial(state, schedule, || false)?;
        (trial, Some(timing))
    } else {
        (state.trial_cpu(schedule, || false)?, None)
    };
    let diag = trial.diagnostics().clone();
    let result = trial.commit(Acceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_balance_residual: 1e-8,
    })?;
    let exchanges:Vec<_>=diag.exchanges.iter().map(|e|json!({"end_time_s":e.end_time_s,"ports":e.ports.iter().map(|p|json!({"port_id":p.port_id,"outward_mass_kg":p.outward_mass_kg})).collect::<Vec<_>>(),"collision_mass_change_kg":e.collision_mass_change_kg})).collect();
    let timing=timing.map(|t|json!({"setup_s":t.input_setup_seconds,"solve_s":t.solve_seconds,"readback_s":t.readback_seconds,"device_s":t.device_seconds,"allocated_buffer_bytes":t.allocated_buffer_bytes}));
    Ok((
        result,
        json!({"initial_interior_mass_kg":diag.initial_interior_mass_kg,"final_interior_mass_kg":diag.final_interior_mass_kg,"mass_balance_residual_kg":diag.mass_balance_residual_kg,"maximum_mach":diag.maximum_mach,"exchanges":exchanges,"gpu":timing}),
    ))
}
fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 3 {
        return Err("usage: pressure_rest_correction_replay ARCHIVE cpu|vulkan NEW_DIR".into());
    }
    let input = Path::new(&args[0]);
    let backend = args[1].to_str().ok_or("backend")?;
    let output = Path::new(&args[2]);
    if !["cpu", "vulkan"].contains(&backend) {
        return Err("backend".into());
    }
    let mut r: Value = serde_json::from_slice(&read(&input.join("report.json"))?)?;
    let dims = r["dimensions"].as_array().ok_or("dimensions")?;
    if dims.len() != 3 {
        return Err("dimensions".into());
    }
    let dimension = |i: usize| -> Result<usize, Box<dyn Error>> {
        Ok(usize::try_from(dims[i].as_u64().ok_or("dimension")?)?)
    };
    let number = |k: &str| -> Result<f64, Box<dyn Error>> {
        Ok(r[k]
            .as_f64()
            .filter(|x| x.is_finite())
            .ok_or("numeric input")?)
    };
    let cfg = Config {
        dimensions: [dimension(0)?, dimension(1)?, dimension(2)?],
        spacing_m: number("spacing_m")?,
        timestep_s: number("timestep_s")?,
        density_kg_m3: number("density_kg_m3")?,
        dynamic_viscosity_pa_s: number("viscosity_pa_s")?,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let mask = read(&input.join("mask.u8"))?;
    let base = SparseDomain::new(cfg, &mask, None, || false)?;
    if base.dense_indices() != u32_values(&input.join("indices.u32"))?
        || base.pull_sources() != u32_values(&input.join("sources.u32"))?
    {
        return Err("archive topology mismatch".into());
    }
    let data = u32_values(&input.join("nodes.u32"))?;
    if data.len() % 3 != 0 {
        return Err("node length".into());
    }
    let nodes: Vec<_> = data
        .chunks_exact(3)
        .map(|x| BoundaryNode {
            dense_index: x[0],
            adjacent_interior_dense_index: x[1],
            port_id: x[2],
        })
        .collect();
    let bytes = read(&input.join("fractions.f64"))?;
    if bytes.len() != nodes.len() * 16 {
        return Err("fraction length".into());
    }
    let fractions: Vec<_> = bytes
        .chunks_exact(16)
        .map(|x| f64::from_le_bytes(x[8..16].try_into().unwrap()))
        .collect();
    let pressures: Vec<_> = r["pressure_pa"]
        .as_array()
        .ok_or("pressures")?
        .iter()
        .map(|x| x.as_f64().ok_or("pressure"))
        .collect::<Result<_, _>>()?;
    let ports: Vec<_> = r["ports"]
        .as_array()
        .ok_or("ports")?
        .iter()
        .map(|x| x.as_u64().and_then(|x| u32::try_from(x).ok()).ok_or("port"))
        .collect::<Result<_, _>>()?;
    if ports.len() != 2 || pressures.len() != 2 {
        return Err("pressure schedule".into());
    }
    let steps = usize::try_from(r["steps"].as_u64().ok_or("steps")?)?;
    if ![363, 726, 1452].contains(&steps) {
        return Err("undeclared step count".into());
    }
    let domain = PressureDomain::new_with_experimental_fractions(
        base.clone(),
        &nodes,
        &ports,
        &fractions,
        || false,
    )?;
    let initial = f32_values(&input.join("initial.f32"))?;
    if initial.len() != base.fluid_cells() * Q {
        return Err("population length".into());
    }
    let state = PressureState::new(
        domain,
        SparseState::from_shifted(base, initial, 0)?
            .with_collision_mode(CollisionMode::RestMassCorrection),
    )?;
    let gpu = if backend == "vulkan" {
        Some(PressureGpu::new_vulkan()?)
    } else {
        None
    };
    let identity=gpu.as_ref().map(|g|{let x=g.identity();json!({"name":x.name,"backend":x.backend,"device_type":x.device_type,"driver":x.driver,"driver_info":x.driver_info,"timestamp_queries":x.timestamp_queries})});
    let row: Vec<_> = ports
        .iter()
        .zip(pressures)
        .map(|(&port_id, gauge_pa)| PortPressure { port_id, gauge_pa })
        .collect();
    let schedule = vec![row; steps];
    let (one, one_r) = advance(&state, &schedule[..1], gpu.as_ref())?;
    let (two, two_r) = advance(&one, &schedule[1..2], gpu.as_ref())?;
    let (final_state, full_r) = advance(&state, &schedule, gpu.as_ref())?;
    fs::create_dir(output)?;
    for (name, state) in [("one", &one), ("two", &two), ("final", &final_state)] {
        save(
            &output.join(format!("{name}.f32")),
            state.sparse().shifted_populations(),
        )?;
    }
    let mut f = BufWriter::new(
        OpenOptions::new()
            .create_new(true)
            .write(true)
            .open(output.join("fields.f64"))?,
    );
    for value in final_state.sparse().fields()? {
        f.write_all(&value.density_kg_m3.to_le_bytes())?;
        for v in value.velocity_m_s {
            f.write_all(&v.to_le_bytes())?;
        }
    }
    f.flush()?;
    r["backend"] = json!(backend);
    r["mode"] = json!("rest_mass_correction");
    r["identity"] = identity.unwrap_or(Value::Null);
    r["one"] = one_r;
    r["two"] = two_r;
    r["full"] = full_r;
    let mut f = BufWriter::new(
        OpenOptions::new()
            .create_new(true)
            .write(true)
            .open(output.join("report.json"))?,
    );
    serde_json::to_writer_pretty(&mut f, &r)?;
    f.write_all(b"\n")?;
    f.flush()?;
    println!("corrected replay completed");
    Ok(())
}
