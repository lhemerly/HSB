//! Fixed nonuniform three-port compact-pressure CPU/Vulkan preflight.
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
use serde_json::json;
use std::{
    fs::{self, OpenOptions},
    io::{BufWriter, Write},
    path::Path,
    time::Instant,
};
fn writer(p: &Path) -> Result<BufWriter<std::fs::File>, std::io::Error> {
    Ok(BufWriter::new(
        OpenOptions::new().write(true).create_new(true).open(p)?,
    ))
}
fn u32s(p: &Path, x: &[u32]) -> Result<(), Box<dyn std::error::Error>> {
    let mut f = writer(p)?;
    for &v in x {
        f.write_all(&v.to_le_bytes())?
    }
    f.flush()?;
    Ok(())
}
fn f32s(p: &Path, x: &[f32]) -> Result<(), Box<dyn std::error::Error>> {
    let mut f = writer(p)?;
    for &v in x {
        f.write_all(&v.to_le_bytes())?
    }
    f.flush()?;
    Ok(())
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 3 {
        return Err(
            "usage: sparse_pressure_gpu_preflight cpu|vulkan legacy|corrected NEW_OUTPUT_DIR"
                .into(),
        );
    }
    let backend = args[0].to_str().ok_or("backend")?;
    let mode = args[1].to_str().ok_or("mode")?;
    if !["cpu", "vulkan"].contains(&backend) || !["legacy", "corrected"].contains(&mode) {
        return Err("backend or mode".into());
    }
    let out = Path::new(&args[2]);
    fs::create_dir(out)?;
    let begin = Instant::now();
    let cfg = Config {
        dimensions: [6, 6, 5],
        spacing_m: 0.0005,
        timestep_s: 0.2 / 91.,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let at = |x: usize, y: usize, z: usize| (z * 6 + y) * 6 + x;
    let mut mask = vec![0u8; 180];
    let mut nodes = Vec::new();
    for z in 1..4 {
        for y in 1..5 {
            for x in 1..5 {
                mask[at(x, y, z)] = 1;
            }
            for &(x, inside, port) in &[(0, 1, 3), (5, 4, 7)] {
                let i = at(x, y, z);
                mask[i] = 1;
                nodes.push(BoundaryNode {
                    dense_index: i as u32,
                    adjacent_interior_dense_index: at(inside, y, z) as u32,
                    port_id: port,
                });
            }
        }
        for x in 1..5 {
            let i = at(x, 0, z);
            mask[i] = 1;
            nodes.push(BoundaryNode {
                dense_index: i as u32,
                adjacent_interior_dense_index: at(x, 1, z) as u32,
                port_id: 42,
            });
        }
    }
    let base = SparseDomain::new(cfg.clone(), &mask, None, || false)?;
    let domain = PressureDomain::new(base.clone(), &nodes, &[3, 7, 42], || false)?;
    let seed = (0..base.fluid_cells() * Q)
        .map(|i| ((i * 37 % 101) as f32 - 50.) * 0.000001)
        .collect();
    let mode_value = if mode == "legacy" {
        CollisionMode::Legacy
    } else {
        CollisionMode::RestMassCorrection
    };
    let state = PressureState::new(
        domain,
        SparseState::from_shifted(base, seed, 0)?.with_collision_mode(mode_value),
    )?;
    let mut f = writer(&out.join("mask.u8"))?;
    f.write_all(&mask)?;
    f.flush()?;
    let mut node_data = Vec::new();
    for x in &nodes {
        node_data.extend([x.dense_index, x.adjacent_interior_dense_index, x.port_id]);
    }
    u32s(&out.join("nodes.u32"), &node_data)?;
    u32s(
        &out.join("indices.u32"),
        state.sparse().domain().dense_indices(),
    )?;
    u32s(
        &out.join("sources.u32"),
        state.sparse().domain().pull_sources(),
    )?;
    f32s(
        &out.join("initial.f32"),
        state.sparse().shifted_populations(),
    )?;
    let row = vec![
        PortPressure {
            port_id: 3,
            gauge_pa: 0.1,
        },
        PortPressure {
            port_id: 7,
            gauge_pa: -0.1,
        },
        PortPressure {
            port_id: 42,
            gauge_pa: 0.02,
        },
    ];
    let acceptance = Acceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_balance_residual: 1e-8,
    };
    let gpu = if backend == "vulkan" {
        Some(PressureGpu::new_vulkan()?)
    } else {
        None
    };
    let identity=gpu.as_ref().map(|g|{let i=g.identity();json!({"name":i.name,"backend":i.backend,"device_type":i.device_type,"vendor":i.vendor,"device":i.device,"driver":i.driver,"driver_info":i.driver_info,"timestamp_queries":i.timestamp_queries})});
    let (trial, timing) = if let Some(g) = &gpu {
        let (t, timing) = g.trial(&state, std::slice::from_ref(&row), || false)?;
        (t, Some(timing))
    } else {
        (state.trial_cpu(std::slice::from_ref(&row), || false)?, None)
    };
    let diag = trial.diagnostics().clone();
    let next = trial.commit(acceptance)?;
    f32s(&out.join("one.f32"), next.sparse().shifted_populations())?;
    let report = json!({"schema":"sparse-pressure-gpu-preflight-v1","backend":backend,"mode":mode,"dimensions":cfg.dimensions,"spacing_m":cfg.spacing_m,"timestep_s":cfg.timestep_s,"density_kg_m3":cfg.density_kg_m3,"viscosity_pa_s":cfg.dynamic_viscosity_pa_s,"pressure_pa":[0.1,-0.1,0.02],"ports":[3,7,42],"fluid_cells":state.sparse().domain().fluid_cells(),"identity":identity,"initial_interior_mass_kg":diag.initial_interior_mass_kg,"final_interior_mass_kg":diag.final_interior_mass_kg,"residual_kg":diag.mass_balance_residual_kg,"maximum_mach":diag.maximum_mach,"exchange":{"ports":diag.exchanges[0].ports.iter().map(|p|json!({"port_id":p.port_id,"outward_mass_kg":p.outward_mass_kg})).collect::<Vec<_>>(),"collision_mass_change_kg":diag.exchanges[0].collision_mass_change_kg},"gpu":timing.map(|t|json!({"setup_s":t.input_setup_seconds,"solve_s":t.solve_seconds,"readback_s":t.readback_seconds,"device_s":t.device_seconds,"allocated_buffer_bytes":t.allocated_buffer_bytes,"chunks":t.chunks,"chunk_capacity":t.chunk_capacity})),"wall_s":begin.elapsed().as_secs_f64()});
    serde_json::to_writer_pretty(writer(&out.join("report.json"))?, &report)?;
    println!("{backend} {mode} completed");
    Ok(())
}
