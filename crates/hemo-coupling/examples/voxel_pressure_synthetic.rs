//! Fixed scaled-cube mapped-port CPU/Vulkan software comparison.
use hemo_solver_3d::voxel::{
    CollisionMode,
    sparse::{
        SparseState,
        pressure::{Acceptance, PortPressure, PressureState, gpu::PressureGpu},
    },
};
use serde_json::{Value, json};
use std::{
    fs::{self, OpenOptions},
    io::{BufWriter, Write},
    path::Path,
    time::Instant,
};
#[path = "support/voxel_pressure_synthetic.rs"]
mod support;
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
fn advance(
    state: &PressureState,
    schedule: &[Vec<PortPressure>],
    gpu: Option<&PressureGpu>,
) -> Result<(PressureState, Value), Box<dyn std::error::Error>> {
    let begin = Instant::now();
    let (trial, timing) = if let Some(g) = gpu {
        let (t, x) = g.trial(state, schedule, || false)?;
        (t, Some(x))
    } else {
        (state.trial_cpu(schedule, || false)?, None)
    };
    let diag = trial.diagnostics().clone();
    let next = trial.commit(Acceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_balance_residual: 1e-8,
    })?;
    let exchanges:Vec<_>=diag.exchanges.iter().map(|e|json!({"end_time_s":e.end_time_s,"ports":e.ports.iter().map(|p|json!({"port_id":p.port_id,"outward_mass_kg":p.outward_mass_kg})).collect::<Vec<_>>(),"collision_mass_change_kg":e.collision_mass_change_kg})).collect();
    let timing=timing.map(|t|json!({"setup_s":t.input_setup_seconds,"solve_s":t.solve_seconds,"readback_s":t.readback_seconds,"device_s":t.device_seconds,"allocated_buffer_bytes":t.allocated_buffer_bytes,"chunks":t.chunks,"chunk_capacity":t.chunk_capacity}));
    Ok((
        next,
        json!({"initial_interior_mass_kg":diag.initial_interior_mass_kg,"final_interior_mass_kg":diag.final_interior_mass_kg,"mass_balance_residual_kg":diag.mass_balance_residual_kg,"maximum_mach":diag.maximum_mach,"exchanges":exchanges,"wall_s":begin.elapsed().as_secs_f64(),"gpu":timing}),
    ))
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 3 {
        return Err(
            "usage: voxel_pressure_synthetic cpu|vulkan legacy|corrected NEW_OUTPUT_DIR".into(),
        );
    }
    let backend = args[0].to_str().ok_or("backend")?;
    let mode = args[1].to_str().ok_or("mode")?;
    if !["cpu", "vulkan"].contains(&backend) || !["legacy", "corrected"].contains(&mode) {
        return Err("backend or mode".into());
    }
    let out = Path::new(&args[2]);
    fs::create_dir(out)?;
    let start = Instant::now();
    let (mapping, cfg) = support::fixture()?;
    let domain = mapping.pressure_domain.clone().ok_or("coverage")?;
    let mut f = writer(&out.join("mask.u8"))?;
    f.write_all(&mapping.augmented_mask)?;
    f.flush()?;
    u32s(&out.join("barriers.u32"), &mapping.blocked_links)?;
    let mut nodes = Vec::new();
    for n in &mapping.nodes {
        nodes.extend([n.dense_index, n.adjacent_interior_dense_index, n.port_id]);
    }
    u32s(&out.join("nodes.u32"), &nodes)?;
    let state =
        SparseState::at_rest(domain.base().clone())?.with_collision_mode(if mode == "legacy" {
            CollisionMode::Legacy
        } else {
            CollisionMode::RestMassCorrection
        });
    let state = PressureState::new(domain, state)?;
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
    let gpu = if backend == "vulkan" {
        Some(PressureGpu::new_vulkan()?)
    } else {
        None
    };
    let id=gpu.as_ref().map(|g|{let x=g.identity();json!({"name":x.name,"backend":x.backend,"device_type":x.device_type,"vendor":x.vendor,"device":x.device,"driver":x.driver,"driver_info":x.driver_info,"timestamp_queries":x.timestamp_queries})});
    let row = vec![
        PortPressure {
            port_id: 2,
            gauge_pa: 0.01,
        },
        PortPressure {
            port_id: 3,
            gauge_pa: -0.01,
        },
    ];
    let schedule = vec![row; 8];
    let (one, one_report) = advance(&state, &schedule[..1], gpu.as_ref())?;
    let (two, two_report) = advance(&one, &schedule[1..2], gpu.as_ref())?;
    let (full, full_report) = advance(&state, &schedule, gpu.as_ref())?;
    let (first, _) = advance(&state, &schedule[..3], gpu.as_ref())?;
    let (split, _) = advance(&first, &schedule[3..], gpu.as_ref())?;
    if full.sparse().shifted_populations() != split.sparse().shifted_populations() {
        return Err("split mismatch".into());
    }
    for (name, s) in [
        ("one", &one),
        ("two", &two),
        ("full", &full),
        ("split", &split),
    ] {
        f32s(
            &out.join(format!("{name}.f32")),
            s.sparse().shifted_populations(),
        )?;
    }
    let mut f = writer(&out.join("fields.f64"))?;
    for v in full.sparse().fields()? {
        f.write_all(&v.density_kg_m3.to_le_bytes())?;
        for x in v.velocity_m_s {
            f.write_all(&x.to_le_bytes())?;
        }
    }
    f.flush()?;
    let report = json!({"schema":"voxel-pressure-synthetic-v1","backend":backend,"mode":mode,"dimensions":cfg.dimensions,"spacing_m":cfg.spacing_m,"timestep_s":cfg.timestep_s,"density_kg_m3":cfg.density_kg_m3,"viscosity_pa_s":cfg.dynamic_viscosity_pa_s,"ports":[2,3],"pressure_pa":[0.01,-0.01],"fluid_cells":state.sparse().domain().fluid_cells(),"node_count":mapping.nodes.len(),"blocked_pairs":mapping.original_blocked_pairs,"identity":id,"one":one_report,"two":two_report,"full":full_report,"split_equal":true,"wall_s":start.elapsed().as_secs_f64()});
    serde_json::to_writer_pretty(writer(&out.join("report.json"))?, &report)?;
    println!("{backend} {mode} nodes={} completed", mapping.nodes.len());
    Ok(())
}
