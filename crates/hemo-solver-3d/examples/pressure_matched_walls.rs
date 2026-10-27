//! Matched pressure-ended channels with periodic or solid transverse walls.
use hemo_solver_3d::{
    Config, Q, WEIGHTS,
    voxel::sparse::{
        SparseDomain, SparseState,
        pressure::{
            Acceptance, BoundaryNode, PortPressure, PressureDomain, PressureState, gpu::PressureGpu,
        },
    },
};
use serde_json::{Value, json};
use std::{
    error::Error,
    fs::{self, OpenOptions},
    io::{BufWriter, Write},
    path::Path,
};

const H: f64 = 0.00025;
const LENGTH: f64 = 0.016;
const RHO: f64 = 1060.;
const MU: f64 = 0.004;
const GRADIENT: f64 = 100.;
const DURATION: f64 = 0.2;

fn f32s(p: &Path, data: &[f32]) -> Result<(), Box<dyn Error>> {
    let mut f = BufWriter::new(OpenOptions::new().create_new(true).write(true).open(p)?);
    for x in data {
        f.write_all(&x.to_le_bytes())?;
    }
    f.flush()?;
    Ok(())
}
fn u32s(p: &Path, data: &[u32]) -> Result<(), Box<dyn Error>> {
    let mut f = BufWriter::new(OpenOptions::new().create_new(true).write(true).open(p)?);
    for x in data {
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
    let (trial, timing) = if let Some(g) = gpu {
        let (trial, timing) = g.trial(state, schedule, || false)?;
        (trial, Some(timing))
    } else {
        (state.trial_cpu(schedule, || false)?, None)
    };
    let d = trial.diagnostics().clone();
    let next = trial.commit(Acceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_balance_residual: 1e-8,
    })?;
    let exchanges:Vec<_>=d.exchanges.iter().map(|e|json!({"end_time_s":e.end_time_s,"ports":e.ports.iter().map(|p|json!({"port_id":p.port_id,"outward_mass_kg":p.outward_mass_kg})).collect::<Vec<_>>(),"collision_mass_change_kg":e.collision_mass_change_kg})).collect();
    let timing=timing.map(|t|json!({"setup_s":t.input_setup_seconds,"solve_s":t.solve_seconds,"readback_s":t.readback_seconds,"device_s":t.device_seconds,"allocated_buffer_bytes":t.allocated_buffer_bytes}));
    Ok((
        next,
        json!({"initial_interior_mass_kg":d.initial_interior_mass_kg,"final_interior_mass_kg":d.final_interior_mass_kg,"mass_balance_residual_kg":d.mass_balance_residual_kg,"maximum_mach":d.maximum_mach,"exchanges":exchanges,"gpu":timing}),
    ))
}
fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 4 {
        return Err("usage: pressure_matched_walls periodic|wall 1|2|4 cpu|vulkan NEW_DIR".into());
    }
    let geometry = args[0].to_str().ok_or("geometry")?;
    let factor: usize = args[1].to_str().ok_or("factor")?.parse()?;
    let backend = args[2].to_str().ok_or("backend")?;
    if !["periodic", "wall"].contains(&geometry)
        || ![1, 2, 4].contains(&factor)
        || !["cpu", "vulkan"].contains(&backend)
    {
        return Err("undeclared configuration".into());
    }
    let output = Path::new(&args[3]);
    let dims = [66, if geometry == "wall" { 18 } else { 16 }, 4];
    let steps = 363 * factor;
    let dt = DURATION / steps as f64;
    let cfg = Config {
        dimensions: dims,
        spacing_m: H,
        timestep_s: dt,
        density_kg_m3: RHO,
        dynamic_viscosity_pa_s: MU,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let mut mask = vec![1u8; dims.iter().product()];
    if geometry == "wall" {
        for z in 0..dims[2] {
            for y in [0, dims[1] - 1] {
                for x in 0..dims[0] {
                    mask[(z * dims[1] + y) * dims[0] + x] = 0;
                }
            }
        }
    }
    let base = SparseDomain::new(cfg, &mask, None, || false)?;
    let mut nodes = Vec::new();
    for z in 0..dims[2] {
        for y in 0..dims[1] {
            if geometry == "wall" && (y == 0 || y == dims[1] - 1) {
                continue;
            }
            for (ghost, adjacent, port) in [(0, 1, 1), (65, 64, 2)] {
                nodes.push(BoundaryNode {
                    dense_index: ((z * dims[1] + y) * dims[0] + ghost) as u32,
                    adjacent_interior_dense_index: ((z * dims[1] + y) * dims[0] + adjacent) as u32,
                    port_id: port,
                });
            }
        }
    }
    let fractions = vec![0.5; nodes.len()];
    let domain = PressureDomain::new_with_experimental_fractions(
        base.clone(),
        &nodes,
        &[1, 2],
        &fractions,
        || false,
    )?;
    let scale = RHO * (H / dt).powi(2) / 3.;
    let mut seed = Vec::with_capacity(base.fluid_cells() * Q);
    for &i in base.dense_indices() {
        let x = (f64::from(i % dims[0] as u32) - 0.5) * H;
        let d = (GRADIENT * (LENGTH / 2. - x) / scale) as f32;
        for w in WEIGHTS {
            seed.push(w * d);
        }
    }
    let state = PressureState::new(domain, SparseState::from_shifted(base, seed, 0)?)?;
    let gpu = if backend == "vulkan" {
        Some(PressureGpu::new_vulkan()?)
    } else {
        None
    };
    let identity=gpu.as_ref().map(|g|{let x=g.identity();json!({"name":x.name,"backend":x.backend,"device_type":x.device_type,"driver":x.driver,"driver_info":x.driver_info,"timestamp_queries":x.timestamp_queries})});
    let row = vec![
        PortPressure {
            port_id: 1,
            gauge_pa: 0.8,
        },
        PortPressure {
            port_id: 2,
            gauge_pa: -0.8,
        },
    ];
    let schedule = vec![row; steps];
    let (one, one_r) = advance(&state, &schedule[..1], gpu.as_ref())?;
    let (two, two_r) = advance(&one, &schedule[1..2], gpu.as_ref())?;
    let (final_state, full_r) = advance(&state, &schedule, gpu.as_ref())?;
    fs::create_dir(output)?;
    let mut f = BufWriter::new(
        OpenOptions::new()
            .create_new(true)
            .write(true)
            .open(output.join("mask.u8"))?,
    );
    f.write_all(&mask)?;
    f.flush()?;
    let mut raw = Vec::new();
    for node in &nodes {
        raw.extend([
            node.dense_index,
            node.adjacent_interior_dense_index,
            node.port_id,
        ]);
    }
    u32s(&output.join("nodes.u32"), &raw)?;
    u32s(
        &output.join("indices.u32"),
        state.sparse().domain().dense_indices(),
    )?;
    u32s(
        &output.join("sources.u32"),
        state.sparse().domain().pull_sources(),
    )?;
    for (name, s) in [
        ("initial", &state),
        ("one", &one),
        ("two", &two),
        ("final", &final_state),
    ] {
        f32s(
            &output.join(format!("{name}.f32")),
            s.sparse().shifted_populations(),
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
    let report = json!({"schema":"pressure-matched-walls-v1","geometry":geometry,"backend":backend,"mode":"legacy","factor":factor,"dimensions":dims,"spacing_m":H,"timestep_s":dt,"density_kg_m3":RHO,"viscosity_pa_s":MU,"length_m":LENGTH,"gradient_pa_per_m":GRADIENT,"duration_s":DURATION,"steps":steps,"ports":[1,2],"pressure_pa":[0.8,-0.8],"cap_fraction":0.5,"fluid_cells":state.sparse().domain().fluid_cells(),"original_fluid_cells":64*16*4,"node_count":nodes.len(),"identity":identity,"one":one_r,"two":two_r,"full":full_r});
    let mut f = BufWriter::new(
        OpenOptions::new()
            .create_new(true)
            .write(true)
            .open(output.join("report.json"))?,
    );
    serde_json::to_writer_pretty(&mut f, &report)?;
    f.write_all(b"\n")?;
    f.flush()?;
    println!("matched pressure wall control completed");
    Ok(())
}
