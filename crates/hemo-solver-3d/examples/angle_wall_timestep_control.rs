//! Fixed-angle periodic-wall timestep/relaxation control.
use hemo_solver_3d::{
    Acceptance, Config, Q, WEIGHTS,
    voxel::sparse::{SparseDomain, SparseState, gpu::SparseVoxelGpu},
};
use serde_json::{Value, json};
use std::{
    fs::{self, OpenOptions},
    io::{BufWriter, Write},
    path::Path,
    time::Instant,
};
const H: f64 = 0.004;
const RHO: f64 = 1060.;
const MU: f64 = 0.004;
const GRAD: f64 = 100.;
const T: f64 = 0.2;
fn writer(p: &Path) -> Result<BufWriter<std::fs::File>, std::io::Error> {
    Ok(BufWriter::new(
        OpenOptions::new().write(true).create_new(true).open(p)?,
    ))
}
fn u32s(p: &Path, v: &[u32]) -> Result<(), std::io::Error> {
    let mut f = writer(p)?;
    for x in v {
        f.write_all(&x.to_le_bytes())?;
    }
    f.flush()
}
fn f32s(p: &Path, v: &[f32]) -> Result<(), std::io::Error> {
    let mut f = writer(p)?;
    for x in v {
        f.write_all(&x.to_le_bytes())?;
    }
    f.flush()
}
fn run(
    state: &SparseState,
    steps: usize,
    gpu: Option<&SparseVoxelGpu>,
) -> Result<(SparseState, Value), Box<dyn std::error::Error>> {
    let start = Instant::now();
    let (trial, timing) = if let Some(g) = gpu {
        let (t, x) = g.trial(state, steps, || false)?;
        (t, Some(x))
    } else {
        (state.trial_cpu(steps, || false)?, None)
    };
    let d = *trial.diagnostics();
    let next = trial.commit(Acceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_drift: 1e-4,
    })?;
    let timing=timing.map(|t|json!({"setup_s":t.input_setup_seconds,"solve_s":t.solve_seconds,"readback_s":t.readback_seconds,"device_s":t.device_seconds,"allocated_buffer_bytes":t.allocated_buffer_bytes}));
    Ok((
        next,
        json!({"steps":steps,"initial_mass":d.initial_mass_lattice,"final_mass":d.final_mass_lattice,"mass_drift":d.final_mass_lattice/d.initial_mass_lattice-1.,"maximum_mach":d.maximum_mach,"wall_s":start.elapsed().as_secs_f64(),"gpu":timing}),
    ))
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 5 {
        return Err(
            "usage: angle_wall_timestep_control aligned|oblique 16 1|2|4 cpu|vulkan NEW_DIR".into(),
        );
    }
    let orientation = args[0].to_str().ok_or("orientation")?;
    let n: usize = args[1].to_str().ok_or("n")?.parse()?;
    let time_factor: usize = args[2].to_str().ok_or("time factor")?.parse()?;
    let backend = args[3].to_str().ok_or("backend")?;
    if !["aligned", "oblique"].contains(&orientation)
        || n != 16
        || ![1, 2, 4].contains(&time_factor)
        || !["cpu", "vulkan"].contains(&backend)
    {
        return Err("undeclared configuration".into());
    }
    let out = Path::new(&args[4]);
    fs::create_dir(out)?;
    let start = Instant::now();
    let steps = match n {
        8 => 91,
        16 => 363,
        _ => 1450,
    };
    let steps = steps * time_factor;
    let h = H / n as f64;
    let dt = T / steps as f64;
    let (c, s) = if orientation == "aligned" {
        (1., 0.)
    } else {
        (3. / 13f64.sqrt(), 2. / 13f64.sqrt())
    };
    let d = [3 * n, 2 * n, 4];
    let count: usize = d.iter().product();
    let transverse = |i: usize| {
        let x = i % d[0];
        let y = i / d[0] % d[1];
        if orientation == "aligned" {
            (y as f64 + 0.5 - 0.23) * h
        } else {
            (3. * (y as f64 + 0.5 - 0.23) - 2. * (x as f64 + 0.5 + 0.17)).rem_euclid((6 * n) as f64)
                * h
                / 13f64.sqrt()
        }
    };
    let mut mask = vec![0u8; count];
    for (i, v) in mask.iter_mut().enumerate() {
        let r = transverse(i);
        if r > 0. && r < H {
            *v = 1;
        }
    }
    let acceleration = GRAD / (RHO * c);
    let cfg = Config {
        dimensions: d,
        spacing_m: h,
        timestep_s: dt,
        density_kg_m3: RHO,
        dynamic_viscosity_pa_s: MU,
        acceleration_x_m_s2: acceleration,
        wall_y: false,
    };
    let base = SparseDomain::new(cfg, &mask, None, || false)?;
    let scale = RHO * (h / dt).powi(2) / 3.;
    let mut seed = Vec::with_capacity(base.fluid_cells() * Q);
    for &i in base.dense_indices() {
        let pressure = -GRAD * (s / c) * (transverse(i as usize) - H / 2.);
        let delta = (pressure / scale) as f32;
        for &w in &WEIGHTS {
            seed.push(w * delta);
        }
    }
    let state = SparseState::from_shifted(base, seed, 0)?;
    {
        let mut f = writer(&out.join("mask.u8"))?;
        f.write_all(&mask)?;
        f.flush()?;
    }
    u32s(&out.join("indices.u32"), state.domain().dense_indices())?;
    u32s(&out.join("sources.u32"), state.domain().pull_sources())?;
    f32s(&out.join("initial.f32"), state.shifted_populations())?;
    let gpu = if backend == "vulkan" {
        Some(SparseVoxelGpu::new_vulkan()?)
    } else {
        None
    };
    let identity=gpu.as_ref().map(|g|{let x=g.identity();json!({"name":x.name,"backend":x.backend,"device_type":x.device_type,"driver":x.driver,"driver_info":x.driver_info,"timestamp_queries":x.timestamp_queries})});
    let (one, one_r) = run(&state, 1, gpu.as_ref())?;
    let (full, full_r) = run(&state, steps, gpu.as_ref())?;
    f32s(&out.join("one.f32"), one.shifted_populations())?;
    f32s(&out.join("final.f32"), full.shifted_populations())?;
    let mut f = writer(&out.join("fields.f64"))?;
    for v in full.fields()? {
        f.write_all(&v.density_kg_m3.to_le_bytes())?;
        for x in v.velocity_m_s {
            f.write_all(&x.to_le_bytes())?;
        }
    }
    f.flush()?;
    let report = json!({"schema":"angle-wall-timestep-control-v1","orientation":orientation,"time_factor":time_factor,"phase_x_h":0.17,"phase_y_h":-0.23,"backend":backend,"mode":"legacy","n":n,"dimensions":d,"spacing_m":h,"timestep_s":dt,"density_kg_m3":RHO,"dynamic_viscosity_pa_s":MU,"acceleration_x_m_s2":acceleration,"width_m":H,"gradient_pa_per_m":GRAD,"cos":c,"sin":s,"steps":steps,"duration_s":T,"fluid_cells":state.domain().fluid_cells(),"identity":identity,"one":one_r,"full":full_r,"wall_s":start.elapsed().as_secs_f64()});
    let mut f = writer(&out.join("report.json"))?;
    serde_json::to_writer_pretty(&mut f, &report)?;
    f.write_all(b"\n")?;
    f.flush()?;
    println!(
        "{orientation} {n} {backend} cells={} done",
        state.domain().fluid_cells()
    );
    Ok(())
}
