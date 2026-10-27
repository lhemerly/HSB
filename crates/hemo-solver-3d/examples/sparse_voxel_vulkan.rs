//! Fixed small and large compact-voxel CPU/Vulkan software comparison.
use hemo_solver_3d::{
    Acceptance, Config, Q,
    voxel::{
        CollisionMode, Domain, VoxelState,
        sparse::{SparseDomain, SparseState, gpu::SparseVoxelGpu},
    },
};
use serde_json::{Value, json};
use std::{
    fs::{self, File, OpenOptions},
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};
fn read(p: &Path, limit: u64) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let mut b = Vec::new();
    File::open(p)?.take(limit + 1).read_to_end(&mut b)?;
    if b.len() as u64 > limit {
        return Err("input limit".into());
    }
    Ok(b)
}
fn writer(p: &Path) -> Result<BufWriter<File>, std::io::Error> {
    Ok(BufWriter::new(
        OpenOptions::new().write(true).create_new(true).open(p)?,
    ))
}
fn idx(x: usize, y: usize, z: usize) -> usize {
    (z * 4 + y) * 5 + x
}
fn write_u32(p: &Path, values: &[u32]) -> Result<(), Box<dyn std::error::Error>> {
    let mut f = writer(p)?;
    for &x in values {
        f.write_all(&x.to_le_bytes())?;
    }
    f.flush()?;
    Ok(())
}
fn write_f32(p: &Path, values: &[f32]) -> Result<(), Box<dyn std::error::Error>> {
    let mut f = writer(p)?;
    for &x in values {
        f.write_all(&x.to_le_bytes())?;
    }
    f.flush()?;
    Ok(())
}
fn advance(
    state: &SparseState,
    steps: usize,
    gpu: Option<&SparseVoxelGpu>,
) -> Result<(SparseState, Value), Box<dyn std::error::Error>> {
    let start = Instant::now();
    let (trial, timing) = if let Some(device) = gpu {
        let (t, timing) = device.trial(state, steps, || false)?;
        (t, Some(timing))
    } else {
        (state.trial_cpu(steps, || false)?, None)
    };
    let d = *trial.diagnostics();
    let next = trial.commit(Acceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_drift: 0.0001,
    })?;
    let timing=timing.map(|t|json!({"setup_s":t.input_setup_seconds,"solve_s":t.solve_seconds,"readback_s":t.readback_seconds,"device_s":t.device_seconds,"allocated_buffer_bytes":t.allocated_buffer_bytes,"chunks":t.chunks}));
    Ok((
        next,
        json!({"steps":steps,"wall_s":start.elapsed().as_secs_f64(),"initial_mass":d.initial_mass_lattice,"final_mass":d.final_mass_lattice,"maximum_mach":d.maximum_mach,"mass_drift":d.final_mass_lattice/d.initial_mass_lattice-1.,"gpu":timing}),
    ))
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 5 {
        return Err("usage: sparse_voxel_vulkan small|large cpu|vulkan legacy|corrected INPUT_BASE NEW_OUTPUT_DIR".into());
    }
    let case = args[0].to_str().ok_or("case")?;
    let backend = args[1].to_str().ok_or("backend")?;
    let mode = args[2].to_str().ok_or("mode")?;
    if !["small", "large"].contains(&case)
        || !["cpu", "vulkan"].contains(&backend)
        || !["legacy", "corrected"].contains(&mode)
    {
        return Err("case or backend or mode".into());
    }
    let input = Path::new(&args[3]);
    let out = Path::new(&args[4]);
    fs::create_dir(out)?;
    let start = Instant::now();
    let (state, config, mask, bits, construction_seconds) = if case == "small" {
        let config = Config {
            dimensions: [5, 4, 3],
            spacing_m: 0.01,
            timestep_s: 0.001,
            density_kg_m3: 1000.,
            dynamic_viscosity_pa_s: 1.,
            acceleration_x_m_s2: 0.001,
            wall_y: false,
        };
        let mut mask = vec![1u8; 60];
        mask[idx(2, 2, 1)] = 0;
        mask[idx(4, 0, 2)] = 0;
        let mut bits = vec![0u32; 60];
        bits[idx(1, 1, 1)] |= 1 << 1;
        bits[idx(2, 1, 1)] |= 1 << 2;
        bits[idx(4, 1, 0)] |= 1 << 1;
        bits[idx(0, 1, 0)] |= 1 << 2;
        let dense = Domain::new_with_blocked_links(config.clone(), mask.clone(), bits.clone())?;
        let shifted = (0..60 * Q)
            .map(|i| ((i * 37 % 101) as f32 - 50.) * 0.000001)
            .collect();
        let dense = VoxelState::from_shifted(dense, shifted, 0)?;
        let begin = Instant::now();
        let state = SparseState::from_dense(&dense, || false)?;
        (state, config, mask, bits, begin.elapsed().as_secs_f64())
    } else {
        let n = 192usize;
        let mask = read(&input.join("grid-192/mask.u8"), 8_000_000)?;
        if mask.len() != n * n * n {
            return Err("mask shape".into());
        }
        let raw = read(&input.join("barriers.u32"), 32_000_000)?;
        if raw.len() != mask.len() * 4 {
            return Err("barrier shape".into());
        }
        let bits = raw
            .chunks_exact(4)
            .map(|c| u32::from_le_bytes(c.try_into().expect("four bytes")))
            .collect::<Vec<_>>();
        let r: Value =
            serde_json::from_slice(&read(&input.join("grid-192/report.json"), 1_000_000)?)?;
        let h = r["spacing_m"].as_f64().ok_or("spacing")?;
        let dt = 0.3 * h * h / (3. * (0.004 / 1060.));
        let config = Config {
            dimensions: [n; 3],
            spacing_m: h,
            timestep_s: dt,
            density_kg_m3: 1060.,
            dynamic_viscosity_pa_s: 0.004,
            acceleration_x_m_s2: 0.001,
            wall_y: false,
        };
        let begin = Instant::now();
        let domain = SparseDomain::new(config.clone(), &mask, Some(&bits), || false)?;
        let seconds = begin.elapsed().as_secs_f64();
        (SparseState::at_rest(domain)?, config, mask, bits, seconds)
    };
    let state = state.with_collision_mode(if mode == "legacy" {
        CollisionMode::Legacy
    } else {
        CollisionMode::RestMassCorrection
    });
    let gpu = if backend == "vulkan" {
        Some(SparseVoxelGpu::new_vulkan()?)
    } else {
        None
    };
    let identity=gpu.as_ref().map(|g|{let i=g.identity();json!({"name":i.name,"backend":i.backend,"device_type":i.device_type,"vendor":i.vendor,"device":i.device,"driver":i.driver,"driver_info":i.driver_info,"timestamp_queries":i.timestamp_queries})});
    let mut mf = writer(&out.join("mask.u8"))?;
    mf.write_all(&mask)?;
    mf.flush()?;
    write_u32(&out.join("barriers.u32"), &bits)?;
    write_u32(&out.join("indices.u32"), state.domain().dense_indices())?;
    write_u32(&out.join("sources.u32"), state.domain().pull_sources())?;
    write_f32(&out.join("initial.f32"), state.shifted_populations())?;
    let (one, one_diag) = advance(&state, 1, gpu.as_ref())?;
    let (full, full_diag) = advance(&state, 8, gpu.as_ref())?;
    let (part, part_diag) = advance(&state, 3, gpu.as_ref())?;
    let (split, split_diag) = advance(&part, 5, gpu.as_ref())?;
    if full.shifted_populations() != split.shifted_populations() {
        return Err("split mismatch".into());
    }
    write_f32(&out.join("one.f32"), one.shifted_populations())?;
    write_f32(&out.join("full.f32"), full.shifted_populations())?;
    write_f32(&out.join("split.f32"), split.shifted_populations())?;
    let fields = full.fields()?;
    let mut f = writer(&out.join("fields.f64"))?;
    for x in fields {
        f.write_all(&x.density_kg_m3.to_le_bytes())?;
        for v in x.velocity_m_s {
            f.write_all(&v.to_le_bytes())?;
        }
    }
    f.flush()?;
    let result = json!({"schema":"sparse-voxel-vulkan-v1","case":case,"backend":backend,"mode":mode,"dimensions":config.dimensions,"spacing_m":config.spacing_m,"timestep_s":config.timestep_s,"density_kg_m3":config.density_kg_m3,"dynamic_viscosity_pa_s":config.dynamic_viscosity_pa_s,"acceleration_x_m_s2":config.acceleration_x_m_s2,"fluid_cells":state.domain().fluid_cells(),"construction_s":construction_seconds,"identity":identity,"one":one_diag,"full":full_diag,"part":part_diag,"split":split_diag,"split_equal":true,"total_s":start.elapsed().as_secs_f64()});
    serde_json::to_writer_pretty(writer(&out.join("report.json"))?, &result)?;
    println!(
        "{case} {backend} {mode} fluid={} completed",
        state.domain().fluid_cells()
    );
    Ok(())
}
