//! Fixed synthetic benchmark of the reusable centered voxel adapter.
#[cfg(feature = "gpu")]
use hemo_solver_3d::voxel::gpu::VoxelGpu;
use hemo_solver_3d::{
    Acceptance, Config, Q, WEIGHTS,
    voxel::{Domain, VoxelState},
};
use serde_json::{Value, json};
use std::{
    fs::{self, File},
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};

fn write_f32(path: &Path, values: impl Iterator<Item = f32>) -> std::io::Result<()> {
    let mut f = BufWriter::new(File::options().write(true).create_new(true).open(path)?);
    for v in values {
        f.write_all(&v.to_le_bytes())?;
    }
    f.flush()
}
fn write_f64(path: &Path, values: impl Iterator<Item = f64>) -> std::io::Result<()> {
    let mut f = BufWriter::new(File::options().write(true).create_new(true).open(path)?);
    for v in values {
        f.write_all(&v.to_le_bytes())?;
    }
    f.flush()
}
fn run(
    case: &str,
    input: &Path,
    n: usize,
    total: usize,
    steps: usize,
    backend: &str,
    out: &Path,
) -> Result<Value, Box<dyn std::error::Error>> {
    let begin = Instant::now();
    let tube = case == "tube";
    let irregular = case == "irregular";
    let taylor = case == "taylor";
    let mixed = case == "mixed";
    if !(tube && [(12, 62), (24, 245), (48, 979)].contains(&(n, total))
        || irregular && n == 8 && total == 91 && steps == 1
        || taylor && [(8, 23), (16, 91), (32, 363), (16, 182), (16, 364)].contains(&(n, total))
        || mixed && [(12, 41), (24, 164), (48, 653), (24, 328), (24, 656)].contains(&(n, total)))
        || !(steps == 1 || steps == total)
        || !["cpu", "vulkan"].contains(&backend)
    {
        return Err("unsupported fixture".into());
    }
    let expected = n * n * n * Q * 4;
    let mut bytes = Vec::with_capacity(expected + 1);
    File::open(input)?
        .take((expected + 1) as u64)
        .read_to_end(&mut bytes)?;
    if bytes.len() != expected {
        return Err("input population length".into());
    }
    let populations = bytes
        .as_chunks::<4>()
        .0
        .iter()
        .map(|b| f32::from_le_bytes(*b))
        .collect();
    let time = if tube {
        0.06
    } else if mixed {
        0.04
    } else if taylor {
        0.05
    } else {
        0.2
    };
    let cfg = Config {
        dimensions: [n, n, n],
        spacing_m: 0.004 / n as f64,
        timestep_s: time / total as f64,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: if taylor || mixed { 0. } else { 100. / 1060. },
        wall_y: false,
    };
    let mask: Vec<u8> = (0..n * n * n)
        .map(|idx| {
            let x = idx % n;
            let y = (idx / n) % n;
            let z = idx / (n * n);
            let fluid = if tube {
                let dy = 2 * y as i64 + 1 - n as i64;
                let dz = 2 * z as i64 + 1 - n as i64;
                dy * dy + dz * dz < ((n / 2) * (n / 2)) as i64
            } else if taylor || mixed {
                true
            } else {
                !(y == 0 || z == 0 || (x == 3 && y == 3 && (2..=4).contains(&z)))
            };
            u8::from(fluid)
        })
        .collect();
    let domain = Domain::new(cfg.clone(), mask.clone())?;
    let state = VoxelState::from_lattice_populations(domain, populations, 0)?;
    let setup = begin.elapsed().as_secs_f64();
    let before = state.shifted_populations().to_vec();
    let (trial, identity, timings) = if backend == "cpu" {
        let start = Instant::now();
        let trial = state
            .trial_cpu(steps, || false)
            .map_err(|f| format!("voxel CPU trial: {f:?}"))?;
        (
            trial,
            json!({"kind":"CPU","threads":4}),
            json!({"solver_setup_s":0.,"input_setup_s":0.,"solve_s":start.elapsed().as_secs_f64(),"readback_s":0.,"device_s":null,"allocated_gpu_buffer_bytes":0}),
        )
    } else {
        #[cfg(not(feature = "gpu"))]
        return Err("Vulkan support was not enabled at build time".into());
        #[cfg(feature = "gpu")]
        {
            let start = Instant::now();
            let gpu = VoxelGpu::new_vulkan()?;
            let solver_setup = start.elapsed().as_secs_f64();
            let id = gpu.identity().clone();
            let (trial, t) = gpu
                .trial(&state, steps, || false)
                .map_err(|f| format!("voxel GPU trial: {f:?}"))?;
            (
                trial,
                json!({"kind":"hardware GPU","name":id.name,"api":id.backend,"device_type":id.device_type,"vendor":id.vendor,"device":id.device,"driver":id.driver,"driver_info":id.driver_info,"timestamp_queries":id.timestamp_queries}),
                json!({"solver_setup_s":solver_setup,"input_setup_s":t.input_setup_seconds,"solve_s":t.solve_seconds,"readback_s":t.readback_seconds,"device_s":t.device_seconds,"allocated_gpu_buffer_bytes":t.allocated_buffer_bytes,"chunks":t.chunks}),
            )
        }
    };
    if state.shifted_populations() != before {
        return Err("committed state mutated".into());
    }
    let d = *trial.diagnostics();
    let committed = trial.commit(Acceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_drift: 0.002,
    })?;
    let f = committed.fields()?;
    let mut density = Vec::with_capacity(n * n * n);
    let mut velocity = Vec::with_capacity(n * n * n * 3);
    for cell in f {
        if let Some(cell) = cell {
            density.push(cell.density_kg_m3);
            velocity.extend(cell.velocity_m_s)
        } else {
            density.push(0.);
            velocity.extend([0.; 3]);
        }
    }
    write_f32(
        &out.join("shifted.f32"),
        committed.shifted_populations().iter().copied(),
    )?;
    write_f64(
        &out.join("trial.f64"),
        committed
            .shifted_populations()
            .iter()
            .enumerate()
            .map(|(i, &g)| f64::from(g) + f64::from(WEIGHTS[i % Q])),
    )?;
    write_f64(&out.join("density.f64"), density.into_iter())?;
    write_f64(&out.join("velocity.f64"), velocity.into_iter())?;
    let mut m = File::options()
        .write(true)
        .create_new(true)
        .open(out.join("mask.u8"))?;
    m.write_all(&mask)?;
    Ok(
        json!({"schema":"hemo-voxel-adapter-benchmark-v1","case":case,"dimensions":[n,n,n],"steps":steps,
      "spacing_m":cfg.spacing_m,"timestep_s":cfg.timestep_s,"acceleration_x_m_s2":cfg.acceleration_x_m_s2,"density_kg_m3":cfg.density_kg_m3,
      "relaxation_time":cfg.relaxation_time()?,"backend":identity,"timing":timings,"initial_setup_s":setup,
      "diagnostics":{"maximum_mach":d.maximum_mach,"initial_mass_lattice":d.initial_mass_lattice,"final_mass_lattice":d.final_mass_lattice,
        "relative_mass_drift":(d.final_mass_lattice/d.initial_mass_lattice-1.).abs(),"maximum_density_departure":d.maximum_density_departure},
      "fluid_cells":committed.domain().fluid_cells(),"total_wall_s":begin.elapsed().as_secs_f64(),"clinical_acceptance":false}),
    )
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.len() != 6 {
        return Err("usage: voxel_benchmark CASE INPUT N TOTAL_STEPS BACKEND NEW_OUTPUT".into());
    }
    let out = Path::new(&args[5]);
    fs::create_dir(out)?;
    let n = args[2].parse()?;
    let total = args[3].parse()?;
    let steps = if args[0] == "irregular" { 1 } else { total };
    match run(
        &args[0],
        Path::new(&args[1]),
        n,
        total,
        steps,
        &args[4],
        out,
    ) {
        Ok(r) => {
            serde_json::to_writer_pretty(
                File::options()
                    .write(true)
                    .create_new(true)
                    .open(out.join("report.json"))?,
                &r,
            )?;
            println!("{}", serde_json::to_string(&r)?);
            Ok(())
        }
        Err(e) => {
            serde_json::to_writer_pretty(
                File::options()
                    .write(true)
                    .create_new(true)
                    .open(out.join("failure.json"))?,
                &json!({"status":"failed","error":e.to_string()}),
            )?;
            Err(e)
        }
    }
}
