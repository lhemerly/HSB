//! Fixed synthetic planar channel with internal stationary D3Q19 barriers.
#[cfg(feature = "gpu")]
use hemo_solver_3d::voxel::gpu::VoxelGpu;
use hemo_solver_3d::{
    Acceptance, Config, DIRECTIONS,
    voxel::{
        CollisionMode, Domain, VoxelState,
        observe::{Axis, Normal},
    },
};
use serde_json::{Value, json};
use std::{
    fs::{self, OpenOptions},
    io::{BufWriter, Write},
    path::Path,
    time::Instant,
};
fn f32s(p: &Path, data: &[f32]) -> std::io::Result<()> {
    let mut f = BufWriter::new(OpenOptions::new().write(true).create_new(true).open(p)?);
    for v in data {
        f.write_all(&v.to_le_bytes())?;
    }
    f.flush()
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.len() != 6 {
        return Err("usage: voxel_barrier_rest_correction N DT_DIVISOR cpu|vulkan legacy|corrected SIGN NEW_OUTPUT".into());
    }
    let n: usize = args[0].parse()?;
    let div: usize = args[1].parse()?;
    let backend = &args[2];
    let mode = match args[3].as_str() {
        "legacy" => CollisionMode::Legacy,
        "corrected" => CollisionMode::RestMassCorrection,
        _ => return Err("mode".into()),
    };
    let sign: i32 = args[4].parse()?;
    if ![4, 8, 16].contains(&n)
        || (div != 1 && !(div == 2 && n == 16))
        || !["cpu", "vulkan"].contains(&backend.as_str())
        || !(sign == 1 || (sign == -1 && n == 8 && div == 1))
    {
        return Err("undeclared case".into());
    }
    let dir = Path::new(&args[5]);
    fs::create_dir(dir)?;
    let total = Instant::now();
    let dims = [4, 2 * n, 4];
    let cells = dims.iter().product();
    let h = 1. / n as f64;
    let dt = h * h / div as f64;
    let steps = 12 * n * n * div;
    let cfg = Config {
        dimensions: dims,
        spacing_m: h,
        timestep_s: dt,
        density_kg_m3: 1.,
        dynamic_viscosity_pa_s: 0.1,
        acceleration_x_m_s2: 0.001 * f64::from(sign),
        wall_y: false,
    };
    let mut flags = vec![0u32; cells];
    for z in 0..dims[2] {
        for y in 0..dims[1] {
            for x in 0..dims[0] {
                let i = (z * dims[1] + y) * dims[0] + x;
                for (q, c) in DIRECTIONS.iter().enumerate().skip(1) {
                    if (c[1] == 1 && (y == n - 1 || y == 2 * n - 1))
                        || (c[1] == -1 && (y == n || y == 0))
                    {
                        flags[i] |= 1 << q;
                    }
                }
            }
        }
    }
    let mut b = BufWriter::new(
        OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(dir.join("barriers.u32"))?,
    );
    for v in &flags {
        b.write_all(&v.to_le_bytes())?;
    }
    b.flush()?;
    let domain = Domain::new_with_blocked_links(cfg.clone(), vec![1; cells], flags)?;
    let initial = VoxelState::initialize(domain, &vec![1.; cells], &vec![[0.; 3]; cells])?
        .with_collision_mode(mode);
    f32s(&dir.join("initial.f32"), initial.shifted_populations())?;
    let before = initial.plane_transfer(Axis::Y, n - 1, Normal::Positive)?;
    let periodic = initial.plane_transfer(Axis::Y, 2 * n - 1, Normal::Positive)?;
    let run = Instant::now();
    let (trial, hardware, timing): (hemo_solver_3d::voxel::VoxelTrial, Value, Value) = if backend
        == "cpu"
    {
        (
            initial.trial_cpu(steps, || false)?,
            json!(null),
            json!({"trial_wall_seconds":run.elapsed().as_secs_f64()}),
        )
    } else {
        #[cfg(feature = "gpu")]
        {
            let gpu = VoxelGpu::new_vulkan()?;
            let id = gpu.identity().clone();
            let (trial, t) = gpu.trial(&initial, steps, || false)?;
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
    let state = trial.state();
    f32s(&dir.join("final.f32"), state.shifted_populations())?;
    let mut fields = BufWriter::new(
        OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(dir.join("fields.f64"))?,
    );
    for cell in state.fields()? {
        let c = cell.ok_or("unexpected solid")?;
        for v in [
            c.velocity_m_s[0],
            c.velocity_m_s[1],
            c.velocity_m_s[2],
            c.density_kg_m3,
        ] {
            fields.write_all(&v.to_le_bytes())?;
        }
    }
    fields.flush()?;
    let after = state.plane_transfer(Axis::Y, n - 1, Normal::Positive)?;
    let after_wrap = state.plane_transfer(Axis::Y, 2 * n - 1, Normal::Positive)?;
    let committed = trial
        .commit(Acceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_drift: 1e-4,
        })
        .is_ok();
    let report = json!({"schema":"voxel-barrier-channel-v1","n":n,"divisor":div,"backend":backend,"dimensions":dims,"spacing_m":h,"timestep_s":dt,"steps":steps,"physical_time_s":steps as f64*dt,"density_kg_m3":1.,"viscosity_pa_s":0.1,"acceleration_m_s2":0.001 * f64::from(sign),"collision_mode":args[3],"force_sign":sign,"diagnostics":{"initial_mass_lattice":diag.initial_mass_lattice,"final_mass_lattice":diag.final_mass_lattice,"maximum_mach":diag.maximum_mach},"commit_passed":committed,"transfers_kg":[before.mass_kg,periodic.mass_kg,after.mass_kg,after_wrap.mass_kg],"wall_link_counts":[before.forward_open_links,before.reverse_open_links,periodic.forward_open_links,periodic.reverse_open_links],"hardware":hardware,"timing":timing,"total_seconds":total.elapsed().as_secs_f64()});
    serde_json::to_writer_pretty(
        OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(dir.join("report.json"))?,
        &report,
    )?;
    println!("{report}");
    if !committed {
        return Err("commit gate failed".into());
    }
    Ok(())
}
