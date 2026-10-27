//! Hardware Vulkan time-varying pressure-plane runner with per-step ledgers.
use hemo_solver_3d::{DIRECTIONS, Q, WEIGHTS};
use serde_json::json;
use std::{
    fs::{self, File},
    io::{BufWriter, Read, Write},
    path::Path,
    sync::mpsc,
    time::{Duration, Instant},
};
use wgpu::util::DeviceExt;

fn wait(
    device: &wgpu::Device,
    submission: wgpu::SubmissionIndex,
) -> Result<(), Box<dyn std::error::Error>> {
    device.poll(wgpu::PollType::Wait {
        submission_index: Some(submission),
        timeout: Some(Duration::from_secs(120)),
    })?;
    Ok(())
}
fn physical(g: &[f32]) -> Result<(f64, [f64; 3]), Box<dyn std::error::Error>> {
    let mut rho = 0.;
    let mut m = [0.; 3];
    for (q, &value) in g.iter().enumerate() {
        let f = f64::from(value) + f64::from(WEIGHTS[q]);
        if !f.is_finite() || f <= 0. {
            return Err("invalid population".into());
        }
        rho += f;
        for (axis, x) in m.iter_mut().enumerate() {
            *x += f * f64::from(DIRECTIONS[q][axis]);
        }
    }
    if !(0.05..4.).contains(&rho) {
        return Err("invalid density".into());
    }
    let u = m.map(|x| x / rho);
    if u.iter().any(|v| !v.is_finite()) || u.iter().map(|v| v * v).sum::<f64>() >= 0.25 {
        return Err("invalid velocity".into());
    }
    Ok((rho, u))
}
fn storage(binding: u32, read_only: bool) -> wgpu::BindGroupLayoutEntry {
    wgpu::BindGroupLayoutEntry {
        binding,
        visibility: wgpu::ShaderStages::COMPUTE,
        ty: wgpu::BindingType::Buffer {
            ty: wgpu::BufferBindingType::Storage { read_only },
            has_dynamic_offset: false,
            min_binding_size: None,
        },
        count: None,
    }
}
fn run(
    input: &Path,
    n: usize,
    total: usize,
    steps: usize,
    out: &Path,
) -> Result<(), Box<dyn std::error::Error>> {
    let started = Instant::now();
    if ![(8, 91), (16, 363), (32, 1450), (16, 726), (16, 1452)].contains(&(n, total))
        || steps == 0
        || steps > total
    {
        return Err("unsupported configuration".into());
    }
    let len = n * n * n * Q * 4;
    let mut bytes = Vec::new();
    File::open(input)?
        .take((len + 1) as u64)
        .read_to_end(&mut bytes)?;
    if bytes.len() != len {
        return Err("input length".into());
    }
    let initial: Vec<f32> = bytes
        .as_chunks::<4>()
        .0
        .iter()
        .map(|v| f32::from_le_bytes(*v))
        .collect();
    let mut mass0 = 0.;
    let mut initial_peak = 0f64;
    for (i, g) in initial.as_chunks::<Q>().0.iter().enumerate() {
        let (rho, u) = physical(g)?;
        if i % n > 0 && i % n + 1 < n {
            mass0 += rho;
        }
        initial_peak = initial_peak.max(u.iter().map(|v| v * v).sum::<f64>());
    }
    let dt = 0.2 / total as f64;
    let h = 0.004 / n as f64;
    let omega = (1. / (0.5 + 3. * (0.004 / 1060.) * dt / h.powi(2))) as f32;
    let delta = (50. * (n - 1) as f64 * h / (1060. * (h / dt).powi(2) / 3.)) as f32;
    let schedule: Vec<f32> = (0..steps)
        .map(|k| {
            (f64::from(delta) * (2. * std::f64::consts::PI * (k + 1) as f64 * dt / 0.16).cos())
                as f32
        })
        .collect();
    let schedule_bytes: Vec<u8> = schedule.iter().flat_map(|v| v.to_le_bytes()).collect();
    let offset = (WEIGHTS.iter().map(|&w| f64::from(w)).sum::<f64>() - 1.) as f32;
    let setup = Instant::now();
    let instance = wgpu::Instance::new(&wgpu::InstanceDescriptor {
        backends: wgpu::Backends::VULKAN,
        ..Default::default()
    });
    let adapter = pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
        power_preference: wgpu::PowerPreference::HighPerformance,
        force_fallback_adapter: false,
        compatible_surface: None,
    }))?;
    let info = adapter.get_info();
    if !matches!(
        info.device_type,
        wgpu::DeviceType::DiscreteGpu | wgpu::DeviceType::IntegratedGpu
    ) {
        return Err("hardware Vulkan required".into());
    }
    let timestamp = adapter.features().contains(wgpu::Features::TIMESTAMP_QUERY);
    let (device, queue) = pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor {
        label: Some("pressure-plane research"),
        required_features: if timestamp {
            wgpu::Features::TIMESTAMP_QUERY
        } else {
            wgpu::Features::empty()
        },
        ..Default::default()
    }))?;
    for f in [
        wgpu::ErrorFilter::OutOfMemory,
        wgpu::ErrorFilter::Internal,
        wgpu::ErrorFilter::Validation,
    ] {
        device.push_error_scope(f);
    }
    let layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
        label: Some("pressure-plane layout"),
        entries: &[
            storage(0, true),
            storage(1, false),
            wgpu::BindGroupLayoutEntry {
                binding: 2,
                visibility: wgpu::ShaderStages::COMPUTE,
                ty: wgpu::BindingType::Buffer {
                    ty: wgpu::BufferBindingType::Uniform,
                    has_dynamic_offset: false,
                    min_binding_size: None,
                },
                count: None,
            },
            storage(3, false),
            storage(4, false),
            storage(5, true),
        ],
    });
    let pipe_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
        label: Some("pressure-plane pipeline layout"),
        bind_group_layouts: &[&layout],
        push_constant_ranges: &[],
    });
    let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
        label: Some("pressure-plane steps"),
        source: wgpu::ShaderSource::Wgsl(include_str!("pulsatile_pressure.wgsl").into()),
    });
    let make_pipeline = |entry| {
        device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
            label: Some(entry),
            layout: Some(&pipe_layout),
            module: &shader,
            entry_point: Some(entry),
            compilation_options: Default::default(),
            cache: None,
        })
    };
    let interior = make_pipeline("interior");
    let boundary = make_pipeline("boundary");
    let clock = make_pipeline("advance_clock");
    for _ in 0..3 {
        if let Some(error) = pollster::block_on(device.pop_error_scope()) {
            return Err(format!("GPU pipeline error: {error}").into());
        }
    }
    for filter in [
        wgpu::ErrorFilter::OutOfMemory,
        wgpu::ErrorFilter::Internal,
        wgpu::ErrorFilter::Validation,
    ] {
        device.push_error_scope(filter);
    }
    let setup_s = setup.elapsed().as_secs_f64();
    let prepare = Instant::now();
    let groups = (n * n * n).div_ceil(64);
    let chunks = steps.div_ceil(64);
    let ledger_bytes = (steps * groups * 16) as u64;
    let data_bytes = len as u64;
    let ts_bytes = if timestamp { (chunks * 16) as u64 } else { 0 };
    let allocated =
        3 * data_bytes + 2 * ledger_bytes + 32 + 16 + 2 * ts_bytes + schedule_bytes.len() as u64;
    if allocated > 128 * 1024 * 1024 {
        return Err("GPU allocation limit".into());
    }
    let a = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
        label: Some("initial"),
        contents: &bytes,
        usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
    });
    let b = device.create_buffer(&wgpu::BufferDescriptor {
        label: Some("trial"),
        size: data_bytes,
        usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
        mapped_at_creation: false,
    });
    let ledger = device.create_buffer(&wgpu::BufferDescriptor {
        label: Some("step workgroup ledgers"),
        size: ledger_bytes,
        usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
        mapped_at_creation: false,
    });
    let diag = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
        label: Some("diagnostics"),
        contents: &[0; 16],
        usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
    });
    let targets = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
        label: Some("pressure schedule"),
        contents: &schedule_bytes,
        usage: wgpu::BufferUsages::STORAGE,
    });
    let mut p = Vec::new();
    for v in [n as u32, groups as u32, steps as u32, 0] {
        p.extend_from_slice(&v.to_le_bytes());
    }
    for v in [omega, delta, offset, 0.] {
        p.extend_from_slice(&v.to_le_bytes());
    }
    let params = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
        label: Some("parameters"),
        contents: &p,
        usage: wgpu::BufferUsages::UNIFORM,
    });
    let bind = |old: &wgpu::Buffer, next: &wgpu::Buffer| {
        device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("pressure-plane swap"),
            layout: &layout,
            entries: &[
                wgpu::BindGroupEntry {
                    binding: 0,
                    resource: old.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 1,
                    resource: next.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 2,
                    resource: params.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 3,
                    resource: diag.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 4,
                    resource: ledger.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 5,
                    resource: targets.as_entire_binding(),
                },
            ],
        })
    };
    let forward = bind(&a, &b);
    let reverse = bind(&b, &a);
    let query = timestamp.then(|| {
        device.create_query_set(&wgpu::QuerySetDescriptor {
            label: Some("step timestamps"),
            ty: wgpu::QueryType::Timestamp,
            count: (chunks * 2) as u32,
        })
    });
    let resolved = query.as_ref().map(|_| {
        device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("timestamp resolve"),
            size: ts_bytes,
            usage: wgpu::BufferUsages::QUERY_RESOLVE | wgpu::BufferUsages::COPY_SRC,
            mapped_at_creation: false,
        })
    });
    let readback = device.create_buffer(&wgpu::BufferDescriptor {
        label: Some("readback"),
        size: data_bytes + ledger_bytes + 16 + ts_bytes,
        usage: wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::MAP_READ,
        mapped_at_creation: false,
    });
    wait(&device, queue.submit([]))?;
    let prepare_s = prepare.elapsed().as_secs_f64();
    let solve = Instant::now();
    let mut done = 0;
    for chunk in 0..chunks {
        let count = 64.min(steps - done);
        let mut encoder = device.create_command_encoder(&wgpu::CommandEncoderDescriptor {
            label: Some("pressure-plane chunk"),
        });
        for local in 0..count {
            let binding = if (done + local) % 2 == 0 {
                &forward
            } else {
                &reverse
            };
            {
                let ts = query.as_ref().and_then(|q| {
                    if local == 0 {
                        Some(wgpu::ComputePassTimestampWrites {
                            query_set: q,
                            beginning_of_pass_write_index: Some((chunk * 2) as u32),
                            end_of_pass_write_index: None,
                        })
                    } else {
                        None
                    }
                });
                let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor {
                    label: Some("interior collision"),
                    timestamp_writes: ts,
                });
                pass.set_pipeline(&interior);
                pass.set_bind_group(0, binding, &[]);
                pass.dispatch_workgroups(groups as u32, 1, 1);
            }
            {
                let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor {
                    label: Some("pressure boundaries"),
                    timestamp_writes: None,
                });
                pass.set_pipeline(&boundary);
                pass.set_bind_group(0, binding, &[]);
                pass.dispatch_workgroups((2 * n * n).div_ceil(64) as u32, 1, 1);
            }
            {
                let ts = query.as_ref().and_then(|q| {
                    if local + 1 == count {
                        Some(wgpu::ComputePassTimestampWrites {
                            query_set: q,
                            beginning_of_pass_write_index: None,
                            end_of_pass_write_index: Some((chunk * 2 + 1) as u32),
                        })
                    } else {
                        None
                    }
                });
                let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor {
                    label: Some("advance clock"),
                    timestamp_writes: ts,
                });
                pass.set_pipeline(&clock);
                pass.set_bind_group(0, binding, &[]);
                pass.dispatch_workgroups(1, 1, 1);
            }
        }
        wait(&device, queue.submit([encoder.finish()]))?;
        done += count;
    }
    let solve_s = solve.elapsed().as_secs_f64();
    let read = Instant::now();
    let mut enc = device.create_command_encoder(&wgpu::CommandEncoderDescriptor {
        label: Some("pressure-plane readback"),
    });
    enc.copy_buffer_to_buffer(
        if steps.is_multiple_of(2) { &a } else { &b },
        0,
        &readback,
        0,
        data_bytes,
    );
    enc.copy_buffer_to_buffer(&ledger, 0, &readback, data_bytes, ledger_bytes);
    enc.copy_buffer_to_buffer(&diag, 0, &readback, data_bytes + ledger_bytes, 16);
    if let (Some(q), Some(dst)) = (&query, &resolved) {
        enc.resolve_query_set(q, 0..(chunks * 2) as u32, dst, 0);
        enc.copy_buffer_to_buffer(dst, 0, &readback, data_bytes + ledger_bytes + 16, ts_bytes);
    }
    let submission = queue.submit([enc.finish()]);
    let (tx, rx) = mpsc::sync_channel(1);
    readback.slice(..).map_async(wgpu::MapMode::Read, move |r| {
        let _ = tx.send(r);
    });
    wait(&device, submission)?;
    rx.recv_timeout(Duration::from_secs(1))??;
    let mapped = readback.slice(..).get_mapped_range();
    let end_data = data_bytes as usize;
    let end_ledger = (data_bytes + ledger_bytes) as usize;
    let status = u32::from_le_bytes(mapped[end_ledger..end_ledger + 4].try_into()?);
    let peak = f32::from_bits(u32::from_le_bytes(
        mapped[end_ledger + 4..end_ledger + 8].try_into()?,
    ));
    let counted = u32::from_le_bytes(mapped[end_ledger + 8..end_ledger + 12].try_into()?);
    if status != 0 || !peak.is_finite() || counted != steps as u32 {
        return Err(format!("GPU diagnostics status={status} steps={counted}").into());
    }
    let result: Vec<f32> = mapped[..end_data]
        .as_chunks::<4>()
        .0
        .iter()
        .map(|v| f32::from_le_bytes(*v))
        .collect();
    let records = mapped[end_data..end_ledger].to_vec();
    let elapsed_device = if timestamp {
        let ticks: Vec<u64> = mapped[end_ledger + 16..]
            .as_chunks::<8>()
            .0
            .iter()
            .map(|v| u64::from_le_bytes(*v))
            .collect();
        if ticks.as_chunks::<2>().0.iter().any(|v| v[1] < v[0]) {
            return Err("timestamp order".into());
        }
        Some(
            ticks
                .as_chunks::<2>()
                .0
                .iter()
                .map(|v| (v[1] - v[0]) as f64)
                .sum::<f64>()
                * f64::from(queue.get_timestamp_period())
                * 1e-9,
        )
    } else {
        None
    };
    drop(mapped);
    readback.unmap();
    let read_s = read.elapsed().as_secs_f64();
    for _ in 0..3 {
        if let Some(e) = pollster::block_on(device.pop_error_scope()) {
            return Err(format!("GPU error: {e}").into());
        }
    }
    let mut mass1 = 0.;
    for (i, g) in result.as_chunks::<Q>().0.iter().enumerate() {
        let (rho, _) = physical(g)?;
        if i % n > 0 && i % n + 1 < n {
            mass1 += rho;
        }
    }
    let maximum_mach = (3. * initial_peak.max(f64::from(peak))).sqrt();
    if !maximum_mach.is_finite() || maximum_mach > 0.15 {
        return Err("maximum Mach exceeded".into());
    }
    fs::create_dir(out)?;
    let mut original = BufWriter::new(File::create(out.join("initial.f32"))?);
    original.write_all(&bytes)?;
    original.flush()?;
    let mut output = BufWriter::new(File::create(out.join("final.f32"))?);
    for v in &result {
        output.write_all(&v.to_le_bytes())?;
    }
    output.flush()?;
    let mut record = BufWriter::new(File::create(out.join("ledger.f32"))?);
    record.write_all(&records)?;
    record.flush()?;
    let mut scheduled = BufWriter::new(File::create(out.join("pressure_schedule.f32"))?);
    scheduled.write_all(&schedule_bytes)?;
    scheduled.flush()?;
    let report = json!({"schema":"pulsatile-pressure-vulkan-v1","n":n,"total_steps":total,"steps":steps,"spacing_m":h,"timestep_s":dt,
       "omega_f32":omega,"boundary_density_delta_f32":delta,"weight_offset_f32":offset,"groups_per_step":groups,
       "pressure_period_s":0.16,"final_boundary_density_delta_f32":schedule[steps-1],
       "initial_interior_mass_lattice":mass0,"final_interior_mass_lattice":mass1,"maximum_mach":maximum_mach,
       "backend":{"name":info.name,"api":format!("{:?}",info.backend),"device_type":format!("{:?}",info.device_type),"vendor":info.vendor,
          "device":info.device,"driver":info.driver,"driver_info":info.driver_info,"timestamp_queries":timestamp},
       "timing":{"solver_setup_s":setup_s,"input_setup_s":prepare_s,"solve_s":solve_s,"readback_s":read_s,"device_s":elapsed_device,
          "allocated_gpu_buffer_bytes":allocated,"chunks":chunks},"total_wall_s":started.elapsed().as_secs_f64(),"clinical_acceptance":false});
    let f = File::create(out.join("report.json"))?;
    serde_json::to_writer_pretty(f, &report)?;
    println!("{}", serde_json::to_string(&report)?);
    Ok(())
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args().collect();
    if a.len() != 6 {
        return Err(
            "usage: pressure_boundary_vulkan INPUT N TOTAL_STEPS RUN_STEPS OUTPUT_DIR".into(),
        );
    }
    run(
        Path::new(&a[1]),
        a[2].parse()?,
        a[3].parse()?,
        a[4].parse()?,
        Path::new(&a[5]),
    )
}
