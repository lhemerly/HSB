//! Periodic or forced stationary-wall centered-population Vulkan research runner.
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

fn save_f64(p: &Path, x: impl Iterator<Item = f64>) -> std::io::Result<()> {
    let mut f = BufWriter::new(File::options().write(true).create_new(true).open(p)?);
    for v in x {
        f.write_all(&v.to_le_bytes())?;
    }
    f.flush()
}
fn save_f32(p: &Path, x: impl Iterator<Item = f32>) -> std::io::Result<()> {
    let mut f = BufWriter::new(File::options().write(true).create_new(true).open(p)?);
    for v in x {
        f.write_all(&v.to_le_bytes())?;
    }
    f.flush()
}
fn physical(g: &[f32], acceleration: f32) -> Result<(f64, [f64; 3]), &'static str> {
    let mut rho = 0.;
    let mut m = [0.; 3];
    for (q, &v) in g.iter().enumerate() {
        let f = f64::from(v) + f64::from(WEIGHTS[q]);
        if !f.is_finite() {
            return Err("nonfinite population");
        }
        rho += f;
        for (v, &c) in m.iter_mut().zip(&DIRECTIONS[q]) {
            *v += f * f64::from(c);
        }
    }
    if !rho.is_finite() || !(0.05..4.).contains(&rho) {
        return Err("invalid density");
    }
    let mut velocity = m.map(|v| v / rho);
    if acceleration != 0. {
        velocity[0] += f64::from(acceleration) * 0.5;
    }
    Ok((rho, velocity))
}
fn fluid(y: usize, z: usize, n: usize) -> bool {
    let dy = 2 * y as i64 + 1 - n as i64;
    let dz = 2 * z as i64 + 1 - n as i64;
    dy * dy + dz * dz < ((n / 2) * (n / 2)) as i64
}
fn wait(d: &wgpu::Device, s: wgpu::SubmissionIndex) -> Result<(), Box<dyn std::error::Error>> {
    d.poll(wgpu::PollType::Wait {
        submission_index: Some(s),
        timeout: Some(Duration::from_secs(120)),
    })?;
    Ok(())
}
fn run(
    input: &Path,
    n: usize,
    total: usize,
    steps: usize,
    t: f64,
    out: &Path,
) -> Result<(), Box<dyn std::error::Error>> {
    let start = Instant::now();
    let wall = t == 0.2;
    let tube = t == 0.06;
    if !((tube && [(12, 62), (24, 245), (48, 979)].contains(&(n, total)))
        || (wall && [(8, 91), (16, 363), (32, 1450), (16, 726), (16, 1452)].contains(&(n, total)))
        || (t == 0.05
            && [(8, 23), (16, 91), (32, 363), (16, 182), (16, 364)].contains(&(n, total)))
        || (t == 0.04
            && [(12, 41), (24, 164), (48, 653), (24, 328), (24, 656)].contains(&(n, total))))
        || !(steps == 1 || steps == total)
    {
        return Err("unsupported configuration".into());
    }
    let expected = n * n * n * Q * 4;
    let mut buf = Vec::with_capacity(expected + 1);
    File::open(input)?
        .take((expected + 1) as u64)
        .read_to_end(&mut buf)?;
    if buf.len() != expected {
        return Err("input population length".into());
    }
    let original: Vec<f32> = buf
        .as_chunks::<4>()
        .0
        .iter()
        .map(|b| f32::from_le_bytes(*b))
        .collect();
    let shifted: Vec<f32> = original
        .iter()
        .enumerate()
        .map(|(i, &f)| f - WEIGHTS[i % Q])
        .collect();
    for (i, &g) in shifted.iter().enumerate() {
        if f64::from(g) + f64::from(WEIGHTS[i % Q]) != f64::from(original[i]) {
            return Err("input shift not exact".into());
        }
    }
    let dt = t / total as f64;
    let h = 0.004 / n as f64;
    let acceleration = if wall || tube {
        ((100. / 1060.) * dt.powi(2) / h) as f32
    } else {
        0.
    };
    let mut initial_mass = 0.;
    let mut initial_peak = 0f64;
    for (i, v) in shifted.as_chunks::<Q>().0.iter().enumerate() {
        let y = (i / n) % n;
        let z = i / (n * n);
        if tube && !fluid(y, z, n) {
            continue;
        }
        let (rho, u) = physical(v, acceleration)?;
        initial_mass += rho;
        initial_peak = initial_peak.max(u.iter().map(|x| x * x).sum::<f64>());
    }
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
        wgpu::DeviceType::DiscreteGpu
            | wgpu::DeviceType::IntegratedGpu
            | wgpu::DeviceType::VirtualGpu
    ) {
        return Err("hardware Vulkan required".into());
    }
    let has_timestamps = adapter.features().contains(wgpu::Features::TIMESTAMP_QUERY);
    let (device, queue) = pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor {
        label: Some("centered f32 research"),
        required_features: if has_timestamps {
            wgpu::Features::TIMESTAMP_QUERY
        } else {
            wgpu::Features::empty()
        },
        ..Default::default()
    }))?;
    for filter in [
        wgpu::ErrorFilter::OutOfMemory,
        wgpu::ErrorFilter::Internal,
        wgpu::ErrorFilter::Validation,
    ] {
        device.push_error_scope(filter);
    }
    let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
        label: Some("centered periodic"),
        source: wgpu::ShaderSource::Wgsl(if tube {
            include_str!("centered_tube.wgsl").into()
        } else if wall {
            include_str!("centered_step.wgsl").into()
        } else {
            include_str!("centered_periodic.wgsl").into()
        }),
    });
    let pipeline = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
        label: Some("centered periodic"),
        layout: None,
        module: &shader,
        entry_point: Some("main"),
        compilation_options: Default::default(),
        cache: None,
    });
    let setup_s = setup.elapsed().as_secs_f64();
    let input_timer = Instant::now();
    let mut encoded = Vec::with_capacity(expected);
    for v in &shifted {
        encoded.extend_from_slice(&v.to_le_bytes());
    }
    let bytes = encoded.len() as u64;
    let chunks = steps.div_ceil(64);
    let tsbytes = if has_timestamps {
        (chunks * 16) as u64
    } else {
        0
    };
    let allocated = bytes
        .checked_mul(3)
        .and_then(|v| v.checked_add(48 + 2 * tsbytes))
        .filter(|&v| v <= 128 * 1024 * 1024)
        .ok_or("GPU allocation limit")?;
    let a = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
        label: Some("centered input"),
        contents: &encoded,
        usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
    });
    let b = device.create_buffer(&wgpu::BufferDescriptor {
        label: Some("centered next"),
        size: bytes,
        usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
        mapped_at_creation: false,
    });
    let omega = (1. / (0.5 + 3. * (0.004 / 1060.) * dt / h.powi(2))) as f32;
    let offset = (WEIGHTS.iter().map(|&w| f64::from(w)).sum::<f64>() - 1.) as f32;
    let mut param = Vec::with_capacity(32);
    for v in [n as u32, n as u32, n as u32, u32::from(wall || tube)] {
        param.extend_from_slice(&v.to_le_bytes());
    }
    let floats = if wall || tube {
        [omega, acceleration, offset, 0.]
    } else {
        [omega, offset, 0., 0.]
    };
    for v in floats {
        param.extend_from_slice(&v.to_le_bytes());
    }
    let params = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
        label: Some("centered params"),
        contents: &param,
        usage: wgpu::BufferUsages::UNIFORM,
    });
    let diag = device.create_buffer_init(&wgpu::util::BufferInitDescriptor {
        label: Some("centered diagnostics"),
        contents: &[0; 8],
        usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
    });
    let layout = pipeline.get_bind_group_layout(0);
    let bind = |old: &wgpu::Buffer, new: &wgpu::Buffer| {
        device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("centered swap"),
            layout: &layout,
            entries: &[
                wgpu::BindGroupEntry {
                    binding: 0,
                    resource: old.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 1,
                    resource: new.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 2,
                    resource: params.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 3,
                    resource: diag.as_entire_binding(),
                },
            ],
        })
    };
    let forward = bind(&a, &b);
    let reverse = bind(&b, &a);
    let query = has_timestamps.then(|| {
        device.create_query_set(&wgpu::QuerySetDescriptor {
            label: Some("centered timestamps"),
            ty: wgpu::QueryType::Timestamp,
            count: (chunks * 2) as u32,
        })
    });
    let resolved = query.as_ref().map(|_| {
        device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("centered timestamps resolve"),
            size: tsbytes,
            usage: wgpu::BufferUsages::QUERY_RESOLVE | wgpu::BufferUsages::COPY_SRC,
            mapped_at_creation: false,
        })
    });
    let readback = device.create_buffer(&wgpu::BufferDescriptor {
        label: Some("centered readback"),
        size: bytes + 8 + tsbytes,
        usage: wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::MAP_READ,
        mapped_at_creation: false,
    });
    wait(&device, queue.submit([]))?;
    let input_s = input_timer.elapsed().as_secs_f64();
    let solve = Instant::now();
    let mut offset_steps = 0;
    for chunk in 0..chunks {
        let count = 64.min(steps - offset_steps);
        let mut enc = device.create_command_encoder(&wgpu::CommandEncoderDescriptor {
            label: Some("centered chunk"),
        });
        for local in 0..count {
            let ts = query.as_ref().and_then(|q| {
                if local == 0 || local + 1 == count {
                    Some(wgpu::ComputePassTimestampWrites {
                        query_set: q,
                        beginning_of_pass_write_index: (local == 0).then_some((chunk * 2) as u32),
                        end_of_pass_write_index: (local + 1 == count)
                            .then_some((chunk * 2 + 1) as u32),
                    })
                } else {
                    None
                }
            });
            let mut pass = enc.begin_compute_pass(&wgpu::ComputePassDescriptor {
                label: Some("centered step"),
                timestamp_writes: ts,
            });
            pass.set_pipeline(&pipeline);
            pass.set_bind_group(
                0,
                if (offset_steps + local) % 2 == 0 {
                    &forward
                } else {
                    &reverse
                },
                &[],
            );
            pass.dispatch_workgroups(((n * n * n) as u32).div_ceil(64), 1, 1);
        }
        wait(&device, queue.submit([enc.finish()]))?;
        offset_steps += count;
    }
    let solve_s = solve.elapsed().as_secs_f64();
    let read = Instant::now();
    let mut enc = device.create_command_encoder(&wgpu::CommandEncoderDescriptor {
        label: Some("centered output"),
    });
    enc.copy_buffer_to_buffer(
        if steps.is_multiple_of(2) { &a } else { &b },
        0,
        &readback,
        0,
        bytes,
    );
    enc.copy_buffer_to_buffer(&diag, 0, &readback, bytes, 8);
    if let (Some(q), Some(dst)) = (&query, &resolved) {
        enc.resolve_query_set(q, 0..(chunks * 2) as u32, dst, 0);
        enc.copy_buffer_to_buffer(dst, 0, &readback, bytes + 8, tsbytes);
    }
    let submission = queue.submit([enc.finish()]);
    let (tx, rx) = mpsc::sync_channel(1);
    readback.slice(..).map_async(wgpu::MapMode::Read, move |r| {
        let _ = tx.send(r);
    });
    wait(&device, submission)?;
    rx.recv_timeout(Duration::from_secs(1))??;
    let mapped = readback.slice(..).get_mapped_range();
    let status = u32::from_le_bytes(mapped[bytes as usize..bytes as usize + 4].try_into()?);
    let peak = f32::from_bits(u32::from_le_bytes(
        mapped[bytes as usize + 4..bytes as usize + 8].try_into()?,
    ));
    if status != 0 || !peak.is_finite() {
        return Err(format!("GPU diagnostic status {status}").into());
    }
    let result: Vec<f32> = mapped[..bytes as usize]
        .as_chunks::<4>()
        .0
        .iter()
        .map(|v| f32::from_le_bytes(*v))
        .collect();
    let device_s = if has_timestamps {
        let ticks: Vec<u64> = mapped[bytes as usize + 8..]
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
    let mut mass = 0.;
    let mut densities = Vec::with_capacity(n * n * n);
    let mut velocity = Vec::with_capacity(n * n * n * 3);
    for (i, g) in result.as_chunks::<Q>().0.iter().enumerate() {
        let (rho, u) = physical(g, acceleration)?;
        let y = (i / n) % n;
        let z = i / (n * n);
        if !tube || fluid(y, z, n) {
            mass += rho;
        }
        densities.push(rho * 1060.);
        velocity.extend(u.map(|v| v * h / dt));
    }
    save_f32(&out.join("shifted.f32"), result.iter().copied())?;
    save_f64(
        &out.join("trial.f64"),
        result
            .iter()
            .enumerate()
            .map(|(i, &g)| f64::from(g) + f64::from(WEIGHTS[i % Q])),
    )?;
    save_f64(&out.join("density.f64"), densities.into_iter())?;
    save_f64(&out.join("velocity.f64"), velocity.into_iter())?;
    let r = json!({"schema":"hemo-shifted-vulkan-run-v1","n":n,"total_steps":total,"steps":steps,"duration_s":t,"spacing_m":h,"timestep_s":dt,
 "backend":{"name":info.name,"api":format!("{:?}",info.backend),"device_type":format!("{:?}",info.device_type),"vendor":info.vendor,"device":info.device,"driver":info.driver,"driver_info":info.driver_info,"timestamp_queries":has_timestamps},
 "omega_f32":omega,"acceleration_f32":acceleration,"wall_y":wall,"circular_tube":tube,"weight_sum_offset_f32":offset,"initial_mass_lattice":initial_mass,"final_mass_lattice":mass,
 "relative_mass_drift":(mass/initial_mass-1.).abs(),"maximum_mach":(3.*initial_peak.max(f64::from(peak))).sqrt(),
 "timing":{"solver_setup_s":setup_s,"input_setup_s":input_s,"solve_s":solve_s,"readback_s":read_s,"device_s":device_s,"allocated_gpu_buffer_bytes":allocated},
 "total_wall_s":start.elapsed().as_secs_f64(),"clinical_acceptance":false});
    let f = File::options()
        .write(true)
        .create_new(true)
        .open(out.join("report.json"))?;
    serde_json::to_writer_pretty(f, &r)?;
    println!("{}", serde_json::to_string(&r)?);
    Ok(())
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if args.len() != 6 {
        return Err(
            "usage: shifted_vulkan INPUT N TOTAL_STEPS RUN_STEPS DURATION NEW_OUTPUT".into(),
        );
    }
    let out = Path::new(&args[5]);
    fs::create_dir(out)?;
    match run(
        Path::new(&args[0]),
        args[1].parse()?,
        args[2].parse()?,
        args[3].parse()?,
        args[4].parse()?,
        out,
    ) {
        Ok(()) => Ok(()),
        Err(e) => {
            let f = File::options()
                .write(true)
                .create_new(true)
                .open(out.join("failure.json"))?;
            serde_json::to_writer_pretty(f, &json!({"status":"failed","error":e.to_string()}))?;
            Err(e)
        }
    }
}
