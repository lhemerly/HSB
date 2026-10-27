//! Hardware Vulkan trial execution for aligned pressure-channel states.
use super::{
    ChannelDiagnostics, CollisionMode, PressureChannelState, PressureChannelTrial, PressureSample,
    RetargetProvenance, StepExchange, moments, offset, validate_config,
};
pub use crate::voxel::gpu::{Identity, Timing};
use crate::{Q, voxel::Failure};
use hemo_core::{Error, Result};
use std::{
    cell::Cell,
    sync::{
        Arc, Mutex,
        atomic::{AtomicBool, Ordering},
        mpsc,
    },
    time::{Duration, Instant},
};

const SHADER: &str = include_str!("step.wgsl");
const RETARGET_SHADER: &str = include_str!("retarget.wgsl");
const CHUNK: usize = 64;
const MAX_GPU_BYTES: u64 = 128 * 1024 * 1024;

fn push_scopes(device: &wgpu::Device) {
    for filter in [
        wgpu::ErrorFilter::OutOfMemory,
        wgpu::ErrorFilter::Internal,
        wgpu::ErrorFilter::Validation,
    ] {
        device.push_error_scope(filter);
    }
}

fn pop_scopes(device: &wgpu::Device) -> Result<()> {
    let mut failed = false;
    for _ in 0..3 {
        failed |= pollster::block_on(device.pop_error_scope()).is_some();
    }
    if failed {
        Err(Error::Numerical(
            "pressure channel GPU allocation or validation",
        ))
    } else {
        Ok(())
    }
}
fn wait(device: &wgpu::Device, submission: wgpu::SubmissionIndex) -> Result<()> {
    device
        .poll(wgpu::PollType::Wait {
            submission_index: Some(submission),
            timeout: Some(Duration::from_secs(120)),
        })
        .map_err(|_| Error::Numerical("pressure channel GPU completion"))?;
    Ok(())
}
fn upload(
    device: &wgpu::Device,
    queue: &wgpu::Queue,
    label: &'static str,
    data: &[u8],
    usage: wgpu::BufferUsages,
) -> wgpu::Buffer {
    let buffer = device.create_buffer(&wgpu::BufferDescriptor {
        label: Some(label),
        size: data.len() as u64,
        usage: usage | wgpu::BufferUsages::COPY_DST,
        mapped_at_creation: false,
    });
    queue.write_buffer(&buffer, 0, data);
    buffer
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

// Keep f64 mass accumulation in cell order, while avoiding a second full
// physical-population pass over the downloaded interior.
fn checked_mass_and_peak(
    cfg: &crate::Config,
    values: &[f32],
    validate_boundary_physical: bool,
) -> Result<(f64, f32)> {
    let nx = cfg.dimensions[0];
    let mut mass = 0.;
    let mut peak = 0f32;
    for (cell, g) in values.as_chunks::<Q>().0.iter().enumerate() {
        let (_, u) = moments(g)?;
        peak = peak.max(u.iter().map(|v| v * v).sum());
        let x = cell % nx;
        if x > 0 && x + 1 < nx {
            mass += super::physical(g)?.0;
        } else if validate_boundary_physical {
            super::physical(g)?;
        }
    }
    Ok((mass, peak))
}

pub struct PressureChannelGpu {
    device: wgpu::Device,
    queue: wgpu::Queue,
    layout: wgpu::BindGroupLayout,
    interior: wgpu::ComputePipeline,
    boundary: wgpu::ComputePipeline,
    clock: wgpu::ComputePipeline,
    retarget_layout: wgpu::BindGroupLayout,
    retarget_pipeline: wgpu::ComputePipeline,
    provenance: Arc<()>,
    identity: Identity,
    operation: Mutex<()>,
    lost: Arc<AtomicBool>,
}
impl PressureChannelGpu {
    /// Select a real Vulkan GPU explicitly; no CPU or software fallback.
    pub fn new_vulkan() -> Result<Self> {
        let instance = wgpu::Instance::new(&wgpu::InstanceDescriptor {
            backends: wgpu::Backends::VULKAN,
            ..Default::default()
        });
        let adapter = pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
            power_preference: wgpu::PowerPreference::HighPerformance,
            force_fallback_adapter: false,
            compatible_surface: None,
        }))
        .map_err(|_| Error::Unsupported("pressure channel Vulkan adapter"))?;
        let info = adapter.get_info();
        if !matches!(
            info.device_type,
            wgpu::DeviceType::DiscreteGpu | wgpu::DeviceType::IntegratedGpu
        ) {
            return Err(Error::Unsupported(
                "pressure channel hardware Vulkan required",
            ));
        }
        let timestamp = adapter.features().contains(wgpu::Features::TIMESTAMP_QUERY);
        let (device, queue) = pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor {
            label: Some("pressure channel GPU"),
            required_features: if timestamp {
                wgpu::Features::TIMESTAMP_QUERY
            } else {
                wgpu::Features::empty()
            },
            ..Default::default()
        }))
        .map_err(|_| Error::Unsupported("pressure channel GPU device"))?;
        let lost = Arc::new(AtomicBool::new(false));
        let callback = Arc::clone(&lost);
        device.set_device_lost_callback(move |_, _| {
            callback.store(true, Ordering::Release);
        });
        push_scopes(&device);
        let layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("pressure channel layout"),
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
        let pipeline_layout = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("pressure channel pipeline layout"),
            bind_group_layouts: &[&layout],
            push_constant_ranges: &[],
        });
        let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("pressure channel shader"),
            source: wgpu::ShaderSource::Wgsl(SHADER.into()),
        });
        let pipeline = |entry| {
            device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
                label: Some(entry),
                layout: Some(&pipeline_layout),
                module: &shader,
                entry_point: Some(entry),
                compilation_options: Default::default(),
                cache: None,
            })
        };
        let interior = pipeline("interior");
        let boundary = pipeline("boundary");
        let clock = pipeline("advance_clock");
        let retarget_layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("pressure channel retarget layout"),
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
            ],
        });
        let retarget_pipeline_layout =
            device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
                label: Some("pressure channel retarget pipeline layout"),
                bind_group_layouts: &[&retarget_layout],
                push_constant_ranges: &[],
            });
        let retarget_shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("pressure channel retarget shader"),
            source: wgpu::ShaderSource::Wgsl(RETARGET_SHADER.into()),
        });
        let retarget_pipeline = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
            label: Some("pressure channel retarget"),
            layout: Some(&retarget_pipeline_layout),
            module: &retarget_shader,
            entry_point: Some("retarget"),
            compilation_options: Default::default(),
            cache: None,
        });
        pop_scopes(&device)?;
        Ok(Self {
            device,
            queue,
            layout,
            interior,
            boundary,
            clock,
            retarget_layout,
            retarget_pipeline,
            provenance: Arc::new(()),
            identity: Identity {
                name: info.name,
                backend: format!("{:?}", info.backend),
                device_type: format!("{:?}", info.device_type),
                vendor: info.vendor,
                device: info.device,
                driver: info.driver,
                driver_info: info.driver_info,
                timestamp_queries: timestamp,
            },
            operation: Mutex::new(()),
            lost,
        })
    }
    pub fn identity(&self) -> &Identity {
        &self.identity
    }

    /// Retarget only the two pressure planes of a one-step trial produced by
    /// this GPU instance. The probe state remains private until it is accepted.
    pub fn retarget(
        &self,
        mut probe: PressureChannelTrial,
        sample: PressureSample,
        cancelled: impl Fn() -> bool,
    ) -> std::result::Result<(PressureChannelTrial, Timing), Failure> {
        let status = Cell::new(0u32);
        let result = self.retarget_inner(&mut probe, sample, cancelled, &status);
        result
            .map(|timing| (probe, timing))
            .map_err(|cause| Failure {
                cause,
                completed_steps: 0,
                failing_cell: None,
                gpu_status: (status.get() != 0).then_some(status.get()),
            })
    }

    fn retarget_inner(
        &self,
        probe: &mut PressureChannelTrial,
        sample: PressureSample,
        cancelled: impl Fn() -> bool,
        gpu_status: &Cell<u32>,
    ) -> Result<Timing> {
        let floor = match probe.retarget_provenance.as_ref() {
            Some(RetargetProvenance::Vulkan { floor, device })
                if Arc::ptr_eq(device, &self.provenance) && probe.diagnostics.steps == 1 =>
            {
                *floor
            }
            _ => {
                return Err(Error::InvalidInput(
                    "pressure channel GPU retarget provenance",
                ));
            }
        };
        let cfg = &probe.state.config;
        let (_, scale, _) = validate_config(cfg)?;
        let target = [sample.inlet_pa / scale, sample.outlet_pa / scale];
        if target
            .iter()
            .any(|x| !x.is_finite() || !(-0.1..=0.1).contains(x))
        {
            return Err(Error::InvalidInput("pressure channel boundary pressure"));
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let _guard = self
            .operation
            .try_lock()
            .map_err(|_| Error::ResourceLimit("pressure channel GPU busy"))?;
        self.device
            .poll(wgpu::PollType::Poll)
            .map_err(|_| Error::Numerical("pressure channel GPU unavailable"))?;
        if self.lost.load(Ordering::Acquire) {
            return Err(Error::Numerical("pressure channel GPU device lost"));
        }
        let [nx, ny, nz] = cfg.dimensions;
        let plane = ny * nz;
        let bytes = (2 * plane * Q * 4) as u64;
        let ts_bytes = if self.identity.timestamp_queries {
            16
        } else {
            0
        };
        let allocated = bytes
            .checked_mul(3)
            .and_then(|v| v.checked_add(32 + 2 * ts_bytes))
            .filter(|&v| v <= MAX_GPU_BYTES)
            .ok_or(Error::ResourceLimit("pressure channel GPU buffer limit"))?;
        push_scopes(&self.device);
        let result = (|| {
            let setup = Instant::now();
            let mut data = Vec::with_capacity(bytes as usize);
            for x in [1, nx - 2] {
                for z in 0..nz {
                    if cancelled() {
                        return Err(Error::Cancelled);
                    }
                    for y in 0..ny {
                        let at = super::index(x, y, z, nx, ny);
                        for &v in &probe.state.shifted[at..at + Q] {
                            data.extend_from_slice(&v.to_le_bytes());
                        }
                    }
                }
            }
            let input = upload(
                &self.device,
                &self.queue,
                "pressure retarget interiors",
                &data,
                wgpu::BufferUsages::STORAGE,
            );
            let output = self.device.create_buffer(&wgpu::BufferDescriptor {
                label: Some("pressure retarget planes"),
                size: bytes,
                usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
                mapped_at_creation: false,
            });
            let diag = upload(
                &self.device,
                &self.queue,
                "pressure retarget diagnostics",
                &[0; 16],
                wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
            );
            let mut param = Vec::with_capacity(16);
            param.extend_from_slice(&(plane as u32).to_le_bytes());
            for v in [offset(), target[0] as f32, target[1] as f32] {
                param.extend_from_slice(&v.to_le_bytes());
            }
            let uniform = upload(
                &self.device,
                &self.queue,
                "pressure retarget parameters",
                &param,
                wgpu::BufferUsages::UNIFORM,
            );
            let bind = self.device.create_bind_group(&wgpu::BindGroupDescriptor {
                label: Some("pressure retarget binding"),
                layout: &self.retarget_layout,
                entries: &[
                    wgpu::BindGroupEntry {
                        binding: 0,
                        resource: input.as_entire_binding(),
                    },
                    wgpu::BindGroupEntry {
                        binding: 1,
                        resource: output.as_entire_binding(),
                    },
                    wgpu::BindGroupEntry {
                        binding: 2,
                        resource: uniform.as_entire_binding(),
                    },
                    wgpu::BindGroupEntry {
                        binding: 3,
                        resource: diag.as_entire_binding(),
                    },
                ],
            });
            let query = self.identity.timestamp_queries.then(|| {
                self.device.create_query_set(&wgpu::QuerySetDescriptor {
                    label: Some("pressure retarget timestamps"),
                    ty: wgpu::QueryType::Timestamp,
                    count: 2,
                })
            });
            let resolved = query.as_ref().map(|_| {
                self.device.create_buffer(&wgpu::BufferDescriptor {
                    label: Some("pressure retarget timestamp resolve"),
                    size: ts_bytes,
                    usage: wgpu::BufferUsages::QUERY_RESOLVE | wgpu::BufferUsages::COPY_SRC,
                    mapped_at_creation: false,
                })
            });
            let readback = self.device.create_buffer(&wgpu::BufferDescriptor {
                label: Some("pressure retarget readback"),
                size: bytes + 16 + ts_bytes,
                usage: wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::MAP_READ,
                mapped_at_creation: false,
            });
            let setup_scopes = pop_scopes(&self.device);
            push_scopes(&self.device);
            setup_scopes?;
            wait(&self.device, self.queue.submit([]))?;
            if self.lost.load(Ordering::Acquire) {
                return Err(Error::Numerical("pressure channel GPU device lost"));
            }
            let input_setup_seconds = setup.elapsed().as_secs_f64();
            if cancelled() {
                return Err(Error::Cancelled);
            }
            let solve = Instant::now();
            let mut encoder = self
                .device
                .create_command_encoder(&wgpu::CommandEncoderDescriptor {
                    label: Some("pressure retarget command"),
                });
            {
                let timestamps = query.as_ref().map(|q| wgpu::ComputePassTimestampWrites {
                    query_set: q,
                    beginning_of_pass_write_index: Some(0),
                    end_of_pass_write_index: Some(1),
                });
                let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor {
                    label: Some("pressure retarget boundary"),
                    timestamp_writes: timestamps,
                });
                pass.set_pipeline(&self.retarget_pipeline);
                pass.set_bind_group(0, &bind, &[]);
                pass.dispatch_workgroups((2 * plane).div_ceil(64) as u32, 1, 1);
            }
            encoder.copy_buffer_to_buffer(&output, 0, &readback, 0, bytes);
            encoder.copy_buffer_to_buffer(&diag, 0, &readback, bytes, 16);
            if let (Some(query), Some(resolved)) = (&query, &resolved) {
                encoder.resolve_query_set(query, 0..2, resolved, 0);
                encoder.copy_buffer_to_buffer(resolved, 0, &readback, bytes + 16, ts_bytes);
            }
            let submission = self.queue.submit([encoder.finish()]);
            let (sender, receiver) = mpsc::sync_channel(1);
            readback.slice(..).map_async(wgpu::MapMode::Read, move |r| {
                let _ = sender.send(r);
            });
            wait(&self.device, submission)?;
            if self.lost.load(Ordering::Acquire) {
                return Err(Error::Numerical("pressure channel GPU device lost"));
            }
            receiver
                .recv_timeout(Duration::from_secs(1))
                .map_err(|_| Error::Numerical("pressure channel GPU map timeout"))?
                .map_err(|_| Error::Numerical("pressure channel GPU map"))?;
            let solve_seconds = solve.elapsed().as_secs_f64();
            let read = Instant::now();
            let mapped = readback.slice(..).get_mapped_range();
            let at = bytes as usize;
            let flags = u32::from_le_bytes(mapped[at..at + 4].try_into().expect("four bytes"));
            let speed = f32::from_bits(u32::from_le_bytes(
                mapped[at + 4..at + 8].try_into().expect("four bytes"),
            ));
            if flags != 0 || !speed.is_finite() {
                gpu_status.set(flags);
                return Err(Error::Numerical("pressure channel GPU retarget state"));
            }
            let device_seconds = if query.is_some() {
                let a =
                    u64::from_le_bytes(mapped[at + 16..at + 24].try_into().expect("eight bytes"));
                let b =
                    u64::from_le_bytes(mapped[at + 24..at + 32].try_into().expect("eight bytes"));
                if b < a {
                    return Err(Error::Numerical("pressure channel GPU timestamps"));
                }
                Some((b - a) as f64 * f64::from(self.queue.get_timestamp_period()) * 1e-9)
            } else {
                None
            };
            let mut pos = 0usize;
            for x in [0, nx - 1] {
                for z in 0..nz {
                    if cancelled() {
                        return Err(Error::Cancelled);
                    }
                    for y in 0..ny {
                        let dst = super::index(x, y, z, nx, ny);
                        for q in 0..Q {
                            probe.state.shifted[dst + q] = f32::from_le_bytes(
                                mapped[pos..pos + 4].try_into().expect("four bytes"),
                            );
                            pos += 4;
                        }
                        moments(&probe.state.shifted[dst..dst + Q])?;
                        super::physical(&probe.state.shifted[dst..dst + Q])?;
                    }
                }
            }
            drop(mapped);
            readback.unmap();
            if cancelled() {
                return Err(Error::Cancelled);
            }
            probe.diagnostics.maximum_mach = f64::from(floor.max(speed)).sqrt() * 3f64.sqrt();
            Ok(Timing {
                input_setup_seconds,
                solve_seconds,
                readback_seconds: read.elapsed().as_secs_f64(),
                device_seconds,
                allocated_buffer_bytes: allocated,
                chunks: 1,
            })
        })();
        let scope_result = pop_scopes(&self.device);
        result.and_then(|v| {
            scope_result?;
            Ok(v)
        })
    }
    /// GPU work is submitted in chunks of at most 64 steps. Cancellation cannot
    /// preempt a submitted chunk and the borrowed committed state is untouched.
    pub fn trial(
        &self,
        committed: &PressureChannelState,
        schedule: &[PressureSample],
        cancelled: impl Fn() -> bool,
    ) -> std::result::Result<(PressureChannelTrial, Timing), Failure> {
        let progress = Cell::new(0usize);
        let status = Cell::new(0u32);
        self.trial_inner(committed, schedule, cancelled, &progress, &status)
            .map_err(|cause| Failure {
                cause,
                completed_steps: progress.get(),
                failing_cell: None,
                gpu_status: (status.get() != 0).then_some(status.get()),
            })
    }
    fn trial_inner(
        &self,
        committed: &PressureChannelState,
        schedule: &[PressureSample],
        cancelled: impl Fn() -> bool,
        progress: &Cell<usize>,
        gpu_status: &Cell<u32>,
    ) -> Result<(PressureChannelTrial, Timing)> {
        if !committed.committed {
            return Err(Error::InvalidInput("pressure channel staged state"));
        }
        let cfg = &committed.config;
        let steps = schedule.len();
        cfg.check_steps(steps)?;
        let (cells, pressure_scale, mass_scale) = validate_config(cfg)?;
        let final_steps = committed
            .steps
            .checked_add(steps)
            .filter(|&v| (v as f64 * cfg.timestep_s).is_finite())
            .ok_or(Error::ResourceLimit("pressure channel step or time"))?;
        let mut previous = committed.time_s();
        for offset in 1..=steps {
            let next = (committed.steps + offset) as f64 * cfg.timestep_s;
            if !next.is_finite() || next <= previous {
                return Err(Error::Numerical("pressure channel time cannot advance"));
            }
            previous = next;
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let mut targets = Vec::with_capacity(steps * 8);
        for sample in schedule {
            let a = sample.inlet_pa / pressure_scale;
            let b = sample.outlet_pa / pressure_scale;
            if !a.is_finite()
                || !b.is_finite()
                || !(-0.1..=0.1).contains(&a)
                || !(-0.1..=0.1).contains(&b)
            {
                return Err(Error::InvalidInput("pressure channel boundary pressure"));
            }
            targets.extend_from_slice(&(a as f32).to_le_bytes());
            targets.extend_from_slice(&(b as f32).to_le_bytes());
        }
        let _guard = self
            .operation
            .try_lock()
            .map_err(|_| Error::ResourceLimit("pressure channel GPU busy"))?;
        self.device
            .poll(wgpu::PollType::Poll)
            .map_err(|_| Error::Numerical("pressure channel GPU unavailable"))?;
        if self.lost.load(Ordering::Acquire) {
            return Err(Error::Numerical("pressure channel GPU device lost"));
        }
        let (initial_mass, initial_peak) = checked_mass_and_peak(cfg, &committed.shifted, false)?;
        let groups = cells.div_ceil(64);
        let chunks = steps.div_ceil(CHUNK);
        let bytes = (cells * Q * 4) as u64;
        let ledger_bytes = (steps as u64)
            .checked_mul(groups as u64)
            .and_then(|v| v.checked_mul(16))
            .ok_or(Error::ResourceLimit("pressure channel GPU ledger"))?;
        let ts_bytes = if self.identity.timestamp_queries {
            (chunks * 16) as u64
        } else {
            0
        };
        let allocated = bytes
            .checked_mul(3)
            .and_then(|v| v.checked_add(ledger_bytes * 2))
            .and_then(|v| v.checked_add(targets.len() as u64 + 48 + 32 + 2 * ts_bytes))
            .filter(|&v| v <= MAX_GPU_BYTES)
            .ok_or(Error::ResourceLimit("pressure channel GPU buffer limit"))?;
        let parameters = cfg.parameters()?;
        let [nx, ny, nz] = cfg.dimensions;
        push_scopes(&self.device);
        let result = (|| {
            let setup = Instant::now();
            let mut input = Vec::with_capacity(bytes as usize);
            for &v in &committed.shifted {
                input.extend_from_slice(&v.to_le_bytes());
            }
            let a = upload(
                &self.device,
                &self.queue,
                "pressure channel initial",
                &input,
                wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
            );
            let b = self.device.create_buffer(&wgpu::BufferDescriptor {
                label: Some("pressure channel trial"),
                size: bytes,
                usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
                mapped_at_creation: false,
            });
            let ledger = self.device.create_buffer(&wgpu::BufferDescriptor {
                label: Some("pressure channel step ledger"),
                size: ledger_bytes,
                usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
                mapped_at_creation: false,
            });
            let diag = upload(
                &self.device,
                &self.queue,
                "pressure channel diagnostics",
                &[0; 16],
                wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
            );
            let pressure = upload(
                &self.device,
                &self.queue,
                "pressure channel schedule",
                &targets,
                wgpu::BufferUsages::STORAGE,
            );
            let mut param = Vec::with_capacity(48);
            for v in [
                nx as u32,
                ny as u32,
                nz as u32,
                groups as u32,
                steps as u32,
                u32::from(committed.collision_mode == CollisionMode::RestMassCorrection),
                0,
                0,
            ] {
                param.extend_from_slice(&v.to_le_bytes());
            }
            for v in [parameters.omega, offset(), 0., 0.] {
                param.extend_from_slice(&v.to_le_bytes());
            }
            let uniform = upload(
                &self.device,
                &self.queue,
                "pressure channel params",
                &param,
                wgpu::BufferUsages::UNIFORM,
            );
            let bind = |old: &wgpu::Buffer, next: &wgpu::Buffer| {
                self.device.create_bind_group(&wgpu::BindGroupDescriptor {
                    label: Some("pressure channel swap"),
                    layout: &self.layout,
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
                            resource: uniform.as_entire_binding(),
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
                            resource: pressure.as_entire_binding(),
                        },
                    ],
                })
            };
            let forward = bind(&a, &b);
            let reverse = bind(&b, &a);
            let query = self.identity.timestamp_queries.then(|| {
                self.device.create_query_set(&wgpu::QuerySetDescriptor {
                    label: Some("pressure channel timestamps"),
                    ty: wgpu::QueryType::Timestamp,
                    count: (chunks * 2) as u32,
                })
            });
            let resolved = query.as_ref().map(|_| {
                self.device.create_buffer(&wgpu::BufferDescriptor {
                    label: Some("pressure channel timestamp resolve"),
                    size: ts_bytes,
                    usage: wgpu::BufferUsages::QUERY_RESOLVE | wgpu::BufferUsages::COPY_SRC,
                    mapped_at_creation: false,
                })
            });
            let chunk_read = self.device.create_buffer(&wgpu::BufferDescriptor {
                label: Some("pressure channel chunk readback"),
                size: 16,
                usage: wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::MAP_READ,
                mapped_at_creation: false,
            });
            let readback = self.device.create_buffer(&wgpu::BufferDescriptor {
                label: Some("pressure channel final readback"),
                size: bytes + ledger_bytes + 16 + ts_bytes,
                usage: wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::MAP_READ,
                mapped_at_creation: false,
            });
            let setup_scopes = pop_scopes(&self.device);
            push_scopes(&self.device);
            setup_scopes?;
            wait(&self.device, self.queue.submit([]))?;
            if self.lost.load(Ordering::Acquire) {
                return Err(Error::Numerical("pressure channel GPU device lost"));
            }
            let input_setup_seconds = setup.elapsed().as_secs_f64();
            let solve = Instant::now();
            let mut done = 0;
            for chunk in 0..chunks {
                if cancelled() {
                    return Err(Error::Cancelled);
                }
                let count = CHUNK.min(steps - done);
                let mut encoder =
                    self.device
                        .create_command_encoder(&wgpu::CommandEncoderDescriptor {
                            label: Some("pressure channel chunk"),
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
                            label: Some("pressure channel interior"),
                            timestamp_writes: ts,
                        });
                        pass.set_pipeline(&self.interior);
                        pass.set_bind_group(0, binding, &[]);
                        pass.dispatch_workgroups(groups as u32, 1, 1);
                    }
                    {
                        let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor {
                            label: Some("pressure channel boundary"),
                            timestamp_writes: None,
                        });
                        pass.set_pipeline(&self.boundary);
                        pass.set_bind_group(0, binding, &[]);
                        pass.dispatch_workgroups((2 * ny * nz).div_ceil(64) as u32, 1, 1);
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
                            label: Some("pressure channel clock"),
                            timestamp_writes: ts,
                        });
                        pass.set_pipeline(&self.clock);
                        pass.set_bind_group(0, binding, &[]);
                        pass.dispatch_workgroups(1, 1, 1);
                    }
                }
                encoder.copy_buffer_to_buffer(&diag, 0, &chunk_read, 0, 16);
                let submission = self.queue.submit([encoder.finish()]);
                let (sender, receiver) = mpsc::sync_channel(1);
                chunk_read
                    .slice(..)
                    .map_async(wgpu::MapMode::Read, move |r| {
                        let _ = sender.send(r);
                    });
                wait(&self.device, submission)?;
                if self.lost.load(Ordering::Acquire) {
                    return Err(Error::Numerical("pressure channel GPU device lost"));
                }
                receiver
                    .recv_timeout(Duration::from_secs(1))
                    .map_err(|_| Error::Numerical("pressure channel GPU chunk timeout"))?
                    .map_err(|_| Error::Numerical("pressure channel GPU chunk map"))?;
                let mapped = chunk_read.slice(..).get_mapped_range();
                let flags = u32::from_le_bytes(mapped[0..4].try_into().expect("four bytes"));
                let speed = f32::from_bits(u32::from_le_bytes(
                    mapped[4..8].try_into().expect("four bytes"),
                ));
                let actual = u32::from_le_bytes(mapped[8..12].try_into().expect("four bytes"));
                drop(mapped);
                chunk_read.unmap();
                if flags != 0 || !speed.is_finite() || actual as usize != done + count {
                    gpu_status.set(flags);
                    return Err(Error::Numerical("pressure channel GPU intermediate state"));
                }
                done += count;
                progress.set(done);
            }
            if cancelled() {
                return Err(Error::Cancelled);
            }
            let solve_seconds = solve.elapsed().as_secs_f64();
            let read = Instant::now();
            let mut encoder = self
                .device
                .create_command_encoder(&wgpu::CommandEncoderDescriptor {
                    label: Some("pressure channel final readback"),
                });
            encoder.copy_buffer_to_buffer(
                if steps.is_multiple_of(2) { &a } else { &b },
                0,
                &readback,
                0,
                bytes,
            );
            encoder.copy_buffer_to_buffer(&ledger, 0, &readback, bytes, ledger_bytes);
            encoder.copy_buffer_to_buffer(&diag, 0, &readback, bytes + ledger_bytes, 16);
            if let (Some(query), Some(resolved)) = (&query, &resolved) {
                encoder.resolve_query_set(query, 0..(chunks * 2) as u32, resolved, 0);
                encoder.copy_buffer_to_buffer(
                    resolved,
                    0,
                    &readback,
                    bytes + ledger_bytes + 16,
                    ts_bytes,
                );
            }
            let submission = self.queue.submit([encoder.finish()]);
            let (sender, receiver) = mpsc::sync_channel(1);
            readback.slice(..).map_async(wgpu::MapMode::Read, move |r| {
                let _ = sender.send(r);
            });
            wait(&self.device, submission)?;
            if self.lost.load(Ordering::Acquire) {
                return Err(Error::Numerical("pressure channel GPU device lost"));
            }
            receiver
                .recv_timeout(Duration::from_secs(1))
                .map_err(|_| Error::Numerical("pressure channel GPU map timeout"))?
                .map_err(|_| Error::Numerical("pressure channel GPU map"))?;
            let mapped = readback.slice(..).get_mapped_range();
            let e = bytes as usize;
            let l = (bytes + ledger_bytes) as usize;
            let flags = u32::from_le_bytes(mapped[l..l + 4].try_into().expect("four bytes"));
            let speed = f32::from_bits(u32::from_le_bytes(
                mapped[l + 4..l + 8].try_into().expect("four bytes"),
            ));
            if flags != 0 || !speed.is_finite() {
                gpu_status.set(flags);
                return Err(Error::Numerical("pressure channel GPU intermediate state"));
            }
            let values: Vec<f32> = mapped[..e]
                .as_chunks::<4>()
                .0
                .iter()
                .map(|v| f32::from_le_bytes(*v))
                .collect();
            let data: Vec<f32> = mapped[e..l]
                .as_chunks::<4>()
                .0
                .iter()
                .map(|v| f32::from_le_bytes(*v))
                .collect();
            if data.iter().any(|value| !value.is_finite()) {
                return Err(Error::Numerical("pressure channel GPU ledger"));
            }
            let device_seconds = if query.is_some() {
                let stamps: Vec<u64> = mapped[l + 16..]
                    .as_chunks::<8>()
                    .0
                    .iter()
                    .map(|v| u64::from_le_bytes(*v))
                    .collect();
                if stamps.as_chunks::<2>().0.iter().any(|v| v[1] < v[0]) {
                    return Err(Error::Numerical("pressure channel GPU timestamps"));
                }
                Some(
                    stamps
                        .as_chunks::<2>()
                        .0
                        .iter()
                        .map(|v| (v[1] - v[0]) as f64)
                        .sum::<f64>()
                        * f64::from(self.queue.get_timestamp_period())
                        * 1e-9,
                )
            } else {
                None
            };
            drop(mapped);
            readback.unmap();
            let (final_mass, _) = checked_mass_and_peak(cfg, &values, true)?;
            let mut exchanges = Vec::with_capacity(steps);
            let mut interior_peak = initial_peak;
            for (step, block) in data.chunks_exact(groups * 4).enumerate() {
                let mut sums = [0f64; 3];
                for group in block.as_chunks::<4>().0 {
                    if steps == 1 {
                        interior_peak = interior_peak.max(group[3]);
                    }
                    for i in 0..3 {
                        sums[i] += f64::from(group[i]);
                    }
                }
                let inlet = -sums[0] * mass_scale;
                let outlet = -sums[1] * mass_scale;
                let collision = sums[2] * mass_scale;
                let exchange = StepExchange {
                    end_time_s: (committed.steps + step + 1) as f64 * cfg.timestep_s,
                    inlet_outward_mass_kg: inlet,
                    outlet_outward_mass_kg: outlet,
                    inlet_outward_nominal_m3_s: inlet / cfg.density_kg_m3 / cfg.timestep_s,
                    outlet_outward_nominal_m3_s: outlet / cfg.density_kg_m3 / cfg.timestep_s,
                    collision_mass_change_kg: collision,
                };
                if [
                    exchange.end_time_s,
                    inlet,
                    outlet,
                    collision,
                    exchange.inlet_outward_nominal_m3_s,
                    exchange.outlet_outward_nominal_m3_s,
                ]
                .iter()
                .any(|v| !v.is_finite())
                {
                    return Err(Error::Numerical("pressure channel GPU exchange"));
                }
                exchanges.push(exchange);
            }
            if exchanges.len() != steps {
                return Err(Error::Numerical("pressure channel GPU ledger shape"));
            }
            let net = exchanges
                .iter()
                .map(|x| {
                    x.inlet_outward_mass_kg + x.outlet_outward_mass_kg - x.collision_mass_change_kg
                })
                .sum::<f64>();
            let residual = (final_mass - initial_mass) * mass_scale + net;
            if !residual.is_finite()
                || !(initial_mass * mass_scale).is_finite()
                || initial_mass * mass_scale <= 0.
                || !(final_mass * mass_scale).is_finite()
            {
                return Err(Error::Numerical("pressure channel GPU mass ledger"));
            }
            let trial = PressureChannelTrial {
                retarget_provenance: (steps == 1).then(|| RetargetProvenance::Vulkan {
                    floor: interior_peak,
                    device: Arc::clone(&self.provenance),
                }),
                state: PressureChannelState {
                    config: cfg.clone(),
                    shifted: values,
                    steps: final_steps,
                    collision_mode: committed.collision_mode,
                    committed: false,
                },
                diagnostics: ChannelDiagnostics {
                    steps,
                    initial_interior_mass_kg: initial_mass * mass_scale,
                    final_interior_mass_kg: final_mass * mass_scale,
                    mass_balance_residual_kg: residual,
                    maximum_mach: f64::from(initial_peak.max(speed)).sqrt() * 3f64.sqrt(),
                    exchanges,
                },
            };
            Ok((
                trial,
                Timing {
                    input_setup_seconds,
                    solve_seconds,
                    readback_seconds: read.elapsed().as_secs_f64(),
                    device_seconds,
                    allocated_buffer_bytes: allocated,
                    chunks,
                },
            ))
        })();
        let scope_result = pop_scopes(&self.device);
        result.and_then(|v| {
            scope_result?;
            Ok(v)
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::Config;
    use std::sync::atomic::AtomicUsize;
    fn state() -> PressureChannelState {
        let cfg = Config {
            dimensions: [8, 6, 5],
            spacing_m: 0.0005,
            timestep_s: 0.2 / 91.,
            density_kg_m3: 1060.,
            dynamic_viscosity_pa_s: 0.004,
            acceleration_x_m_s2: 0.,
            wall_y: true,
        };
        let cells = cfg.cells().unwrap();
        PressureChannelState::initialize(cfg, &vec![1.; cells], &vec![[0.; 3]; cells]).unwrap()
    }
    fn schedule(n: usize) -> Vec<PressureSample> {
        vec![
            PressureSample {
                inlet_pa: 0.05,
                outlet_pa: -0.03
            };
            n
        ]
    }

    #[test]
    fn fused_validation_preserves_mass_peak_and_rejects_invalid_populations() {
        let state = state();
        let mut values = state.shifted.clone();
        for (i, g) in values.as_chunks_mut::<Q>().0.iter_mut().enumerate() {
            g[0] += ((i % 7) as f32 - 3.) * 1e-6;
        }
        let expected_mass = state.interior_mass(&values).unwrap();
        let mut expected_peak = 0f32;
        for g in values.as_chunks::<Q>().0 {
            let (_, u) = moments(g).unwrap();
            super::super::physical(g).unwrap();
            expected_peak = expected_peak.max(u.iter().map(|v| v * v).sum());
        }
        assert_eq!(
            checked_mass_and_peak(&state.config, &values, false).unwrap(),
            (expected_mass, expected_peak)
        );
        assert_eq!(
            checked_mass_and_peak(&state.config, &values, true).unwrap(),
            (expected_mass, expected_peak)
        );
        values[0] = f32::NAN;
        assert!(checked_mass_and_peak(&state.config, &values, true).is_err());
        assert!(checked_mass_and_peak(&state.config, &values, false).is_err());
    }

    #[test]
    #[ignore = "requires hardware Vulkan"]
    fn retarget_busy_and_simulated_loss_leave_original_unchanged() {
        let state = state();
        let before = state.shifted_populations().to_vec();
        let gpu = PressureChannelGpu::new_vulkan().unwrap();
        let probe = gpu.trial(&state, &schedule(1), || false).unwrap().0;
        let guard = gpu.operation.lock().unwrap();
        let busy = gpu.retarget(probe, schedule(1)[0], || false).unwrap_err();
        assert!(matches!(busy.cause, Error::ResourceLimit(_)));
        drop(guard);
        let probe = gpu.trial(&state, &schedule(1), || false).unwrap().0;
        gpu.lost.store(true, Ordering::Release);
        let lost = gpu.retarget(probe, schedule(1)[0], || false).unwrap_err();
        assert!(matches!(lost.cause, Error::Numerical(_)));
        assert_eq!(state.shifted_populations(), before);
        assert_eq!(state.steps(), 0);
    }

    #[test]
    #[ignore = "requires hardware Vulkan"]
    fn device_destroyed_before_trial_preserves_state() {
        let state = state();
        let before = state.shifted_populations().to_vec();
        let gpu = PressureChannelGpu::new_vulkan().unwrap();
        gpu.device.destroy();
        let f = gpu.trial(&state, &schedule(1), || false).unwrap_err();
        assert_eq!(f.completed_steps, 0);
        assert_eq!(state.shifted_populations(), before);
        assert_eq!(state.steps(), 0);
    }

    #[test]
    #[ignore = "requires hardware Vulkan"]
    fn device_destroyed_before_submission_preserves_state() {
        let state = state();
        let before = state.shifted_populations().to_vec();
        let gpu = PressureChannelGpu::new_vulkan().unwrap();
        let calls = AtomicUsize::new(0);
        let result = gpu.trial(&state, &schedule(1), || {
            if calls.fetch_add(1, Ordering::SeqCst) == 1 {
                gpu.device.destroy();
            }
            false
        });
        assert!(result.is_err());
        assert_eq!(state.shifted_populations(), before);
        assert_eq!(state.steps(), 0);
    }

    #[test]
    #[ignore = "requires hardware Vulkan"]
    fn device_destroyed_after_chunk_reports_completed_steps() {
        let state = state();
        let before = state.shifted_populations().to_vec();
        let gpu = PressureChannelGpu::new_vulkan().unwrap();
        let calls = AtomicUsize::new(0);
        let result = gpu
            .trial(&state, &schedule(65), || {
                if calls.fetch_add(1, Ordering::SeqCst) == 2 {
                    gpu.device.destroy();
                }
                false
            })
            .unwrap_err();
        assert_eq!(result.completed_steps, 64);
        assert_eq!(state.shifted_populations(), before);
        assert_eq!(state.steps(), 0);
    }
}
