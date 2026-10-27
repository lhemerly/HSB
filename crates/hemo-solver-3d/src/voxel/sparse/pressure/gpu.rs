//! Hardware Vulkan execution of compact pressure-node trials.
use super::super::{MAX_FLUID_UPDATES, MAX_STEPS, SparseState};
use super::{
    Diagnostics, PortPressure, PortTransfer, PressureState, StepExchange, Trial, density, moments,
};
use crate::{
    OPPOSITE, Q,
    voxel::{CollisionMode, Failure},
};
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
const MAX_GPU_BYTES: u64 = 128 * 1024 * 1024;
const CHUNK: usize = 64;
#[derive(Debug, Clone)]
pub struct Identity {
    pub name: String,
    pub backend: String,
    pub device_type: String,
    pub vendor: u32,
    pub device: u32,
    pub driver: String,
    pub driver_info: String,
    pub timestamp_queries: bool,
}
#[derive(Debug)]
pub struct Timing {
    pub input_setup_seconds: f64,
    pub solve_seconds: f64,
    pub readback_seconds: f64,
    pub device_seconds: Option<f64>,
    pub allocated_buffer_bytes: u64,
    pub chunks: usize,
    pub chunk_capacity: usize,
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
fn push_scopes(d: &wgpu::Device) {
    for f in [
        wgpu::ErrorFilter::OutOfMemory,
        wgpu::ErrorFilter::Internal,
        wgpu::ErrorFilter::Validation,
    ] {
        d.push_error_scope(f);
    }
}
fn pop_scopes(d: &wgpu::Device) -> Result<()> {
    let mut failed = false;
    for _ in 0..3 {
        failed |= pollster::block_on(d.pop_error_scope()).is_some();
    }
    if failed {
        Err(Error::Numerical(
            "compact pressure GPU allocation or validation",
        ))
    } else {
        Ok(())
    }
}
fn wait(d: &wgpu::Device, s: wgpu::SubmissionIndex) -> Result<()> {
    d.poll(wgpu::PollType::Wait {
        submission_index: Some(s),
        timeout: Some(Duration::from_secs(120)),
    })
    .map_err(|_| Error::Numerical("compact pressure GPU completion"))?;
    Ok(())
}
fn upload(
    d: &wgpu::Device,
    q: &wgpu::Queue,
    label: &str,
    bytes: &[u8],
    usage: wgpu::BufferUsages,
) -> wgpu::Buffer {
    let b = d.create_buffer(&wgpu::BufferDescriptor {
        label: Some(label),
        size: bytes.len() as u64,
        usage: usage | wgpu::BufferUsages::COPY_DST,
        mapped_at_creation: false,
    });
    q.write_buffer(&b, 0, bytes);
    b
}
fn map_wait(
    d: &wgpu::Device,
    b: &wgpu::Buffer,
    submission: wgpu::SubmissionIndex,
    lost: &AtomicBool,
) -> Result<()> {
    let (tx, rx) = mpsc::sync_channel(1);
    b.slice(..).map_async(wgpu::MapMode::Read, move |r| {
        let _ = tx.send(r);
    });
    wait(d, submission)?;
    if lost.load(Ordering::Acquire) {
        return Err(Error::Numerical("compact pressure GPU device lost"));
    }
    rx.recv_timeout(Duration::from_secs(1))
        .map_err(|_| Error::Numerical("compact pressure GPU map timeout"))?
        .map_err(|_| Error::Numerical("compact pressure GPU map"))?;
    Ok(())
}
pub struct PressureGpu {
    device: wgpu::Device,
    queue: wgpu::Queue,
    layout: wgpu::BindGroupLayout,
    interior: wgpu::ComputePipeline,
    boundary: wgpu::ComputePipeline,
    transfer: wgpu::ComputePipeline,
    clock: wgpu::ComputePipeline,
    identity: Identity,
    operation: Mutex<()>,
    lost: Arc<AtomicBool>,
}
impl PressureGpu {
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
        .map_err(|_| Error::Unsupported("compact pressure Vulkan adapter"))?;
        let info = adapter.get_info();
        if !matches!(
            info.device_type,
            wgpu::DeviceType::DiscreteGpu | wgpu::DeviceType::IntegratedGpu
        ) {
            return Err(Error::Unsupported(
                "compact pressure hardware Vulkan required",
            ));
        }
        let timestamp = adapter.features().contains(wgpu::Features::TIMESTAMP_QUERY);
        let (device, queue) = pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor {
            label: Some("compact pressure GPU"),
            required_features: if timestamp {
                wgpu::Features::TIMESTAMP_QUERY
            } else {
                wgpu::Features::empty()
            },
            ..Default::default()
        }))
        .map_err(|_| Error::Unsupported("compact pressure GPU device"))?;
        let lost = Arc::new(AtomicBool::new(false));
        let callback = Arc::clone(&lost);
        device.set_device_lost_callback(move |_, _| callback.store(true, Ordering::Release));
        push_scopes(&device);
        let layout = device.create_bind_group_layout(&wgpu::BindGroupLayoutDescriptor {
            label: Some("compact pressure layout"),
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
                storage(4, true),
                storage(5, true),
                storage(6, false),
            ],
        });
        let pl = device.create_pipeline_layout(&wgpu::PipelineLayoutDescriptor {
            label: Some("compact pressure pipeline"),
            bind_group_layouts: &[&layout],
            push_constant_ranges: &[],
        });
        let module = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("compact pressure shader"),
            source: wgpu::ShaderSource::Wgsl(SHADER.into()),
        });
        let create = |entry| {
            device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
                label: Some(entry),
                layout: Some(&pl),
                module: &module,
                entry_point: Some(entry),
                compilation_options: Default::default(),
                cache: None,
            })
        };
        let interior = create("interior");
        let boundary = create("boundary");
        let transfer = create("transfer");
        let clock = create("advance_clock");
        pop_scopes(&device)?;
        Ok(Self {
            device,
            queue,
            layout,
            interior,
            boundary,
            transfer,
            clock,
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
    /// GPU work is chunked; cancellation does not preempt an in-flight chunk.
    pub fn trial(
        &self,
        state: &PressureState,
        schedule: &[Vec<PortPressure>],
        cancelled: impl Fn() -> bool,
    ) -> std::result::Result<(Trial, Timing), Failure> {
        let progress = Cell::new(0usize);
        let status = Cell::new(0u32);
        self.trial_inner(state, schedule, cancelled, &progress, &status)
            .map_err(|cause| Failure {
                cause,
                completed_steps: progress.get(),
                failing_cell: None,
                gpu_status: (status.get() != 0).then_some(status.get()),
            })
    }
    fn trial_inner(
        &self,
        state: &PressureState,
        schedule: &[Vec<PortPressure>],
        cancelled: impl Fn() -> bool,
        progress: &Cell<usize>,
        gpu_status: &Cell<u32>,
    ) -> Result<(Trial, Timing)> {
        if !state.is_committed() {
            return Err(Error::InvalidInput("pressure boundary staged state"));
        }
        let d = &state.domain.inner;
        let cfg = d.base.config();
        let steps = schedule.len();
        let cells = d.base.fluid_cells();
        let ports = d.ports.len();
        if steps == 0
            || steps > MAX_STEPS
            || cells
                .checked_mul(steps)
                .is_none_or(|x| x > MAX_FLUID_UPDATES)
            || ports.checked_mul(steps).is_none_or(|x| x > 1_000_000)
        {
            return Err(Error::ResourceLimit("pressure boundary work"));
        }
        let final_steps = state
            .state
            .steps
            .checked_add(steps)
            .ok_or(Error::ResourceLimit("pressure boundary steps"))?;
        for i in state.state.steps..final_steps {
            let a = i as f64 * cfg.timestep_s;
            let b = (i + 1) as f64 * cfg.timestep_s;
            if !a.is_finite() || !b.is_finite() || b <= a {
                return Err(Error::Numerical("pressure boundary time cannot advance"));
            }
        }
        let mut targets = Vec::with_capacity(steps * ports);
        for (i, row) in schedule.iter().enumerate() {
            if i & 63 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            if row.len() != ports {
                return Err(Error::InvalidInput("pressure boundary schedule length"));
            }
            let mut vals = vec![None; ports];
            for p in row {
                let index = d
                    .ports
                    .binary_search(&p.port_id)
                    .map_err(|_| Error::InvalidInput("pressure boundary schedule port"))?;
                let delta = p.gauge_pa / d.pressure_scale;
                if !delta.is_finite()
                    || !(-0.1..=0.1).contains(&delta)
                    || vals[index].replace(delta as f32).is_some()
                {
                    return Err(Error::InvalidInput("pressure boundary schedule value"));
                }
            }
            targets.extend(vals.into_iter().map(|x| x.expect("complete unique ports")));
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let _guard = self
            .operation
            .try_lock()
            .map_err(|_| Error::ResourceLimit("compact pressure GPU busy"))?;
        self.device
            .poll(wgpu::PollType::Poll)
            .map_err(|_| Error::Numerical("compact pressure GPU unavailable"))?;
        if self.lost.load(Ordering::Acquire) {
            return Err(Error::Numerical("compact pressure GPU device lost"));
        }
        let initial_mass = state.interior_mass(&state.state.shifted)?;
        let mut initial_peak = 0f32;
        for g in state.state.shifted.chunks_exact(Q) {
            let (_, u) = moments(g)?;
            initial_peak = initial_peak.max(u.iter().map(|v| v * v).sum());
        }
        let sources = d.base.pull_sources();
        let boundary_offset = sources.len();
        let node_offset = boundary_offset
            .checked_add(cells)
            .ok_or(Error::ResourceLimit("compact pressure metadata"))?;
        let link_offset = node_offset
            .checked_add(
                d.nodes
                    .len()
                    .checked_mul(4)
                    .ok_or(Error::ResourceLimit("compact pressure metadata"))?,
            )
            .ok_or(Error::ResourceLimit("compact pressure metadata"))?;
        if link_offset
            .checked_mul(4)
            .is_none_or(|x| x as u64 > MAX_GPU_BYTES)
        {
            return Err(Error::ResourceLimit("compact pressure metadata"));
        }
        let mut metadata = Vec::<u32>::with_capacity(link_offset);
        metadata.extend_from_slice(sources);
        metadata.extend(
            d.boundary_port
                .iter()
                .map(|x| x.map_or(u32::MAX, |v| v as u32)),
        );
        for node in &d.nodes {
            metadata.extend([
                node.compact as u32,
                node.interior as u32,
                node.port as u32,
                node.cap_fraction.to_bits(),
            ]);
        }
        let mut link_ports = Vec::<usize>::new();
        for (i, mark) in d.boundary_port.iter().enumerate() {
            if i & 4095 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            if mark.is_some() {
                continue;
            }
            for q in 1..Q {
                let source = sources[i * Q + q] as usize;
                if let Some(port) = d.boundary_port[source / Q] {
                    if metadata
                        .len()
                        .checked_add(3)
                        .and_then(|x| x.checked_mul(4))
                        .is_none_or(|x| x as u64 > MAX_GPU_BYTES)
                    {
                        return Err(Error::ResourceLimit("compact pressure metadata"));
                    }
                    metadata.extend([source as u32, (i * Q + OPPOSITE[q]) as u32, port as u32]);
                    link_ports.push(port);
                }
            }
        }
        let links = link_ports.len();
        if links == 0 || links.div_ceil(64) > 65535 {
            return Err(Error::ResourceLimit(
                "compact pressure GPU transfer dispatch",
            ));
        }
        let stride = cells
            .checked_add(links)
            .ok_or(Error::ResourceLimit("compact pressure ledger"))?;
        let population_bytes = (cells * Q * 4) as u64;
        let meta_bytes = (metadata.len() * 4) as u64;
        let target_bytes = (targets.len() * 4) as u64;
        let mut chosen = None;
        for capacity in (1..=CHUNK.min(steps)).rev() {
            let chunks = steps.div_ceil(capacity);
            let timestamp = self.identity.timestamp_queries && chunks * 2 <= 8192;
            let ts = if timestamp { (chunks * 16) as u64 } else { 0 };
            let ledger = (capacity as u64)
                .checked_mul(stride as u64)
                .and_then(|v| v.checked_mul(4))
                .ok_or(Error::ResourceLimit("compact pressure ledger"))?;
            let allocated = population_bytes
                .checked_mul(3)
                .and_then(|x| x.checked_add(meta_bytes))
                .and_then(|x| x.checked_add(target_bytes))
                .and_then(|x| x.checked_add(ledger * 2))
                .and_then(|x| x.checked_add(64 + 16 + 16 + 2 * ts))
                .ok_or(Error::ResourceLimit("compact pressure GPU buffers"))?;
            if allocated <= MAX_GPU_BYTES {
                chosen = Some((capacity, chunks, timestamp, ts, ledger, allocated));
                break;
            }
        }
        let (capacity, chunks, timestamp, ts_bytes, ledger_bytes, allocated) =
            chosen.ok_or(Error::ResourceLimit("compact pressure GPU buffers"))?;
        push_scopes(&self.device);
        let result = (|| {
            let setup = Instant::now();
            let mut raw = Vec::with_capacity(population_bytes as usize);
            for &x in &state.state.shifted {
                raw.extend_from_slice(&x.to_le_bytes());
            }
            let a = upload(
                &self.device,
                &self.queue,
                "compact pressure old",
                &raw,
                wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
            );
            drop(raw);
            let b = self.device.create_buffer(&wgpu::BufferDescriptor {
                label: Some("compact pressure next"),
                size: population_bytes,
                usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
                mapped_at_creation: false,
            });
            let mut data = Vec::with_capacity(meta_bytes as usize);
            for &x in &metadata {
                data.extend_from_slice(&x.to_le_bytes());
            }
            let meta = upload(
                &self.device,
                &self.queue,
                "compact pressure metadata",
                &data,
                wgpu::BufferUsages::STORAGE,
            );
            drop(data);
            let mut data = Vec::with_capacity(target_bytes as usize);
            for &x in &targets {
                data.extend_from_slice(&x.to_le_bytes());
            }
            let target_buffer = upload(
                &self.device,
                &self.queue,
                "compact pressure targets",
                &data,
                wgpu::BufferUsages::STORAGE,
            );
            drop(data);
            let mut param = Vec::with_capacity(64);
            for x in [
                cells as u32,
                d.nodes.len() as u32,
                ports as u32,
                links as u32,
                boundary_offset as u32,
                node_offset as u32,
                link_offset as u32,
                stride as u32,
                steps as u32,
                capacity as u32,
                u32::from(state.state.mode == CollisionMode::RestMassCorrection),
                0,
            ] {
                param.extend_from_slice(&x.to_le_bytes());
            }
            for x in [
                d.base.inner.omega,
                super::super::super::weight_offset(),
                0.,
                0.,
            ] {
                param.extend_from_slice(&x.to_le_bytes());
            }
            let params = upload(
                &self.device,
                &self.queue,
                "compact pressure parameters",
                &param,
                wgpu::BufferUsages::UNIFORM,
            );
            let diag = upload(
                &self.device,
                &self.queue,
                "compact pressure diagnostics",
                &[0u8; 16],
                wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
            );
            let ledger = self.device.create_buffer(&wgpu::BufferDescriptor {
                label: Some("compact pressure ledger"),
                size: ledger_bytes,
                usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
                mapped_at_creation: false,
            });
            let chunk_read = self.device.create_buffer(&wgpu::BufferDescriptor {
                label: Some("compact pressure chunk readback"),
                size: ledger_bytes + 16,
                usage: wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::MAP_READ,
                mapped_at_creation: false,
            });
            let bind = |old: &wgpu::Buffer, next: &wgpu::Buffer| {
                self.device.create_bind_group(&wgpu::BindGroupDescriptor {
                    label: Some("compact pressure bindings"),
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
                            resource: params.as_entire_binding(),
                        },
                        wgpu::BindGroupEntry {
                            binding: 3,
                            resource: diag.as_entire_binding(),
                        },
                        wgpu::BindGroupEntry {
                            binding: 4,
                            resource: meta.as_entire_binding(),
                        },
                        wgpu::BindGroupEntry {
                            binding: 5,
                            resource: target_buffer.as_entire_binding(),
                        },
                        wgpu::BindGroupEntry {
                            binding: 6,
                            resource: ledger.as_entire_binding(),
                        },
                    ],
                })
            };
            let forward = bind(&a, &b);
            let reverse = bind(&b, &a);
            let query = timestamp.then(|| {
                self.device.create_query_set(&wgpu::QuerySetDescriptor {
                    label: Some("compact pressure timestamps"),
                    ty: wgpu::QueryType::Timestamp,
                    count: (chunks * 2) as u32,
                })
            });
            let resolved = query.as_ref().map(|_| {
                self.device.create_buffer(&wgpu::BufferDescriptor {
                    label: Some("compact pressure timestamp resolve"),
                    size: ts_bytes,
                    usage: wgpu::BufferUsages::QUERY_RESOLVE | wgpu::BufferUsages::COPY_SRC,
                    mapped_at_creation: false,
                })
            });
            let final_read = self.device.create_buffer(&wgpu::BufferDescriptor {
                label: Some("compact pressure final readback"),
                size: population_bytes + ts_bytes,
                usage: wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::MAP_READ,
                mapped_at_creation: false,
            });
            wait(&self.device, self.queue.submit([]))?;
            if self.lost.load(Ordering::Acquire) {
                return Err(Error::Numerical("compact pressure GPU device lost"));
            }
            let input_setup_seconds = setup.elapsed().as_secs_f64();
            let solve = Instant::now();
            let mut exchanges = Vec::with_capacity(steps);
            let mut offset = 0usize;
            let mut gpu_peak = 0f32;
            for chunk in 0..chunks {
                if cancelled() {
                    return Err(Error::Cancelled);
                }
                let count = capacity.min(steps - offset);
                let mut encoder =
                    self.device
                        .create_command_encoder(&wgpu::CommandEncoderDescriptor {
                            label: Some("compact pressure chunk"),
                        });
                for local in 0..count {
                    let binding = if (offset + local).is_multiple_of(2) {
                        &forward
                    } else {
                        &reverse
                    };
                    for (which, pipeline, groups) in [
                        (0, &self.transfer, links.div_ceil(64)),
                        (1, &self.interior, cells.div_ceil(64)),
                        (2, &self.boundary, d.nodes.len().div_ceil(64)),
                        (3, &self.clock, 1),
                    ] {
                        let writes = query.as_ref().and_then(|q| {
                            if (local == 0 && which == 0) || (local + 1 == count && which == 3) {
                                Some(wgpu::ComputePassTimestampWrites {
                                    query_set: q,
                                    beginning_of_pass_write_index: (local == 0 && which == 0)
                                        .then_some((chunk * 2) as u32),
                                    end_of_pass_write_index: (local + 1 == count && which == 3)
                                        .then_some((chunk * 2 + 1) as u32),
                                })
                            } else {
                                None
                            }
                        });
                        let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor {
                            label: Some("compact pressure pass"),
                            timestamp_writes: writes,
                        });
                        pass.set_pipeline(pipeline);
                        pass.set_bind_group(0, binding, &[]);
                        pass.dispatch_workgroups(groups as u32, 1, 1);
                    }
                }
                encoder.copy_buffer_to_buffer(&ledger, 0, &chunk_read, 0, ledger_bytes);
                encoder.copy_buffer_to_buffer(&diag, 0, &chunk_read, ledger_bytes, 16);
                let submission = self.queue.submit([encoder.finish()]);
                map_wait(&self.device, &chunk_read, submission, &self.lost)?;
                let mapped = chunk_read.slice(..).get_mapped_range();
                let at = ledger_bytes as usize;
                let flags = u32::from_le_bytes(mapped[at..at + 4].try_into().expect("four bytes"));
                let peak = f32::from_bits(u32::from_le_bytes(
                    mapped[at + 4..at + 8].try_into().expect("four bytes"),
                ));
                let clock =
                    u32::from_le_bytes(mapped[at + 8..at + 12].try_into().expect("four bytes"));
                if flags != 0 || !peak.is_finite() || clock as usize != offset + count {
                    gpu_status.set(flags);
                    drop(mapped);
                    chunk_read.unmap();
                    return Err(Error::Numerical("compact pressure GPU intermediate state"));
                }
                gpu_peak = gpu_peak.max(peak);
                for local in 0..count {
                    let begin = local * stride * 4;
                    let mut collision = 0f64;
                    for i in 0..cells {
                        let v = f32::from_le_bytes(
                            mapped[begin + i * 4..begin + i * 4 + 4]
                                .try_into()
                                .expect("four bytes"),
                        );
                        if !v.is_finite() {
                            return Err(Error::Numerical("compact pressure GPU ledger"));
                        }
                        collision += f64::from(v);
                    }
                    let mut sums = vec![0f64; ports];
                    for (i, &port) in link_ports.iter().enumerate() {
                        let at = begin + (cells + i) * 4;
                        let v =
                            f32::from_le_bytes(mapped[at..at + 4].try_into().expect("four bytes"));
                        if !v.is_finite() {
                            return Err(Error::Numerical("compact pressure GPU transfer"));
                        }
                        sums[port] += f64::from(v);
                    }
                    let mut out = Vec::with_capacity(ports);
                    for (i, &id) in d.ports.iter().enumerate() {
                        let mass = -sums[i] * d.mass_scale;
                        let nominal = mass / cfg.density_kg_m3 / cfg.timestep_s;
                        if !mass.is_finite() || !nominal.is_finite() {
                            return Err(Error::Numerical("compact pressure GPU transfer"));
                        }
                        out.push(PortTransfer {
                            port_id: id,
                            outward_mass_kg: mass,
                            outward_nominal_m3_s: nominal,
                        });
                    }
                    let mass = collision * d.mass_scale;
                    if !mass.is_finite() {
                        return Err(Error::Numerical("compact pressure GPU collision"));
                    }
                    exchanges.push(StepExchange {
                        end_time_s: (state.state.steps + offset + local + 1) as f64
                            * cfg.timestep_s,
                        ports: out,
                        collision_mass_change_kg: mass,
                    });
                }
                drop(mapped);
                chunk_read.unmap();
                offset += count;
                progress.set(offset);
            }
            if cancelled() {
                return Err(Error::Cancelled);
            }
            let solve_seconds = solve.elapsed().as_secs_f64();
            let read = Instant::now();
            let mut encoder = self
                .device
                .create_command_encoder(&wgpu::CommandEncoderDescriptor {
                    label: Some("compact pressure final"),
                });
            encoder.copy_buffer_to_buffer(
                if steps.is_multiple_of(2) { &a } else { &b },
                0,
                &final_read,
                0,
                population_bytes,
            );
            if let (Some(q), Some(r)) = (&query, &resolved) {
                encoder.resolve_query_set(q, 0..(chunks * 2) as u32, r, 0);
                encoder.copy_buffer_to_buffer(r, 0, &final_read, population_bytes, ts_bytes);
            }
            let submission = self.queue.submit([encoder.finish()]);
            map_wait(&self.device, &final_read, submission, &self.lost)?;
            let mapped = final_read.slice(..).get_mapped_range();
            let values = mapped[..population_bytes as usize]
                .chunks_exact(4)
                .map(|x| f32::from_le_bytes(x.try_into().expect("four bytes")))
                .collect::<Vec<_>>();
            let device_seconds = if timestamp {
                let stamps = mapped[population_bytes as usize..]
                    .chunks_exact(8)
                    .map(|v| u64::from_le_bytes(v.try_into().expect("eight bytes")))
                    .collect::<Vec<_>>();
                if stamps.chunks_exact(2).any(|s| s[1] < s[0]) {
                    return Err(Error::Numerical("compact pressure timestamp"));
                }
                Some(
                    stamps
                        .chunks_exact(2)
                        .map(|s| (s[1] - s[0]) as f64)
                        .sum::<f64>()
                        * f64::from(self.queue.get_timestamp_period())
                        * 1e-9,
                )
            } else {
                None
            };
            drop(mapped);
            final_read.unmap();
            let mut final_peak = 0f32;
            for g in values.chunks_exact(Q) {
                let (_, u) = moments(g)?;
                density(g)?;
                final_peak = final_peak.max(u.iter().map(|v| v * v).sum());
            }
            let final_mass = state.interior_mass(&values)?;
            let residual = final_mass - initial_mass
                + exchanges
                    .iter()
                    .map(|e| {
                        e.ports.iter().map(|p| p.outward_mass_kg).sum::<f64>()
                            - e.collision_mass_change_kg
                    })
                    .sum::<f64>();
            if !residual.is_finite() {
                return Err(Error::Numerical("compact pressure GPU mass ledger"));
            }
            let mut sparse = SparseState::from_shifted(d.base.clone(), values, final_steps)?
                .with_collision_mode(state.state.mode);
            sparse.committed = false;
            let state = PressureState {
                domain: state.domain.clone(),
                state: sparse,
            };
            let peak = initial_peak.max(final_peak).max(gpu_peak);
            Ok((
                Trial {
                    state,
                    diagnostics: Diagnostics {
                        steps,
                        initial_interior_mass_kg: initial_mass,
                        final_interior_mass_kg: final_mass,
                        mass_balance_residual_kg: residual,
                        maximum_mach: f64::from(peak).sqrt() * 3f64.sqrt(),
                        exchanges,
                    },
                },
                Timing {
                    input_setup_seconds,
                    solve_seconds,
                    readback_seconds: read.elapsed().as_secs_f64(),
                    device_seconds,
                    allocated_buffer_bytes: allocated,
                    chunks,
                    chunk_capacity: capacity,
                },
            ))
        })();
        let scopes = pop_scopes(&self.device);
        result.and_then(|x| {
            scopes?;
            Ok(x)
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{
        Config,
        voxel::sparse::{
            SparseDomain, SparseState,
            pressure::{BoundaryNode, PressureDomain},
        },
    };
    fn state() -> PressureState {
        let cfg = Config {
            dimensions: [4, 4, 4],
            spacing_m: 0.01,
            timestep_s: 0.001,
            density_kg_m3: 1000.,
            dynamic_viscosity_pa_s: 1.,
            acceleration_x_m_s2: 0.,
            wall_y: false,
        };
        let base = SparseDomain::new(cfg, &[1u8; 64], None, || false).unwrap();
        let domain = PressureDomain::new(
            base.clone(),
            &[BoundaryNode {
                dense_index: 0,
                adjacent_interior_dense_index: 1,
                port_id: 5,
            }],
            &[5],
            || false,
        )
        .unwrap();
        PressureState::new(domain, SparseState::at_rest(base).unwrap()).unwrap()
    }
    #[test]
    #[ignore = "requires actual hardware Vulkan"]
    fn cancellation_busy_and_device_loss_preserve_committed_state() {
        let gpu = PressureGpu::new_vulkan().unwrap();
        let state = state();
        let before = state.sparse().shifted_populations().to_vec();
        let schedule = vec![
            vec![PortPressure {
                port_id: 5,
                gauge_pa: 0.
            }];
            70
        ];
        let guard = gpu.operation.lock().unwrap();
        let error = gpu.trial(&state, &schedule[..1], || false).unwrap_err();
        assert!(matches!(error.cause, Error::ResourceLimit(_)));
        drop(guard);
        let progress = Cell::new(0);
        let status = Cell::new(0);
        let error = gpu
            .trial_inner(
                &state,
                &schedule,
                || progress.get() >= 64,
                &progress,
                &status,
            )
            .unwrap_err();
        assert!(matches!(error, Error::Cancelled));
        assert_eq!(progress.get(), 64);
        gpu.device.destroy();
        assert!(gpu.trial(&state, &schedule[..1], || false).is_err());
        assert_eq!(state.sparse().steps(), 0);
        assert_eq!(state.sparse().shifted_populations(), before);
    }
}
