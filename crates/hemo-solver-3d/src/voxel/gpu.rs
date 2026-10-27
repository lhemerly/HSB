//! Direct WGPU execution of the same D3Q19 update; no learned model or fallback.
use super::{CollisionMode, Failure, VoxelState, VoxelTrial, weight_offset};
use crate::{Diagnostics, Q};
use hemo_core::{Error, Result};
use std::cell::Cell;
use std::{
    sync::{
        Arc, Mutex,
        atomic::{AtomicBool, Ordering},
        mpsc,
    },
    time::{Duration, Instant},
};

const LEGACY_SHADER: &str = include_str!("step_legacy.wgsl");
const CORRECTED_SHADER: &str = include_str!("step.wgsl");
const CHUNK: usize = 64;
const MAX_BUFFER_BYTES: u64 = 128 * 1024 * 1024;

#[derive(Clone, Debug)]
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
}

pub struct VoxelGpu {
    device: wgpu::Device,
    queue: wgpu::Queue,
    pipeline: wgpu::ComputePipeline,
    layout: wgpu::BindGroupLayout,
    corrected_pipeline: wgpu::ComputePipeline,
    corrected_layout: wgpu::BindGroupLayout,
    identity: Identity,
    operation: Mutex<()>,
    lost: Arc<AtomicBool>,
}

fn push_scopes(device: &wgpu::Device) {
    device.push_error_scope(wgpu::ErrorFilter::OutOfMemory);
    device.push_error_scope(wgpu::ErrorFilter::Internal);
    device.push_error_scope(wgpu::ErrorFilter::Validation);
}
fn pop_scopes(device: &wgpu::Device) -> Result<()> {
    let mut failed = false;
    for _ in 0..3 {
        failed |= pollster::block_on(device.pop_error_scope()).is_some();
    }
    if failed {
        Err(Error::Numerical(
            "D3Q19 GPU allocation, validation or internal error",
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
        .map_err(|_| Error::Numerical("D3Q19 GPU completion"))?;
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

impl VoxelGpu {
    /// Explicit Vulkan hardware selection. Software devices do not count.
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
        .map_err(|_| Error::Unsupported("D3Q19 Vulkan adapter unavailable"))?;
        let info = adapter.get_info();
        if !matches!(
            info.device_type,
            wgpu::DeviceType::DiscreteGpu
                | wgpu::DeviceType::IntegratedGpu
                | wgpu::DeviceType::VirtualGpu
        ) {
            return Err(Error::Unsupported("D3Q19 requires hardware Vulkan"));
        }
        let timestamp_queries = adapter.features().contains(wgpu::Features::TIMESTAMP_QUERY);
        let (device, queue) = pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor {
            label: Some("direct-flow D3Q19"),
            required_features: if timestamp_queries {
                wgpu::Features::TIMESTAMP_QUERY
            } else {
                wgpu::Features::empty()
            },
            ..Default::default()
        }))
        .map_err(|_| Error::Unsupported("D3Q19 GPU device"))?;
        let lost = Arc::new(AtomicBool::new(false));
        let lost_callback = Arc::clone(&lost);
        device.set_device_lost_callback(move |_, _| {
            lost_callback.store(true, Ordering::Release);
        });
        push_scopes(&device);
        let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("D3Q19 stream/collide"),
            source: wgpu::ShaderSource::Wgsl(LEGACY_SHADER.into()),
        });
        let pipeline = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
            label: Some("D3Q19"),
            layout: None,
            module: &shader,
            entry_point: Some("main"),
            compilation_options: Default::default(),
            cache: None,
        });
        let layout = pipeline.get_bind_group_layout(0);
        let corrected_shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("D3Q19 corrected stream/collide"),
            source: wgpu::ShaderSource::Wgsl(CORRECTED_SHADER.into()),
        });
        let corrected_pipeline = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
            label: Some("D3Q19 corrected"),
            layout: None,
            module: &corrected_shader,
            entry_point: Some("main"),
            compilation_options: Default::default(),
            cache: None,
        });
        let corrected_layout = corrected_pipeline.get_bind_group_layout(0);
        pop_scopes(&device)?;
        Ok(Self {
            device,
            queue,
            pipeline,
            layout,
            corrected_pipeline,
            corrected_layout,
            operation: Mutex::new(()),
            lost,
            identity: Identity {
                name: info.name,
                backend: format!("{:?}", info.backend),
                device_type: format!("{:?}", info.device_type),
                vendor: info.vendor,
                device: info.device,
                driver: info.driver,
                driver_info: info.driver_info,
                timestamp_queries,
            },
        })
    }

    pub fn identity(&self) -> &Identity {
        &self.identity
    }

    /// A GPU trial owns its output and checks errors at most every 64 steps.
    /// Cancellation does not preempt a submitted chunk or mutate `committed`.
    pub fn trial(
        &self,
        committed: &VoxelState,
        steps: usize,
        cancelled: impl Fn() -> bool,
    ) -> std::result::Result<(VoxelTrial, Timing), Failure> {
        let progress = Cell::new(0usize);
        let status = Cell::new(0u32);
        self.trial_inner(committed, steps, cancelled, &progress, &status)
            .map_err(|cause| Failure {
                cause,
                completed_steps: progress.get(),
                failing_cell: None,
                gpu_status: (status.get() != 0).then_some(status.get()),
            })
    }

    fn trial_inner(
        &self,
        committed: &VoxelState,
        steps: usize,
        cancelled: impl Fn() -> bool,
        progress: &Cell<usize>,
        gpu_status: &Cell<u32>,
    ) -> Result<(VoxelTrial, Timing)> {
        if !committed.committed {
            return Err(Error::InvalidInput("voxel staged state"));
        }
        committed.domain.config.check_steps(steps)?;
        let p = committed.domain.config.parameters()?;
        let final_steps = committed
            .steps
            .checked_add(steps)
            .ok_or(Error::ResourceLimit("D3Q19 step count"))?;
        if cancelled() {
            return Err(Error::Cancelled);
        }
        // Error scopes and the queue belong to one operation at a time.
        let _guard = self
            .operation
            .try_lock()
            .map_err(|_| Error::ResourceLimit("D3Q19 GPU busy"))?;
        self.device
            .poll(wgpu::PollType::Poll)
            .map_err(|_| Error::Numerical("voxel GPU device unavailable"))?;
        if self.lost.load(Ordering::Acquire) {
            return Err(Error::Numerical("voxel GPU device lost"));
        }
        let (initial_mass, _, initial_speed2) = committed.summarize()?;
        let (pipeline, layout) = if committed.collision_mode == CollisionMode::RestMassCorrection {
            (&self.corrected_pipeline, &self.corrected_layout)
        } else {
            (&self.pipeline, &self.layout)
        };
        let bytes = (p.cells * Q * 4) as u64;
        let chunks = steps.div_ceil(CHUNK);
        let timestamp_bytes = if self.identity.timestamp_queries {
            (chunks * 16) as u64
        } else {
            0
        };
        let allocated = bytes
            .checked_mul(3)
            .and_then(|n| {
                n.checked_add((p.cells * 4) as u64 + 32 + 8 + 8 + 8 + 2 * timestamp_bytes)
            })
            .filter(|&n| n <= MAX_BUFFER_BYTES)
            .ok_or(Error::ResourceLimit("D3Q19 GPU buffers"))?;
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
                "voxel committed",
                &input,
                wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
            );
            let b = self.device.create_buffer(&wgpu::BufferDescriptor {
                label: Some("D3Q19 trial"),
                size: bytes,
                usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
                mapped_at_creation: false,
            });
            let mut uniform = Vec::with_capacity(32);
            for v in [
                committed.domain.config.dimensions[0] as u32,
                committed.domain.config.dimensions[1] as u32,
                committed.domain.config.dimensions[2] as u32,
                1u32,
            ] {
                uniform.extend_from_slice(&v.to_le_bytes());
            }
            let correction = if committed.collision_mode == CollisionMode::RestMassCorrection {
                1.0
            } else {
                0.0
            };
            for v in [p.omega, p.acceleration, weight_offset(), correction] {
                uniform.extend_from_slice(&v.to_le_bytes());
            }
            let params = upload(
                &self.device,
                &self.queue,
                "voxel parameters",
                &uniform,
                wgpu::BufferUsages::UNIFORM,
            );
            let diag = upload(
                &self.device,
                &self.queue,
                "voxel diagnostics",
                &[0; 8],
                wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
            );
            let mut mask_bytes = Vec::with_capacity(p.cells * 4);
            for (i, &value) in committed.domain.mask.iter().enumerate() {
                let links = committed.domain.blocked_links.as_ref().map_or(0, |v| v[i]);
                mask_bytes.extend_from_slice(&(u32::from(value) | (links << 1)).to_le_bytes());
            }
            let mask = upload(
                &self.device,
                &self.queue,
                "voxel immutable mask",
                &mask_bytes,
                wgpu::BufferUsages::STORAGE,
            );
            let chunk_readback = self.device.create_buffer(&wgpu::BufferDescriptor {
                label: Some("voxel chunk diagnostic readback"),
                size: 8,
                usage: wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::MAP_READ,
                mapped_at_creation: false,
            });
            let bind = |old: &wgpu::Buffer, new: &wgpu::Buffer| {
                self.device.create_bind_group(&wgpu::BindGroupDescriptor {
                    label: Some("D3Q19 ping pong"),
                    layout,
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
                        wgpu::BindGroupEntry {
                            binding: 4,
                            resource: mask.as_entire_binding(),
                        },
                    ],
                })
            };
            let forward = bind(&a, &b);
            let reverse = bind(&b, &a);
            let query = self.identity.timestamp_queries.then(|| {
                self.device.create_query_set(&wgpu::QuerySetDescriptor {
                    label: Some("D3Q19 chunk timestamps"),
                    ty: wgpu::QueryType::Timestamp,
                    count: (chunks * 2) as u32,
                })
            });
            let resolved = query.as_ref().map(|_| {
                self.device.create_buffer(&wgpu::BufferDescriptor {
                    label: Some("D3Q19 timestamp resolve"),
                    size: timestamp_bytes,
                    usage: wgpu::BufferUsages::QUERY_RESOLVE | wgpu::BufferUsages::COPY_SRC,
                    mapped_at_creation: false,
                })
            });
            let readback = self.device.create_buffer(&wgpu::BufferDescriptor {
                label: Some("D3Q19 readback"),
                size: bytes + 8 + timestamp_bytes,
                usage: wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::MAP_READ,
                mapped_at_creation: false,
            });
            wait(&self.device, self.queue.submit([]))?;
            if self.lost.load(Ordering::Acquire) {
                return Err(Error::Numerical("voxel GPU device lost"));
            }
            let input_setup_seconds = setup.elapsed().as_secs_f64();
            let solve = Instant::now();
            let mut offset = 0;
            for chunk in 0..chunks {
                if cancelled() {
                    return Err(Error::Cancelled);
                }
                let count = CHUNK.min(steps - offset);
                let mut encoder =
                    self.device
                        .create_command_encoder(&wgpu::CommandEncoderDescriptor {
                            label: Some("D3Q19 chunk"),
                        });
                for local in 0..count {
                    let timestamps = query.as_ref().and_then(|q| {
                        if local == 0 || local + 1 == count {
                            Some(wgpu::ComputePassTimestampWrites {
                                query_set: q,
                                beginning_of_pass_write_index: (local == 0)
                                    .then_some((chunk * 2) as u32),
                                end_of_pass_write_index: (local + 1 == count)
                                    .then_some((chunk * 2 + 1) as u32),
                            })
                        } else {
                            None
                        }
                    });
                    let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor {
                        label: Some("D3Q19 step"),
                        timestamp_writes: timestamps,
                    });
                    pass.set_pipeline(pipeline);
                    pass.set_bind_group(
                        0,
                        if (offset + local) % 2 == 0 {
                            &forward
                        } else {
                            &reverse
                        },
                        &[],
                    );
                    pass.dispatch_workgroups((p.cells as u32).div_ceil(64), 1, 1);
                }
                encoder.copy_buffer_to_buffer(&diag, 0, &chunk_readback, 0, 8);
                let submission = self.queue.submit([encoder.finish()]);
                let (sender, receiver) = mpsc::sync_channel(1);
                chunk_readback
                    .slice(..)
                    .map_async(wgpu::MapMode::Read, move |r| {
                        let _ = sender.send(r);
                    });
                wait(&self.device, submission)?;
                if self.lost.load(Ordering::Acquire) {
                    return Err(Error::Numerical("voxel GPU device lost"));
                }
                receiver
                    .recv_timeout(Duration::from_secs(1))
                    .map_err(|_| Error::Numerical("voxel GPU chunk map timeout"))?
                    .map_err(|_| Error::Numerical("voxel GPU chunk map"))?;
                let mapped = chunk_readback.slice(..).get_mapped_range();
                let chunk_status = u32::from_le_bytes(mapped[0..4].try_into().expect("four bytes"));
                let chunk_peak = f32::from_bits(u32::from_le_bytes(
                    mapped[4..8].try_into().expect("four bytes"),
                ));
                drop(mapped);
                chunk_readback.unmap();
                if chunk_status != 0 || !chunk_peak.is_finite() {
                    gpu_status.set(chunk_status);
                    return Err(Error::Numerical("voxel GPU intermediate state"));
                }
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
                    label: Some("D3Q19 readback"),
                });
            encoder.copy_buffer_to_buffer(
                if steps.is_multiple_of(2) { &a } else { &b },
                0,
                &readback,
                0,
                bytes,
            );
            encoder.copy_buffer_to_buffer(&diag, 0, &readback, bytes, 8);
            if let (Some(query), Some(resolved)) = (&query, &resolved) {
                encoder.resolve_query_set(query, 0..(chunks * 2) as u32, resolved, 0);
                encoder.copy_buffer_to_buffer(resolved, 0, &readback, bytes + 8, timestamp_bytes);
            }
            let submission = self.queue.submit([encoder.finish()]);
            let (sender, receiver) = mpsc::sync_channel(1);
            readback.slice(..).map_async(wgpu::MapMode::Read, move |r| {
                let _ = sender.send(r);
            });
            wait(&self.device, submission)?;
            if self.lost.load(Ordering::Acquire) {
                return Err(Error::Numerical("voxel GPU device lost"));
            }
            receiver
                .recv_timeout(Duration::from_secs(1))
                .map_err(|_| Error::Numerical("D3Q19 GPU map timeout"))?
                .map_err(|_| Error::Numerical("D3Q19 GPU map"))?;
            let mapped = readback.slice(..).get_mapped_range();
            let status = u32::from_le_bytes(
                mapped[bytes as usize..bytes as usize + 4]
                    .try_into()
                    .expect("four bytes"),
            );
            let gpu_speed2 = f32::from_bits(u32::from_le_bytes(
                mapped[bytes as usize + 4..bytes as usize + 8]
                    .try_into()
                    .expect("four bytes"),
            ));
            if status != 0 || !gpu_speed2.is_finite() {
                return Err(Error::Numerical("D3Q19 GPU intermediate state"));
            }
            let populations = mapped[..bytes as usize]
                .as_chunks::<4>()
                .0
                .iter()
                .map(|v| f32::from_le_bytes(*v))
                .collect();
            let device_seconds = if query.is_some() {
                let stamps: Vec<u64> = mapped[bytes as usize + 8..]
                    .as_chunks::<8>()
                    .0
                    .iter()
                    .map(|v| u64::from_le_bytes(*v))
                    .collect();
                if stamps.as_chunks::<2>().0.iter().any(|v| v[1] < v[0]) {
                    return Err(Error::Numerical("D3Q19 GPU timestamp order"));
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
            let mut state =
                VoxelState::from_shifted(committed.domain.clone(), populations, final_steps)?
                    .with_collision_mode(committed.collision_mode);
            state.committed = false;
            let (final_mass, maximum_density_departure, final_speed2) = state.summarize()?;
            let maximum_mach =
                f64::from(initial_speed2.max(final_speed2).max(gpu_speed2) * 3.).sqrt();
            Ok((
                VoxelTrial {
                    state,
                    diagnostics: Diagnostics {
                        steps,
                        maximum_mach,
                        initial_mass_lattice: initial_mass,
                        final_mass_lattice: final_mass,
                        maximum_density_departure,
                    },
                },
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
        result.and_then(|value| {
            scope_result?;
            Ok(value)
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::{Config, voxel::Domain};

    #[test]
    #[ignore = "requires an actual hardware Vulkan device"]
    fn destroyed_device_reports_failure_without_mutating_state() {
        let config = Config {
            dimensions: [8, 8, 8],
            spacing_m: 0.0005,
            timestep_s: 0.2 / 91.,
            density_kg_m3: 1060.,
            dynamic_viscosity_pa_s: 0.004,
            acceleration_x_m_s2: 0.,
            wall_y: false,
        };
        let state = VoxelState::initialize(
            Domain::new(config, vec![1; 512]).unwrap(),
            &vec![1.; 512],
            &vec![[0.; 3]; 512],
        )
        .unwrap();
        let before = state.shifted_populations().to_vec();
        let gpu = VoxelGpu::new_vulkan().unwrap();
        gpu.device.destroy();
        let failure = gpu.trial(&state, 1, || false).unwrap_err();
        assert_eq!(failure.completed_steps, 0);
        assert_eq!(state.shifted_populations(), before);
        assert_eq!(state.steps(), 0);
    }

    #[test]
    #[ignore = "requires an actual hardware Vulkan device"]
    fn device_destroyed_between_setup_and_submission_reports_failure() {
        use std::sync::atomic::AtomicUsize;
        let config = Config {
            dimensions: [8, 8, 8],
            spacing_m: 0.0005,
            timestep_s: 0.2 / 91.,
            density_kg_m3: 1060.,
            dynamic_viscosity_pa_s: 0.004,
            acceleration_x_m_s2: 0.,
            wall_y: false,
        };
        let state = VoxelState::initialize(
            Domain::new(config, vec![1; 512]).unwrap(),
            &vec![1.; 512],
            &vec![[0.; 3]; 512],
        )
        .unwrap();
        let before = state.shifted_populations().to_vec();
        let gpu = VoxelGpu::new_vulkan().unwrap();
        let calls = AtomicUsize::new(0);
        let result = gpu.trial(&state, 1, || {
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
    #[ignore = "requires an actual hardware Vulkan device"]
    fn device_destroyed_after_first_chunk_reports_completed_work() {
        use std::sync::atomic::AtomicUsize;
        let config = Config {
            dimensions: [8, 8, 8],
            spacing_m: 0.0005,
            timestep_s: 0.2 / 91.,
            density_kg_m3: 1060.,
            dynamic_viscosity_pa_s: 0.004,
            acceleration_x_m_s2: 0.,
            wall_y: false,
        };
        let state = VoxelState::initialize(
            Domain::new(config, vec![1; 512]).unwrap(),
            &vec![1.; 512],
            &vec![[0.; 3]; 512],
        )
        .unwrap();
        let before = state.shifted_populations().to_vec();
        let gpu = VoxelGpu::new_vulkan().unwrap();
        let calls = AtomicUsize::new(0);
        let failure = gpu
            .trial(&state, 65, || {
                if calls.fetch_add(1, Ordering::SeqCst) == 2 {
                    gpu.device.destroy();
                }
                false
            })
            .unwrap_err();
        assert_eq!(failure.completed_steps, 64);
        assert_eq!(state.shifted_populations(), before);
        assert_eq!(state.steps(), 0);
    }
}
