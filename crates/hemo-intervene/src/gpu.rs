//! Hardware compute with an immutable, optionally resident baseline buffer.
//! The returned surface is checked on the CPU before it becomes visible.
use crate::{
    Deformation, DeformationOptions, ExpansionField, MeshDeformer, VertexWeights, deform::finish,
};
use hemo_core::{Error, Result};
use hemo_geom::{HalfEdgeMesh, Point3, Vector3};
use rayon::prelude::*;
use serde::Serialize;
use std::{
    sync::{
        Mutex,
        atomic::{AtomicUsize, Ordering},
        mpsc,
    },
    time::{Duration, Instant},
};
use wgpu::util::DeviceExt;
use zeroize::Zeroizing;

pub const SHADER: &str = include_str!("virtual_stent_deform.wgsl");

#[derive(Debug, Clone, Serialize)]
pub struct GpuIdentity {
    pub name: String,
    pub vendor: u32,
    pub device: u32,
    pub backend: String,
    pub device_type: String,
    pub driver: String,
    pub driver_info: String,
    pub timestamp_queries: bool,
}

pub struct GpuDeformer {
    device: wgpu::Device,
    queue: wgpu::Queue,
    pipeline: wgpu::ComputePipeline,
    identity: GpuIdentity,
    // Device error scopes are a stack. Serialize scoped work on this device.
    operation: Mutex<()>,
}

/// GPU input storage borrowed from one immutable surface and weight array.
/// The borrow prevents replacing the baseline while this storage is in use.
pub struct PreparedMesh<'a> {
    owner: &'a GpuDeformer,
    surface: &'a HalfEdgeMesh,
    weights: &'a VertexWeights,
    input: wgpu::Buffer,
    origin: Point3<f64>,
    scale: f64,
}

impl GpuDeformer {
    /// Select a hardware adapter; there is no silent CPU/software fallback.
    pub fn new() -> Result<Self> {
        let instance = wgpu::Instance::new(&wgpu::InstanceDescriptor {
            backends: wgpu::Backends::VULKAN | wgpu::Backends::METAL | wgpu::Backends::DX12,
            ..Default::default()
        });
        let adapter = pollster::block_on(instance.request_adapter(&wgpu::RequestAdapterOptions {
            power_preference: wgpu::PowerPreference::HighPerformance,
            force_fallback_adapter: false,
            compatible_surface: None,
        }))
        .map_err(|_| Error::Unsupported("no hardware compute adapter"))?;
        let info = adapter.get_info();
        if !matches!(
            info.device_type,
            wgpu::DeviceType::DiscreteGpu
                | wgpu::DeviceType::IntegratedGpu
                | wgpu::DeviceType::VirtualGpu
        ) {
            return Err(Error::Unsupported("adapter is not a hardware GPU"));
        }
        let timestamps = adapter.features().contains(wgpu::Features::TIMESTAMP_QUERY);
        let (device, queue) = pollster::block_on(adapter.request_device(&wgpu::DeviceDescriptor {
            label: Some("hemo-intervene"),
            required_features: if timestamps {
                wgpu::Features::TIMESTAMP_QUERY
            } else {
                wgpu::Features::empty()
            },
            ..Default::default()
        }))
        .map_err(|_| Error::Unsupported("GPU device request failed"))?;
        push_scopes(&device);
        let shader = device.create_shader_module(wgpu::ShaderModuleDescriptor {
            label: Some("virtual_stent_deform"),
            source: wgpu::ShaderSource::Wgsl(SHADER.into()),
        });
        let pipeline = device.create_compute_pipeline(&wgpu::ComputePipelineDescriptor {
            label: Some("capsule projection"),
            layout: None,
            module: &shader,
            entry_point: Some("main"),
            compilation_options: Default::default(),
            cache: None,
        });
        pop_scopes(&device)?;
        Ok(Self {
            device,
            queue,
            pipeline,
            operation: Mutex::new(()),
            identity: GpuIdentity {
                name: info.name,
                vendor: info.vendor,
                device: info.device,
                backend: format!("{:?}", info.backend),
                device_type: format!("{:?}", info.device_type),
                driver: info.driver,
                driver_info: info.driver_info,
                timestamp_queries: timestamps,
            },
        })
    }

    pub fn identity(&self) -> &GpuIdentity {
        &self.identity
    }

    pub fn prepare<'a>(
        &'a self,
        surface: &'a HalfEdgeMesh,
        weights: &'a VertexWeights,
    ) -> Result<PreparedMesh<'a>> {
        let vertices = surface.mesh().vertices();
        if weights.values().len() != vertices.len() {
            return Err(Error::InvalidInput(
                "intervention weight count differs from mesh",
            ));
        }
        let mut lower = vertices[0];
        let mut upper = lower;
        for p in vertices {
            for a in 0..3 {
                lower[a] = lower[a].min(p[a]);
                upper[a] = upper[a].max(p[a]);
            }
        }
        let origin = lower + (upper - lower) * 0.5;
        let scale = (upper - lower).max();
        if !scale.is_finite() || scale <= 0.0 {
            return Err(Error::InvalidInput("degenerate GPU coordinate frame"));
        }
        let mut bytes = Zeroizing::new(Vec::with_capacity(vertices.len() * 16));
        for (p, w) in vertices.iter().zip(weights.values()) {
            let local = (p - origin) / scale;
            for a in 0..3 {
                put_f32(&mut bytes, local[a] as f32);
            }
            put_f32(&mut bytes, if *w > 0.0 { 1.0 } else { 0.0 });
        }
        if bytes.len() as u64 > u64::from(self.device.limits().max_storage_buffer_binding_size) {
            return Err(Error::ResourceLimit("GPU vertex storage"));
        }
        let _guard = self
            .operation
            .lock()
            .map_err(|_| Error::Numerical("GPU operation lock"))?;
        push_scopes(&self.device);
        let input = self
            .device
            .create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: Some("immutable baseline"),
                contents: &bytes,
                usage: wgpu::BufferUsages::STORAGE,
            });
        pop_scopes(&self.device)?;
        Ok(PreparedMesh {
            owner: self,
            surface,
            weights,
            input,
            origin,
            scale,
        })
    }

    /// Reuse uploaded baseline coordinates. Timing includes field/control upload,
    /// dispatch, readback and CPU validation, but excludes baseline preparation.
    pub fn deform_prepared(
        &self,
        prepared: &PreparedMesh<'_>,
        field: &ExpansionField,
        options: DeformationOptions,
    ) -> Result<Deformation> {
        self.deform_prepared_since(prepared, field, options, Instant::now())
    }

    fn deform_prepared_since(
        &self,
        prepared: &PreparedMesh<'_>,
        field: &ExpansionField,
        options: DeformationOptions,
        started: Instant,
    ) -> Result<Deformation> {
        if !std::ptr::eq(self, prepared.owner) {
            return Err(Error::InvalidInput(
                "prepared mesh belongs to another GPU device",
            ));
        }
        options.validate(
            prepared.surface.mesh().vertices().len(),
            field,
            prepared.weights,
        )?;
        let encoded = encode_field(prepared, field, options)?;
        let (bytes, gpu_seconds) = {
            let _guard = self
                .operation
                .lock()
                .map_err(|_| Error::Numerical("GPU operation lock"))?;
            push_scopes(&self.device);
            let result = self.dispatch(prepared, &encoded.capsules, &encoded.controls);
            // Always balance scopes, including after failed submission/readback.
            let scope_result = pop_scopes(&self.device);
            scope_result?;
            result?
        };
        let refined = AtomicUsize::new(0);
        let vertices = prepared
            .surface
            .mesh()
            .vertices()
            .par_iter()
            .zip(prepared.weights.values())
            .zip(bytes.par_chunks_exact(16))
            .map(|((&p, &weight), chunk)| {
                let gain = weight * options.retained_fraction;
                // This check also preserves unchanged input f64 coordinates exactly.
                if gain == 0.0
                    || field.outside_bounds(p)
                    || field.sample_unchecked(p).distance_m >= -options.tolerance_m
                {
                    return Ok(p);
                }
                let value = |a| {
                    f32::from_le_bytes(chunk[a..a + 4].try_into().expect("fixed-size GPU record"))
                };
                let status = value(12);
                if status == 2.0 {
                    let point = crate::deform::project(p, weight, field, options)?;
                    refined.fetch_add(1, Ordering::Relaxed);
                    return Ok(point);
                }
                if status == -1.0 {
                    return Err(Error::Numerical("undefined GPU expansion gradient"));
                }
                if status == -2.0 {
                    return Err(Error::InvalidInput(
                        "GPU expansion exceeds displacement limit",
                    ));
                }
                if status != 1.0 {
                    return Err(Error::Numerical(
                        "GPU expansion projection did not converge",
                    ));
                }
                let delta = Vector3::new(
                    f64::from(value(0)),
                    f64::from(value(4)),
                    f64::from(value(8)),
                ) * prepared.scale;
                if delta.iter().any(|v| !v.is_finite())
                    || delta.norm() > options.maximum_displacement_m + options.tolerance_m
                {
                    return Err(Error::Numerical("GPU expansion displacement validation"));
                }
                let full = p + delta;
                if field.sample_unchecked(full).distance_m.abs() > options.tolerance_m {
                    return Err(Error::Numerical("GPU expansion residual exceeds tolerance"));
                }
                Ok(p + delta * gain)
            })
            .collect::<Result<Vec<_>>>()?;
        let mut result = finish(prepared.surface, vertices, options, started, gpu_seconds)?;
        result.stats.cpu_refined_vertices = refined.load(Ordering::Relaxed);
        Ok(result)
    }

    fn dispatch(
        &self,
        prepared: &PreparedMesh<'_>,
        capsules: &[u8],
        controls: &[u8],
    ) -> Result<(Zeroizing<Vec<u8>>, Option<f64>)> {
        let size = prepared.surface.mesh().vertices().len() as u64 * 16;
        let capsule_buffer = self
            .device
            .create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: Some("capsules"),
                contents: capsules,
                usage: wgpu::BufferUsages::STORAGE,
            });
        let control_buffer = self
            .device
            .create_buffer_init(&wgpu::util::BufferInitDescriptor {
                label: Some("controls"),
                contents: controls,
                usage: wgpu::BufferUsages::UNIFORM,
            });
        let output = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("projected displacements"),
            size,
            usage: wgpu::BufferUsages::STORAGE | wgpu::BufferUsages::COPY_SRC,
            mapped_at_creation: false,
        });
        let timestamp_bytes = if self.identity.timestamp_queries {
            16
        } else {
            0
        };
        let readback = self.device.create_buffer(&wgpu::BufferDescriptor {
            label: Some("deformation readback"),
            size: size + timestamp_bytes,
            usage: wgpu::BufferUsages::COPY_DST | wgpu::BufferUsages::MAP_READ,
            mapped_at_creation: false,
        });
        let query = self.identity.timestamp_queries.then(|| {
            self.device.create_query_set(&wgpu::QuerySetDescriptor {
                label: Some("compute timestamps"),
                ty: wgpu::QueryType::Timestamp,
                count: 2,
            })
        });
        let resolved = query.as_ref().map(|_| {
            self.device.create_buffer(&wgpu::BufferDescriptor {
                label: Some("resolved timestamps"),
                size: 16,
                usage: wgpu::BufferUsages::QUERY_RESOLVE | wgpu::BufferUsages::COPY_SRC,
                mapped_at_creation: false,
            })
        });
        let bind_group = self.device.create_bind_group(&wgpu::BindGroupDescriptor {
            label: Some("deformation inputs"),
            layout: &self.pipeline.get_bind_group_layout(0),
            entries: &[
                wgpu::BindGroupEntry {
                    binding: 0,
                    resource: prepared.input.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 1,
                    resource: output.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 2,
                    resource: capsule_buffer.as_entire_binding(),
                },
                wgpu::BindGroupEntry {
                    binding: 3,
                    resource: control_buffer.as_entire_binding(),
                },
            ],
        });
        let mut encoder = self
            .device
            .create_command_encoder(&wgpu::CommandEncoderDescriptor {
                label: Some("deformation"),
            });
        {
            let mut pass = encoder.begin_compute_pass(&wgpu::ComputePassDescriptor {
                label: Some("capsule projection"),
                timestamp_writes: query.as_ref().map(|query_set| {
                    wgpu::ComputePassTimestampWrites {
                        query_set,
                        beginning_of_pass_write_index: Some(0),
                        end_of_pass_write_index: Some(1),
                    }
                }),
            });
            pass.set_pipeline(&self.pipeline);
            pass.set_bind_group(0, &bind_group, &[]);
            pass.dispatch_workgroups(
                (prepared.surface.mesh().vertices().len() as u32).div_ceil(256),
                1,
                1,
            );
        }
        encoder.copy_buffer_to_buffer(&output, 0, &readback, 0, size);
        if let (Some(query), Some(resolved)) = (&query, &resolved) {
            encoder.resolve_query_set(query, 0..2, resolved, 0);
            encoder.copy_buffer_to_buffer(resolved, 0, &readback, size, 16);
        }
        let submission = self.queue.submit([encoder.finish()]);
        let (sender, receiver) = mpsc::sync_channel(1);
        readback.slice(..).map_async(wgpu::MapMode::Read, move |r| {
            let _ = sender.send(r);
        });
        self.device
            .poll(wgpu::PollType::Wait {
                submission_index: Some(submission),
                timeout: Some(Duration::from_secs(10)),
            })
            .map_err(|_| Error::Numerical("GPU completion failed or timed out"))?;
        receiver
            .recv_timeout(Duration::from_secs(1))
            .map_err(|_| Error::Numerical("GPU readback callback timeout"))?
            .map_err(|_| Error::Numerical("GPU readback failed"))?;
        let mapped = readback.slice(..).get_mapped_range();
        let bytes = Zeroizing::new(mapped[..size as usize].to_vec());
        let seconds = if query.is_some() {
            let start = u64::from_le_bytes(
                mapped[size as usize..size as usize + 8]
                    .try_into()
                    .expect("timestamp size"),
            );
            let end = u64::from_le_bytes(
                mapped[size as usize + 8..size as usize + 16]
                    .try_into()
                    .expect("timestamp size"),
            );
            let ticks = end
                .checked_sub(start)
                .ok_or(Error::Numerical("GPU timestamp order"))?;
            Some(ticks as f64 * f64::from(self.queue.get_timestamp_period()) * 1e-9)
        } else {
            None
        };
        drop(mapped);
        readback.unmap();
        Ok((bytes, seconds))
    }
}

impl MeshDeformer for GpuDeformer {
    fn deform(
        &self,
        surface: &HalfEdgeMesh,
        field: &ExpansionField,
        weights: &VertexWeights,
        options: DeformationOptions,
    ) -> Result<Deformation> {
        let started = Instant::now();
        // Reject excessive work before uploading any data.
        options.validate(surface.mesh().vertices().len(), field, weights)?;
        let prepared = self.prepare(surface, weights)?;
        self.deform_prepared_since(&prepared, field, options, started)
    }
}

struct EncodedField {
    capsules: Zeroizing<Vec<u8>>,
    controls: Zeroizing<Vec<u8>>,
}
fn encode_field(
    prepared: &PreparedMesh<'_>,
    field: &ExpansionField,
    options: DeformationOptions,
) -> Result<EncodedField> {
    let mut numerical_scale = prepared.scale.max(options.maximum_displacement_m);
    for c in field.capsules() {
        numerical_scale = numerical_scale
            .max((c.a() - prepared.origin).norm())
            .max((c.b() - prepared.origin).norm())
            .max(c.radius_m());
    }
    numerical_scale = numerical_scale.max(field.blend_m() * field.capsules().len() as f64);
    if options.tolerance_m < 32.0 * f64::from(f32::EPSILON) * numerical_scale {
        return Err(Error::Unsupported(
            "requested tolerance is below GPU f32 precision bound",
        ));
    }
    let local = |p: Point3<f64>| (p - prepared.origin) / prepared.scale;
    let mut capsules = Zeroizing::new(Vec::with_capacity(field.capsules().len() * 32));
    for c in field.capsules() {
        let a = local(c.a());
        let b = local(c.b());
        // Distinct f64 endpoints must remain a resolved segment in f32.
        if (b - a).norm() < 8.0 * f64::from(f32::EPSILON) * (a.norm().max(b.norm()) + 1.0) {
            return Err(Error::Unsupported(
                "capsule segment is below GPU f32 resolution",
            ));
        }
        for v in [
            a.x,
            a.y,
            a.z,
            c.radius_m() / prepared.scale,
            b.x,
            b.y,
            b.z,
            0.0,
        ] {
            put_f32(&mut capsules, v as f32);
        }
    }
    let mut controls = Zeroizing::new(Vec::with_capacity(64));
    for n in [
        prepared.surface.mesh().vertices().len() as u32,
        field.capsules().len() as u32,
        options.maximum_iterations,
        0,
    ] {
        controls.extend_from_slice(&n.to_le_bytes());
    }
    // A zero retained fraction is handled on the CPU, but no nonfinite or
    // underflow-prone controls may reach the GPU.
    let values = [
        field.blend_m() / prepared.scale,
        options.tolerance_m / prepared.scale,
        options.maximum_displacement_m / prepared.scale,
        // Two competing signed-distance values can each incur f32 error.
        64.0 * f64::from(f32::EPSILON) * numerical_scale / prepared.scale,
    ];
    let (lower, upper) = field.bounds();
    for v in values
        .into_iter()
        .chain(local(lower).iter().copied())
        .chain([0.0])
        .chain(local(upper).iter().copied())
        .chain([0.0])
    {
        if !v.is_finite() || v.abs() > 1e10 {
            return Err(Error::Unsupported("GPU local coordinate range"));
        }
        put_f32(&mut controls, v as f32);
    }
    Ok(EncodedField { capsules, controls })
}
fn put_f32(bytes: &mut Vec<u8>, value: f32) {
    bytes.extend_from_slice(&value.to_le_bytes());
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
            "GPU allocation, validation or internal error",
        ))
    } else {
        Ok(())
    }
}
