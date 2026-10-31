//! Bounded, template-bound checkpoints for accepted FSI/circulation runs.
//!
//! SHA-256 detects accidental corruption; it does not authenticate a payload
//! or prevent rollback. Trusted templates, solver-build binding, authenticated
//! storage, anti-rollback policy and atomic persistence remain caller-owned.
use super::{
    MortarRunUsage, Options, Port, Run, RunBudget, RunDefinition, RunStep, RunUsage, SourceProfile,
    add_usage, ensure_usage_within, validate_declared_domain, validate_kinetic_port_conventions,
    validate_ports, volume_with_cancel,
};
use crate::{
    Circulation, surface_motion::SurfaceMotion, surface_overlap::CoplanarMortar, tetra_p2_fsi,
};
use hemo_core::{Error, Result};
use hemo_geom::volume::VolumeLimits;
use hemo_mechanics::dynamics::{DynamicBody, checkpoint::RestoreTolerance};
use hemo_solver_3d::tetra_p2::{Model, checkpoint::mesh_from_checkpoint_layout};
use serde::{Deserialize, Serialize};
use sha2::{Digest, Sha256};
use std::io::{self, Write};

const MAGIC: &[u8; 8] = b"HEMOFC01";
const HEADER: usize = 104;
const DIGEST: usize = 32;
/// Hard cap on the complete byte envelope.
pub const MAX_CHECKPOINT_BYTES: usize = 256 * 1024 * 1024;
/// Hard cap on metadata or canonical interface JSON.
pub const MAX_CHECKPOINT_JSON_BYTES: usize = 64 * 1024 * 1024;

#[derive(Clone, Copy, Debug)]
pub struct CheckpointLimits {
    pub maximum_bytes: usize,
    pub maximum_json_bytes: usize,
}
impl CheckpointLimits {
    fn validate(self) -> Result<()> {
        if !(HEADER + DIGEST..=MAX_CHECKPOINT_BYTES).contains(&self.maximum_bytes)
            || !(1..=MAX_CHECKPOINT_JSON_BYTES).contains(&self.maximum_json_bytes)
        {
            return Err(Error::InvalidInput("FSI checkpoint limits"));
        }
        Ok(())
    }
}

/// Caller policy limits restored budgets as well as byte sizes. It does not
/// authenticate the saved budget or prevent an attacker from reducing usage.
#[derive(Clone, Copy, Debug)]
pub struct RestorePolicy {
    pub limits: CheckpointLimits,
    pub maximum_budget: RunBudget,
    pub maximum_mortar_work: u64,
    pub structural_tolerance: RestoreTolerance,
    pub geometry_limits: VolumeLimits,
}

/// The caller reconstructs the trusted reference interface and gives the
/// current geometry admission limits for mortar restores.
#[derive(Clone, Copy)]
pub enum CheckpointInterface<'a> {
    Matching(&'a SurfaceMotion<'a>),
    Mortar(&'a CoplanarMortar<'a>, tetra_p2_fsi::MortarFsiOptions),
}

pub struct RestoreTemplate<'a, 'body, 'mesh> {
    pub interface: CheckpointInterface<'a>,
    pub fluid_reference_model: &'a Model<'a>,
    pub body: &'body DynamicBody<'mesh>,
    pub circulation: &'a Circulation,
    pub options: &'a Options,
    pub policy: RestorePolicy,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Metadata {
    step: tetra_p2_fsi::StepCheckpointMetadata,
    steps: Vec<RunStep>,
    usage: RunUsage,
    retry_reservations: RunUsage,
    initial_circuit_volume_m3: f64,
    initial_fluid_volume_m3: f64,
    budget: RunBudget,
    mortar_usage: Option<MortarRunUsage>,
    ports: Vec<Port>,
    source_profile: SourceProfile,
}

struct LimitedWriter<'a, F> {
    bytes: Vec<u8>,
    limit: usize,
    cancelled: &'a F,
    exceeded: bool,
    interrupted: bool,
}
impl<F: Fn() -> bool> Write for LimitedWriter<'_, F> {
    fn write(&mut self, bytes: &[u8]) -> io::Result<usize> {
        if (self.cancelled)() {
            self.interrupted = true;
            return Err(io::Error::other("cancelled"));
        }
        if self
            .bytes
            .len()
            .checked_add(bytes.len())
            .is_none_or(|n| n > self.limit)
        {
            self.exceeded = true;
            return Err(io::Error::other("checkpoint JSON limit"));
        }
        self.bytes.extend_from_slice(bytes);
        Ok(bytes.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}
fn json_bytes<T: Serialize, F: Fn() -> bool>(
    value: &T,
    limit: usize,
    cancelled: &F,
) -> Result<Vec<u8>> {
    let mut writer = LimitedWriter {
        bytes: Vec::new(),
        limit,
        cancelled,
        exceeded: false,
        interrupted: false,
    };
    if serde_json::to_writer(&mut writer, value).is_err() {
        if writer.interrupted {
            return Err(Error::Cancelled);
        }
        if writer.exceeded {
            return Err(Error::ResourceLimit("FSI checkpoint JSON size"));
        }
        return Err(Error::Numerical("FSI checkpoint JSON encode"));
    }
    Ok(writer.bytes)
}
fn interface_digest<F: Fn() -> bool>(
    definition: &RunDefinition,
    limit: usize,
    cancelled: &F,
) -> Result<[u8; 32]> {
    let bytes = json_bytes(definition, limit, cancelled)?;
    Ok(Sha256::digest(bytes).into())
}
fn put_usize(out: &mut Vec<u8>, value: usize) -> Result<()> {
    let n = u64::try_from(value).map_err(|_| Error::ResourceLimit("FSI checkpoint integer"))?;
    out.extend_from_slice(&n.to_le_bytes());
    Ok(())
}
fn length(lengths: &[usize], limit: usize) -> Result<usize> {
    lengths.iter().try_fold(HEADER + DIGEST, |n, &v| {
        n.checked_add(v)
            .filter(|&v| v <= limit)
            .ok_or(Error::ResourceLimit("FSI checkpoint size"))
    })
}
struct Reader<'a> {
    bytes: &'a [u8],
    position: usize,
}
impl<'a> Reader<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        let end = self
            .position
            .checked_add(n)
            .ok_or(Error::InvalidInput("FSI checkpoint length"))?;
        let value = self
            .bytes
            .get(self.position..end)
            .ok_or(Error::InvalidInput("FSI checkpoint truncated"))?;
        self.position = end;
        Ok(value)
    }
    fn u32(&mut self) -> Result<u32> {
        Ok(u32::from_le_bytes(
            self.take(4)?.try_into().expect("four bytes"),
        ))
    }
    fn usize(&mut self) -> Result<usize> {
        usize::try_from(u64::from_le_bytes(
            self.take(8)?.try_into().expect("eight bytes"),
        ))
        .map_err(|_| Error::ResourceLimit("FSI checkpoint integer"))
    }
}

impl Run<'_, '_> {
    /// Encode an accepted run; no provisional `Trial` can be supplied. The
    /// caller owns authentication, rollback protection, atomic storage and
    /// solver-build provenance. Model construction is outside these limits.
    pub fn to_checkpoint_bytes(
        &self,
        limits: CheckpointLimits,
        cancelled: impl Fn() -> bool,
    ) -> Result<Vec<u8>> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        limits.validate()?;
        let meta = Metadata {
            step: self.fsi.checkpoint_metadata(),
            steps: self.steps.clone(),
            usage: self.usage,
            retry_reservations: self.retry_reservations,
            initial_circuit_volume_m3: self.initial_circuit_volume_m3,
            initial_fluid_volume_m3: self.initial_fluid_volume_m3,
            budget: self.budget,
            mortar_usage: self.mortar_usage,
            ports: self.ports.clone(),
            source_profile: self.source_profile,
        };
        encode_run(
            &self.fsi,
            &self.circulation,
            &self.interface_definition,
            meta,
            limits,
            &cancelled,
        )
    }
}

fn encode_run(
    fsi: &tetra_p2_fsi::Step<'_, '_>,
    circulation: &Circulation,
    definition: &RunDefinition,
    meta: Metadata,
    limits: CheckpointLimits,
    cancelled: &impl Fn() -> bool,
) -> Result<Vec<u8>> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    limits.validate()?;
    let fingerprint = interface_digest(definition, limits.maximum_json_bytes, cancelled)?;
    let metadata = json_bytes(&meta, limits.maximum_json_bytes, &cancelled)?;
    // JSON encodes non-finite floats as null; reject any non-round-trippable metadata.
    let _: Metadata = serde_json::from_slice(&metadata)
        .map_err(|_| Error::InvalidInput("FSI checkpoint metadata"))?;
    let model = fsi.endpoint_model(cancelled)?;
    let fluid = fsi.bind_fluid(&model)?;
    let fluid_layout = model.checkpoint_layout(cancelled)?;
    let fluid_state = fluid.checkpoint_state(cancelled)?;
    let solid_layout = fsi.solid().body().checkpoint_layout(cancelled)?;
    let solid_state = fsi.solid().checkpoint_state(cancelled)?;
    let circuit_layout = circulation.checkpoint_layout(cancelled)?;
    let circuit_state = circulation.checkpoint_state(cancelled)?;
    let parts: [&[u8]; 7] = [
        &metadata,
        &fluid_layout,
        &fluid_state,
        &solid_layout,
        &solid_state,
        &circuit_layout,
        &circuit_state,
    ];
    let lens: Vec<_> = parts.iter().map(|p| p.len()).collect();
    let total = length(&lens, limits.maximum_bytes)?;
    let mut out = Vec::with_capacity(total);
    out.extend_from_slice(MAGIC);
    out.extend_from_slice(&1u32.to_le_bytes());
    out.extend_from_slice(&0u32.to_le_bytes());
    out.extend_from_slice(&fingerprint);
    for n in lens {
        put_usize(&mut out, n)?;
    }
    for part in parts {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        out.extend_from_slice(part);
    }
    let hash = Sha256::digest(&out);
    out.extend_from_slice(&hash);
    if out.len() != total {
        return Err(Error::Numerical("FSI checkpoint length"));
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(out)
}

fn budget_within(saved: RunBudget, max: RunBudget) -> bool {
    saved.maximum_steps > 0
        && saved.maximum_steps <= 4096
        && saved.maximum_steps <= max.maximum_steps
        && saved.maximum_fsi_evaluations <= max.maximum_fsi_evaluations
        && saved.maximum_network_evaluations <= max.maximum_network_evaluations
        && saved.maximum_network_steps <= max.maximum_network_steps
        && saved.maximum_network_attempts <= max.maximum_network_attempts
        && saved.maximum_sparse_work <= max.maximum_sparse_work
        && saved.maximum_structural_cell_applications <= max.maximum_structural_cell_applications
        && saved.maximum_harmonic_cell_applications <= max.maximum_harmonic_cell_applications
        && saved.maximum_jacobian_subintervals <= max.maximum_jacobian_subintervals
        && saved.maximum_cumulative_volume_error_m3.is_finite()
        && saved.maximum_cumulative_volume_error_m3 > 0.
        && max.maximum_cumulative_volume_error_m3.is_finite()
        && max.maximum_cumulative_volume_error_m3 > 0.
        && saved.maximum_cumulative_volume_error_m3 <= max.maximum_cumulative_volume_error_m3
}

fn validate_metadata(meta: &Metadata, policy: RestorePolicy) -> Result<()> {
    if !budget_within(meta.budget, policy.maximum_budget)
        || meta.steps.is_empty()
        || meta.steps.len() > meta.budget.maximum_steps
        || meta.ports.is_empty()
        || meta.ports.len() > 8
        || !meta.initial_circuit_volume_m3.is_finite()
        || meta.initial_circuit_volume_m3 <= 0.
        || !meta.initial_fluid_volume_m3.is_finite()
        || meta.initial_fluid_volume_m3 <= 0.
    {
        return Err(Error::InvalidInput("FSI checkpoint run metadata"));
    }
    ensure_usage_within(meta.budget, add_usage(meta.usage, meta.retry_reservations)?)?;
    if let Some(mortar) = meta.mortar_usage {
        if mortar.maximum_work == 0
            || mortar.maximum_work > policy.maximum_mortar_work
            || mortar
                .admitted_work
                .checked_add(mortar.retry_reserved_work)
                .is_none_or(|v| v > mortar.maximum_work)
        {
            return Err(Error::InvalidInput("FSI checkpoint mortar budget"));
        }
    }
    let mut fsi = 0usize;
    let mut network = 0usize;
    let mut steps = 0usize;
    let mut attempts = 0usize;
    let mut previous: Option<f64> = None;
    for record in &meta.steps {
        if !record.time_s.is_finite()
            || !record.dt_s.is_finite()
            || record.dt_s <= 0.
            || record.time_s <= 0.
            || previous.is_some_and(|p| {
                record.time_s <= p
                    || ((record.time_s - p) - record.dt_s).abs()
                        > 1e-14_f64.max(record.time_s.abs() * 1e-12)
            })
            || record.port_pressures_pa.len() != meta.ports.len()
            || record.port_relative_volumes_m3.len() != meta.ports.len()
            || record.port_source_start_m3_s.len() != meta.ports.len()
            || record.port_source_end_m3_s.len() != meta.ports.len()
            || record.fsi_evaluations == 0
            || record.network_evaluations == 0
            || record.network_evaluations > record.fsi_evaluations
            || record.network.steps == 0
            || record.network.attempts < record.network.steps
            || record.network_steps < record.network.steps
            || record.network_attempts < record.network.attempts
            || record.network_attempts < record.network_steps
            || !(1..=50).contains(&record.fsi.iterations)
            || record
                .network
                .accepted_step_durations_seconds
                .as_ref()
                .is_some_and(|v| {
                    v.len() > 64
                        || v.len() != record.network.steps
                        || v.iter().any(|x| !x.is_finite() || *x <= 0.)
                        || (v.iter().sum::<f64>() - record.dt_s).abs()
                            > 1e-14_f64.max(record.time_s.abs() * 1e-12)
                })
            || record.cumulative_volume_change_m3.abs()
                > meta.budget.maximum_cumulative_volume_error_m3
        {
            return Err(Error::InvalidInput("FSI checkpoint step history"));
        }
        previous = Some(record.time_s);
        fsi = fsi
            .checked_add(record.fsi_evaluations)
            .ok_or(Error::ResourceLimit("FSI checkpoint counters"))?;
        network = network
            .checked_add(record.network_evaluations)
            .ok_or(Error::ResourceLimit("FSI checkpoint counters"))?;
        steps = steps
            .checked_add(record.network_steps)
            .ok_or(Error::ResourceLimit("FSI checkpoint counters"))?;
        attempts = attempts
            .checked_add(record.network_attempts)
            .ok_or(Error::ResourceLimit("FSI checkpoint counters"))?;
    }
    if (fsi, network, steps, attempts)
        != (
            meta.usage.fsi_evaluations,
            meta.usage.network_evaluations,
            meta.usage.network_steps,
            meta.usage.network_attempts,
        )
    {
        return Err(Error::InvalidInput("FSI checkpoint counters"));
    }
    Ok(())
}

/// Restore a committed run against caller-supplied reference models and
/// policy. Hashes detect corruption only; a forged, rehashed checkpoint can
/// change histories or budgets. Callers must authenticate and prevent rollback.
pub fn restore_checkpoint<'body, 'mesh>(
    bytes: &[u8],
    template: RestoreTemplate<'_, 'body, 'mesh>,
    cancelled: impl Fn() -> bool,
) -> Result<Run<'body, 'mesh>> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    let policy = template.policy;
    policy.limits.validate()?;
    if bytes.len() > policy.limits.maximum_bytes {
        return Err(Error::ResourceLimit("FSI checkpoint size"));
    }
    if bytes.len() < HEADER + DIGEST {
        return Err(Error::InvalidInput("FSI checkpoint truncated"));
    }
    let (payload, digest) = bytes.split_at(bytes.len() - DIGEST);
    if Sha256::digest(payload).as_slice() != digest {
        return Err(Error::InvalidInput("FSI checkpoint checksum"));
    }
    let mut reader = Reader {
        bytes: payload,
        position: 0,
    };
    if reader.take(8)? != MAGIC {
        return Err(Error::InvalidInput("FSI checkpoint header"));
    }
    if reader.u32()? != 1 {
        return Err(Error::Unsupported("FSI checkpoint version"));
    }
    if reader.u32()? != 0 {
        return Err(Error::InvalidInput("FSI checkpoint flags"));
    }
    let saved_definition = reader.take(32)?;
    let mut sizes = [0usize; 7];
    for size in &mut sizes {
        *size = reader.usize()?;
    }
    if sizes[0] > policy.limits.maximum_json_bytes
        || length(&sizes, policy.limits.maximum_bytes)? != bytes.len()
    {
        return Err(Error::InvalidInput("FSI checkpoint lengths"));
    }
    let definition = match template.interface {
        CheckpointInterface::Matching(i) => {
            if !std::ptr::eq(i.fluid_reference(), template.fluid_reference_model.mesh())
                || !std::ptr::eq(i.structural_reference(), template.body.mesh())
            {
                return Err(Error::InvalidInput("FSI checkpoint reference identity"));
            }
            RunDefinition::Matching(i.definition())
        }
        CheckpointInterface::Mortar(i, _) => {
            if !std::ptr::eq(
                i.overlap().transfer.fluid_mesh(),
                template.fluid_reference_model.mesh(),
            ) || !std::ptr::eq(i.overlap().transfer.structural_mesh(), template.body.mesh())
            {
                return Err(Error::InvalidInput("FSI checkpoint reference identity"));
            }
            RunDefinition::Mortar(i.definition())
        }
    };
    if saved_definition
        != interface_digest(&definition, policy.limits.maximum_json_bytes, &cancelled)?
    {
        return Err(Error::InvalidInput("FSI checkpoint interface"));
    }
    let meta: Metadata = serde_json::from_slice(reader.take(sizes[0])?)
        .map_err(|_| Error::InvalidInput("FSI checkpoint metadata"))?;
    if cancelled() {
        return Err(Error::Cancelled);
    }
    validate_metadata(&meta, policy)?;
    if meta.source_profile != template.options.source_profile
        || meta.ports.len() != template.options.ports.len()
        || meta
            .ports
            .iter()
            .zip(&template.options.ports)
            .any(|(a, b)| a.compartment != b.compartment || a.faces != b.faces)
        || matches!(template.interface, CheckpointInterface::Mortar(..))
            != meta.mortar_usage.is_some()
    {
        return Err(Error::InvalidInput(
            "FSI checkpoint continuation definition",
        ));
    }
    let fluid_layout = reader.take(sizes[1])?;
    let fluid_state = reader.take(sizes[2])?;
    let solid_layout = reader.take(sizes[3])?;
    let solid_state = reader.take(sizes[4])?;
    let circuit_layout = reader.take(sizes[5])?;
    let circuit_state = reader.take(sizes[6])?;
    if reader.position != payload.len() {
        return Err(Error::InvalidInput("FSI checkpoint trailing bytes"));
    }
    let solid = template.body.checkpoint_restore(
        solid_layout,
        solid_state,
        policy.structural_tolerance,
        &cancelled,
    )?;
    let circulation =
        template
            .circulation
            .checkpoint_restore(circuit_layout, circuit_state, &cancelled)?;
    let mesh = mesh_from_checkpoint_layout(fluid_layout, policy.geometry_limits, &cancelled)?;
    let step = tetra_p2_fsi::Step::restore_checkpoint(
        mesh,
        solid,
        template.fluid_reference_model,
        fluid_layout,
        fluid_state,
        meta.step,
        &cancelled,
    )?;
    let time = step.solid().time_s();
    if (time - circulation.time_seconds()).abs() > 1e-14_f64.max(time.abs() * 1e-12) {
        return Err(Error::InvalidInput("FSI checkpoint clocks"));
    }
    let solid_mesh = tetra_p2_fsi::solid_configuration(
        template.body.mesh(),
        step.solid().displacement_m(),
        template.options.fsi.structural_mesh,
        &cancelled,
    )?;
    match template.interface {
        CheckpointInterface::Matching(i) => {
            i.traction_transfer(step.endpoint_mesh(), &solid_mesh, &cancelled)?;
        }
        CheckpointInterface::Mortar(i, limits) => {
            i.measure_configuration(step.endpoint_mesh(), &solid_mesh, &cancelled)?
                .admit(limits.maximum_gap_m, limits.minimum_opposition_cos)?;
        }
    }
    let model = step.endpoint_model(&cancelled)?;
    validate_kinetic_port_conventions(&meta.ports, model.kinetic_pressure_faces())?;
    let face_port = validate_ports(
        model.traction_faces(),
        model.density_kg_m3(),
        &circulation,
        &meta.ports,
        template.options.coupling,
    )?;
    validate_declared_domain(&circulation, &meta.ports, model.mesh(), &cancelled)?;
    let pressures = circulation.pressures()?;
    if step
        .endpoint_port_pressure_pa()
        .iter()
        .zip(&face_port)
        .any(|(&p, &port)| {
            (p - pressures[meta.ports[port].compartment].value).abs()
                > template.options.coupling.pressure_tolerance_pa
        })
    {
        return Err(Error::InvalidInput("FSI checkpoint port pressure"));
    }
    let last = meta
        .steps
        .last()
        .ok_or(Error::InvalidInput("FSI checkpoint empty history"))?;
    if last.time_s.to_bits() != time.to_bits()
        || step
            .endpoint_port_pressure_pa()
            .iter()
            .zip(&face_port)
            .any(|(&p, &port)| p.to_bits() != last.port_pressures_pa[port].to_bits())
        || serde_json::to_vec(&last.fsi)
            .map_err(|_| Error::InvalidInput("FSI checkpoint diagnostics"))?
            != serde_json::to_vec(&step.diagnostics)
                .map_err(|_| Error::InvalidInput("FSI checkpoint diagnostics"))?
    {
        return Err(Error::InvalidInput("FSI checkpoint endpoint history"));
    }
    let cumulative = (circulation.total_volume().value - meta.initial_circuit_volume_m3)
        + (volume_with_cancel(step.endpoint_mesh(), &cancelled)? - meta.initial_fluid_volume_m3);
    if cumulative.to_bits() != last.cumulative_volume_change_m3.to_bits()
        || cumulative.abs() > meta.budget.maximum_cumulative_volume_error_m3
    {
        return Err(Error::InvalidInput("FSI checkpoint volume history"));
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(Run {
        fsi: step,
        circulation,
        steps: meta.steps,
        usage: meta.usage,
        retry_reservations: meta.retry_reservations,
        initial_circuit_volume_m3: meta.initial_circuit_volume_m3,
        initial_fluid_volume_m3: meta.initial_fluid_volume_m3,
        budget: meta.budget,
        interface_definition: definition,
        mortar_usage: meta.mortar_usage,
        ports: meta.ports,
        source_profile: meta.source_profile,
    })
}

const HYPERELASTIC_MAGIC: &[u8; 8] = b"HEMOHC01";

/// Trusted reference bodies, interface and policy for a finite-strain run.
#[derive(Clone, Copy)]
pub struct HyperelasticRestoreTemplate<'a, 'body, 'mesh> {
    pub interface: &'a SurfaceMotion<'a>,
    pub fluid_reference_model: &'a Model<'a>,
    pub body: &'body hemo_mechanics::hyperelastic::dynamics::DynamicBody<'mesh>,
    pub circulation: &'a Circulation,
    pub options: &'a Options,
    pub policy: RestorePolicy,
}

impl super::hyperelastic_run::HyperelasticRun<'_, '_> {
    /// Save accepted physical state, run history and retry reservations.
    /// Authentication, anti-rollback and build provenance remain caller-owned.
    pub fn to_hyperelastic_checkpoint_bytes(
        &self,
        limits: CheckpointLimits,
        cancelled: impl Fn() -> bool,
    ) -> Result<Vec<u8>> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        limits.validate()?;
        let meta = Metadata {
            step: self.fsi.checkpoint_metadata(),
            steps: self.steps.clone(),
            usage: self.usage,
            retry_reservations: self.retry_reservations,
            initial_circuit_volume_m3: self.initial_circuit,
            initial_fluid_volume_m3: self.initial_fluid,
            budget: self.budget,
            mortar_usage: None,
            ports: self.ports.clone(),
            source_profile: self.source_profile,
        };
        encode_hyperelastic_run(
            &self.fsi,
            &self.circulation,
            &RunDefinition::Matching(self.interface_definition.clone()),
            meta,
            limits,
            HYPERELASTIC_MAGIC,
            &cancelled,
        )
    }
}

fn encode_hyperelastic_run(
    fsi: &tetra_p2_fsi::HyperelasticStep<'_, '_>,
    circulation: &Circulation,
    definition: &RunDefinition,
    meta: Metadata,
    limits: CheckpointLimits,
    magic: &[u8; 8],
    cancelled: &impl Fn() -> bool,
) -> Result<Vec<u8>> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    limits.validate()?;
    let fingerprint = interface_digest(definition, limits.maximum_json_bytes, cancelled)?;
    let metadata = json_bytes(&meta, limits.maximum_json_bytes, &cancelled)?;
    // JSON encodes non-finite floats as null; reject any non-round-trippable metadata.
    let _: Metadata = serde_json::from_slice(&metadata)
        .map_err(|_| Error::InvalidInput("FSI checkpoint metadata"))?;
    let model = fsi.endpoint_model(cancelled)?;
    let fluid = fsi.bind_fluid(&model)?;
    let fluid_layout = model.checkpoint_layout(cancelled)?;
    let fluid_state = fluid.checkpoint_state(cancelled)?;
    let solid_layout = fsi.solid().body().checkpoint_layout(cancelled)?;
    let solid_state = fsi.solid().checkpoint_state(cancelled)?;
    let circuit_layout = circulation.checkpoint_layout(cancelled)?;
    let circuit_state = circulation.checkpoint_state(cancelled)?;
    let parts: [&[u8]; 7] = [
        &metadata,
        &fluid_layout,
        &fluid_state,
        &solid_layout,
        &solid_state,
        &circuit_layout,
        &circuit_state,
    ];
    let lens: Vec<_> = parts.iter().map(|p| p.len()).collect();
    let total = length(&lens, limits.maximum_bytes)?;
    let mut out = Vec::with_capacity(total);
    out.extend_from_slice(magic);
    out.extend_from_slice(&1u32.to_le_bytes());
    out.extend_from_slice(&0u32.to_le_bytes());
    out.extend_from_slice(&fingerprint);
    for n in lens {
        put_usize(&mut out, n)?;
    }
    for part in parts {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        out.extend_from_slice(part);
    }
    let hash = Sha256::digest(&out);
    out.extend_from_slice(&hash);
    if out.len() != total {
        return Err(Error::Numerical("FSI checkpoint length"));
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(out)
}

/// Restore against trusted templates and caller-supplied policy. The checksum
/// detects corruption but does not authenticate or prevent rollback.
pub fn restore_hyperelastic_checkpoint<'body, 'mesh>(
    bytes: &[u8],
    template: HyperelasticRestoreTemplate<'_, 'body, 'mesh>,
    cancelled: impl Fn() -> bool,
) -> Result<super::hyperelastic_run::HyperelasticRun<'body, 'mesh>> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    let policy = template.policy;
    policy.limits.validate()?;
    if bytes.len() > policy.limits.maximum_bytes {
        return Err(Error::ResourceLimit("FSI checkpoint size"));
    }
    if bytes.len() < HEADER + DIGEST {
        return Err(Error::InvalidInput("FSI checkpoint truncated"));
    }
    let (payload, digest) = bytes.split_at(bytes.len() - DIGEST);
    if Sha256::digest(payload).as_slice() != digest {
        return Err(Error::InvalidInput("FSI checkpoint checksum"));
    }
    let mut reader = Reader {
        bytes: payload,
        position: 0,
    };
    if reader.take(8)? != HYPERELASTIC_MAGIC {
        return Err(Error::InvalidInput("FSI checkpoint header"));
    }
    if reader.u32()? != 1 {
        return Err(Error::Unsupported("FSI checkpoint version"));
    }
    if reader.u32()? != 0 {
        return Err(Error::InvalidInput("FSI checkpoint flags"));
    }
    let saved_definition = reader.take(32)?;
    let mut sizes = [0usize; 7];
    for size in &mut sizes {
        *size = reader.usize()?;
    }
    if sizes[0] > policy.limits.maximum_json_bytes
        || length(&sizes, policy.limits.maximum_bytes)? != bytes.len()
    {
        return Err(Error::InvalidInput("FSI checkpoint lengths"));
    }
    if !std::ptr::eq(
        template.interface.fluid_reference(),
        template.fluid_reference_model.mesh(),
    ) || !std::ptr::eq(
        template.interface.structural_reference(),
        template.body.mesh(),
    ) {
        return Err(Error::InvalidInput("FSI checkpoint reference identity"));
    }
    let definition = RunDefinition::Matching(template.interface.definition());
    if saved_definition
        != interface_digest(&definition, policy.limits.maximum_json_bytes, &cancelled)?
    {
        return Err(Error::InvalidInput("FSI checkpoint interface"));
    }
    let meta: Metadata = serde_json::from_slice(reader.take(sizes[0])?)
        .map_err(|_| Error::InvalidInput("FSI checkpoint metadata"))?;
    if cancelled() {
        return Err(Error::Cancelled);
    }
    validate_metadata(&meta, policy)?;
    if meta.source_profile != template.options.source_profile
        || meta.ports.len() != template.options.ports.len()
        || meta
            .ports
            .iter()
            .zip(&template.options.ports)
            .any(|(a, b)| a.compartment != b.compartment || a.faces != b.faces)
        || meta.mortar_usage.is_some()
    {
        return Err(Error::InvalidInput(
            "FSI checkpoint continuation definition",
        ));
    }
    let fluid_layout = reader.take(sizes[1])?;
    let fluid_state = reader.take(sizes[2])?;
    let solid_layout = reader.take(sizes[3])?;
    let solid_state = reader.take(sizes[4])?;
    let circuit_layout = reader.take(sizes[5])?;
    let circuit_state = reader.take(sizes[6])?;
    if reader.position != payload.len() {
        return Err(Error::InvalidInput("FSI checkpoint trailing bytes"));
    }
    let solid = template.body.checkpoint_restore(
        solid_layout,
        solid_state,
        policy.structural_tolerance,
        &cancelled,
    )?;
    let circulation =
        template
            .circulation
            .checkpoint_restore(circuit_layout, circuit_state, &cancelled)?;
    let mesh = mesh_from_checkpoint_layout(fluid_layout, policy.geometry_limits, &cancelled)?;
    let step = tetra_p2_fsi::HyperelasticStep::restore_checkpoint(
        mesh,
        solid,
        template.fluid_reference_model,
        fluid_layout,
        fluid_state,
        meta.step,
        &cancelled,
    )?;
    let time = step.solid().time_s();
    if (time - circulation.time_seconds()).abs() > 1e-14_f64.max(time.abs() * 1e-12) {
        return Err(Error::InvalidInput("FSI checkpoint clocks"));
    }
    let solid_mesh = tetra_p2_fsi::solid_configuration(
        template.body.mesh(),
        step.solid().displacement_m(),
        template.options.fsi.structural_mesh,
        &cancelled,
    )?;
    template
        .interface
        .traction_transfer(step.endpoint_mesh(), &solid_mesh, &cancelled)?;
    let model = step.endpoint_model(&cancelled)?;
    validate_kinetic_port_conventions(&meta.ports, model.kinetic_pressure_faces())?;
    let face_port = validate_ports(
        model.traction_faces(),
        model.density_kg_m3(),
        &circulation,
        &meta.ports,
        template.options.coupling,
    )?;
    validate_declared_domain(&circulation, &meta.ports, model.mesh(), &cancelled)?;
    let pressures = circulation.pressures()?;
    if step
        .endpoint_port_pressure_pa()
        .iter()
        .zip(&face_port)
        .any(|(&p, &port)| {
            (p - pressures[meta.ports[port].compartment].value).abs()
                > template.options.coupling.pressure_tolerance_pa
        })
    {
        return Err(Error::InvalidInput("FSI checkpoint port pressure"));
    }
    let last = meta
        .steps
        .last()
        .ok_or(Error::InvalidInput("FSI checkpoint empty history"))?;
    if last.time_s.to_bits() != time.to_bits()
        || step
            .endpoint_port_pressure_pa()
            .iter()
            .zip(&face_port)
            .any(|(&p, &port)| p.to_bits() != last.port_pressures_pa[port].to_bits())
        || serde_json::to_vec(&last.fsi)
            .map_err(|_| Error::InvalidInput("FSI checkpoint diagnostics"))?
            != serde_json::to_vec(step.diagnostics())
                .map_err(|_| Error::InvalidInput("FSI checkpoint diagnostics"))?
    {
        return Err(Error::InvalidInput("FSI checkpoint endpoint history"));
    }
    let cumulative = (circulation.total_volume().value - meta.initial_circuit_volume_m3)
        + (volume_with_cancel(step.endpoint_mesh(), &cancelled)? - meta.initial_fluid_volume_m3);
    if cumulative.to_bits() != last.cumulative_volume_change_m3.to_bits()
        || cumulative.abs() > meta.budget.maximum_cumulative_volume_error_m3
    {
        return Err(Error::InvalidInput("FSI checkpoint volume history"));
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    let RunDefinition::Matching(interface_definition) = definition else {
        return Err(Error::InvalidInput("FSI checkpoint interface"));
    };
    Ok(super::hyperelastic_run::HyperelasticRun {
        fsi: step,
        circulation,
        steps: meta.steps,
        usage: meta.usage,
        retry_reservations: meta.retry_reservations,
        initial_circuit: meta.initial_circuit_volume_m3,
        initial_fluid: meta.initial_fluid_volume_m3,
        budget: meta.budget,
        interface_definition,
        ports: meta.ports,
        source_profile: meta.source_profile,
    })
}

const HYPERELASTIC_MORTAR_MAGIC: &[u8; 8] = b"HEMOMH01";

/// Trusted reference models, fixed mortar and policy for a finite-strain run.
#[derive(Clone, Copy)]
pub struct HyperelasticMortarRestoreTemplate<'a, 'body, 'mesh> {
    pub interface: &'a CoplanarMortar<'a>,
    pub mortar: tetra_p2_fsi::MortarFsiOptions,
    pub fluid_reference_model: &'a Model<'a>,
    pub body: &'body hemo_mechanics::hyperelastic::dynamics::DynamicBody<'mesh>,
    pub circulation: &'a Circulation,
    pub options: &'a Options,
    pub policy: RestorePolicy,
}

impl super::hyperelastic_mortar_run::HyperelasticMortarRun<'_, '_> {
    /// Save an accepted run, including conservative mortar and retry ledgers.
    /// Caller-owned authentication, anti-rollback and provenance are required.
    pub fn to_hyperelastic_mortar_checkpoint_bytes(
        &self,
        limits: CheckpointLimits,
        cancelled: impl Fn() -> bool,
    ) -> Result<Vec<u8>> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        limits.validate()?;
        let meta = Metadata {
            step: self.fsi.checkpoint_metadata(),
            steps: self.steps.clone(),
            usage: self.usage,
            retry_reservations: self.retry_reservations,
            initial_circuit_volume_m3: self.initial_circuit,
            initial_fluid_volume_m3: self.initial_fluid,
            budget: self.budget,
            mortar_usage: Some(self.mortar_usage),
            ports: self.ports.clone(),
            source_profile: self.source_profile,
        };
        encode_hyperelastic_run(
            &self.fsi,
            &self.circulation,
            &RunDefinition::Mortar(self.interface_definition.clone()),
            meta,
            limits,
            HYPERELASTIC_MORTAR_MAGIC,
            &cancelled,
        )
    }
}

/// Restore a fixed-reference finite-strain mortar run against trusted templates.
/// The checksum detects corruption only; callers must authenticate the payload.
pub fn restore_hyperelastic_mortar_checkpoint<'body, 'mesh>(
    bytes: &[u8],
    template: HyperelasticMortarRestoreTemplate<'_, 'body, 'mesh>,
    cancelled: impl Fn() -> bool,
) -> Result<super::hyperelastic_mortar_run::HyperelasticMortarRun<'body, 'mesh>> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    let policy = template.policy;
    policy.limits.validate()?;
    if bytes.len() > policy.limits.maximum_bytes {
        return Err(Error::ResourceLimit("FSI checkpoint size"));
    }
    if bytes.len() < HEADER + DIGEST {
        return Err(Error::InvalidInput("FSI checkpoint truncated"));
    }
    let (payload, digest) = bytes.split_at(bytes.len() - DIGEST);
    if Sha256::digest(payload).as_slice() != digest {
        return Err(Error::InvalidInput("FSI checkpoint checksum"));
    }
    let mut reader = Reader {
        bytes: payload,
        position: 0,
    };
    if reader.take(8)? != HYPERELASTIC_MORTAR_MAGIC {
        return Err(Error::InvalidInput("FSI checkpoint header"));
    }
    if reader.u32()? != 1 {
        return Err(Error::Unsupported("FSI checkpoint version"));
    }
    if reader.u32()? != 0 {
        return Err(Error::InvalidInput("FSI checkpoint flags"));
    }
    let saved_definition = reader.take(32)?;
    let mut sizes = [0usize; 7];
    for size in &mut sizes {
        *size = reader.usize()?;
    }
    if sizes[0] > policy.limits.maximum_json_bytes
        || length(&sizes, policy.limits.maximum_bytes)? != bytes.len()
    {
        return Err(Error::InvalidInput("FSI checkpoint lengths"));
    }
    if !std::ptr::eq(
        template.interface.overlap().transfer.fluid_mesh(),
        template.fluid_reference_model.mesh(),
    ) || !std::ptr::eq(
        template.interface.overlap().transfer.structural_mesh(),
        template.body.mesh(),
    ) {
        return Err(Error::InvalidInput("FSI checkpoint reference identity"));
    }
    let definition = RunDefinition::Mortar(template.interface.definition());
    if saved_definition
        != interface_digest(&definition, policy.limits.maximum_json_bytes, &cancelled)?
    {
        return Err(Error::InvalidInput("FSI checkpoint interface"));
    }
    let meta: Metadata = serde_json::from_slice(reader.take(sizes[0])?)
        .map_err(|_| Error::InvalidInput("FSI checkpoint metadata"))?;
    if cancelled() {
        return Err(Error::Cancelled);
    }
    validate_metadata(&meta, policy)?;
    if meta.source_profile != template.options.source_profile
        || meta.ports.len() != template.options.ports.len()
        || meta
            .ports
            .iter()
            .zip(&template.options.ports)
            .any(|(a, b)| a.compartment != b.compartment || a.faces != b.faces)
        || meta.mortar_usage.is_none()
    {
        return Err(Error::InvalidInput(
            "FSI checkpoint continuation definition",
        ));
    }
    let fluid_layout = reader.take(sizes[1])?;
    let fluid_state = reader.take(sizes[2])?;
    let solid_layout = reader.take(sizes[3])?;
    let solid_state = reader.take(sizes[4])?;
    let circuit_layout = reader.take(sizes[5])?;
    let circuit_state = reader.take(sizes[6])?;
    if reader.position != payload.len() {
        return Err(Error::InvalidInput("FSI checkpoint trailing bytes"));
    }
    let solid = template.body.checkpoint_restore(
        solid_layout,
        solid_state,
        policy.structural_tolerance,
        &cancelled,
    )?;
    let circulation =
        template
            .circulation
            .checkpoint_restore(circuit_layout, circuit_state, &cancelled)?;
    let mesh = mesh_from_checkpoint_layout(fluid_layout, policy.geometry_limits, &cancelled)?;
    let step = tetra_p2_fsi::HyperelasticStep::restore_checkpoint(
        mesh,
        solid,
        template.fluid_reference_model,
        fluid_layout,
        fluid_state,
        meta.step,
        &cancelled,
    )?;
    let time = step.solid().time_s();
    if (time - circulation.time_seconds()).abs() > 1e-14_f64.max(time.abs() * 1e-12) {
        return Err(Error::InvalidInput("FSI checkpoint clocks"));
    }
    let solid_mesh = tetra_p2_fsi::solid_configuration(
        template.body.mesh(),
        step.solid().displacement_m(),
        template.options.fsi.structural_mesh,
        &cancelled,
    )?;
    template
        .interface
        .measure_configuration(step.endpoint_mesh(), &solid_mesh, &cancelled)?
        .admit(
            template.mortar.maximum_gap_m,
            template.mortar.minimum_opposition_cos,
        )?;
    let model = step.endpoint_model(&cancelled)?;
    validate_kinetic_port_conventions(&meta.ports, model.kinetic_pressure_faces())?;
    let face_port = validate_ports(
        model.traction_faces(),
        model.density_kg_m3(),
        &circulation,
        &meta.ports,
        template.options.coupling,
    )?;
    validate_declared_domain(&circulation, &meta.ports, model.mesh(), &cancelled)?;
    let pressures = circulation.pressures()?;
    if step
        .endpoint_port_pressure_pa()
        .iter()
        .zip(&face_port)
        .any(|(&p, &port)| {
            (p - pressures[meta.ports[port].compartment].value).abs()
                > template.options.coupling.pressure_tolerance_pa
        })
    {
        return Err(Error::InvalidInput("FSI checkpoint port pressure"));
    }
    let last = meta
        .steps
        .last()
        .ok_or(Error::InvalidInput("FSI checkpoint empty history"))?;
    if last.time_s.to_bits() != time.to_bits()
        || step
            .endpoint_port_pressure_pa()
            .iter()
            .zip(&face_port)
            .any(|(&p, &port)| p.to_bits() != last.port_pressures_pa[port].to_bits())
        || serde_json::to_vec(&last.fsi)
            .map_err(|_| Error::InvalidInput("FSI checkpoint diagnostics"))?
            != serde_json::to_vec(step.diagnostics())
                .map_err(|_| Error::InvalidInput("FSI checkpoint diagnostics"))?
    {
        return Err(Error::InvalidInput("FSI checkpoint endpoint history"));
    }
    let cumulative = (circulation.total_volume().value - meta.initial_circuit_volume_m3)
        + (volume_with_cancel(step.endpoint_mesh(), &cancelled)? - meta.initial_fluid_volume_m3);
    if cumulative.to_bits() != last.cumulative_volume_change_m3.to_bits()
        || cumulative.abs() > meta.budget.maximum_cumulative_volume_error_m3
    {
        return Err(Error::InvalidInput("FSI checkpoint volume history"));
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    let RunDefinition::Mortar(interface_definition) = definition else {
        return Err(Error::InvalidInput("FSI checkpoint interface"));
    };
    Ok(super::hyperelastic_mortar_run::HyperelasticMortarRun {
        fsi: step,
        circulation,
        steps: meta.steps,
        usage: meta.usage,
        retry_reservations: meta.retry_reservations,
        mortar_usage: meta
            .mortar_usage
            .ok_or(Error::InvalidInput("FSI checkpoint mortar budget"))?,
        initial_circuit: meta.initial_circuit_volume_m3,
        initial_fluid: meta.initial_fluid_volume_m3,
        budget: meta.budget,
        interface_definition,
        ports: meta.ports,
        source_profile: meta.source_profile,
    })
}

const OBJECTIVE_MAGIC: &[u8; 8] = b"HEMOOC01";
const OBJECTIVE_HEADER: usize = 64;

/// Trusted templates and limits for restoring an objective-interface run.
/// The objective step limits must match the last accepted step's options.
pub struct ObjectiveRestoreTemplate<'i, 'body, 'mesh> {
    pub interface: &'i crate::surface_overlap::ObjectiveMortar<'i>,
    pub fluid_reference_model: &'i Model<'i>,
    pub body: &'body DynamicBody<'mesh>,
    pub circulation: &'i Circulation,
    pub options: &'i Options,
    pub objective: super::ObjectiveCirculationOptions,
    pub policy: RestorePolicy,
}

impl super::objective_run::ObjectiveRun<'_, '_, '_> {
    /// Save the accepted objective transfer and physical run. The caller must
    /// authenticate storage, prevent rollback, and bind it to a solver build.
    pub fn to_objective_checkpoint_bytes(
        &self,
        interface: &crate::surface_overlap::ObjectiveMortar<'_>,
        limits: CheckpointLimits,
        cancelled: impl Fn() -> bool,
    ) -> Result<Vec<u8>> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        limits.validate()?;
        if !self.interface.belongs_to(interface) {
            return Err(Error::InvalidInput("objective checkpoint operator"));
        }
        let options = json_bytes(
            &interface.checkpoint_options(),
            limits.maximum_json_bytes,
            &cancelled,
        )?;
        let fingerprint = Sha256::digest(&options);
        let history = json_bytes(
            self.interface.checkpoint_history(),
            limits.maximum_json_bytes,
            &cancelled,
        )?;
        let _: crate::surface_overlap::ObjectiveStepHistory = serde_json::from_slice(&history)
            .map_err(|_| Error::InvalidInput("objective checkpoint history"))?;
        let meta = Metadata {
            step: self.fsi.checkpoint_metadata(),
            steps: self.steps.clone(),
            usage: self.usage,
            retry_reservations: self.retry_reservations,
            initial_circuit_volume_m3: self.initial_circuit,
            initial_fluid_volume_m3: self.initial_fluid,
            budget: self.budget,
            mortar_usage: Some(self.mortar_usage),
            ports: self.ports.clone(),
            source_profile: self.source_profile,
        };
        let definition = RunDefinition::Mortar(interface.base().definition());
        let inner = encode_run(
            &self.fsi,
            &self.circulation,
            &definition,
            meta,
            limits,
            &cancelled,
        )?;
        let total = OBJECTIVE_HEADER
            .checked_add(DIGEST)
            .and_then(|v| v.checked_add(history.len()))
            .and_then(|v| v.checked_add(inner.len()))
            .filter(|v| *v <= limits.maximum_bytes)
            .ok_or(Error::ResourceLimit("objective checkpoint size"))?;
        let mut out = Vec::with_capacity(total);
        out.extend_from_slice(OBJECTIVE_MAGIC);
        out.extend_from_slice(&1u32.to_le_bytes());
        out.extend_from_slice(&0u32.to_le_bytes());
        out.extend_from_slice(&fingerprint);
        put_usize(&mut out, history.len())?;
        put_usize(&mut out, inner.len())?;
        out.extend_from_slice(&history);
        if cancelled() {
            return Err(Error::Cancelled);
        }
        out.extend_from_slice(&inner);
        out.extend_from_slice(&Sha256::digest(&out));
        if out.len() != total {
            return Err(Error::Numerical("objective checkpoint length"));
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(out)
    }
}

/// Restore a bounded objective run against a trusted operator and templates.
/// SHA-256 detects corruption only; authentication and rollback protection are
/// the caller's responsibility. Reconstructing the operator consumes work.
pub fn restore_objective_checkpoint<'i, 'body, 'mesh>(
    bytes: &[u8],
    template: ObjectiveRestoreTemplate<'i, 'body, 'mesh>,
    cancelled: impl Fn() -> bool,
) -> Result<super::objective_run::ObjectiveRun<'i, 'body, 'mesh>> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    let limits = template.policy.limits;
    limits.validate()?;
    if template.options.fsi.time_scheme != hemo_solver_3d::tetra_p2::TimeScheme::BackwardEuler {
        return Err(Error::Unsupported("objective FSI requires backward Euler"));
    }
    if bytes.len() > limits.maximum_bytes {
        return Err(Error::ResourceLimit("objective checkpoint size"));
    }
    if bytes.len() < OBJECTIVE_HEADER + DIGEST {
        return Err(Error::InvalidInput("objective checkpoint truncated"));
    }
    let (payload, digest) = bytes.split_at(bytes.len() - DIGEST);
    if Sha256::digest(payload).as_slice() != digest {
        return Err(Error::InvalidInput("objective checkpoint checksum"));
    }
    let mut r = Reader {
        bytes: payload,
        position: 0,
    };
    if r.take(8)? != OBJECTIVE_MAGIC {
        return Err(Error::InvalidInput("objective checkpoint header"));
    }
    if r.u32()? != 1 {
        return Err(Error::Unsupported("objective checkpoint version"));
    }
    if r.u32()? != 0 {
        return Err(Error::InvalidInput("objective checkpoint flags"));
    }
    let fingerprint = r.take(32)?;
    let options = json_bytes(
        &template.interface.checkpoint_options(),
        limits.maximum_json_bytes,
        &cancelled,
    )?;
    if fingerprint != Sha256::digest(&options).as_slice() {
        return Err(Error::InvalidInput("objective checkpoint operator"));
    }
    let history_len = r.usize()?;
    let inner_len = r.usize()?;
    if history_len > limits.maximum_json_bytes
        || OBJECTIVE_HEADER
            .checked_add(DIGEST)
            .and_then(|v| v.checked_add(history_len))
            .and_then(|v| v.checked_add(inner_len))
            != Some(bytes.len())
    {
        return Err(Error::InvalidInput("objective checkpoint lengths"));
    }
    let history: crate::surface_overlap::ObjectiveStepHistory =
        serde_json::from_slice(r.take(history_len)?)
            .map_err(|_| Error::InvalidInput("objective checkpoint history"))?;
    let inner = r.take(inner_len)?;
    if r.position != payload.len() {
        return Err(Error::InvalidInput("objective checkpoint trailing bytes"));
    }
    if history.options != template.objective.step {
        return Err(Error::InvalidInput("objective checkpoint step options"));
    }
    let physical = restore_checkpoint(
        inner,
        RestoreTemplate {
            interface: CheckpointInterface::Mortar(
                template.interface.base(),
                template.objective.fsi,
            ),
            fluid_reference_model: template.fluid_reference_model,
            body: template.body,
            circulation: template.circulation,
            options: template.options,
            policy: template.policy,
        },
        &cancelled,
    )?;
    let last = physical
        .steps
        .last()
        .ok_or(Error::InvalidInput("objective checkpoint empty history"))?;
    if history.dt_s.to_bits() != last.dt_s.to_bits() {
        return Err(Error::InvalidInput("objective checkpoint step time"));
    }
    let interface = template.interface.restore_step_history(
        history,
        template.objective.step.maximum_total_work,
        &cancelled,
    )?;
    for tolerance in [
        template.objective.history_displacement_tolerance_m,
        template.objective.history_velocity_tolerance_m_s,
        template.objective.old_fluid_geometry_tolerance_m,
        template
            .options
            .fsi
            .absolute_interface_velocity_tolerance_m_s,
    ] {
        if !tolerance.is_finite() || tolerance < 0. {
            return Err(Error::InvalidInput("objective checkpoint tolerance"));
        }
    }
    let solid = physical.fsi.solid();
    if interface.structural_displacement_m().len() != solid.displacement_m().len()
        || interface.structural_velocity_m_s().len() != solid.velocity_m_s().len()
    {
        return Err(Error::InvalidInput("objective checkpoint state size"));
    }
    for (i, ((u, actual_u), (v, actual_v))) in interface
        .structural_displacement_m()
        .iter()
        .zip(solid.displacement_m())
        .zip(
            interface
                .structural_velocity_m_s()
                .iter()
                .zip(solid.velocity_m_s()),
        )
        .enumerate()
    {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        for k in 0..3 {
            if (u[k] - actual_u[k]).abs() > template.objective.history_displacement_tolerance_m
                || (v[k] - actual_v[k]).abs() > template.objective.history_velocity_tolerance_m_s
            {
                return Err(Error::InvalidInput(
                    "objective checkpoint structural history",
                ));
            }
        }
    }
    let state = template
        .interface
        .state(solid.displacement_m(), &cancelled)?;
    let reference = template.interface.base().overlap().transfer.fluid_mesh();
    let endpoint = physical.fsi.endpoint_mesh();
    if endpoint.vertices_m().len() != reference.vertices_m().len()
        || endpoint.cells() != reference.cells()
    {
        return Err(Error::InvalidInput("objective checkpoint topology"));
    }
    for (i, (&vertex, displacement)) in template
        .interface
        .fluid_vertices()
        .iter()
        .zip(state.displacement_m())
        .enumerate()
    {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let actual = endpoint.vertices_m()[vertex];
        let original = reference.vertices_m()[vertex];
        let gap = std::array::from_fn::<_, 3, _>(|k| actual[k] - original[k] - displacement[k]);
        if gap[0].hypot(gap[1]).hypot(gap[2]) > template.objective.old_fluid_geometry_tolerance_m {
            return Err(Error::InvalidInput("objective checkpoint fluid geometry"));
        }
    }
    if interface.wall_velocity_m_s().len() != template.interface.fluid_vertices().len() {
        return Err(Error::InvalidInput("objective checkpoint wall size"));
    }
    for (i, (&vertex, wall)) in template
        .interface
        .fluid_vertices()
        .iter()
        .zip(interface.wall_velocity_m_s())
        .enumerate()
    {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let mesh = physical.fsi.endpoint_mesh_velocity_m_s()[vertex];
        for k in 0..3 {
            if (wall[k] - mesh[k]).abs()
                > template
                    .options
                    .fsi
                    .absolute_interface_velocity_tolerance_m_s
            {
                return Err(Error::InvalidInput("objective checkpoint wall velocity"));
            }
        }
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(super::objective_run::ObjectiveRun {
        fsi: physical.fsi,
        circulation: physical.circulation,
        interface,
        steps: physical.steps,
        usage: physical.usage,
        retry_reservations: physical.retry_reservations,
        mortar_usage: physical
            .mortar_usage
            .ok_or(Error::InvalidInput("objective checkpoint mortar ledger"))?,
        initial_circuit: physical.initial_circuit_volume_m3,
        initial_fluid: physical.initial_fluid_volume_m3,
        budget: physical.budget,
        ports: physical.ports,
        source_profile: physical.source_profile,
    })
}

const HYPERELASTIC_OBJECTIVE_MAGIC: &[u8; 8] = b"HEMOOH01";

/// Trusted templates and limits for restoring a finite-strain objective-interface run.
/// The objective step limits must match the last accepted step's options.
pub struct HyperelasticObjectiveRestoreTemplate<'i, 'body, 'mesh> {
    pub interface: &'i crate::surface_overlap::ObjectiveMortar<'i>,
    pub fluid_reference_model: &'i Model<'i>,
    pub body: &'body hemo_mechanics::hyperelastic::dynamics::DynamicBody<'mesh>,
    pub circulation: &'i Circulation,
    pub options: &'i Options,
    pub objective: super::ObjectiveCirculationOptions,
    pub policy: RestorePolicy,
}

impl super::hyperelastic_objective_run::HyperelasticObjectiveRun<'_, '_, '_> {
    /// Save the accepted objective transfer and physical run. The caller must
    /// authenticate storage, prevent rollback, and bind it to a solver build.
    pub fn to_hyperelastic_objective_checkpoint_bytes(
        &self,
        interface: &crate::surface_overlap::ObjectiveMortar<'_>,
        limits: CheckpointLimits,
        cancelled: impl Fn() -> bool,
    ) -> Result<Vec<u8>> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        limits.validate()?;
        if !self.interface.belongs_to(interface) {
            return Err(Error::InvalidInput("objective checkpoint operator"));
        }
        let options = json_bytes(
            &interface.checkpoint_options(),
            limits.maximum_json_bytes,
            &cancelled,
        )?;
        let fingerprint = Sha256::digest(&options);
        let history = json_bytes(
            self.interface.checkpoint_history(),
            limits.maximum_json_bytes,
            &cancelled,
        )?;
        let _: crate::surface_overlap::ObjectiveStepHistory = serde_json::from_slice(&history)
            .map_err(|_| Error::InvalidInput("objective checkpoint history"))?;
        let meta = Metadata {
            step: self.fsi.checkpoint_metadata(),
            steps: self.steps.clone(),
            usage: self.usage,
            retry_reservations: self.retry_reservations,
            initial_circuit_volume_m3: self.initial_circuit,
            initial_fluid_volume_m3: self.initial_fluid,
            budget: self.budget,
            mortar_usage: Some(self.mortar_usage),
            ports: self.ports.clone(),
            source_profile: self.source_profile,
        };
        let definition = RunDefinition::Mortar(interface.base().definition());
        let inner = encode_hyperelastic_run(
            &self.fsi,
            &self.circulation,
            &definition,
            meta,
            limits,
            HYPERELASTIC_MORTAR_MAGIC,
            &cancelled,
        )?;
        let total = OBJECTIVE_HEADER
            .checked_add(DIGEST)
            .and_then(|v| v.checked_add(history.len()))
            .and_then(|v| v.checked_add(inner.len()))
            .filter(|v| *v <= limits.maximum_bytes)
            .ok_or(Error::ResourceLimit("objective checkpoint size"))?;
        let mut out = Vec::with_capacity(total);
        out.extend_from_slice(HYPERELASTIC_OBJECTIVE_MAGIC);
        out.extend_from_slice(&1u32.to_le_bytes());
        out.extend_from_slice(&0u32.to_le_bytes());
        out.extend_from_slice(&fingerprint);
        put_usize(&mut out, history.len())?;
        put_usize(&mut out, inner.len())?;
        out.extend_from_slice(&history);
        if cancelled() {
            return Err(Error::Cancelled);
        }
        out.extend_from_slice(&inner);
        out.extend_from_slice(&Sha256::digest(&out));
        if out.len() != total {
            return Err(Error::Numerical("objective checkpoint length"));
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(out)
    }
}

/// Restore a bounded objective run against a trusted operator and templates.
/// SHA-256 detects corruption only; authentication and rollback protection are
/// the caller's responsibility. Reconstructing the operator consumes work.
pub fn restore_hyperelastic_objective_checkpoint<'i, 'body, 'mesh>(
    bytes: &[u8],
    template: HyperelasticObjectiveRestoreTemplate<'i, 'body, 'mesh>,
    cancelled: impl Fn() -> bool,
) -> Result<super::hyperelastic_objective_run::HyperelasticObjectiveRun<'i, 'body, 'mesh>> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    let limits = template.policy.limits;
    limits.validate()?;
    if template.options.fsi.time_scheme != hemo_solver_3d::tetra_p2::TimeScheme::BackwardEuler {
        return Err(Error::Unsupported("objective FSI requires backward Euler"));
    }
    if bytes.len() > limits.maximum_bytes {
        return Err(Error::ResourceLimit("objective checkpoint size"));
    }
    if bytes.len() < OBJECTIVE_HEADER + DIGEST {
        return Err(Error::InvalidInput("objective checkpoint truncated"));
    }
    let (payload, digest) = bytes.split_at(bytes.len() - DIGEST);
    if Sha256::digest(payload).as_slice() != digest {
        return Err(Error::InvalidInput("objective checkpoint checksum"));
    }
    let mut r = Reader {
        bytes: payload,
        position: 0,
    };
    if r.take(8)? != HYPERELASTIC_OBJECTIVE_MAGIC {
        return Err(Error::InvalidInput("objective checkpoint header"));
    }
    if r.u32()? != 1 {
        return Err(Error::Unsupported("objective checkpoint version"));
    }
    if r.u32()? != 0 {
        return Err(Error::InvalidInput("objective checkpoint flags"));
    }
    let fingerprint = r.take(32)?;
    let options = json_bytes(
        &template.interface.checkpoint_options(),
        limits.maximum_json_bytes,
        &cancelled,
    )?;
    if fingerprint != Sha256::digest(&options).as_slice() {
        return Err(Error::InvalidInput("objective checkpoint operator"));
    }
    let history_len = r.usize()?;
    let inner_len = r.usize()?;
    if history_len > limits.maximum_json_bytes
        || OBJECTIVE_HEADER
            .checked_add(DIGEST)
            .and_then(|v| v.checked_add(history_len))
            .and_then(|v| v.checked_add(inner_len))
            != Some(bytes.len())
    {
        return Err(Error::InvalidInput("objective checkpoint lengths"));
    }
    let history: crate::surface_overlap::ObjectiveStepHistory =
        serde_json::from_slice(r.take(history_len)?)
            .map_err(|_| Error::InvalidInput("objective checkpoint history"))?;
    let inner = r.take(inner_len)?;
    if r.position != payload.len() {
        return Err(Error::InvalidInput("objective checkpoint trailing bytes"));
    }
    if history.options != template.objective.step {
        return Err(Error::InvalidInput("objective checkpoint step options"));
    }
    let physical = restore_hyperelastic_mortar_checkpoint(
        inner,
        HyperelasticMortarRestoreTemplate {
            interface: template.interface.base(),
            mortar: template.objective.fsi,
            fluid_reference_model: template.fluid_reference_model,
            body: template.body,
            circulation: template.circulation,
            options: template.options,
            policy: template.policy,
        },
        &cancelled,
    )?;
    let last = physical
        .steps
        .last()
        .ok_or(Error::InvalidInput("objective checkpoint empty history"))?;
    if history.dt_s.to_bits() != last.dt_s.to_bits() {
        return Err(Error::InvalidInput("objective checkpoint step time"));
    }
    let interface = template.interface.restore_step_history(
        history,
        template.objective.step.maximum_total_work,
        &cancelled,
    )?;
    for tolerance in [
        template.objective.history_displacement_tolerance_m,
        template.objective.history_velocity_tolerance_m_s,
        template.objective.old_fluid_geometry_tolerance_m,
        template
            .options
            .fsi
            .absolute_interface_velocity_tolerance_m_s,
    ] {
        if !tolerance.is_finite() || tolerance < 0. {
            return Err(Error::InvalidInput("objective checkpoint tolerance"));
        }
    }
    let solid = physical.fsi.solid();
    if interface.structural_displacement_m().len() != solid.displacement_m().len()
        || interface.structural_velocity_m_s().len() != solid.velocity_m_s().len()
    {
        return Err(Error::InvalidInput("objective checkpoint state size"));
    }
    for (i, ((u, actual_u), (v, actual_v))) in interface
        .structural_displacement_m()
        .iter()
        .zip(solid.displacement_m())
        .zip(
            interface
                .structural_velocity_m_s()
                .iter()
                .zip(solid.velocity_m_s()),
        )
        .enumerate()
    {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        for k in 0..3 {
            if (u[k] - actual_u[k]).abs() > template.objective.history_displacement_tolerance_m
                || (v[k] - actual_v[k]).abs() > template.objective.history_velocity_tolerance_m_s
            {
                return Err(Error::InvalidInput(
                    "objective checkpoint structural history",
                ));
            }
        }
    }
    let state = template
        .interface
        .state(solid.displacement_m(), &cancelled)?;
    let reference = template.interface.base().overlap().transfer.fluid_mesh();
    let endpoint = physical.fsi.endpoint_mesh();
    if endpoint.vertices_m().len() != reference.vertices_m().len()
        || endpoint.cells() != reference.cells()
    {
        return Err(Error::InvalidInput("objective checkpoint topology"));
    }
    for (i, (&vertex, displacement)) in template
        .interface
        .fluid_vertices()
        .iter()
        .zip(state.displacement_m())
        .enumerate()
    {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let actual = endpoint.vertices_m()[vertex];
        let original = reference.vertices_m()[vertex];
        let gap = std::array::from_fn::<_, 3, _>(|k| actual[k] - original[k] - displacement[k]);
        if gap[0].hypot(gap[1]).hypot(gap[2]) > template.objective.old_fluid_geometry_tolerance_m {
            return Err(Error::InvalidInput("objective checkpoint fluid geometry"));
        }
    }
    if interface.wall_velocity_m_s().len() != template.interface.fluid_vertices().len() {
        return Err(Error::InvalidInput("objective checkpoint wall size"));
    }
    for (i, (&vertex, wall)) in template
        .interface
        .fluid_vertices()
        .iter()
        .zip(interface.wall_velocity_m_s())
        .enumerate()
    {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let mesh = physical.fsi.endpoint_mesh_velocity_m_s()[vertex];
        for k in 0..3 {
            if (wall[k] - mesh[k]).abs()
                > template
                    .options
                    .fsi
                    .absolute_interface_velocity_tolerance_m_s
            {
                return Err(Error::InvalidInput("objective checkpoint wall velocity"));
            }
        }
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(
        super::hyperelastic_objective_run::HyperelasticObjectiveRun {
            fsi: physical.fsi,
            circulation: physical.circulation,
            interface,
            steps: physical.steps,
            usage: physical.usage,
            retry_reservations: physical.retry_reservations,
            mortar_usage: physical.mortar_usage,
            initial_circuit: physical.initial_circuit,
            initial_fluid: physical.initial_fluid,
            budget: physical.budget,
            ports: physical.ports,
            source_profile: physical.source_profile,
        },
    )
}

const MIDPOINT_MAGIC: &[u8; 8] = b"HEMOMC01";

/// Trusted templates and limits for restoring a midpoint objective run.
pub struct ObjectiveMidpointRestoreTemplate<'i, 'body, 'mesh> {
    pub interface: &'i crate::surface_overlap::ObjectiveMortar<'i>,
    pub fluid_reference_model: &'i Model<'i>,
    pub body: &'body DynamicBody<'mesh>,
    pub circulation: &'i Circulation,
    pub options: &'i Options,
    pub objective: super::ObjectiveMidpointCirculationOptions,
    pub policy: RestorePolicy,
}

#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct MidpointHistory {
    step: crate::surface_overlap::ObjectiveMidpointStepHistory,
    old_structural_force_n: Vec<[f64; 3]>,
    endpoint_structural_force_n: Vec<[f64; 3]>,
    old_fluid_residual_n: Vec<[f64; 3]>,
    endpoint_external_force_n: Vec<[f64; 3]>,
    force_limits: crate::surface_overlap::ObjectiveMidpointForceLimits,
}

impl super::midpoint_run::ObjectiveMidpointRun<'_, '_, '_> {
    /// Encode an accepted run. Storage authentication, rollback protection and
    /// binding to a solver build are the caller's responsibility.
    pub fn to_midpoint_checkpoint_bytes(
        &self,
        interface: &crate::surface_overlap::ObjectiveMortar<'_>,
        limits: CheckpointLimits,
        cancelled: impl Fn() -> bool,
    ) -> Result<Vec<u8>> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        limits.validate()?;
        if !self.interface.step.belongs_to(interface) {
            return Err(Error::InvalidInput(
                "objective midpoint checkpoint operator",
            ));
        }
        let options = json_bytes(
            &interface.checkpoint_options(),
            limits.maximum_json_bytes,
            &cancelled,
        )?;
        let history = MidpointHistory {
            step: self.interface.step.checkpoint_history().clone(),
            old_structural_force_n: self.interface.old_structural_force_n.clone(),
            endpoint_structural_force_n: self.interface.endpoint_structural_force_n.clone(),
            old_fluid_residual_n: self.interface.old_fluid_residual_n.clone(),
            endpoint_external_force_n: self.interface.endpoint_external_force_n.clone(),
            force_limits: self.interface.force_limits,
        };
        let history = json_bytes(&history, limits.maximum_json_bytes, &cancelled)?;
        let _: MidpointHistory = serde_json::from_slice(&history)
            .map_err(|_| Error::InvalidInput("objective midpoint checkpoint history"))?;
        let meta = Metadata {
            step: self.fsi.checkpoint_metadata(),
            steps: self.steps.clone(),
            usage: self.usage,
            retry_reservations: self.retry_reservations,
            initial_circuit_volume_m3: self.initial_circuit,
            initial_fluid_volume_m3: self.initial_fluid,
            budget: self.budget,
            mortar_usage: Some(self.mortar_usage),
            ports: self.ports.clone(),
            source_profile: self.source_profile,
        };
        let inner = encode_run(
            &self.fsi,
            &self.circulation,
            &RunDefinition::Mortar(interface.base().definition()),
            meta,
            limits,
            &cancelled,
        )?;
        let total = OBJECTIVE_HEADER
            .checked_add(DIGEST)
            .and_then(|v| v.checked_add(history.len()))
            .and_then(|v| v.checked_add(inner.len()))
            .filter(|v| *v <= limits.maximum_bytes)
            .ok_or(Error::ResourceLimit("objective midpoint checkpoint size"))?;
        let mut out = Vec::with_capacity(total);
        out.extend_from_slice(MIDPOINT_MAGIC);
        out.extend_from_slice(&1u32.to_le_bytes());
        out.extend_from_slice(&0u32.to_le_bytes());
        out.extend_from_slice(&Sha256::digest(&options));
        put_usize(&mut out, history.len())?;
        put_usize(&mut out, inner.len())?;
        out.extend_from_slice(&history);
        if cancelled() {
            return Err(Error::Cancelled);
        }
        out.extend_from_slice(&inner);
        out.extend_from_slice(&Sha256::digest(&out));
        if out.len() != total {
            return Err(Error::Numerical("objective midpoint checkpoint length"));
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(out)
    }
}

/// Restore a midpoint run against trusted templates and caller-selected work
/// and geometry bounds. The checksum detects corruption, not malicious edits.
pub fn restore_objective_midpoint_checkpoint<'i, 'body, 'mesh>(
    bytes: &[u8],
    template: ObjectiveMidpointRestoreTemplate<'i, 'body, 'mesh>,
    cancelled: impl Fn() -> bool,
) -> Result<super::midpoint_run::ObjectiveMidpointRun<'i, 'body, 'mesh>> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    let limits = template.policy.limits;
    limits.validate()?;
    if template.options.fsi.time_scheme != hemo_solver_3d::tetra_p2::TimeScheme::Midpoint {
        return Err(Error::Unsupported(
            "objective midpoint FSI requires midpoint",
        ));
    }
    if bytes.len() > limits.maximum_bytes {
        return Err(Error::ResourceLimit("objective midpoint checkpoint size"));
    }
    if bytes.len() < OBJECTIVE_HEADER + DIGEST {
        return Err(Error::InvalidInput(
            "objective midpoint checkpoint truncated",
        ));
    }
    let (payload, digest) = bytes.split_at(bytes.len() - DIGEST);
    if Sha256::digest(payload).as_slice() != digest {
        return Err(Error::InvalidInput(
            "objective midpoint checkpoint checksum",
        ));
    }
    let mut r = Reader {
        bytes: payload,
        position: 0,
    };
    if r.take(8)? != MIDPOINT_MAGIC {
        return Err(Error::InvalidInput("objective midpoint checkpoint header"));
    }
    if r.u32()? != 1 {
        return Err(Error::Unsupported("objective midpoint checkpoint version"));
    }
    if r.u32()? != 0 {
        return Err(Error::InvalidInput("objective midpoint checkpoint flags"));
    }
    let fingerprint = r.take(32)?;
    let options = json_bytes(
        &template.interface.checkpoint_options(),
        limits.maximum_json_bytes,
        &cancelled,
    )?;
    if fingerprint != Sha256::digest(&options).as_slice() {
        return Err(Error::InvalidInput(
            "objective midpoint checkpoint operator",
        ));
    }
    let history_len = r.usize()?;
    let inner_len = r.usize()?;
    if history_len > limits.maximum_json_bytes
        || OBJECTIVE_HEADER
            .checked_add(DIGEST)
            .and_then(|v| v.checked_add(history_len))
            .and_then(|v| v.checked_add(inner_len))
            != Some(bytes.len())
    {
        return Err(Error::InvalidInput("objective midpoint checkpoint lengths"));
    }
    let history: MidpointHistory = serde_json::from_slice(r.take(history_len)?)
        .map_err(|_| Error::InvalidInput("objective midpoint checkpoint history"))?;
    let inner = r.take(inner_len)?;
    if r.position != payload.len() {
        return Err(Error::InvalidInput(
            "objective midpoint checkpoint trailing bytes",
        ));
    }
    if history.step.options != template.objective.step
        || history.force_limits != template.objective.force
    {
        return Err(Error::InvalidInput("objective midpoint checkpoint options"));
    }
    let work = template
        .objective
        .step
        .maximum_total_work
        .checked_add(template.objective.force.maximum_total_work)
        .and_then(|v| {
            template
                .interface
                .base()
                .options()
                .maximum_work
                .checked_mul(2)
                .and_then(|base| v.checked_add(base))
        })
        .and_then(|v| u64::try_from(v).ok())
        .ok_or(Error::ResourceLimit("objective midpoint checkpoint work"))?;
    if work > template.objective.fsi.maximum_total_mortar_work
        || work > template.objective.maximum_total_mortar_work
        || work > template.policy.maximum_mortar_work
    {
        return Err(Error::ResourceLimit("objective midpoint checkpoint work"));
    }
    let physical = restore_checkpoint(
        inner,
        RestoreTemplate {
            interface: CheckpointInterface::Mortar(
                template.interface.base(),
                template.objective.fsi,
            ),
            fluid_reference_model: template.fluid_reference_model,
            body: template.body,
            circulation: template.circulation,
            options: template.options,
            policy: template.policy,
        },
        &cancelled,
    )?;
    let last = physical.steps.last().ok_or(Error::InvalidInput(
        "objective midpoint checkpoint empty history",
    ))?;
    if history.step.dt_s.to_bits() != last.dt_s.to_bits() {
        return Err(Error::InvalidInput(
            "objective midpoint checkpoint step time",
        ));
    }
    let step = template.interface.restore_midpoint_step_history(
        history.step,
        template.objective.step.maximum_total_work,
        &cancelled,
    )?;
    for value in [
        template.objective.history_displacement_tolerance_m,
        template.objective.history_velocity_tolerance_m_s,
        template.objective.old_fluid_geometry_tolerance_m,
        template
            .options
            .fsi
            .absolute_interface_velocity_tolerance_m_s,
    ] {
        if !value.is_finite() || value < 0. {
            return Err(Error::InvalidInput(
                "objective midpoint checkpoint tolerance",
            ));
        }
    }
    let solid = physical.fsi.solid();
    let ns = solid.displacement_m().len();
    if step.structural_displacement_m().len() != ns
        || step.structural_endpoint_velocity_m_s().len() != ns
        || history.old_structural_force_n.len() != ns
        || history.endpoint_structural_force_n.len() != ns
        || history.endpoint_external_force_n.len() != ns
    {
        return Err(Error::InvalidInput(
            "objective midpoint checkpoint structural size",
        ));
    }
    for i in 0..ns {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        for k in 0..3 {
            if (step.structural_displacement_m()[i][k] - solid.displacement_m()[i][k]).abs()
                > template.objective.history_displacement_tolerance_m
                || (step.structural_endpoint_velocity_m_s()[i][k] - solid.velocity_m_s()[i][k])
                    .abs()
                    > template.objective.history_velocity_tolerance_m_s
            {
                return Err(Error::InvalidInput(
                    "objective midpoint checkpoint structural history",
                ));
            }
            let load = history.endpoint_structural_force_n[i][k];
            let external = history.endpoint_external_force_n[i][k];
            if !history.old_structural_force_n[i][k].is_finite()
                || !load.is_finite()
                || !external.is_finite()
                || (load + external).to_bits() != solid.force_n()[i][k].to_bits()
            {
                return Err(Error::InvalidInput(
                    "objective midpoint checkpoint structural load",
                ));
            }
        }
    }
    let state = template
        .interface
        .state(solid.displacement_m(), &cancelled)?;
    let reference = template.interface.base().overlap().transfer.fluid_mesh();
    let endpoint = physical.fsi.endpoint_mesh();
    if endpoint.vertices_m().len() != reference.vertices_m().len()
        || endpoint.cells() != reference.cells()
    {
        return Err(Error::InvalidInput(
            "objective midpoint checkpoint topology",
        ));
    }
    if step.wall_endpoint_velocity_m_s().len() != template.interface.fluid_vertices().len() {
        return Err(Error::InvalidInput(
            "objective midpoint checkpoint wall size",
        ));
    }
    for (i, (&vertex, displacement)) in template
        .interface
        .fluid_vertices()
        .iter()
        .zip(state.displacement_m())
        .enumerate()
    {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let actual = endpoint.vertices_m()[vertex];
        let original = reference.vertices_m()[vertex];
        let gap = std::array::from_fn::<_, 3, _>(|k| actual[k] - original[k] - displacement[k]);
        if !gap.iter().all(|v| v.is_finite())
            || gap[0].hypot(gap[1]).hypot(gap[2])
                > template.objective.old_fluid_geometry_tolerance_m
        {
            return Err(Error::InvalidInput(
                "objective midpoint checkpoint fluid geometry",
            ));
        }
        for k in 0..3 {
            if (step.wall_endpoint_velocity_m_s()[i][k]
                - physical.fsi.endpoint_mesh_velocity_m_s()[vertex][k])
                .abs()
                > template
                    .options
                    .fsi
                    .absolute_interface_velocity_tolerance_m_s
            {
                return Err(Error::InvalidInput(
                    "objective midpoint checkpoint wall velocity",
                ));
            }
        }
    }
    let model = physical.fsi.endpoint_model(&cancelled)?;
    let fluid = physical.fsi.bind_fluid(&model)?;
    for (i, face) in template.interface.base().fluid_faces().enumerate() {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let nodes = model.boundary_face_velocity_nodes(face)?;
        let vertex_velocity = [
            physical.fsi.endpoint_mesh_velocity_m_s()[nodes[0]],
            physical.fsi.endpoint_mesh_velocity_m_s()[nodes[1]],
            physical.fsi.endpoint_mesh_velocity_m_s()[nodes[2]],
        ];
        for local in 0..6 {
            let expected = if local < 3 {
                vertex_velocity[local]
            } else {
                let (a, b) = [(0, 1), (0, 2), (1, 2)][local - 3];
                std::array::from_fn(|k| 0.5 * vertex_velocity[a][k] + 0.5 * vertex_velocity[b][k])
            };
            for (actual, expected) in fluid.velocity_m_s()[nodes[local]].iter().zip(expected) {
                if (actual - expected).abs()
                    > template
                        .options
                        .fsi
                        .absolute_interface_velocity_tolerance_m_s
                {
                    return Err(Error::InvalidInput(
                        "objective midpoint checkpoint fluid velocity",
                    ));
                }
            }
        }
    }
    let endpoint_residual = fluid.momentum_residual_n().ok_or(Error::InvalidInput(
        "objective midpoint checkpoint fluid residual",
    ))?;
    let stage_residual = physical.fsi.stage_momentum_residual_n();
    if history.old_fluid_residual_n.len() != endpoint_residual.len()
        || stage_residual.len() != endpoint_residual.len()
    {
        return Err(Error::InvalidInput(
            "objective midpoint checkpoint fluid residual size",
        ));
    }
    for i in 0..endpoint_residual.len() {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        for k in 0..3 {
            let old = history.old_fluid_residual_n[i][k];
            if !old.is_finite()
                || (2. * stage_residual[i][k] - old).to_bits() != endpoint_residual[i][k].to_bits()
            {
                return Err(Error::InvalidInput(
                    "objective midpoint checkpoint fluid residual",
                ));
            }
        }
    }
    let condensed =
        template
            .interface
            .base()
            .condense_p2_reactions(&model, stage_residual, &cancelled)?;
    let transferred =
        step.distribute_forces(&condensed.vertex_forces_n, history.force_limits, &cancelled)?;
    tetra_p2_fsi::check_midpoint_solver_moment(
        template.interface,
        &model,
        step.structural_displacement_m(),
        &condensed.vertex_forces_n,
        &transferred.structural.values,
        history.force_limits,
        &cancelled,
    )?;
    for i in 0..ns {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        for k in 0..3 {
            if (2. * transferred.structural.values[i][k] - history.old_structural_force_n[i][k])
                .to_bits()
                != history.endpoint_structural_force_n[i][k].to_bits()
            {
                return Err(Error::InvalidInput(
                    "objective midpoint checkpoint transferred load",
                ));
            }
        }
    }
    let endpoint_fluid_residual_n = endpoint_residual.to_vec();
    drop(fluid);
    drop(model);
    let interface = tetra_p2_fsi::ObjectiveMidpointFsiHistory {
        step,
        endpoint_structural_force_n: history.endpoint_structural_force_n,
        endpoint_fluid_residual_n,
        endpoint_time_s: physical.fsi.solid().time_s(),
        old_structural_force_n: history.old_structural_force_n,
        old_fluid_residual_n: history.old_fluid_residual_n,
        endpoint_external_force_n: history.endpoint_external_force_n,
        force_limits: history.force_limits,
    };
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(super::midpoint_run::ObjectiveMidpointRun {
        fsi: physical.fsi,
        circulation: physical.circulation,
        interface,
        steps: physical.steps,
        usage: physical.usage,
        retry_reservations: physical.retry_reservations,
        mortar_usage: physical.mortar_usage.ok_or(Error::InvalidInput(
            "objective midpoint checkpoint mortar ledger",
        ))?,
        initial_circuit: physical.initial_circuit_volume_m3,
        initial_fluid: physical.initial_fluid_volume_m3,
        budget: physical.budget,
        ports: physical.ports,
        source_profile: physical.source_profile,
    })
}

const HYPERELASTIC_MIDPOINT_MAGIC: &[u8; 8] = b"HEMOMF01";

/// Trusted templates and limits for a finite-strain midpoint run restore.
pub struct HyperelasticObjectiveMidpointRestoreTemplate<'i, 'body, 'mesh> {
    pub interface: &'i crate::surface_overlap::ObjectiveMortar<'i>,
    pub fluid_reference_model: &'i Model<'i>,
    pub body: &'body hemo_mechanics::hyperelastic::dynamics::DynamicBody<'mesh>,
    pub circulation: &'i Circulation,
    pub options: &'i Options,
    pub objective: super::ObjectiveMidpointCirculationOptions,
    pub policy: RestorePolicy,
}

impl super::hyperelastic_objective_midpoint_run::HyperelasticObjectiveMidpointRun<'_, '_, '_> {
    /// Encode an accepted run. Storage authentication, rollback protection and
    /// binding to a solver build are the caller's responsibility.
    pub fn to_hyperelastic_midpoint_checkpoint_bytes(
        &self,
        interface: &crate::surface_overlap::ObjectiveMortar<'_>,
        limits: CheckpointLimits,
        cancelled: impl Fn() -> bool,
    ) -> Result<Vec<u8>> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        limits.validate()?;
        if !self.interface.inner.step.belongs_to(interface) {
            return Err(Error::InvalidInput(
                "objective midpoint checkpoint operator",
            ));
        }
        let options = json_bytes(
            &interface.checkpoint_options(),
            limits.maximum_json_bytes,
            &cancelled,
        )?;
        let history = MidpointHistory {
            step: self.interface.inner.step.checkpoint_history().clone(),
            old_structural_force_n: self.interface.inner.old_structural_force_n.clone(),
            endpoint_structural_force_n: self.interface.inner.endpoint_structural_force_n.clone(),
            old_fluid_residual_n: self.interface.inner.old_fluid_residual_n.clone(),
            endpoint_external_force_n: self.interface.inner.endpoint_external_force_n.clone(),
            force_limits: self.interface.inner.force_limits,
        };
        let history = json_bytes(&history, limits.maximum_json_bytes, &cancelled)?;
        let _: MidpointHistory = serde_json::from_slice(&history)
            .map_err(|_| Error::InvalidInput("objective midpoint checkpoint history"))?;
        let meta = Metadata {
            step: self.fsi.checkpoint_metadata(),
            steps: self.steps.clone(),
            usage: self.usage,
            retry_reservations: self.retry_reservations,
            initial_circuit_volume_m3: self.initial_circuit,
            initial_fluid_volume_m3: self.initial_fluid,
            budget: self.budget,
            mortar_usage: Some(self.mortar_usage),
            ports: self.ports.clone(),
            source_profile: self.source_profile,
        };
        let inner = encode_hyperelastic_run(
            &self.fsi,
            &self.circulation,
            &RunDefinition::Mortar(interface.base().definition()),
            meta,
            limits,
            HYPERELASTIC_MORTAR_MAGIC,
            &cancelled,
        )?;
        let total = OBJECTIVE_HEADER
            .checked_add(DIGEST)
            .and_then(|v| v.checked_add(history.len()))
            .and_then(|v| v.checked_add(inner.len()))
            .filter(|v| *v <= limits.maximum_bytes)
            .ok_or(Error::ResourceLimit("objective midpoint checkpoint size"))?;
        let mut out = Vec::with_capacity(total);
        out.extend_from_slice(HYPERELASTIC_MIDPOINT_MAGIC);
        out.extend_from_slice(&1u32.to_le_bytes());
        out.extend_from_slice(&0u32.to_le_bytes());
        out.extend_from_slice(&Sha256::digest(&options));
        put_usize(&mut out, history.len())?;
        put_usize(&mut out, inner.len())?;
        out.extend_from_slice(&history);
        if cancelled() {
            return Err(Error::Cancelled);
        }
        out.extend_from_slice(&inner);
        out.extend_from_slice(&Sha256::digest(&out));
        if out.len() != total {
            return Err(Error::Numerical("objective midpoint checkpoint length"));
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(out)
    }
}

/// Restore a midpoint run against trusted templates and caller-selected work
/// and geometry bounds. The checksum detects corruption, not malicious edits.
pub fn restore_hyperelastic_objective_midpoint_checkpoint<'i, 'body, 'mesh>(
    bytes: &[u8],
    template: HyperelasticObjectiveMidpointRestoreTemplate<'i, 'body, 'mesh>,
    cancelled: impl Fn() -> bool,
) -> Result<
    super::hyperelastic_objective_midpoint_run::HyperelasticObjectiveMidpointRun<'i, 'body, 'mesh>,
> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    let limits = template.policy.limits;
    limits.validate()?;
    if template.options.fsi.time_scheme != hemo_solver_3d::tetra_p2::TimeScheme::Midpoint {
        return Err(Error::Unsupported(
            "objective midpoint FSI requires midpoint",
        ));
    }
    if bytes.len() > limits.maximum_bytes {
        return Err(Error::ResourceLimit("objective midpoint checkpoint size"));
    }
    if bytes.len() < OBJECTIVE_HEADER + DIGEST {
        return Err(Error::InvalidInput(
            "objective midpoint checkpoint truncated",
        ));
    }
    let (payload, digest) = bytes.split_at(bytes.len() - DIGEST);
    if Sha256::digest(payload).as_slice() != digest {
        return Err(Error::InvalidInput(
            "objective midpoint checkpoint checksum",
        ));
    }
    let mut r = Reader {
        bytes: payload,
        position: 0,
    };
    if r.take(8)? != HYPERELASTIC_MIDPOINT_MAGIC {
        return Err(Error::InvalidInput("objective midpoint checkpoint header"));
    }
    if r.u32()? != 1 {
        return Err(Error::Unsupported("objective midpoint checkpoint version"));
    }
    if r.u32()? != 0 {
        return Err(Error::InvalidInput("objective midpoint checkpoint flags"));
    }
    let fingerprint = r.take(32)?;
    let options = json_bytes(
        &template.interface.checkpoint_options(),
        limits.maximum_json_bytes,
        &cancelled,
    )?;
    if fingerprint != Sha256::digest(&options).as_slice() {
        return Err(Error::InvalidInput(
            "objective midpoint checkpoint operator",
        ));
    }
    let history_len = r.usize()?;
    let inner_len = r.usize()?;
    if history_len > limits.maximum_json_bytes
        || OBJECTIVE_HEADER
            .checked_add(DIGEST)
            .and_then(|v| v.checked_add(history_len))
            .and_then(|v| v.checked_add(inner_len))
            != Some(bytes.len())
    {
        return Err(Error::InvalidInput("objective midpoint checkpoint lengths"));
    }
    let history: MidpointHistory = serde_json::from_slice(r.take(history_len)?)
        .map_err(|_| Error::InvalidInput("objective midpoint checkpoint history"))?;
    let inner = r.take(inner_len)?;
    if r.position != payload.len() {
        return Err(Error::InvalidInput(
            "objective midpoint checkpoint trailing bytes",
        ));
    }
    if history.step.options != template.objective.step
        || history.force_limits != template.objective.force
    {
        return Err(Error::InvalidInput("objective midpoint checkpoint options"));
    }
    let work = template
        .objective
        .step
        .maximum_total_work
        .checked_add(template.objective.force.maximum_total_work)
        .and_then(|v| {
            template
                .interface
                .base()
                .options()
                .maximum_work
                .checked_mul(2)
                .and_then(|base| v.checked_add(base))
        })
        .and_then(|v| u64::try_from(v).ok())
        .ok_or(Error::ResourceLimit("objective midpoint checkpoint work"))?;
    if work > template.objective.fsi.maximum_total_mortar_work
        || work > template.objective.maximum_total_mortar_work
        || work > template.policy.maximum_mortar_work
    {
        return Err(Error::ResourceLimit("objective midpoint checkpoint work"));
    }
    let physical = restore_hyperelastic_mortar_checkpoint(
        inner,
        HyperelasticMortarRestoreTemplate {
            interface: template.interface.base(),
            mortar: template.objective.fsi,
            fluid_reference_model: template.fluid_reference_model,
            body: template.body,
            circulation: template.circulation,
            options: template.options,
            policy: template.policy,
        },
        &cancelled,
    )?;
    let last = physical.steps.last().ok_or(Error::InvalidInput(
        "objective midpoint checkpoint empty history",
    ))?;
    if history.step.dt_s.to_bits() != last.dt_s.to_bits() {
        return Err(Error::InvalidInput(
            "objective midpoint checkpoint step time",
        ));
    }
    let step = template.interface.restore_midpoint_step_history(
        history.step,
        template.objective.step.maximum_total_work,
        &cancelled,
    )?;
    for value in [
        template.objective.history_displacement_tolerance_m,
        template.objective.history_velocity_tolerance_m_s,
        template.objective.old_fluid_geometry_tolerance_m,
        template
            .options
            .fsi
            .absolute_interface_velocity_tolerance_m_s,
    ] {
        if !value.is_finite() || value < 0. {
            return Err(Error::InvalidInput(
                "objective midpoint checkpoint tolerance",
            ));
        }
    }
    let solid = physical.fsi.solid();
    let ns = solid.displacement_m().len();
    if step.structural_displacement_m().len() != ns
        || step.structural_endpoint_velocity_m_s().len() != ns
        || history.old_structural_force_n.len() != ns
        || history.endpoint_structural_force_n.len() != ns
        || history.endpoint_external_force_n.len() != ns
    {
        return Err(Error::InvalidInput(
            "objective midpoint checkpoint structural size",
        ));
    }
    for i in 0..ns {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        for k in 0..3 {
            if (step.structural_displacement_m()[i][k] - solid.displacement_m()[i][k]).abs()
                > template.objective.history_displacement_tolerance_m
                || (step.structural_endpoint_velocity_m_s()[i][k] - solid.velocity_m_s()[i][k])
                    .abs()
                    > template.objective.history_velocity_tolerance_m_s
            {
                return Err(Error::InvalidInput(
                    "objective midpoint checkpoint structural history",
                ));
            }
            let load = history.endpoint_structural_force_n[i][k];
            let external = history.endpoint_external_force_n[i][k];
            if !history.old_structural_force_n[i][k].is_finite()
                || !load.is_finite()
                || !external.is_finite()
                || (load + external).to_bits() != solid.force_n()[i][k].to_bits()
            {
                return Err(Error::InvalidInput(
                    "objective midpoint checkpoint structural load",
                ));
            }
        }
    }
    let state = template
        .interface
        .state(solid.displacement_m(), &cancelled)?;
    let reference = template.interface.base().overlap().transfer.fluid_mesh();
    let endpoint = physical.fsi.endpoint_mesh();
    if endpoint.vertices_m().len() != reference.vertices_m().len()
        || endpoint.cells() != reference.cells()
    {
        return Err(Error::InvalidInput(
            "objective midpoint checkpoint topology",
        ));
    }
    if step.wall_endpoint_velocity_m_s().len() != template.interface.fluid_vertices().len() {
        return Err(Error::InvalidInput(
            "objective midpoint checkpoint wall size",
        ));
    }
    for (i, (&vertex, displacement)) in template
        .interface
        .fluid_vertices()
        .iter()
        .zip(state.displacement_m())
        .enumerate()
    {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let actual = endpoint.vertices_m()[vertex];
        let original = reference.vertices_m()[vertex];
        let gap = std::array::from_fn::<_, 3, _>(|k| actual[k] - original[k] - displacement[k]);
        if !gap.iter().all(|v| v.is_finite())
            || gap[0].hypot(gap[1]).hypot(gap[2])
                > template.objective.old_fluid_geometry_tolerance_m
        {
            return Err(Error::InvalidInput(
                "objective midpoint checkpoint fluid geometry",
            ));
        }
        for k in 0..3 {
            if (step.wall_endpoint_velocity_m_s()[i][k]
                - physical.fsi.endpoint_mesh_velocity_m_s()[vertex][k])
                .abs()
                > template
                    .options
                    .fsi
                    .absolute_interface_velocity_tolerance_m_s
            {
                return Err(Error::InvalidInput(
                    "objective midpoint checkpoint wall velocity",
                ));
            }
        }
    }
    let model = physical.fsi.endpoint_model(&cancelled)?;
    let fluid = physical.fsi.bind_fluid(&model)?;
    for (i, face) in template.interface.base().fluid_faces().enumerate() {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let nodes = model.boundary_face_velocity_nodes(face)?;
        let vertex_velocity = [
            physical.fsi.endpoint_mesh_velocity_m_s()[nodes[0]],
            physical.fsi.endpoint_mesh_velocity_m_s()[nodes[1]],
            physical.fsi.endpoint_mesh_velocity_m_s()[nodes[2]],
        ];
        for local in 0..6 {
            let expected = if local < 3 {
                vertex_velocity[local]
            } else {
                let (a, b) = [(0, 1), (0, 2), (1, 2)][local - 3];
                std::array::from_fn(|k| 0.5 * vertex_velocity[a][k] + 0.5 * vertex_velocity[b][k])
            };
            for (actual, expected) in fluid.velocity_m_s()[nodes[local]].iter().zip(expected) {
                if (actual - expected).abs()
                    > template
                        .options
                        .fsi
                        .absolute_interface_velocity_tolerance_m_s
                {
                    return Err(Error::InvalidInput(
                        "objective midpoint checkpoint fluid velocity",
                    ));
                }
            }
        }
    }
    let endpoint_residual = fluid.momentum_residual_n().ok_or(Error::InvalidInput(
        "objective midpoint checkpoint fluid residual",
    ))?;
    let stage_residual = physical.fsi.stage_momentum_residual_n();
    if history.old_fluid_residual_n.len() != endpoint_residual.len()
        || stage_residual.len() != endpoint_residual.len()
    {
        return Err(Error::InvalidInput(
            "objective midpoint checkpoint fluid residual size",
        ));
    }
    for i in 0..endpoint_residual.len() {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        for k in 0..3 {
            let old = history.old_fluid_residual_n[i][k];
            if !old.is_finite()
                || (2. * stage_residual[i][k] - old).to_bits() != endpoint_residual[i][k].to_bits()
            {
                return Err(Error::InvalidInput(
                    "objective midpoint checkpoint fluid residual",
                ));
            }
        }
    }
    let condensed =
        template
            .interface
            .base()
            .condense_p2_reactions(&model, stage_residual, &cancelled)?;
    let transferred =
        step.distribute_forces(&condensed.vertex_forces_n, history.force_limits, &cancelled)?;
    tetra_p2_fsi::check_midpoint_solver_moment(
        template.interface,
        &model,
        step.structural_displacement_m(),
        &condensed.vertex_forces_n,
        &transferred.structural.values,
        history.force_limits,
        &cancelled,
    )?;
    for i in 0..ns {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        for k in 0..3 {
            if (2. * transferred.structural.values[i][k] - history.old_structural_force_n[i][k])
                .to_bits()
                != history.endpoint_structural_force_n[i][k].to_bits()
            {
                return Err(Error::InvalidInput(
                    "objective midpoint checkpoint transferred load",
                ));
            }
        }
    }
    let endpoint_fluid_residual_n = endpoint_residual.to_vec();
    drop(fluid);
    drop(model);
    let interface = tetra_p2_fsi::ObjectiveMidpointFsiHistory {
        step,
        endpoint_structural_force_n: history.endpoint_structural_force_n,
        endpoint_fluid_residual_n,
        endpoint_time_s: physical.fsi.solid().time_s(),
        old_structural_force_n: history.old_structural_force_n,
        old_fluid_residual_n: history.old_fluid_residual_n,
        endpoint_external_force_n: history.endpoint_external_force_n,
        force_limits: history.force_limits,
    };
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(
        super::hyperelastic_objective_midpoint_run::HyperelasticObjectiveMidpointRun {
            fsi: physical.fsi,
            circulation: physical.circulation,
            interface: tetra_p2_fsi::HyperelasticObjectiveMidpointHistory { inner: interface },
            steps: physical.steps,
            usage: physical.usage,
            retry_reservations: physical.retry_reservations,
            mortar_usage: physical.mortar_usage,
            initial_circuit: physical.initial_circuit,
            initial_fluid: physical.initial_fluid,
            budget: physical.budget,
            ports: physical.ports,
            source_profile: physical.source_profile,
        },
    )
}
