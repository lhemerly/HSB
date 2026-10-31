//! Template-bound checkpoint for compact 3D/0D/1D research state.
//! SHA-256 detects corruption, not tampering, rollback, or provenance.
use super::{MultiscaleState, same_time};
use hemo_core::{Error, Result};
use hemo_solver_0d::circuit::PressureLaw;
use hemo_solver_1d::{
    dynamics::BoundaryDynamics, network::checkpoint::MAX_CLOSED_NETWORK_STATE_BYTES,
};
use hemo_solver_3d::{
    Q,
    voxel::sparse::{MAX_FLUID_CELLS, SparseState, pressure::PressureState},
};
use sha2::{Digest, Sha256};

const MAGIC: &[u8; 8] = b"HEMOSM01";
const HEADER: usize = 96;
const DIGEST: usize = 32;
pub const MAX_CHECKPOINT_BYTES: usize =
    HEADER + MAX_FLUID_CELLS * Q * 4 + 128 * 8 + MAX_CLOSED_NETWORK_STATE_BYTES + DIGEST;

fn number(value: usize) -> Result<[u8; 8]> {
    Ok(u64::try_from(value)
        .map_err(|_| Error::ResourceLimit("sparse checkpoint integer"))?
        .to_le_bytes())
}
fn cancelled(f: &impl Fn() -> bool) -> Result<()> {
    if f() { Err(Error::Cancelled) } else { Ok(()) }
}
fn topology(state: &MultiscaleState, cancel: &impl Fn() -> bool) -> Result<[u8; 32]> {
    cancelled(cancel)?;
    let mut hash = Sha256::new();
    hash.update(b"HEMOSML1");
    let flow = &state.fluid.flow;
    let sparse = flow.sparse();
    let base = sparse.domain();
    let cfg = base.config();
    for n in cfg.dimensions {
        hash.update(number(n)?);
    }
    for x in [
        cfg.spacing_m,
        cfg.timestep_s,
        cfg.density_kg_m3,
        cfg.dynamic_viscosity_pa_s,
        cfg.acceleration_x_m_s2,
    ] {
        hash.update(x.to_le_bytes());
    }
    hash.update([u8::from(cfg.wall_y)]);
    hash.update([match sparse.collision_mode() {
        hemo_solver_3d::voxel::CollisionMode::Legacy => 0,
        hemo_solver_3d::voxel::CollisionMode::RestMassCorrection => 1,
    }]);
    hash.update(number(base.dense_indices().len())?);
    for (i, &x) in base.dense_indices().iter().enumerate() {
        if i % 4096 == 0 {
            cancelled(cancel)?;
        }
        hash.update(x.to_le_bytes());
    }
    hash.update(number(base.pull_sources().len())?);
    for (i, &x) in base.pull_sources().iter().enumerate() {
        if i % 4096 == 0 {
            cancelled(cancel)?;
        }
        hash.update(x.to_le_bytes());
    }
    hash.update(number(flow.domain().port_ids().len())?);
    for &p in flow.domain().port_ids() {
        hash.update(p.to_le_bytes());
    }
    let nodes = flow.domain().nodes();
    hash.update(number(nodes.len())?);
    for (i, node) in nodes.enumerate() {
        if i % 4096 == 0 {
            cancelled(cancel)?;
        }
        hash.update(number(node.compact_index)?);
        hash.update(number(node.interior_compact_index)?);
        hash.update(node.port_id.to_le_bytes());
        hash.update(node.cap_fraction.to_le_bytes());
    }
    hash.update(number(state.bindings.len())?);
    for b in &state.bindings {
        hash.update(b.port_id.to_le_bytes());
        hash.update(number(b.compartment)?);
    }
    let circ = &state.circulation;
    let model = &circ.circuit.model;
    hash.update(number(model.compartments().len())?);
    for c in model.compartments() {
        hash.update(c.unstressed_volume.value.to_le_bytes());
        match c.pressure_law {
            PressureLaw::Vascular {
                compliance,
                reference_pressure,
            } => {
                hash.update([0]);
                hash.update(compliance.si().to_le_bytes());
                hash.update(reference_pressure.value.to_le_bytes());
            }
            PressureLaw::Chamber { elastance: e } => {
                hash.update([1]);
                for x in [
                    e.minimum_pa_per_m3,
                    e.maximum_pa_per_m3,
                    e.period.value,
                    e.active_fraction,
                    e.phase,
                ] {
                    hash.update(x.to_le_bytes());
                }
            }
            PressureLaw::AsymmetricChamber { elastance: e } => {
                hash.update([2]);
                for x in [
                    e.minimum_pa_per_m3,
                    e.maximum_pa_per_m3,
                    e.period.value,
                    e.start_seconds,
                    e.contraction_seconds,
                    e.relaxation_seconds,
                ] {
                    hash.update(x.to_le_bytes());
                }
            }
        }
    }
    hash.update(number(model.connections().len())?);
    for c in model.connections() {
        hash.update(number(c.from)?);
        hash.update(number(c.to)?);
        hash.update(c.forward_resistance.si().to_le_bytes());
        hash.update(c.reverse_resistance.si().to_le_bytes());
    }
    hash.update(number(circ.circuit.bindings.len())?);
    for b in &circ.circuit.bindings {
        hash.update(number(b.connection.network_node)?);
        hash.update(number(b.connection.compartment)?);
        hash.update(b.connection.vessel_to_compartment.si().to_le_bytes());
        hash.update(b.connection.compartment_to_vessel.si().to_le_bytes());
        hash.update(number(b.segment)?);
        hash.update([u8::from(b.start)]);
    }
    hash.update(circ.circuit.step_limit.to_le_bytes());
    hash.update(circ.options.maximum_step.value.to_le_bytes());
    hash.update(number(circ.options.maximum_steps)?);
    hash.update(number(circ.options.maximum_attempts)?);
    let network = circ.network.closed_checkpoint_layout()?;
    hash.update(number(network.len())?);
    hash.update(network);
    cancelled(cancel)?;
    Ok(hash.finalize().into())
}
fn ledger(reference: f64, accumulated: f64) -> Result<()> {
    if !reference.is_finite()
        || reference <= 0.
        || !accumulated.is_finite()
        || accumulated < 0.
        || !(accumulated / reference).is_finite()
    {
        return Err(Error::InvalidInput("sparse checkpoint collision ledger"));
    }
    Ok(())
}
fn valid_time(steps: usize, dt: f64) -> Result<()> {
    let next = steps
        .checked_add(1)
        .ok_or(Error::ResourceLimit("sparse checkpoint time"))?;
    let current = steps as f64 * dt;
    let future = next as f64 * dt;
    if !current.is_finite() || !future.is_finite() || future <= current {
        return Err(Error::InvalidInput("sparse checkpoint time"));
    }
    Ok(())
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
            .ok_or(Error::InvalidInput("sparse checkpoint length"))?;
        let x = self
            .bytes
            .get(self.position..end)
            .ok_or(Error::InvalidInput("sparse checkpoint truncated"))?;
        self.position = end;
        Ok(x)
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
        .map_err(|_| Error::ResourceLimit("sparse checkpoint integer"))
    }
    fn f64(&mut self) -> Result<f64> {
        Ok(f64::from_le_bytes(
            self.take(8)?.try_into().expect("eight bytes"),
        ))
    }
}

impl MultiscaleState {
    /// Serialize a committed state without I/O. The checksum is not a MAC.
    pub fn to_checkpoint_bytes(&self, cancel: impl Fn() -> bool) -> Result<Vec<u8>> {
        cancelled(&cancel)?;
        if !self.fluid.committed || !self.fluid.flow.is_committed() {
            return Err(Error::InvalidInput("sparse checkpoint staged state"));
        }
        let flow = &self.fluid.flow;
        let dt = flow.sparse().domain().config().timestep_s;
        valid_time(flow.sparse().steps(), dt)?;
        if !same_time(flow.sparse().time_s(), self.circulation.time_seconds()) {
            return Err(Error::InvalidInput("sparse checkpoint clocks"));
        }
        ledger(
            self.fluid.reference_interior_mass_kg,
            self.fluid.absolute_collision_mass_kg,
        )?;
        for (r, b) in self.fluid.reservoirs.iter().zip(&self.bindings) {
            if r.port_id != b.port_id
                || r.volume.value.to_bits()
                    != self.circulation.circuit.volumes[b.compartment].to_bits()
            {
                return Err(Error::InvalidInput("sparse checkpoint reservoir state"));
            }
        }
        let fingerprint = topology(self, &cancel)?;
        let network = self.circulation.network.closed_checkpoint_state()?;
        let volumes = &self.circulation.circuit.volumes;
        let populations = flow.sparse().shifted_populations();
        if volumes.len() > 128
            || populations.len() != flow.sparse().domain().fluid_cells() * Q
            || network.len() > MAX_CLOSED_NETWORK_STATE_BYTES
        {
            return Err(Error::ResourceLimit("sparse checkpoint counts"));
        }
        let size = HEADER
            .checked_add(
                populations
                    .len()
                    .checked_mul(4)
                    .ok_or(Error::ResourceLimit("sparse checkpoint size"))?,
            )
            .and_then(|v| v.checked_add(volumes.len() * 8))
            .and_then(|v| v.checked_add(network.len()))
            .and_then(|v| v.checked_add(DIGEST))
            .filter(|&v| v <= MAX_CHECKPOINT_BYTES)
            .ok_or(Error::ResourceLimit("sparse checkpoint size"))?;
        let mut out = Vec::with_capacity(size);
        out.extend_from_slice(MAGIC);
        out.extend_from_slice(&1u32.to_le_bytes());
        out.extend_from_slice(&0u32.to_le_bytes());
        out.extend_from_slice(&fingerprint);
        for x in [
            populations.len(),
            flow.sparse().steps(),
            volumes.len(),
            network.len(),
        ] {
            out.extend_from_slice(&number(x)?);
        }
        out.extend_from_slice(&self.fluid.reference_interior_mass_kg.to_le_bytes());
        out.extend_from_slice(&self.fluid.absolute_collision_mass_kg.to_le_bytes());
        if out.len() != HEADER {
            return Err(Error::Numerical("sparse checkpoint header"));
        }
        for (i, x) in populations.iter().enumerate() {
            if i % 4096 == 0 {
                cancelled(&cancel)?;
            }
            out.extend_from_slice(&x.to_le_bytes());
        }
        for &x in volumes {
            out.extend_from_slice(&x.to_le_bytes());
        }
        out.extend_from_slice(&network);
        cancelled(&cancel)?;
        let digest = Sha256::digest(&out);
        out.extend_from_slice(&digest);
        if out.len() != size {
            return Err(Error::Numerical("sparse checkpoint size"));
        }
        cancelled(&cancel)?;
        Ok(out)
    }

    /// Restore into an exact committed template. Caller owns authentication,
    /// anti-rollback, storage and reapplication of trial policy limits.
    pub fn from_checkpoint_bytes(
        bytes: &[u8],
        template: &Self,
        pressure_tolerance_pa: f64,
        cancel: impl Fn() -> bool,
    ) -> Result<Self> {
        cancelled(&cancel)?;
        if !template.fluid.committed || !template.fluid.flow.is_committed() {
            return Err(Error::InvalidInput("sparse checkpoint staged template"));
        }
        if bytes.len() > MAX_CHECKPOINT_BYTES {
            return Err(Error::ResourceLimit("sparse checkpoint size"));
        }
        if bytes.len() < HEADER + DIGEST {
            return Err(Error::InvalidInput("sparse checkpoint truncated"));
        }
        let (payload, saved) = bytes.split_at(bytes.len() - DIGEST);
        if Sha256::digest(payload).as_slice() != saved {
            return Err(Error::InvalidInput("sparse checkpoint checksum"));
        }
        cancelled(&cancel)?;
        let mut reader = Reader {
            bytes: payload,
            position: 0,
        };
        if reader.take(8)? != MAGIC {
            return Err(Error::InvalidInput("sparse checkpoint magic"));
        }
        if reader.u32()? != 1 {
            return Err(Error::Unsupported("sparse checkpoint version"));
        }
        if reader.u32()? != 0 {
            return Err(Error::InvalidInput("sparse checkpoint flags"));
        }
        if reader.take(32)? != topology(template, &cancel)? {
            return Err(Error::InvalidInput("sparse checkpoint template mismatch"));
        }
        let count = reader.usize()?;
        let steps = reader.usize()?;
        let volume_count = reader.usize()?;
        let network_len = reader.usize()?;
        let reference = reader.f64()?;
        let accumulated = reader.f64()?;
        ledger(reference, accumulated)?;
        let domain = template.fluid.flow.domain();
        let expected = domain
            .base()
            .fluid_cells()
            .checked_mul(Q)
            .ok_or(Error::ResourceLimit("sparse checkpoint populations"))?;
        if count != expected
            || count > MAX_FLUID_CELLS * Q
            || volume_count != template.circulation.circuit.model.compartments().len()
            || volume_count > 128
            || network_len > MAX_CLOSED_NETWORK_STATE_BYTES
        {
            return Err(Error::InvalidInput("sparse checkpoint counts"));
        }
        let length = HEADER
            .checked_add(
                count
                    .checked_mul(4)
                    .ok_or(Error::InvalidInput("sparse checkpoint length"))?,
            )
            .and_then(|n| n.checked_add(volume_count * 8))
            .and_then(|n| n.checked_add(network_len))
            .ok_or(Error::InvalidInput("sparse checkpoint length"))?;
        if length != payload.len() {
            return Err(Error::InvalidInput("sparse checkpoint length"));
        }
        valid_time(steps, domain.base().config().timestep_s)?;
        let mut populations = Vec::with_capacity(count);
        for i in 0..count {
            if i % 4096 == 0 {
                cancelled(&cancel)?;
            }
            populations.push(f32::from_le_bytes(
                reader.take(4)?.try_into().expect("four bytes"),
            ));
        }
        let mut volumes = Vec::with_capacity(volume_count);
        for _ in 0..volume_count {
            volumes.push(reader.f64()?);
        }
        let network = template
            .circulation
            .network
            .closed_checkpoint_restore(reader.take(network_len)?)?;
        if reader.position != payload.len() {
            return Err(Error::InvalidInput("sparse checkpoint trailing bytes"));
        }
        let sparse = SparseState::from_shifted(domain.base().clone(), populations, steps)?
            .with_collision_mode(template.fluid.flow.sparse().collision_mode());
        let flow = PressureState::new(domain.clone(), sparse)?;
        if !same_time(flow.sparse().time_s(), network.time_seconds()) {
            return Err(Error::InvalidInput("sparse checkpoint clocks"));
        }
        let mut circulation = template.circulation.clone();
        circulation.circuit.set_state(&volumes)?;
        circulation.network = network;
        let mut restored = Self::new(
            flow,
            circulation,
            template.bindings.clone(),
            pressure_tolerance_pa,
            &cancel,
        )?;
        restored.fluid.reference_interior_mass_kg = reference;
        restored.fluid.absolute_collision_mass_kg = accumulated;
        if topology(&restored, &cancel)? != topology(template, &cancel)? {
            return Err(Error::InvalidInput("sparse checkpoint model mismatch"));
        }
        restored.circulation.pressures()?;
        restored.circulation.boundary_states()?;
        restored.circulation.port_states()?;
        cancelled(&cancel)?;
        Ok(restored)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::sparse_pressure_reservoir::{Limits, circulation::Binding};
    use hemo_solver_3d::voxel::sparse::{
        SparseDomain, SparseState,
        pressure::{Acceptance, BoundaryNode, PressureDomain, PressureState},
    };

    #[allow(dead_code)]
    mod fixture {
        use crate as hemo_coupling;
        include!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/examples/support/pressure_channel_circulation.rs"
        ));
    }

    #[test]
    fn staged_trial_state_cannot_be_encoded_or_used_as_template() {
        let (channel, circulation) = fixture::parts(8, 91, 100., 0.0005, false, 1060., None);
        let mut config = channel.config().clone();
        config.wall_y = false;
        let base = SparseDomain::new(config, &vec![1; 8 * 8 * 8], None, || false).unwrap();
        let mut nodes = Vec::new();
        for z in 0..8 {
            for y in 0..8 {
                let start = (z * 8 + y) * 8;
                nodes.push(BoundaryNode {
                    dense_index: start as u32,
                    adjacent_interior_dense_index: (start + 1) as u32,
                    port_id: 1,
                });
                nodes.push(BoundaryNode {
                    dense_index: (start + 7) as u32,
                    adjacent_interior_dense_index: (start + 6) as u32,
                    port_id: 2,
                });
            }
        }
        let domain = PressureDomain::new(base.clone(), &nodes, &[1, 2], || false).unwrap();
        let sparse =
            SparseState::from_shifted(base, channel.shifted_populations().to_vec(), 0).unwrap();
        let flow = PressureState::new(domain, sparse).unwrap();
        let state = MultiscaleState::new(
            flow,
            circulation,
            vec![
                Binding {
                    port_id: 1,
                    compartment: 0,
                },
                Binding {
                    port_id: 2,
                    compartment: 1,
                },
            ],
            1e-5,
            || false,
        )
        .unwrap();
        let saved = state.to_checkpoint_bytes(|| false).unwrap();
        let limits = Limits {
            pressure_tolerance_pa: 1e-5,
            probe_mass_tolerance_kg: 1e-13,
            global_relative_mass_tolerance: 1e-9,
            maximum_relative_collision_source: None,
            solver: Acceptance {
                maximum_mach: 0.15,
                maximum_relative_mass_balance_residual: 1e-8,
            },
        };
        let staged = state
            .trial_cpu(1, limits, fixture::budget(), |_| false)
            .unwrap();
        assert!(matches!(
            staged.state.to_checkpoint_bytes(|| false),
            Err(Error::InvalidInput(_))
        ));
        assert!(matches!(
            MultiscaleState::from_checkpoint_bytes(&saved, &staged.state, 1e-5, || false),
            Err(Error::InvalidInput(_))
        ));
        assert!(
            matches!(staged.state.trial_cpu(1,limits,fixture::budget(),|_|false),Err(e) if matches!(e.cause,Error::InvalidInput(_)))
        );
        assert!(
            matches!(staged.state.trial_cpu_preview(1,limits,fixture::budget(),|_|false),Err(e) if matches!(e.cause,Error::InvalidInput(_)))
        );
        assert!(staged.commit().to_checkpoint_bytes(|| false).is_ok());
    }
}
