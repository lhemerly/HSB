//! Template-bound raw components for closed 0D/1D circulation restarts.
//!
//! These bytes do not authenticate state or prevent rollback. A caller must
//! protect them together with the coupled-domain state and solver provenance.
use crate::Circulation;
use hemo_core::boundary::FlowRestriction;
use hemo_core::{Error, Result};
use hemo_solver_0d::circuit::PressureLaw;
use hemo_solver_1d::{
    dynamics::BoundaryDynamics, network::checkpoint::MAX_CLOSED_NETWORK_STATE_BYTES,
};

const LAYOUT_MAGIC: &[u8; 8] = b"HEMOCL01";
const STATE_MAGIC: &[u8; 8] = b"HEMOCS01";
const STATE_HEADER: usize = 24;
/// Maximum size of either raw circulation component.
pub const MAX_CIRCULATION_CHECKPOINT_BYTES: usize = 128 * 1024 * 1024;

fn cancel(cancelled: &impl Fn() -> bool) -> Result<()> {
    if cancelled() {
        Err(Error::Cancelled)
    } else {
        Ok(())
    }
}
fn usize_out(out: &mut Vec<u8>, value: usize) -> Result<()> {
    let n =
        u64::try_from(value).map_err(|_| Error::ResourceLimit("circulation checkpoint integer"))?;
    out.extend_from_slice(&n.to_le_bytes());
    Ok(())
}
fn f64_out(out: &mut Vec<u8>, value: f64) {
    out.extend_from_slice(&value.to_le_bytes());
}
fn field(out: &mut Vec<u8>, values: &[f64]) {
    for &v in values {
        f64_out(out, v);
    }
}
fn length(base: usize, volumes: usize, network: usize) -> Result<usize> {
    volumes
        .checked_mul(8)
        .and_then(|n| n.checked_add(base))
        .and_then(|n| n.checked_add(network))
        .filter(|&n| n <= MAX_CIRCULATION_CHECKPOINT_BYTES)
        .ok_or(Error::ResourceLimit("circulation checkpoint size"))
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
            .ok_or(Error::InvalidInput("circulation checkpoint length"))?;
        let value = self
            .bytes
            .get(self.position..end)
            .ok_or(Error::InvalidInput("circulation checkpoint truncated"))?;
        self.position = end;
        Ok(value)
    }
    fn usize(&mut self) -> Result<usize> {
        usize::try_from(u64::from_le_bytes(
            self.take(8)?.try_into().expect("eight bytes"),
        ))
        .map_err(|_| Error::ResourceLimit("circulation checkpoint integer"))
    }
    fn f64(&mut self) -> Result<f64> {
        Ok(f64::from_le_bytes(
            self.take(8)?.try_into().expect("eight bytes"),
        ))
    }
}

impl Circulation {
    /// Canonical circuit laws, connectivity, declared external links, port
    /// bindings, numerical options and closed-network layout. State is excluded.
    /// The 1D layout helper itself does not accept a cancellation callback.
    pub fn checkpoint_layout(&self, cancelled: impl Fn() -> bool) -> Result<Vec<u8>> {
        cancel(&cancelled)?;
        if self.circuit.external_armed {
            return Err(Error::InvalidInput("circulation checkpoint armed state"));
        }
        let mut out = Vec::new();
        out.extend_from_slice(LAYOUT_MAGIC);
        let model = &self.circuit.model;
        usize_out(&mut out, model.compartments().len())?;
        for (i, c) in model.compartments().iter().enumerate() {
            if i % 256 == 0 {
                cancel(&cancelled)?;
            }
            f64_out(&mut out, c.unstressed_volume.value);
            match c.pressure_law {
                PressureLaw::Vascular {
                    compliance,
                    reference_pressure,
                } => {
                    out.push(0);
                    field(&mut out, &[compliance.si(), reference_pressure.value]);
                }
                PressureLaw::Chamber { elastance: e } => {
                    out.push(1);
                    field(
                        &mut out,
                        &[
                            e.minimum_pa_per_m3,
                            e.maximum_pa_per_m3,
                            e.period.value,
                            e.active_fraction,
                            e.phase,
                        ],
                    );
                }
                PressureLaw::AsymmetricChamber { elastance: e } => {
                    out.push(2);
                    field(
                        &mut out,
                        &[
                            e.minimum_pa_per_m3,
                            e.maximum_pa_per_m3,
                            e.period.value,
                            e.start_seconds,
                            e.contraction_seconds,
                            e.relaxation_seconds,
                        ],
                    );
                }
            }
        }
        usize_out(&mut out, model.connections().len())?;
        for (i, c) in model.connections().iter().enumerate() {
            if i % 256 == 0 {
                cancel(&cancelled)?;
            }
            usize_out(&mut out, c.from)?;
            usize_out(&mut out, c.to)?;
            field(
                &mut out,
                &[c.forward_resistance.si(), c.reverse_resistance.si()],
            );
        }
        usize_out(&mut out, self.circuit.bindings.len())?;
        for (i, b) in self.circuit.bindings.iter().enumerate() {
            if i % 256 == 0 {
                cancel(&cancelled)?;
            }
            usize_out(&mut out, b.connection.network_node)?;
            usize_out(&mut out, b.connection.compartment)?;
            field(
                &mut out,
                &[
                    b.connection.vessel_to_compartment.si(),
                    b.connection.compartment_to_vessel.si(),
                ],
            );
            usize_out(&mut out, b.segment)?;
            out.push(u8::from(b.start));
        }
        field(
            &mut out,
            &[self.circuit.step_limit, self.options.maximum_step.value],
        );
        usize_out(&mut out, self.options.maximum_steps)?;
        usize_out(&mut out, self.options.maximum_attempts)?;
        out.push(u8::from(self.circuit.external_pending));
        usize_out(&mut out, self.external_links.len())?;
        for &[a, b] in &self.external_links {
            usize_out(&mut out, a)?;
            usize_out(&mut out, b)?;
        }
        // The closed-network layout uses an 81-byte header, one byte per
        // node and 93 bytes per segment plus eight for an open restriction.
        // Check the size before its helper allocates the network buffer.
        let mut network_length = 81usize
            .checked_add(self.network.nodes().len())
            .ok_or(Error::ResourceLimit("circulation checkpoint size"))?;
        for (i, segment) in self.network.segments().iter().enumerate() {
            if i % 1024 == 0 {
                cancel(&cancelled)?;
            }
            let segment_length = match segment.restriction() {
                FlowRestriction::Closed => 93,
                FlowRestriction::ResistanceMultiplier(_) => 101,
            };
            network_length = network_length
                .checked_add(segment_length)
                .ok_or(Error::ResourceLimit("circulation checkpoint size"))?;
        }
        let predicted = out
            .len()
            .checked_add(8)
            .and_then(|n| n.checked_add(network_length))
            .filter(|&n| n <= MAX_CIRCULATION_CHECKPOINT_BYTES)
            .ok_or(Error::ResourceLimit("circulation checkpoint size"))?;
        let network = self.network.closed_checkpoint_layout()?;
        cancel(&cancelled)?;
        let complete = out
            .len()
            .checked_add(8)
            .and_then(|n| n.checked_add(network.len()))
            .filter(|&n| n <= MAX_CIRCULATION_CHECKPOINT_BYTES)
            .ok_or(Error::ResourceLimit("circulation checkpoint size"))?;
        usize_out(&mut out, network.len())?;
        out.extend_from_slice(&network);
        if out.len() != complete || complete != predicted {
            return Err(Error::Numerical("circulation checkpoint layout length"));
        }
        Ok(out)
    }

    /// Encode circuit volumes and the exact closed-network clock and cells.
    /// The matching layout and external integrity protection are required.
    pub fn checkpoint_state(&self, cancelled: impl Fn() -> bool) -> Result<Vec<u8>> {
        cancel(&cancelled)?;
        if self.circuit.external_armed {
            return Err(Error::InvalidInput("circulation checkpoint armed state"));
        }
        self.pressures()?;
        self.port_states()?;
        let network = self.network.closed_checkpoint_state()?;
        cancel(&cancelled)?;
        let volumes = &self.circuit.volumes;
        let len = length(STATE_HEADER, volumes.len(), network.len())?;
        let mut out = Vec::with_capacity(len);
        out.extend_from_slice(STATE_MAGIC);
        usize_out(&mut out, volumes.len())?;
        usize_out(&mut out, network.len())?;
        for (i, &value) in volumes.iter().enumerate() {
            if i % 256 == 0 {
                cancel(&cancelled)?;
            }
            f64_out(&mut out, value);
        }
        out.extend_from_slice(&network);
        cancel(&cancelled)?;
        if out.len() != len {
            return Err(Error::Numerical("circulation checkpoint state length"));
        }
        Ok(out)
    }

    /// Restore into an exact matching template, leaving it unchanged on error.
    /// Network restore itself does not accept a cancellation callback.
    pub fn checkpoint_restore(
        &self,
        layout: &[u8],
        state: &[u8],
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        cancel(&cancelled)?;
        if layout.len() > MAX_CIRCULATION_CHECKPOINT_BYTES
            || state.len() > MAX_CIRCULATION_CHECKPOINT_BYTES
        {
            return Err(Error::ResourceLimit("circulation checkpoint size"));
        }
        if self.checkpoint_layout(&cancelled)? != layout {
            return Err(Error::InvalidInput("circulation checkpoint layout"));
        }
        let mut r = Reader {
            bytes: state,
            position: 0,
        };
        if r.take(8)? != STATE_MAGIC {
            return Err(Error::InvalidInput("circulation checkpoint header"));
        }
        let count = r.usize()?;
        let network_length = r.usize()?;
        if count != self.circuit.volumes.len() || network_length > MAX_CLOSED_NETWORK_STATE_BYTES {
            return Err(Error::InvalidInput("circulation checkpoint counts"));
        }
        if state.len() != length(STATE_HEADER, count, network_length)? {
            return Err(Error::InvalidInput("circulation checkpoint length"));
        }
        let mut volumes = Vec::with_capacity(count);
        for i in 0..count {
            if i % 256 == 0 {
                cancel(&cancelled)?;
            }
            volumes.push(r.f64()?);
        }
        let network = self
            .network
            .closed_checkpoint_restore(r.take(network_length)?)?;
        if r.position != state.len() {
            return Err(Error::InvalidInput("circulation checkpoint trailing bytes"));
        }
        cancel(&cancelled)?;
        let mut restored = self.clone();
        restored.circuit.set_state(&volumes)?;
        restored.network = network;
        restored.pressures()?;
        restored.boundary_states()?;
        restored.port_states()?;
        if !restored.total_volume().value.is_finite() || restored.total_volume().value <= 0. {
            return Err(Error::InvalidInput("circulation checkpoint volume"));
        }
        cancel(&cancelled)?;
        Ok(restored)
    }
}
