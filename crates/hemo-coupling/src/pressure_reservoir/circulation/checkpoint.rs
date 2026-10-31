//! Template-bound checkpoint for the experimental 3D/0D/1D state.
//!
//! The digest detects accidental corruption, not forged state or rollback.
//! Authentication, trusted templates, policy, and persistence are caller-owned.
use super::{MultiscaleState, same_time};
use crate::pressure_reservoir::CoupledState;
use hemo_core::{Error, Result};
use hemo_solver_0d::circuit::PressureLaw;
use hemo_solver_1d::{
    dynamics::BoundaryDynamics, network::checkpoint::MAX_CLOSED_NETWORK_STATE_BYTES,
};
use sha2::{Digest, Sha256};
const MAGIC: &[u8; 8] = b"HEMOMC01";
const HEADER: usize = 88;
const DIGEST: usize = 32;
/// Bounds the envelope, including the largest supported channel and 1D state.
pub const MAX_MULTISCALE_CHECKPOINT_BYTES: usize = HEADER
    + 128 * 8
    + super::super::checkpoint::MAX_CHECKPOINT_BYTES
    + MAX_CLOSED_NETWORK_STATE_BYTES
    + DIGEST;
fn u32out(v: &mut Vec<u8>, x: u32) {
    v.extend_from_slice(&x.to_le_bytes());
}
fn u64out(v: &mut Vec<u8>, x: usize) -> Result<()> {
    v.extend_from_slice(
        &u64::try_from(x)
            .map_err(|_| Error::ResourceLimit("multiscale checkpoint integer"))?
            .to_le_bytes(),
    );
    Ok(())
}
fn f64out(v: &mut Vec<u8>, x: f64) {
    v.extend_from_slice(&x.to_le_bytes());
}
struct Reader<'a> {
    bytes: &'a [u8],
    pos: usize,
}
impl<'a> Reader<'a> {
    fn take(&mut self, n: usize) -> Result<&'a [u8]> {
        let end = self
            .pos
            .checked_add(n)
            .ok_or(Error::InvalidInput("multiscale checkpoint length"))?;
        let value = self
            .bytes
            .get(self.pos..end)
            .ok_or(Error::InvalidInput("multiscale checkpoint truncated"))?;
        self.pos = end;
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
        .map_err(|_| Error::ResourceLimit("multiscale checkpoint integer"))
    }
    fn f64(&mut self) -> Result<f64> {
        Ok(f64::from_le_bytes(
            self.take(8)?.try_into().expect("eight bytes"),
        ))
    }
}
fn layout(state: &MultiscaleState) -> Result<[u8; 32]> {
    let mut out = Vec::new();
    out.extend_from_slice(b"HEMOMCL1");
    let c = state.channel.channel.config();
    for n in c.dimensions {
        u64out(&mut out, n)?;
    }
    for x in [
        c.spacing_m,
        c.timestep_s,
        c.density_kg_m3,
        c.dynamic_viscosity_pa_s,
        c.acceleration_x_m_s2,
    ] {
        f64out(&mut out, x);
    }
    out.push(u8::from(c.wall_y));
    out.push(match state.channel.channel.collision_mode() {
        hemo_solver_3d::pressure_channel::CollisionMode::Legacy => 0,
        hemo_solver_3d::pressure_channel::CollisionMode::RestMassCorrection => 1,
    });
    for c in state.channel.reservoirs {
        f64out(&mut out, c.unstressed_volume.value);
        match c.pressure_law {
            PressureLaw::Vascular {
                compliance,
                reference_pressure,
            } => {
                out.push(0);
                f64out(&mut out, compliance.si());
                f64out(&mut out, reference_pressure.value);
            }
            _ => return Err(Error::InvalidInput("multiscale checkpoint channel law")),
        }
    }
    for i in state.compartments {
        u64out(&mut out, i)?;
    }
    let circulation = &state.circulation;
    let model = &circulation.circuit.model;
    u64out(&mut out, model.compartments().len())?;
    for c in model.compartments() {
        f64out(&mut out, c.unstressed_volume.value);
        match c.pressure_law {
            PressureLaw::Vascular {
                compliance,
                reference_pressure,
            } => {
                out.push(0);
                f64out(&mut out, compliance.si());
                f64out(&mut out, reference_pressure.value);
            }
            PressureLaw::Chamber { elastance: e } => {
                out.push(1);
                for x in [
                    e.minimum_pa_per_m3,
                    e.maximum_pa_per_m3,
                    e.period.value,
                    e.active_fraction,
                    e.phase,
                ] {
                    f64out(&mut out, x);
                }
            }
            PressureLaw::AsymmetricChamber { elastance: e } => {
                out.push(2);
                for x in [
                    e.minimum_pa_per_m3,
                    e.maximum_pa_per_m3,
                    e.period.value,
                    e.start_seconds,
                    e.contraction_seconds,
                    e.relaxation_seconds,
                ] {
                    f64out(&mut out, x);
                }
            }
        }
    }
    u64out(&mut out, model.connections().len())?;
    for c in model.connections() {
        u64out(&mut out, c.from)?;
        u64out(&mut out, c.to)?;
        f64out(&mut out, c.forward_resistance.si());
        f64out(&mut out, c.reverse_resistance.si());
    }
    u64out(&mut out, circulation.circuit.bindings.len())?;
    for b in &circulation.circuit.bindings {
        u64out(&mut out, b.connection.network_node)?;
        u64out(&mut out, b.connection.compartment)?;
        f64out(&mut out, b.connection.vessel_to_compartment.si());
        f64out(&mut out, b.connection.compartment_to_vessel.si());
        u64out(&mut out, b.segment)?;
        out.push(u8::from(b.start));
    }
    f64out(&mut out, circulation.circuit.step_limit);
    f64out(&mut out, circulation.options.maximum_step.value);
    u64out(&mut out, circulation.options.maximum_steps)?;
    u64out(&mut out, circulation.options.maximum_attempts)?;
    let network = circulation.network.closed_checkpoint_layout()?;
    u64out(&mut out, network.len())?;
    out.extend_from_slice(&network);
    Ok(Sha256::digest(&out).into())
}
impl MultiscaleState {
    /// Encode the complete committed dynamic state. This performs no I/O.
    pub fn to_checkpoint_bytes(&self) -> Result<Vec<u8>> {
        if !self.channel.committed {
            return Err(Error::InvalidInput(
                "multiscale checkpoint requires committed state",
            ));
        }
        if !same_time(self.channel.time_s(), self.circulation.time_seconds()) {
            return Err(Error::InvalidInput("multiscale checkpoint clocks"));
        }
        for i in 0..2 {
            if self.channel.volumes[i].value.to_bits()
                != self.circulation.circuit.volumes[self.compartments[i]].to_bits()
            {
                return Err(Error::InvalidInput(
                    "multiscale checkpoint reservoir volume",
                ));
            }
        }
        let fingerprint = layout(self)?;
        let channel = self.channel.to_checkpoint_bytes()?;
        let network = self.circulation.network.closed_checkpoint_state()?;
        let volumes = &self.circulation.circuit.volumes;
        let length = HEADER
            .checked_add(
                volumes
                    .len()
                    .checked_mul(8)
                    .ok_or(Error::ResourceLimit("multiscale checkpoint length"))?,
            )
            .and_then(|x| x.checked_add(channel.len()))
            .and_then(|x| x.checked_add(network.len()))
            .and_then(|x| x.checked_add(DIGEST))
            .filter(|&x| x <= MAX_MULTISCALE_CHECKPOINT_BYTES)
            .ok_or(Error::ResourceLimit("multiscale checkpoint length"))?;
        let mut out = Vec::with_capacity(length);
        out.extend_from_slice(MAGIC);
        u32out(&mut out, 1);
        u32out(&mut out, 0);
        out.extend_from_slice(&fingerprint);
        for i in self.compartments {
            u64out(&mut out, i)?;
        }
        u64out(&mut out, channel.len())?;
        u64out(&mut out, network.len())?;
        u64out(&mut out, volumes.len())?;
        if out.len() != HEADER {
            return Err(Error::Numerical("multiscale checkpoint header"));
        }
        for &x in volumes {
            f64out(&mut out, x);
        }
        out.extend_from_slice(&channel);
        out.extend_from_slice(&network);
        let digest = Sha256::digest(&out);
        out.extend_from_slice(&digest);
        if out.len() != length {
            return Err(Error::Numerical("multiscale checkpoint length"));
        }
        Ok(out)
    }
    /// Restore dynamic state into an exact matching committed model template.
    /// A checksum does not authenticate the payload or prevent replay/rollback.
    pub fn from_checkpoint_bytes(
        bytes: &[u8],
        template: &Self,
        pressure_tolerance_pa: f64,
    ) -> Result<Self> {
        if !template.channel.committed {
            return Err(Error::InvalidInput("multiscale checkpoint template staged"));
        }
        if bytes.len() > MAX_MULTISCALE_CHECKPOINT_BYTES {
            return Err(Error::ResourceLimit("multiscale checkpoint length"));
        }
        if bytes.len() < HEADER + DIGEST {
            return Err(Error::InvalidInput("multiscale checkpoint truncated"));
        }
        let (payload, saved) = bytes.split_at(bytes.len() - DIGEST);
        if Sha256::digest(payload).as_slice() != saved {
            return Err(Error::InvalidInput("multiscale checkpoint checksum"));
        }
        let mut r = Reader {
            bytes: payload,
            pos: 0,
        };
        if r.take(8)? != MAGIC {
            return Err(Error::InvalidInput("multiscale checkpoint magic"));
        }
        if r.u32()? != 1 {
            return Err(Error::Unsupported("multiscale checkpoint version"));
        }
        if r.u32()? != 0 {
            return Err(Error::InvalidInput("multiscale checkpoint flags"));
        }
        let fingerprint = r.take(32)?;
        if fingerprint != layout(template)? {
            return Err(Error::InvalidInput(
                "multiscale checkpoint template mismatch",
            ));
        }
        let indices = [r.usize()?, r.usize()?];
        if indices != template.compartments {
            return Err(Error::InvalidInput(
                "multiscale checkpoint compartment binding",
            ));
        }
        let clen = r.usize()?;
        let nlen = r.usize()?;
        let vlen = r.usize()?;
        if clen > super::super::checkpoint::MAX_CHECKPOINT_BYTES
            || nlen > MAX_CLOSED_NETWORK_STATE_BYTES
            || vlen != template.circulation.circuit.model.compartments().len()
            || vlen > 128
        {
            return Err(Error::InvalidInput("multiscale checkpoint sizes"));
        }
        let expected = HEADER
            .checked_add(
                vlen.checked_mul(8)
                    .ok_or(Error::InvalidInput("multiscale checkpoint length"))?,
            )
            .and_then(|x| x.checked_add(clen))
            .and_then(|x| x.checked_add(nlen))
            .ok_or(Error::InvalidInput("multiscale checkpoint length"))?;
        if expected != payload.len() {
            return Err(Error::InvalidInput("multiscale checkpoint length"));
        }
        let mut volumes = Vec::with_capacity(vlen);
        for _ in 0..vlen {
            volumes.push(r.f64()?);
        }
        let channel = CoupledState::from_checkpoint_bytes(r.take(clen)?, pressure_tolerance_pa)?;
        let network = template
            .circulation
            .network
            .closed_checkpoint_restore(r.take(nlen)?)?;
        if r.pos != payload.len() || !same_time(channel.time_s(), network.time_seconds()) {
            return Err(Error::InvalidInput("multiscale checkpoint clocks"));
        }
        let mut circulation = template.circulation.clone();
        circulation.circuit.set_state(&volumes)?;
        circulation.network = network;
        for i in 0..2 {
            if channel.volumes[i].value.to_bits() != volumes[indices[i]].to_bits() {
                return Err(Error::InvalidInput(
                    "multiscale checkpoint reservoir volume",
                ));
            }
        }
        let restored = Self {
            channel,
            circulation,
            compartments: indices,
        };
        if layout(&restored)? != layout(template)? {
            return Err(Error::InvalidInput("multiscale checkpoint model mismatch"));
        }
        restored.circulation.pressures()?;
        restored.circulation.boundary_states()?;
        restored.circulation.port_states()?;
        Ok(restored)
    }
}
