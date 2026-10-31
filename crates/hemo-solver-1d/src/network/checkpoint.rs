//! Template-bound dynamic state helpers for closed circulation networks.
//!
//! These raw bytes have no digest or authentication; a caller must bind them to
//! `closed_checkpoint_layout` and provide integrity and provenance protection.
use super::{JunctionModel, Network, NetworkNode, SpatialScheme, validate_state};
use hemo_core::{Error, Result, boundary::FlowRestriction};

pub const MAX_CLOSED_NETWORK_STATE_BYTES: usize = 8 + 5_000_000 * 16;
fn put_u64(out: &mut Vec<u8>, x: usize) -> Result<()> {
    out.extend_from_slice(
        &u64::try_from(x)
            .map_err(|_| Error::ResourceLimit("network checkpoint integer"))?
            .to_le_bytes(),
    );
    Ok(())
}
fn put_f64(out: &mut Vec<u8>, x: f64) {
    out.extend_from_slice(&x.to_le_bytes());
}
impl Network {
    fn checkpoint_closed(&self) -> Result<()> {
        if self
            .nodes
            .iter()
            .any(|n| matches!(n, NetworkNode::Rcr { .. }))
            || self.capacitor_pa.iter().any(|v| *v != 0.)
        {
            return Err(Error::Unsupported("closed network checkpoint excludes RCR"));
        }
        Ok(())
    }
    /// Canonical little-endian description of topology and solver configuration.
    /// It excludes all dynamic state, including time and cell values.
    pub fn closed_checkpoint_layout(&self) -> Result<Vec<u8>> {
        self.checkpoint_closed()?;
        let mut out = Vec::new();
        match (self.spatial_scheme, self.extrapolate_prescribed_flow) {
            (SpatialScheme::MacCormack, false) => out.extend_from_slice(b"HEMO1DL1"),
            (SpatialScheme::LimitedFiniteVolume, false) => out.extend_from_slice(b"HEMO1DL2"),
            (SpatialScheme::MonotonizedCentral, false) => out.extend_from_slice(b"HEMO1DL3"),
            (SpatialScheme::MacCormack, true) => out.extend_from_slice(b"HEMO1DL4"),
            (SpatialScheme::LimitedFiniteVolume, true) => out.extend_from_slice(b"HEMO1DL5"),
            (SpatialScheme::MonotonizedCentral, true) => out.extend_from_slice(b"HEMO1DL6"),
            (SpatialScheme::WenoZ5, false) => out.extend_from_slice(b"HEMO1DL7"),
            (SpatialScheme::WenoZ5, true) => out.extend_from_slice(b"HEMO1DL8"),
        }
        let alternate_wall = self
            .segments
            .iter()
            .any(|s| s.vessel.tube.wall_law() == crate::WallLaw::Olufsen);
        if alternate_wall {
            // Distinguish this extended format from every legacy layout.
            out[6] = b'O';
        }
        let o = &self.options;
        put_f64(&mut out, o.cfl);
        for x in [
            o.maximum_steps,
            o.maximum_attempts,
            o.maximum_cells,
            o.coupling.maximum_iterations,
        ] {
            put_u64(&mut out, x)?;
        }
        put_f64(&mut out, o.coupling.pressure_tolerance_pa);
        put_f64(&mut out, o.coupling.flow_tolerance_m3_s);
        out.push(u8::from(o.extrapolate_characteristics));
        put_u64(&mut out, self.nodes.len())?;
        for node in &self.nodes {
            out.push(match node {
                NetworkNode::External => 0,
                NetworkNode::Closed => 1,
                NetworkNode::Junction(JunctionModel::StaticPressure) => 2,
                NetworkNode::Junction(JunctionModel::TotalPressure) => 3,
                NetworkNode::Rcr { .. } => {
                    return Err(Error::Unsupported("closed network checkpoint excludes RCR"));
                }
            });
        }
        put_u64(&mut out, self.segments.len())?;
        for segment in &self.segments {
            out.extend_from_slice(&segment.id.to_le_bytes());
            put_u64(&mut out, segment.start_node)?;
            put_u64(&mut out, segment.end_node)?;
            match segment.restriction {
                FlowRestriction::ResistanceMultiplier(x) => {
                    out.push(0);
                    put_f64(&mut out, x);
                }
                FlowRestriction::Closed => out.push(1),
            }
            let v = &segment.vessel;
            let t = v.tube;
            for x in [
                t.length.value,
                t.reference_area.value,
                t.reference_pressure.value,
                t.stiffness.value,
                t.density.value,
                t.viscosity.value,
                v.options.cfl,
            ] {
                put_f64(&mut out, x);
            }
            put_u64(&mut out, v.options.maximum_steps)?;
            put_u64(&mut out, v.state.len())?;
        }
        if alternate_wall {
            for segment in &self.segments {
                out.push(u8::from(
                    segment.vessel.tube.wall_law() == crate::WallLaw::Olufsen,
                ));
            }
        }
        Ok(out)
    }
    /// Capture network clock and exact area/flow values for an already validated
    /// closed network. Requires configuration binding and external integrity.
    pub fn closed_checkpoint_state(&self) -> Result<Vec<u8>> {
        self.checkpoint_closed()?;
        let count = self.segments.iter().try_fold(0usize, |a, s| {
            a.checked_add(s.vessel.state.len())
                .ok_or(Error::ResourceLimit("network checkpoint cells"))
        })?;
        let len = count
            .checked_mul(16)
            .and_then(|n| n.checked_add(8))
            .filter(|&n| n <= MAX_CLOSED_NETWORK_STATE_BYTES)
            .ok_or(Error::ResourceLimit("network checkpoint size"))?;
        if !self.time_seconds.is_finite()
            || self.time_seconds < 0.
            || self
                .segments
                .iter()
                .any(|s| s.vessel.time_seconds.to_bits() != self.time_seconds.to_bits())
        {
            return Err(Error::InvalidInput("network checkpoint clocks"));
        }
        let mut out = Vec::with_capacity(len);
        put_f64(&mut out, self.time_seconds);
        for segment in &self.segments {
            validate_state(&segment.vessel.state)?;
            for cell in &segment.vessel.state {
                put_f64(&mut out, cell[0]);
                put_f64(&mut out, cell[1]);
            }
        }
        Ok(out)
    }
    /// Return a validated clone with decoded clock and cells; the caller must
    /// first verify an exact layout match and validate its coupled boundaries.
    pub fn closed_checkpoint_restore(&self, bytes: &[u8]) -> Result<Self> {
        self.checkpoint_closed()?;
        let count = self.segments.iter().try_fold(0usize, |a, s| {
            a.checked_add(s.vessel.state.len())
                .ok_or(Error::ResourceLimit("network checkpoint cells"))
        })?;
        let expected = count
            .checked_mul(16)
            .and_then(|n| n.checked_add(8))
            .filter(|&n| n <= MAX_CLOSED_NETWORK_STATE_BYTES)
            .ok_or(Error::ResourceLimit("network checkpoint size"))?;
        if bytes.len() != expected {
            return Err(Error::InvalidInput("network checkpoint length"));
        }
        let read = |range: &[u8]| f64::from_le_bytes(range.try_into().expect("eight bytes"));
        let time = read(&bytes[..8]);
        if !time.is_finite() || time < 0. {
            return Err(Error::InvalidInput("network checkpoint time"));
        }
        let mut restored = self.clone();
        let mut pos = 8;
        for segment in &mut restored.segments {
            for cell in &mut segment.vessel.state {
                cell[0] = read(&bytes[pos..pos + 8]);
                cell[1] = read(&bytes[pos + 8..pos + 16]);
                pos += 16;
            }
            validate_state(&segment.vessel.state)?;
            for &cell in &segment.vessel.state {
                let tube = segment.vessel.tube;
                let wave = tube.wave_speed(cell[0]);
                let flux = tube.flux(cell);
                let friction = tube.friction(cell);
                if !wave.is_finite()
                    || wave <= 0.
                    || !(cell[1] / cell[0]).is_finite()
                    || flux.iter().any(|x| !x.is_finite())
                    || !friction.is_finite()
                {
                    return Err(Error::Numerical("network checkpoint cell dynamics"));
                }
            }
            segment.vessel.time_seconds = time;
        }
        restored.time_seconds = time;
        restored.validate_volume()?;
        Ok(restored)
    }
}
