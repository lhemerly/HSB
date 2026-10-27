//! Bounded binary checkpoints for the experimental pressure-reservoir model.
//!
//! SHA-256 detects accidental corruption; it does not authenticate content,
//! prevent rollback, or provide atomic persistence. The caller owns those tasks.
use super::{CollisionSourceLedger, CoupledState};
use hemo_core::{
    Error, Pressure, Result, Volume,
    boundary::Compliance,
    uom::si::{pressure::pascal, volume::cubic_meter},
};
use hemo_solver_0d::circuit::{Compartment, PressureLaw};
use hemo_solver_3d::{
    Config, MAX_CELLS, Q,
    pressure_channel::{CollisionMode, PressureChannelState},
};
use sha2::{Digest, Sha256};

const MAGIC: &[u8; 8] = b"HEMORC01";
const VERSION: u32 = 1;
const HEADER_LEN: usize = 168;
const DIGEST_LEN: usize = 32;
/// Maximum accepted bytes, including header, populations and checksum.
pub const MAX_CHECKPOINT_BYTES: usize = HEADER_LEN + MAX_CELLS * Q * 4 + DIGEST_LEN;

fn validate_time(steps: usize, dt: f64) -> Result<()> {
    let next = steps
        .checked_add(1)
        .ok_or(Error::ResourceLimit("checkpoint time"))?;
    let current_time = steps as f64 * dt;
    let next_time = next as f64 * dt;
    if !current_time.is_finite() || !next_time.is_finite() || next_time <= current_time {
        return Err(Error::InvalidInput("checkpoint time cannot advance"));
    }
    Ok(())
}

fn put_u32(out: &mut Vec<u8>, x: u32) {
    out.extend_from_slice(&x.to_le_bytes());
}
fn put_u64(out: &mut Vec<u8>, x: u64) {
    out.extend_from_slice(&x.to_le_bytes());
}
fn put_f64(out: &mut Vec<u8>, x: f64) {
    out.extend_from_slice(&x.to_le_bytes());
}
struct Reader<'a> {
    bytes: &'a [u8],
    pos: usize,
}
impl Reader<'_> {
    fn take<const N: usize>(&mut self) -> Result<[u8; N]> {
        let end = self
            .pos
            .checked_add(N)
            .ok_or(Error::InvalidInput("checkpoint length"))?;
        let bytes = self
            .bytes
            .get(self.pos..end)
            .ok_or(Error::InvalidInput("checkpoint truncated"))?;
        self.pos = end;
        bytes
            .try_into()
            .map_err(|_| Error::InvalidInput("checkpoint length"))
    }
    fn u32(&mut self) -> Result<u32> {
        Ok(u32::from_le_bytes(self.take()?))
    }
    fn u64(&mut self) -> Result<u64> {
        Ok(u64::from_le_bytes(self.take()?))
    }
    fn f64(&mut self) -> Result<f64> {
        Ok(f64::from_le_bytes(self.take()?))
    }
}
impl CoupledState {
    /// Encode this committed state without performing any I/O or publication.
    pub fn to_checkpoint_bytes(&self) -> Result<Vec<u8>> {
        if !self.committed {
            return Err(Error::InvalidInput("checkpoint requires committed state"));
        }
        let channel = self.channel();
        let config = channel.config();
        validate_time(channel.steps(), config.timestep_s)?;
        let count = config
            .cells()?
            .checked_mul(Q)
            .ok_or(Error::ResourceLimit("checkpoint population count"))?;
        if channel.shifted_populations().len() != count || !config.wall_y {
            return Err(Error::InvalidInput("checkpoint channel state"));
        }
        let length = HEADER_LEN
            .checked_add(
                count
                    .checked_mul(4)
                    .ok_or(Error::ResourceLimit("checkpoint length"))?,
            )
            .and_then(|v| v.checked_add(DIGEST_LEN))
            .filter(|&v| v <= MAX_CHECKPOINT_BYTES)
            .ok_or(Error::ResourceLimit("checkpoint length"))?;
        let mut out = Vec::with_capacity(length);
        out.extend_from_slice(MAGIC);
        put_u32(&mut out, VERSION);
        put_u32(&mut out, 1);
        for n in config.dimensions {
            put_u32(
                &mut out,
                u32::try_from(n).map_err(|_| Error::ResourceLimit("checkpoint dimension"))?,
            );
        }
        put_u32(
            &mut out,
            match channel.collision_mode() {
                CollisionMode::Legacy => 0,
                CollisionMode::RestMassCorrection => 1,
            },
        );
        put_u64(
            &mut out,
            u64::try_from(channel.steps()).map_err(|_| Error::ResourceLimit("checkpoint time"))?,
        );
        for x in [
            config.spacing_m,
            config.timestep_s,
            config.density_kg_m3,
            config.dynamic_viscosity_pa_s,
            config.acceleration_x_m_s2,
        ] {
            put_f64(&mut out, x);
        }
        for (reservoir, volume) in self.reservoirs().iter().zip(self.volumes()) {
            let PressureLaw::Vascular {
                compliance,
                reference_pressure,
            } = reservoir.pressure_law
            else {
                return Err(Error::InvalidInput("checkpoint reservoir law"));
            };
            for x in [
                volume.value,
                reservoir.unstressed_volume.value,
                compliance.si(),
                reference_pressure.value,
            ] {
                put_f64(&mut out, x);
            }
        }
        let source = self.collision_source_ledger();
        put_f64(&mut out, source.reference_channel_mass_kg);
        put_f64(&mut out, source.accumulated_absolute_collision_kg);
        put_u64(
            &mut out,
            u64::try_from(count)
                .map_err(|_| Error::ResourceLimit("checkpoint population count"))?,
        );
        if out.len() != HEADER_LEN {
            return Err(Error::Numerical("checkpoint header length"));
        }
        for x in channel.shifted_populations() {
            out.extend_from_slice(&x.to_le_bytes());
        }
        let digest = Sha256::digest(&out);
        out.extend_from_slice(&digest);
        if out.len() != length {
            return Err(Error::Numerical("checkpoint output length"));
        }
        Ok(out)
    }
    /// Restore with an explicit interface pressure tolerance. The checksum is
    /// not an authenticity or anti-rollback guarantee; authenticate externally.
    pub fn from_checkpoint_bytes(bytes: &[u8], pressure_tolerance_pa: f64) -> Result<Self> {
        if !pressure_tolerance_pa.is_finite() || pressure_tolerance_pa <= 0. {
            return Err(Error::InvalidInput("checkpoint pressure tolerance"));
        }
        if bytes.len() > MAX_CHECKPOINT_BYTES {
            return Err(Error::ResourceLimit("checkpoint length"));
        }
        if bytes.len() < HEADER_LEN + DIGEST_LEN {
            return Err(Error::InvalidInput("checkpoint truncated"));
        }
        let payload_len = bytes.len() - DIGEST_LEN;
        let (payload, saved) = bytes.split_at(payload_len);
        if Sha256::digest(payload).as_slice() != saved {
            return Err(Error::InvalidInput("checkpoint checksum"));
        }
        let mut reader = Reader {
            bytes: payload,
            pos: 0,
        };
        if &reader.take::<8>()? != MAGIC {
            return Err(Error::InvalidInput("checkpoint magic"));
        }
        if reader.u32()? != VERSION {
            return Err(Error::Unsupported("checkpoint version"));
        }
        if reader.u32()? != 1 {
            return Err(Error::InvalidInput("checkpoint flags"));
        }
        let dims = [
            reader.u32()? as usize,
            reader.u32()? as usize,
            reader.u32()? as usize,
        ];
        let mode = match reader.u32()? {
            0 => CollisionMode::Legacy,
            1 => CollisionMode::RestMassCorrection,
            _ => return Err(Error::InvalidInput("checkpoint collision mode")),
        };
        let steps =
            usize::try_from(reader.u64()?).map_err(|_| Error::ResourceLimit("checkpoint time"))?;
        let config = Config {
            dimensions: dims,
            spacing_m: reader.f64()?,
            timestep_s: reader.f64()?,
            density_kg_m3: reader.f64()?,
            dynamic_viscosity_pa_s: reader.f64()?,
            acceleration_x_m_s2: reader.f64()?,
            wall_y: true,
        };
        validate_time(steps, config.timestep_s)?;
        let mut reservoirs = [Compartment {
            unstressed_volume: Volume::new::<cubic_meter>(0.),
            pressure_law: PressureLaw::Vascular {
                compliance: Compliance::from_si(1.)?,
                reference_pressure: Pressure::new::<pascal>(0.),
            },
        }; 2];
        let mut volumes = [Volume::new::<cubic_meter>(0.); 2];
        for i in 0..2 {
            volumes[i] = Volume::new::<cubic_meter>(reader.f64()?);
            let unstressed_volume = Volume::new::<cubic_meter>(reader.f64()?);
            let compliance = Compliance::from_si(reader.f64()?)?;
            let reference_pressure = Pressure::new::<pascal>(reader.f64()?);
            reservoirs[i] = Compartment {
                unstressed_volume,
                pressure_law: PressureLaw::Vascular {
                    compliance,
                    reference_pressure,
                },
            };
        }
        let ledger = CollisionSourceLedger {
            reference_channel_mass_kg: reader.f64()?,
            accumulated_absolute_collision_kg: reader.f64()?,
        };
        let count = usize::try_from(reader.u64()?)
            .map_err(|_| Error::ResourceLimit("checkpoint population count"))?;
        let expected = config
            .cells()?
            .checked_mul(Q)
            .ok_or(Error::ResourceLimit("checkpoint population count"))?;
        if count != expected
            || reader.pos != HEADER_LEN
            || payload.len() - reader.pos
                != count
                    .checked_mul(4)
                    .ok_or(Error::ResourceLimit("checkpoint length"))?
        {
            return Err(Error::InvalidInput("checkpoint population length"));
        }
        let mut values = Vec::with_capacity(count);
        for _ in 0..count {
            values.push(f32::from_le_bytes(reader.take()?));
        }
        let channel =
            PressureChannelState::from_shifted(config, values, steps)?.with_collision_mode(mode);
        Self::restore_with_source_ledger(
            channel,
            reservoirs,
            volumes,
            pressure_tolerance_pa,
            ledger,
        )
    }
}
