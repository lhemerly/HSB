//! Exact, template-bound structural state encoding for research restarts.
//!
//! The layout and state are raw bytes, not an authenticated envelope. A
//! caller must protect both against corruption, forgery and rollback and bind
//! them to its solver build and the rest of the coupled state.
use super::{DynamicBody, State, check_field, evaluate, kinetic};
use crate::check_cancel;
pub use crate::dynamics::checkpoint::RestoreTolerance;
use hemo_core::{Error, Result};

const LAYOUT_MAGIC: &[u8; 8] = b"HEMOHL01";
const STATE_MAGIC: &[u8; 8] = b"HEMOHS01";
const LAYOUT_HEADER: usize = 120;
const STATE_HEADER: usize = 40;
/// Bounds either raw component, including its header.
pub const MAX_DYNAMICS_CHECKPOINT_BYTES: usize = 256 * 1024 * 1024;

fn size(base: usize, a: usize, per_a: usize, b: usize, per_b: usize) -> Result<usize> {
    a.checked_mul(per_a)
        .and_then(|n| b.checked_mul(per_b).and_then(|m| n.checked_add(m)))
        .and_then(|n| n.checked_add(base))
        .filter(|&n| n <= MAX_DYNAMICS_CHECKPOINT_BYTES)
        .ok_or(Error::ResourceLimit("hyperelastic dynamic checkpoint size"))
}

fn u64out(bytes: &mut Vec<u8>, value: usize) -> Result<()> {
    let n = u64::try_from(value)
        .map_err(|_| Error::ResourceLimit("hyperelastic dynamic checkpoint integer"))?;
    bytes.extend_from_slice(&n.to_le_bytes());
    Ok(())
}
fn f64out(bytes: &mut Vec<u8>, value: f64) {
    bytes.extend_from_slice(&value.to_le_bytes());
}

struct Reader<'a> {
    bytes: &'a [u8],
    position: usize,
}
impl<'a> Reader<'a> {
    fn take(&mut self, count: usize) -> Result<&'a [u8]> {
        let end = self.position.checked_add(count).ok_or(Error::InvalidInput(
            "hyperelastic dynamic checkpoint length",
        ))?;
        let part = self
            .bytes
            .get(self.position..end)
            .ok_or(Error::InvalidInput(
                "hyperelastic dynamic checkpoint truncated",
            ))?;
        self.position = end;
        Ok(part)
    }
    fn u64(&mut self) -> Result<u64> {
        Ok(u64::from_le_bytes(
            self.take(8)?.try_into().expect("eight bytes"),
        ))
    }
    fn f64(&mut self) -> Result<f64> {
        Ok(f64::from_le_bytes(
            self.take(8)?.try_into().expect("eight bytes"),
        ))
    }
}

impl<'mesh> DynamicBody<'mesh> {
    /// Canonical reference geometry, fixed constraints, material, mass and
    /// numerical configuration. The output contains no dynamic state.
    pub fn checkpoint_layout(&self, cancelled: impl Fn() -> bool) -> Result<Vec<u8>> {
        check_cancel(&cancelled)?;
        let n = self.mesh.vertices_m().len();
        let cells = self.mesh.cells().len();
        let length = size(LAYOUT_HEADER, n, 35, cells, 16)?;
        let mut bytes = Vec::with_capacity(length);
        bytes.extend_from_slice(LAYOUT_MAGIC);
        u64out(&mut bytes, n)?;
        u64out(&mut bytes, cells)?;
        for value in [
            self.material.young_modulus_pa,
            self.material.poisson_ratio,
            self.options.relative_tolerance,
            self.options.absolute_tolerance_n,
            self.options.linear_relative_tolerance,
            self.options.limits.minimum_jacobian,
        ] {
            f64out(&mut bytes, value);
        }
        for value in [
            self.options.limits.maximum_vertices,
            self.options.limits.maximum_cells,
            self.options.maximum_newton_iterations,
            self.options.maximum_linear_iterations,
            self.options.maximum_backtracks,
            self.options.maximum_cell_applications,
        ] {
            u64out(&mut bytes, value)?;
        }
        for (i, vertex) in self.mesh.vertices_m().iter().enumerate() {
            if i % 1024 == 0 {
                check_cancel(&cancelled)?;
            }
            for value in [vertex.x, vertex.y, vertex.z, self.mass_kg[i]] {
                f64out(&mut bytes, value);
            }
            bytes.extend(self.fixed[i].map(u8::from));
        }
        for (i, cell) in self.mesh.cells().iter().enumerate() {
            if i % 1024 == 0 {
                check_cancel(&cancelled)?;
            }
            for &index in cell {
                bytes.extend_from_slice(&index.to_le_bytes());
            }
        }
        check_cancel(&cancelled)?;
        if bytes.len() != length {
            return Err(Error::Numerical(
                "hyperelastic dynamic checkpoint layout length",
            ));
        }
        Ok(bytes)
    }

    /// Restore exact Newmark state on this body after verifying its layout,
    /// constraints, stored energies and free-DOF force balance. The caller
    /// supplies trustworthy bytes and an appropriate residual tolerance.
    pub fn checkpoint_restore<'body>(
        &'body self,
        layout: &[u8],
        state: &[u8],
        tolerance: RestoreTolerance,
        cancelled: impl Fn() -> bool,
    ) -> Result<State<'body, 'mesh>> {
        check_cancel(&cancelled)?;
        if !tolerance.absolute_force_n.is_finite()
            || tolerance.absolute_force_n < 0.
            || !tolerance.relative_force.is_finite()
            || !(0. ..=0.1).contains(&tolerance.relative_force)
            || (tolerance.absolute_force_n == 0. && tolerance.relative_force == 0.)
        {
            return Err(Error::InvalidInput(
                "hyperelastic dynamic checkpoint tolerance",
            ));
        }
        if layout.len() > MAX_DYNAMICS_CHECKPOINT_BYTES
            || state.len() > MAX_DYNAMICS_CHECKPOINT_BYTES
        {
            return Err(Error::ResourceLimit("hyperelastic dynamic checkpoint size"));
        }
        if self.checkpoint_layout(&cancelled)? != layout {
            return Err(Error::InvalidInput(
                "hyperelastic dynamic checkpoint layout",
            ));
        }
        let n = self.mesh.vertices_m().len();
        if state.len() != size(STATE_HEADER, n, 96, 0, 0)? {
            return Err(Error::InvalidInput(
                "hyperelastic dynamic checkpoint length",
            ));
        }
        let mut r = Reader {
            bytes: state,
            position: 0,
        };
        if r.take(8)? != STATE_MAGIC || r.u64()? != n as u64 {
            return Err(Error::InvalidInput(
                "hyperelastic dynamic checkpoint header",
            ));
        }
        let time_s = r.f64()?;
        let kinetic_energy_j = r.f64()?;
        let strain_energy_j = r.f64()?;
        if !time_s.is_finite()
            || time_s < 0.
            || !kinetic_energy_j.is_finite()
            || kinetic_energy_j < 0.
            || !strain_energy_j.is_finite()
            || strain_energy_j < 0.
        {
            return Err(Error::InvalidInput(
                "hyperelastic dynamic checkpoint scalar",
            ));
        }
        let mut read_field = || -> Result<Vec<[f64; 3]>> {
            let mut values = Vec::with_capacity(n);
            for i in 0..n {
                if i % 1024 == 0 {
                    check_cancel(&cancelled)?;
                }
                values.push([r.f64()?, r.f64()?, r.f64()?]);
            }
            check_field(&values, n)?;
            Ok(values)
        };
        let displacement_m = read_field()?;
        let velocity_m_s = read_field()?;
        let acceleration_m_s2 = read_field()?;
        let force_n = read_field()?;
        if r.position != state.len() {
            return Err(Error::InvalidInput(
                "hyperelastic dynamic checkpoint trailing bytes",
            ));
        }
        for i in 0..n {
            if i % 1024 == 0 {
                check_cancel(&cancelled)?;
            }
            for axis in 0..3 {
                if self.fixed[i][axis]
                    && (displacement_m[i][axis] != 0.
                        || velocity_m_s[i][axis] != 0.
                        || acceleration_m_s2[i][axis] != 0.)
                {
                    return Err(Error::InvalidInput(
                        "hyperelastic dynamic checkpoint fixed state",
                    ));
                }
            }
        }
        let evaluation = evaluate(
            self.mesh,
            self.material,
            &displacement_m,
            self.options.limits,
            &cancelled,
        )?;
        let kinetic_energy = kinetic(&self.mass_kg, &velocity_m_s)?;
        if kinetic_energy.to_bits() != kinetic_energy_j.to_bits()
            || evaluation.strain_energy_j.to_bits() != strain_energy_j.to_bits()
        {
            return Err(Error::InvalidInput(
                "hyperelastic dynamic checkpoint energy",
            ));
        }
        let mut residual = 0f64;
        let mut applied = 0f64;
        let mut internal = 0f64;
        let mut inertia = 0f64;
        for i in 0..n {
            if i % 1024 == 0 {
                check_cancel(&cancelled)?;
            }
            for axis in 0..3 {
                if !self.fixed[i][axis] {
                    let m_a = self.mass_kg[i] * acceleration_m_s2[i][axis];
                    let f = force_n[i][axis];
                    let k = evaluation.internal_force_n[i][axis];
                    residual = residual.hypot(m_a + k - f);
                    applied = applied.hypot(f);
                    internal = internal.hypot(k);
                    inertia = inertia.hypot(m_a);
                }
            }
        }
        let limit = tolerance
            .absolute_force_n
            .max(tolerance.relative_force * applied.max(internal).max(inertia));
        if !residual.is_finite() || !limit.is_finite() || residual > limit {
            return Err(Error::InvalidInput(
                "hyperelastic dynamic checkpoint force balance",
            ));
        }
        check_cancel(&cancelled)?;
        Ok(State {
            body: self,
            time_s,
            displacement_m,
            velocity_m_s,
            acceleration_m_s2,
            force_n,
            kinetic_energy_j,
            strain_energy_j,
        })
    }
}

impl State<'_, '_> {
    /// Encode only a committed state; a caller must retain the matching layout
    /// and place both in an integrity-protected, provenance-bound envelope.
    pub fn checkpoint_state(&self, cancelled: impl Fn() -> bool) -> Result<Vec<u8>> {
        check_cancel(&cancelled)?;
        let n = self.body.mesh.vertices_m().len();
        let length = size(STATE_HEADER, n, 96, 0, 0)?;
        let mut bytes = Vec::with_capacity(length);
        bytes.extend_from_slice(STATE_MAGIC);
        u64out(&mut bytes, n)?;
        for value in [self.time_s, self.kinetic_energy_j, self.strain_energy_j] {
            f64out(&mut bytes, value);
        }
        for field in [
            &self.displacement_m,
            &self.velocity_m_s,
            &self.acceleration_m_s2,
            &self.force_n,
        ] {
            check_field(field, n)?;
            for (i, vector) in field.iter().enumerate() {
                if i % 1024 == 0 {
                    check_cancel(&cancelled)?;
                }
                for &value in vector {
                    f64out(&mut bytes, value);
                }
            }
        }
        check_cancel(&cancelled)?;
        if bytes.len() != length {
            return Err(Error::Numerical(
                "hyperelastic dynamic checkpoint state length",
            ));
        }
        Ok(bytes)
    }
}
