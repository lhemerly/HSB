//! Read-only relative pressure and periodic lattice-link transfer observations.
//!
//! These are numerical observations, not anatomical ports or coupling laws.
use super::{DIRECTIONS, Error, Q, Result, VoxelState, WEIGHTS, physical};

#[derive(Clone, Copy, Debug, PartialEq)]
pub enum PressureGauge {
    MeanFluid,
    ReferenceDensityKgM3(f64),
}

#[derive(Clone, Debug, PartialEq)]
pub struct PressureField {
    pub time_s: f64,
    pub reference_density_kg_m3: f64,
    /// Relative pressure in Pa; solid cells are `None`.
    pub values_pa: Vec<Option<f64>>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Axis {
    X,
    Y,
    Z,
}
impl Axis {
    fn index(self) -> usize {
        match self {
            Self::X => 0,
            Self::Y => 1,
            Self::Z => 2,
        }
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Normal {
    Positive,
    Negative,
}

#[derive(Clone, Debug, PartialEq)]
pub struct PlaneTransfer {
    pub axis: Axis,
    /// Layer immediately before the plane along the positive axis.
    pub layer: usize,
    pub normal: Normal,
    pub time_s: f64,
    pub timestep_s: f64,
    /// Link counts use positive-axis orientation regardless of `normal`.
    pub forward_open_links: usize,
    pub reverse_open_links: usize,
    pub forward_blocked_links: usize,
    pub reverse_blocked_links: usize,
    /// Signed net transfer during the next streaming operation.
    pub mass_kg: f64,
    pub mass_rate_kg_s: f64,
    /// Mass rate divided by the fixed density scale, not a full compressible volume flux.
    pub nominal_volume_rate_m3_s: f64,
}

// Compensated summation avoids losing a small net transfer to large opposing populations.
#[derive(Default)]
struct Sum {
    sum: f64,
    correction: f64,
}
impl Sum {
    fn add(&mut self, value: f64) {
        let y = value - self.correction;
        let t = self.sum + y;
        self.correction = (t - self.sum) - y;
        self.sum = t;
    }
}

impl VoxelState {
    /// Reconstruct lattice equation-of-state pressure with an explicit relative gauge.
    pub fn pressure(&self, gauge: PressureGauge) -> Result<PressureField> {
        let cfg = &self.domain.config;
        let speed = cfg.spacing_m / cfg.timestep_s;
        let cs2 = speed * speed / 3.;
        if !speed.is_finite() || !cs2.is_finite() || cs2 <= 0. {
            return Err(Error::Numerical("voxel pressure conversion"));
        }
        let p = cfg.parameters()?;
        let mut densities = Vec::with_capacity(self.domain.mask.len());
        let mut sum = Sum::default();
        for (i, g) in self.shifted.as_chunks::<Q>().0.iter().enumerate() {
            if self.domain.mask[i] == 0 {
                densities.push(None);
                continue;
            }
            let density = physical(g, p.acceleration)?.0 * cfg.density_kg_m3;
            if !density.is_finite() || density <= 0. {
                return Err(Error::Numerical("voxel pressure density"));
            }
            sum.add(density);
            densities.push(Some(density));
        }
        let reference = match gauge {
            PressureGauge::MeanFluid => sum.sum / self.domain.fluid_cells as f64,
            PressureGauge::ReferenceDensityKgM3(v) if v.is_finite() && v > 0. => v,
            _ => return Err(Error::InvalidInput("voxel pressure gauge")),
        };
        if !reference.is_finite() || reference <= 0. {
            return Err(Error::Numerical("voxel pressure reference"));
        }
        let mut values = Vec::with_capacity(densities.len());
        for d in densities {
            let value = d.map(|v| (v - reference) * cs2);
            if value.is_some_and(|v| !v.is_finite()) {
                return Err(Error::Numerical("voxel pressure result"));
            }
            values.push(value);
        }
        Ok(PressureField {
            time_s: self.time_s(),
            reference_density_kg_m3: reference,
            values_pa: values,
        })
    }

    /// Observe transfer across a periodic plane by the next streaming step.
    /// Only fluid-to-fluid links cross; diagonals use the shifted destination.
    pub fn plane_transfer(
        &self,
        axis: Axis,
        layer: usize,
        normal: Normal,
    ) -> Result<PlaneTransfer> {
        let cfg = &self.domain.config;
        let dims = cfg.dimensions;
        let a = axis.index();
        if layer >= dims[a] {
            return Err(Error::InvalidInput("voxel plane layer"));
        }
        let volume = cfg.spacing_m * cfg.spacing_m * cfg.spacing_m;
        let scale = cfg.density_kg_m3 * volume;
        if !volume.is_finite() || volume <= 0. || !scale.is_finite() || scale <= 0. {
            return Err(Error::Numerical("voxel transfer conversion"));
        }
        let right = (layer + 1) % dims[a];
        let mut forward = Sum::default();
        let mut reverse = Sum::default();
        let (mut fo, mut ro, mut fb, mut rb) = (0, 0, 0, 0);
        for z in 0..dims[2] {
            for y in 0..dims[1] {
                for x in 0..dims[0] {
                    let pos = [x, y, z];
                    let i = (z * dims[1] + y) * dims[0] + x;
                    if self.domain.mask[i] == 0 {
                        continue;
                    }
                    for (q, direction) in DIRECTIONS.iter().enumerate() {
                        let forward_link = pos[a] == layer && direction[a] == 1;
                        let reverse_link = pos[a] == right && direction[a] == -1;
                        if !forward_link && !reverse_link {
                            continue;
                        }
                        let mut dest = pos;
                        for k in 0..3 {
                            dest[k] = match direction[k] {
                                1 => (pos[k] + 1) % dims[k],
                                -1 => (pos[k] + dims[k] - 1) % dims[k],
                                _ => pos[k],
                            };
                        }
                        let j = (dest[2] * dims[1] + dest[1]) * dims[0] + dest[0];
                        if self.domain.mask[j] == 0 || self.domain.blocked_outgoing(i, q) {
                            if forward_link {
                                fb += 1;
                            } else {
                                rb += 1;
                            }
                        } else {
                            let f = f64::from(self.shifted[i * Q + q]) + f64::from(WEIGHTS[q]);
                            if forward_link {
                                forward.add(f);
                                fo += 1;
                            } else {
                                reverse.add(f);
                                ro += 1;
                            }
                        }
                    }
                }
            }
        }
        let sign = if normal == Normal::Positive { 1. } else { -1. };
        let mass = sign * (forward.sum - reverse.sum) * scale;
        let rate = mass / cfg.timestep_s;
        let nominal = rate / cfg.density_kg_m3;
        if !mass.is_finite() || !rate.is_finite() || !nominal.is_finite() {
            return Err(Error::Numerical("voxel transfer result"));
        }
        Ok(PlaneTransfer {
            axis,
            layer,
            normal,
            time_s: self.time_s(),
            timestep_s: cfg.timestep_s,
            forward_open_links: fo,
            reverse_open_links: ro,
            forward_blocked_links: fb,
            reverse_blocked_links: rb,
            mass_kg: mass,
            mass_rate_kg_s: rate,
            nominal_volume_rate_m3_s: nominal,
        })
    }
}
