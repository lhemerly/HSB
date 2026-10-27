//! Aligned, fixed-geometry pressure planes for a rectangular D3Q19 channel.
//!
//! Research-only CPU component. x has prescribed pressure nodes; y has
//! stationary halfway walls; z is periodic. No arbitrary mask, anatomical
//! port, flow coupling, FSI, or clinical validation is implied.
use crate::{Config, DIRECTIONS, OPPOSITE, Q, WEIGHTS, voxel::Failure};
use hemo_core::{Error, Result};
use rayon::prelude::*;

#[cfg(feature = "gpu")]
pub mod gpu;

#[derive(Clone, Copy, Debug)]
pub struct PressureSample {
    /// Gauge pressure at the x=0 boundary node, in Pa, at the end of this step.
    pub inlet_pa: f64,
    /// Gauge pressure at the x=(nx-1)h boundary node, in Pa, at the end of this step.
    pub outlet_pa: f64,
}

#[derive(Clone, Debug)]
pub struct PressureChannelState {
    config: Config,
    shifted: Vec<f32>,
    steps: usize,
    collision_mode: CollisionMode,
    committed: bool,
}

/// Experimental rest-population mass correction is explicit and opt-in.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum CollisionMode {
    #[default]
    Legacy,
    RestMassCorrection,
}

#[derive(Clone, Copy, Debug)]
pub struct ChannelCell {
    pub density_kg_m3: f64,
    pub pressure_pa: f64,
    pub velocity_m_s: [f64; 3],
}

#[derive(Clone, Copy, Debug)]
pub struct StepExchange {
    pub end_time_s: f64,
    /// Signed mass leaving the interior through the inlet-side link plane.
    pub inlet_outward_mass_kg: f64,
    /// Signed mass leaving the interior through the outlet-side link plane.
    pub outlet_outward_mass_kg: f64,
    /// Nominal volume rate, using the fixed reference density, not local density.
    pub inlet_outward_nominal_m3_s: f64,
    pub outlet_outward_nominal_m3_s: f64,
    /// Numerical mass change in interior collisions, in kg.
    pub collision_mass_change_kg: f64,
}

#[derive(Clone, Debug)]
pub struct ChannelDiagnostics {
    pub steps: usize,
    pub initial_interior_mass_kg: f64,
    pub final_interior_mass_kg: f64,
    /// Final minus initial mass, plus outward transfers, minus collision change.
    pub mass_balance_residual_kg: f64,
    pub maximum_mach: f64,
    pub exchanges: Vec<StepExchange>,
}

#[derive(Clone, Copy, Debug)]
pub struct ChannelAcceptance {
    pub maximum_mach: f64,
    pub maximum_relative_mass_balance_residual: f64,
}

#[derive(Debug)]
enum RetargetProvenance {
    Cpu(f32),
    #[cfg(feature = "gpu")]
    Vulkan {
        floor: f32,
        device: std::sync::Arc<()>,
    },
}

#[derive(Debug)]
pub struct PressureChannelTrial {
    state: PressureChannelState,
    diagnostics: ChannelDiagnostics,
    // Available only for a single step: initial and post-collision interior
    // peak, with the backend provenance needed for boundary reconstruction.
    retarget_provenance: Option<RetargetProvenance>,
}
impl PressureChannelTrial {
    /// Immutable solver-generated diagnostics used for acceptance.
    ///
    /// ```compile_fail
    /// use hemo_solver_3d::pressure_channel::PressureChannelTrial;
    /// fn alter(trial: &mut PressureChannelTrial) {
    ///     trial.diagnostics().maximum_mach = 0.0;
    /// }
    /// ```
    pub fn diagnostics(&self) -> &ChannelDiagnostics {
        &self.diagnostics
    }
    pub fn state(&self) -> &PressureChannelState {
        &self.state
    }
    pub fn validate(&self, limits: ChannelAcceptance) -> Result<()> {
        if !limits.maximum_mach.is_finite()
            || !(0. ..=0.15).contains(&limits.maximum_mach)
            || !limits.maximum_relative_mass_balance_residual.is_finite()
            || !(0. ..=0.1).contains(&limits.maximum_relative_mass_balance_residual)
        {
            return Err(Error::InvalidInput("pressure channel acceptance limits"));
        }
        if self.diagnostics.maximum_mach > limits.maximum_mach
            || self.diagnostics.mass_balance_residual_kg.abs()
                / self.diagnostics.initial_interior_mass_kg
                > limits.maximum_relative_mass_balance_residual
        {
            return Err(Error::Numerical("pressure channel trial acceptance"));
        }
        Ok(())
    }
    pub fn commit(mut self, limits: ChannelAcceptance) -> Result<PressureChannelState> {
        self.validate(limits)?;
        self.state.committed = true;
        Ok(self.state)
    }

    /// Reconstruct the pressure planes of a single CPU trial without repeating
    /// streaming or collision. The original committed state is untouched.
    /// GPU and multi-step trials do not contain the required peak provenance.
    pub fn retarget_cpu(
        mut self,
        sample: PressureSample,
        cancelled: impl Fn() -> bool + Sync,
    ) -> std::result::Result<Self, Failure> {
        let mut peak = match self.retarget_provenance.as_ref() {
            Some(RetargetProvenance::Cpu(peak)) => *peak,
            _ => {
                return Err(Failure::new(
                    Error::InvalidInput("pressure channel retarget provenance"),
                    0,
                    None,
                ));
            }
        };
        if self.diagnostics.steps != 1 {
            return Err(Failure::new(
                Error::InvalidInput("pressure channel retarget steps"),
                0,
                None,
            ));
        }
        let cfg = &self.state.config;
        let (_, scale, _) = validate_config(cfg).map_err(|e| Failure::new(e, 0, None))?;
        let targets = [sample.inlet_pa / scale, sample.outlet_pa / scale];
        if targets
            .iter()
            .any(|x| !x.is_finite() || !(-0.1..=0.1).contains(x))
        {
            return Err(Failure::new(
                Error::InvalidInput("pressure channel boundary pressure"),
                0,
                None,
            ));
        }
        if cancelled() {
            return Err(Failure::new(Error::Cancelled, 0, None));
        }
        let delta = targets.map(|x| x as f32);
        let [nx, ny, nz] = cfg.dimensions;
        for z in 0..nz {
            if cancelled() {
                return Err(Failure::new(Error::Cancelled, 0, None));
            }
            for y in 0..ny {
                for (boundary, interior, target) in [(0, 1, delta[0]), (nx - 1, nx - 2, delta[1])] {
                    let at = index(interior, y, z, nx, ny);
                    let mut adjacent = [0f32; Q];
                    adjacent.copy_from_slice(&self.state.shifted[at..at + Q]);
                    let (inner, u) =
                        moments(&adjacent).map_err(|e| Failure::new(e, 0, Some(at / Q)))?;
                    let dst = index(boundary, y, z, nx, ny);
                    for (q, &population) in adjacent.iter().enumerate() {
                        self.state.shifted[dst + q] =
                            eq(q, target, u) + population - eq(q, inner, u);
                    }
                    let (_, velocity) = moments(&self.state.shifted[dst..dst + Q])
                        .map_err(|e| Failure::new(e, 0, Some(dst / Q)))?;
                    peak = peak.max(velocity.iter().map(|v| v * v).sum());
                }
            }
        }
        if cancelled() {
            return Err(Failure::new(Error::Cancelled, 1, None));
        }
        self.diagnostics.maximum_mach = f64::from(peak).sqrt() * 3f64.sqrt();
        Ok(self)
    }
}

fn validate_config(config: &Config) -> Result<(usize, f64, f64)> {
    let cells = config.cells()?;
    if config.dimensions[0] < 4 || !config.wall_y || config.acceleration_x_m_s2 != 0. {
        return Err(Error::InvalidInput("pressure channel geometry or forcing"));
    }
    let pressure_scale = config.density_kg_m3 * (config.spacing_m / config.timestep_s).powi(2) / 3.;
    let mass_scale = config.density_kg_m3 * config.spacing_m.powi(3);
    if !pressure_scale.is_finite()
        || pressure_scale <= 0.
        || !mass_scale.is_finite()
        || mass_scale <= 0.
        || !(mass_scale / config.density_kg_m3 / config.timestep_s).is_finite()
    {
        return Err(Error::InvalidInput("pressure channel unit conversion"));
    }
    Ok((cells, pressure_scale, mass_scale))
}
fn offset() -> f32 {
    (WEIGHTS.iter().map(|&w| f64::from(w)).sum::<f64>() - 1.) as f32
}
fn eq(q: usize, delta: f32, u: [f32; 3]) -> f32 {
    let rho = 1. + delta;
    let c = DIRECTIONS[q];
    let cu = c[0] as f32 * u[0] + c[1] as f32 * u[1] + c[2] as f32 * u[2];
    let uu = u.iter().map(|v| v * v).sum::<f32>();
    WEIGHTS[q] * (delta + rho * (3. * cu + 4.5 * cu * cu - 1.5 * uu))
}
fn moments(g: &[f32]) -> Result<(f32, [f32; 3])> {
    let mut delta = offset();
    let mut m = [0f32; 3];
    for (q, &v) in g.iter().enumerate() {
        if !v.is_finite() || f64::from(v) + f64::from(WEIGHTS[q]) <= 0. {
            return Err(Error::Numerical("pressure channel population"));
        }
        delta += v;
        for (a, x) in m.iter_mut().enumerate() {
            *x += v * DIRECTIONS[q][a] as f32;
        }
    }
    let rho = 1. + delta;
    if !rho.is_finite() || !(0.05..4.).contains(&rho) {
        return Err(Error::Numerical("pressure channel density"));
    }
    let u = m.map(|v| v / rho);
    if u.iter().any(|v| !v.is_finite()) || u.iter().map(|v| v * v).sum::<f32>() >= 0.25 {
        return Err(Error::Numerical("pressure channel velocity"));
    }
    Ok((delta, u))
}
fn physical(g: &[f32]) -> Result<(f64, [f64; 3])> {
    let mut rho = 0.;
    let mut m = [0.; 3];
    for (q, &v) in g.iter().enumerate() {
        let f = f64::from(v) + f64::from(WEIGHTS[q]);
        if !f.is_finite() || f <= 0. {
            return Err(Error::Numerical("pressure channel population"));
        }
        rho += f;
        for (a, x) in m.iter_mut().enumerate() {
            *x += f * f64::from(DIRECTIONS[q][a]);
        }
    }
    if !rho.is_finite() || !(0.05..4.).contains(&rho) {
        return Err(Error::Numerical("pressure channel density"));
    }
    let u = m.map(|v| v / rho);
    if u.iter().any(|v| !v.is_finite()) {
        return Err(Error::Numerical("pressure channel velocity"));
    }
    Ok((rho, u))
}
fn index(x: usize, y: usize, z: usize, nx: usize, ny: usize) -> usize {
    (z * ny * nx + y * nx + x) * Q
}
fn z_up(z: usize, c: i32, n: usize) -> usize {
    ((z as i32 - c).rem_euclid(n as i32)) as usize
}

#[derive(Clone, Copy, Default)]
struct Totals {
    left: f64,
    right: f64,
    collision: f64,
    max_u2: f32,
}
impl Totals {
    fn add(self, other: Self) -> Self {
        Self {
            left: self.left + other.left,
            right: self.right + other.right,
            collision: self.collision + other.collision,
            max_u2: self.max_u2.max(other.max_u2),
        }
    }
}

impl PressureChannelState {
    /// Restore centered f32 populations. Provenance and physical compatibility
    /// with another case must be established by the caller.
    pub fn from_shifted(config: Config, shifted: Vec<f32>, steps: usize) -> Result<Self> {
        let (cells, _, _) = validate_config(&config)?;
        if shifted.len() != cells * Q || !(steps as f64 * config.timestep_s).is_finite() {
            return Err(Error::InvalidInput("pressure channel state shape or time"));
        }
        for g in shifted.as_chunks::<Q>().0 {
            let (_, u) = moments(g)?;
            physical(g)?;
            if u.iter().map(|v| v * v).sum::<f32>() * 3. > 0.15f32.powi(2) {
                return Err(Error::InvalidInput("pressure channel initial Mach"));
            }
        }
        Ok(Self {
            config,
            shifted,
            steps,
            collision_mode: CollisionMode::Legacy,
            committed: true,
        })
    }
    /// Whether this state can be advanced as a committed starting state.
    /// Explicit raw-population restoration remains caller-provenanced.
    pub fn is_committed(&self) -> bool {
        self.committed
    }
    /// Initialize a reference-grid field from density ratios and SI velocities.
    /// Correct the represented f32 density in the rest population; rounding
    /// still bounds the accuracy, especially for nonzero velocities.
    pub fn initialize(
        config: Config,
        relative_density: &[f64],
        velocity_m_s: &[[f64; 3]],
    ) -> Result<Self> {
        let (cells, _, _) = validate_config(&config)?;
        if relative_density.len() != cells || velocity_m_s.len() != cells {
            return Err(Error::InvalidInput("pressure channel field shape"));
        }
        let scale = config.timestep_s / config.spacing_m;
        let mut shifted = Vec::with_capacity(cells * Q);
        for (&rho, velocity) in relative_density.iter().zip(velocity_m_s) {
            if !rho.is_finite()
                || !(0.9..=1.1).contains(&rho)
                || velocity.iter().any(|v| !v.is_finite())
            {
                return Err(Error::InvalidInput("pressure channel initial field"));
            }
            let u = velocity.map(|v| (v * scale) as f32);
            if u.iter().any(|v| !v.is_finite())
                || u.iter().map(|v| v * v).sum::<f32>() * 3. > 0.15f32.powi(2)
            {
                return Err(Error::InvalidInput("pressure channel initial Mach"));
            }
            for q in 0..Q {
                shifted.push(eq(q, (rho - 1.) as f32, u));
            }
            let start = shifted.len() - Q;
            let (represented_density, _) = physical(&shifted[start..])?;
            shifted[start] += (rho - represented_density) as f32;
        }
        Self::from_shifted(config, shifted, 0)
    }
    pub fn config(&self) -> &Config {
        &self.config
    }
    pub fn shifted_populations(&self) -> &[f32] {
        &self.shifted
    }
    /// Select collision behavior for future trials without changing the fields.
    pub fn with_collision_mode(mut self, mode: CollisionMode) -> Self {
        self.collision_mode = mode;
        self
    }
    pub fn collision_mode(&self) -> CollisionMode {
        self.collision_mode
    }
    pub fn steps(&self) -> usize {
        self.steps
    }
    pub fn time_s(&self) -> f64 {
        self.steps as f64 * self.config.timestep_s
    }
    /// Gauge pressure is relative to the configured reference density.
    pub fn fields(&self) -> Result<Vec<ChannelCell>> {
        let (_, pressure_scale, _) = validate_config(&self.config)?;
        let vel_scale = self.config.spacing_m / self.config.timestep_s;
        self.shifted
            .as_chunks::<Q>()
            .0
            .iter()
            .map(|g| {
                let (rho, u) = physical(g)?;
                let density_kg_m3 = rho * self.config.density_kg_m3;
                let pressure_pa = (rho - 1.) * pressure_scale;
                let velocity_m_s = u.map(|v| v * vel_scale);
                if !density_kg_m3.is_finite()
                    || !pressure_pa.is_finite()
                    || velocity_m_s.iter().any(|x| !x.is_finite())
                {
                    return Err(Error::Numerical("pressure channel field conversion"));
                }
                Ok(ChannelCell {
                    density_kg_m3,
                    pressure_pa,
                    velocity_m_s,
                })
            })
            .collect()
    }
    /// Maximum gauge-pressure error on the two x boundary planes, in pascals.
    /// The state has already passed the channel's full population checks.
    pub fn boundary_pressure_residual_pa(&self, target: [f64; 2]) -> Result<f64> {
        if target.iter().any(|p| !p.is_finite()) {
            return Err(Error::InvalidInput("pressure channel boundary target"));
        }
        let (_, pressure_scale, _) = validate_config(&self.config)?;
        let [nx, ny, nz] = self.config.dimensions;
        let velocity_scale = self.config.spacing_m / self.config.timestep_s;
        let mut residual = 0f64;
        for z in 0..nz {
            for y in 0..ny {
                for (x, expected) in [(0, target[0]), (nx - 1, target[1])] {
                    let start = index(x, y, z, nx, ny);
                    let (rho, velocity) = physical(&self.shifted[start..start + Q])?;
                    let density = rho * self.config.density_kg_m3;
                    let pressure = (rho - 1.) * pressure_scale;
                    if !density.is_finite()
                        || !pressure.is_finite()
                        || velocity.iter().any(|v| !(v * velocity_scale).is_finite())
                    {
                        return Err(Error::Numerical("pressure channel field conversion"));
                    }
                    residual = residual.max((pressure - expected).abs());
                }
            }
        }
        if !residual.is_finite() {
            return Err(Error::Numerical("pressure channel boundary residual"));
        }
        Ok(residual)
    }
    fn interior_mass(&self, g: &[f32]) -> Result<f64> {
        let [nx, _, _] = self.config.dimensions;
        g.as_chunks::<Q>()
            .0
            .iter()
            .enumerate()
            .filter(|(i, _)| i % nx > 0 && i % nx + 1 < nx)
            .try_fold(0., |sum, (_, v)| Ok(sum + physical(v)?.0))
    }
    /// Mass of interior nodes in kg; prescribed boundary nodes are excluded.
    pub fn interior_mass_kg(&self) -> Result<f64> {
        let (_, _, scale) = validate_config(&self.config)?;
        let mass = self.interior_mass(&self.shifted)? * scale;
        if !mass.is_finite() || mass <= 0. {
            return Err(Error::Numerical("pressure channel interior mass"));
        }
        Ok(mass)
    }
    /// Schedules are sampled at the end of each step. Cancellation is a pure,
    /// thread-safe observation; failed or uncommitted trials leave `self` intact.
    pub fn trial_cpu(
        &self,
        schedule: &[PressureSample],
        cancelled: impl Fn() -> bool + Sync,
    ) -> std::result::Result<PressureChannelTrial, Failure> {
        if !self.committed {
            return Err(Failure::new(
                Error::InvalidInput("pressure channel staged state"),
                0,
                None,
            ));
        }
        let cfg = &self.config;
        let count = schedule.len();
        cfg.check_steps(count)
            .map_err(|e| Failure::new(e, 0, None))?;
        let (_, pressure_scale, mass_scale) =
            validate_config(cfg).map_err(|e| Failure::new(e, 0, None))?;
        let end = self
            .steps
            .checked_add(count)
            .filter(|&s| (s as f64 * cfg.timestep_s).is_finite())
            .ok_or_else(|| {
                Failure::new(
                    Error::ResourceLimit("pressure channel step or time"),
                    0,
                    None,
                )
            })?;
        let mut previous_time = self.time_s();
        for offset in 1..=count {
            let next_time = (self.steps + offset) as f64 * cfg.timestep_s;
            if !next_time.is_finite() || next_time <= previous_time {
                return Err(Failure::new(
                    Error::Numerical("pressure channel time cannot advance"),
                    0,
                    None,
                ));
            }
            previous_time = next_time;
        }
        if cancelled() {
            return Err(Failure::new(Error::Cancelled, 0, None));
        }
        let mut targets = Vec::with_capacity(count);
        for sample in schedule {
            let left = sample.inlet_pa / pressure_scale;
            let right = sample.outlet_pa / pressure_scale;
            if !left.is_finite()
                || !right.is_finite()
                || !(-0.1..=0.1).contains(&left)
                || !(-0.1..=0.1).contains(&right)
            {
                return Err(Failure::new(
                    Error::InvalidInput("pressure channel boundary pressure"),
                    0,
                    None,
                ));
            }
            targets.push([left as f32, right as f32]);
        }
        let p = cfg.parameters().map_err(|e| Failure::new(e, 0, None))?;
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .map_err(|_| Failure::new(Error::Unsupported("pressure channel CPU pool"), 0, None))?;
        let initial_mass = self
            .interior_mass(&self.shifted)
            .map_err(|e| Failure::new(e, 0, None))?;
        let mut old = self.shifted.clone();
        let mut next = vec![0f32; old.len()];
        let mut peak = 0f32;
        for (cell, g) in self.shifted.as_chunks::<Q>().0.iter().enumerate() {
            let (_, u) = moments(g).map_err(|e| Failure::new(e, 0, Some(cell)))?;
            peak = peak.max(u.iter().map(|v| v * v).sum());
        }
        let mut exchanges = Vec::with_capacity(count);
        let mut retarget_floor_u2 = None;
        let [nx, ny, nz] = cfg.dimensions;
        for (step, delta) in targets.iter().enumerate() {
            if cancelled() {
                return Err(Failure::new(Error::Cancelled, step, None));
            }
            let result = pool.install(|| {
                next.par_chunks_mut(Q)
                    .enumerate()
                    .try_fold(Totals::default, |mut totals, (cell, out)| {
                        if cell % 4096 == 0 && cancelled() {
                            return Err((None, Error::Cancelled));
                        }
                        let x = cell % nx;
                        let y = (cell / nx) % ny;
                        let z = cell / (nx * ny);
                        if x == 0 || x + 1 == nx {
                            return Ok(totals);
                        }
                        let here = cell * Q;
                        let mut g = [0f32; Q];
                        for q in 0..Q {
                            let [cx, cy, cz] = DIRECTIONS[q];
                            let sy = y as i32 - cy;
                            let blocked = sy < 0 || sy >= ny as i32;
                            let source = if blocked {
                                here + OPPOSITE[q]
                            } else {
                                index(
                                    (x as i32 - cx) as usize,
                                    sy as usize,
                                    z_up(z, cz, nz),
                                    nx,
                                    ny,
                                ) + q
                            };
                            g[q] = old[source];
                            if !blocked && ((x == 1 && cx == 1) || (x + 2 == nx && cx == -1)) {
                                let f = f64::from(old[source]) + f64::from(WEIGHTS[q]);
                                if x == 1 {
                                    totals.left += f;
                                } else {
                                    totals.right += f;
                                }
                            }
                            let dy = y as i32 + cy;
                            if (0..ny as i32).contains(&dy)
                                && ((x == 1 && cx == -1) || (x + 2 == nx && cx == 1))
                            {
                                let f = f64::from(old[here + q]) + f64::from(WEIGHTS[q]);
                                if x == 1 {
                                    totals.left -= f;
                                } else {
                                    totals.right -= f;
                                }
                            }
                        }
                        let (rho, u) = moments(&g).map_err(|e| (Some(cell), e))?;
                        let mut correction_sum = 0f32;
                        let mut compensation = 0f32;
                        for q in 0..Q {
                            out[q] = g[q] - p.omega * (g[q] - eq(q, rho, u));
                            totals.collision += f64::from(out[q]) - f64::from(g[q]);
                            if self.collision_mode == CollisionMode::RestMassCorrection {
                                let y = (out[q] - g[q]) - compensation;
                                let t = correction_sum + y;
                                compensation = (t - correction_sum) - y;
                                correction_sum = t;
                            }
                        }
                        if self.collision_mode == CollisionMode::RestMassCorrection {
                            let before = out[0];
                            out[0] -= correction_sum;
                            totals.collision += f64::from(out[0]) - f64::from(before);
                        }
                        let (_, u) = moments(out).map_err(|e| (Some(cell), e))?;
                        totals.max_u2 = totals.max_u2.max(u.iter().map(|v| v * v).sum());
                        Ok(totals)
                    })
                    .try_reduce(Totals::default, |a, b| Ok(a.add(b)))
            });
            let mut totals = result.map_err(|(cell, e)| Failure::new(e, step, cell))?;
            if count == 1 {
                retarget_floor_u2 = Some(peak.max(totals.max_u2));
            }
            for z in 0..nz {
                if cancelled() {
                    return Err(Failure::new(Error::Cancelled, step, None));
                }
                for y in 0..ny {
                    for (boundary, interior, target) in
                        [(0, 1, delta[0]), (nx - 1, nx - 2, delta[1])]
                    {
                        let at = index(interior, y, z, nx, ny);
                        let mut adjacent = [0f32; Q];
                        adjacent.copy_from_slice(&next[at..at + Q]);
                        let (inner, u) =
                            moments(&adjacent).map_err(|e| Failure::new(e, step, Some(at / Q)))?;
                        let dst = index(boundary, y, z, nx, ny);
                        for q in 0..Q {
                            next[dst + q] = eq(q, target, u) + adjacent[q] - eq(q, inner, u);
                        }
                        let (_, velocity) = moments(&next[dst..dst + Q])
                            .map_err(|e| Failure::new(e, step, Some(dst / Q)))?;
                        totals.max_u2 = totals.max_u2.max(velocity.iter().map(|v| v * v).sum());
                    }
                }
            }
            peak = peak.max(totals.max_u2);
            let inlet = -totals.left * mass_scale;
            let outlet = -totals.right * mass_scale;
            let collision = totals.collision * mass_scale;
            let exchange = StepExchange {
                end_time_s: (self.steps + step + 1) as f64 * cfg.timestep_s,
                inlet_outward_mass_kg: inlet,
                outlet_outward_mass_kg: outlet,
                inlet_outward_nominal_m3_s: inlet / cfg.density_kg_m3 / cfg.timestep_s,
                outlet_outward_nominal_m3_s: outlet / cfg.density_kg_m3 / cfg.timestep_s,
                collision_mass_change_kg: collision,
            };
            if [
                exchange.end_time_s,
                inlet,
                outlet,
                collision,
                exchange.inlet_outward_nominal_m3_s,
                exchange.outlet_outward_nominal_m3_s,
            ]
            .iter()
            .any(|v| !v.is_finite())
            {
                return Err(Failure::new(
                    Error::Numerical("pressure channel exchange"),
                    step,
                    None,
                ));
            }
            exchanges.push(exchange);
            std::mem::swap(&mut old, &mut next);
        }
        if cancelled() {
            return Err(Failure::new(Error::Cancelled, count, None));
        }
        let final_mass = self
            .interior_mass(&old)
            .map_err(|e| Failure::new(e, count, None))?;
        let net = exchanges
            .iter()
            .map(|x| {
                x.inlet_outward_mass_kg + x.outlet_outward_mass_kg - x.collision_mass_change_kg
            })
            .sum::<f64>();
        let residual = (final_mass - initial_mass) * mass_scale + net;
        if !residual.is_finite()
            || !(initial_mass * mass_scale).is_finite()
            || initial_mass * mass_scale <= 0.
            || !(final_mass * mass_scale).is_finite()
        {
            return Err(Failure::new(
                Error::Numerical("pressure channel mass ledger"),
                count,
                None,
            ));
        }
        Ok(PressureChannelTrial {
            retarget_provenance: retarget_floor_u2.map(RetargetProvenance::Cpu),
            state: Self {
                config: cfg.clone(),
                shifted: old,
                steps: end,
                collision_mode: self.collision_mode,
                committed: false,
            },
            diagnostics: ChannelDiagnostics {
                steps: count,
                initial_interior_mass_kg: initial_mass * mass_scale,
                final_interior_mass_kg: final_mass * mass_scale,
                mass_balance_residual_kg: residual,
                maximum_mach: f64::from(peak).sqrt() * 3f64.sqrt(),
                exchanges,
            },
        })
    }
}
