//! Centered D3Q19 research adapter for an explicit immutable fluid/solid mask.
//!
//! All outer faces are periodic. Fluid-to-solid links use stationary halfway
//! bounce-back. Geometry, inlet/outlet pressure, coupling and clinical validity
//! are caller responsibilities; no anatomical accuracy is implied.
use crate::{Acceptance, Config, DIRECTIONS, Diagnostics, OPPOSITE, Q, State, WEIGHTS};
use hemo_core::{Error, Result};
use rayon::prelude::*;
use std::sync::Arc;

#[cfg(feature = "gpu")]
pub mod gpu;
pub mod observe;
pub mod sparse;

/// A trial failure describes progress within this trial, not committed state.
#[derive(Debug, Clone, PartialEq)]
pub struct Failure {
    pub cause: Error,
    pub completed_steps: usize,
    pub failing_cell: Option<usize>,
    /// Present for GPU status flags. A GPU error is localized to a submitted
    /// chunk, not an exact step or cell.
    pub gpu_status: Option<u32>,
}
impl Failure {
    pub(crate) fn new(cause: Error, completed_steps: usize, failing_cell: Option<usize>) -> Self {
        Self {
            cause,
            completed_steps,
            failing_cell,
            gpu_status: None,
        }
    }
}
impl std::fmt::Display for Failure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{} after {} completed steps",
            self.cause, self.completed_steps
        )?;
        if let Some(cell) = self.failing_cell {
            write!(f, " at cell {cell}")?;
        }
        if let Some(status) = self.gpu_status {
            write!(f, " (GPU status {status:#x})")?;
        }
        Ok(())
    }
}
impl std::error::Error for Failure {
    fn source(&self) -> Option<&(dyn std::error::Error + 'static)> {
        Some(&self.cause)
    }
}

/// A validated immutable voxel domain. `1` is fluid and `0` is solid.
#[derive(Clone, Debug)]
pub struct Domain {
    config: Config,
    mask: Arc<[u8]>,
    blocked_links: Option<Arc<[u32]>>,
    fluid_cells: usize,
}
impl Domain {
    pub fn new(config: Config, mask: Vec<u8>) -> Result<Self> {
        let cells = config.cells()?;
        if config.wall_y {
            return Err(Error::InvalidInput("voxel domain requires explicit mask"));
        }
        if mask.len() != cells || mask.iter().any(|&v| v > 1) {
            return Err(Error::InvalidInput("voxel mask shape or value"));
        }
        let fluid_cells = mask.iter().filter(|&&v| v == 1).count();
        if fluid_cells == 0 {
            return Err(Error::InvalidInput("voxel mask has no fluid"));
        }
        Ok(Self {
            config,
            mask: mask.into(),
            blocked_links: None,
            fluid_cells,
        })
    }
    /// Bit `q` blocks the outgoing link in `DIRECTIONS[q]`. Every blocked
    /// fluid-to-fluid link must be present at both ends with opposite bits.
    /// Solid neighbors already bounce back and must not be listed here.
    pub fn new_with_blocked_links(config: Config, mask: Vec<u8>, links: Vec<u32>) -> Result<Self> {
        let mut domain = Self::new(config, mask)?;
        if links.len() != domain.mask.len() {
            return Err(Error::InvalidInput("voxel blocked-link shape"));
        }
        let [nx, ny, nz] = domain.config.dimensions;
        for (i, &bits) in links.iter().enumerate() {
            if bits & !((1u32 << Q) - 2) != 0 || (domain.mask[i] == 0 && bits != 0) {
                return Err(Error::InvalidInput("voxel blocked-link bits"));
            }
            if bits == 0 {
                continue;
            }
            let pos = [i % nx, (i / nx) % ny, i / (nx * ny)];
            for q in 1..Q {
                if bits & (1u32 << q) == 0 {
                    continue;
                }
                let c = DIRECTIONS[q];
                let x = upstream(pos[0], -c[0], nx);
                let y = upstream(pos[1], -c[1], ny);
                let z = upstream(pos[2], -c[2], nz);
                let j = (z * ny + y) * nx + x;
                if domain.mask[j] == 0 || links[j] & (1u32 << OPPOSITE[q]) == 0 {
                    return Err(Error::InvalidInput("voxel blocked-link reciprocity"));
                }
            }
        }
        if links.iter().any(|&bits| bits != 0) {
            domain.blocked_links = Some(links.into());
        }
        Ok(domain)
    }
    /// Outgoing barrier bits, or `None` for the original mask-only domain.
    pub fn blocked_links(&self) -> Option<&[u32]> {
        self.blocked_links.as_deref()
    }
    fn blocked_outgoing(&self, cell: usize, q: usize) -> bool {
        self.blocked_links
            .as_ref()
            .is_some_and(|v| v[cell] & (1u32 << q) != 0)
    }
    pub fn config(&self) -> &Config {
        &self.config
    }
    pub fn mask(&self) -> &[u8] {
        &self.mask
    }
    pub fn fluid_cells(&self) -> usize {
        self.fluid_cells
    }
}

#[derive(Clone, Debug)]
pub struct VoxelState {
    pub(crate) domain: Domain,
    pub(crate) shifted: Vec<f32>,
    pub(crate) steps: usize,
    pub(crate) collision_mode: CollisionMode,
    pub(crate) committed: bool,
}

/// Opt-in correction of collision mass using the rest population.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum CollisionMode {
    Legacy,
    RestMassCorrection,
}

/// A cell's physical values in SI; solids are represented by `None`.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct FluidCell {
    pub density_kg_m3: f64,
    pub velocity_m_s: [f64; 3],
}

#[derive(Debug)]
pub struct VoxelTrial {
    pub(crate) state: VoxelState,
    diagnostics: Diagnostics,
}
impl VoxelTrial {
    /// Immutable solver-generated diagnostics used for acceptance.
    ///
    /// ```compile_fail
    /// use hemo_solver_3d::voxel::VoxelTrial;
    /// fn alter(trial: &mut VoxelTrial) {
    ///     trial.diagnostics().maximum_mach = 0.0;
    /// }
    /// ```
    pub fn diagnostics(&self) -> &Diagnostics {
        &self.diagnostics
    }
    pub fn state(&self) -> &VoxelState {
        &self.state
    }
    pub fn commit(mut self, limits: Acceptance) -> Result<VoxelState> {
        if !limits.maximum_mach.is_finite()
            || !(0. ..=0.15).contains(&limits.maximum_mach)
            || !limits.maximum_relative_mass_drift.is_finite()
            || !(0. ..=0.1).contains(&limits.maximum_relative_mass_drift)
        {
            return Err(Error::InvalidInput("voxel acceptance limits"));
        }
        let drift = (self.diagnostics.final_mass_lattice / self.diagnostics.initial_mass_lattice
            - 1.)
            .abs();
        if self.diagnostics.maximum_mach > limits.maximum_mach
            || drift > limits.maximum_relative_mass_drift
        {
            return Err(Error::Numerical("voxel trial acceptance"));
        }
        self.state.committed = true;
        Ok(self.state)
    }
}

fn weight_offset() -> f32 {
    (WEIGHTS.iter().map(|&w| f64::from(w)).sum::<f64>() - 1.) as f32
}
fn moments(g: &[f32], acc: f32) -> Result<(f32, f32, [f32; 3], f32)> {
    let mut delta = weight_offset();
    let mut m = [0f32; 3];
    for (q, &v) in g.iter().enumerate() {
        if !v.is_finite() {
            return Err(Error::Numerical("voxel nonfinite population"));
        }
        delta += v;
        for (axis, &c) in m.iter_mut().zip(&DIRECTIONS[q]) {
            *axis += v * c as f32;
        }
    }
    let rho = 1. + delta;
    if !rho.is_finite() || !(0.05..4.).contains(&rho) {
        return Err(Error::Numerical("voxel density"));
    }
    let mut u = m.map(|x| x / rho);
    if acc != 0. {
        u[0] += acc * 0.5;
    }
    let speed = u.iter().map(|x| x * x).sum::<f32>();
    if !speed.is_finite() || speed >= 0.25 {
        return Err(Error::Numerical("voxel velocity"));
    }
    Ok((rho, delta, u, speed))
}
fn physical(g: &[f32], acc: f32) -> Result<(f64, [f64; 3])> {
    let mut rho = 0.;
    let mut m = [0.; 3];
    for (q, &v) in g.iter().enumerate() {
        let f = f64::from(v) + f64::from(WEIGHTS[q]);
        if !f.is_finite() {
            return Err(Error::Numerical("voxel nonfinite population"));
        }
        rho += f;
        for (axis, &c) in m.iter_mut().zip(&DIRECTIONS[q]) {
            *axis += f * f64::from(c);
        }
    }
    if !rho.is_finite() || !(0.05..4.).contains(&rho) {
        return Err(Error::Numerical("voxel density"));
    }
    let mut u = m.map(|x| x / rho);
    if acc != 0. {
        u[0] += f64::from(acc) * 0.5;
    }
    Ok((rho, u))
}
fn upstream(x: usize, c: i32, n: usize) -> usize {
    match c {
        1 => {
            if x == 0 {
                n - 1
            } else {
                x - 1
            }
        }
        -1 => {
            if x + 1 == n {
                0
            } else {
                x + 1
            }
        }
        _ => x,
    }
}

impl VoxelState {
    /// Initialize from physical values. Solids must also contain valid values;
    /// they are never interpreted as fluid fields.
    pub fn initialize(domain: Domain, density: &[f64], velocity: &[[f64; 3]]) -> Result<Self> {
        let state = State::initialize(domain.config.clone(), density, velocity)?;
        Self::from_lattice_populations(domain, state.populations().to_vec(), 0)
    }
    /// Import ordinary lattice populations using an exactly reversible shift.
    pub fn from_lattice_populations(
        domain: Domain,
        populations: Vec<f32>,
        steps: usize,
    ) -> Result<Self> {
        if populations.len() != domain.config.cells()? * Q {
            return Err(Error::InvalidInput("voxel state shape"));
        }
        let mut shifted = Vec::with_capacity(populations.len());
        for (i, &f) in populations.iter().enumerate() {
            let g = f - WEIGHTS[i % Q];
            if f64::from(g) + f64::from(WEIGHTS[i % Q]) != f64::from(f) {
                return Err(Error::InvalidInput("voxel initial shift not exact"));
            }
            shifted.push(g);
        }
        Self::from_shifted(domain, shifted, steps)
    }
    /// Restore a complete centered state. This validates shape and values but
    /// not its external provenance or compatibility with another simulation.
    pub fn from_shifted(domain: Domain, shifted: Vec<f32>, steps: usize) -> Result<Self> {
        let p = domain.config.parameters()?;
        if !(steps as f64 * domain.config.timestep_s).is_finite() {
            return Err(Error::InvalidInput("voxel physical time"));
        }
        if shifted.len() != p.cells * Q {
            return Err(Error::InvalidInput("voxel state shape"));
        }
        for (i, g) in shifted.as_chunks::<Q>().0.iter().enumerate() {
            if g.iter().any(|v| !v.is_finite()) {
                return Err(Error::Numerical("voxel nonfinite population"));
            }
            if domain.mask[i] == 1 {
                moments(g, p.acceleration)?;
                physical(g, p.acceleration)?;
            }
        }
        Ok(Self {
            domain,
            shifted,
            steps,
            collision_mode: CollisionMode::Legacy,
            committed: true,
        })
    }
    /// True for initialized, explicitly imported, or accepted states.
    pub fn is_committed(&self) -> bool {
        self.committed
    }
    /// Changing mode does not alter the stored populations. Restoring from
    /// raw populations defaults to legacy and requires explicit reselection.
    pub fn with_collision_mode(mut self, mode: CollisionMode) -> Self {
        self.collision_mode = mode;
        self
    }
    pub fn collision_mode(&self) -> CollisionMode {
        self.collision_mode
    }
    pub fn domain(&self) -> &Domain {
        &self.domain
    }
    pub fn shifted_populations(&self) -> &[f32] {
        &self.shifted
    }
    pub fn steps(&self) -> usize {
        self.steps
    }
    pub fn time_s(&self) -> f64 {
        self.steps as f64 * self.domain.config.timestep_s
    }
    pub fn fields(&self) -> Result<Vec<Option<FluidCell>>> {
        let p = self.domain.config.parameters()?;
        let cfg = &self.domain.config;
        let scale = cfg.spacing_m / cfg.timestep_s;
        self.shifted
            .as_chunks::<Q>()
            .0
            .iter()
            .enumerate()
            .map(|(i, g)| {
                if self.domain.mask[i] == 0 {
                    Ok(None)
                } else {
                    let (rho, u) = physical(g, p.acceleration)?;
                    Ok(Some(FluidCell {
                        density_kg_m3: rho * cfg.density_kg_m3,
                        velocity_m_s: u.map(|x| x * scale),
                    }))
                }
            })
            .collect()
    }
    pub(crate) fn summarize(&self) -> Result<(f64, f64, f32)> {
        let p = self.domain.config.parameters()?;
        let mut mass = 0.;
        let mut departure = 0f64;
        let mut peak = 0f32;
        for (i, g) in self.shifted.as_chunks::<Q>().0.iter().enumerate() {
            if self.domain.mask[i] == 0 {
                continue;
            }
            let (rho, _) = physical(g, p.acceleration)?;
            let (_, _, _, v2) = moments(g, p.acceleration)?;
            mass += rho;
            departure = departure.max((rho - 1.).abs());
            peak = peak.max(v2);
        }
        Ok((mass, departure, peak))
    }
    /// The callback is an observation and must not cause external side effects.
    pub fn trial_cpu(
        &self,
        steps: usize,
        cancelled: impl Fn() -> bool + Sync,
    ) -> std::result::Result<VoxelTrial, Failure> {
        if !self.committed {
            return Err(Failure::new(
                Error::InvalidInput("voxel staged state"),
                0,
                None,
            ));
        }
        let cfg = &self.domain.config;
        cfg.check_steps(steps)
            .map_err(|e| Failure::new(e, 0, None))?;
        let p = cfg.parameters().map_err(|e| Failure::new(e, 0, None))?;
        let final_steps = self
            .steps
            .checked_add(steps)
            .ok_or_else(|| Failure::new(Error::ResourceLimit("voxel step count"), 0, None))?;
        if cancelled() {
            return Err(Failure::new(Error::Cancelled, 0, None));
        }
        let (initial_mass, _, initial_peak) =
            self.summarize().map_err(|e| Failure::new(e, 0, None))?;
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .map_err(|_| Failure::new(Error::Unsupported("voxel CPU thread pool"), 0, None))?;
        let mut old = self.shifted.clone();
        let mut next = vec![0f32; old.len()];
        let mut peak = initial_peak;
        for step in 0..steps {
            if cancelled() {
                return Err(Failure::new(Error::Cancelled, step, None));
            }
            let max = pool.install(|| {
                next.par_chunks_mut(Q)
                    .enumerate()
                    .try_fold(
                        || 0f32,
                        |peak, (idx, out)| {
                            if idx % 4096 == 0 && cancelled() {
                                return Err((None, Error::Cancelled));
                            }
                            if self.domain.mask[idx] == 0 {
                                out.copy_from_slice(&old[idx * Q..(idx + 1) * Q]);
                                return Ok(peak);
                            }
                            let [nx, ny, nz] = cfg.dimensions;
                            let x = idx % nx;
                            let y = (idx / nx) % ny;
                            let z = idx / (nx * ny);
                            let mut g = [0f32; Q];
                            for q in 0..Q {
                                let c = DIRECTIONS[q];
                                let sx = upstream(x, c[0], nx);
                                let sy = upstream(y, c[1], ny);
                                let sz = upstream(z, c[2], nz);
                                let source = (sz * ny + sy) * nx + sx;
                                g[q] = if self.domain.mask[source] == 0
                                    || self.domain.blocked_outgoing(idx, OPPOSITE[q])
                                {
                                    old[idx * Q + OPPOSITE[q]]
                                } else {
                                    old[source * Q + q]
                                };
                            }
                            let (rho, delta, u, speed) =
                                moments(&g, p.acceleration).map_err(|e| (Some(idx), e))?;
                            let mut correction_sum = 0f32;
                            let mut compensation = 0f32;
                            for q in 0..Q {
                                let c = DIRECTIONS[q];
                                let cu =
                                    c[0] as f32 * u[0] + c[1] as f32 * u[1] + c[2] as f32 * u[2];
                                let eq = WEIGHTS[q]
                                    * (delta + rho * (3. * cu + 4.5 * cu * cu - 1.5 * speed));
                                let unforced = g[q] - p.omega * (g[q] - eq);
                                let force = WEIGHTS[q]
                                    * (1. - 0.5 * p.omega)
                                    * rho
                                    * p.acceleration
                                    * (3. * (c[0] as f32 - u[0]) + 9. * cu * c[0] as f32);
                                out[q] = if p.acceleration != 0. {
                                    unforced + force
                                } else {
                                    unforced
                                };
                                if self.collision_mode == CollisionMode::RestMassCorrection {
                                    let y = (out[q] - g[q]) - compensation;
                                    let t = correction_sum + y;
                                    compensation = (t - correction_sum) - y;
                                    correction_sum = t;
                                }
                            }
                            if self.collision_mode == CollisionMode::RestMassCorrection {
                                out[0] -= correction_sum;
                            }
                            let (_, _, _, speed) =
                                moments(out, p.acceleration).map_err(|e| (Some(idx), e))?;
                            Ok(peak.max(speed))
                        },
                    )
                    .try_reduce(|| 0f32, |a, b| Ok(a.max(b)))
            });
            let max = max.map_err(|(cell, e)| Failure::new(e, step, cell))?;
            peak = peak.max(max);
            std::mem::swap(&mut old, &mut next);
        }
        if cancelled() {
            return Err(Failure::new(Error::Cancelled, steps, None));
        }
        let mut state = Self::from_shifted(self.domain.clone(), old, final_steps)
            .map_err(|e| Failure::new(e, steps, None))?
            .with_collision_mode(self.collision_mode);
        state.committed = false;
        let (final_mass, departure, final_peak) = state
            .summarize()
            .map_err(|e| Failure::new(e, steps, None))?;
        Ok(VoxelTrial {
            state,
            diagnostics: Diagnostics {
                steps,
                maximum_mach: f64::from(peak.max(final_peak) * 3.).sqrt(),
                initial_mass_lattice: initial_mass,
                final_mass_lattice: final_mass,
                maximum_density_departure: departure,
            },
        })
    }
}
