//! Experimental CPU D3Q19 state over compact fluid cells of a dense mask.
//! Periodic wrapping and halfway bounce-back match the parent voxel adapter;
//! anatomical port conditions and physiological validation are not provided. Population order follows ascending dense fluid-cell indices.
use super::{CollisionMode, Failure, FluidCell, VoxelState, moments, physical, upstream};
use crate::{Acceptance, Config, DIRECTIONS, Diagnostics, OPPOSITE, Q, WEIGHTS};
use hemo_core::{Error, Result};
use rayon::prelude::*;
use std::sync::Arc;

#[cfg(feature = "gpu")]
pub mod gpu;
pub mod pressure;

pub const MAX_BOUNDING_CELLS: usize = 10_000_000;
pub const MAX_FLUID_CELLS: usize = 500_000;
pub const MAX_FLUID_UPDATES: usize = 500_000_000;
const MAX_STEPS: usize = 8192;

#[derive(Debug)]
struct Topology {
    config: Config,
    dense_indices: Vec<u32>,
    /// Compact population index from which each destination population pulls.
    sources: Vec<u32>,
    omega: f32,
    acceleration: f32,
}
#[derive(Clone, Debug)]
pub struct SparseDomain {
    inner: Arc<Topology>,
}

fn parameters(cfg: &Config) -> Result<(usize, f32, f32)> {
    if cfg.wall_y
        || cfg.dimensions.iter().any(|&d| !(3..=512).contains(&d))
        || [
            cfg.spacing_m,
            cfg.timestep_s,
            cfg.density_kg_m3,
            cfg.dynamic_viscosity_pa_s,
        ]
        .iter()
        .any(|x| !x.is_finite() || *x <= 0.)
        || !cfg.acceleration_x_m_s2.is_finite()
    {
        return Err(Error::InvalidInput("sparse voxel physical parameters"));
    }
    let n = cfg
        .dimensions
        .iter()
        .try_fold(1usize, |n, &d| n.checked_mul(d))
        .filter(|&n| n <= MAX_BOUNDING_CELLS)
        .ok_or(Error::ResourceLimit("sparse voxel bounding cells"))?;
    let tau = 0.5
        + 3. * (cfg.dynamic_viscosity_pa_s / cfg.density_kg_m3) * cfg.timestep_s
            / cfg.spacing_m.powi(2);
    let acceleration = cfg.acceleration_x_m_s2 * cfg.timestep_s.powi(2) / cfg.spacing_m;
    if !tau.is_finite()
        || !(0.5001..=1.5).contains(&tau)
        || !acceleration.is_finite()
        || acceleration.abs() > 0.01
    {
        return Err(Error::InvalidInput(
            "sparse voxel relaxation or acceleration",
        ));
    }
    Ok((n, (1. / tau) as f32, acceleration as f32))
}
fn neighbor(i: usize, c: [i32; 3], dims: [usize; 3]) -> usize {
    let [nx, ny, nz] = dims;
    let x = i % nx;
    let y = i / nx % ny;
    let z = i / (nx * ny);
    (upstream(z, c[2], nz) * ny + upstream(y, c[1], ny)) * nx + upstream(x, c[0], nx)
}
impl SparseDomain {
    /// The optional dense barrier array uses the parent adapter's outgoing
    /// direction bits and must be reciprocal across fluid links. The callback
    /// must be side-effect-free; failed construction returns no domain.
    pub fn new(
        config: Config,
        mask: &[u8],
        barriers: Option<&[u32]>,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let (n, omega, acceleration) = parameters(&config)?;
        if mask.len() != n || mask.iter().any(|&v| v > 1) || barriers.is_some_and(|b| b.len() != n)
        {
            return Err(Error::InvalidInput("sparse voxel mask or barriers"));
        }
        let mut index = vec![u32::MAX; n];
        let mut dense_indices = Vec::new();
        for (i, &fluid) in mask.iter().enumerate() {
            if i & 4095 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            let bits = barriers.map_or(0, |b| b[i]);
            if bits & !((1u32 << Q) - 2) != 0 || (fluid == 0 && bits != 0) {
                return Err(Error::InvalidInput("sparse voxel barrier bits"));
            }
            if fluid == 1 {
                if dense_indices.len() >= MAX_FLUID_CELLS {
                    return Err(Error::ResourceLimit("sparse voxel fluid cells"));
                }
                index[i] = dense_indices.len() as u32;
                dense_indices.push(i as u32);
            }
        }
        if dense_indices.is_empty() {
            return Err(Error::InvalidInput("sparse voxel has no fluid"));
        }
        if let Some(bits) = barriers {
            for (k, &raw) in dense_indices.iter().enumerate() {
                if k & 4095 == 0 && cancelled() {
                    return Err(Error::Cancelled);
                }
                let i = raw as usize;
                for q in 1..Q {
                    if bits[i] & (1 << q) == 0 {
                        continue;
                    }
                    let j = neighbor(i, DIRECTIONS[OPPOSITE[q]], config.dimensions);
                    if mask[j] == 0 || bits[j] & (1 << OPPOSITE[q]) == 0 {
                        return Err(Error::InvalidInput("sparse voxel barrier reciprocity"));
                    }
                }
            }
        }
        let capacity = dense_indices
            .len()
            .checked_mul(Q)
            .filter(|&v| v <= u32::MAX as usize)
            .ok_or(Error::ResourceLimit("sparse voxel population indices"))?;
        let mut sources = Vec::with_capacity(capacity);
        for (k, &raw) in dense_indices.iter().enumerate() {
            if k & 4095 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            let i = raw as usize;
            let bits = barriers.map_or(0, |b| b[i]);
            for q in 0..Q {
                let j = neighbor(i, DIRECTIONS[q], config.dimensions);
                let source = if mask[j] == 0 || bits & (1 << OPPOSITE[q]) != 0 {
                    k * Q + OPPOSITE[q]
                } else {
                    index[j] as usize * Q + q
                };
                sources.push(source as u32);
            }
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(Self {
            inner: Arc::new(Topology {
                config,
                dense_indices,
                sources,
                omega,
                acceleration,
            }),
        })
    }
    pub fn config(&self) -> &Config {
        &self.inner.config
    }
    pub fn dense_indices(&self) -> &[u32] {
        &self.inner.dense_indices
    }
    pub fn pull_sources(&self) -> &[u32] {
        &self.inner.sources
    }
    pub fn fluid_cells(&self) -> usize {
        self.inner.dense_indices.len()
    }
}
#[derive(Clone, Debug)]
pub struct SparseState {
    domain: SparseDomain,
    shifted: Vec<f32>,
    steps: usize,
    mode: CollisionMode,
    committed: bool,
}
impl SparseState {
    /// All compact centered populations are zero; this is a closed static-mask
    /// starting state, not a measured anatomical flow or pressure profile.
    pub fn at_rest(domain: SparseDomain) -> Result<Self> {
        let n = domain.fluid_cells() * Q;
        Self::from_shifted(domain, vec![0.; n], 0)
    }
    pub fn from_shifted(domain: SparseDomain, shifted: Vec<f32>, steps: usize) -> Result<Self> {
        if shifted.len() != domain.fluid_cells() * Q
            || !(steps as f64 * domain.config().timestep_s).is_finite()
        {
            return Err(Error::InvalidInput("sparse voxel state shape or time"));
        }
        for values in shifted.chunks_exact(Q) {
            moments(values, domain.inner.acceleration)?;
            physical(values, domain.inner.acceleration)?;
        }
        Ok(Self {
            domain,
            shifted,
            steps,
            mode: CollisionMode::Legacy,
            committed: true,
        })
    }
    /// True for initialized, explicitly imported, or accepted states.
    pub fn is_committed(&self) -> bool {
        self.committed
    }
    /// Convert an existing dense committed state; no interpolation is involved.
    pub fn from_dense(state: &VoxelState, cancelled: impl Fn() -> bool) -> Result<Self> {
        if !state.is_committed() {
            return Err(Error::InvalidInput("dense voxel staged state"));
        }
        let domain = SparseDomain::new(
            state.domain().config().clone(),
            &state.domain().mask,
            state.domain().blocked_links(),
            &cancelled,
        )?;
        let mut g = Vec::with_capacity(domain.fluid_cells() * Q);
        for (k, &i) in domain.dense_indices().iter().enumerate() {
            if k & 4095 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            g.extend_from_slice(&state.shifted_populations()[i as usize * Q..(i as usize + 1) * Q]);
        }
        let mut result = Self::from_shifted(domain, g, state.steps())?;
        result.mode = state.collision_mode();
        Ok(result)
    }
    pub fn with_collision_mode(mut self, mode: CollisionMode) -> Self {
        self.mode = mode;
        self
    }
    pub fn collision_mode(&self) -> CollisionMode {
        self.mode
    }
    pub fn domain(&self) -> &SparseDomain {
        &self.domain
    }
    pub fn shifted_populations(&self) -> &[f32] {
        &self.shifted
    }
    pub fn steps(&self) -> usize {
        self.steps
    }
    pub fn time_s(&self) -> f64 {
        self.steps as f64 * self.domain.config().timestep_s
    }
    pub fn fields(&self) -> Result<Vec<FluidCell>> {
        let cfg = self.domain.config();
        let scale = cfg.spacing_m / cfg.timestep_s;
        self.shifted
            .chunks_exact(Q)
            .map(|g| {
                let (rho, u) = physical(g, self.domain.inner.acceleration)?;
                Ok(FluidCell {
                    density_kg_m3: rho * cfg.density_kg_m3,
                    velocity_m_s: u.map(|v| v * scale),
                })
            })
            .collect()
    }
    fn summarize(&self) -> Result<(f64, f64, f32)> {
        let mut mass = 0.;
        let mut departure = 0f64;
        let mut peak = 0f32;
        for g in self.shifted.chunks_exact(Q) {
            let (rho, _) = physical(g, self.domain.inner.acceleration)?;
            let (_, _, _, speed) = moments(g, self.domain.inner.acceleration)?;
            mass += rho;
            departure = departure.max((rho - 1.).abs());
            peak = peak.max(speed);
        }
        Ok((mass, departure, peak))
    }
    /// Trial uses separate buffers and leaves the committed state untouched.
    pub fn trial_cpu(
        &self,
        steps: usize,
        cancelled: impl Fn() -> bool + Sync,
    ) -> std::result::Result<SparseTrial, Failure> {
        if !self.committed {
            return Err(Failure::new(
                Error::InvalidInput("sparse voxel staged state"),
                0,
                None,
            ));
        }
        if steps == 0
            || steps > MAX_STEPS
            || self
                .domain
                .fluid_cells()
                .checked_mul(steps)
                .is_none_or(|n| n > MAX_FLUID_UPDATES)
        {
            return Err(Failure::new(
                Error::ResourceLimit("sparse voxel update budget"),
                0,
                None,
            ));
        }
        let final_steps = self
            .steps
            .checked_add(steps)
            .ok_or_else(|| Failure::new(Error::ResourceLimit("sparse voxel steps"), 0, None))?;
        if !(final_steps as f64 * self.domain.config().timestep_s).is_finite() {
            return Err(Failure::new(
                Error::InvalidInput("sparse voxel physical time"),
                0,
                None,
            ));
        }
        if cancelled() {
            return Err(Failure::new(Error::Cancelled, 0, None));
        }
        let (initial_mass, _, initial_peak) =
            self.summarize().map_err(|e| Failure::new(e, 0, None))?;
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .map_err(|_| {
                Failure::new(Error::Unsupported("sparse voxel CPU thread pool"), 0, None)
            })?;
        let mut old = self.shifted.clone();
        let mut next = vec![0f32; old.len()];
        let mut peak = initial_peak;
        let a = self.domain.inner.acceleration;
        let omega = self.domain.inner.omega;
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
                            if idx & 4095 == 0 && cancelled() {
                                return Err((None, Error::Cancelled));
                            }
                            let dense = Some(self.domain.inner.dense_indices[idx] as usize);
                            let mut g = [0f32; Q];
                            for q in 0..Q {
                                g[q] = old[self.domain.inner.sources[idx * Q + q] as usize];
                            }
                            let (rho, delta, u, speed) = moments(&g, a).map_err(|e| (dense, e))?;
                            let mut sum = 0f32;
                            let mut compensation = 0f32;
                            for q in 0..Q {
                                let c = DIRECTIONS[q];
                                let cu =
                                    c[0] as f32 * u[0] + c[1] as f32 * u[1] + c[2] as f32 * u[2];
                                let eq = WEIGHTS[q]
                                    * (delta + rho * (3. * cu + 4.5 * cu * cu - 1.5 * speed));
                                let unforced = g[q] - omega * (g[q] - eq);
                                let force = WEIGHTS[q]
                                    * (1. - 0.5 * omega)
                                    * rho
                                    * a
                                    * (3. * (c[0] as f32 - u[0]) + 9. * cu * c[0] as f32);
                                out[q] = if a != 0. { unforced + force } else { unforced };
                                if self.mode == CollisionMode::RestMassCorrection {
                                    let y = (out[q] - g[q]) - compensation;
                                    let t = sum + y;
                                    compensation = (t - sum) - y;
                                    sum = t;
                                }
                            }
                            if self.mode == CollisionMode::RestMassCorrection {
                                out[0] -= sum;
                            }
                            let (_, _, _, after) = moments(out, a).map_err(|e| (dense, e))?;
                            Ok(peak.max(after))
                        },
                    )
                    .try_reduce(|| 0f32, |a, b| Ok(a.max(b)))
            });
            peak = peak.max(max.map_err(|(cell, e)| Failure::new(e, step, cell))?);
            std::mem::swap(&mut old, &mut next);
        }
        if cancelled() {
            return Err(Failure::new(Error::Cancelled, steps, None));
        }
        let mut state = Self::from_shifted(self.domain.clone(), old, final_steps)
            .map_err(|e| Failure::new(e, steps, None))?
            .with_collision_mode(self.mode);
        state.committed = false;
        let (final_mass, departure, final_peak) = state
            .summarize()
            .map_err(|e| Failure::new(e, steps, None))?;
        Ok(SparseTrial {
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
#[derive(Debug)]
pub struct SparseTrial {
    state: SparseState,
    diagnostics: Diagnostics,
}
impl SparseTrial {
    /// Immutable solver-generated diagnostics used for acceptance.
    ///
    /// ```compile_fail
    /// use hemo_solver_3d::voxel::sparse::SparseTrial;
    /// fn alter(trial: &mut SparseTrial) {
    ///     trial.diagnostics().maximum_mach = 0.0;
    /// }
    /// ```
    pub fn diagnostics(&self) -> &Diagnostics {
        &self.diagnostics
    }
    pub fn state(&self) -> &SparseState {
        &self.state
    }
    pub fn commit(mut self, limits: Acceptance) -> Result<SparseState> {
        if !limits.maximum_mach.is_finite()
            || !(0. ..=0.15).contains(&limits.maximum_mach)
            || !limits.maximum_relative_mass_drift.is_finite()
            || !(0. ..=0.1).contains(&limits.maximum_relative_mass_drift)
        {
            return Err(Error::InvalidInput("sparse voxel acceptance limits"));
        }
        let drift = (self.diagnostics.final_mass_lattice / self.diagnostics.initial_mass_lattice
            - 1.)
            .abs();
        if self.diagnostics.maximum_mach > limits.maximum_mach
            || drift > limits.maximum_relative_mass_drift
        {
            return Err(Error::Numerical("sparse voxel trial acceptance"));
        }
        self.state.committed = true;
        Ok(self.state)
    }
}
