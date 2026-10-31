//! Isolated research D3Q19 lattice-BGK flow adapter on a uniform Cartesian grid.
//!
//! SI conversions and low-Mach/rigid-wall limitations are explicit. This is
//! not an anatomical flow, coupled circulation, or clinical prediction API.
use hemo_core::{Error, Result};
use rayon::prelude::*;

#[cfg(feature = "spectral-pressure")]
pub mod periodic_flow;
#[cfg(feature = "spectral-pressure")]
pub mod periodic_pressure;
pub mod pressure_channel;
#[cfg(feature = "tetra-stokes")]
pub mod tetra_ale;
#[cfg(feature = "tetra-stokes")]
pub mod tetra_harmonic;
#[cfg(feature = "tetra-stokes")]
pub mod tetra_p2;
#[cfg(feature = "tetra-stokes")]
mod tetra_sparse;
#[cfg(feature = "tetra-stokes")]
pub mod tetra_stokes;
pub mod voxel;

#[cfg(feature = "gpu")]
pub mod gpu;

pub const Q: usize = 19;
pub const DIRECTIONS: [[i32; 3]; Q] = [
    [0, 0, 0],
    [1, 0, 0],
    [-1, 0, 0],
    [0, 1, 0],
    [0, -1, 0],
    [0, 0, 1],
    [0, 0, -1],
    [1, 1, 0],
    [-1, -1, 0],
    [1, -1, 0],
    [-1, 1, 0],
    [1, 0, 1],
    [-1, 0, -1],
    [1, 0, -1],
    [-1, 0, 1],
    [0, 1, 1],
    [0, -1, -1],
    [0, 1, -1],
    [0, -1, 1],
];
pub const OPPOSITE: [usize; Q] = [
    0, 2, 1, 4, 3, 6, 5, 8, 7, 10, 9, 12, 11, 14, 13, 16, 15, 18, 17,
];
pub const WEIGHTS: [f32; Q] = [
    1. / 3.,
    1. / 18.,
    1. / 18.,
    1. / 18.,
    1. / 18.,
    1. / 18.,
    1. / 18.,
    1. / 36.,
    1. / 36.,
    1. / 36.,
    1. / 36.,
    1. / 36.,
    1. / 36.,
    1. / 36.,
    1. / 36.,
    1. / 36.,
    1. / 36.,
    1. / 36.,
    1. / 36.,
];
pub const MAX_CELLS: usize = 131_072;
pub const MAX_STEPS: usize = 8192;
pub const MAX_UPDATES: usize = 500_000_000;

/// Uniform cubic lattice. `wall_y` selects stationary halfway bounce-back walls;
/// otherwise y is periodic. x and z are always periodic. The x acceleration is
/// spatially and temporally uniform. Pressure is not a solved boundary input.
#[derive(Clone, Debug, PartialEq)]
pub struct Config {
    pub dimensions: [usize; 3],
    pub spacing_m: f64,
    pub timestep_s: f64,
    pub density_kg_m3: f64,
    pub dynamic_viscosity_pa_s: f64,
    pub acceleration_x_m_s2: f64,
    pub wall_y: bool,
}

#[derive(Clone, Copy, Debug)]
pub(crate) struct Parameters {
    pub cells: usize,
    pub omega: f32,
    pub acceleration: f32,
}

impl Config {
    pub(crate) fn parameters(&self) -> Result<Parameters> {
        if self.dimensions.iter().any(|&d| !(3..=512).contains(&d))
            || [
                self.spacing_m,
                self.timestep_s,
                self.density_kg_m3,
                self.dynamic_viscosity_pa_s,
            ]
            .iter()
            .any(|v| !v.is_finite() || *v <= 0.)
            || !self.acceleration_x_m_s2.is_finite()
        {
            return Err(Error::InvalidInput("D3Q19 physical parameters"));
        }
        let cells = self
            .dimensions
            .iter()
            .try_fold(1usize, |v, &d| v.checked_mul(d))
            .filter(|&n| n <= MAX_CELLS)
            .ok_or(Error::ResourceLimit("D3Q19 cells"))?;
        let tau = 0.5
            + 3. * (self.dynamic_viscosity_pa_s / self.density_kg_m3) * self.timestep_s
                / self.spacing_m.powi(2);
        let acceleration = self.acceleration_x_m_s2 * self.timestep_s.powi(2) / self.spacing_m;
        if !tau.is_finite()
            || !(0.5001..=1.5).contains(&tau)
            || !acceleration.is_finite()
            || acceleration.abs() > 0.01
        {
            return Err(Error::InvalidInput("D3Q19 relaxation or acceleration"));
        }
        Ok(Parameters {
            cells,
            omega: (1. / tau) as f32,
            acceleration: acceleration as f32,
        })
    }

    pub fn relaxation_time(&self) -> Result<f64> {
        self.parameters()?;
        Ok(0.5
            + 3. * (self.dynamic_viscosity_pa_s / self.density_kg_m3) * self.timestep_s
                / self.spacing_m.powi(2))
    }

    pub fn cells(&self) -> Result<usize> {
        Ok(self.parameters()?.cells)
    }

    pub(crate) fn check_steps(&self, steps: usize) -> Result<()> {
        let cells = self.parameters()?.cells;
        if steps == 0
            || steps > MAX_STEPS
            || cells.checked_mul(steps).is_none_or(|n| n > MAX_UPDATES)
        {
            return Err(Error::ResourceLimit("D3Q19 update budget"));
        }
        Ok(())
    }
}

/// Immutable committed distribution state. A trial owns separate buffers and
/// cannot alter this state on cancellation or numerical failure.
#[derive(Clone, Debug)]
pub struct State {
    config: Config,
    populations: Vec<f32>,
    steps: usize,
    committed: bool,
}

#[derive(Clone, Copy, Debug)]
pub struct Diagnostics {
    pub steps: usize,
    pub maximum_mach: f64,
    pub initial_mass_lattice: f64,
    pub final_mass_lattice: f64,
    pub maximum_density_departure: f64,
}

/// Trial state is obtained only after all numerical checks succeed.
#[derive(Debug)]
pub struct Trial {
    state: State,
    diagnostics: Diagnostics,
}
impl Trial {
    /// Immutable solver-generated diagnostics used for acceptance.
    ///
    /// ```compile_fail
    /// use hemo_solver_3d::Trial;
    /// fn alter(trial: &mut Trial) {
    ///     trial.diagnostics().maximum_mach = 0.0;
    /// }
    /// ```
    pub fn diagnostics(&self) -> &Diagnostics {
        &self.diagnostics
    }
    pub fn state(&self) -> &State {
        &self.state
    }
    /// The caller supplies explicit conservation and low-Mach acceptance limits.
    /// Inspection of diagnostics precedes commit; failure leaves the original
    /// committed state untouched.
    pub fn commit(mut self, limits: Acceptance) -> Result<State> {
        if !limits.maximum_mach.is_finite()
            || !(0. ..=0.15).contains(&limits.maximum_mach)
            || !limits.maximum_relative_mass_drift.is_finite()
            || !(0. ..=0.1).contains(&limits.maximum_relative_mass_drift)
        {
            return Err(Error::InvalidInput("D3Q19 acceptance limits"));
        }
        let drift = (self.diagnostics.final_mass_lattice / self.diagnostics.initial_mass_lattice
            - 1.)
            .abs();
        if self.diagnostics.maximum_mach > limits.maximum_mach
            || drift > limits.maximum_relative_mass_drift
        {
            return Err(Error::Numerical("D3Q19 trial acceptance"));
        }
        self.state.committed = true;
        Ok(self.state)
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Acceptance {
    pub maximum_mach: f64,
    pub maximum_relative_mass_drift: f64,
}

#[derive(Debug)]
pub struct Fields {
    pub velocity_m_s: Vec<[f64; 3]>,
    pub density_kg_m3: Vec<f64>,
}

fn equilibrium(rho: f32, velocity: [f32; 3], direction: [i32; 3], weight: f32) -> f32 {
    let dot = direction[0] as f32 * velocity[0]
        + direction[1] as f32 * velocity[1]
        + direction[2] as f32 * velocity[2];
    let speed2 = velocity[0] * velocity[0] + velocity[1] * velocity[1] + velocity[2] * velocity[2];
    weight * rho * (1. + 3. * dot + 4.5 * dot * dot - 1.5 * speed2)
}

fn moments(populations: &[f32], acceleration: f32) -> Result<(f32, [f32; 3], f32)> {
    let mut rho = 0f32;
    let mut momentum = [0f32; 3];
    for q in 0..Q {
        let f = populations[q];
        if !f.is_finite() {
            return Err(Error::Numerical("D3Q19 nonfinite population"));
        }
        rho += f;
        for (value, &axis) in momentum.iter_mut().zip(&DIRECTIONS[q]) {
            *value += f * axis as f32;
        }
    }
    if !rho.is_finite() || !(0.05..4.).contains(&rho) {
        return Err(Error::Numerical("D3Q19 density"));
    }
    let velocity = [
        momentum[0] / rho + acceleration * 0.5,
        momentum[1] / rho,
        momentum[2] / rho,
    ];
    let speed2 = velocity.iter().map(|u| u * u).sum::<f32>();
    if !speed2.is_finite() || speed2 >= 0.25 {
        return Err(Error::Numerical("D3Q19 velocity range"));
    }
    Ok((rho, velocity, speed2))
}

impl State {
    /// Explicit relative density and SI velocity at every cell center. Forcing
    /// uses the standard half-force velocity shift at initialization.
    pub fn initialize(
        config: Config,
        relative_density: &[f64],
        velocity_m_s: &[[f64; 3]],
    ) -> Result<Self> {
        let p = config.parameters()?;
        if relative_density.len() != p.cells || velocity_m_s.len() != p.cells {
            return Err(Error::InvalidInput("D3Q19 initialization shape"));
        }
        let scale = config.timestep_s / config.spacing_m;
        let mut populations = Vec::with_capacity(p.cells * Q);
        for (&rho, velocity) in relative_density.iter().zip(velocity_m_s) {
            if !rho.is_finite()
                || !(0.9..=1.1).contains(&rho)
                || velocity.iter().any(|x| !x.is_finite())
            {
                return Err(Error::InvalidInput("D3Q19 initial density or velocity"));
            }
            let physical = velocity.map(|v| (v * scale) as f32);
            let speed2 = physical.iter().map(|u| u * u).sum::<f32>();
            if !speed2.is_finite() || speed2 * 3. > 0.15f32.powi(2) {
                return Err(Error::InvalidInput("D3Q19 initial Mach limit"));
            }
            let shifted = [physical[0] - p.acceleration * 0.5, physical[1], physical[2]];
            for q in 0..Q {
                populations.push(equilibrium(rho as f32, shifted, DIRECTIONS[q], WEIGHTS[q]));
            }
        }
        Self::from_populations(config, populations, 0)
    }

    /// Import a complete state for a declared configuration. The caller must
    /// establish provenance and compatibility; values are validated, not trusted.
    pub fn from_populations(config: Config, populations: Vec<f32>, steps: usize) -> Result<Self> {
        let p = config.parameters()?;
        if populations.len() != p.cells * Q {
            return Err(Error::InvalidInput("D3Q19 state shape"));
        }
        for values in populations.as_chunks::<Q>().0 {
            moments(values, p.acceleration)?;
        }
        Ok(Self {
            config,
            populations,
            steps,
            committed: true,
        })
    }
    /// True for initialized, explicitly imported, or accepted states.
    pub fn is_committed(&self) -> bool {
        self.committed
    }
    pub fn config(&self) -> &Config {
        &self.config
    }
    pub fn populations(&self) -> &[f32] {
        &self.populations
    }
    pub fn steps(&self) -> usize {
        self.steps
    }

    pub fn fields(&self) -> Result<Fields> {
        let p = self.config.parameters()?;
        let scale = self.config.spacing_m / self.config.timestep_s;
        let mut velocity_m_s = Vec::with_capacity(p.cells);
        let mut density_kg_m3 = Vec::with_capacity(p.cells);
        for values in self.populations.as_chunks::<Q>().0 {
            let (rho, v, _) = moments(values, p.acceleration)?;
            velocity_m_s.push(v.map(|x| f64::from(x) * scale));
            density_kg_m3.push(f64::from(rho) * self.config.density_kg_m3);
        }
        Ok(Fields {
            velocity_m_s,
            density_kg_m3,
        })
    }

    pub(crate) fn summarize(&self) -> Result<(f64, f64, f32)> {
        let p = self.config.parameters()?;
        let mut mass = 0.;
        let mut density_departure = 0f64;
        let mut speed2 = 0f32;
        for values in self.populations.as_chunks::<Q>().0 {
            let (rho, _, v2) = moments(values, p.acceleration)?;
            mass += f64::from(rho);
            density_departure = density_departure.max((f64::from(rho) - 1.).abs());
            speed2 = speed2.max(v2);
        }
        Ok((mass, density_departure, speed2))
    }

    /// A bounded, reproducible four-thread CPU trial. `cancelled` must be a
    /// side-effect-free, thread-safe observation and is checked during each step.
    pub fn trial_cpu(&self, steps: usize, cancelled: impl Fn() -> bool + Sync) -> Result<Trial> {
        if !self.committed {
            return Err(Error::InvalidInput("D3Q19 staged state"));
        }
        self.config.check_steps(steps)?;
        let p = self.config.parameters()?;
        let final_steps = self
            .steps
            .checked_add(steps)
            .ok_or(Error::ResourceLimit("D3Q19 step count"))?;
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let (initial_mass, _, initial_speed2) = self.summarize()?;
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .map_err(|_| Error::Unsupported("D3Q19 CPU thread pool"))?;
        let mut old = self.populations.clone();
        let mut next = vec![0f32; old.len()];
        let mut peak_speed2 = initial_speed2;
        for _ in 0..steps {
            if cancelled() {
                return Err(Error::Cancelled);
            }
            let max_speed2 = pool.install(|| {
                next.par_chunks_mut(Q)
                    .enumerate()
                    .try_fold(
                        || 0f32,
                        |peak, (index, output)| {
                            if index % 4096 == 0 && cancelled() {
                                return Err(Error::Cancelled);
                            }
                            let value = step_cell(&self.config, p, &old, index, output)?;
                            Ok::<f32, Error>(peak.max(value))
                        },
                    )
                    .try_reduce(|| 0f32, |a, b| Ok(a.max(b)))
            })?;
            peak_speed2 = peak_speed2.max(max_speed2);
            std::mem::swap(&mut old, &mut next);
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let mut state = Self::from_populations(self.config.clone(), old, final_steps)?;
        state.committed = false;
        let (final_mass, maximum_density_departure, final_speed2) = state.summarize()?;
        peak_speed2 = peak_speed2.max(final_speed2);
        Ok(Trial {
            state,
            diagnostics: Diagnostics {
                steps,
                maximum_mach: f64::from(peak_speed2 * 3.).sqrt(),
                initial_mass_lattice: initial_mass,
                final_mass_lattice: final_mass,
                maximum_density_departure,
            },
        })
    }
}

fn upstream(value: usize, component: i32, length: usize) -> usize {
    match component {
        1 => {
            if value == 0 {
                length - 1
            } else {
                value - 1
            }
        }
        -1 => {
            if value + 1 == length {
                0
            } else {
                value + 1
            }
        }
        _ => value,
    }
}

fn step_cell(
    config: &Config,
    p: Parameters,
    old: &[f32],
    index: usize,
    output: &mut [f32],
) -> Result<f32> {
    let [nx, ny, nz] = config.dimensions;
    let x = index % nx;
    let y = (index / nx) % ny;
    let z = index / (nx * ny);
    let mut streamed = [0f32; Q];
    for q in 0..Q {
        let c = DIRECTIONS[q];
        let blocked = config.wall_y && ((y == 0 && c[1] == 1) || (y + 1 == ny && c[1] == -1));
        let source = if blocked {
            index * Q + OPPOSITE[q]
        } else {
            let sx = upstream(x, c[0], nx);
            let sy = upstream(y, c[1], ny);
            let sz = upstream(z, c[2], nz);
            ((sz * ny + sy) * nx + sx) * Q + q
        };
        streamed[q] = old[source];
    }
    let (rho, u, _) = moments(&streamed, p.acceleration)?;
    for q in 0..Q {
        let c = DIRECTIONS[q];
        let cu = c[0] as f32 * u[0] + c[1] as f32 * u[1] + c[2] as f32 * u[2];
        let force = WEIGHTS[q]
            * (1. - 0.5 * p.omega)
            * rho
            * p.acceleration
            * (3. * (c[0] as f32 - u[0]) + 9. * cu * c[0] as f32);
        output[q] =
            streamed[q] - p.omega * (streamed[q] - equilibrium(rho, u, c, WEIGHTS[q])) + force;
    }
    let (_, _, speed2) = moments(output, p.acceleration)?;
    Ok(speed2)
}
