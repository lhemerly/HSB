use hemo_core::{Error, Result, error::positive};

/// A pure RHS interface. The system specifies the SI meaning of each state.
pub trait OdeSystem: Sync {
    fn dimension(&self) -> usize;
    fn rhs(&self, time_seconds: f64, state: &[f64], derivative: &mut [f64]) -> Result<()>;
}

#[derive(Debug, Clone, Copy)]
pub struct IntegratorOptions {
    pub relative_tolerance: f64,
    pub absolute_tolerance: f64,
    pub initial_step_seconds: f64,
    pub minimum_step_seconds: f64,
    pub maximum_step_seconds: f64,
    pub maximum_attempts: usize,
}

impl Default for IntegratorOptions {
    fn default() -> Self {
        Self {
            relative_tolerance: 1e-6,
            absolute_tolerance: 1e-10,
            initial_step_seconds: 1e-4,
            minimum_step_seconds: 1e-10,
            maximum_step_seconds: 0.01,
            maximum_attempts: 2_000_000,
        }
    }
}

impl IntegratorOptions {
    pub fn validate(&self) -> Result<()> {
        for v in [
            self.relative_tolerance,
            self.absolute_tolerance,
            self.initial_step_seconds,
            self.minimum_step_seconds,
            self.maximum_step_seconds,
        ] {
            positive(v, "integration tolerances and steps must be positive")?;
        }
        if self.minimum_step_seconds > self.initial_step_seconds
            || self.initial_step_seconds > self.maximum_step_seconds
            || self.maximum_attempts == 0
        {
            return Err(Error::InvalidInput(
                "invalid integration step range or budget",
            ));
        }
        Ok(())
    }
}

#[derive(Debug, Clone)]
pub struct Trajectory {
    pub times_seconds: Vec<f64>,
    pub states: Vec<Vec<f64>>,
    pub accepted_steps: usize,
    pub rejected_steps: usize,
}

/// Adaptive RK4 with step doubling and a fifth-order Richardson correction.
/// Every requested output time is an integration boundary, not interpolated.
pub fn solve(
    system: &impl OdeSystem,
    initial: &[f64],
    output_times: &[f64],
    options: IntegratorOptions,
) -> Result<Trajectory> {
    options.validate()?;
    if initial.len() != system.dimension()
        || initial.is_empty()
        || initial.len() > 4096
        || initial.iter().any(|x| !x.is_finite())
    {
        return Err(Error::InvalidInput(
            "initial state does not match finite ODE dimension",
        ));
    }
    if output_times.is_empty()
        || output_times.iter().any(|x| !x.is_finite() || *x < 0.0)
        || output_times.windows(2).any(|w| w[1] <= w[0])
    {
        return Err(Error::InvalidInput(
            "output times must be nonnegative and strictly increasing",
        ));
    }
    if output_times.len().saturating_mul(initial.len()) > 10_000_000 {
        return Err(Error::ResourceLimit("ODE output size"));
    }
    let mut result = Trajectory {
        times_seconds: output_times.to_vec(),
        states: vec![initial.to_vec()],
        accepted_steps: 0,
        rejected_steps: 0,
    };
    let mut state = initial.to_vec();
    let mut time = output_times[0];
    let mut h = options.initial_step_seconds;
    let mut workspace = RkWorkspace::new(initial.len());
    let mut full = vec![0.0; initial.len()];
    let mut half = full.clone();
    let mut refined = full.clone();
    for &target in &output_times[1..] {
        while time < target {
            if result.accepted_steps + result.rejected_steps >= options.maximum_attempts {
                return Err(Error::ResourceLimit("ODE step budget"));
            }
            let step = h.min(target - time);
            if time + step == time {
                return Err(Error::Numerical("ODE step cannot advance time"));
            }
            workspace.step(system, time, &state, step, &mut full)?;
            workspace.step(system, time, &state, step / 2.0, &mut half)?;
            workspace.step(system, time + step / 2.0, &half, step / 2.0, &mut refined)?;
            let mut error: f64 = 0.0;
            for i in 0..state.len() {
                let scale = options.absolute_tolerance
                    + options.relative_tolerance * state[i].abs().max(refined[i].abs());
                error = error.max(((refined[i] - full[i]) / 15.0 / scale).abs());
            }
            if !error.is_finite() {
                return Err(Error::Numerical("nonfinite ODE error estimate"));
            }
            if error <= 1.0 {
                for i in 0..state.len() {
                    state[i] = refined[i] + (refined[i] - full[i]) / 15.0;
                }
                if state.iter().any(|x| !x.is_finite()) {
                    return Err(Error::Numerical("ODE solution overflow"));
                }
                time = if step == target - time {
                    target
                } else {
                    time + step
                };
                result.accepted_steps += 1;
            } else {
                result.rejected_steps += 1;
                if step <= options.minimum_step_seconds {
                    return Err(Error::Numerical(
                        "ODE tolerance cannot be met at minimum step",
                    ));
                }
            }
            let factor = if error == 0.0 {
                5.0
            } else {
                (0.9 * error.powf(-0.2)).clamp(0.1, 5.0)
            };
            h = (step * factor).clamp(options.minimum_step_seconds, options.maximum_step_seconds);
        }
        result.states.push(state.clone());
    }
    Ok(result)
}

struct RkWorkspace {
    k: [Vec<f64>; 4],
    tmp: Vec<f64>,
}
impl RkWorkspace {
    fn new(n: usize) -> Self {
        Self {
            k: std::array::from_fn(|_| vec![0.0; n]),
            tmp: vec![0.0; n],
        }
    }
    fn step(
        &mut self,
        system: &impl OdeSystem,
        time: f64,
        y: &[f64],
        h: f64,
        out: &mut [f64],
    ) -> Result<()> {
        system.rhs(time, y, &mut self.k[0])?;
        for stage in 1..4 {
            let fraction = if stage == 3 { 1.0 } else { 0.5 };
            for (i, value) in self.tmp.iter_mut().enumerate() {
                *value = y[i] + h * fraction * self.k[stage - 1][i];
            }
            system.rhs(time + fraction * h, &self.tmp, &mut self.k[stage])?;
        }
        for i in 0..y.len() {
            out[i] = y[i]
                + h / 6.0 * (self.k[0][i] + 2.0 * self.k[1][i] + 2.0 * self.k[2][i] + self.k[3][i]);
            if !out[i].is_finite() {
                return Err(Error::Numerical("nonfinite RK4 stage"));
            }
        }
        Ok(())
    }
}
