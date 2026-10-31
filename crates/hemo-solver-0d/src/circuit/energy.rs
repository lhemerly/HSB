//! Idealized energy bookkeeping for the closed lumped circuit.
//!
//! This accounts for the implemented compliant pressure laws, resistive links
//! and prescribed elastance activation. It is not a general fluid or cardiac
//! energy model and does not calculate metabolic work or 3D interface power.
use super::{ClosedLoop, Elastance, PressureLaw};
use crate::{IntegratorOptions, OdeSystem, Trajectory, solve};
use hemo_core::{Error, Result, Volume, error::positive};

/// Energy rates use the same adaptive stages as volume and net transfer.
#[derive(Debug, Clone)]
pub struct EnergyTrajectory {
    pub times_seconds: Vec<f64>,
    pub volumes_m3: Vec<Vec<f64>>,
    pub cumulative_transfer_m3: Vec<Vec<f64>>,
    /// Model potential, indexed by compartment, relative to unstressed volume.
    pub stored_energy_j: Vec<Vec<f64>>,
    /// Signed work by prescribed elastance, indexed by compartment.
    pub cumulative_activation_j: Vec<Vec<f64>>,
    /// Resistive pressure-drop dissipation, indexed by connection.
    pub cumulative_dissipation_j: Vec<Vec<f64>>,
    pub energy_pressure_scale_pa: f64,
    pub accepted_steps: usize,
    pub rejected_steps: usize,
}

fn elastance_rate(e: &Elastance, t: f64) -> f64 {
    let phase = (t / e.period.value - e.phase).rem_euclid(1.0);
    if phase >= e.active_fraction || e.maximum_pa_per_m3 == e.minimum_pa_per_m3 {
        return 0.0;
    }
    (e.maximum_pa_per_m3 - e.minimum_pa_per_m3)
        * (std::f64::consts::PI / (e.active_fraction * e.period.value))
        * (2.0 * std::f64::consts::PI * phase / e.active_fraction).sin()
}

struct EnergySystem<'a> {
    circuit: &'a ClosedLoop,
    pressure_scale_pa: f64,
}
impl OdeSystem for EnergySystem<'_> {
    fn dimension(&self) -> usize {
        2 * (self.circuit.compartments().len() + self.circuit.connections().len())
    }
    fn rhs(&self, time: f64, state: &[f64], derivative: &mut [f64]) -> Result<()> {
        if state.len() != self.dimension() || derivative.len() != self.dimension() {
            return Err(Error::InvalidInput("circuit energy dimension"));
        }
        let n = self.circuit.compartments().len();
        let m = self.circuit.connections().len();
        let pressures = self.circuit.pressures_pa(time, &state[..n])?;
        derivative.fill(0.0);
        for (i, link) in self.circuit.connections().iter().enumerate() {
            let delta = pressures[link.from] - pressures[link.to];
            let flow = link.flow_m3_s(pressures[link.from], pressures[link.to]);
            let dissipation = delta * flow;
            let scaled = dissipation / self.pressure_scale_pa;
            if !flow.is_finite()
                || !dissipation.is_finite()
                || dissipation < 0.0
                || !scaled.is_finite()
            {
                return Err(Error::Numerical("circuit energy connection"));
            }
            derivative[link.from] -= flow;
            derivative[link.to] += flow;
            derivative[n + i] = flow;
            derivative[n + m + i] = scaled;
        }
        for (i, c) in self.circuit.compartments().iter().enumerate() {
            let rate = match c.pressure_law {
                PressureLaw::Chamber { elastance } => Some(elastance_rate(&elastance, time)),
                PressureLaw::AsymmetricChamber { elastance } => Some(elastance.rate(time)),
                _ => None,
            };
            if let Some(rate) = rate {
                let stressed = state[i] - c.unstressed_volume.value;
                let power = 0.5 * rate * stressed * stressed;
                let scaled = power / self.pressure_scale_pa;
                if !power.is_finite() || !scaled.is_finite() {
                    return Err(Error::Numerical("circuit activation power"));
                }
                derivative[n + 2 * m + i] = scaled;
            }
        }
        Ok(())
    }
}

impl ClosedLoop {
    /// Evaluate the implemented pressure-law potential relative to unstressed
    /// volume. Vascular reference pressure contributes a linear term.
    pub fn stored_energy_j(&self, time: f64, volumes_m3: &[f64]) -> Result<Vec<f64>> {
        if !time.is_finite()
            || volumes_m3.len() != self.compartments().len()
            || volumes_m3.iter().any(|v| !v.is_finite())
        {
            return Err(Error::InvalidInput("circuit energy query"));
        }
        self.compartments()
            .iter()
            .zip(volumes_m3)
            .map(|(c, &v)| {
                let s = v - c.unstressed_volume.value;
                let u = match c.pressure_law {
                    PressureLaw::Vascular {
                        compliance,
                        reference_pressure,
                    } => reference_pressure.value * s + 0.5 * s * s / compliance.si(),
                    PressureLaw::Chamber { elastance } => 0.5 * elastance.at(time) * s * s,
                    PressureLaw::AsymmetricChamber { elastance } => {
                        0.5 * elastance.at(time) * s * s
                    }
                };
                if u.is_finite() {
                    Ok(u)
                } else {
                    Err(Error::Numerical("circuit stored energy"))
                }
            })
            .collect()
    }

    /// Integrate the closed circuit's idealized energy terms. Energy states are
    /// scaled by `energy_pressure_scale_pa`, so the absolute energy tolerance
    /// is `options.absolute_tolerance * energy_pressure_scale_pa` joules.
    /// Cumulative quantities start at zero at the first requested time.
    pub fn simulate_with_energy(
        &self,
        initial_volumes: &[Volume],
        times_seconds: &[f64],
        options: IntegratorOptions,
        energy_pressure_scale_pa: f64,
    ) -> Result<EnergyTrajectory> {
        positive(
            energy_pressure_scale_pa,
            "energy pressure scale must be finite and positive",
        )?;
        if initial_volumes.len() != self.compartments().len() {
            return Err(Error::InvalidInput("initial circuit volume dimension"));
        }
        for v in initial_volumes {
            positive(v.value, "initial compartment volume must be positive")?;
        }
        let n = self.compartments().len();
        let m = self.connections().len();
        let mut initial: Vec<_> = initial_volumes.iter().map(|v| v.value).collect();
        initial.resize(2 * (n + m), 0.0);
        let trajectory = solve(
            &EnergySystem {
                circuit: self,
                pressure_scale_pa: energy_pressure_scale_pa,
            },
            &initial,
            times_seconds,
            options,
        )?;
        self.energy_trajectory(trajectory, energy_pressure_scale_pa)
    }

    /// Limit the duration of each local accumulation before restarting the
    /// adaptive solve. Volume and time carry across windows; net transfer and
    /// energy increments are compensated-summed. The original `maximum_attempts`
    /// applies to the entire call, including all windows. Output times remain
    /// exact integration boundaries. This does not guarantee any error bound.
    pub fn simulate_with_windowed_energy(
        &self,
        initial_volumes: &[Volume],
        times_seconds: &[f64],
        options: IntegratorOptions,
        energy_pressure_scale_pa: f64,
        window_seconds: f64,
    ) -> Result<EnergyTrajectory> {
        positive(
            energy_pressure_scale_pa,
            "energy pressure scale must be finite and positive",
        )?;
        positive(
            window_seconds,
            "energy accumulation window must be finite and positive",
        )?;
        options.validate()?;
        let n = self.compartments().len();
        let m = self.connections().len();
        let dim = 2 * (n + m);
        if initial_volumes.len() != n
            || times_seconds.is_empty()
            || times_seconds.iter().any(|v| !v.is_finite() || *v < 0.0)
            || times_seconds.windows(2).any(|w| w[1] <= w[0])
        {
            return Err(Error::InvalidInput("windowed circuit energy inputs"));
        }
        if times_seconds.len().saturating_mul(dim) > 10_000_000 {
            return Err(Error::ResourceLimit("ODE output size"));
        }
        for v in initial_volumes {
            positive(v.value, "initial compartment volume must be positive")?;
        }
        let mut state: Vec<_> = initial_volumes.iter().map(|v| v.value).collect();
        state.resize(dim, 0.0);
        let mut totals = vec![0.0; dim - n];
        let mut compensation = totals.clone();
        let mut result = Trajectory {
            times_seconds: times_seconds.to_vec(),
            states: vec![state.clone()],
            accepted_steps: 0,
            rejected_steps: 0,
        };
        let system = EnergySystem {
            circuit: self,
            pressure_scale_pa: energy_pressure_scale_pa,
        };
        let mut now = times_seconds[0];
        for &target in &times_seconds[1..] {
            while now < target {
                let next = (now + window_seconds).min(target);
                if !next.is_finite() || next <= now {
                    return Err(Error::Numerical("energy window cannot advance time"));
                }
                let used = result
                    .accepted_steps
                    .checked_add(result.rejected_steps)
                    .ok_or(Error::ResourceLimit("ODE step budget"))?;
                let remaining = options
                    .maximum_attempts
                    .checked_sub(used)
                    .filter(|v| *v > 0)
                    .ok_or(Error::ResourceLimit("ODE step budget"))?;
                state[n..].fill(0.0);
                let local = solve(
                    &system,
                    &state,
                    &[now, next],
                    IntegratorOptions {
                        maximum_attempts: remaining,
                        ..options
                    },
                )?;
                result.accepted_steps += local.accepted_steps;
                result.rejected_steps += local.rejected_steps;
                state = local
                    .states
                    .last()
                    .ok_or(Error::Numerical("missing energy window state"))?
                    .clone();
                for ((total, correction), &increment) in
                    totals.iter_mut().zip(&mut compensation).zip(&state[n..])
                {
                    let y = increment - *correction;
                    let updated = *total + y;
                    *correction = (updated - *total) - y;
                    *total = updated;
                    if !updated.is_finite() {
                        return Err(Error::Numerical("circuit accumulated energy overflow"));
                    }
                }
                now = next;
            }
            state[n..].copy_from_slice(&totals);
            result.states.push(state.clone());
        }
        self.energy_trajectory(result, energy_pressure_scale_pa)
    }

    fn energy_trajectory(
        &self,
        trajectory: Trajectory,
        energy_pressure_scale_pa: f64,
    ) -> Result<EnergyTrajectory> {
        let n = self.compartments().len();
        let m = self.connections().len();
        let count = trajectory.states.len();
        let mut volumes_m3 = Vec::with_capacity(count);
        let mut cumulative_transfer_m3 = Vec::with_capacity(count);
        let mut stored_energy_j = Vec::with_capacity(count);
        let mut cumulative_activation_j = Vec::with_capacity(count);
        let mut cumulative_dissipation_j = Vec::with_capacity(count);
        for (&time, state) in trajectory
            .times_seconds
            .iter()
            .zip(trajectory.states.iter())
        {
            let volumes = state[..n].to_vec();
            if volumes.iter().any(|v| *v <= 0.0) {
                return Err(Error::Numerical("nonpositive compartment volume"));
            }
            let dissipation: Vec<_> = state[n + m..n + 2 * m]
                .iter()
                .map(|v| v * energy_pressure_scale_pa)
                .collect();
            let activation: Vec<_> = state[n + 2 * m..]
                .iter()
                .map(|v| v * energy_pressure_scale_pa)
                .collect();
            if dissipation
                .iter()
                .chain(&activation)
                .any(|v| !v.is_finite())
            {
                return Err(Error::Numerical("circuit energy output"));
            }
            stored_energy_j.push(self.stored_energy_j(time, &volumes)?);
            volumes_m3.push(volumes);
            cumulative_transfer_m3.push(state[n..n + m].to_vec());
            cumulative_dissipation_j.push(dissipation);
            cumulative_activation_j.push(activation);
        }
        Ok(EnergyTrajectory {
            times_seconds: trajectory.times_seconds,
            volumes_m3,
            cumulative_transfer_m3,
            stored_energy_j,
            cumulative_activation_j,
            cumulative_dissipation_j,
            energy_pressure_scale_pa,
            accepted_steps: trajectory.accepted_steps,
            rejected_steps: trajectory.rejected_steps,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use hemo_core::{Time, uom::si::time::second};
    #[test]
    fn elastance_rate_matches_finite_difference() {
        let e = Elastance {
            minimum_pa_per_m3: 1e7,
            maximum_pa_per_m3: 1e9,
            period: Time::new::<second>(0.8),
            active_fraction: 0.4,
            phase: 0.1,
        };
        for t in [0.12, 0.2, 0.28, 0.6, 0.92] {
            let h = 1e-7;
            let numerical = (e.at(t + h) - e.at(t - h)) / (2.0 * h);
            assert!((numerical - elastance_rate(&e, t)).abs() < 10.0);
        }
        for t in [0.08, 0.4, 0.88] {
            assert!(elastance_rate(&e, t).abs() < 1e-4);
        }
    }
}
