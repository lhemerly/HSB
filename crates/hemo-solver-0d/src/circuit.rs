//! Closed-loop volume-conserving chamber/vascular graph. Each edge transfers
//! exactly the same volume out of its source and into its destination.
use crate::{IntegratorOptions, OdeSystem, Trajectory, solve};
use hemo_core::{
    Error, Pressure, Result, Time, Volume,
    boundary::{Compliance, Resistance},
    error::positive,
};
use rayon::prelude::*;

#[derive(Debug, Clone, Copy)]
pub struct Elastance {
    pub minimum_pa_per_m3: f64,
    pub maximum_pa_per_m3: f64,
    pub period: Time,
    /// Fraction of the cycle during which the chamber contracts and relaxes.
    pub active_fraction: f64,
    pub phase: f64,
}

impl Elastance {
    pub fn validate(&self) -> Result<()> {
        positive(self.minimum_pa_per_m3, "minimum elastance must be positive")?;
        positive(self.maximum_pa_per_m3, "maximum elastance must be positive")?;
        positive(self.period.value, "cardiac period must be positive")?;
        if self.maximum_pa_per_m3 < self.minimum_pa_per_m3
            || !self.active_fraction.is_finite()
            || self.active_fraction <= 0.0
            || self.active_fraction >= 1.0
            || !self.phase.is_finite()
            || !(0.0..1.0).contains(&self.phase)
        {
            return Err(Error::InvalidInput(
                "invalid elastance activation parameters",
            ));
        }
        Ok(())
    }
    pub fn at(&self, time_seconds: f64) -> f64 {
        let phase = (time_seconds / self.period.value - self.phase).rem_euclid(1.0);
        let activation = if phase < self.active_fraction {
            (std::f64::consts::PI * phase / self.active_fraction)
                .sin()
                .powi(2)
        } else {
            0.0
        };
        self.minimum_pa_per_m3 + (self.maximum_pa_per_m3 - self.minimum_pa_per_m3) * activation
    }
}

#[derive(Debug, Clone, Copy)]
pub enum PressureLaw {
    Vascular {
        compliance: Compliance,
        reference_pressure: Pressure,
    },
    Chamber {
        elastance: Elastance,
    },
}

#[derive(Debug, Clone, Copy)]
pub struct Compartment {
    pub unstressed_volume: Volume,
    pub pressure_law: PressureLaw,
}

impl Compartment {
    pub fn pressure_pa(&self, time_seconds: f64, volume_m3: f64) -> f64 {
        let stressed = volume_m3 - self.unstressed_volume.value;
        match self.pressure_law {
            PressureLaw::Vascular {
                compliance,
                reference_pressure,
            } => reference_pressure.value + stressed / compliance.si(),
            PressureLaw::Chamber { elastance } => elastance.at(time_seconds) * stressed,
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct Connection {
    pub from: usize,
    pub to: usize,
    pub forward_resistance: Resistance,
    /// Same as forward for vascular resistors; much higher for a leaky valve.
    pub reverse_resistance: Resistance,
}

impl Connection {
    pub fn flow_m3_s(&self, from_pressure_pa: f64, to_pressure_pa: f64) -> f64 {
        let delta = from_pressure_pa - to_pressure_pa;
        delta
            / if delta >= 0.0 {
                self.forward_resistance.si()
            } else {
                self.reverse_resistance.si()
            }
    }
}

#[derive(Debug, Clone)]
pub struct ClosedLoop {
    compartments: Vec<Compartment>,
    connections: Vec<Connection>,
}

impl ClosedLoop {
    pub fn new(compartments: Vec<Compartment>, connections: Vec<Connection>) -> Result<Self> {
        if !(2..=128).contains(&compartments.len())
            || connections.is_empty()
            || connections.len() > 1024
        {
            return Err(Error::InvalidInput("invalid circuit size"));
        }
        for compartment in &compartments {
            hemo_core::error::nonnegative(
                compartment.unstressed_volume.value,
                "unstressed volume must be nonnegative",
            )?;
            match compartment.pressure_law {
                PressureLaw::Chamber { elastance } => elastance.validate()?,
                PressureLaw::Vascular {
                    reference_pressure, ..
                } if !reference_pressure.value.is_finite() => {
                    return Err(Error::InvalidInput("reference pressure must be finite"));
                }
                _ => {}
            }
        }
        for link in &connections {
            if link.from >= compartments.len()
                || link.to >= compartments.len()
                || link.from == link.to
            {
                return Err(Error::InvalidInput("circuit connection index"));
            }
        }
        let mut visited = vec![false; compartments.len()];
        let mut queue = vec![0];
        while let Some(node) = queue.pop() {
            if visited[node] {
                continue;
            }
            visited[node] = true;
            for link in &connections {
                if link.from == node && !visited[link.to] {
                    queue.push(link.to);
                }
                if link.to == node && !visited[link.from] {
                    queue.push(link.from);
                }
            }
        }
        if visited.contains(&false) {
            return Err(Error::InvalidInput("disconnected circulation graph"));
        }
        Ok(Self {
            compartments,
            connections,
        })
    }

    pub fn compartments(&self) -> &[Compartment] {
        &self.compartments
    }
    pub fn connections(&self) -> &[Connection] {
        &self.connections
    }

    pub fn pressures_pa(&self, time_seconds: f64, volumes_m3: &[f64]) -> Result<Vec<f64>> {
        if volumes_m3.len() != self.dimension()
            || !time_seconds.is_finite()
            || volumes_m3.iter().any(|v| !v.is_finite())
        {
            return Err(Error::InvalidInput("invalid circuit pressure query"));
        }
        let pressures: Vec<_> = self
            .compartments
            .iter()
            .zip(volumes_m3)
            .map(|(c, &v)| c.pressure_pa(time_seconds, v))
            .collect();
        if pressures.iter().any(|p| !p.is_finite()) {
            return Err(Error::Numerical("circuit pressure overflow"));
        }
        Ok(pressures)
    }

    pub fn simulate(
        &self,
        initial_volumes: &[Volume],
        times_seconds: &[f64],
        options: IntegratorOptions,
    ) -> Result<Trajectory> {
        for volume in initial_volumes {
            positive(volume.value, "initial compartment volume must be positive")?;
        }
        let initial: Vec<_> = initial_volumes.iter().map(|v| v.value).collect();
        let result = solve(self, &initial, times_seconds, options)?;
        if result.states.iter().flatten().any(|v| *v <= 0.0) {
            return Err(Error::Numerical("nonpositive compartment volume"));
        }
        Ok(result)
    }
}

impl OdeSystem for ClosedLoop {
    fn dimension(&self) -> usize {
        self.compartments.len()
    }
    fn rhs(&self, time_seconds: f64, state: &[f64], derivative: &mut [f64]) -> Result<()> {
        if derivative.len() != self.dimension() {
            return Err(Error::InvalidInput("circuit derivative dimension"));
        }
        let pressures = self.pressures_pa(time_seconds, state)?;
        derivative.fill(0.0);
        for link in &self.connections {
            let flow = link.flow_m3_s(pressures[link.from], pressures[link.to]);
            derivative[link.from] -= flow;
            derivative[link.to] += flow;
        }
        Ok(())
    }
}

pub fn simulate_batch(
    cases: &[(ClosedLoop, Vec<Volume>)],
    times_seconds: &[f64],
    options: IntegratorOptions,
) -> Vec<Result<Trajectory>> {
    cases
        .par_iter()
        .map(|(model, volumes)| model.simulate(volumes, times_seconds, options))
        .collect()
}
