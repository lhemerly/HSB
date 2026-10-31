//! Closed-loop volume-conserving chamber/vascular graph. Each edge transfers
//! exactly the same volume out of its source and into its destination.
use crate::{IntegratorOptions, OdeSystem, Trajectory, solve};
use hemo_core::{
    Error, Pressure, Result, Time, Volume,
    boundary::{Compliance, FlowRestriction, Resistance},
    error::positive,
};
use rayon::prelude::*;

pub mod energy;
pub mod pressure_volume;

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

/// Piecewise-cosine chamber activation with independently timed contraction
/// and relaxation. The complete pulse must fit within a single cycle.
#[derive(Debug, Clone, Copy)]
pub struct AsymmetricElastance {
    pub minimum_pa_per_m3: f64,
    pub maximum_pa_per_m3: f64,
    pub period: Time,
    pub start_seconds: f64,
    pub contraction_seconds: f64,
    pub relaxation_seconds: f64,
}

impl AsymmetricElastance {
    pub fn validate(&self) -> Result<()> {
        positive(self.minimum_pa_per_m3, "minimum elastance must be positive")?;
        positive(self.maximum_pa_per_m3, "maximum elastance must be positive")?;
        positive(self.period.value, "cardiac period must be positive")?;
        positive(
            self.contraction_seconds,
            "contraction duration must be positive",
        )?;
        positive(
            self.relaxation_seconds,
            "relaxation duration must be positive",
        )?;
        let end = self.start_seconds + self.contraction_seconds + self.relaxation_seconds;
        if self.maximum_pa_per_m3 < self.minimum_pa_per_m3
            || !self.start_seconds.is_finite()
            || self.start_seconds < 0.0
            || !end.is_finite()
            || end > self.period.value
        {
            return Err(Error::InvalidInput("invalid asymmetric activation timing"));
        }
        Ok(())
    }

    /// Elastance in Pa/m³ at the specified time in seconds.
    pub fn at(&self, time_seconds: f64) -> f64 {
        let phase = time_seconds.rem_euclid(self.period.value) - self.start_seconds;
        let activation = if phase >= 0.0 && phase < self.contraction_seconds {
            0.5 * (1.0 - (std::f64::consts::PI * phase / self.contraction_seconds).cos())
        } else if phase >= self.contraction_seconds
            && phase < self.contraction_seconds + self.relaxation_seconds
        {
            0.5 * (1.0
                + (std::f64::consts::PI * (phase - self.contraction_seconds)
                    / self.relaxation_seconds)
                    .cos())
        } else {
            0.0
        };
        self.minimum_pa_per_m3 + (self.maximum_pa_per_m3 - self.minimum_pa_per_m3) * activation
    }

    /// Time derivative of the prescribed elastance in Pa/(m³ s).
    pub fn rate(&self, time_seconds: f64) -> f64 {
        let phase = time_seconds.rem_euclid(self.period.value) - self.start_seconds;
        let (duration, local, sign) = if phase >= 0.0 && phase < self.contraction_seconds {
            (self.contraction_seconds, phase, 1.0)
        } else if phase >= self.contraction_seconds
            && phase < self.contraction_seconds + self.relaxation_seconds
        {
            (
                self.relaxation_seconds,
                phase - self.contraction_seconds,
                -1.0,
            )
        } else {
            return 0.0;
        };
        sign * 0.5 * (self.maximum_pa_per_m3 - self.minimum_pa_per_m3) * std::f64::consts::PI
            / duration
            * (std::f64::consts::PI * local / duration).sin()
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
    AsymmetricChamber {
        elastance: AsymmetricElastance,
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
            PressureLaw::AsymmetricChamber { elastance } => elastance.at(time_seconds) * stressed,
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

/// Samples of a circuit together with net cumulative edge transfers.
///
/// Transfers are in m³, indexed by `ClosedLoop::connections()`, positive from
/// `from` to `to`, and zero at the first requested time. They are net values;
/// they do not distinguish forward from reverse flow or measure pressure work.
#[derive(Debug, Clone)]
pub struct TransferTrajectory {
    pub times_seconds: Vec<f64>,
    pub volumes_m3: Vec<Vec<f64>>,
    pub cumulative_transfer_m3: Vec<Vec<f64>>,
    pub accepted_steps: usize,
    pub rejected_steps: usize,
}

/// Samples of volume and directional cumulative transfers in m³.
///
/// Entries follow `ClosedLoop::connections()` and begin at zero at the first
/// requested time. Forward follows `from` to `to`; reverse is the magnitude
/// flowing in the opposite direction. Net transfer is forward minus reverse.
/// Numerical integrators can introduce small nonmonotone roundoff; values are
/// reported without clamping. These transfers do not measure pressure work.
#[derive(Debug, Clone)]
pub struct DirectionalTransferTrajectory {
    pub times_seconds: Vec<f64>,
    pub volumes_m3: Vec<Vec<f64>>,
    pub cumulative_forward_m3: Vec<Vec<f64>>,
    pub cumulative_reverse_m3: Vec<Vec<f64>>,
    pub accepted_steps: usize,
    pub rejected_steps: usize,
}

struct IntegratedTransfers<'a>(&'a ClosedLoop);

struct IntegratedDirectionalTransfers<'a>(&'a ClosedLoop);

impl OdeSystem for IntegratedDirectionalTransfers<'_> {
    fn dimension(&self) -> usize {
        self.0.compartments.len() + 2 * self.0.connections.len()
    }

    fn rhs(&self, t: f64, state: &[f64], derivative: &mut [f64]) -> Result<()> {
        let n = self.0.compartments.len();
        let m = self.0.connections.len();
        if state.len() != self.dimension() || derivative.len() != self.dimension() {
            return Err(Error::InvalidInput("directional transfer dimension"));
        }
        let pressures = self.0.pressures_pa(t, &state[..n])?;
        derivative.fill(0.0);
        for (index, link) in self.0.connections.iter().enumerate() {
            let flow = link.flow_m3_s(pressures[link.from], pressures[link.to]);
            if !flow.is_finite() {
                return Err(Error::Numerical("circuit connection flow overflow"));
            }
            derivative[link.from] -= flow;
            derivative[link.to] += flow;
            derivative[n + index] = flow.max(0.0);
            derivative[n + m + index] = (-flow).max(0.0);
        }
        Ok(())
    }
}

impl OdeSystem for IntegratedTransfers<'_> {
    fn dimension(&self) -> usize {
        self.0.compartments.len() + self.0.connections.len()
    }
    fn rhs(&self, t: f64, state: &[f64], derivative: &mut [f64]) -> Result<()> {
        let n = self.0.compartments.len();
        if state.len() != self.dimension() || derivative.len() != self.dimension() {
            return Err(Error::InvalidInput("integrated transfer dimension"));
        }
        let pressures = self.0.pressures_pa(t, &state[..n])?;
        derivative.fill(0.0);
        for (index, link) in self.0.connections.iter().enumerate() {
            let flow = link.flow_m3_s(pressures[link.from], pressures[link.to]);
            if !flow.is_finite() {
                return Err(Error::Numerical("circuit connection flow overflow"));
            }
            derivative[link.from] -= flow;
            derivative[link.to] += flow;
            derivative[n + index] = flow;
        }
        Ok(())
    }
}

impl ClosedLoop {
    pub fn new(compartments: Vec<Compartment>, connections: Vec<Connection>) -> Result<Self> {
        if connections.is_empty() {
            return Err(Error::InvalidInput("invalid circuit size"));
        }
        let model = Self::new_components(compartments, connections)?;
        if model.connected_component_count() != 1 {
            return Err(Error::InvalidInput("disconnected circulation graph"));
        }
        Ok(model)
    }

    /// Construct independent 0D components for a multiscale model. Unlike
    /// `new`, the 0D connections need not connect every compartment; the
    /// caller must validate the combined topology before treating it as a
    /// connected circulation. With no external coupling, each component
    /// conserves its own volume independently.
    pub fn new_components(
        compartments: Vec<Compartment>,
        connections: Vec<Connection>,
    ) -> Result<Self> {
        if !(2..=128).contains(&compartments.len()) || connections.len() > 1024 {
            return Err(Error::InvalidInput("invalid circuit size"));
        }
        for compartment in &compartments {
            hemo_core::error::nonnegative(
                compartment.unstressed_volume.value,
                "unstressed volume must be nonnegative",
            )?;
            match compartment.pressure_law {
                PressureLaw::Chamber { elastance } => elastance.validate()?,
                PressureLaw::AsymmetricChamber { elastance } => elastance.validate()?,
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
        Ok(Self {
            compartments,
            connections,
        })
    }

    /// Number of components in the undirected 0D connection graph; external
    /// vessels and 3D domains are not included.
    pub fn connected_component_count(&self) -> usize {
        let mut visited = vec![false; self.compartments.len()];
        let mut count = 0;
        for start in 0..visited.len() {
            if visited[start] {
                continue;
            }
            count += 1;
            let mut queue = vec![start];
            while let Some(node) = queue.pop() {
                if visited[node] {
                    continue;
                }
                visited[node] = true;
                for link in &self.connections {
                    if link.from == node && !visited[link.to] {
                        queue.push(link.to);
                    }
                    if link.to == node && !visited[link.from] {
                        queue.push(link.from);
                    }
                }
            }
        }
        count
    }

    pub fn compartments(&self) -> &[Compartment] {
        &self.compartments
    }
    pub fn connections(&self) -> &[Connection] {
        &self.connections
    }

    /// Remove one unique direct 0D path for replacement by an external
    /// multiscale component. The returned connection identifies its endpoints
    /// and original resistance. Parallel 0D paths between the same endpoints
    /// are rejected, because removing only one would leave a duplicate path.
    /// The caller must bind the external component to those endpoints and
    /// validate connectivity of the resulting combined system.
    pub fn without_connection_for_external_replacement(
        &self,
        index: usize,
    ) -> Result<(Self, Connection)> {
        let removed = *self
            .connections
            .get(index)
            .ok_or(Error::InvalidInput("circuit connection index"))?;
        if self.connections.iter().enumerate().any(|(i, c)| {
            i != index
                && ((c.from == removed.from && c.to == removed.to)
                    || (c.from == removed.to && c.to == removed.from))
        }) {
            return Err(Error::InvalidInput(
                "ambiguous parallel replacement connection",
            ));
        }
        let mut remaining = self.connections.clone();
        remaining.remove(index);
        Ok((
            Self::new_components(self.compartments.clone(), remaining)?,
            removed,
        ))
    }

    /// Create an independent candidate with one specified connection changed.
    /// Closing a bridge that disconnects the circulation is rejected. This is
    /// a hydraulic graph transformation, not a geometric or clinical repair.
    pub fn with_restricted_connection(
        &self,
        index: usize,
        restriction: FlowRestriction,
    ) -> Result<Self> {
        restriction.validate()?;
        if index >= self.connections.len() {
            return Err(Error::InvalidInput("circuit connection index"));
        }
        let mut links = self.connections.clone();
        match restriction {
            FlowRestriction::Closed => {
                links.remove(index);
            }
            FlowRestriction::ResistanceMultiplier(multiplier) => {
                let link = &mut links[index];
                link.forward_resistance =
                    Resistance::from_si(link.forward_resistance.si() * multiplier)?;
                link.reverse_resistance =
                    Resistance::from_si(link.reverse_resistance.si() * multiplier)?;
            }
        }
        let candidate = Self::new_components(self.compartments.clone(), links)?;
        if candidate.connected_component_count() > self.connected_component_count() {
            return Err(Error::InvalidInput("disconnected circulation graph"));
        }
        Ok(candidate)
    }

    /// Return an independent circuit with scaled elastance in one chamber.
    /// The multipliers describe a model parameter change, not a tissue repair.
    pub fn with_scaled_chamber_elastance(
        &self,
        index: usize,
        minimum_multiplier: f64,
        maximum_multiplier: f64,
    ) -> Result<Self> {
        positive(minimum_multiplier, "minimum elastance multiplier")?;
        positive(maximum_multiplier, "maximum elastance multiplier")?;
        let mut compartments = self.compartments.clone();
        let compartment = compartments
            .get_mut(index)
            .ok_or(Error::InvalidInput("circuit compartment index"))?;
        match &mut compartment.pressure_law {
            PressureLaw::Chamber { elastance } => {
                elastance.minimum_pa_per_m3 *= minimum_multiplier;
                elastance.maximum_pa_per_m3 *= maximum_multiplier;
                elastance.validate()?;
            }
            PressureLaw::AsymmetricChamber { elastance } => {
                elastance.minimum_pa_per_m3 *= minimum_multiplier;
                elastance.maximum_pa_per_m3 *= maximum_multiplier;
                elastance.validate()?;
            }
            _ => return Err(Error::InvalidInput("compartment is not a chamber")),
        }
        Self::new_components(compartments, self.connections.clone())
    }

    /// Return an independent circuit with one vascular compliance scaled.
    /// This changes a lumped model parameter, not anatomical tissue mechanics.
    pub fn with_scaled_vascular_compliance(&self, index: usize, multiplier: f64) -> Result<Self> {
        positive(multiplier, "vascular compliance multiplier")?;
        let mut compartments = self.compartments.clone();
        let compartment = compartments
            .get_mut(index)
            .ok_or(Error::InvalidInput("circuit compartment index"))?;
        let PressureLaw::Vascular {
            compliance,
            reference_pressure,
        } = compartment.pressure_law
        else {
            return Err(Error::InvalidInput("compartment is not vascular"));
        };
        compartment.pressure_law = PressureLaw::Vascular {
            compliance: Compliance::from_si(compliance.si() * multiplier)?,
            reference_pressure,
        };
        Self::new_components(compartments, self.connections.clone())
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

    /// Integrate node volumes and net edge transfer on the same adaptive stages.
    /// The tolerances apply in m³ to both quantities. Only sampled compartment
    /// positivity is checked, as in `simulate`; this is not a continuous-time
    /// positivity guarantee. A failure returns no partial accepted trajectory.
    pub fn simulate_with_transfers(
        &self,
        initial_volumes: &[Volume],
        times_seconds: &[f64],
        options: IntegratorOptions,
    ) -> Result<TransferTrajectory> {
        if initial_volumes.len() != self.compartments.len() {
            return Err(Error::InvalidInput("initial circuit volume dimension"));
        }
        for volume in initial_volumes {
            positive(volume.value, "initial compartment volume must be positive")?;
        }
        let n = self.compartments.len();
        let mut initial: Vec<_> = initial_volumes.iter().map(|v| v.value).collect();
        initial.resize(n + self.connections.len(), 0.0);
        let trajectory = solve(&IntegratedTransfers(self), &initial, times_seconds, options)?;
        let mut volumes_m3 = Vec::with_capacity(trajectory.states.len());
        let mut cumulative_transfer_m3 = Vec::with_capacity(trajectory.states.len());
        for mut state in trajectory.states {
            let transfers = state.split_off(n);
            if state.iter().any(|v| *v <= 0.0) {
                return Err(Error::Numerical("nonpositive compartment volume"));
            }
            volumes_m3.push(state);
            cumulative_transfer_m3.push(transfers);
        }
        Ok(TransferTrajectory {
            times_seconds: trajectory.times_seconds,
            volumes_m3,
            cumulative_transfer_m3,
            accepted_steps: trajectory.accepted_steps,
            rejected_steps: trajectory.rejected_steps,
        })
    }

    /// Integrate volumes and gross directional edge transfers at the same ODE
    /// stages. Tolerances apply in m³ to all three kinds of state. Positivity
    /// is checked at output times only; a failure returns no partial trajectory.
    /// Long cumulative sums and differences of nearby totals need their own
    /// precision assessment. This is not a pressure-work or valve model.
    pub fn simulate_with_directional_transfers(
        &self,
        initial_volumes: &[Volume],
        times_seconds: &[f64],
        options: IntegratorOptions,
    ) -> Result<DirectionalTransferTrajectory> {
        if initial_volumes.len() != self.compartments.len() {
            return Err(Error::InvalidInput("initial circuit volume dimension"));
        }
        for volume in initial_volumes {
            positive(volume.value, "initial compartment volume must be positive")?;
        }
        let n = self.compartments.len();
        let m = self.connections.len();
        let mut initial: Vec<_> = initial_volumes.iter().map(|v| v.value).collect();
        initial.resize(n + 2 * m, 0.0);
        let trajectory = solve(
            &IntegratedDirectionalTransfers(self),
            &initial,
            times_seconds,
            options,
        )?;
        let mut volumes_m3 = Vec::with_capacity(trajectory.states.len());
        let mut cumulative_forward_m3 = Vec::with_capacity(trajectory.states.len());
        let mut cumulative_reverse_m3 = Vec::with_capacity(trajectory.states.len());
        for mut state in trajectory.states {
            let reverse = state.split_off(n + m);
            let forward = state.split_off(n);
            if state.iter().any(|v| *v <= 0.0) {
                return Err(Error::Numerical("nonpositive compartment volume"));
            }
            volumes_m3.push(state);
            cumulative_forward_m3.push(forward);
            cumulative_reverse_m3.push(reverse);
        }
        Ok(DirectionalTransferTrajectory {
            times_seconds: trajectory.times_seconds,
            volumes_m3,
            cumulative_forward_m3,
            cumulative_reverse_m3,
            accepted_steps: trajectory.accepted_steps,
            rejected_steps: trajectory.rejected_steps,
        })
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
