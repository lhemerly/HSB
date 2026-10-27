//! Coupling components for circulation and explicitly mapped interfaces.
//! No patient calibration, API, persistence, or neural-model defaults.
#[cfg(feature = "elastic-cavity")]
pub mod elastic_cavity;
pub mod multiport;
#[cfg(feature = "pressure-channel")]
pub mod pressure_reservoir;
#[cfg(feature = "surface-traction")]
pub mod surface_overlap;
#[cfg(feature = "surface-traction")]
pub mod surface_traction;
pub mod surface_transfer;
#[cfg(feature = "voxel-geometry")]
pub mod voxel_barriers;
#[cfg(feature = "voxel-geometry")]
pub mod voxel_port_projection;
#[cfg(feature = "voxel-geometry")]
pub mod voxel_pressure_map;
use hemo_core::uom::si::{pressure::pascal, time::second, volume::cubic_meter};
use hemo_core::{
    Error, Pressure, Result, Time, Volume, VolumeRate,
    boundary::{FlowRestriction, Resistance},
    error::positive,
};
use hemo_solver_0d::{
    OdeSystem,
    circuit::{ClosedLoop, PressureLaw},
};
use hemo_solver_1d::{
    Boundary,
    dynamics::{BoundaryDynamics, BoundaryExchange},
    network::{AdvanceBudget, Network, NetworkAdvance, NetworkNode, SegmentBoundaryStates},
};

#[derive(Debug, Clone, Copy)]
pub struct PortConnection {
    pub network_node: usize,
    pub compartment: usize,
    pub vessel_to_compartment: Resistance,
    pub compartment_to_vessel: Resistance,
}

#[derive(Debug, Clone, Copy)]
pub struct CirculationOptions {
    pub maximum_step: Time,
    pub maximum_steps: usize,
    pub maximum_attempts: usize,
}
impl Default for CirculationOptions {
    fn default() -> Self {
        Self {
            maximum_step: Time::new::<second>(0.001),
            maximum_steps: 1_000_000,
            maximum_attempts: 2_000_000,
        }
    }
}

#[derive(Debug, Clone)]
struct Binding {
    connection: PortConnection,
    segment: usize,
    start: bool,
}

#[derive(Debug, Clone)]
pub struct CircuitBoundary {
    model: ClosedLoop,
    volumes: Vec<f64>,
    bindings: Vec<Binding>,
    lookup: Vec<Option<usize>>,
    step_limit: f64,
}
impl BoundaryDynamics for CircuitBoundary {
    fn state(&self) -> &[f64] {
        &self.volumes
    }
    fn set_state(&mut self, state: &[f64]) -> Result<()> {
        if state.len() != self.model.dimension()
            || state.iter().any(|v| !v.is_finite() || *v <= 0.0)
            || !state.iter().sum::<f64>().is_finite()
        {
            return Err(Error::Numerical("invalid coupled compartment volumes"));
        }
        self.volumes.copy_from_slice(state);
        Ok(())
    }
    fn boundary(&self, node: usize, time: f64) -> Result<Boundary> {
        let binding = self
            .lookup
            .get(node)
            .and_then(|i| *i)
            .ok_or(Error::InvalidInput("unbound circuit port"))?;
        let port = self.bindings[binding].connection;
        let pressure = self.model.compartments()[port.compartment]
            .pressure_pa(time, self.volumes[port.compartment]);
        if !pressure.is_finite() {
            return Err(Error::Numerical("coupled compartment pressure overflow"));
        }
        Ok(Boundary::Resistive {
            pressure: Pressure::new::<pascal>(pressure),
            outward_resistance: port.vessel_to_compartment,
            inward_resistance: port.compartment_to_vessel,
        })
    }
    fn rhs(&self, time: f64, exchanges: &[BoundaryExchange], derivative: &mut [f64]) -> Result<()> {
        self.model.rhs(time, &self.volumes, derivative)?;
        if exchanges.len() != self.bindings.len() {
            return Err(Error::InvalidInput("incomplete circuit boundary exchange"));
        }
        let mut seen = vec![false; self.bindings.len()];
        for exchange in exchanges {
            let i = self
                .lookup
                .get(exchange.node)
                .and_then(|i| *i)
                .ok_or(Error::InvalidInput("unknown circuit boundary exchange"))?;
            if seen[i] || !exchange.outward_flow.value.is_finite() {
                return Err(Error::InvalidInput(
                    "duplicate or nonfinite circuit exchange",
                ));
            }
            seen[i] = true;
            derivative[self.bindings[i].connection.compartment] += exchange.outward_flow.value;
        }
        Ok(())
    }
    fn maximum_step_seconds(&self, _: f64) -> Result<f64> {
        Ok(self.step_limit)
    }
}

#[derive(Debug, Clone, Copy)]
pub struct PortState {
    pub network_node: usize,
    pub compartment: usize,
    pub vessel_pressure: Pressure,
    pub compartment_pressure: Pressure,
    /// Positive out of the 1D domain, independent of segment orientation.
    pub outward_flow: VolumeRate,
    pub blocked: bool,
}

#[derive(Debug, Clone)]
pub struct CirculationAdvance {
    pub network: NetworkAdvance,
    pub circuit_volume_change: Volume,
    pub total_volume_balance_error: Volume,
}

#[derive(Debug, Clone)]
pub struct Circulation {
    network: Network,
    circuit: CircuitBoundary,
    options: CirculationOptions,
}
impl CircuitBoundary {
    /// Bind a declared subset of External nodes to the closed 0D model. Other
    /// nodes must be handled by a composing boundary adapter. This alone does
    /// not assert that a network/circuit combination is closed or conservative.
    pub fn new(
        network: &Network,
        model: ClosedLoop,
        initial_volumes: &[Volume],
        ports: Vec<PortConnection>,
        maximum_step: Time,
    ) -> Result<Self> {
        positive(maximum_step.value, "coupled maximum step must be positive")?;
        if ports.is_empty() || ports.len() > 4096 || initial_volumes.len() != model.dimension() {
            return Err(Error::InvalidInput(
                "invalid coupled circulation size or limits",
            ));
        }
        // A fixed RCR venous reservoir would create an untracked volume sink.
        // Model its resistors/compliance explicitly in the connected 0D graph.
        if network
            .nodes()
            .iter()
            .any(|n| matches!(n, NetworkNode::Rcr { .. }))
        {
            return Err(Error::InvalidInput(
                "closed circulation cannot contain fixed RCR reservoirs",
            ));
        }
        let mut locations = vec![None; network.nodes().len()];
        for (i, segment) in network.segments().iter().enumerate() {
            locations[segment.start_node()] = Some((i, true));
            locations[segment.end_node()] = Some((i, false));
        }
        let mut lookup = vec![None; network.nodes().len()];
        let mut bindings = Vec::with_capacity(ports.len());
        let mut conductance = vec![0.0; model.dimension()];
        for link in model.connections() {
            let g = 1.0
                / link
                    .forward_resistance
                    .si()
                    .min(link.reverse_resistance.si());
            conductance[link.from] += g;
            conductance[link.to] += g;
        }
        for connection in ports {
            let node = connection.network_node;
            if connection.compartment >= model.dimension()
                || !matches!(network.nodes().get(node), Some(NetworkNode::External))
                || lookup[node].is_some()
            {
                return Err(Error::InvalidInput("invalid or duplicate circulation port"));
            }
            let (segment, start) =
                locations[node].ok_or(Error::InvalidInput("missing circulation port"))?;
            lookup[node] = Some(bindings.len());
            conductance[connection.compartment] += 1.0
                / connection
                    .vessel_to_compartment
                    .si()
                    .min(connection.compartment_to_vessel.si());
            bindings.push(Binding {
                connection,
                segment,
                start,
            });
        }
        let mut step_limit = maximum_step.value;
        for (i, compartment) in model.compartments().iter().enumerate() {
            let elastance = match compartment.pressure_law {
                PressureLaw::Vascular { compliance, .. } => 1.0 / compliance.si(),
                PressureLaw::Chamber { elastance } => {
                    // Resolve activation even if all vascular time scales are long.
                    step_limit =
                        step_limit.min(elastance.period.value * elastance.active_fraction / 128.0);
                    elastance.maximum_pa_per_m3
                }
            };
            let rate = elastance * conductance[i];
            positive(rate, "invalid coupled circuit stiffness bound")?;
            step_limit = step_limit.min(0.25 / rate);
        }
        positive(step_limit, "coupled time step underflow")?;
        let state = initial_volumes.iter().map(|v| v.value).collect::<Vec<_>>();
        let mut circuit = Self {
            model,
            volumes: vec![0.0; state.len()],
            bindings,
            lookup,
            step_limit,
        };
        circuit.set_state(&state)?;
        circuit
            .model
            .pressures_pa(network.time_seconds(), &circuit.volumes)?;
        Ok(circuit)
    }
    pub fn model(&self) -> &ClosedLoop {
        &self.model
    }
}

impl Circulation {
    pub fn new(
        network: Network,
        model: ClosedLoop,
        initial_volumes: &[Volume],
        ports: Vec<PortConnection>,
        options: CirculationOptions,
    ) -> Result<Self> {
        if options.maximum_steps == 0 || options.maximum_attempts < options.maximum_steps {
            return Err(Error::InvalidInput(
                "invalid coupled circulation size or limits",
            ));
        }
        let circuit = CircuitBoundary::new(
            &network,
            model,
            initial_volumes,
            ports,
            options.maximum_step,
        )?;
        if network
            .nodes()
            .iter()
            .enumerate()
            .any(|(i, n)| matches!(n, NetworkNode::External) && circuit.lookup[i].is_none())
        {
            return Err(Error::InvalidInput(
                "every external node must bind to the closed circuit",
            ));
        }
        let result = Self {
            network,
            circuit,
            options,
        };
        positive(
            result.total_volume().value,
            "invalid total circulation volume",
        )?;
        result.port_states()?;
        Ok(result)
    }
    pub fn network(&self) -> &Network {
        &self.network
    }
    pub fn circuit(&self) -> &ClosedLoop {
        &self.circuit.model
    }
    pub fn volumes_m3(&self) -> &[f64] {
        &self.circuit.volumes
    }
    pub fn time_seconds(&self) -> f64 {
        self.network.time_seconds()
    }
    pub fn maximum_circuit_step_seconds(&self) -> f64 {
        self.circuit.step_limit
    }
    pub fn total_volume(&self) -> Volume {
        self.network.vessel_volume() + Volume::new::<cubic_meter>(self.circuit.volumes.iter().sum())
    }
    pub fn pressures(&self) -> Result<Vec<Pressure>> {
        Ok(self
            .circuit
            .model
            .pressures_pa(self.time_seconds(), &self.circuit.volumes)?
            .into_iter()
            .map(Pressure::new::<pascal>)
            .collect())
    }
    pub fn port_states(&self) -> Result<Vec<PortState>> {
        let boundaries = self.boundary_states()?;
        let pressures = self.pressures()?;
        self.circuit
            .bindings
            .iter()
            .map(|binding| {
                let port = binding.connection;
                let state = if binding.start {
                    boundaries[binding.segment].start
                } else {
                    boundaries[binding.segment].end
                };
                Ok(PortState {
                    network_node: port.network_node,
                    compartment: port.compartment,
                    vessel_pressure: self.network.segments()[binding.segment]
                        .vessel()
                        .tube()
                        .pressure(state.area)?,
                    compartment_pressure: pressures[port.compartment],
                    outward_flow: state.flow * if binding.start { -1.0 } else { 1.0 },
                    blocked: !binding.start
                        && matches!(
                            self.network.segments()[binding.segment].restriction(),
                            FlowRestriction::Closed
                        ),
                })
            })
            .collect()
    }
    /// Physical faces at the current joint state, including internal junctions.
    pub fn boundary_states(&self) -> Result<Vec<SegmentBoundaryStates>> {
        self.network
            .boundary_states(|n, t| self.circuit.boundary(n, t))
    }
    pub fn set_restriction(&mut self, segment: u32, restriction: FlowRestriction) -> Result<()> {
        self.network.set_restriction(segment, restriction)
    }
    pub fn advance(&mut self, duration: Time) -> Result<CirculationAdvance> {
        self.advance_bounded(
            duration,
            || Ok(()),
            AdvanceBudget {
                maximum_steps: self.options.maximum_steps,
                maximum_attempts: self.options.maximum_attempts,
            },
        )
    }
    pub fn advance_bounded(
        &mut self,
        duration: Time,
        control: impl Fn() -> Result<()>,
        budget: AdvanceBudget,
    ) -> Result<CirculationAdvance> {
        let initial_total = self.total_volume();
        let initial_circuit: f64 = self.circuit.volumes.iter().sum();
        let mut working = self.clone();
        let network = working.network.advance_coupled_bounded(
            duration,
            &mut working.circuit,
            &control,
            AdvanceBudget {
                maximum_steps: budget.maximum_steps.min(self.options.maximum_steps),
                maximum_attempts: budget.maximum_attempts.min(self.options.maximum_attempts),
            },
        )?;
        let total_volume_balance_error = working.total_volume() - initial_total;
        let circuit_volume_change = Volume::new::<cubic_meter>(
            working.circuit.volumes.iter().sum::<f64>() - initial_circuit,
        );
        if !total_volume_balance_error.value.is_finite() || !circuit_volume_change.value.is_finite()
        {
            return Err(Error::Numerical("coupled volume ledger overflow"));
        }
        control()?;
        *self = working;
        Ok(CirculationAdvance {
            network,
            circuit_volume_change,
            total_volume_balance_error,
        })
    }
}
