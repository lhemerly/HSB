//! Coupling components for circulation and explicitly mapped interfaces.
//! No patient calibration, API, persistence, or neural-model defaults.
pub mod circulation_checkpoint;
#[cfg(feature = "elastic-cavity")]
pub mod elastic_cavity;
#[cfg(all(feature = "external-svzerod", target_os = "linux"))]
pub mod external_svzerod_network;
#[cfg(all(feature = "external-svzerod", target_os = "linux"))]
pub mod external_svzerod_rcr;
pub mod multiport;
#[cfg(feature = "pressure-channel")]
pub mod pressure_reservoir;
#[cfg(feature = "pressure-channel")]
pub mod sparse_pressure_reservoir;
#[cfg(feature = "surface-traction")]
pub mod surface_motion;
#[cfg(feature = "surface-traction")]
pub mod surface_overlap;
#[cfg(feature = "surface-traction")]
pub mod surface_traction;
pub mod surface_transfer;
#[cfg(feature = "tetra-rcr")]
pub mod tetra_circuit;
#[cfg(feature = "tetra-rcr")]
pub mod tetra_multiscale;
#[cfg(feature = "p2-fsi-electrical-circulation")]
pub mod tetra_p2_electrical_circulation;
#[cfg(feature = "p2-fsi")]
pub mod tetra_p2_fsi;
#[cfg(feature = "p2-fsi-circulation")]
pub mod tetra_p2_fsi_circulation;
#[cfg(feature = "p2-fsi")]
pub mod tetra_p2_hydrostatic;
#[cfg(feature = "tetra-rcr")]
pub mod tetra_p2_multiscale;
#[cfg(feature = "p2-fsi")]
pub mod tetra_p2_steady_fsi;
#[cfg(feature = "p2-surface-traction")]
pub mod tetra_p2_wall_shear;
#[cfg(feature = "tetra-rcr")]
pub mod tetra_rcr;
#[cfg(feature = "voxel-geometry")]
pub mod voxel_barriers;
#[cfg(feature = "voxel-geometry")]
pub mod voxel_cut_pressure;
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
    external_pending: bool,
    external_armed: bool,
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
        if self.external_pending && !self.external_armed {
            return Err(Error::InvalidInput(
                "circulation requires declared external coupling",
            ));
        }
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

/// Time-zero redistribution to include explicitly supplied external volume.
#[derive(Debug, Clone)]
pub struct InitialVolumeBalance {
    /// Independent adjusted circulation; the source remains unchanged.
    pub circulation: Circulation,
    /// Signed change to the selected 0D compartment, in m³.
    pub compartment_adjustment: Volume,
    /// `(adjusted 0D–1D total - target) + external`, in m³.
    pub combined_residual: Volume,
}

// Validate components only when the 0D graph was explicitly constructed with
// disconnected components. The 1D segments and their compartment bindings
// must connect the complete initial multiscale graph.
fn validate_component_connectivity(
    network: &Network,
    circuit: &CircuitBoundary,
    external: &[[usize; 2]],
) -> Result<()> {
    if external.is_empty() && circuit.model.connected_component_count() == 1 {
        return Ok(());
    }
    fn root(parent: &mut [usize], mut x: usize) -> usize {
        while parent[x] != x {
            parent[x] = parent[parent[x]];
            x = parent[x];
        }
        x
    }
    fn unite(parent: &mut [usize], size: &mut [usize], a: usize, b: usize) {
        let mut a = root(parent, a);
        let mut b = root(parent, b);
        if a == b {
            return;
        }
        if size[a] < size[b] {
            std::mem::swap(&mut a, &mut b);
        }
        parent[b] = a;
        size[a] += size[b];
    }
    let count = circuit.model.compartments().len();
    let mut parent: Vec<_> = (0..count + network.nodes().len()).collect();
    let mut size = vec![1; parent.len()];
    for link in circuit.model.connections() {
        unite(&mut parent, &mut size, link.from, link.to);
    }
    for segment in network.segments() {
        if !matches!(
            segment.restriction(),
            hemo_core::boundary::FlowRestriction::Closed
        ) {
            unite(
                &mut parent,
                &mut size,
                count + segment.start_node(),
                count + segment.end_node(),
            );
        }
    }
    for binding in &circuit.bindings {
        unite(
            &mut parent,
            &mut size,
            binding.connection.compartment,
            count + binding.connection.network_node,
        );
    }
    for &[a, b] in external {
        unite(&mut parent, &mut size, a, b);
    }
    let first = root(&mut parent, 0);
    for i in 1..parent.len() {
        if root(&mut parent, i) != first {
            return Err(Error::InvalidInput("disconnected coupled circulation"));
        }
    }
    Ok(())
}

#[derive(Debug, Clone)]
pub struct Circulation {
    network: Network,
    circuit: CircuitBoundary,
    options: CirculationOptions,
    external_links: Vec<[usize; 2]>,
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
        Self::new_impl(network, model, initial_volumes, ports, maximum_step, &[])
    }

    fn new_impl(
        network: &Network,
        model: ClosedLoop,
        initial_volumes: &[Volume],
        ports: Vec<PortConnection>,
        maximum_step: Time,
        external_endpoints: &[usize],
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
                PressureLaw::AsymmetricChamber { elastance } => {
                    step_limit = step_limit.min(
                        elastance
                            .contraction_seconds
                            .min(elastance.relaxation_seconds)
                            / 128.0,
                    );
                    elastance.maximum_pa_per_m3
                }
            };
            let rate = elastance * conductance[i];
            if rate == 0. && external_endpoints.contains(&i) {
                // No internal conductance limits this externally supplied
                // source. State positivity is still checked at each stage.
            } else {
                positive(rate, "invalid coupled circuit stiffness bound")?;
                step_limit = step_limit.min(0.25 / rate);
            }
        }
        positive(step_limit, "coupled time step underflow")?;
        let state = initial_volumes.iter().map(|v| v.value).collect::<Vec<_>>();
        let mut circuit = Self {
            model,
            volumes: vec![0.0; state.len()],
            bindings,
            lookup,
            step_limit,
            external_pending: !external_endpoints.is_empty(),
            external_armed: false,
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
        Self::new_impl(network, model, initial_volumes, ports, options, Vec::new())
    }

    /// Declare the connections that one future connected 3D domain will
    /// supply. The links must form a tree over two to eight compartments.
    /// The 0D–1D plus declared graph must be connected. A circulation with
    /// pending links cannot advance alone: the moving P2 FSI adapter must bind
    /// its ports to exactly these compartments and validate its mesh.
    pub fn new_with_external_links(
        network: Network,
        model: ClosedLoop,
        initial_volumes: &[Volume],
        ports: Vec<PortConnection>,
        options: CirculationOptions,
        external_links: Vec<[usize; 2]>,
    ) -> Result<Self> {
        if external_links.is_empty() {
            return Err(Error::InvalidInput("empty external circulation links"));
        }
        Self::new_impl(
            network,
            model,
            initial_volumes,
            ports,
            options,
            external_links,
        )
    }

    fn new_impl(
        network: Network,
        model: ClosedLoop,
        initial_volumes: &[Volume],
        ports: Vec<PortConnection>,
        options: CirculationOptions,
        external_links: Vec<[usize; 2]>,
    ) -> Result<Self> {
        if options.maximum_steps == 0 || options.maximum_attempts < options.maximum_steps {
            return Err(Error::InvalidInput(
                "invalid coupled circulation size or limits",
            ));
        }
        if external_links.len() > 7 {
            return Err(Error::ResourceLimit("external circulation links"));
        }
        let mut endpoints = Vec::new();
        let mut pairs = std::collections::BTreeSet::new();
        for &[a, b] in &external_links {
            if a >= model.compartments().len()
                || b >= model.compartments().len()
                || a == b
                || !pairs.insert((a.min(b), a.max(b)))
            {
                return Err(Error::InvalidInput("external circulation link"));
            }
            endpoints.push(a);
            endpoints.push(b);
        }
        endpoints.sort_unstable();
        endpoints.dedup();
        if !external_links.is_empty() {
            if endpoints.len() != external_links.len() + 1 {
                return Err(Error::InvalidInput("external circulation link tree"));
            }
            let mut reachable = vec![endpoints[0]];
            let mut cursor = 0;
            while cursor < reachable.len() {
                let node = reachable[cursor];
                cursor += 1;
                for &[a, b] in &external_links {
                    let next = if node == a {
                        Some(b)
                    } else if node == b {
                        Some(a)
                    } else {
                        None
                    };
                    if let Some(next) = next {
                        if !reachable.contains(&next) {
                            reachable.push(next);
                        }
                    }
                }
            }
            if reachable.len() != endpoints.len() {
                return Err(Error::InvalidInput("external circulation link tree"));
            }
        }
        let circuit = CircuitBoundary::new_impl(
            &network,
            model,
            initial_volumes,
            ports,
            options.maximum_step,
            &endpoints,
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
        validate_component_connectivity(&network, &circuit, &external_links)?;
        let result = Self {
            network,
            circuit,
            options,
            external_links,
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
    /// Declared 3D links which must be supplied at every coupled step.
    pub fn external_links(&self) -> &[[usize; 2]] {
        &self.external_links
    }
    /// Explicit bindings between external 1D nodes and 0D compartments.
    pub fn port_connections(&self) -> impl ExactSizeIterator<Item = PortConnection> + '_ {
        self.circuit
            .bindings
            .iter()
            .map(|binding| binding.connection)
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

    /// Rebalance one time-zero compartment against an explicitly chosen total
    /// that includes external-domain fluid volume. This is a configuration
    /// operation, not a physical transfer or a valid post-start intervention.
    /// Supply the total volume of all external domains being included, and
    /// identify every compartment whose pressure must remain unchanged (for
    /// example, all 3D port compartments). The selected compartment cannot be
    /// protected. A tolerance is required for floating-point volume accounting.
    ///
    /// The calculation returns a clone, validates pressures and 1D port states,
    /// and leaves `self` unchanged on every error. Repeating it with the same
    /// target and external volume is a no-op once the residual is within the
    /// specified tolerance. It does not infer which domains the caller has
    /// already included or establish physiological calibration.
    pub fn rebalance_initial_total_volume(
        &self,
        target_total: Volume,
        external_volume: Volume,
        compartment: usize,
        protected_compartments: &[usize],
        tolerance: Volume,
    ) -> Result<InitialVolumeBalance> {
        let count = self.circuit.volumes.len();
        if self.time_seconds() != 0.
            || !target_total.value.is_finite()
            || target_total.value <= 0.
            || !external_volume.value.is_finite()
            || external_volume.value < 0.
            || !tolerance.value.is_finite()
            || tolerance.value < 0.
            || compartment >= count
        {
            return Err(Error::InvalidInput("initial volume balance inputs"));
        }
        let mut protected = std::collections::BTreeSet::new();
        for &index in protected_compartments {
            if index >= count || index == compartment || !protected.insert(index) {
                return Err(Error::InvalidInput("initial volume protected compartments"));
            }
        }
        let original_pressures = self.pressures()?;
        let original_total = self.total_volume().value;
        let residual = (original_total - target_total.value) + external_volume.value;
        if !original_total.is_finite() || !residual.is_finite() {
            return Err(Error::Numerical("initial volume balance overflow"));
        }
        let mut working = self.clone();
        let previous = working.circuit.volumes[compartment];
        if residual.abs() > tolerance.value {
            let revised = previous - residual;
            if !revised.is_finite() || revised <= 0. {
                return Err(Error::InvalidInput("initial volume donor exhausted"));
            }
            let mut values = working.circuit.volumes.clone();
            values[compartment] = revised;
            working.circuit.set_state(&values)?;
        }
        let adjusted_pressures = working.pressures()?;
        for index in protected {
            if original_pressures[index].value.to_bits()
                != adjusted_pressures[index].value.to_bits()
            {
                return Err(Error::Numerical(
                    "initial volume protected pressure changed",
                ));
            }
        }
        working.port_states()?;
        let combined_residual =
            (working.total_volume().value - target_total.value) + external_volume.value;
        let adjustment = working.circuit.volumes[compartment] - previous;
        if !combined_residual.is_finite()
            || !adjustment.is_finite()
            || combined_residual.abs() > tolerance.value
        {
            return Err(Error::Numerical("initial volume balance tolerance"));
        }
        Ok(InitialVolumeBalance {
            circulation: working,
            compartment_adjustment: Volume::new::<cubic_meter>(adjustment),
            combined_residual: Volume::new::<cubic_meter>(combined_residual),
        })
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
        if !self.external_links.is_empty() {
            return Err(Error::InvalidInput(
                "circulation requires declared external coupling",
            ));
        }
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

#[cfg(test)]
mod pending_tests {
    use super::*;
    use hemo_core::boundary::Compliance;
    use hemo_solver_0d::circuit::{Compartment, PressureLaw};

    #[test]
    fn unarmed_pending_boundary_refuses_rhs_without_modifying_output() {
        let compartment = Compartment {
            unstressed_volume: Volume::new::<cubic_meter>(1e-4),
            pressure_law: PressureLaw::Vascular {
                compliance: Compliance::from_si(1e-8).unwrap(),
                reference_pressure: Pressure::new::<pascal>(0.),
            },
        };
        let model = ClosedLoop::new_components(vec![compartment; 2], vec![]).unwrap();
        let mut boundary = CircuitBoundary {
            model,
            volumes: vec![1e-4; 2],
            bindings: vec![],
            lookup: vec![],
            step_limit: 0.001,
            external_pending: true,
            external_armed: false,
        };
        let mut derivative = [42., 43.];
        assert!(matches!(
            boundary.rhs(0., &[], &mut derivative),
            Err(Error::InvalidInput(
                "circulation requires declared external coupling"
            ))
        ));
        assert_eq!(derivative, [42., 43.]);
        boundary.external_armed = true;
        boundary.rhs(0., &[], &mut derivative).unwrap();
        assert_eq!(derivative, [0., 0.]);
    }
}
