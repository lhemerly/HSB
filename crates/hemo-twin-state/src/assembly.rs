//! Bounded, deterministic conversion of anatomical branches to uniform vessels.
mod terminals;
use hemo_core::uom::si::{
    area::square_meter, length::meter, time::second, volume::cubic_meter,
    volume_rate::cubic_meter_per_second,
};
use hemo_core::{
    Area, DynamicViscosity, Error, Length, MassDensity, Pressure, Result, Time, Volume, VolumeRate,
    boundary::{FlowRestriction, Resistance, WindkesselRcr},
    error::positive,
    wall::ElasticWall,
    waveform::Waveform,
};
use hemo_coupling::{Circulation, CirculationOptions, PortConnection};
use hemo_geom::{Point3, Vector3, centerline::CenterlineGraph};
use hemo_intervene::revision::AnatomyRevision;
use hemo_solver_0d::circuit::ClosedLoop;
use hemo_solver_1d::{
    Boundary, CellState, Tube,
    coupling::{JunctionModel, VesselEnd},
    network::{
        AdvanceBudget, Network, NetworkAdvance, NetworkNode, NetworkOptions, NetworkSegment,
    },
};
use std::collections::BTreeMap;
pub(crate) use terminals::TerminalArchive;

/// Geometry and material port. Implementations must be deterministic during a
/// build. Radii are read from the graph and explicitly approximated as circles.
pub trait NetworkAnatomy {
    fn centerlines(&self) -> &CenterlineGraph;
    fn wall_at(&self, branch: u32, s: f64) -> Result<ElasticWall>;
    fn material_boundaries(&self, branch: u32) -> Result<Vec<f64>>;
    fn restriction(&self, branch: u32) -> Result<FlowRestriction>;
    fn sealed_terminal(&self, _port: BranchPort) -> Result<bool> {
        Ok(false)
    }
}
impl NetworkAnatomy for AnatomyRevision {
    fn centerlines(&self) -> &CenterlineGraph {
        self.centerlines()
    }
    fn wall_at(&self, branch: u32, s: f64) -> Result<ElasticWall> {
        Ok(self.section(branch, s)?.wall)
    }
    fn material_boundaries(&self, branch: u32) -> Result<Vec<f64>> {
        Ok(self
            .wall_patches()
            .iter()
            .filter(|p| p.interval().branch_id() == branch)
            .flat_map(|p| [p.interval().start_s(), p.interval().end_s()])
            .collect())
    }
    fn restriction(&self, branch: u32) -> Result<FlowRestriction> {
        Ok(self.section(branch, 0.5)?.restriction)
    }
    fn sealed_terminal(&self, port: BranchPort) -> Result<bool> {
        Ok(self
            .terminal(port.branch_id, port.end == VesselEnd::End)?
            .sealed)
    }
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub struct BranchPort {
    pub branch_id: u32,
    pub end: VesselEnd,
}
#[derive(Debug, Clone)]
pub enum TerminalCondition {
    /// Flow is signed in this branch's start-to-end orientation, at either end.
    Flow(Waveform),
    Pressure(Waveform),
    Transmissive,
    Closed,
    Circuit(CircuitPort),
    Rcr {
        parameters: WindkesselRcr,
        initial_capacitor_pressure: Pressure,
    },
}
#[derive(Debug, Clone)]
pub struct BoundaryConditions {
    entries: BTreeMap<BranchPort, TerminalCondition>,
    circuit: Option<CircuitConfiguration>,
}
/// Explicit initial circuit, rebuilt with the arteries on every anatomy revision.
#[derive(Debug, Clone)]
pub struct CircuitConfiguration {
    pub model: ClosedLoop,
    pub initial_volumes: Vec<Volume>,
    pub options: CirculationOptions,
}
#[derive(Debug, Clone, Copy)]
pub struct CircuitPort {
    pub compartment: usize,
    pub vessel_to_compartment: Resistance,
    pub compartment_to_vessel: Resistance,
}
impl BoundaryConditions {
    pub fn new(entries: Vec<(BranchPort, TerminalCondition)>) -> Result<Self> {
        if entries.len() > 100_000 {
            return Err(Error::ResourceLimit("terminal condition count"));
        }
        let mut map = BTreeMap::new();
        for (port, condition) in entries {
            if matches!(condition, TerminalCondition::Circuit(_)) {
                return Err(Error::InvalidInput(
                    "circuit ports require a closed circulation",
                ));
            }
            if let TerminalCondition::Rcr {
                parameters,
                initial_capacitor_pressure,
            } = &condition
            {
                parameters.validate()?;
                if !initial_capacitor_pressure.value.is_finite() {
                    return Err(Error::InvalidInput("initial capacitor pressure"));
                }
            }
            if map.insert(port, condition).is_some() {
                return Err(Error::InvalidInput("duplicate terminal condition"));
            }
        }
        Ok(Self {
            entries: map,
            circuit: None,
        })
    }
    /// Every unsealed terminal must have exactly one circuit connection.
    /// Fixed-flow, pressure and RCR reservoirs cannot be mixed into a closed loop.
    pub fn closed_circulation(
        circuit: CircuitConfiguration,
        ports: Vec<(BranchPort, CircuitPort)>,
    ) -> Result<Self> {
        if ports.is_empty() || ports.len() > 4096 {
            return Err(Error::ResourceLimit("closed circulation port count"));
        }
        let mut entries = BTreeMap::new();
        for (port, connection) in ports {
            if entries
                .insert(port, TerminalCondition::Circuit(connection))
                .is_some()
            {
                return Err(Error::InvalidInput("duplicate circuit port"));
            }
        }
        Ok(Self {
            entries,
            circuit: Some(circuit),
        })
    }
    pub fn entries(&self) -> &BTreeMap<BranchPort, TerminalCondition> {
        &self.entries
    }
    /// The original circuit and initial state, when this is a closed circulation.
    pub fn circuit(&self) -> Option<&CircuitConfiguration> {
        self.circuit.as_ref()
    }
    /// Add explicitly sealed terminals, including to a closed circulation.
    /// Existing entries cannot be silently overwritten.
    pub fn with_closed_ports(mut self, ports: Vec<BranchPort>) -> Result<Self> {
        if self.entries.len().saturating_add(ports.len()) > 100_000 {
            return Err(Error::ResourceLimit("terminal condition count"));
        }
        for port in ports {
            if self
                .entries
                .insert(port, TerminalCondition::Closed)
                .is_some()
            {
                return Err(Error::InvalidInput("duplicate terminal condition"));
            }
        }
        Ok(self)
    }
}
#[derive(Debug, Clone, Copy)]
pub struct AssemblyOptions {
    pub density: MassDensity,
    pub viscosity: DynamicViscosity,
    /// Reference and initial pressure in every vessel; all initial flows are zero.
    pub reference_pressure: Pressure,
    pub maximum_segment_length: Length,
    pub minimum_segment_length: Length,
    pub target_cell_length: Length,
    pub maximum_segments: usize,
    pub junction_model: JunctionModel,
    pub network: NetworkOptions,
}
impl Default for AssemblyOptions {
    fn default() -> Self {
        use hemo_core::uom::si::{
            dynamic_viscosity::pascal_second, mass_density::kilogram_per_cubic_meter,
            pressure::pascal,
        };
        Self {
            density: MassDensity::new::<kilogram_per_cubic_meter>(1060.0),
            viscosity: DynamicViscosity::new::<pascal_second>(0.004),
            reference_pressure: Pressure::new::<pascal>(10_000.0),
            maximum_segment_length: Length::new::<meter>(0.005),
            minimum_segment_length: Length::new::<meter>(1e-6),
            target_cell_length: Length::new::<meter>(0.0005),
            maximum_segments: 100_000,
            junction_model: JunctionModel::TotalPressure,
            network: NetworkOptions::default(),
        }
    }
}
impl AssemblyOptions {
    fn validate(self) -> Result<()> {
        for value in [
            self.density.value,
            self.viscosity.value,
            self.maximum_segment_length.value,
            self.minimum_segment_length.value,
            self.target_cell_length.value,
        ] {
            positive(value, "invalid anatomical network parameters")?;
        }
        if !self.reference_pressure.value.is_finite()
            || self.minimum_segment_length > self.maximum_segment_length
            || !(1..=100_000).contains(&self.maximum_segments)
            || !(8..=5_000_000).contains(&self.network.maximum_cells)
        {
            return Err(Error::InvalidInput("invalid anatomical network limits"));
        }
        Ok(())
    }
}
#[derive(Debug, Clone)]
pub struct NetworkConfiguration {
    pub boundaries: BoundaryConditions,
    pub assembly: AssemblyOptions,
}
impl NetworkConfiguration {
    /// Follow surviving terminal identities and assign Closed to new cut ends.
    /// Removed terminals cannot donate conditions to a new cut with the same
    /// branch ID. Restoring an absent original terminal requires saved conditions;
    /// DigitalTwin maintains that archive across revision selection.
    pub fn for_revision(&self, source: &AnatomyRevision, target: &AnatomyRevision) -> Result<Self> {
        TerminalArchive::new(source, self)?.for_revision(self, target)
    }
}

/// Explicit area and caller-provided non-identifying provenance label. The
/// label is not authenticated and is retained only in the assembled object.
#[derive(Debug, Clone, Copy)]
pub struct ReferenceAreaPlane {
    pub origin_m: Point3<f64>,
    pub unit_normal: Vector3<f64>,
}
#[derive(Debug, Clone)]
pub struct SuppliedReferenceArea {
    pub area: Area,
    pub provenance: String,
    /// Explicit source plane, or None when the caller's source has no plane.
    pub plane: Option<ReferenceAreaPlane>,
}
#[derive(Debug, Clone)]
pub enum ReferenceAreaSource {
    CenterlineClearanceCircle,
    CallerSupplied {
        provenance: String,
        plane: Option<ReferenceAreaPlane>,
    },
}
#[derive(Debug, Clone)]
pub struct ReferenceAreaRecord {
    pub segment_id: u32,
    pub branch_id: u32,
    pub normalized_s: f64,
    pub area: Area,
    pub source: ReferenceAreaSource,
}

#[derive(Debug, Clone, Copy)]
pub struct SegmentLocation {
    pub segment_id: u32,
    pub branch_id: u32,
    pub start_s: f64,
    pub end_s: f64,
}
#[derive(Debug, Clone)]
pub struct BranchFrame {
    pub branch_id: u32,
    pub inlet_pressure: Pressure,
    pub outlet_pressure: Pressure,
    pub inlet_flow: VolumeRate,
    pub outlet_flow: VolumeRate,
    pub lumen_volume: Volume,
}
#[derive(Debug, Clone)]
pub struct NetworkFrame {
    pub time_seconds: f64,
    pub branches: Vec<BranchFrame>,
    pub circuit: Option<CircuitFrame>,
}
#[derive(Debug, Clone)]
pub struct CircuitFrame {
    /// Array order is the submitted compartment index; no anatomical labels inferred.
    pub pressures: Vec<Pressure>,
    pub volumes: Vec<Volume>,
    pub total_circulation_volume: Volume,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum ModelKind {
    Wave1d,
    Coupled0d1d,
}
impl ModelKind {
    pub fn as_str(self) -> &'static str {
        match self {
            Self::Wave1d => "wave1d",
            Self::Coupled0d1d => "coupled0d1d",
        }
    }
}
#[derive(Debug, Clone)]
enum Hemodynamics {
    Prescribed(Network),
    Closed(Circulation),
}
#[derive(Debug, Clone)]
pub struct AssembledNetwork {
    hemodynamics: Hemodynamics,
    pub(crate) centerline_sha256: String,
    locations: Vec<SegmentLocation>,
    reference_areas: Vec<ReferenceAreaRecord>,
    /// Segment indices in proximal-to-distal order, keyed by anatomical branch ID.
    branches: BTreeMap<u32, Vec<usize>>,
    terminal_nodes: BTreeMap<BranchPort, usize>,
    external: BTreeMap<usize, TerminalCondition>,
}
impl AssembledNetwork {
    /// In-memory construction record; not a persisted or authenticated manifest.
    pub fn reference_areas(&self) -> &[ReferenceAreaRecord] {
        &self.reference_areas
    }
    pub fn network(&self) -> &Network {
        match &self.hemodynamics {
            Hemodynamics::Prescribed(network) => network,
            Hemodynamics::Closed(circulation) => circulation.network(),
        }
    }
    pub fn model_kind(&self) -> ModelKind {
        match self.hemodynamics {
            Hemodynamics::Prescribed(_) => ModelKind::Wave1d,
            Hemodynamics::Closed(_) => ModelKind::Coupled0d1d,
        }
    }
    pub fn circulation(&self) -> Option<&Circulation> {
        match &self.hemodynamics {
            Hemodynamics::Prescribed(_) => None,
            Hemodynamics::Closed(circulation) => Some(circulation),
        }
    }
    /// Branch and compartment records share the same per-run output budget.
    pub fn frame_record_count(&self) -> usize {
        self.branch_count() + self.circulation().map_or(0, |c| c.volumes_m3().len())
    }
    pub fn locations(&self) -> &[SegmentLocation] {
        &self.locations
    }
    pub fn terminal_nodes(&self) -> &BTreeMap<BranchPort, usize> {
        &self.terminal_nodes
    }
    pub fn branch_count(&self) -> usize {
        self.branches.len()
    }
    pub fn advance(&mut self, duration: Time) -> Result<NetworkAdvance> {
        self.advance_controlled(duration, || Ok(()))
    }
    pub fn advance_controlled(
        &mut self,
        duration: Time,
        control: impl Fn() -> Result<()>,
    ) -> Result<NetworkAdvance> {
        match &mut self.hemodynamics {
            Hemodynamics::Prescribed(network) => network.advance_controlled(
                duration,
                |node, t| boundary(&self.external, node, t),
                control,
            ),
            Hemodynamics::Closed(circulation) => circulation
                .advance_bounded(
                    duration,
                    control,
                    AdvanceBudget {
                        maximum_steps: usize::MAX,
                        maximum_attempts: usize::MAX,
                    },
                )
                .map(|advance| advance.network),
        }
    }
    pub fn advance_bounded(
        &mut self,
        duration: Time,
        control: impl Fn() -> Result<()>,
        budget: AdvanceBudget,
    ) -> Result<NetworkAdvance> {
        match &mut self.hemodynamics {
            Hemodynamics::Prescribed(network) => network.advance_bounded(
                duration,
                |node, t| boundary(&self.external, node, t),
                control,
                budget,
            ),
            Hemodynamics::Closed(circulation) => circulation
                .advance_bounded(duration, control, budget)
                .map(|advance| advance.network),
        }
    }
    pub fn frame(&self) -> Result<NetworkFrame> {
        let network = self.network();
        let ports = match &self.hemodynamics {
            Hemodynamics::Prescribed(network) => {
                network.boundary_states(|node, t| boundary(&self.external, node, t))?
            }
            Hemodynamics::Closed(circulation) => circulation.boundary_states()?,
        };
        let circuit = self
            .circulation()
            .map(|c| -> Result<_> {
                Ok(CircuitFrame {
                    pressures: c.pressures()?,
                    volumes: c
                        .volumes_m3()
                        .iter()
                        .copied()
                        .map(Volume::new::<cubic_meter>)
                        .collect(),
                    total_circulation_volume: c.total_volume(),
                })
            })
            .transpose()?;
        let mut branches = Vec::with_capacity(self.branches.len());
        for (&branch_id, pieces) in &self.branches {
            let first = pieces[0];
            let last = *pieces.last().expect("nonempty branch");
            branches.push(BranchFrame {
                branch_id,
                inlet_pressure: network.segments()[first]
                    .vessel()
                    .tube()
                    .pressure(ports[first].start.area)?,
                outlet_pressure: network.segments()[last]
                    .vessel()
                    .tube()
                    .pressure(ports[last].end.area)?,
                inlet_flow: ports[first].start.flow,
                outlet_flow: ports[last].end.flow,
                lumen_volume: Volume::new::<cubic_meter>(
                    pieces
                        .iter()
                        .map(|&i| network.segments()[i].vessel().volume_m3())
                        .sum(),
                ),
            });
        }
        Ok(NetworkFrame {
            time_seconds: network.time_seconds(),
            branches,
            circuit,
        })
    }
}
fn boundary(
    external: &BTreeMap<usize, TerminalCondition>,
    node: usize,
    time: f64,
) -> Result<Boundary> {
    let t = Time::new::<second>(time);
    match external.get(&node) {
        Some(TerminalCondition::Flow(w)) => Ok(Boundary::Flow(VolumeRate::new::<
            cubic_meter_per_second,
        >(w.sample(t)?))),
        Some(TerminalCondition::Pressure(w)) => Ok(Boundary::Pressure(Pressure::new::<
            hemo_core::uom::si::pressure::pascal,
        >(w.sample(t)?))),
        Some(TerminalCondition::Transmissive) => Ok(Boundary::Transmissive),
        _ => Err(Error::InvalidInput("unknown external network boundary")),
    }
}

pub fn assemble(
    anatomy: &impl NetworkAnatomy,
    configuration: &NetworkConfiguration,
) -> Result<AssembledNetwork> {
    assemble_impl(anatomy, configuration, None)
}

/// Build with explicit per-segment midpoint areas instead of circular clearance.
/// The callback must be deterministic and free of effects. Errors abort the
/// entire build; no fallback is applied. This is a native research interface.
pub fn assemble_with_reference_areas(
    anatomy: &impl NetworkAnatomy,
    configuration: &NetworkConfiguration,
    provider: &impl Fn(u32, f64) -> Result<SuppliedReferenceArea>,
) -> Result<AssembledNetwork> {
    assemble_impl(anatomy, configuration, Some(provider))
}

fn assemble_impl(
    anatomy: &impl NetworkAnatomy,
    configuration: &NetworkConfiguration,
    provider: Option<&dyn Fn(u32, f64) -> Result<SuppliedReferenceArea>>,
) -> Result<AssembledNetwork> {
    let options = configuration.assembly;
    options.validate()?;
    let graph = anatomy.centerlines();
    let mut endpoint_ports: BTreeMap<usize, Vec<BranchPort>> = BTreeMap::new();
    for branch in graph.branches() {
        endpoint_ports
            .entry(branch.nodes[0])
            .or_default()
            .push(BranchPort {
                branch_id: branch.id,
                end: VesselEnd::Start,
            });
        endpoint_ports
            .entry(*branch.nodes.last().expect("validated branch"))
            .or_default()
            .push(BranchPort {
                branch_id: branch.id,
                end: VesselEnd::End,
            });
    }
    if endpoint_ports.len() > 100_000 {
        return Err(Error::ResourceLimit("anatomical network nodes"));
    }
    let endpoint_nodes = endpoint_ports
        .keys()
        .enumerate()
        .map(|(i, &node)| (node, i))
        .collect::<BTreeMap<_, _>>();
    let mut nodes = Vec::with_capacity(endpoint_ports.len());
    let mut terminal_nodes = BTreeMap::new();
    let mut external = BTreeMap::new();
    for (index, ports) in endpoint_ports.values().enumerate() {
        let node = if ports.len() == 1 {
            let port = ports[0];
            let condition = configuration
                .boundaries
                .entries
                .get(&port)
                .ok_or(Error::InvalidInput("missing terminal boundary"))?;
            if anatomy.sealed_terminal(port)? && !matches!(condition, TerminalCondition::Closed) {
                return Err(Error::InvalidInput("resection terminal must remain sealed"));
            }
            terminal_nodes.insert(port, index);
            match condition {
                TerminalCondition::Closed => NetworkNode::Closed,
                TerminalCondition::Rcr {
                    parameters,
                    initial_capacitor_pressure,
                } => NetworkNode::Rcr {
                    parameters: *parameters,
                    initial_capacitor_pressure: *initial_capacitor_pressure,
                },
                _ => {
                    external.insert(index, condition.clone());
                    NetworkNode::External
                }
            }
        } else {
            NetworkNode::Junction(options.junction_model)
        };
        nodes.push(node);
    }
    if terminal_nodes.len() != configuration.boundaries.entries.len() {
        return Err(Error::InvalidInput(
            "condition does not refer to a terminal branch port",
        ));
    }
    let mut ordered = graph.branches().iter().collect::<Vec<_>>();
    ordered.sort_by_key(|b| b.id);
    let mut segments = Vec::new();
    let mut locations = Vec::new();
    let mut reference_areas = Vec::new();
    let mut branches = BTreeMap::new();
    let mut restrictions = Vec::new();
    let mut total_cells = 0;
    for branch in ordered {
        let length = graph.branch_length_m(branch.id)?;
        let restriction = anatomy.restriction(branch.id)?;
        restriction.validate()?;
        let mut knots = anatomy.material_boundaries(branch.id)?;
        if knots.len() > 100_000 {
            return Err(Error::ResourceLimit("material interval count"));
        }
        if knots
            .iter()
            .any(|s| !s.is_finite() || !(0.0..=1.0).contains(s))
        {
            return Err(Error::InvalidInput("invalid material interval"));
        }
        knots.extend([0.0, 1.0]);
        knots.sort_by(f64::total_cmp);
        knots.dedup();
        let mut cuts = vec![0.0];
        // Subdivide each hard material interval independently. This avoids
        // near-coincident uniform-grid cuts creating arbitrarily tiny vessels.
        for interval in knots.windows(2) {
            let physical_length = length * (interval[1] - interval[0]);
            if physical_length < options.minimum_segment_length.value {
                return Err(Error::InvalidInput(
                    "material interval shorter than minimum segment length",
                ));
            }
            let pieces = (physical_length / options.maximum_segment_length.value)
                .ceil()
                .max(1.0);
            if !pieces.is_finite()
                || pieces > options.maximum_segments as f64
                || segments.len() + cuts.len() - 1 + pieces as usize > options.maximum_segments
            {
                return Err(Error::ResourceLimit("anatomical network segments"));
            }
            for i in 1..=pieces as usize {
                cuts.push(if i == pieces as usize {
                    interval[1]
                } else {
                    interval[0] + (interval[1] - interval[0]) * i as f64 / pieces
                });
            }
        }
        let mut indices = Vec::with_capacity(cuts.len() - 1);
        let mut start_node = endpoint_nodes[&branch.nodes[0]];
        for (i, interval) in cuts.windows(2).enumerate() {
            let end_node = if i + 2 == cuts.len() {
                endpoint_nodes[branch.nodes.last().expect("validated branch")]
            } else {
                let index = nodes.len();
                if index >= 100_000 {
                    return Err(Error::ResourceLimit("anatomical network nodes"));
                }
                nodes.push(NetworkNode::Junction(options.junction_model));
                index
            };
            let piece_length = length * (interval[1] - interval[0]);
            if piece_length < options.minimum_segment_length.value {
                return Err(Error::InvalidInput(
                    "subdivision shorter than minimum segment length",
                ));
            }
            let count = (piece_length / options.target_cell_length.value)
                .ceil()
                .max(8.0);
            if !count.is_finite()
                || count > 100_000.0
                || total_cells + count as usize > options.network.maximum_cells
            {
                return Err(Error::ResourceLimit("anatomical network cells"));
            }
            total_cells += count as usize;
            let s = 0.5 * (interval[0] + interval[1]);
            let (area, source) = if let Some(provider) = provider {
                let supplied = provider(branch.id, s)?;
                positive(
                    supplied.area.value,
                    "reference area must be finite and positive",
                )?;
                if supplied.provenance.trim().is_empty()
                    || supplied.provenance.len() > 128
                    || supplied.provenance.chars().any(char::is_control)
                {
                    return Err(Error::InvalidInput("reference area provenance"));
                }
                if let Some(plane) = supplied.plane {
                    if plane
                        .origin_m
                        .coords
                        .iter()
                        .any(|x| !x.is_finite() || x.abs() > 1e6)
                        || plane.unit_normal.iter().any(|x| !x.is_finite())
                        || (plane.unit_normal.norm() - 1.).abs() > 1e-10
                    {
                        return Err(Error::InvalidInput("reference area plane"));
                    }
                }
                (
                    supplied.area,
                    ReferenceAreaSource::CallerSupplied {
                        provenance: supplied.provenance,
                        plane: supplied.plane,
                    },
                )
            } else {
                let radius = graph.sample(branch.id, s)?.radius_m;
                (
                    Area::new::<square_meter>(std::f64::consts::PI * radius.powi(2)),
                    ReferenceAreaSource::CenterlineClearanceCircle,
                )
            };
            let tube = Tube::from_wall(
                Length::new::<meter>(piece_length),
                area,
                options.reference_pressure,
                anatomy.wall_at(branch.id, s)?,
                options.density,
                options.viscosity,
            )?;
            let id = segments.len() as u32;
            reference_areas.push(ReferenceAreaRecord {
                segment_id: id,
                branch_id: branch.id,
                normalized_s: s,
                area,
                source,
            });
            indices.push(segments.len());
            segments.push(NetworkSegment::new(
                id,
                start_node,
                end_node,
                tube,
                vec![
                    CellState {
                        area,
                        flow: VolumeRate::new::<cubic_meter_per_second>(0.0)
                    };
                    count as usize
                ],
            )?);
            locations.push(SegmentLocation {
                segment_id: id,
                branch_id: branch.id,
                start_s: interval[0],
                end_s: interval[1],
            });
            if !matches!(restriction, FlowRestriction::Closed) || i + 2 == cuts.len() {
                restrictions.push((id, restriction));
            }
            start_node = end_node;
        }
        branches.insert(branch.id, indices);
    }
    let mut network = Network::new(segments, nodes, options.network)?;
    for (id, restriction) in restrictions {
        network.set_restriction(id, restriction)?;
    }
    let hemodynamics = if let Some(circuit) = &configuration.boundaries.circuit {
        let ports = external
            .iter()
            .map(|(&network_node, condition)| {
                let TerminalCondition::Circuit(port) = condition else {
                    return Err(Error::InvalidInput(
                        "non-circuit terminal in closed circulation",
                    ));
                };
                Ok(PortConnection {
                    network_node,
                    compartment: port.compartment,
                    vessel_to_compartment: port.vessel_to_compartment,
                    compartment_to_vessel: port.compartment_to_vessel,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        if ports.is_empty() {
            return Err(Error::InvalidInput(
                "closed circulation requires at least one retained circuit port",
            ));
        }
        Hemodynamics::Closed(Circulation::new(
            network,
            circuit.model.clone(),
            &circuit.initial_volumes,
            ports,
            circuit.options,
        )?)
    } else {
        Hemodynamics::Prescribed(network)
    };
    let assembled = AssembledNetwork {
        hemodynamics,
        centerline_sha256: crate::reference_area_manifest::centerline_sha256(graph),
        locations,
        reference_areas,
        branches,
        terminal_nodes,
        external,
    };
    assembled.frame()?;
    Ok(assembled)
}
