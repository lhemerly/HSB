//! Synchronized MacCormack vessels and Heun RCR capacitors. Boundary mass flux
//! is shared at both stages; a failed advance commits no state or clock change.
pub mod checkpoint;

use crate::{
    Boundary, BoundarySample, CellState, SpatialStep, Tube, Vessel,
    coupling::{
        CharacteristicPort, CouplingOptions, JunctionModel, VesselEnd, solve_junction, solve_rcr,
        solve_resistive,
    },
    dynamics::{BoundaryDynamics, BoundaryExchange, ExternalBoundary, ExternalPort, Prescribed},
    stable_dt, validate_state,
};
use hemo_core::uom::si::{
    pressure::pascal, volume::cubic_meter, volume_rate::cubic_meter_per_second,
};
use hemo_core::{
    Error, Pressure, Result, Time, Volume, VolumeRate,
    boundary::{FlowRestriction, WindkesselRcr},
    error::positive,
};
use std::collections::{HashMap, HashSet};

#[derive(Debug, Clone, Copy)]
pub enum NetworkNode {
    Junction(JunctionModel),
    /// A degree-one node controlled by the advance/sampling callback.
    External,
    Closed,
    Rcr {
        parameters: WindkesselRcr,
        initial_capacitor_pressure: Pressure,
    },
}
#[derive(Debug, Clone)]
pub struct NetworkSegment {
    id: u32,
    start_node: usize,
    end_node: usize,
    vessel: Vessel,
    restriction: FlowRestriction,
}
impl NetworkSegment {
    pub fn new(
        id: u32,
        start_node: usize,
        end_node: usize,
        tube: Tube,
        initial: Vec<CellState>,
    ) -> Result<Self> {
        if start_node == end_node {
            return Err(Error::InvalidInput("network segment endpoints coincide"));
        }
        Ok(Self {
            id,
            start_node,
            end_node,
            vessel: Vessel::new(tube, initial, Default::default())?,
            restriction: FlowRestriction::ResistanceMultiplier(1.0),
        })
    }
    pub fn id(&self) -> u32 {
        self.id
    }
    pub fn start_node(&self) -> usize {
        self.start_node
    }
    pub fn end_node(&self) -> usize {
        self.end_node
    }
    pub fn vessel(&self) -> &Vessel {
        &self.vessel
    }
    pub fn restriction(&self) -> FlowRestriction {
        self.restriction
    }
    fn drag(&self) -> f64 {
        match self.restriction {
            FlowRestriction::ResistanceMultiplier(m) => m,
            FlowRestriction::Closed => 1.0,
        }
    }
}
#[derive(Debug, Clone, Copy)]
pub struct NetworkOptions {
    pub cfl: f64,
    pub maximum_steps: usize,
    /// Includes attempts rejected by the predictor-stage CFL check.
    pub maximum_attempts: usize,
    pub maximum_cells: usize,
    pub coupling: CouplingOptions,
    /// Linear extrapolation of the outgoing invariant to the boundary face.
    pub extrapolate_characteristics: bool,
}
impl Default for NetworkOptions {
    fn default() -> Self {
        Self {
            cfl: 0.5,
            maximum_steps: 1_000_000,
            maximum_attempts: 2_000_000,
            maximum_cells: 1_000_000,
            coupling: Default::default(),
            extrapolate_characteristics: true,
        }
    }
}
#[derive(Debug, Clone, Default)]
pub struct NetworkAdvance {
    pub steps: usize,
    pub attempts: usize,
    /// Signed flow into the vessel domain through External nodes.
    pub external_volume_in: Volume,
    /// Signed flow from RCR capacitors into their distal pressure reservoirs.
    pub distal_volume_out: Volume,
    pub volume_balance_error: Volume,
    pub maximum_junction_flow_residual_m3_s: f64,
    pub maximum_junction_head_mismatch_pa: f64,
    /// Complete accepted substep durations when there are at most 64 steps.
    /// `None` means the advance exceeded that bound; no partial trace is exposed.
    pub accepted_step_durations_seconds: Option<Vec<f64>>,
}
/// Per-call limits can tighten a network's configured limits, for example when
/// consuming one shared budget across many requested output intervals.
#[derive(Debug, Clone, Copy)]
pub struct AdvanceBudget {
    pub maximum_steps: usize,
    pub maximum_attempts: usize,
}
#[derive(Debug, Clone, Copy)]
pub struct SegmentBoundaryStates {
    pub segment_id: u32,
    pub start: CellState,
    pub end: CellState,
}
#[derive(Debug, Clone, Copy)]
struct Port {
    segment: usize,
    end: VesselEnd,
}
#[derive(Debug, Clone)]
pub struct Network {
    segments: Vec<NetworkSegment>,
    nodes: Vec<NetworkNode>,
    ports: Vec<Vec<Port>>,
    lookup: HashMap<u32, usize>,
    capacitor_pa: Vec<f64>,
    time_seconds: f64,
    options: NetworkOptions,
}
struct Stage {
    boundaries: Vec<[BoundarySample; 2]>,
    capacitor_rhs: Vec<f64>,
    external_in: f64,
    distal_out: f64,
    max_flow_residual: f64,
    max_head_mismatch: f64,
    exchanges: Vec<BoundaryExchange>,
}
impl Network {
    pub fn new(
        segments: Vec<NetworkSegment>,
        nodes: Vec<NetworkNode>,
        options: NetworkOptions,
    ) -> Result<Self> {
        options.coupling.validate()?;
        if !options.cfl.is_finite()
            || options.cfl <= 0.0
            || options.cfl > 0.9
            || options.maximum_steps == 0
            || options.maximum_attempts < options.maximum_steps
            || !(8..=5_000_000).contains(&options.maximum_cells)
        {
            return Err(Error::InvalidInput("invalid network solver limits"));
        }
        if segments.is_empty()
            || segments.len() > 100_000
            || nodes.is_empty()
            || nodes.len() > 100_000
        {
            return Err(Error::ResourceLimit("network size"));
        }
        if segments.iter().map(|s| s.vessel.state.len()).sum::<usize>() > options.maximum_cells {
            return Err(Error::ResourceLimit("network cell count"));
        }
        let mut ports = vec![Vec::new(); nodes.len()];
        let mut ids = HashSet::new();
        let mut lookup = HashMap::new();
        let density = segments[0].vessel.tube.density.value;
        for (i, s) in segments.iter().enumerate() {
            if s.start_node >= nodes.len() || s.end_node >= nodes.len() || !ids.insert(s.id) {
                return Err(Error::InvalidInput(
                    "invalid network segment identity or endpoints",
                ));
            }
            if (s.vessel.tube.density.value / density - 1.0).abs() > 1e-12 {
                return Err(Error::InvalidInput("network density mismatch"));
            }
            ports[s.start_node].push(Port {
                segment: i,
                end: VesselEnd::Start,
            });
            ports[s.end_node].push(Port {
                segment: i,
                end: VesselEnd::End,
            });
            lookup.insert(s.id, i);
        }
        let mut capacitor_pa = vec![0.0; nodes.len()];
        for (i, node) in nodes.iter().enumerate() {
            let degree = ports[i].len();
            if (matches!(node, NetworkNode::Junction(_)) && !(2..=1024).contains(&degree))
                || (!matches!(node, NetworkNode::Junction(_)) && degree != 1)
            {
                return Err(Error::InvalidInput(
                    "network node degree does not match its boundary kind",
                ));
            }
            if let NetworkNode::Rcr {
                parameters,
                initial_capacitor_pressure,
            } = node
            {
                parameters.validate()?;
                if !initial_capacitor_pressure.value.is_finite() {
                    return Err(Error::InvalidInput("invalid initial RCR pressure"));
                }
                capacitor_pa[i] = initial_capacitor_pressure.value;
            }
        }
        let network = Self {
            segments,
            nodes,
            ports,
            lookup,
            capacitor_pa,
            time_seconds: 0.0,
            options,
        };
        network.validate_volume()?;
        Ok(network)
    }
    pub fn segments(&self) -> &[NetworkSegment] {
        &self.segments
    }
    pub fn nodes(&self) -> &[NetworkNode] {
        &self.nodes
    }
    pub fn segment(&self, id: u32) -> Option<&NetworkSegment> {
        self.lookup.get(&id).map(|&i| &self.segments[i])
    }
    pub fn time_seconds(&self) -> f64 {
        self.time_seconds
    }
    pub fn capacitor_pressure(&self, node: usize) -> Option<Pressure> {
        matches!(self.nodes.get(node), Some(NetworkNode::Rcr { .. }))
            .then(|| Pressure::new::<pascal>(self.capacitor_pa[node]))
    }
    pub fn vessel_volume(&self) -> Volume {
        Volume::new::<cubic_meter>(self.segments.iter().map(|s| s.vessel.volume_m3()).sum())
    }
    /// Vessel volume plus C*(Pc-Pvenous). Capacitor storage is a signed excess
    /// relative to the distal pressure, not an inferred absolute blood volume.
    pub fn stored_volume(&self) -> Volume {
        let extra = self
            .nodes
            .iter()
            .enumerate()
            .map(|(i, node)| match node {
                NetworkNode::Rcr { parameters, .. } => {
                    parameters.compliance.si()
                        * (self.capacitor_pa[i] - parameters.venous_pressure.value)
                }
                _ => 0.0,
            })
            .sum::<f64>();
        self.vessel_volume() + Volume::new::<cubic_meter>(extra)
    }
    fn validate_volume(&self) -> Result<()> {
        if !self.vessel_volume().value.is_finite() || !self.stored_volume().value.is_finite() {
            return Err(Error::Numerical("network storage overflow"));
        }
        Ok(())
    }
    /// A finite multiplier scales distributed viscous drag. Complete closure
    /// blocks this segment's distal port while retaining its lumen storage and
    /// upstream connection. No time step or geometry is changed here.
    pub fn set_restriction(&mut self, id: u32, restriction: FlowRestriction) -> Result<()> {
        restriction.validate()?;
        let &i = self
            .lookup
            .get(&id)
            .ok_or(Error::InvalidInput("unknown restricted segment"))?;
        self.segments[i].restriction = restriction;
        Ok(())
    }
    pub fn boundary_states(
        &self,
        external: impl Fn(usize, f64) -> Result<Boundary>,
    ) -> Result<Vec<SegmentBoundaryStates>> {
        self.boundary_states_coupled(&Prescribed(&external), || Ok(()))
    }
    /// Sample the same joint boundary contract used at both integration stages.
    pub fn boundary_states_coupled<D: BoundaryDynamics>(
        &self,
        dynamics: &D,
        control: impl Fn() -> Result<()>,
    ) -> Result<Vec<SegmentBoundaryStates>> {
        control()?;
        let states = self
            .segments
            .iter()
            .map(|s| s.vessel.state.as_slice())
            .collect::<Vec<_>>();
        let stage = self.resolve(
            &states,
            &self.capacitor_pa,
            self.time_seconds,
            dynamics,
            &control,
        )?;
        Ok(self
            .segments
            .iter()
            .zip(stage.boundaries)
            .map(|(s, b)| SegmentBoundaryStates {
                segment_id: s.id,
                start: CellState::from_raw([b[0].state[0], b[0].flux[0]]),
                end: CellState::from_raw([b[1].state[0], b[1].flux[0]]),
            })
            .collect())
    }
    /// Callbacks may be evaluated repeatedly during trial stages and must be
    /// deterministic for a given node/time. Only solver state is transactional.
    pub fn advance(
        &mut self,
        duration: Time,
        external: impl Fn(usize, f64) -> Result<Boundary>,
    ) -> Result<NetworkAdvance> {
        self.advance_controlled(duration, external, || Ok(()))
    }
    /// Cooperative control is polled between steps, attempts and vessel
    /// sweeps, and once immediately before commit. Errors roll back the entire
    /// requested interval. The callback must not mutate solver state.
    pub fn advance_controlled(
        &mut self,
        duration: Time,
        external: impl Fn(usize, f64) -> Result<Boundary>,
        control: impl Fn() -> Result<()>,
    ) -> Result<NetworkAdvance> {
        self.advance_bounded(
            duration,
            external,
            control,
            AdvanceBudget {
                maximum_steps: self.options.maximum_steps,
                maximum_attempts: self.options.maximum_attempts,
            },
        )
    }
    pub fn advance_bounded(
        &mut self,
        duration: Time,
        external: impl Fn(usize, f64) -> Result<Boundary>,
        control: impl Fn() -> Result<()>,
        budget: AdvanceBudget,
    ) -> Result<NetworkAdvance> {
        self.advance_coupled_bounded(duration, &mut Prescribed(&external), control, budget)
    }
    /// Advance an external ODE and the vascular network on the same stages.
    /// The ODE state and network are independently cloned, and both are replaced
    /// only after all stages, budgets, and the final control check succeed.
    pub fn advance_coupled_bounded<D: BoundaryDynamics>(
        &mut self,
        duration: Time,
        dynamics: &mut D,
        control: impl Fn() -> Result<()>,
        budget: AdvanceBudget,
    ) -> Result<NetworkAdvance> {
        control()?;
        if budget.maximum_steps == 0 || budget.maximum_attempts == 0 {
            return Err(Error::ResourceLimit("network advance budget"));
        }
        positive(duration.value, "network duration must be positive")?;
        let target = self.time_seconds + duration.value;
        if !target.is_finite() || target <= self.time_seconds {
            return Err(Error::InvalidInput("invalid network target time"));
        }
        let mut working = self.clone();
        let mut coupled = dynamics.clone();
        validate_dynamics(coupled.state(), dynamics.state().len())?;
        coupled.set_state(dynamics.state())?;
        validate_dynamics(coupled.state(), dynamics.state().len())?;
        working.options.maximum_steps = working.options.maximum_steps.min(budget.maximum_steps);
        working.options.maximum_attempts = working
            .options
            .maximum_attempts
            .min(budget.maximum_attempts);
        let report = working.advance_inner(target, &mut coupled, &control)?;
        control()?;
        working.options = self.options;
        *self = working;
        *dynamics = coupled;
        Ok(report)
    }
    fn blocked(&self, port: Port) -> bool {
        port.end == VesselEnd::End
            && matches!(
                self.segments[port.segment].restriction,
                FlowRestriction::Closed
            )
    }
    fn interior(&self, port: Port, states: &[&[[f64; 2]]]) -> [f64; 2] {
        let s = states[port.segment];
        s[if port.end == VesselEnd::Start {
            0
        } else {
            s.len() - 1
        }]
    }
    fn characteristic(&self, port: Port, states: &[&[[f64; 2]]]) -> Result<CharacteristicPort> {
        let segment = &self.segments[port.segment];
        let s = states[port.segment];
        let mut interior = self.interior(port, states);
        if self.options.extrapolate_characteristics {
            let next = s[if port.end == VesselEnd::Start {
                1
            } else {
                s.len() - 2
            }];
            let n = port.end.sign();
            let invariant =
                |v: [f64; 2]| v[1] / v[0] + n * 4.0 * segment.vessel.tube.wave_speed(v[0]);
            let w = 1.5 * invariant(interior) - 0.5 * invariant(next);
            interior[1] = interior[0] * (w - n * 4.0 * segment.vessel.tube.wave_speed(interior[0]));
        }
        validate_state(&[interior])?;
        Ok(CharacteristicPort {
            tube: segment.vessel.tube,
            interior: CellState::from_raw(interior),
            end: port.end,
        })
    }
    fn resolve<D: BoundaryDynamics>(
        &self,
        states: &[&[[f64; 2]]],
        capacitors: &[f64],
        time: f64,
        dynamics: &D,
        control: &dyn Fn() -> Result<()>,
    ) -> Result<Stage> {
        let mut boundaries = Vec::with_capacity(self.segments.len());
        // Closed defaults also handle an occluded port that is excluded from a
        // junction. Every active port is replaced below.
        for (i, segment) in self.segments.iter().enumerate() {
            let a = segment.vessel.ghost(states[i][0], Boundary::Closed, true)?;
            let b =
                segment
                    .vessel
                    .ghost(states[i][states[i].len() - 1], Boundary::Closed, false)?;
            boundaries.push([
                BoundarySample::new(segment.vessel.tube, a, Boundary::Closed),
                BoundarySample::new(segment.vessel.tube, b, Boundary::Closed),
            ]);
        }
        let mut stage = Stage {
            boundaries,
            capacitor_rhs: vec![0.0; self.nodes.len()],
            external_in: 0.0,
            distal_out: 0.0,
            max_flow_residual: 0.0,
            max_head_mismatch: 0.0,
            exchanges: Vec::new(),
        };
        let requests = self
            .nodes
            .iter()
            .enumerate()
            .filter_map(|(node, kind)| {
                if !matches!(kind, NetworkNode::External) {
                    return None;
                }
                let port = self.ports[node][0];
                let s = states[port.segment];
                Some(ExternalPort {
                    node,
                    blocked: self.blocked(port),
                    tube: self.segments[port.segment].vessel.tube,
                    end: port.end,
                    interior: CellState::from_raw(self.interior(port, states)),
                    adjacent: CellState::from_raw(
                        s[if port.end == VesselEnd::Start {
                            1
                        } else {
                            s.len() - 2
                        }],
                    ),
                    extrapolate: self.options.extrapolate_characteristics,
                })
            })
            .collect::<Vec<_>>();
        let responses = dynamics.resolve_boundaries(time, &requests, control)?;
        control()?;
        if responses.len() != requests.len()
            || responses
                .iter()
                .zip(&requests)
                .any(|(r, p)| r.node != p.node)
        {
            return Err(Error::InvalidInput(
                "external stage response identity or count",
            ));
        }
        let mut response_index = 0;
        for (node_id, node) in self.nodes.iter().enumerate() {
            let active = self.ports[node_id]
                .iter()
                .copied()
                .filter(|p| !self.blocked(*p))
                .collect::<Vec<_>>();
            match node {
                NetworkNode::Junction(model) if active.len() >= 2 => {
                    let ports = active
                        .iter()
                        .map(|&p| self.characteristic(p, states))
                        .collect::<Result<Vec<_>>>()?;
                    let solution = solve_junction(&ports, *model, self.options.coupling)?;
                    stage.max_flow_residual = stage.max_flow_residual.max(
                        solution
                            .flow_residual_before_roundoff_correction
                            .value
                            .abs(),
                    );
                    stage.max_head_mismatch = stage
                        .max_head_mismatch
                        .max(solution.maximum_head_mismatch.value);
                    for (port, state) in active.iter().zip(solution.states) {
                        stage.boundaries[port.segment][port.end.index()] = BoundarySample::physical(
                            self.segments[port.segment].vessel.tube,
                            state.raw(),
                        );
                    }
                }
                NetworkNode::External => {
                    let response = responses[response_index];
                    let request = requests[response_index];
                    response_index += 1;
                    let mut outflow = 0.0;
                    if let Some(&port) = active.first() {
                        let segment = &self.segments[port.segment];
                        let sample = match response.boundary {
                            ExternalBoundary::Matched(state) => {
                                request.characteristic()?.validate_matched_state(state)?;
                                BoundarySample::physical(segment.vessel.tube, state.raw())
                            }
                            ExternalBoundary::Prescribed(boundary) => {
                                let state = if let Boundary::Resistive {
                                    pressure,
                                    outward_resistance,
                                    inward_resistance,
                                } = boundary
                                {
                                    solve_resistive(
                                        self.characteristic(port, states)?,
                                        pressure.value,
                                        outward_resistance.si(),
                                        inward_resistance.si(),
                                        self.options.coupling,
                                    )?
                                } else {
                                    segment.vessel.ghost(
                                        self.interior(port, states),
                                        boundary,
                                        port.end == VesselEnd::Start,
                                    )?
                                };
                                BoundarySample::new(segment.vessel.tube, state, boundary)
                            }
                        };
                        outflow = port.end.sign() * sample.flux[0];
                        stage.external_in -= outflow;
                        stage.boundaries[port.segment][port.end.index()] = sample;
                    } else if !matches!(
                        response.boundary,
                        ExternalBoundary::Prescribed(Boundary::Closed)
                    ) {
                        return Err(Error::InvalidInput(
                            "blocked external node must stay closed",
                        ));
                    }
                    let port = self.ports[node_id][0];
                    let area =
                        CellState::from_raw(stage.boundaries[port.segment][port.end.index()].state)
                            .area;
                    stage.exchanges.push(BoundaryExchange {
                        node: node_id,
                        pressure: self.segments[port.segment].vessel.tube.pressure(area)?,
                        outward_flow: VolumeRate::new::<cubic_meter_per_second>(outflow),
                    });
                }
                NetworkNode::Rcr { parameters, .. } => {
                    let mut inflow = 0.0;
                    if let Some(&port) = active.first() {
                        let state = solve_rcr(
                            self.characteristic(port, states)?,
                            capacitors[node_id],
                            parameters.proximal.si(),
                            self.options.coupling,
                        )?;
                        inflow = port.end.sign() * state[1];
                        stage.boundaries[port.segment][port.end.index()] = BoundarySample::physical(
                            self.segments[port.segment].vessel.tube,
                            state,
                        );
                    }
                    let distal = (capacitors[node_id] - parameters.venous_pressure.value)
                        / parameters.distal.si();
                    stage.capacitor_rhs[node_id] = (inflow - distal) / parameters.compliance.si();
                    stage.distal_out += distal;
                }
                _ => {} // Closed, occluded external, or a junction with <2 active ports.
            }
        }
        if stage.capacitor_rhs.iter().any(|p| !p.is_finite())
            || !stage.external_in.is_finite()
            || !stage.distal_out.is_finite()
            || stage.boundaries.iter().flatten().any(|b| {
                b.state
                    .iter()
                    .chain(&b.flux)
                    .any(|value| !value.is_finite())
            })
        {
            return Err(Error::Numerical("network boundary overflow"));
        }
        Ok(stage)
    }
    fn stable_step(&self, states: &[&[[f64; 2]]], stage: &Stage) -> Result<f64> {
        let mut step = f64::INFINITY;
        for (i, segment) in self.segments.iter().enumerate() {
            step = step.min(stable_dt(
                segment.vessel.tube,
                states[i],
                &stage.boundaries[i],
                segment.drag(),
                self.options.cfl,
            )?);
        }
        for node in &self.nodes {
            if let NetworkNode::Rcr { parameters, .. } = node {
                step = step.min(
                    0.5 * parameters.compliance.si()
                        / (1.0 / parameters.proximal.si() + 1.0 / parameters.distal.si()),
                );
            }
        }
        positive(step, "network stable step must be positive")?;
        Ok(step)
    }
    fn advance_inner<D: BoundaryDynamics>(
        &mut self,
        target: f64,
        dynamics: &mut D,
        control: &impl Fn() -> Result<()>,
    ) -> Result<NetworkAdvance> {
        let initial_volume = self.stored_volume();
        let mut report = NetworkAdvance {
            accepted_step_durations_seconds: Some(Vec::new()),
            ..NetworkAdvance::default()
        };
        let mut predicted = self
            .segments
            .iter()
            .map(|s| vec![[0.0; 2]; s.vessel.state.len()])
            .collect::<Vec<_>>();
        let mut next = predicted.clone();
        let mut predicted_pc = vec![0.0; self.nodes.len()];
        let mut next_pc = predicted_pc.clone();
        let dimension = dynamics.state().len();
        let mut predicted_dynamics = dynamics.clone();
        let mut predicted_state = vec![0.0; dimension];
        let mut next_state = predicted_state.clone();
        let mut first_rhs = predicted_state.clone();
        let mut second_rhs = predicted_state.clone();
        while self.time_seconds < target {
            control()?;
            if report.steps >= self.options.maximum_steps {
                return Err(Error::ResourceLimit("network step budget"));
            }
            let states = self
                .segments
                .iter()
                .map(|s| s.vessel.state.as_slice())
                .collect::<Vec<_>>();
            let first = self.resolve(
                &states,
                &self.capacitor_pa,
                self.time_seconds,
                dynamics,
                control,
            )?;
            dynamics.rhs(self.time_seconds, &first.exchanges, &mut first_rhs)?;
            validate_dynamics(&first_rhs, dimension)?;
            let boundary_limit = dynamics.maximum_step_seconds(self.time_seconds)?;
            positive(boundary_limit, "external ODE stable step must be positive")?;
            let mut dt = self
                .stable_step(&states, &first)?
                .min(boundary_limit)
                .min(target - self.time_seconds);
            let second = loop {
                control()?;
                if report.attempts >= self.options.maximum_attempts {
                    return Err(Error::ResourceLimit("network attempt budget"));
                }
                report.attempts += 1;
                if dt <= 0.0 || !dt.is_finite() || self.time_seconds + dt == self.time_seconds {
                    return Err(Error::Numerical("network time step cannot advance"));
                }
                for (i, segment) in self.segments.iter().enumerate() {
                    control()?;
                    SpatialStep {
                        tube: segment.vessel.tube,
                        dt,
                        drag: segment.drag(),
                    }
                    .predict(
                        states[i],
                        first.boundaries[i][1].state,
                        &mut predicted[i],
                    );
                    validate_state(&predicted[i])?;
                }
                for (i, p) in predicted_pc.iter_mut().enumerate() {
                    *p = self.capacitor_pa[i] + dt * first.capacitor_rhs[i];
                }
                if predicted_pc.iter().any(|p| !p.is_finite()) {
                    return Err(Error::Numerical("RCR predictor overflow"));
                }
                let predicted_states = predicted.iter().map(Vec::as_slice).collect::<Vec<_>>();
                for (i, state) in predicted_state.iter_mut().enumerate() {
                    *state = dynamics.state()[i] + dt * first_rhs[i];
                }
                validate_dynamics(&predicted_state, dimension)?;
                predicted_dynamics.set_state(&predicted_state)?;
                validate_dynamics(predicted_dynamics.state(), dimension)?;
                let candidate = self.resolve(
                    &predicted_states,
                    &predicted_pc,
                    self.time_seconds + dt,
                    &predicted_dynamics,
                    control,
                )?;
                let boundary_limit =
                    predicted_dynamics.maximum_step_seconds(self.time_seconds + dt)?;
                positive(
                    boundary_limit,
                    "external ODE predictor step must be positive",
                )?;
                let limit = self
                    .stable_step(&predicted_states, &candidate)?
                    .min(boundary_limit);
                if dt > limit * (1.0 + 1e-12) {
                    dt = (0.5 * dt).min(limit);
                    continue;
                }
                break candidate;
            };
            predicted_dynamics.rhs(self.time_seconds + dt, &second.exchanges, &mut second_rhs)?;
            validate_dynamics(&second_rhs, dimension)?;
            for (i, state) in next_state.iter_mut().enumerate() {
                *state = dynamics.state()[i] + 0.5 * dt * (first_rhs[i] + second_rhs[i]);
            }
            validate_dynamics(&next_state, dimension)?;
            dynamics.set_state(&next_state)?;
            validate_dynamics(dynamics.state(), dimension)?;
            for (i, segment) in self.segments.iter().enumerate() {
                control()?;
                SpatialStep {
                    tube: segment.vessel.tube,
                    dt,
                    drag: segment.drag(),
                }
                .correct(
                    states[i],
                    &predicted[i],
                    &first.boundaries[i],
                    &second.boundaries[i],
                    &mut next[i],
                );
                validate_state(&next[i])?;
            }
            for (i, p) in next_pc.iter_mut().enumerate() {
                *p = self.capacitor_pa[i]
                    + 0.5 * dt * (first.capacitor_rhs[i] + second.capacitor_rhs[i]);
            }
            if next_pc.iter().any(|p| !p.is_finite()) {
                return Err(Error::Numerical("RCR corrector overflow"));
            }
            let time = if dt == target - self.time_seconds {
                target
            } else {
                self.time_seconds + dt
            };
            for (i, segment) in self.segments.iter_mut().enumerate() {
                std::mem::swap(&mut segment.vessel.state, &mut next[i]);
                segment.vessel.time_seconds = time;
            }
            std::mem::swap(&mut self.capacitor_pa, &mut next_pc);
            self.time_seconds = time;
            report.steps += 1;
            if let Some(trace) = &mut report.accepted_step_durations_seconds {
                if trace.len() < 64 {
                    trace.push(dt);
                } else {
                    report.accepted_step_durations_seconds = None;
                }
            }
            report.external_volume_in +=
                Volume::new::<cubic_meter>(0.5 * dt * (first.external_in + second.external_in));
            report.distal_volume_out +=
                Volume::new::<cubic_meter>(0.5 * dt * (first.distal_out + second.distal_out));
            self.validate_volume()?;
            if !report.external_volume_in.value.is_finite()
                || !report.distal_volume_out.value.is_finite()
            {
                return Err(Error::Numerical("network volume ledger overflow"));
            }
            report.maximum_junction_flow_residual_m3_s = report
                .maximum_junction_flow_residual_m3_s
                .max(first.max_flow_residual)
                .max(second.max_flow_residual);
            report.maximum_junction_head_mismatch_pa = report
                .maximum_junction_head_mismatch_pa
                .max(first.max_head_mismatch)
                .max(second.max_head_mismatch);
        }
        report.volume_balance_error =
            self.stored_volume() - initial_volume - report.external_volume_in
                + report.distal_volume_out;
        if !report.volume_balance_error.value.is_finite() {
            return Err(Error::Numerical("network volume balance overflow"));
        }
        Ok(report)
    }
}

fn validate_dynamics(state: &[f64], dimension: usize) -> Result<()> {
    if dimension > 4096 || state.len() != dimension || state.iter().any(|v| !v.is_finite()) {
        return Err(Error::InvalidInput(
            "invalid external ODE state or derivative",
        ));
    }
    Ok(())
}
