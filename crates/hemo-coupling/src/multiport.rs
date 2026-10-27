//! Joint static-pressure/flow matching for a rigid, zero-storage external domain.
//! A caller supplies a bounded, pure pressure-to-outward-flow map. No geometry,
//! learned weights, hidden default resistance, or clinical model is supplied.
use hemo_core::uom::si::{pressure::pascal, time::second, volume_rate::cubic_meter_per_second};
use hemo_core::{Error, Pressure, Result, Time, VolumeRate, error::positive};
use hemo_solver_1d::{
    Boundary, CellState,
    coupling::{CharacteristicPort, PressureResponse, VesselEnd},
    dynamics::{
        BoundaryDynamics, BoundaryExchange, ExternalBoundary, ExternalBoundaryResponse,
        ExternalPort,
    },
};
use std::collections::BTreeSet;

#[derive(Debug, Clone, Copy)]
pub struct MatchOptions {
    /// Maximum number of Newton updates; the last updated state is checked.
    pub maximum_iterations: usize,
    /// All map calls, including final probes and post-correction validation.
    pub maximum_evaluations: usize,
    pub pressure_tolerance_pa: f64,
    pub flow_tolerance_m3_s: f64,
    /// Forward/backward finite difference of the external map only. The 1D
    /// characteristic's pressure derivative is evaluated analytically.
    pub difference_step_pa: f64,
}
impl Default for MatchOptions {
    fn default() -> Self {
        Self {
            maximum_iterations: 32,
            maximum_evaluations: 2048,
            pressure_tolerance_pa: 1e-6,
            flow_tolerance_m3_s: 1e-14,
            difference_step_pa: 0.01,
        }
    }
}
impl MatchOptions {
    fn validate(self) -> Result<()> {
        if !(1..=128).contains(&self.maximum_iterations)
            || !(1..=8192).contains(&self.maximum_evaluations)
        {
            return Err(Error::InvalidInput("multiport iteration/evaluation limits"));
        }
        positive(self.pressure_tolerance_pa, "multiport pressure tolerance")?;
        positive(self.flow_tolerance_m3_s, "multiport flow tolerance")?;
        positive(self.difference_step_pa, "multiport difference step")
    }
}

#[derive(Debug, Clone)]
pub struct MatchSolution {
    /// Same order as the supplied active characteristic ports.
    pub states: Vec<CellState>,
    pub pressures: Vec<Pressure>,
    pub domain_outward_flows: Vec<VolumeRate>,
    /// Number of Newton updates taken before accepting this state.
    pub iterations: usize,
    pub evaluations: usize,
    pub maximum_flow_mismatch_m3_s: f64,
    pub maximum_pressure_roundtrip_error_pa: f64,
    /// Sum of 1D outward flows removed from the last active port. Only a
    /// converged root/roundoff residual is corrected, then revalidated.
    pub conservation_correction_m3_s: f64,
}

struct Evaluation {
    characteristic: Vec<PressureResponse>,
    domain: Vec<VolumeRate>,
    residual: Vec<f64>,
    norm: f64,
}

struct Matching<'a, F> {
    ports: &'a [CharacteristicPort],
    map: &'a F,
    control: &'a dyn Fn() -> Result<()>,
    options: MatchOptions,
    evaluations: usize,
}
impl<F: Fn(&[Pressure], &dyn Fn() -> Result<()>) -> Result<Vec<VolumeRate>>> Matching<'_, F> {
    fn flows(&mut self, pressure: &[Pressure]) -> Result<Vec<VolumeRate>> {
        (self.control)()?;
        if self.evaluations >= self.options.maximum_evaluations {
            return Err(Error::ResourceLimit("multiport response evaluation budget"));
        }
        self.evaluations += 1;
        let q = (self.map)(pressure, self.control)?;
        (self.control)()?;
        if q.len() != self.ports.len() || q.iter().any(|q| !q.value.is_finite()) {
            return Err(Error::InvalidInput(
                "multiport response dimensions or finiteness",
            ));
        }
        let net: f64 = q.iter().map(|q| q.value).sum();
        let scale: f64 = q.iter().map(|q| q.value.abs()).sum();
        if !scale.is_finite()
            || net.abs()
                > self.options.flow_tolerance_m3_s / (4. * q.len() as f64)
                    + 32. * f64::EPSILON * scale
        {
            return Err(Error::Numerical(
                "rigid domain response is not conservative",
            ));
        }
        Ok(q)
    }
    fn evaluate(&mut self, pressure: &[Pressure]) -> Result<Evaluation> {
        let characteristic = self
            .ports
            .iter()
            .zip(pressure)
            .map(|(port, &p)| port.at_pressure(p))
            .collect::<Result<Vec<_>>>()?;
        let domain = self.flows(pressure)?;
        let residual = characteristic
            .iter()
            .zip(&domain)
            .map(|(c, q)| c.outward_flow.value + q.value)
            .collect::<Vec<_>>();
        let norm = residual.iter().map(|x| x.abs()).fold(0., f64::max);
        if !norm.is_finite() {
            return Err(Error::Numerical("multiport residual overflow"));
        }
        Ok(Evaluation {
            characteristic,
            domain,
            residual,
            norm,
        })
    }
    fn finish(
        &mut self,
        p: &[Pressure],
        e: Evaluation,
        iterations: usize,
    ) -> Result<MatchSolution> {
        let mut states = e.characteristic.iter().map(|c| c.state).collect::<Vec<_>>();
        let correction = e
            .characteristic
            .iter()
            .map(|c| c.outward_flow.value)
            .sum::<f64>();
        let last = states.len() - 1;
        let prefix = e.characteristic[..last]
            .iter()
            .map(|c| c.outward_flow.value)
            .sum::<f64>();
        let direction = sign(self.ports[last].end);
        states[last].flow = VolumeRate::new::<cubic_meter_per_second>(-direction * prefix);
        let mut pressures = Vec::with_capacity(states.len());
        let mut pressure_error = 0_f64;
        for ((port, &state), pressure) in self.ports.iter().zip(&states).zip(p) {
            port.validate_matched_state(state)?;
            let actual = port.tube.pressure(state.area)?;
            pressure_error = pressure_error.max((actual.value - pressure.value).abs());
            pressures.push(actual);
        }
        if pressure_error > self.options.pressure_tolerance_pa {
            return Err(Error::Numerical(
                "multiport pressure roundtrip exceeds tolerance",
            ));
        }
        // Check the map at actual tube pressures after the conservation correction.
        let domain = self.flows(&pressures)?;
        let mismatch = self
            .ports
            .iter()
            .zip(&states)
            .zip(&domain)
            .map(|((port, s), q)| (sign(port.end) * s.flow.value + q.value).abs())
            .fold(0., f64::max);
        if !correction.is_finite() || mismatch > self.options.flow_tolerance_m3_s {
            return Err(Error::Numerical(
                "multiport conservation correction exceeds flow tolerance",
            ));
        }
        Ok(MatchSolution {
            states,
            pressures,
            domain_outward_flows: domain,
            iterations,
            evaluations: self.evaluations,
            maximum_flow_mismatch_m3_s: mismatch,
            maximum_pressure_roundtrip_error_pa: pressure_error,
            conservation_correction_m3_s: correction,
        })
    }
}

fn sign(end: VesselEnd) -> f64 {
    if end == VesselEnd::Start { -1. } else { 1. }
}

/// Solve q_1D_out(p) + q_domain_out(p) = 0 at every port. The supplied map must
/// return finite, zero-net-flow responses for a rigid domain. A bounded damped
/// Newton iteration stays inside each subcritical characteristic interval.
/// Failure returns no accepted face states. No global convergence is promised
/// for arbitrary nonlinear maps, and map execution itself must be bounded.
pub fn match_rigid_ports(
    ports: &[CharacteristicPort],
    map: impl Fn(&[Pressure], &dyn Fn() -> Result<()>) -> Result<Vec<VolumeRate>>,
    options: MatchOptions,
    control: &dyn Fn() -> Result<()>,
) -> Result<MatchSolution> {
    control()?;
    options.validate()?;
    if !(1..=32).contains(&ports.len()) {
        return Err(Error::ResourceLimit("multiport port count"));
    }
    let intervals = ports
        .iter()
        .map(|p| p.pressure_interval())
        .collect::<Result<Vec<_>>>()?;
    let mut p = ports
        .iter()
        .zip(&intervals)
        .map(|(port, bounds)| {
            Ok(Pressure::new::<pascal>(
                port.tube
                    .pressure(port.interior.area)?
                    .value
                    .clamp(bounds[0].value, bounds[1].value),
            ))
        })
        .collect::<Result<Vec<_>>>()?;
    let mut matching = Matching {
        ports,
        map: &map,
        control,
        options,
        evaluations: 0,
    };
    let n = ports.len();
    let mut e = matching.evaluate(&p)?;
    // Count Newton updates, not convergence checks. The state produced by the
    // last permitted update still needs its residual and pressure-step check.
    for iteration in 0..=options.maximum_iterations {
        control()?;
        if e.norm == 0. {
            return matching.finish(&p, e, iteration);
        }
        if iteration == options.maximum_iterations
            && e.norm > options.flow_tolerance_m3_s / (4. * n as f64)
        {
            return Err(Error::Numerical("multiport matching did not converge"));
        }
        let mut jacobian = vec![vec![0.; n]; n];
        for column in 0..n {
            let mut probe = p.clone();
            let h = options
                .difference_step_pa
                .max(p[column].value.abs() * f64::EPSILON.sqrt());
            let candidate = (p[column].value + h).min(intervals[column][1].value);
            probe[column] = Pressure::new::<pascal>(if candidate > p[column].value {
                candidate
            } else {
                (p[column].value - h).max(intervals[column][0].value)
            });
            let delta = probe[column].value - p[column].value;
            if !delta.is_finite() || delta == 0. {
                return Err(Error::Numerical("multiport finite difference interval"));
            }
            let q = matching.flows(&probe)?;
            for row in 0..n {
                jacobian[row][column] = (q[row].value - e.domain[row].value) / delta;
            }
            jacobian[column][column] += e.characteristic[column].flow_derivative_m3_s_pa;
        }
        let delta = solve(jacobian, e.residual.iter().map(|x| -x).collect())?;
        let update = delta.iter().map(|x| x.abs()).fold(0., f64::max);
        if e.norm <= options.flow_tolerance_m3_s / (4. * n as f64)
            && update <= options.pressure_tolerance_pa
        {
            return matching.finish(&p, e, iteration);
        }
        if iteration == options.maximum_iterations {
            return Err(Error::Numerical("multiport matching did not converge"));
        }
        let mut fraction = 1_f64;
        for i in 0..n {
            if delta[i] > 0. {
                fraction = fraction.min(0.99 * (intervals[i][1].value - p[i].value) / delta[i]);
            }
            if delta[i] < 0. {
                fraction = fraction.min(0.99 * (intervals[i][0].value - p[i].value) / delta[i]);
            }
        }
        let mut accepted = None;
        for _ in 0..24 {
            control()?;
            let trial = p
                .iter()
                .zip(&delta)
                .map(|(p, d)| Pressure::new::<pascal>(p.value + fraction * d))
                .collect::<Vec<_>>();
            if fraction <= 0.
                || !fraction.is_finite()
                || trial.iter().zip(&p).all(|(a, b)| a.value == b.value)
            {
                break;
            }
            let candidate = matching.evaluate(&trial)?;
            if candidate.norm < e.norm * (1. - 1e-4 * fraction) {
                accepted = Some((trial, candidate));
                break;
            }
            fraction *= 0.5;
        }
        let Some((next_p, next_e)) = accepted else {
            return Err(Error::Numerical("multiport Newton line search stalled"));
        };
        p = next_p;
        e = next_e;
    }
    Err(Error::Numerical("multiport matching did not converge"))
}

/// Row-scaled, pivoted dense solve. The public port bound keeps work bounded.
fn solve(mut a: Vec<Vec<f64>>, mut b: Vec<f64>) -> Result<Vec<f64>> {
    let n = b.len();
    for i in 0..n {
        let scale = a[i].iter().map(|x| x.abs()).fold(0., f64::max);
        if !scale.is_finite() || scale == 0. || a[i].iter().any(|x| !x.is_finite()) {
            return Err(Error::Numerical("singular/nonfinite multiport Jacobian"));
        }
        for x in &mut a[i] {
            *x /= scale;
        }
        b[i] /= scale;
    }
    for k in 0..n {
        let pivot = (k..n)
            .max_by(|&i, &j| a[i][k].abs().total_cmp(&a[j][k].abs()))
            .unwrap();
        if a[pivot][k].abs() <= 1e-12 {
            return Err(Error::Numerical("singular multiport Jacobian"));
        }
        a.swap(k, pivot);
        b.swap(k, pivot);
        let (prefix, remaining) = a.split_at_mut(k + 1);
        let pivot_row = &prefix[k];
        for (offset, row) in remaining.iter_mut().enumerate() {
            let factor = row[k] / pivot_row[k];
            for (entry, pivot_entry) in row[k..].iter_mut().zip(&pivot_row[k..]) {
                *entry -= factor * pivot_entry;
            }
            b[k + 1 + offset] -= factor * b[k];
        }
    }
    let mut x = vec![0.; n];
    for i in (0..n).rev() {
        x[i] = (b[i] - (i + 1..n).map(|j| a[i][j] * x[j]).sum::<f64>()) / a[i][i];
        if !x[i].is_finite() {
            return Err(Error::Numerical("multiport Newton update overflow"));
        }
    }
    Ok(x)
}

#[derive(Debug, Clone, Copy)]
pub struct DomainConnection {
    pub network_node: usize,
    pub domain_port: u32,
}
#[derive(Debug, Clone, Copy)]
pub struct DomainPressure {
    pub port: u32,
    /// None imposes a closed port. The returned flow there must be exactly zero.
    pub pressure: Option<Pressure>,
}
#[derive(Debug, Clone, Copy)]
pub struct DomainFlow {
    pub port: u32,
    pub outward_flow: VolumeRate,
}

/// Pure rigid-domain stage map, in SI units, with caller-owned stable port IDs.
/// Return exactly one flow in input order. Clones own their state independently.
/// This interface has no accepted-step history mutation or compliant storage;
/// a time-dependent map must be defined for every queried trial-stage time.
pub trait RigidPressureFlow: Clone {
    fn outward_flows(
        &self,
        time: Time,
        pressures: &[DomainPressure],
        control: &dyn Fn() -> Result<()>,
    ) -> Result<Vec<DomainFlow>>;
}

/// Compose one rigid domain with an existing independently owned ODE boundary.
/// The network's shared stage fluxes feed the outer ODE; domain exchanges sum
/// to zero and carry no hidden volume storage. Nested adapters are supported.
#[derive(Debug, Clone)]
pub struct RigidDomainBoundary<D, M> {
    outer: D,
    model: M,
    connections: Vec<DomainConnection>,
    options: MatchOptions,
    maximum_step: Time,
}
impl<D: BoundaryDynamics, M: RigidPressureFlow> RigidDomainBoundary<D, M> {
    pub fn new(
        outer: D,
        model: M,
        mut connections: Vec<DomainConnection>,
        options: MatchOptions,
        maximum_step: Time,
    ) -> Result<Self> {
        options.validate()?;
        positive(maximum_step.value, "rigid domain maximum stage step")?;
        connections.sort_by_key(|c| c.network_node);
        let ids = connections
            .iter()
            .map(|c| c.domain_port)
            .collect::<BTreeSet<_>>();
        if !(2..=32).contains(&connections.len())
            || ids.len() != connections.len()
            || connections
                .windows(2)
                .any(|w| w[0].network_node == w[1].network_node)
        {
            return Err(Error::InvalidInput(
                "rigid domain connection count or identities",
            ));
        }
        Ok(Self {
            outer,
            model,
            connections,
            options,
            maximum_step,
        })
    }
    pub fn outer(&self) -> &D {
        &self.outer
    }
    pub fn model(&self) -> &M {
        &self.model
    }
    fn connection(&self, node: usize) -> Option<usize> {
        self.connections
            .binary_search_by_key(&node, |c| c.network_node)
            .ok()
    }
}
impl<D: BoundaryDynamics, M: RigidPressureFlow> BoundaryDynamics for RigidDomainBoundary<D, M> {
    fn state(&self) -> &[f64] {
        self.outer.state()
    }
    fn set_state(&mut self, state: &[f64]) -> Result<()> {
        self.outer.set_state(state)
    }
    fn boundary(&self, node: usize, time: f64) -> Result<Boundary> {
        if self.connection(node).is_some() {
            Err(Error::Unsupported(
                "rigid domain requires joint stage resolution",
            ))
        } else {
            self.outer.boundary(node, time)
        }
    }
    fn maximum_step_seconds(&self, time: f64) -> Result<f64> {
        let limit = self.outer.maximum_step_seconds(time)?;
        positive(limit, "outer boundary maximum step")?;
        Ok(limit.min(self.maximum_step.value))
    }
    fn rhs(&self, time: f64, exchanges: &[BoundaryExchange], derivative: &mut [f64]) -> Result<()> {
        let mut seen = vec![false; self.connections.len()];
        let mut net = 0.;
        let mut other = Vec::new();
        for &e in exchanges {
            if let Some(i) = self.connection(e.node) {
                if seen[i] || !e.outward_flow.value.is_finite() || !e.pressure.value.is_finite() {
                    return Err(Error::InvalidInput("rigid domain stage exchange"));
                }
                seen[i] = true;
                net += e.outward_flow.value;
            } else {
                other.push(e);
            }
        }
        if seen.iter().any(|s| !s)
            || !net.is_finite()
            || net.abs() > self.options.flow_tolerance_m3_s
        {
            return Err(Error::Numerical(
                "rigid domain shared mass exchange is not closed",
            ));
        }
        self.outer.rhs(time, &other, derivative)
    }
    fn resolve_boundaries(
        &self,
        time: f64,
        requests: &[ExternalPort],
        control: &dyn Fn() -> Result<()>,
    ) -> Result<Vec<ExternalBoundaryResponse>> {
        control()?;
        if !time.is_finite() {
            return Err(Error::InvalidInput("nonfinite rigid domain stage time"));
        }
        let mut selected = Vec::with_capacity(self.connections.len());
        for c in &self.connections {
            let entries = requests
                .iter()
                .filter(|p| p.node == c.network_node)
                .collect::<Vec<_>>();
            if entries.len() != 1 {
                return Err(Error::InvalidInput(
                    "rigid domain node is absent or duplicated",
                ));
            }
            selected.push(*entries[0]);
        }
        let other = requests
            .iter()
            .filter(|p| self.connection(p.node).is_none())
            .copied()
            .collect::<Vec<_>>();
        let mut outer = self
            .outer
            .resolve_boundaries(time, &other, control)?
            .into_iter();
        let active = selected
            .iter()
            .enumerate()
            .filter(|(_, p)| !p.blocked)
            .map(|(i, _)| i)
            .collect::<Vec<_>>();
        let characteristics = active
            .iter()
            .map(|&i| selected[i].characteristic())
            .collect::<Result<Vec<_>>>()?;
        let mut domain_states = vec![None; self.connections.len()];
        if !active.is_empty() {
            let map = |pressure: &[Pressure], control: &dyn Fn() -> Result<()>| {
                let mut inputs = self
                    .connections
                    .iter()
                    .map(|c| DomainPressure {
                        port: c.domain_port,
                        pressure: None,
                    })
                    .collect::<Vec<_>>();
                for (&i, &p) in active.iter().zip(pressure) {
                    inputs[i].pressure = Some(p);
                }
                let flow = self
                    .model
                    .outward_flows(Time::new::<second>(time), &inputs, control)?;
                if flow.len() != inputs.len()
                    || flow.iter().zip(&inputs).any(|(q, p)| {
                        q.port != p.port
                            || !q.outward_flow.value.is_finite()
                            || (p.pressure.is_none() && q.outward_flow.value != 0.)
                    })
                {
                    return Err(Error::InvalidInput(
                        "rigid domain output identities or closed-port flows",
                    ));
                }
                Ok(active.iter().map(|&i| flow[i].outward_flow).collect())
            };
            let solution = match_rigid_ports(&characteristics, map, self.options, control)?;
            for (&i, state) in active.iter().zip(solution.states) {
                domain_states[i] = Some(state);
            }
        }
        let mut result = Vec::with_capacity(requests.len());
        for request in requests {
            let boundary = if let Some(i) = self.connection(request.node) {
                domain_states[i].map_or(
                    ExternalBoundary::Prescribed(Boundary::Closed),
                    ExternalBoundary::Matched,
                )
            } else {
                let r = outer
                    .next()
                    .ok_or(Error::InvalidInput("outer boundary response count"))?;
                if r.node != request.node {
                    return Err(Error::InvalidInput("outer boundary response identity"));
                }
                r.boundary
            };
            result.push(ExternalBoundaryResponse {
                node: request.node,
                boundary,
            });
        }
        if outer.next().is_some() {
            return Err(Error::InvalidInput("excess outer boundary responses"));
        }
        control()?;
        Ok(result)
    }
}
