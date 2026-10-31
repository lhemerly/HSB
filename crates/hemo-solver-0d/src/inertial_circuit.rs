//! Experimental closed lumped circuit with dynamic inertial edge flows.
//!
//! This is independent of the coupled 0D/1D and checkpoint APIs. An inertial
//! edge has no compliance of its own and is not a general vessel model.
use crate::{
    IntegratorOptions, OdeSystem,
    circuit::{ClosedLoop, Compartment, Connection},
    solve,
};
use hemo_core::{Error, Result, Volume, boundary::Resistance, error::positive};

/// Series R-L link. Inertance has units Pa s²/m³ and flow is positive from
/// `from` to `to`. `None` represents a lossless link; `Some` is a positive
/// SI resistance.
#[derive(Debug, Clone, Copy)]
pub struct InertialEdge {
    pub from: usize,
    pub to: usize,
    pub resistance: Option<Resistance>,
    pub inertance_pa_s2_per_m3: f64,
}

/// Flow is positive from the pressure-bearing compartment to the junction.
#[derive(Debug, Clone, Copy)]
pub struct JunctionArm {
    pub compartment: usize,
    pub toward_junction: Resistance,
    pub from_junction: Resistance,
}

/// A zero-volume, purely resistive star. Arms must name distinct compartments.
#[derive(Debug, Clone)]
pub struct ResistiveJunction {
    pub arms: Vec<JunctionArm>,
}

#[derive(Debug, Clone)]
pub struct JunctionState {
    pub pressure_pa: f64,
    /// Same order as the arms; positive from compartment to junction.
    pub flows_m3_s: Vec<f64>,
}

#[derive(Debug, Clone)]
pub struct InertialCircuit {
    compartments: ClosedLoop,
    inertial_edges: Vec<InertialEdge>,
    junctions: Vec<ResistiveJunction>,
    flow_scale_seconds: f64,
}

/// All sampled volumes are in m³ and inertial flows in m³/s. Positive sampled
/// volumes do not guarantee positivity between samples or at trial stages.
#[derive(Debug, Clone)]
pub struct InertialTrajectory {
    pub times_seconds: Vec<f64>,
    pub volumes_m3: Vec<Vec<f64>>,
    pub inertial_flows_m3_s: Vec<Vec<f64>>,
    pub accepted_steps: usize,
    pub rejected_steps: usize,
}

impl InertialCircuit {
    /// `flow_scale_seconds` converts each Q state to Q*scale in m³, so the
    /// integrator's absolute tolerance has volume units for every state. It
    /// affects the error norm, not the physical equations.
    pub fn new(
        compartments: Vec<Compartment>,
        resistive_edges: Vec<Connection>,
        inertial_edges: Vec<InertialEdge>,
        flow_scale_seconds: f64,
    ) -> Result<Self> {
        Self::new_with_junctions(
            compartments,
            resistive_edges,
            inertial_edges,
            vec![],
            flow_scale_seconds,
        )
    }

    /// Build a closed circuit with bounded, resistive, zero-volume junctions.
    pub fn new_with_junctions(
        compartments: Vec<Compartment>,
        resistive_edges: Vec<Connection>,
        inertial_edges: Vec<InertialEdge>,
        junctions: Vec<ResistiveJunction>,
        flow_scale_seconds: f64,
    ) -> Result<Self> {
        positive(flow_scale_seconds, "inertial circuit flow scale")?;
        if inertial_edges.len() > 1024
            || resistive_edges.len().saturating_add(inertial_edges.len()) > 1024
        {
            return Err(Error::ResourceLimit("inertial circuit edges"));
        }
        let model = ClosedLoop::new_components(compartments, resistive_edges)?;
        let n = model.compartments().len();
        for edge in &inertial_edges {
            if edge.from >= n || edge.to >= n || edge.from == edge.to {
                return Err(Error::InvalidInput("inertial edge index"));
            }
            positive(edge.inertance_pa_s2_per_m3, "inertance must be positive")?;
            if let Some(r) = edge.resistance {
                positive(r.si(), "inertial resistance must be positive")?;
            }
        }
        if junctions.len() > 128 || junctions.iter().map(|j| j.arms.len()).sum::<usize>() > 1024 {
            return Err(Error::ResourceLimit("inertial circuit junctions"));
        }
        for junction in &junctions {
            if !(2..=128).contains(&junction.arms.len()) {
                return Err(Error::InvalidInput("junction arm count"));
            }
            let mut nodes = vec![false; n];
            for arm in &junction.arms {
                if arm.compartment >= n || nodes[arm.compartment] {
                    return Err(Error::InvalidInput("junction arm compartment"));
                }
                nodes[arm.compartment] = true;
                positive(arm.toward_junction.si(), "junction resistance")?;
                positive(arm.from_junction.si(), "junction resistance")?;
            }
        }
        let mut seen = vec![false; n];
        let mut stack = vec![0];
        while let Some(node) = stack.pop() {
            if seen[node] {
                continue;
            }
            seen[node] = true;
            for (a, b) in model
                .connections()
                .iter()
                .map(|e| (e.from, e.to))
                .chain(inertial_edges.iter().map(|e| (e.from, e.to)))
            {
                if a == node && !seen[b] {
                    stack.push(b);
                }
                if b == node && !seen[a] {
                    stack.push(a);
                }
            }
            for junction in &junctions {
                if junction.arms.iter().any(|arm| arm.compartment == node) {
                    for arm in &junction.arms {
                        if !seen[arm.compartment] {
                            stack.push(arm.compartment);
                        }
                    }
                }
            }
        }
        if seen.iter().any(|v| !v) {
            return Err(Error::InvalidInput("disconnected inertial circuit"));
        }
        Ok(Self {
            compartments: model,
            inertial_edges,
            junctions,
            flow_scale_seconds,
        })
    }

    pub fn compartments(&self) -> &[Compartment] {
        self.compartments.compartments()
    }
    pub fn resistive_edges(&self) -> &[Connection] {
        self.compartments.connections()
    }
    pub fn inertial_edges(&self) -> &[InertialEdge] {
        &self.inertial_edges
    }

    pub fn junctions(&self) -> &[ResistiveJunction] {
        &self.junctions
    }

    /// Compute independently auditable junction pressures and arm flows.
    pub fn junction_states(
        &self,
        time_seconds: f64,
        volumes_m3: &[f64],
    ) -> Result<Vec<JunctionState>> {
        let p = self.compartments.pressures_pa(time_seconds, volumes_m3)?;
        self.junctions
            .iter()
            .map(|j| junction_state(j, &p))
            .collect()
    }

    /// Integrate from the first requested time using the supplied initial
    /// volumes and inertial flows. Positivity is checked at output times.
    pub fn simulate(
        &self,
        initial_volumes: &[Volume],
        initial_flows_m3_s: &[f64],
        times_seconds: &[f64],
        options: IntegratorOptions,
    ) -> Result<InertialTrajectory> {
        let n = self.compartments.compartments().len();
        if initial_volumes.len() != n || initial_flows_m3_s.len() != self.inertial_edges.len() {
            return Err(Error::InvalidInput("inertial circuit initial dimensions"));
        }
        let mut initial = Vec::with_capacity(n + initial_flows_m3_s.len());
        for v in initial_volumes {
            positive(v.value, "inertial circuit initial volume")?;
            initial.push(v.value);
        }
        for &flow in initial_flows_m3_s {
            let scaled = flow * self.flow_scale_seconds;
            if !flow.is_finite() || !scaled.is_finite() {
                return Err(Error::InvalidInput("inertial circuit initial flow"));
            }
            initial.push(scaled);
        }
        let result = solve(&System(self), &initial, times_seconds, options)?;
        let mut volumes = Vec::with_capacity(result.states.len());
        let mut flows = Vec::with_capacity(result.states.len());
        for mut state in result.states {
            let scaled = state.split_off(n);
            if state.iter().any(|v| !v.is_finite() || *v <= 0.) {
                return Err(Error::Numerical("nonpositive inertial circuit volume"));
            }
            let actual: Vec<_> = scaled
                .into_iter()
                .map(|q| q / self.flow_scale_seconds)
                .collect();
            if actual.iter().any(|q| !q.is_finite()) {
                return Err(Error::Numerical("inertial circuit flow"));
            }
            volumes.push(state);
            flows.push(actual);
        }
        Ok(InertialTrajectory {
            times_seconds: result.times_seconds,
            volumes_m3: volumes,
            inertial_flows_m3_s: flows,
            accepted_steps: result.accepted_steps,
            rejected_steps: result.rejected_steps,
        })
    }
}

struct System<'a>(&'a InertialCircuit);
impl OdeSystem for System<'_> {
    fn dimension(&self) -> usize {
        self.0.compartments.compartments().len() + self.0.inertial_edges.len()
    }
    fn rhs(&self, time: f64, state: &[f64], derivative: &mut [f64]) -> Result<()> {
        if state.len() != self.dimension() || derivative.len() != self.dimension() {
            return Err(Error::InvalidInput("inertial circuit state dimension"));
        }
        let n = self.0.compartments.compartments().len();
        let p = self.0.compartments.pressures_pa(time, &state[..n])?;
        derivative.fill(0.);
        for edge in self.0.compartments.connections() {
            let q = edge.flow_m3_s(p[edge.from], p[edge.to]);
            derivative[edge.from] -= q;
            derivative[edge.to] += q;
        }
        for junction in &self.0.junctions {
            let state = junction_state(junction, &p)?;
            for (arm, q) in junction.arms.iter().zip(state.flows_m3_s) {
                derivative[arm.compartment] -= q;
            }
        }
        for (i, edge) in self.0.inertial_edges.iter().enumerate() {
            let q = state[n + i] / self.0.flow_scale_seconds;
            derivative[edge.from] -= q;
            derivative[edge.to] += q;
            derivative[n + i] = self.0.flow_scale_seconds
                * (p[edge.from] - p[edge.to] - edge.resistance.map_or(0., |r| r.si()) * q)
                / edge.inertance_pa_s2_per_m3;
        }
        if derivative.iter().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("inertial circuit derivative"));
        }
        Ok(())
    }
}

fn junction_state(junction: &ResistiveJunction, pressures: &[f64]) -> Result<JunctionState> {
    let mut lo = f64::INFINITY;
    let mut hi = f64::NEG_INFINITY;
    for arm in &junction.arms {
        let p = pressures[arm.compartment];
        lo = lo.min(p);
        hi = hi.max(p);
    }
    if !lo.is_finite() || !hi.is_finite() || !(hi - lo).is_finite() {
        return Err(Error::Numerical("junction pressure range"));
    }
    let mut mid = lo;
    for _ in 0..64 {
        mid = lo + (hi - lo) * 0.5;
        let mut sum = 0.;
        for arm in &junction.arms {
            let delta = pressures[arm.compartment] - mid;
            sum += delta
                / if delta >= 0. {
                    arm.toward_junction.si()
                } else {
                    arm.from_junction.si()
                };
        }
        if !sum.is_finite() {
            return Err(Error::Numerical("junction flow overflow"));
        }
        if sum > 0. {
            lo = mid;
        } else if sum < 0. {
            hi = mid;
        } else {
            break;
        }
    }
    let mut sum = 0.;
    let mut magnitude = 0.;
    let mut conductance_sum = 0.;
    let mut pressure_scale: f64 = 0.;
    let mut flows = Vec::with_capacity(junction.arms.len());
    for arm in &junction.arms {
        let delta = pressures[arm.compartment] - mid;
        let resistance = if delta >= 0. {
            arm.toward_junction.si()
        } else {
            arm.from_junction.si()
        };
        let q = delta / resistance;
        if !q.is_finite() {
            return Err(Error::Numerical("junction flow overflow"));
        }
        conductance_sum += 1. / resistance;
        pressure_scale = pressure_scale.max(pressures[arm.compartment].abs());
        sum += q;
        magnitude += q.abs();
        flows.push(q);
    }
    let roundoff = 8. * f64::EPSILON * pressure_scale * conductance_sum;
    if !magnitude.is_finite()
        || !sum.is_finite()
        || !roundoff.is_finite()
        || sum.abs() > 1e-10 * magnitude + roundoff + f64::MIN_POSITIVE
    {
        return Err(Error::Numerical("junction flow balance"));
    }
    Ok(JunctionState {
        pressure_pa: mid,
        flows_m3_s: flows,
    })
}
