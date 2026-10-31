//! Partitioned rigid tetrahedral to closed 0D–1D coupling.
use crate::{CircuitBoundary, Circulation, tetra_rcr::evaluate_ports};
use hemo_core::{Error, Result, Time, uom::si::time::second};
use hemo_solver_1d::{
    Boundary,
    dynamics::{BoundaryDynamics, BoundaryExchange},
    network::{AdvanceBudget, NetworkAdvance},
};
use hemo_solver_3d::tetra_stokes::{Model, State as FluidState};
use nalgebra::{DMatrix, DVector};
use std::{collections::HashMap, ptr};

#[derive(Debug, Clone)]
#[cfg_attr(
    feature = "p2-fsi-circulation",
    derive(serde::Serialize, serde::Deserialize)
)]
pub struct Port {
    pub faces: Vec<usize>,
    pub compartment: usize,
}
#[derive(Debug, Clone, Copy)]
pub struct Limits {
    pub probe_pressure_pa: f64,
    pub pressure_tolerance_pa: f64,
    pub volume_tolerance_m3: f64,
    pub maximum_iterations: usize,
    pub maximum_backtracks: usize,
    pub maximum_network_evaluations: usize,
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            probe_pressure_pa: 1.,
            pressure_tolerance_pa: 1e-5,
            volume_tolerance_m3: 1e-12,
            maximum_iterations: 16,
            maximum_backtracks: 12,
            maximum_network_evaluations: 128,
        }
    }
}
#[derive(Debug)]
pub struct Coupler<'a, 'm> {
    model: &'a Model<'m>,
    initial: Circulation,
    ports: Vec<Port>,
    face_port: Vec<usize>,
    limits: Limits,
}
#[derive(Debug, Clone)]
pub struct State<'c, 'a, 'm> {
    owner: &'c Coupler<'a, 'm>,
    fluid: FluidState<'a, 'm>,
    circulation: Circulation,
}
impl<'c, 'a, 'm> State<'c, 'a, 'm> {
    pub fn fluid(&self) -> &FluidState<'a, 'm> {
        &self.fluid
    }
    pub fn circulation(&self) -> &Circulation {
        &self.circulation
    }
}
#[derive(Debug)]
pub struct Trial<'c, 'a, 'm> {
    state: State<'c, 'a, 'm>,
    pub pressures_pa: Vec<f64>,
    pub outward_flows_m3_s: Vec<f64>,
    pub network: NetworkAdvance,
    pub maximum_pressure_residual_pa: f64,
    pub source_volume_residual_m3: f64,
    pub total_volume_change_m3: f64,
    pub iterations: usize,
    pub fluid_solve_count: usize,
    pub network_evaluations: usize,
    pub network_steps: usize,
    pub network_attempts: usize,
}
impl<'c, 'a, 'm> Trial<'c, 'a, 'm> {
    pub fn state(&self) -> &State<'c, 'a, 'm> {
        &self.state
    }
    pub fn commit(self) -> State<'c, 'a, 'm> {
        self.state
    }
}
#[derive(Clone)]
struct SourcedCircuit {
    circuit: CircuitBoundary,
    compartments: Vec<usize>,
    sources: Vec<f64>,
    source_changes: Vec<f64>,
    start_time_s: f64,
    duration_s: f64,
}
impl BoundaryDynamics for SourcedCircuit {
    fn state(&self) -> &[f64] {
        self.circuit.state()
    }
    fn set_state(&mut self, state: &[f64]) -> Result<()> {
        self.circuit.set_state(state)
    }
    fn boundary(&self, node: usize, time: f64) -> Result<Boundary> {
        self.circuit.boundary(node, time)
    }
    fn rhs(&self, time: f64, exchanges: &[BoundaryExchange], derivative: &mut [f64]) -> Result<()> {
        self.circuit.rhs(time, exchanges, derivative)?;
        let phase = (time - self.start_time_s) / self.duration_s - 0.5;
        if !phase.is_finite() {
            return Err(Error::Numerical("tetra multiscale source time"));
        }
        for ((&i, &average), &change) in self
            .compartments
            .iter()
            .zip(&self.sources)
            .zip(&self.source_changes)
        {
            let source = average + phase * change;
            derivative[i] += source;
            if !derivative[i].is_finite() {
                return Err(Error::Numerical("tetra multiscale source overflow"));
            }
        }
        Ok(())
    }
    fn maximum_step_seconds(&self, time: f64) -> Result<f64> {
        self.circuit.maximum_step_seconds(time)
    }
}
pub(crate) struct Response {
    pub(crate) pressure: Vec<f64>,
    pub(crate) flow: Vec<f64>,
    pub(crate) matrix: DMatrix<f64>,
}
impl Response {
    fn at(&self, p: &[f64]) -> Result<Vec<f64>> {
        let q = (0..p.len())
            .map(|i| {
                self.flow[i]
                    + (0..p.len())
                        .map(|j| self.matrix[(i, j)] * (p[j] - self.pressure[j]))
                        .sum::<f64>()
            })
            .collect::<Vec<_>>();
        if q.iter().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("tetra multiscale response"));
        }
        Ok(q)
    }
}
pub(crate) struct Runner<'s, F: Fn() -> bool> {
    ports: &'s [Port],
    limits: Limits,
    old: &'s Circulation,
    dt: f64,
    cancel: &'s F,
    budget: AdvanceBudget,
    pub(crate) evaluations: usize,
    pub(crate) steps: usize,
    pub(crate) attempts: usize,
    external_authorized: bool,
}
impl<'s, F: Fn() -> bool> Runner<'s, F> {
    pub(crate) fn new(
        ports: &'s [Port],
        limits: Limits,
        old: &'s Circulation,
        dt: f64,
        cancel: &'s F,
        budget: AdvanceBudget,
    ) -> Self {
        Self {
            ports,
            limits,
            old,
            dt,
            cancel,
            budget,
            evaluations: 0,
            steps: 0,
            attempts: 0,
            external_authorized: false,
        }
    }
    /// Called only after the moving FSI adapter has verified the declared
    /// external ports and a face-connected fluid domain.
    pub(crate) fn authorize_external(&mut self) {
        self.external_authorized = true;
    }
    pub(crate) fn run(&mut self, q: &[f64]) -> Result<(Circulation, NetworkAdvance)> {
        self.run_linear(q, &vec![0.; q.len()])
    }
    /// Source is average + ((t-start)/dt - 1/2) * change, so its integral
    /// over the full interval is exactly average * dt in real arithmetic.
    pub(crate) fn run_linear(
        &mut self,
        q: &[f64],
        change: &[f64],
    ) -> Result<(Circulation, NetworkAdvance)> {
        if (self.cancel)() {
            return Err(Error::Cancelled);
        }
        if q.len() != self.ports.len()
            || change.len() != q.len()
            || q.iter().chain(change).any(|x| !x.is_finite())
        {
            return Err(Error::InvalidInput("tetra multiscale source waveform"));
        }
        if self.evaluations >= self.limits.maximum_network_evaluations {
            return Err(Error::ResourceLimit("tetra multiscale network evaluations"));
        }
        let remaining = AdvanceBudget {
            maximum_steps: self
                .budget
                .maximum_steps
                .saturating_sub(self.steps)
                .min(self.old.options.maximum_steps),
            maximum_attempts: self
                .budget
                .maximum_attempts
                .saturating_sub(self.attempts)
                .min(self.old.options.maximum_attempts),
        };
        if remaining.maximum_steps == 0 || remaining.maximum_attempts == 0 {
            return Err(Error::ResourceLimit("tetra multiscale network work"));
        }
        self.evaluations += 1;
        let mut result = self.old.clone();
        let mut sourced = SourcedCircuit {
            circuit: result.circuit.clone(),
            compartments: self.ports.iter().map(|p| p.compartment).collect(),
            sources: q.to_vec(),
            source_changes: change.to_vec(),
            start_time_s: result.time_seconds(),
            duration_s: self.dt,
        };
        sourced.circuit.external_armed = self.external_authorized;
        let stats = result.network.advance_coupled_bounded(
            Time::new::<second>(self.dt),
            &mut sourced,
            || {
                if (self.cancel)() {
                    Err(Error::Cancelled)
                } else {
                    Ok(())
                }
            },
            remaining,
        )?;
        self.steps = self
            .steps
            .checked_add(stats.steps)
            .ok_or(Error::ResourceLimit("tetra multiscale steps"))?;
        self.attempts = self
            .attempts
            .checked_add(stats.attempts)
            .ok_or(Error::ResourceLimit("tetra multiscale attempts"))?;
        sourced.circuit.external_armed = false;
        result.circuit = sourced.circuit;
        Ok((result, stats))
    }
    fn residual(&mut self, p: &[f64], response: &Response) -> Result<Vec<f64>> {
        let q = response.at(p)?;
        let (end, _) = self.run(&q)?;
        let pressures = end.pressures()?;
        let r = p
            .iter()
            .zip(self.ports)
            .map(|(&value, port)| value - pressures[port.compartment].value)
            .collect::<Vec<_>>();
        if r.iter().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("tetra multiscale pressure residual"));
        }
        Ok(r)
    }
    pub(crate) fn match_pressure(
        &mut self,
        mut p: Vec<f64>,
        response: &Response,
    ) -> Result<(Vec<f64>, usize)> {
        let n = p.len();
        let mut updates = 0;
        loop {
            let r = self.residual(&p, response)?;
            let norm = r.iter().fold(0f64, |m, x| m.max(x.abs()));
            if norm <= self.limits.pressure_tolerance_pa {
                break;
            }
            if updates >= self.limits.maximum_iterations {
                return Err(Error::Numerical("tetra multiscale iteration limit"));
            }
            let mut jac = DMatrix::<f64>::zeros(n, n);
            for j in 0..n {
                let mut probe = p.clone();
                probe[j] += self.limits.probe_pressure_pa;
                let step = probe[j] - p[j];
                if !step.is_finite() || step <= 0. {
                    return Err(Error::Numerical("tetra multiscale pressure probe"));
                }
                let rp = self.residual(&probe, response)?;
                for i in 0..n {
                    jac[(i, j)] = (rp[i] - r[i]) / step;
                }
            }
            if jac.iter().any(|v| !v.is_finite()) {
                return Err(Error::Numerical("tetra multiscale Jacobian"));
            }
            let delta = jac
                .lu()
                .solve(&DVector::from_iterator(n, r.iter().map(|x| -x)))
                .ok_or(Error::Numerical("tetra multiscale singular Jacobian"))?;
            let mut alpha = 1.;
            let mut accepted = None;
            for _ in 0..self.limits.maximum_backtracks {
                let candidate = p
                    .iter()
                    .zip(delta.iter())
                    .map(|(a, b)| a + alpha * b)
                    .collect::<Vec<_>>();
                if candidate.iter().all(|v| v.is_finite()) {
                    let rr = self.residual(&candidate, response)?;
                    if rr.iter().fold(0f64, |m, x| m.max(x.abs())) < norm {
                        accepted = Some(candidate);
                        break;
                    }
                }
                alpha *= 0.5;
            }
            p = accepted.ok_or(Error::Numerical("tetra multiscale line search"))?;
            updates += 1;
        }
        Ok((p, updates))
    }
}
pub(crate) fn validate_ports(
    selected: &[usize],
    density: f64,
    initial: &Circulation,
    ports: &[Port],
    limits: Limits,
) -> Result<Vec<usize>> {
    if ports.is_empty()
        || ports.len() > 8
        || selected.is_empty()
        || !(1..=64).contains(&limits.maximum_iterations)
        || !(1..=64).contains(&limits.maximum_backtracks)
        || !(1..=512).contains(&limits.maximum_network_evaluations)
        || [
            limits.probe_pressure_pa,
            limits.pressure_tolerance_pa,
            limits.volume_tolerance_m3,
        ]
        .iter()
        .any(|v| !v.is_finite() || *v <= 0.)
    {
        return Err(Error::InvalidInput("tetra multiscale ports or limits"));
    }
    if initial
        .network()
        .segments()
        .iter()
        .any(|s| (s.vessel().tube().density().value / density - 1.).abs() > 1e-12)
    {
        return Err(Error::InvalidInput("tetra multiscale density mismatch"));
    }
    let count = ports
        .iter()
        .try_fold(0usize, |a, p| a.checked_add(p.faces.len()))
        .ok_or(Error::ResourceLimit("tetra multiscale faces"))?;
    if count != selected.len() {
        return Err(Error::InvalidInput("tetra multiscale face coverage"));
    }
    let lookup = selected
        .iter()
        .enumerate()
        .map(|(i, &f)| (f, i))
        .collect::<HashMap<_, _>>();
    let mut face_port = vec![usize::MAX; selected.len()];
    for (i, port) in ports.iter().enumerate() {
        if port.faces.is_empty() || port.compartment >= initial.circuit().compartments().len() {
            return Err(Error::InvalidInput("tetra multiscale port"));
        }
        for face in &port.faces {
            let j = *lookup
                .get(face)
                .ok_or(Error::InvalidInput("unknown tetra multiscale face"))?;
            if face_port[j] != usize::MAX {
                return Err(Error::InvalidInput("duplicate tetra multiscale face"));
            }
            face_port[j] = i;
        }
    }
    if face_port.contains(&usize::MAX) {
        return Err(Error::InvalidInput("unassigned tetra multiscale face"));
    }
    Ok(face_port)
}
impl<'a, 'm> Coupler<'a, 'm> {
    pub fn new(
        model: &'a Model<'m>,
        initial: Circulation,
        ports: Vec<Port>,
        limits: Limits,
    ) -> Result<Self> {
        if !initial.external_links().is_empty() {
            return Err(Error::InvalidInput(
                "circulation requires moving FSI external coupling",
            ));
        }
        let face_port = validate_ports(
            model.traction_faces(),
            model.density_kg_m3(),
            &initial,
            &ports,
            limits,
        )?;
        Ok(Self {
            model,
            initial,
            ports,
            face_port,
            limits,
        })
    }
    pub fn initialize<'c>(&'c self, velocity: &[[f64; 3]]) -> Result<State<'c, 'a, 'm>> {
        let model: &'a Model<'m> = self.model;
        Ok(State {
            owner: self,
            fluid: model.initialize(velocity, self.initial.time_seconds())?,
            circulation: self.initial.clone(),
        })
    }
    pub fn trial<'c>(
        &'c self,
        old: &State<'c, 'a, 'm>,
        dt: f64,
        force: &[[f64; 3]],
        budget: AdvanceBudget,
        cancelled: impl Fn() -> bool,
    ) -> Result<Trial<'c, 'a, 'm>> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let time = old.fluid.time_s() + dt;
        if !ptr::eq(old.owner, self)
            || !dt.is_finite()
            || dt <= 0.
            || !time.is_finite()
            || time <= old.fluid.time_s()
            || budget.maximum_steps == 0
            || budget.maximum_attempts == 0
            || (old.fluid.time_s() - old.circulation.time_seconds()).abs()
                > 1e-14_f64.max(old.fluid.time_s().abs() * 1e-12)
        {
            return Err(Error::InvalidInput(
                "tetra multiscale state, time or budget",
            ));
        }
        let wall = vec![[0.; 3]; self.model.boundary_vertices().len()];
        let old_pressures = old.circulation.pressures()?;
        let base = self
            .ports
            .iter()
            .map(|p| old_pressures[p.compartment].value)
            .collect::<Vec<_>>();
        let (_, q0) = evaluate_ports(
            self.model,
            &self.face_port,
            &old.fluid,
            dt,
            (&wall, force),
            &base,
            &cancelled,
        )?;
        let n = self.ports.len();
        let mut matrix = DMatrix::<f64>::zeros(n, n);
        for j in 0..n {
            let mut p = base.clone();
            p[j] += self.limits.probe_pressure_pa;
            let step = p[j] - base[j];
            if !step.is_finite() || step <= 0. {
                return Err(Error::Numerical("tetra multiscale pressure probe"));
            }
            let (_, q) = evaluate_ports(
                self.model,
                &self.face_port,
                &old.fluid,
                dt,
                (&wall, force),
                &p,
                &cancelled,
            )?;
            for i in 0..n {
                matrix[(i, j)] = (q[i] - q0[i]) / step;
            }
        }
        if matrix.iter().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("tetra multiscale response"));
        }
        let response = Response {
            pressure: base.clone(),
            flow: q0,
            matrix,
        };
        let mut runner = Runner::new(
            &self.ports,
            self.limits,
            &old.circulation,
            dt,
            &cancelled,
            budget,
        );
        let (p, updates) = runner.match_pressure(base, &response)?;
        let (fluid, q) = evaluate_ports(
            self.model,
            &self.face_port,
            &old.fluid,
            dt,
            (&wall, force),
            &p,
            &cancelled,
        )?;
        let (circulation, network) = runner.run(&q)?;
        let end_pressure = circulation.pressures()?;
        let mismatch = p
            .iter()
            .zip(&self.ports)
            .map(|(&v, port)| (v - end_pressure[port.compartment].value).abs())
            .fold(0f64, f64::max);
        let volume_change = circulation.total_volume().value - old.circulation.total_volume().value;
        let source_residual = volume_change - dt * q.iter().sum::<f64>();
        let clock_error = (circulation.time_seconds() - fluid.time_s()).abs();
        if [mismatch, volume_change, source_residual, clock_error]
            .iter()
            .any(|v| !v.is_finite())
            || mismatch > self.limits.pressure_tolerance_pa
            || source_residual.abs() > self.limits.volume_tolerance_m3
            || volume_change.abs() > self.limits.volume_tolerance_m3
            || clock_error > 1e-14_f64.max(time.abs() * 1e-12)
        {
            return Err(Error::Numerical("tetra multiscale endpoint mismatch"));
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(Trial {
            state: State {
                owner: self,
                fluid,
                circulation,
            },
            pressures_pa: p,
            outward_flows_m3_s: q,
            network,
            maximum_pressure_residual_pa: mismatch,
            source_volume_residual_m3: source_residual,
            total_volume_change_m3: volume_change,
            iterations: updates,
            fluid_solve_count: n + 2,
            network_evaluations: runner.evaluations,
            network_steps: runner.steps,
            network_attempts: runner.attempts,
        })
    }
}
