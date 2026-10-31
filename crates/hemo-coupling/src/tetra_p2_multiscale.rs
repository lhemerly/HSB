//! Partitioned quadratic tetrahedral flow to a closed 0D–1D circulation.
use crate::{
    Circulation,
    tetra_multiscale::{Limits, Port, Response, Runner, validate_ports},
};
use hemo_core::{Error, Result};
use hemo_solver_1d::network::{AdvanceBudget, NetworkAdvance};
use hemo_solver_3d::tetra_p2::{Inputs, Mode, Model, State as FluidState};
use hemo_solver_3d::tetra_stokes::NonlinearOptions;
use nalgebra::{DMatrix, DVector};
use std::ptr;

#[derive(Debug, Clone, Copy)]
pub enum FluidMode {
    Stokes,
    LaggedConvection,
}
#[derive(Debug)]
pub struct Coupler<'a, 'm> {
    model: &'a Model<'m>,
    initial: Circulation,
    ports: Vec<Port>,
    face_port: Vec<usize>,
    limits: Limits,
    mode: FluidMode,
    nonlinear: Option<NonlinearCoupling>,
}
#[derive(Debug, Clone, Copy)]
pub struct NonlinearCoupling {
    pub fluid: NonlinearOptions,
    pub maximum_fluid_evaluations: usize,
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
    /// Total P2 linear solves across all pressure evaluations.
    pub fluid_linear_solves: usize,
    /// Nonlinear convection defect for the accepted fluid candidate.
    pub nonlinear_defect_n: Option<f64>,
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

struct Candidate<'a, 'm> {
    fluid: FluidState<'a, 'm>,
    flow: Vec<f64>,
    circulation: Circulation,
    network: NetworkAdvance,
    residual: Vec<f64>,
    defect: f64,
}
struct NonlinearMatcher<'s, 'r, 'c, 'a, 'm, F: Fn() -> bool> {
    owner: &'s Coupler<'a, 'm>,
    old: &'s State<'c, 'a, 'm>,
    dt: f64,
    force: &'s [[f64; 3]],
    cancelled: &'s F,
    runner: &'r mut Runner<'s, F>,
    maximum_evaluations: usize,
    evaluations: usize,
    linear_solves: usize,
}
impl<'s, 'r, 'c, 'a, 'm, F: Fn() -> bool> NonlinearMatcher<'s, 'r, 'c, 'a, 'm, F> {
    fn evaluate(&mut self, p: &[f64]) -> Result<Candidate<'a, 'm>> {
        if (self.cancelled)() {
            return Err(Error::Cancelled);
        }
        if self.evaluations >= self.maximum_evaluations {
            return Err(Error::ResourceLimit(
                "P2 nonlinear multiscale fluid evaluations",
            ));
        }
        self.evaluations += 1;
        let (fluid, flow, solves, defect) =
            self.owner
                .evaluate(&self.old.fluid, self.dt, self.force, p, self.cancelled)?;
        self.linear_solves = self
            .linear_solves
            .checked_add(solves)
            .ok_or(Error::ResourceLimit(
                "P2 nonlinear multiscale linear solves",
            ))?;
        let (circulation, network) = self.runner.run(&flow)?;
        let pressures = circulation.pressures()?;
        let residual = p
            .iter()
            .zip(&self.owner.ports)
            .map(|(&v, port)| v - pressures[port.compartment].value)
            .collect::<Vec<_>>();
        if residual.iter().any(|v| !v.is_finite()) {
            return Err(Error::Numerical(
                "P2 nonlinear multiscale pressure residual",
            ));
        }
        Ok(Candidate {
            fluid,
            flow,
            circulation,
            network,
            residual,
            defect,
        })
    }
    fn solve(&mut self, mut p: Vec<f64>) -> Result<(Vec<f64>, Candidate<'a, 'm>, usize)> {
        let n = p.len();
        let mut updates = 0;
        let mut current = self.evaluate(&p)?;
        loop {
            let norm = current.residual.iter().fold(0f64, |m, x| m.max(x.abs()));
            if norm <= self.owner.limits.pressure_tolerance_pa {
                return Ok((p, current, updates));
            }
            if updates >= self.owner.limits.maximum_iterations {
                return Err(Error::Numerical("P2 nonlinear multiscale iteration limit"));
            }
            let mut jac = DMatrix::<f64>::zeros(n, n);
            for j in 0..n {
                let mut probe = p.clone();
                probe[j] += self.owner.limits.probe_pressure_pa;
                let step = probe[j] - p[j];
                if !step.is_finite() || step <= 0. {
                    return Err(Error::Numerical("P2 nonlinear multiscale pressure probe"));
                }
                let value = self.evaluate(&probe)?;
                for i in 0..n {
                    jac[(i, j)] = (value.residual[i] - current.residual[i]) / step;
                }
            }
            if jac.iter().any(|v| !v.is_finite()) {
                return Err(Error::Numerical("P2 nonlinear multiscale Jacobian"));
            }
            let delta = jac
                .lu()
                .solve(&DVector::from_iterator(
                    n,
                    current.residual.iter().map(|x| -x),
                ))
                .ok_or(Error::Numerical(
                    "P2 nonlinear multiscale singular Jacobian",
                ))?;
            let mut alpha = 1.;
            let mut accepted = None;
            for _ in 0..self.owner.limits.maximum_backtracks {
                let next = p
                    .iter()
                    .zip(delta.iter())
                    .map(|(a, b)| a + alpha * b)
                    .collect::<Vec<_>>();
                if next.iter().all(|v| v.is_finite()) {
                    let candidate = self.evaluate(&next)?;
                    if candidate.residual.iter().fold(0f64, |m, x| m.max(x.abs())) < norm {
                        accepted = Some((next, candidate));
                        break;
                    }
                }
                alpha *= 0.5;
            }
            let (next, candidate) =
                accepted.ok_or(Error::Numerical("P2 nonlinear multiscale line search"))?;
            p = next;
            current = candidate;
            updates += 1;
        }
    }
}

impl<'a, 'm> Coupler<'a, 'm> {
    pub fn new(
        model: &'a Model<'m>,
        initial: Circulation,
        ports: Vec<Port>,
        limits: Limits,
        mode: FluidMode,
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
            mode,
            nonlinear: None,
        })
    }
    /// Select full nonlinear fluid solves for every pressure evaluation.
    pub fn new_nonlinear(
        model: &'a Model<'m>,
        initial: Circulation,
        ports: Vec<Port>,
        limits: Limits,
        nonlinear: NonlinearCoupling,
    ) -> Result<Self> {
        let o = nonlinear.fluid;
        if !(1..=512).contains(&nonlinear.maximum_fluid_evaluations)
            || !(1..=256).contains(&o.maximum_solves)
            || !o.absolute_defect_n.is_finite()
            || o.absolute_defect_n < 0.
            || !o.relative_defect.is_finite()
            || o.relative_defect < 0.
            || (o.absolute_defect_n == 0. && o.relative_defect == 0.)
            || !o.relaxation.is_finite()
            || o.relaxation <= 0.
            || o.relaxation > 1.
        {
            return Err(Error::InvalidInput("P2 nonlinear multiscale limits"));
        }
        let mut result = Self::new(model, initial, ports, limits, FluidMode::LaggedConvection)?;
        result.nonlinear = Some(nonlinear);
        Ok(result)
    }
    pub fn initialize<'c>(&'c self, velocity: &[[f64; 3]]) -> Result<State<'c, 'a, 'm>> {
        let model: &'a Model<'m> = self.model;
        Ok(State {
            owner: self,
            fluid: model.initialize(velocity, self.initial.time_seconds())?,
            circulation: self.initial.clone(),
        })
    }
    fn evaluate(
        &self,
        old: &FluidState<'a, 'm>,
        dt: f64,
        force: &[[f64; 3]],
        pressure: &[f64],
        cancelled: &impl Fn() -> bool,
    ) -> Result<(FluidState<'a, 'm>, Vec<f64>, usize, f64)> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let mesh = self.model.mesh();
        let wall = vec![[0.; 3]; self.model.boundary_nodes().len()];
        let traction = self
            .model
            .traction_faces()
            .iter()
            .zip(&self.face_port)
            .map(|(&id, &port)| {
                mesh.boundary_faces()[id]
                    .outward_normal()
                    .map(|n| -pressure[port] * n)
            })
            .collect::<Vec<_>>();
        let mode = match self.nonlinear {
            Some(o) => Mode::Nonlinear(o.fluid),
            None => match self.mode {
                FluidMode::Stokes => Mode::Stokes,
                FluidMode::LaggedConvection => Mode::Lagged,
            },
        };
        let trial = self.model.trial_with_traction(
            old,
            dt,
            Inputs {
                boundary_velocity: &wall,
                body_force: force,
            },
            &traction,
            mode,
            cancelled,
        )?;
        let solves = trial.diagnostics().solves;
        let defect = trial.diagnostics().nonlinear_defect_n;
        let fluid = trial.commit();
        let mut q = vec![0.; self.ports.len()];
        for (i, (&face, &port)) in self
            .model
            .traction_faces()
            .iter()
            .zip(&self.face_port)
            .enumerate()
        {
            if i % 4096 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            q[port] += self.model.boundary_face_flux_m3_s(&fluid, face)?;
        }
        if q.iter().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("P2 multiscale flow"));
        }
        Ok((fluid, q, solves, defect))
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
            return Err(Error::InvalidInput("P2 multiscale state, time or budget"));
        }
        let pressures = old.circulation.pressures()?;
        let base = self
            .ports
            .iter()
            .map(|p| pressures[p.compartment].value)
            .collect::<Vec<_>>();
        let n = self.ports.len();
        let mut runner = Runner::new(
            &self.ports,
            self.limits,
            &old.circulation,
            dt,
            &cancelled,
            budget,
        );
        let (
            p,
            fluid,
            q,
            circulation,
            network,
            updates,
            fluid_evaluations,
            linear_solves,
            nonlinear_defect,
        ) = if let Some(options) = self.nonlinear {
            let mut matcher = NonlinearMatcher {
                owner: self,
                old,
                dt,
                force,
                cancelled: &cancelled,
                runner: &mut runner,
                maximum_evaluations: options.maximum_fluid_evaluations,
                evaluations: 0,
                linear_solves: 0,
            };
            let (p, candidate, updates) = matcher.solve(base)?;
            (
                p,
                candidate.fluid,
                candidate.flow,
                candidate.circulation,
                candidate.network,
                updates,
                matcher.evaluations,
                matcher.linear_solves,
                Some(candidate.defect),
            )
        } else {
            let (_, q0, first_solves, _) =
                self.evaluate(&old.fluid, dt, force, &base, &cancelled)?;
            let mut linear_solves = first_solves;
            let mut matrix = DMatrix::<f64>::zeros(n, n);
            for j in 0..n {
                let mut probe = base.clone();
                probe[j] += self.limits.probe_pressure_pa;
                let step = probe[j] - base[j];
                if !step.is_finite() || step <= 0. {
                    return Err(Error::Numerical("P2 multiscale pressure probe"));
                }
                let (_, q, solves, _) = self.evaluate(&old.fluid, dt, force, &probe, &cancelled)?;
                linear_solves = linear_solves
                    .checked_add(solves)
                    .ok_or(Error::ResourceLimit("P2 multiscale linear solves"))?;
                for i in 0..n {
                    matrix[(i, j)] = (q[i] - q0[i]) / step;
                }
            }
            if matrix.iter().any(|v| !v.is_finite()) {
                return Err(Error::Numerical("P2 multiscale response"));
            }
            let response = Response {
                pressure: base.clone(),
                flow: q0,
                matrix,
            };
            let (p, updates) = runner.match_pressure(base, &response)?;
            let (fluid, q, solves, _) = self.evaluate(&old.fluid, dt, force, &p, &cancelled)?;
            linear_solves = linear_solves
                .checked_add(solves)
                .ok_or(Error::ResourceLimit("P2 multiscale linear solves"))?;
            let (circulation, network) = runner.run(&q)?;
            (
                p,
                fluid,
                q,
                circulation,
                network,
                updates,
                n + 2,
                linear_solves,
                None,
            )
        };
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
            return Err(Error::Numerical("P2 multiscale endpoint mismatch"));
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
            fluid_solve_count: fluid_evaluations,
            fluid_linear_solves: linear_solves,
            nonlinear_defect_n: nonlinear_defect,
            network_evaluations: runner.evaluations,
            network_steps: runner.steps,
            network_attempts: runner.attempts,
        })
    }
}
