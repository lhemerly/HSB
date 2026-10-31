//! Experimental rigid tetrahedral fluid coupled to a closed 0D circuit.
use crate::tetra_rcr::evaluate_ports;
use hemo_core::{Error, Result};
use hemo_solver_0d::{
    OdeSystem,
    circuit::{ClosedLoop, PressureLaw},
};
use hemo_solver_3d::tetra_stokes::{Model, State as FluidState};
use nalgebra::{DMatrix, DVector};
use std::{collections::HashMap, ptr};

#[derive(Debug, Clone)]
pub struct Port {
    pub faces: Vec<usize>,
    pub compartment: usize,
}

#[derive(Debug, Clone, Copy)]
pub struct Limits {
    pub probe_pressure_pa: f64,
    pub volume_tolerance_m3: f64,
    pub total_volume_tolerance_m3: f64,
    pub maximum_iterations: usize,
    pub maximum_backtracks: usize,
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            probe_pressure_pa: 1.,
            volume_tolerance_m3: 1e-12,
            total_volume_tolerance_m3: 1e-11,
            maximum_iterations: 32,
            maximum_backtracks: 24,
        }
    }
}

#[derive(Debug)]
pub struct Coupler<'a, 'm> {
    model: &'a Model<'m>,
    circuit: ClosedLoop,
    ports: Vec<Port>,
    face_port: Vec<usize>,
    limits: Limits,
}
#[derive(Debug, Clone)]
pub struct State<'c, 'a, 'm> {
    owner: &'c Coupler<'a, 'm>,
    fluid: FluidState<'a, 'm>,
    volumes_m3: Vec<f64>,
}
impl<'c, 'a, 'm> State<'c, 'a, 'm> {
    pub fn fluid(&self) -> &FluidState<'a, 'm> {
        &self.fluid
    }
    pub fn volumes_m3(&self) -> &[f64] {
        &self.volumes_m3
    }
}
#[derive(Debug)]
pub struct Trial<'c, 'a, 'm> {
    state: State<'c, 'a, 'm>,
    pub port_pressures_pa: Vec<f64>,
    pub port_outward_flows_m3_s: Vec<f64>,
    pub connection_flows_m3_s: Vec<f64>,
    pub max_volume_residual_m3: f64,
    pub total_volume_change_m3: f64,
    pub iterations: usize,
    pub fluid_solve_count: usize,
}
impl<'c, 'a, 'm> Trial<'c, 'a, 'm> {
    pub fn state(&self) -> &State<'c, 'a, 'm> {
        &self.state
    }
    pub fn commit(self) -> State<'c, 'a, 'm> {
        self.state
    }
}

struct Response {
    base_pressure: Vec<f64>,
    base_flow: Vec<f64>,
    matrix: DMatrix<f64>,
}
impl Response {
    fn flow(&self, pressure: &[f64]) -> Vec<f64> {
        (0..pressure.len())
            .map(|i| {
                self.base_flow[i]
                    + (0..pressure.len())
                        .map(|j| self.matrix[(i, j)] * (pressure[j] - self.base_pressure[j]))
                        .sum::<f64>()
            })
            .collect()
    }
}
impl<'a, 'm> Coupler<'a, 'm> {
    pub fn new(
        model: &'a Model<'m>,
        circuit: ClosedLoop,
        ports: Vec<Port>,
        limits: Limits,
    ) -> Result<Self> {
        if ports.is_empty()
            || ports.len() > 8
            || model.traction_faces().is_empty()
            || !(1..=128).contains(&limits.maximum_iterations)
            || !(1..=64).contains(&limits.maximum_backtracks)
            || [
                limits.probe_pressure_pa,
                limits.volume_tolerance_m3,
                limits.total_volume_tolerance_m3,
            ]
            .iter()
            .any(|v| !v.is_finite() || *v <= 0.)
        {
            return Err(Error::InvalidInput("tetra circuit ports or limits"));
        }
        let selected = model.traction_faces();
        let count = ports
            .iter()
            .try_fold(0usize, |s, p| s.checked_add(p.faces.len()))
            .ok_or(Error::ResourceLimit("tetra circuit faces"))?;
        if count != selected.len() {
            return Err(Error::InvalidInput("tetra circuit face coverage"));
        }
        let lookup = selected
            .iter()
            .enumerate()
            .map(|(i, &f)| (f, i))
            .collect::<HashMap<_, _>>();
        let mut face_port = vec![usize::MAX; selected.len()];
        for (i, port) in ports.iter().enumerate() {
            if port.faces.is_empty() || port.compartment >= circuit.compartments().len() {
                return Err(Error::InvalidInput("tetra circuit port"));
            }
            for f in &port.faces {
                let j = *lookup
                    .get(f)
                    .ok_or(Error::InvalidInput("unknown tetra circuit face"))?;
                if face_port[j] != usize::MAX {
                    return Err(Error::InvalidInput("duplicate tetra circuit face"));
                }
                face_port[j] = i;
            }
        }
        if face_port.contains(&usize::MAX) {
            return Err(Error::InvalidInput("unassigned tetra circuit face"));
        }
        Ok(Self {
            model,
            circuit,
            ports,
            face_port,
            limits,
        })
    }
    pub fn initialize<'c>(
        &'c self,
        velocity: &[[f64; 3]],
        time_s: f64,
        volumes: &[f64],
    ) -> Result<State<'c, 'a, 'm>> {
        if volumes.len() != self.circuit.compartments().len()
            || volumes.iter().any(|v| !v.is_finite() || *v <= 0.)
            || !volumes.iter().sum::<f64>().is_finite()
        {
            return Err(Error::InvalidInput("tetra circuit initial volumes"));
        }
        let model: &'a Model<'m> = self.model;
        Ok(State {
            owner: self,
            fluid: model.initialize(velocity, time_s)?,
            volumes_m3: volumes.to_vec(),
        })
    }
    fn residual(
        &self,
        time: f64,
        dt: f64,
        old: &[f64],
        volumes: &[f64],
        response: &Response,
    ) -> Result<(Vec<f64>, Vec<f64>, Vec<f64>)> {
        let pressures = self.circuit.pressures_pa(time, volumes)?;
        let port_pressure = self
            .ports
            .iter()
            .map(|p| pressures[p.compartment])
            .collect::<Vec<_>>();
        let q = response.flow(&port_pressure);
        let mut rates = vec![0.; volumes.len()];
        self.circuit.rhs(time, volumes, &mut rates)?;
        for (port, &flow) in self.ports.iter().zip(&q) {
            rates[port.compartment] += flow;
        }
        let residual = volumes
            .iter()
            .zip(old)
            .zip(rates)
            .map(|((&v, &v0), r)| v - v0 - dt * r)
            .collect::<Vec<_>>();
        if residual.iter().chain(&q).any(|v| !v.is_finite()) {
            return Err(Error::Numerical("tetra circuit residual overflow"));
        }
        Ok((residual, pressures, q))
    }
    pub fn trial<'c>(
        &'c self,
        old: &State<'c, 'a, 'm>,
        dt: f64,
        force: &[[f64; 3]],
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
        {
            return Err(Error::InvalidInput("tetra circuit state or timestep"));
        }
        let wall = vec![[0.; 3]; self.model.boundary_vertices().len()];
        let pressures = self.circuit.pressures_pa(time, &old.volumes_m3)?;
        let base_pressure = self
            .ports
            .iter()
            .map(|p| pressures[p.compartment])
            .collect::<Vec<_>>();
        let (_, base_flow) = evaluate_ports(
            self.model,
            &self.face_port,
            &old.fluid,
            dt,
            (&wall, force),
            &base_pressure,
            &cancelled,
        )?;
        let nport = self.ports.len();
        let n = old.volumes_m3.len();
        let mut matrix = DMatrix::<f64>::zeros(nport, nport);
        for j in 0..nport {
            let mut probe = base_pressure.clone();
            probe[j] += self.limits.probe_pressure_pa;
            let step = probe[j] - base_pressure[j];
            if !step.is_finite() || step <= 0. {
                return Err(Error::Numerical("tetra circuit pressure probe"));
            }
            let (_, q) = evaluate_ports(
                self.model,
                &self.face_port,
                &old.fluid,
                dt,
                (&wall, force),
                &probe,
                &cancelled,
            )?;
            for i in 0..nport {
                matrix[(i, j)] = (q[i] - base_flow[i]) / step;
            }
        }
        if matrix.iter().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("tetra circuit response overflow"));
        }
        let response = Response {
            base_pressure,
            base_flow,
            matrix,
        };
        let slopes = self
            .circuit
            .compartments()
            .iter()
            .map(|c| match c.pressure_law {
                PressureLaw::Vascular { compliance, .. } => 1. / compliance.si(),
                PressureLaw::Chamber { elastance } => elastance.at(time),
                PressureLaw::AsymmetricChamber { elastance } => elastance.at(time),
            })
            .collect::<Vec<_>>();
        if slopes.iter().any(|s| !s.is_finite() || *s <= 0.) {
            return Err(Error::Numerical("tetra circuit pressure slope"));
        }
        let mut volumes = old.volumes_m3.clone();
        let mut updates = 0;
        loop {
            if cancelled() {
                return Err(Error::Cancelled);
            }
            let (r, pressures, _) =
                self.residual(time, dt, &old.volumes_m3, &volumes, &response)?;
            let norm = r.iter().fold(0f64, |m, v| m.max(v.abs()));
            if norm <= self.limits.volume_tolerance_m3 {
                break;
            }
            if updates >= self.limits.maximum_iterations {
                return Err(Error::Numerical("tetra circuit iteration limit"));
            }
            let mut jac = DMatrix::<f64>::identity(n, n);
            for edge in self.circuit.connections() {
                let g = 1.
                    / if pressures[edge.from] >= pressures[edge.to] {
                        edge.forward_resistance.si()
                    } else {
                        edge.reverse_resistance.si()
                    };
                jac[(edge.from, edge.from)] += dt * g * slopes[edge.from];
                jac[(edge.from, edge.to)] -= dt * g * slopes[edge.to];
                jac[(edge.to, edge.from)] -= dt * g * slopes[edge.from];
                jac[(edge.to, edge.to)] += dt * g * slopes[edge.to];
            }
            for (i, pi) in self.ports.iter().enumerate() {
                for (j, pj) in self.ports.iter().enumerate() {
                    jac[(pi.compartment, pj.compartment)] -=
                        dt * response.matrix[(i, j)] * slopes[pj.compartment];
                }
            }
            if jac.iter().any(|v| !v.is_finite()) {
                return Err(Error::Numerical("tetra circuit Jacobian overflow"));
            }
            let delta = jac
                .lu()
                .solve(&DVector::from_iterator(n, r.iter().map(|v| -v)))
                .ok_or(Error::Numerical("tetra circuit singular Jacobian"))?;
            let mut step = 1.;
            let mut accepted = None;
            for _ in 0..self.limits.maximum_backtracks {
                let candidate = volumes
                    .iter()
                    .zip(delta.iter())
                    .map(|(v, d)| v + step * d)
                    .collect::<Vec<_>>();
                if candidate.iter().all(|v| v.is_finite() && *v > 0.) {
                    let (rr, _, _) =
                        self.residual(time, dt, &old.volumes_m3, &candidate, &response)?;
                    let new_norm = rr.iter().fold(0f64, |m, v| m.max(v.abs()));
                    if new_norm < norm {
                        accepted = Some(candidate);
                        break;
                    }
                }
                step *= 0.5;
            }
            volumes = accepted.ok_or(Error::Numerical("tetra circuit line search"))?;
            updates += 1;
        }
        let pressures = self.circuit.pressures_pa(time, &volumes)?;
        let port_pressures = self
            .ports
            .iter()
            .map(|p| pressures[p.compartment])
            .collect::<Vec<_>>();
        let (fluid, flows) = evaluate_ports(
            self.model,
            &self.face_port,
            &old.fluid,
            dt,
            (&wall, force),
            &port_pressures,
            &cancelled,
        )?;
        let mut rates = vec![0.; n];
        self.circuit.rhs(time, &volumes, &mut rates)?;
        for (port, &q) in self.ports.iter().zip(&flows) {
            rates[port.compartment] += q;
        }
        let max_residual = volumes
            .iter()
            .zip(&old.volumes_m3)
            .zip(&rates)
            .map(|((&v, &v0), &r)| (v - v0 - dt * r).abs())
            .fold(0f64, f64::max);
        let total_change = volumes.iter().sum::<f64>() - old.volumes_m3.iter().sum::<f64>();
        let net_exchange = dt * flows.iter().sum::<f64>();
        if !max_residual.is_finite()
            || !total_change.is_finite()
            || !net_exchange.is_finite()
            || max_residual > self.limits.volume_tolerance_m3
            || total_change.abs() > self.limits.total_volume_tolerance_m3
            || net_exchange.abs() > self.limits.total_volume_tolerance_m3
        {
            return Err(Error::Numerical("tetra circuit endpoint conservation"));
        }
        let connections = self
            .circuit
            .connections()
            .iter()
            .map(|e| e.flow_m3_s(pressures[e.from], pressures[e.to]))
            .collect::<Vec<_>>();
        if connections.iter().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("tetra circuit connection flow"));
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(Trial {
            state: State {
                owner: self,
                fluid,
                volumes_m3: volumes,
            },
            port_pressures_pa: port_pressures,
            port_outward_flows_m3_s: flows,
            connection_flows_m3_s: connections,
            max_volume_residual_m3: max_residual,
            total_volume_change_m3: total_change,
            iterations: updates,
            fluid_solve_count: nport + 2,
        })
    }
}
