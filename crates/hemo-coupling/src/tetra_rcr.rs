//! Experimental backward-Euler coupling of a rigid tetrahedral flow step to
//! explicit RCR outlets. The venous pressure is an external reservoir.
use hemo_core::{Error, Result, boundary::WindkesselRcr};
use hemo_solver_3d::tetra_stokes::{Model, State as FluidState};
use nalgebra::{DMatrix, DVector};
use std::{collections::HashMap, ptr};

const MAX_PORTS: usize = 8;

pub(crate) fn evaluate_ports<'a, 'm>(
    model: &'a Model<'m>,
    face_port: &[usize],
    old: &FluidState<'a, 'm>,
    dt: f64,
    (boundary, force): (&[[f64; 3]], &[[f64; 3]]),
    pressure: &[f64],
    cancelled: &impl Fn() -> bool,
) -> Result<(FluidState<'a, 'm>, Vec<f64>)> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if face_port.len() != model.traction_faces().len()
        || face_port.iter().any(|&p| p >= pressure.len())
    {
        return Err(Error::InvalidInput("tetra pressure port mapping"));
    }
    let mesh = model.mesh();
    let traction = model
        .traction_faces()
        .iter()
        .zip(face_port)
        .map(|(&id, &port)| {
            mesh.boundary_faces()[id]
                .outward_normal()
                .map(|n| -pressure[port] * n)
        })
        .collect::<Vec<_>>();
    let fluid = model
        .trial_with_traction(old, dt, boundary, force, &traction, cancelled)?
        .commit();
    let mut flow = vec![0.; pressure.len()];
    for (i, (&id, &port)) in model.traction_faces().iter().zip(face_port).enumerate() {
        if i % 4096 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let face = &mesh.boundary_faces()[id];
        let normal = face.outward_normal();
        flow[port] += face.area_m2()
            * face
                .vertices()
                .iter()
                .map(|&v| {
                    fluid.velocity_m_s()[v as usize]
                        .iter()
                        .zip(normal)
                        .map(|(u, n)| u * n)
                        .sum::<f64>()
                        / 3.
                })
                .sum::<f64>();
    }
    if flow.iter().any(|v| !v.is_finite()) {
        return Err(Error::Numerical("tetra pressure port flow overflow"));
    }
    Ok((fluid, flow))
}

#[derive(Debug, Clone, Copy)]
pub struct Limits {
    /// Finite difference used to construct the affine fluid response.
    pub probe_pressure_pa: f64,
    pub pressure_tolerance_pa: f64,
    pub storage_tolerance_m3: f64,
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            probe_pressure_pa: 1.,
            pressure_tolerance_pa: 1e-6,
            storage_tolerance_m3: 1e-12,
        }
    }
}

/// Face IDs are indices into the model's boundary-face array, not vertex IDs.
#[derive(Debug, Clone)]
pub struct Port {
    pub faces: Vec<usize>,
    pub rcr: WindkesselRcr,
}

#[derive(Debug)]
pub struct Coupler<'a, 'm> {
    model: &'a Model<'m>,
    ports: Vec<Port>,
    face_port: Vec<usize>,
    limits: Limits,
}

#[derive(Debug, Clone)]
pub struct State<'c, 'a, 'm> {
    owner: &'c Coupler<'a, 'm>,
    fluid: FluidState<'a, 'm>,
    capacitor_pressure_pa: Vec<f64>,
}
impl<'c, 'a, 'm> State<'c, 'a, 'm> {
    pub fn fluid(&self) -> &FluidState<'a, 'm> {
        &self.fluid
    }
    pub fn capacitor_pressure_pa(&self) -> &[f64] {
        &self.capacitor_pressure_pa
    }
}

#[derive(Debug, Clone)]
pub struct PortStep {
    pub applied_pressure_pa: f64,
    pub outward_flow_m3_s: f64,
    pub capacitor_pressure_pa: f64,
    /// Positive flow leaves the capacitor toward the external venous reservoir.
    pub distal_flow_m3_s: f64,
    pub storage_residual_m3: f64,
    pub pressure_residual_pa: f64,
}

#[derive(Debug)]
pub struct Trial<'c, 'a, 'm> {
    state: State<'c, 'a, 'm>,
    pub ports: Vec<PortStep>,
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

impl<'a, 'm> Coupler<'a, 'm> {
    pub fn new(model: &'a Model<'m>, ports: Vec<Port>, limits: Limits) -> Result<Self> {
        if ports.is_empty()
            || ports.len() > MAX_PORTS
            || model.traction_faces().is_empty()
            || [
                limits.probe_pressure_pa,
                limits.pressure_tolerance_pa,
                limits.storage_tolerance_m3,
            ]
            .iter()
            .any(|v| !v.is_finite() || *v <= 0.)
        {
            return Err(Error::InvalidInput("tetra RCR ports or limits"));
        }
        let selected = model.traction_faces();
        let total_faces = ports
            .iter()
            .try_fold(0usize, |sum, port| sum.checked_add(port.faces.len()))
            .ok_or(Error::ResourceLimit("tetra RCR face count"))?;
        if total_faces != selected.len() {
            return Err(Error::InvalidInput("tetra RCR face coverage"));
        }
        let lookup = selected
            .iter()
            .enumerate()
            .map(|(i, &face)| (face, i))
            .collect::<HashMap<_, _>>();
        let mut mapping = vec![usize::MAX; selected.len()];
        for (i, port) in ports.iter().enumerate() {
            port.rcr.validate()?;
            if port.faces.is_empty() {
                return Err(Error::InvalidInput("empty tetra RCR port"));
            }
            for face in &port.faces {
                let j = lookup
                    .get(face)
                    .copied()
                    .ok_or(Error::InvalidInput("unknown tetra RCR face"))?;
                if mapping[j] != usize::MAX {
                    return Err(Error::InvalidInput("duplicate tetra RCR face"));
                }
                mapping[j] = i;
            }
        }
        if mapping.contains(&usize::MAX) {
            return Err(Error::InvalidInput("unassigned tetra RCR face"));
        }
        Ok(Self {
            model,
            ports,
            face_port: mapping,
            limits,
        })
    }

    pub fn initialize<'c>(
        &'c self,
        velocity: &[[f64; 3]],
        time_s: f64,
        capacitor_pressure_pa: &[f64],
    ) -> Result<State<'c, 'a, 'm>> {
        if capacitor_pressure_pa.len() != self.ports.len()
            || capacitor_pressure_pa.iter().any(|p| !p.is_finite())
        {
            return Err(Error::InvalidInput("tetra RCR initial pressures"));
        }
        let model: &'a Model<'m> = self.model;
        Ok(State {
            owner: self,
            fluid: model.initialize(velocity, time_s)?,
            capacitor_pressure_pa: capacitor_pressure_pa.to_vec(),
        })
    }

    fn evaluate(
        &self,
        old: &FluidState<'a, 'm>,
        dt: f64,
        boundary: &[[f64; 3]],
        force: &[[f64; 3]],
        pressure: &[f64],
        cancelled: &impl Fn() -> bool,
    ) -> Result<(FluidState<'a, 'm>, Vec<f64>)> {
        evaluate_ports(
            self.model,
            &self.face_port,
            old,
            dt,
            (boundary, force),
            pressure,
            cancelled,
        )
    }

    /// Solves each pressure probe from the same old state and returns a joint
    /// uncommitted endpoint. Prescribed velocity and force are endpoint values.
    pub fn trial<'c>(
        &'c self,
        old: &State<'c, 'a, 'm>,
        dt: f64,
        boundary: &[[f64; 3]],
        force: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<Trial<'c, 'a, 'm>> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        if !ptr::eq(old.owner, self) || !dt.is_finite() || dt <= 0. {
            return Err(Error::InvalidInput("tetra RCR state or timestep"));
        }
        let n = self.ports.len();
        let mut base_pressure = Vec::with_capacity(n);
        let mut effective_resistance = Vec::with_capacity(n);
        let mut conductance = Vec::with_capacity(n);
        for (i, port) in self.ports.iter().enumerate() {
            let c = port.rcr.compliance.si();
            let rd = port.rcr.distal.si();
            let a = c / dt + 1. / rd;
            let p =
                (c / dt * old.capacitor_pressure_pa[i] + port.rcr.venous_pressure.value / rd) / a;
            let r = port.rcr.proximal.si() + 1. / a;
            if !a.is_finite() || a <= 0. || !p.is_finite() || !r.is_finite() || r <= 0. {
                return Err(Error::Numerical("tetra RCR coefficient overflow"));
            }
            conductance.push(a);
            base_pressure.push(p);
            effective_resistance.push(r);
        }
        let (_, q0) = self.evaluate(&old.fluid, dt, boundary, force, &base_pressure, &cancelled)?;
        let mut response = DMatrix::<f64>::zeros(n, n);
        for j in 0..n {
            let mut probe = base_pressure.clone();
            probe[j] += self.limits.probe_pressure_pa;
            let step = probe[j] - base_pressure[j];
            if !step.is_finite() || step <= 0. {
                return Err(Error::Numerical("tetra RCR pressure probe"));
            }
            let (_, q) = self.evaluate(&old.fluid, dt, boundary, force, &probe, &cancelled)?;
            for i in 0..n {
                response[(i, j)] = (q[i] - q0[i]) / step;
            }
        }
        let mut matrix = DMatrix::<f64>::identity(n, n);
        let mut rhs = DVector::<f64>::zeros(n);
        for i in 0..n {
            rhs[i] = effective_resistance[i] * q0[i];
            for j in 0..n {
                matrix[(i, j)] -= effective_resistance[i] * response[(i, j)];
            }
        }
        if matrix.iter().chain(rhs.iter()).any(|v| !v.is_finite()) {
            return Err(Error::Numerical("tetra RCR response overflow"));
        }
        let delta = matrix
            .lu()
            .solve(&rhs)
            .ok_or(Error::Numerical("tetra RCR singular response"))?;
        let pressure = base_pressure
            .iter()
            .zip(delta.iter())
            .map(|(p, d)| p + d)
            .collect::<Vec<_>>();
        if pressure.iter().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("tetra RCR endpoint pressure"));
        }
        let (fluid, flows) =
            self.evaluate(&old.fluid, dt, boundary, force, &pressure, &cancelled)?;
        let mut capacitor_pressure_pa = Vec::with_capacity(n);
        let mut diagnostics = Vec::with_capacity(n);
        for i in 0..n {
            let rcr = self.ports[i].rcr;
            let pc = base_pressure[i] + flows[i] / conductance[i];
            let distal = (pc - rcr.venous_pressure.value) / rcr.distal.si();
            let storage_residual = rcr.compliance.si() * (pc - old.capacitor_pressure_pa[i])
                - dt * (flows[i] - distal);
            let pressure_residual = pressure[i] - (pc + rcr.proximal.si() * flows[i]);
            if [pc, distal, storage_residual, pressure_residual]
                .iter()
                .any(|v| !v.is_finite())
                || storage_residual.abs() > self.limits.storage_tolerance_m3
                || pressure_residual.abs() > self.limits.pressure_tolerance_pa
            {
                return Err(Error::Numerical("tetra RCR endpoint residual"));
            }
            capacitor_pressure_pa.push(pc);
            diagnostics.push(PortStep {
                applied_pressure_pa: pressure[i],
                outward_flow_m3_s: flows[i],
                capacitor_pressure_pa: pc,
                distal_flow_m3_s: distal,
                storage_residual_m3: storage_residual,
                pressure_residual_pa: pressure_residual,
            });
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(Trial {
            state: State {
                owner: self,
                fluid,
                capacitor_pressure_pa,
            },
            ports: diagnostics,
            fluid_solve_count: n + 2,
        })
    }
}
