//! Pressure-matched active finite-strain FSI and circulation.
use super::{
    Inputs, Options, SourceProfile, mesh_face_flux, pressure_jacobian_probe, pressure_line_search,
    validate_declared_domain, validate_kinetic_port_conventions,
};
use crate::{
    Circulation,
    surface_motion::SurfaceMotion,
    tetra_multiscale::{Runner, validate_ports},
    tetra_p2_fsi,
};
use hemo_core::{Error, Result};
use hemo_mechanics::hyperelastic::dynamics;
use hemo_solver_1d::network::{AdvanceBudget, NetworkAdvance};
use hemo_solver_3d::tetra_p2;
use nalgebra::{DMatrix, DVector};

/// Old states and endpoint pressures for a matching-interface active trial.
#[derive(Clone, Copy)]
pub struct ActiveHyperelasticOld<'s, 'body, 'mesh> {
    pub interface: &'s SurfaceMotion<'s>,
    pub fluid: &'s tetra_p2::State<'s, 's>,
    pub solid: &'s dynamics::active::State<'body, 'mesh>,
    pub circulation: &'s Circulation,
    pub face_pressure_pa: &'s [f64],
}

/// Accepted active FSI and circulation candidate, with pressure and work accounting.
pub struct ActiveHyperelasticTrial<'body, 'mesh> {
    fsi: tetra_p2_fsi::ActiveHyperelasticStep<'body, 'mesh>,
    circulation: Circulation,
    pub network: NetworkAdvance,
    pub port_pressures_pa: Vec<f64>,
    pub port_relative_volumes_m3: Vec<f64>,
    pub port_source_start_m3_s: Vec<f64>,
    pub port_source_end_m3_s: Vec<f64>,
    pub maximum_pressure_residual_pa: f64,
    pub circuit_source_residual_m3: f64,
    pub total_volume_change_m3: f64,
    pub pressure_updates: usize,
    pub pressure_nonlinear_backtracks: usize,
    pub fsi_evaluations: usize,
    pub network_evaluations: usize,
    pub network_steps: usize,
    pub network_attempts: usize,
}
impl<'body, 'mesh> ActiveHyperelasticTrial<'body, 'mesh> {
    pub fn fsi(&self) -> &tetra_p2_fsi::ActiveHyperelasticStep<'body, 'mesh> {
        &self.fsi
    }
    pub fn circulation(&self) -> &Circulation {
        &self.circulation
    }
    pub fn commit(
        self,
    ) -> (
        tetra_p2_fsi::ActiveHyperelasticStep<'body, 'mesh>,
        Circulation,
    ) {
        (self.fsi, self.circulation)
    }
}

struct Candidate<'body, 'mesh> {
    fsi: tetra_p2_fsi::ActiveHyperelasticStep<'body, 'mesh>,
    circulation: Circulation,
    network: NetworkAdvance,
    port_volume: Vec<f64>,
    source_start: Vec<f64>,
    source_end: Vec<f64>,
    residual: Vec<f64>,
}

struct Matcher<'a, 's, 'body, 'mesh, F: Fn() -> bool> {
    old: ActiveHyperelasticOld<'s, 'body, 'mesh>,
    next_tension_pa: &'s [f64],
    inputs: Inputs<'s>,
    options: &'a Options,
    face_port: Vec<usize>,
    runner: Runner<'a, F>,
    cancelled: &'a F,
    evaluations: usize,
}
impl<'a, 's, 'body, 'mesh, F: Fn() -> bool> Matcher<'a, 's, 'body, 'mesh, F> {
    fn evaluate(&mut self, pressure: &[f64]) -> Result<Candidate<'body, 'mesh>> {
        if (self.cancelled)() {
            return Err(Error::Cancelled);
        }
        if self.evaluations >= self.options.maximum_fsi_evaluations {
            return Err(Error::ResourceLimit("FSI circulation evaluations"));
        }
        if pressure.len() != self.options.ports.len() || pressure.iter().any(|x| !x.is_finite()) {
            return Err(Error::InvalidInput("FSI circulation pressure"));
        }
        self.evaluations += 1;
        let face_pressure: Vec<_> = self.face_port.iter().map(|&port| pressure[port]).collect();
        let fsi_inputs = tetra_p2_fsi::Inputs {
            fluid_mode: self.inputs.fluid_mode,
            other_fluid_increment_m: self.inputs.other_fluid_increment_m,
            fluid_body_force_n_m3: self.inputs.fluid_body_force_n_m3,
            port_pressure_pa: &face_pressure,
            old_port_pressure_pa: Some(self.old.face_pressure_pa),
            port_traction_offsets: self.inputs.port_traction_offsets,
            old_external_solid_force_n: self.inputs.old_external_solid_force_n,
            new_external_solid_force_n: self.inputs.new_external_solid_force_n,
        };
        let fsi = tetra_p2_fsi::trial_active_hyperelastic_step(
            self.old.interface,
            self.old.fluid,
            self.old.solid,
            self.next_tension_pa,
            self.inputs.dt_s,
            fsi_inputs,
            self.options.fsi,
            self.cancelled,
        )?;
        let mut port_volume = vec![0.; self.options.ports.len()];
        let mut change = vec![0.; self.options.ports.len()];
        for (j, (&face, &port)) in self
            .old
            .fluid
            .model()
            .traction_faces()
            .iter()
            .zip(&self.face_port)
            .enumerate()
        {
            if j % 4096 == 0 && (self.cancelled)() {
                return Err(Error::Cancelled);
            }
            let exchange = fsi.boundary_exchange()[face];
            port_volume[port] += exchange.relative_volume_m3;
            if self.options.source_profile == SourceProfile::Linear {
                let old_mesh_flux = mesh_face_flux(
                    self.old.fluid.model().mesh(),
                    fsi.initial_mesh_velocity_m_s(),
                    face,
                )?;
                let new_mesh_flux =
                    mesh_face_flux(fsi.endpoint_mesh(), fsi.endpoint_mesh_velocity_m_s(), face)?;
                change[port] += (exchange.endpoint_fluid_flux_m3_s - new_mesh_flux)
                    - (exchange.initial_fluid_flux_m3_s - old_mesh_flux);
            }
        }
        let rates: Vec<_> = port_volume.iter().map(|v| v / self.inputs.dt_s).collect();
        let source_start: Vec<_> = rates
            .iter()
            .zip(&change)
            .map(|(q, dq)| q - 0.5 * dq)
            .collect();
        let source_end: Vec<_> = rates
            .iter()
            .zip(&change)
            .map(|(q, dq)| q + 0.5 * dq)
            .collect();
        if rates
            .iter()
            .chain(&source_start)
            .chain(&source_end)
            .any(|v| !v.is_finite())
        {
            return Err(Error::Numerical("FSI circulation port exchange"));
        }
        let (circulation, network) = self.runner.run_linear(&rates, &change)?;
        let current = circulation.pressures()?;
        let residual: Vec<_> = pressure
            .iter()
            .zip(&self.options.ports)
            .map(|(p, port)| p - current[port.compartment].value)
            .collect();
        if residual.iter().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("FSI circulation pressure residual"));
        }
        Ok(Candidate {
            fsi,
            circulation,
            network,
            port_volume,
            source_start,
            source_end,
            residual,
        })
    }
}

/// Pressure-match one active FSI/circulation step, replaying every probe from
/// the same old states. The endpoint tensions are fixed across all probes.
pub fn trial_active_hyperelastic<'s, 'body, 'mesh>(
    old: ActiveHyperelasticOld<'s, 'body, 'mesh>,
    inputs: Inputs<'s>,
    next_tension_pa: &'s [f64],
    options: &'s Options,
    budget: AdvanceBudget,
    cancelled: impl Fn() -> bool,
) -> Result<ActiveHyperelasticTrial<'body, 'mesh>> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if !inputs.dt_s.is_finite()
        || inputs.dt_s <= 0.
        || budget.maximum_steps == 0
        || budget.maximum_attempts == 0
        || !(1..=256).contains(&options.maximum_fsi_evaluations)
    {
        return Err(Error::InvalidInput("FSI circulation step or budget"));
    }
    if options.fsi.time_scheme != tetra_p2::TimeScheme::BackwardEuler
        || next_tension_pa.len() != old.solid.tension_pa().len()
    {
        return Err(Error::InvalidInput(
            "active FSI circulation tension or time scheme",
        ));
    }
    for (i, &tension) in next_tension_pa.iter().enumerate() {
        if i % 1024 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        if !tension.is_finite() || tension < 0. {
            return Err(Error::InvalidInput("active FSI circulation tension"));
        }
    }
    let time = old.fluid.time_s();
    let tolerance = 1e-14_f64.max(time.abs() * 1e-12);
    if (time - old.solid.time_s()).abs() > tolerance
        || (time - old.circulation.time_seconds()).abs() > tolerance
    {
        return Err(Error::InvalidInput("FSI circulation time mismatch"));
    }
    let selected = old.fluid.model().traction_faces();
    validate_kinetic_port_conventions(&options.ports, old.fluid.model().kinetic_pressure_faces())?;
    let face_port = validate_ports(
        selected,
        old.fluid.model().density_kg_m3(),
        old.circulation,
        &options.ports,
        options.coupling,
    )?;
    validate_declared_domain(
        old.circulation,
        &options.ports,
        old.fluid.model().mesh(),
        &cancelled,
    )?;
    if old.face_pressure_pa.len() != selected.len()
        || old.face_pressure_pa.iter().any(|p| !p.is_finite())
    {
        return Err(Error::InvalidInput("FSI circulation prior face pressures"));
    }
    let pressures = old.circulation.pressures()?;
    let base: Vec<_> = options
        .ports
        .iter()
        .map(|port| pressures[port.compartment].value)
        .collect();
    if old
        .face_pressure_pa
        .iter()
        .zip(&face_port)
        .any(|(&p, &port)| (p - base[port]).abs() > options.coupling.pressure_tolerance_pa)
    {
        return Err(Error::InvalidInput(
            "FSI circulation prior pressure mismatch",
        ));
    }
    let maximum = options.maximum_fsi_evaluations as u64;
    for (per, limit) in [
        (
            options.fsi.maximum_sparse_work,
            options.maximum_total_sparse_work,
        ),
        (
            options.fsi.maximum_structural_cell_applications,
            options.maximum_total_structural_cell_applications,
        ),
        (
            options.fsi.maximum_harmonic_cell_applications,
            options.maximum_total_harmonic_cell_applications,
        ),
        (
            options.fsi.maximum_total_jacobian_subintervals,
            options.maximum_total_jacobian_subintervals,
        ),
    ] {
        if per.checked_mul(maximum).is_none_or(|v| v > limit) {
            return Err(Error::ResourceLimit("FSI circulation admitted work"));
        }
    }
    let mut runner = Runner::new(
        &options.ports,
        options.coupling,
        old.circulation,
        inputs.dt_s,
        &cancelled,
        budget,
    );
    if !old.circulation.external_links().is_empty() {
        runner.authorize_external();
    }
    let mut matcher = Matcher {
        old,
        next_tension_pa,
        inputs,
        options,
        face_port,
        runner,
        cancelled: &cancelled,
        evaluations: 0,
    };
    let mut p = base;
    let mut current = matcher.evaluate(&p)?;
    let mut updates = 0;
    let mut nonlinear_backtracks = 0;
    loop {
        let norm = current.residual.iter().fold(0f64, |a, x| a.max(x.abs()));
        if norm <= options.coupling.pressure_tolerance_pa {
            break;
        }
        if updates >= options.coupling.maximum_iterations {
            return Err(Error::Numerical("FSI circulation pressure iteration limit"));
        }
        let n = p.len();
        let mut jacobian = DMatrix::<f64>::zeros(n, n);
        for j in 0..n {
            let (sample, step, rejected) =
                pressure_jacobian_probe(&p, j, options.coupling.probe_pressure_pa, |probe| {
                    matcher.evaluate(probe)
                })?;
            nonlinear_backtracks += rejected;
            for i in 0..n {
                jacobian[(i, j)] = (sample.residual[i] - current.residual[i]) / step;
            }
        }
        if jacobian.iter().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("FSI circulation pressure Jacobian"));
        }
        let direction = jacobian
            .lu()
            .solve(&DVector::from_iterator(
                n,
                current.residual.iter().map(|x| -x),
            ))
            .ok_or(Error::Numerical("FSI circulation singular Jacobian"))?;
        let (next, candidate, rejected) = pressure_line_search(
            &p,
            direction.as_slice(),
            norm,
            options.coupling.maximum_backtracks,
            |next| {
                let candidate = matcher.evaluate(next)?;
                let candidate_norm = candidate.residual.iter().fold(0f64, |a, x| a.max(x.abs()));
                Ok((candidate, candidate_norm))
            },
        )?;
        nonlinear_backtracks += rejected;
        p = next;
        current = candidate;
        updates += 1;
    }
    let old_volume: f64 = old
        .fluid
        .model()
        .mesh()
        .cell_geometry()
        .iter()
        .map(|g| g.volume_m3())
        .sum();
    let new_volume: f64 = current
        .fsi
        .endpoint_mesh()
        .cell_geometry()
        .iter()
        .map(|g| g.volume_m3())
        .sum();
    let circuit_change =
        current.circulation.total_volume().value - old.circulation.total_volume().value;
    let source_residual = circuit_change - current.port_volume.iter().sum::<f64>();
    let total_change = circuit_change + (new_volume - old_volume);
    let pressure_residual = current.residual.iter().fold(0f64, |a, x| a.max(x.abs()));
    let clock_error = (current.circulation.time_seconds() - current.fsi.solid().time_s()).abs();
    if [
        source_residual,
        total_change,
        pressure_residual,
        clock_error,
    ]
    .iter()
    .any(|v| !v.is_finite())
        || source_residual.abs() > options.coupling.volume_tolerance_m3
        || total_change.abs() > options.coupling.volume_tolerance_m3
        || pressure_residual > options.coupling.pressure_tolerance_pa
        || clock_error > 1e-14_f64.max(current.circulation.time_seconds().abs() * 1e-12)
    {
        return Err(Error::Numerical("FSI circulation acceptance"));
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(ActiveHyperelasticTrial {
        fsi: current.fsi,
        circulation: current.circulation,
        network: current.network,
        port_pressures_pa: p,
        port_relative_volumes_m3: current.port_volume,
        port_source_start_m3_s: current.source_start,
        port_source_end_m3_s: current.source_end,
        maximum_pressure_residual_pa: pressure_residual,
        circuit_source_residual_m3: source_residual,
        total_volume_change_m3: total_change,
        pressure_updates: updates,
        pressure_nonlinear_backtracks: nonlinear_backtracks,
        fsi_evaluations: matcher.evaluations,
        network_evaluations: matcher.runner.evaluations,
        network_steps: matcher.runner.steps,
        network_attempts: matcher.runner.attempts,
    })
}
