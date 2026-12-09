//! Finite-strain Newmark dynamics with prescribed cellwise active fiber stress.
//!
//! Activation is prescribed at each endpoint. The active state is a separate
//! type so it cannot be advanced or checkpointed by the passive-only API.
use super::{Acceptance, DynamicBody, check_field, kinetic};
use crate::hyperelastic::{
    active,
    static_solve::{self, DiagonalShift, Problem},
};
use hemo_core::{Error, Result};

#[derive(Clone)]
pub struct State<'body, 'mesh> {
    body: &'body DynamicBody<'mesh>,
    fibers: Vec<[f64; 3]>,
    tension_pa: Vec<f64>,
    time_s: f64,
    displacement_m: Vec<[f64; 3]>,
    velocity_m_s: Vec<[f64; 3]>,
    acceleration_m_s2: Vec<[f64; 3]>,
    force_n: Vec<[f64; 3]>,
    active_force_n: Vec<[f64; 3]>,
    kinetic_energy_j: f64,
    strain_energy_j: f64,
}

#[derive(Debug)]
pub struct Diagnostics {
    pub initial_kinetic_energy_j: f64,
    pub final_kinetic_energy_j: f64,
    pub initial_passive_strain_energy_j: f64,
    pub final_passive_strain_energy_j: f64,
    pub external_work_j: f64,
    /// Trapezoidal work supplied to the body by active stress, the negative of
    /// the active internal-force work. This is not an exact time integral.
    pub active_work_j: f64,
    pub energy_residual_j: f64,
    pub free_residual_norm_n: f64,
    pub reaction_force_n: Vec<[f64; 3]>,
    pub minimum_jacobian: f64,
    pub newton_iterations: usize,
    pub linear_iterations: usize,
}

/// Trial state requires an explicit energy-residual acceptance check.
pub struct Trial<'body, 'mesh> {
    state: State<'body, 'mesh>,
    diagnostics: Diagnostics,
}
impl<'body, 'mesh> Trial<'body, 'mesh> {
    pub fn diagnostics(&self) -> &Diagnostics {
        &self.diagnostics
    }
    pub fn commit(self, limits: Acceptance) -> Result<State<'body, 'mesh>> {
        if !limits.relative_energy_residual.is_finite()
            || !(0.0..=0.1).contains(&limits.relative_energy_residual)
            || !limits.absolute_energy_residual_j.is_finite()
            || limits.absolute_energy_residual_j < 0.0
        {
            return Err(Error::InvalidInput(
                "hyperelastic active dynamic acceptance",
            ));
        }
        let d = &self.diagnostics;
        let scale = (d.initial_kinetic_energy_j + d.initial_passive_strain_energy_j)
            .abs()
            .max((d.final_kinetic_energy_j + d.final_passive_strain_energy_j).abs())
            .max(d.external_work_j.abs())
            .max(d.active_work_j.abs());
        let threshold = limits
            .absolute_energy_residual_j
            .max(limits.relative_energy_residual * scale);
        if !scale.is_finite() || !threshold.is_finite() || d.energy_residual_j.abs() > threshold {
            return Err(Error::Numerical(
                "hyperelastic active dynamic energy acceptance",
            ));
        }
        Ok(self.state)
    }
}

impl<'mesh> DynamicBody<'mesh> {
    /// Initialize activation and acceleration on this body's exact mesh.
    /// Reference fibers and initial tension are copied into the owned state.
    pub fn initial_active_state<'body>(
        &'body self,
        displacement: &[[f64; 3]],
        velocity: &[[f64; 3]],
        force: &[[f64; 3]],
        field: active::Field<'_>,
        cancelled: impl Fn() -> bool,
    ) -> Result<State<'body, 'mesh>> {
        crate::check_cancel(&cancelled)?;
        let n = self.mass_kg.len();
        for value in [displacement, velocity, force] {
            check_field(value, n)?;
        }
        for i in 0..n {
            if i % 1024 == 0 {
                crate::check_cancel(&cancelled)?;
            }
            for axis in 0..3 {
                if self.fixed[i][axis] && (displacement[i][axis] != 0.0 || velocity[i][axis] != 0.0)
                {
                    return Err(Error::InvalidInput(
                        "hyperelastic active dynamic fixed initial state",
                    ));
                }
            }
        }
        let work = self
            .mesh
            .cells()
            .len()
            .checked_mul(6)
            .ok_or(Error::ResourceLimit("hyperelastic active dynamic work"))?;
        if work > self.options.maximum_cell_applications {
            return Err(Error::ResourceLimit("hyperelastic active dynamic work"));
        }
        let combined = active::evaluate(
            self.mesh,
            self.material,
            displacement,
            field,
            self.options.limits,
            &cancelled,
        )?;
        let active_force = active::force_from_evaluation(self.mesh, field, &combined, &cancelled)?;
        let mut acceleration = vec![[0.; 3]; n];
        for i in 0..n {
            if i % 1024 == 0 {
                crate::check_cancel(&cancelled)?;
            }
            for axis in 0..3 {
                if !self.fixed[i][axis] {
                    acceleration[i][axis] =
                        (force[i][axis] - combined.internal_force_n[i][axis]) / self.mass_kg[i];
                }
            }
        }
        check_field(&active_force, n)
            .map_err(|_| Error::Numerical("hyperelastic active dynamic force"))?;
        check_field(&acceleration, n)
            .map_err(|_| Error::Numerical("hyperelastic active dynamic acceleration"))?;
        let energy = kinetic(&self.mass_kg, velocity)?;
        crate::check_cancel(&cancelled)?;
        Ok(State {
            body: self,
            fibers: field.reference_fibers.to_vec(),
            tension_pa: field.tension_pa.to_vec(),
            time_s: 0.,
            displacement_m: displacement.to_vec(),
            velocity_m_s: velocity.to_vec(),
            acceleration_m_s2: acceleration,
            force_n: force.to_vec(),
            active_force_n: active_force,
            kinetic_energy_j: energy,
            strain_energy_j: combined.strain_energy_j,
        })
    }
}

impl<'body, 'mesh> State<'body, 'mesh> {
    pub fn body(&self) -> &'body DynamicBody<'mesh> {
        self.body
    }
    /// Conservative per-trial cell applications, saturating on overflow.
    pub fn maximum_step_cell_applications(&self) -> usize {
        self.body
            .maximum_step_cell_applications()
            .saturating_mul(4)
            .saturating_add(self.body.mesh.cells().len().saturating_mul(2))
    }
    pub fn time_s(&self) -> f64 {
        self.time_s
    }
    pub fn displacement_m(&self) -> &[[f64; 3]] {
        &self.displacement_m
    }
    pub fn velocity_m_s(&self) -> &[[f64; 3]] {
        &self.velocity_m_s
    }
    pub fn acceleration_m_s2(&self) -> &[[f64; 3]] {
        &self.acceleration_m_s2
    }
    pub fn force_n(&self) -> &[[f64; 3]] {
        &self.force_n
    }
    pub fn active_force_n(&self) -> &[[f64; 3]] {
        &self.active_force_n
    }
    pub fn reference_fibers(&self) -> &[[f64; 3]] {
        &self.fibers
    }
    pub fn tension_pa(&self) -> &[f64] {
        &self.tension_pa
    }
    pub fn kinetic_energy_j(&self) -> f64 {
        self.kinetic_energy_j
    }
    pub fn passive_strain_energy_j(&self) -> f64 {
        self.strain_energy_j
    }

    pub fn trial_step(
        &self,
        dt: f64,
        next_force: &[[f64; 3]],
        next_tension_pa: &[f64],
        cancelled: impl Fn() -> bool,
    ) -> Result<Trial<'body, 'mesh>> {
        crate::check_cancel(&cancelled)?;
        let body = self.body;
        let n = body.mass_kg.len();
        check_field(next_force, n)?;
        let time = self.time_s + dt;
        let factor = 0.25 * dt * dt;
        if !dt.is_finite()
            || dt <= 0.
            || !time.is_finite()
            || time <= self.time_s
            || !factor.is_finite()
            || factor <= 0.
        {
            return Err(Error::InvalidInput("hyperelastic active dynamic timestep"));
        }
        let work = body
            .maximum_step_cell_applications()
            .checked_mul(4)
            .and_then(|x| {
                body.mesh
                    .cells()
                    .len()
                    .checked_mul(2)
                    .and_then(|extra| x.checked_add(extra))
            })
            .ok_or(Error::ResourceLimit("hyperelastic active dynamic work"))?;
        if work > body.options.maximum_cell_applications {
            return Err(Error::ResourceLimit("hyperelastic active dynamic work"));
        }
        let field = active::Field {
            reference_fibers: &self.fibers,
            tension_pa: next_tension_pa,
        };
        let mut predicted = vec![[0.; 3]; n];
        let mut diagonal = vec![0.; n];
        for i in 0..n {
            if i % 1024 == 0 {
                crate::check_cancel(&cancelled)?;
            }
            diagonal[i] = body.mass_kg[i] / factor;
            for (axis, pred) in predicted[i].iter_mut().enumerate() {
                if !body.fixed[i][axis] {
                    *pred = self.displacement_m[i][axis]
                        + dt * self.velocity_m_s[i][axis]
                        + factor * self.acceleration_m_s2[i][axis];
                }
            }
        }
        if diagonal.iter().any(|x| !x.is_finite() || *x <= 0.) {
            return Err(Error::Numerical(
                "hyperelastic active dynamic effective mass",
            ));
        }
        check_field(&predicted, n)
            .map_err(|_| Error::Numerical("hyperelastic active dynamic predictor"))?;
        let solution = static_solve::solve_problem(
            Problem {
                mesh: body.mesh,
                material: body.material,
                initial_displacement_m: &self.displacement_m,
                external_force_n: next_force,
                constraints: &body.constraints,
                options: body.options,
                shift: Some(DiagonalShift {
                    diagonal: &diagonal,
                    center: &predicted,
                }),
                active: Some(field),
            },
            &cancelled,
        )?;
        let active_force =
            active::force_from_evaluation(body.mesh, field, &solution.evaluation, &cancelled)?;
        let mut acceleration = vec![[0.; 3]; n];
        let mut velocity = vec![[0.; 3]; n];
        let mut external_work = 0.;
        let mut active_work = 0.;
        for i in 0..n {
            if i % 1024 == 0 {
                crate::check_cancel(&cancelled)?;
            }
            for axis in 0..3 {
                if !body.fixed[i][axis] {
                    acceleration[i][axis] =
                        (solution.displacement_m[i][axis] - predicted[i][axis]) / factor;
                    velocity[i][axis] = self.velocity_m_s[i][axis]
                        + 0.5 * dt * (self.acceleration_m_s2[i][axis] + acceleration[i][axis]);
                }
                let du = solution.displacement_m[i][axis] - self.displacement_m[i][axis];
                external_work += 0.5 * (self.force_n[i][axis] + next_force[i][axis]) * du;
                active_work -= 0.5 * (self.active_force_n[i][axis] + active_force[i][axis]) * du;
            }
        }
        for value in [&acceleration, &velocity, &active_force] {
            check_field(value, n)
                .map_err(|_| Error::Numerical("hyperelastic active dynamic field"))?;
        }
        let energy = kinetic(&body.mass_kg, &velocity)?;
        let residual = energy + solution.evaluation.strain_energy_j
            - self.kinetic_energy_j
            - self.strain_energy_j
            - external_work
            - active_work;
        if !external_work.is_finite() || !active_work.is_finite() || !residual.is_finite() {
            return Err(Error::Numerical("hyperelastic active dynamic energy"));
        }
        crate::check_cancel(&cancelled)?;
        let diagnostics = Diagnostics {
            initial_kinetic_energy_j: self.kinetic_energy_j,
            final_kinetic_energy_j: energy,
            initial_passive_strain_energy_j: self.strain_energy_j,
            final_passive_strain_energy_j: solution.evaluation.strain_energy_j,
            external_work_j: external_work,
            active_work_j: active_work,
            energy_residual_j: residual,
            free_residual_norm_n: solution.free_residual_norm_n,
            reaction_force_n: solution.reaction_force_n,
            minimum_jacobian: solution.evaluation.minimum_jacobian,
            newton_iterations: solution.iterations,
            linear_iterations: solution.linear_iterations,
        };
        let state = State {
            body,
            fibers: self.fibers.clone(),
            tension_pa: next_tension_pa.to_vec(),
            time_s: time,
            displacement_m: solution.displacement_m,
            velocity_m_s: velocity,
            acceleration_m_s2: acceleration,
            force_n: next_force.to_vec(),
            active_force_n: active_force,
            kinetic_energy_j: energy,
            strain_energy_j: solution.evaluation.strain_energy_j,
        };
        Ok(Trial { state, diagnostics })
    }
}
