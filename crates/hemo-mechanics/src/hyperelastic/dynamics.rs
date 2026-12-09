//! Undamped finite-strain Newmark dynamics with stationary constraints.
//!
//! Matching and fixed-reference mortar circulation runs and their checkpoints
//! use this state type; objective-interface trials also support finite strain.
pub mod active;
pub mod checkpoint;
use super::{
    Material, evaluate,
    static_solve::{self, DiagonalShift, Options, Problem},
};
use crate::{Constraint, dynamics::FixedDof};
use hemo_core::{Error, Result};
use hemo_geom::volume::TetrahedralMesh;

pub struct DynamicBody<'mesh> {
    mesh: &'mesh TetrahedralMesh,
    material: Material,
    options: Options,
    mass_kg: Vec<f64>,
    fixed: Vec<[bool; 3]>,
    constraints: Vec<Constraint>,
}

#[derive(Clone)]
pub struct State<'body, 'mesh> {
    body: &'body DynamicBody<'mesh>,
    time_s: f64,
    displacement_m: Vec<[f64; 3]>,
    velocity_m_s: Vec<[f64; 3]>,
    acceleration_m_s2: Vec<[f64; 3]>,
    force_n: Vec<[f64; 3]>,
    kinetic_energy_j: f64,
    strain_energy_j: f64,
}

#[derive(Debug)]
pub struct Diagnostics {
    pub initial_kinetic_energy_j: f64,
    pub final_kinetic_energy_j: f64,
    pub initial_strain_energy_j: f64,
    pub final_strain_energy_j: f64,
    pub external_work_j: f64,
    /// Total energy change minus endpoint-force trapezoidal work. This is not
    /// an exact nonlinear Newmark invariant.
    pub energy_residual_j: f64,
    pub free_residual_norm_n: f64,
    pub reaction_force_n: Vec<[f64; 3]>,
    pub minimum_jacobian: f64,
    pub newton_iterations: usize,
    pub linear_iterations: usize,
}

#[derive(Clone, Copy, Debug)]
pub struct Acceptance {
    pub relative_energy_residual: f64,
    pub absolute_energy_residual_j: f64,
}

/// A trial cannot become a state without an explicit energy-residual check.
///
/// ```compile_fail
/// use hemo_mechanics::hyperelastic::dynamics::Trial;
/// fn bypass_acceptance(trial: Trial<'_, '_>) {
///     let _ = trial.state;
/// }
/// ```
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
            return Err(Error::InvalidInput("hyperelastic dynamic acceptance"));
        }
        let d = &self.diagnostics;
        let scale = (d.initial_kinetic_energy_j + d.initial_strain_energy_j)
            .abs()
            .max((d.final_kinetic_energy_j + d.final_strain_energy_j).abs())
            .max(d.external_work_j.abs());
        let threshold = limits
            .absolute_energy_residual_j
            .max(limits.relative_energy_residual * scale);
        if !scale.is_finite() || !threshold.is_finite() || d.energy_residual_j.abs() > threshold {
            return Err(Error::Numerical("hyperelastic dynamic energy acceptance"));
        }
        Ok(self.state)
    }
}

fn check_field(field: &[[f64; 3]], n: usize) -> Result<()> {
    if field.len() != n || field.iter().flatten().any(|x| !x.is_finite()) {
        return Err(Error::InvalidInput("hyperelastic dynamic field"));
    }
    Ok(())
}

fn kinetic(mass: &[f64], velocity: &[[f64; 3]]) -> Result<f64> {
    let energy: f64 = mass
        .iter()
        .zip(velocity)
        .map(|(m, v)| 0.5 * m * v.iter().map(|x| x * x).sum::<f64>())
        .sum();
    if !energy.is_finite() || energy < 0.0 {
        return Err(Error::Numerical("hyperelastic dynamic kinetic energy"));
    }
    Ok(energy)
}

impl<'mesh> DynamicBody<'mesh> {
    /// Uniform density and equal lumped mass at each tetrahedron vertex.
    pub fn new(
        mesh: &'mesh TetrahedralMesh,
        material: Material,
        density_kg_m3: f64,
        fixed_dofs: &[FixedDof],
        options: Options,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        crate::check_cancel(&cancelled)?;
        if !density_kg_m3.is_finite() || density_kg_m3 <= 0.0 {
            return Err(Error::InvalidInput("hyperelastic dynamic density"));
        }
        let n = mesh.vertices_m().len();
        if fixed_dofs.len() > n.saturating_mul(3) {
            return Err(Error::InvalidInput("hyperelastic dynamic constraints"));
        }
        let mut fixed = vec![[false; 3]; n];
        let mut constraints = Vec::with_capacity(fixed_dofs.len());
        for dof in fixed_dofs {
            if dof.vertex >= n || dof.axis >= 3 || fixed[dof.vertex][dof.axis] {
                return Err(Error::InvalidInput("hyperelastic dynamic constraints"));
            }
            fixed[dof.vertex][dof.axis] = true;
            constraints.push(Constraint {
                vertex: dof.vertex,
                axis: dof.axis,
                displacement_m: 0.0,
            });
        }
        // The zero equilibrium preflight validates material, geometry limits,
        // options and the conservative per-step cell-work budget.
        let zero = vec![[0.0; 3]; n];
        static_solve::solve(
            mesh,
            material,
            &zero,
            &zero,
            &constraints,
            options,
            &cancelled,
        )?;
        let mut mass = vec![0.0; n];
        for (i, (&cell, geom)) in mesh.cells().iter().zip(mesh.cell_geometry()).enumerate() {
            if i % 1024 == 0 {
                crate::check_cancel(&cancelled)?;
            }
            let contribution = density_kg_m3 * geom.volume_m3() / 4.0;
            if !contribution.is_finite() || contribution <= 0.0 {
                return Err(Error::Numerical("hyperelastic dynamic cell mass"));
            }
            for vertex in cell {
                mass[vertex as usize] += contribution;
            }
        }
        if mass.iter().any(|m| !m.is_finite() || *m <= 0.0) {
            return Err(Error::Numerical("hyperelastic dynamic mass"));
        }
        crate::check_cancel(&cancelled)?;
        Ok(Self {
            mesh,
            material,
            options,
            mass_kg: mass,
            fixed,
            constraints,
        })
    }

    pub fn mesh(&self) -> &TetrahedralMesh {
        self.mesh
    }
    /// Conservative upper bound for one structural trial's cell applications.
    /// Vector operations and the earlier body/initial-state construction are
    /// excluded, as in the small-strain coupling work reservation.
    pub fn maximum_step_cell_applications(&self) -> usize {
        self.options
            .maximum_linear_iterations
            .saturating_add(self.options.maximum_backtracks)
            .saturating_add(2)
            .saturating_mul(self.options.maximum_newton_iterations)
            .saturating_add(1)
            .saturating_mul(self.mesh.cells().len())
    }
    pub fn lumped_mass_kg(&self) -> &[f64] {
        &self.mass_kg
    }

    /// Maximum force component on unconstrained degrees of freedom.
    pub fn maximum_free_force_n(
        &self,
        force_n: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<f64> {
        crate::check_cancel(&cancelled)?;
        check_field(force_n, self.fixed.len())?;
        let mut maximum = 0_f64;
        for (i, (force, fixed)) in force_n.iter().zip(&self.fixed).enumerate() {
            if i % 1024 == 0 {
                crate::check_cancel(&cancelled)?;
            }
            for (&value, &is_fixed) in force.iter().zip(fixed) {
                if !is_fixed {
                    maximum = maximum.max(value.abs());
                }
            }
        }
        Ok(maximum)
    }

    /// Solve static equilibrium from the supplied displacement guess, using
    /// this body's material, stationary constraints and bounded Newton options.
    /// Loads are assembled nodal forces; follower loading requires an outer solve.
    pub fn static_equilibrium(
        &self,
        initial_displacement_m: &[[f64; 3]],
        force_n: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<static_solve::Solution> {
        static_solve::solve(
            self.mesh,
            self.material,
            initial_displacement_m,
            force_n,
            &self.constraints,
            self.options,
            cancelled,
        )
    }

    /// Initialize at time zero, computing acceleration from force equilibrium.
    pub fn initial_state<'body>(
        &'body self,
        displacement: &[[f64; 3]],
        velocity: &[[f64; 3]],
        force: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<State<'body, 'mesh>> {
        crate::check_cancel(&cancelled)?;
        let n = self.mass_kg.len();
        for field in [displacement, velocity, force] {
            check_field(field, n)?;
        }
        for i in 0..n {
            for axis in 0..3 {
                if self.fixed[i][axis] && (displacement[i][axis] != 0.0 || velocity[i][axis] != 0.0)
                {
                    return Err(Error::InvalidInput(
                        "hyperelastic dynamic fixed initial state",
                    ));
                }
            }
        }
        let eval = evaluate(
            self.mesh,
            self.material,
            displacement,
            self.options.limits,
            &cancelled,
        )?;
        let mut acceleration = vec![[0.0; 3]; n];
        for i in 0..n {
            for axis in 0..3 {
                if !self.fixed[i][axis] {
                    acceleration[i][axis] =
                        (force[i][axis] - eval.internal_force_n[i][axis]) / self.mass_kg[i];
                }
            }
        }
        check_field(&acceleration, n)
            .map_err(|_| Error::Numerical("hyperelastic dynamic acceleration"))?;
        let kinetic_energy = kinetic(&self.mass_kg, velocity)?;
        crate::check_cancel(&cancelled)?;
        Ok(State {
            body: self,
            time_s: 0.0,
            displacement_m: displacement.to_vec(),
            velocity_m_s: velocity.to_vec(),
            acceleration_m_s2: acceleration,
            force_n: force.to_vec(),
            kinetic_energy_j: kinetic_energy,
            strain_energy_j: eval.strain_energy_j,
        })
    }
}

impl<'body, 'mesh> State<'body, 'mesh> {
    pub fn body(&self) -> &'body DynamicBody<'mesh> {
        self.body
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
    pub fn kinetic_energy_j(&self) -> f64 {
        self.kinetic_energy_j
    }
    pub fn strain_energy_j(&self) -> f64 {
        self.strain_energy_j
    }

    /// Average-acceleration Newmark trial using the next endpoint nodal force.
    pub fn trial_step(
        &self,
        dt: f64,
        next_force: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<Trial<'body, 'mesh>> {
        crate::check_cancel(&cancelled)?;
        let body = self.body;
        let n = body.mass_kg.len();
        check_field(next_force, n)?;
        let next_time = self.time_s + dt;
        let factor = 0.25 * dt * dt;
        if !dt.is_finite()
            || dt <= 0.0
            || !next_time.is_finite()
            || next_time <= self.time_s
            || !factor.is_finite()
            || factor <= 0.0
        {
            return Err(Error::InvalidInput("hyperelastic dynamic timestep"));
        }
        let mut predicted = vec![[0.0; 3]; n];
        let mut diagonal = vec![0.0; n];
        for i in 0..n {
            diagonal[i] = body.mass_kg[i] / factor;
            for (axis, pred) in predicted[i].iter_mut().enumerate() {
                if !body.fixed[i][axis] {
                    *pred = self.displacement_m[i][axis]
                        + dt * self.velocity_m_s[i][axis]
                        + factor * self.acceleration_m_s2[i][axis];
                }
            }
        }
        if diagonal.iter().any(|d| !d.is_finite() || *d <= 0.0) {
            return Err(Error::Numerical("hyperelastic dynamic effective mass"));
        }
        check_field(&predicted, n)
            .map_err(|_| Error::Numerical("hyperelastic dynamic predictor"))?;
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
                active: None,
            },
            &cancelled,
        )?;
        let mut acceleration = vec![[0.0; 3]; n];
        let mut velocity = vec![[0.0; 3]; n];
        let mut work = 0.0;
        for i in 0..n {
            for axis in 0..3 {
                if !body.fixed[i][axis] {
                    acceleration[i][axis] =
                        (solution.displacement_m[i][axis] - predicted[i][axis]) / factor;
                    velocity[i][axis] = self.velocity_m_s[i][axis]
                        + 0.5 * dt * (self.acceleration_m_s2[i][axis] + acceleration[i][axis]);
                }
                work += 0.5
                    * (self.force_n[i][axis] + next_force[i][axis])
                    * (solution.displacement_m[i][axis] - self.displacement_m[i][axis]);
            }
        }
        check_field(&acceleration, n)
            .map_err(|_| Error::Numerical("hyperelastic dynamic acceleration"))?;
        check_field(&velocity, n).map_err(|_| Error::Numerical("hyperelastic dynamic velocity"))?;
        let kinetic_energy = kinetic(&body.mass_kg, &velocity)?;
        let energy_residual = kinetic_energy + solution.evaluation.strain_energy_j
            - self.kinetic_energy_j
            - self.strain_energy_j
            - work;
        if !work.is_finite() || !energy_residual.is_finite() {
            return Err(Error::Numerical("hyperelastic dynamic energy"));
        }
        crate::check_cancel(&cancelled)?;
        let diagnostics = Diagnostics {
            initial_kinetic_energy_j: self.kinetic_energy_j,
            final_kinetic_energy_j: kinetic_energy,
            initial_strain_energy_j: self.strain_energy_j,
            final_strain_energy_j: solution.evaluation.strain_energy_j,
            external_work_j: work,
            energy_residual_j: energy_residual,
            free_residual_norm_n: solution.free_residual_norm_n,
            reaction_force_n: solution.reaction_force_n,
            minimum_jacobian: solution.evaluation.minimum_jacobian,
            newton_iterations: solution.iterations,
            linear_iterations: solution.linear_iterations,
        };
        let state = State {
            body,
            time_s: next_time,
            displacement_m: solution.displacement_m,
            velocity_m_s: velocity,
            acceleration_m_s2: acceleration,
            force_n: next_force.to_vec(),
            kinetic_energy_j: kinetic_energy,
            strain_energy_j: solution.evaluation.strain_energy_j,
        };
        Ok(Trial { state, diagnostics })
    }
}
