//! Fixed-reference, undamped small-strain structural dynamics for research.
//!
//! Nodal forces are endpoint loads in SI units. This is not moving-mesh FSI.
pub mod checkpoint;
use super::{Material, Options, apply, check_cancel, dot, evaluate, validate};
use hemo_core::{Error, Result};
use hemo_geom::volume::TetrahedralMesh;

/// A stationary zero-displacement degree of freedom.
#[derive(Debug, Clone, Copy)]
pub struct FixedDof {
    pub vertex: usize,
    pub axis: usize,
}

/// Immutable model binding: each state belongs to this exact mesh and material.
pub struct DynamicBody<'mesh> {
    mesh: &'mesh TetrahedralMesh,
    material: Material,
    options: Options,
    lambda: f64,
    mu: f64,
    mass_kg: Vec<f64>,
    stiffness_diagonal: Vec<[f64; 3]>,
    fixed: Vec<[bool; 3]>,
}

/// Committed dynamic state. Loads are held as the previous endpoint loads.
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
    /// Trapezoidal endpoint-force work; constraints are stationary.
    pub external_work_j: f64,
    pub energy_residual_j: f64,
    pub free_residual_norm_n: f64,
    pub rhs_norm_n: f64,
    pub iterations: usize,
    /// Constraint force exerted on the solid; zero on free degrees.
    pub reaction_force_n: Vec<[f64; 3]>,
    pub maximum_strain: f64,
}

/// Tolerance for the discrete energy identity, not a physical-model accuracy gate.
#[derive(Clone, Copy, Debug)]
pub struct Acceptance {
    pub relative_energy_residual: f64,
    pub absolute_energy_residual_j: f64,
}

/// A candidate exposes diagnostics only and must pass acceptance to become state.
///
/// ```compile_fail
/// use hemo_mechanics::dynamics::Trial;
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
            || !(0. ..=0.1).contains(&limits.relative_energy_residual)
            || !limits.absolute_energy_residual_j.is_finite()
            || limits.absolute_energy_residual_j < 0.
        {
            return Err(Error::InvalidInput("dynamic elasticity acceptance"));
        }
        let d = &self.diagnostics;
        let scale = (d.initial_kinetic_energy_j + d.initial_strain_energy_j)
            .abs()
            .max((d.final_kinetic_energy_j + d.final_strain_energy_j).abs())
            .max(d.external_work_j.abs());
        let limit = limits
            .absolute_energy_residual_j
            .max(limits.relative_energy_residual * scale);
        if !scale.is_finite() || !limit.is_finite() || d.energy_residual_j.abs() > limit {
            return Err(Error::Numerical("dynamic elasticity energy acceptance"));
        }
        Ok(self.state)
    }
}

fn check_field(field: &[[f64; 3]], n: usize) -> Result<()> {
    if field.len() != n || field.iter().flatten().any(|x| !x.is_finite()) {
        Err(Error::InvalidInput("dynamic elasticity field"))
    } else {
        Ok(())
    }
}
fn kinetic(mass: &[f64], velocity: &[[f64; 3]]) -> Result<f64> {
    let mut result = 0.;
    for (&m, v) in mass.iter().zip(velocity) {
        result += 0.5 * m * v.iter().map(|x| x * x).sum::<f64>();
    }
    if !result.is_finite() || result < 0. {
        Err(Error::Numerical("dynamic elasticity kinetic energy"))
    } else {
        Ok(result)
    }
}

impl<'mesh> DynamicBody<'mesh> {
    /// Reference mesh bound to this model.
    pub fn mesh(&self) -> &TetrahedralMesh {
        self.mesh
    }

    /// Conservative per-trial upper bound used by coupled work admission.
    pub fn maximum_step_cell_applications(&self) -> usize {
        self.mesh
            .cells()
            .len()
            .saturating_mul(self.options.maximum_iterations.saturating_add(4))
    }

    /// Density is uniform in kg/m³; mass is lumped equally over each tetrahedron.
    /// Free rigid-body motion is allowed because positive mass makes the dynamic
    /// effective system nonsingular; all supplied constraints are stationary.
    pub fn new(
        mesh: &'mesh TetrahedralMesh,
        material: Material,
        density_kg_m3: f64,
        constraints: &[FixedDof],
        options: Options,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        check_cancel(&cancelled)?;
        let (lambda, mu) = validate(mesh, material, options)?;
        if !density_kg_m3.is_finite() || density_kg_m3 <= 0. {
            return Err(Error::InvalidInput("dynamic elasticity density"));
        }
        let n = mesh.vertices_m().len();
        if constraints.len() > n.saturating_mul(3) {
            return Err(Error::InvalidInput("dynamic elasticity constraints"));
        }
        if mesh
            .cells()
            .len()
            .saturating_mul(options.maximum_iterations.saturating_add(4))
            > options.maximum_cell_applications
        {
            return Err(Error::ResourceLimit("dynamic elasticity work budget"));
        }
        let mut fixed = vec![[false; 3]; n];
        for c in constraints {
            if c.vertex >= n || c.axis >= 3 || fixed[c.vertex][c.axis] {
                return Err(Error::InvalidInput("dynamic elasticity constraints"));
            }
            fixed[c.vertex][c.axis] = true;
        }
        let mut mass = vec![0.; n];
        let mut diagonal = vec![[0.; 3]; n];
        for (index, (&ids, geom)) in mesh.cells().iter().zip(mesh.cell_geometry()).enumerate() {
            if index % 1024 == 0 {
                check_cancel(&cancelled)?;
            }
            let part = density_kg_m3 * geom.volume_m3() / 4.;
            if !part.is_finite() || part <= 0. {
                return Err(Error::Numerical("dynamic elasticity cell mass"));
            }
            for (a, &v) in ids.iter().enumerate() {
                let v = v as usize;
                mass[v] += part;
                let g = geom.basis_gradients_per_meter()[a];
                let norm = g.iter().map(|x| x * x).sum::<f64>();
                for (axis, gradient) in g.iter().enumerate() {
                    diagonal[v][axis] +=
                        geom.volume_m3() * (mu * norm + (lambda + mu) * gradient * gradient);
                }
            }
        }
        if mass.iter().any(|x| !x.is_finite() || *x <= 0.)
            || diagonal
                .iter()
                .flatten()
                .any(|x| !x.is_finite() || *x <= 0.)
        {
            return Err(Error::Numerical("dynamic elasticity mass or stiffness"));
        }
        check_cancel(&cancelled)?;
        Ok(Self {
            mesh,
            material,
            options,
            lambda,
            mu,
            mass_kg: mass,
            stiffness_diagonal: diagonal,
            fixed,
        })
    }
    pub fn lumped_mass_kg(&self) -> &[f64] {
        &self.mass_kg
    }

    /// Maximum absolute nodal force over unconstrained degrees of freedom.
    /// Forces on stationary supports do not scale a free-equilibrium residual.
    pub fn maximum_free_force_n(
        &self,
        force_n: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<f64> {
        check_cancel(&cancelled)?;
        check_field(force_n, self.fixed.len())?;
        let mut maximum = 0f64;
        for (vertex, (force, fixed)) in force_n.iter().zip(&self.fixed).enumerate() {
            if vertex % 1024 == 0 {
                check_cancel(&cancelled)?;
            }
            for (&value, &is_fixed) in force.iter().zip(fixed) {
                if !is_fixed {
                    maximum = maximum.max(value.abs());
                }
            }
        }
        Ok(maximum)
    }

    /// Solve the static small-strain problem using this body's reference
    /// mesh, material, stationary constraints, and numerical options.
    /// Unlike a dynamic step, this requires constraints that eliminate rigid
    /// modes. The supplied force is an already assembled nodal load.
    pub fn static_equilibrium(
        &self,
        force_n: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<super::Solution> {
        check_cancel(&cancelled)?;
        let mut constraints = Vec::new();
        for (vertex, axes) in self.fixed.iter().enumerate() {
            if vertex % 1024 == 0 {
                check_cancel(&cancelled)?;
            }
            for (axis, &fixed) in axes.iter().enumerate() {
                if fixed {
                    constraints.push(super::Constraint {
                        vertex,
                        axis,
                        displacement_m: 0.,
                    });
                }
            }
        }
        super::solve(
            self.mesh,
            self.material,
            force_n,
            &[],
            &constraints,
            self.options,
            cancelled,
        )
    }

    /// Conservative upper bound on the largest angular frequency, in rad/s,
    /// of this body's undamped, fixed-reference, lumped-mass elastic system.
    ///
    /// This bounds the free-DOF eigenvalues of `M^(-1/2) K M^(-1/2)` by
    /// absolute row sums. Element contributions are bounded before assembly,
    /// so cancellations can make the result larger than the true frequency.
    /// This is an upper bound in exact arithmetic; floating-point rounding is
    /// not enclosed by an interval calculation.
    /// It excludes fluid added mass, damping and nonlinear material effects;
    /// it is not an accuracy or stability guarantee for a coupled simulation.
    /// A fully constrained body has no free modes and returns zero.
    /// `maximum_element_couplings` bounds the 144 local DOF pairs per cell.
    pub fn angular_frequency_upper_bound_rad_s(
        &self,
        maximum_element_couplings: usize,
        cancelled: impl Fn() -> bool,
    ) -> Result<f64> {
        check_cancel(&cancelled)?;
        let required = self
            .mesh
            .cells()
            .len()
            .checked_mul(144)
            .ok_or(Error::ResourceLimit("dynamic elasticity frequency work"))?;
        if required > maximum_element_couplings {
            return Err(Error::ResourceLimit("dynamic elasticity frequency work"));
        }
        let mut rows = vec![[0.; 3]; self.mass_kg.len()];
        for (idx, (&ids, geom)) in self
            .mesh
            .cells()
            .iter()
            .zip(self.mesh.cell_geometry())
            .enumerate()
        {
            if idx % 256 == 0 {
                check_cancel(&cancelled)?;
            }
            let gradients = geom.basis_gradients_per_meter();
            for (a, &va) in ids.iter().enumerate() {
                let va = va as usize;
                for i in 0..3 {
                    if self.fixed[va][i] {
                        continue;
                    }
                    for (b, &vb) in ids.iter().enumerate() {
                        let vb = vb as usize;
                        let dot: f64 = gradients[a]
                            .iter()
                            .zip(gradients[b])
                            .map(|(x, y)| x * y)
                            .sum();
                        for j in 0..3 {
                            if self.fixed[vb][j] {
                                continue;
                            }
                            let entry = geom.volume_m3()
                                * (self.lambda * gradients[a][i] * gradients[b][j]
                                    + self.mu
                                        * (gradients[a][j] * gradients[b][i]
                                            + if i == j { dot } else { 0. }));
                            let scaled = entry / self.mass_kg[va].sqrt() / self.mass_kg[vb].sqrt();
                            rows[va][i] += scaled.abs();
                            if !rows[va][i].is_finite() {
                                return Err(Error::Numerical("dynamic elasticity frequency bound"));
                            }
                        }
                    }
                }
            }
        }
        check_cancel(&cancelled)?;
        let bound = rows.iter().flatten().copied().fold(0f64, f64::max).sqrt();
        if !bound.is_finite() {
            return Err(Error::Numerical("dynamic elasticity frequency bound"));
        }
        Ok(bound)
    }
    /// Initializes a state at time zero and computes acceleration from equilibrium.
    pub fn initial_state<'body>(
        &'body self,
        displacement: &[[f64; 3]],
        velocity: &[[f64; 3]],
        force: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<State<'body, 'mesh>> {
        check_cancel(&cancelled)?;
        let n = self.mass_kg.len();
        check_field(displacement, n)?;
        check_field(velocity, n)?;
        check_field(force, n)?;
        for i in 0..n {
            for axis in 0..3 {
                if self.fixed[i][axis] && (displacement[i][axis] != 0. || velocity[i][axis] != 0.) {
                    return Err(Error::InvalidInput(
                        "dynamic elasticity fixed initial state",
                    ));
                }
            }
        }
        let evaluation = evaluate(
            self.mesh,
            self.material,
            displacement,
            self.options,
            &cancelled,
        )?;
        let mut acceleration = vec![[0.; 3]; n];
        for i in 0..n {
            for axis in 0..3 {
                if !self.fixed[i][axis] {
                    acceleration[i][axis] =
                        (force[i][axis] - evaluation.internal_force_n[i][axis]) / self.mass_kg[i];
                }
            }
        }
        check_field(&acceleration, n)
            .map_err(|_| Error::Numerical("dynamic elasticity initial acceleration"))?;
        let energy = kinetic(&self.mass_kg, velocity)?;
        check_cancel(&cancelled)?;
        Ok(State {
            body: self,
            time_s: 0.,
            displacement_m: displacement.to_vec(),
            velocity_m_s: velocity.to_vec(),
            acceleration_m_s2: acceleration,
            force_n: force.to_vec(),
            kinetic_energy_j: energy,
            strain_energy_j: evaluation.strain_energy_j,
        })
    }
    fn stiffness(&self, x: &[[f64; 3]], cancelled: &impl Fn() -> bool) -> Result<Vec<[f64; 3]>> {
        apply(self.mesh, x, self.lambda, self.mu, cancelled)
    }
    fn effective(
        &self,
        x: &[[f64; 3]],
        factor: f64,
        cancelled: &impl Fn() -> bool,
    ) -> Result<Vec<[f64; 3]>> {
        let mut k = self.stiffness(x, cancelled)?;
        for i in 0..k.len() {
            for axis in 0..3 {
                k[i][axis] = if self.fixed[i][axis] {
                    0.
                } else {
                    self.mass_kg[i] * x[i][axis] + factor * k[i][axis]
                };
            }
        }
        if k.iter().flatten().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("dynamic elasticity operator"));
        }
        Ok(k)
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
    /// Run one average-acceleration Newmark transaction with endpoint forces.
    pub fn trial_step(
        &self,
        dt: f64,
        next_force: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<Trial<'body, 'mesh>> {
        check_cancel(&cancelled)?;
        let body = self.body;
        let n = body.mass_kg.len();
        check_field(next_force, n)?;
        let next_time = self.time_s + dt;
        let factor = 0.25 * dt * dt;
        if !dt.is_finite()
            || dt <= 0.
            || !next_time.is_finite()
            || next_time <= self.time_s
            || !factor.is_finite()
            || factor <= 0.
        {
            return Err(Error::InvalidInput("dynamic elasticity timestep"));
        }
        let mut predicted = vec![[0.; 3]; n];
        for (i, p) in predicted.iter_mut().enumerate() {
            for (axis, v) in p.iter_mut().enumerate() {
                if !body.fixed[i][axis] {
                    *v = self.displacement_m[i][axis]
                        + dt * self.velocity_m_s[i][axis]
                        + factor * self.acceleration_m_s2[i][axis];
                }
            }
        }
        check_field(&predicted, n).map_err(|_| Error::Numerical("dynamic elasticity predictor"))?;
        let kp = body.stiffness(&predicted, &cancelled)?;
        let mut rhs = vec![[0.; 3]; n];
        let mut diagonal = vec![[0.; 3]; n];
        for i in 0..n {
            for axis in 0..3 {
                if !body.fixed[i][axis] {
                    rhs[i][axis] = next_force[i][axis] - kp[i][axis];
                    diagonal[i][axis] = body.mass_kg[i] + factor * body.stiffness_diagonal[i][axis];
                    if !rhs[i][axis].is_finite()
                        || !diagonal[i][axis].is_finite()
                        || diagonal[i][axis] <= 0.
                    {
                        return Err(Error::Numerical("dynamic elasticity linear system"));
                    }
                }
            }
        }
        let rhs_norm = dot(&rhs, &rhs).sqrt();
        if !rhs_norm.is_finite() || (rhs_norm == 0. && rhs.iter().flatten().any(|&x| x != 0.)) {
            return Err(Error::Numerical("dynamic elasticity residual"));
        }
        let threshold = body
            .options
            .absolute_tolerance_n
            .max(body.options.relative_tolerance * rhs_norm);
        let mut x = vec![[0.; 3]; n];
        let mut residual = rhs.clone();
        let mut z = vec![[0.; 3]; n];
        for i in 0..n {
            for axis in 0..3 {
                if !body.fixed[i][axis] {
                    z[i][axis] = residual[i][axis] / diagonal[i][axis];
                }
            }
        }
        let mut direction = z.clone();
        let mut rz = dot(&residual, &z);
        let mut iterations = 0;
        while dot(&residual, &residual).sqrt() > threshold {
            check_cancel(&cancelled)?;
            if iterations >= body.options.maximum_iterations {
                return Err(Error::ResourceLimit("dynamic elasticity iteration limit"));
            }
            let ad = body.effective(&direction, factor, &cancelled)?;
            let curvature = dot(&direction, &ad);
            if !curvature.is_finite() || curvature <= 0. || !rz.is_finite() || rz <= 0. {
                return Err(Error::Numerical("dynamic elasticity curvature"));
            }
            let alpha = rz / curvature;
            for i in 0..n {
                for axis in 0..3 {
                    x[i][axis] += alpha * direction[i][axis];
                    residual[i][axis] -= alpha * ad[i][axis];
                }
            }
            iterations += 1;
            if dot(&residual, &residual).sqrt() <= threshold {
                break;
            }
            for i in 0..n {
                for axis in 0..3 {
                    z[i][axis] = if body.fixed[i][axis] {
                        0.
                    } else {
                        residual[i][axis] / diagonal[i][axis]
                    };
                }
            }
            let next = dot(&residual, &z);
            if !next.is_finite() || next <= 0. {
                return Err(Error::Numerical(
                    "dynamic elasticity preconditioned residual",
                ));
            }
            let beta = next / rz;
            for i in 0..n {
                for axis in 0..3 {
                    direction[i][axis] = z[i][axis] + beta * direction[i][axis];
                }
            }
            rz = next;
        }
        let ax = body.effective(&x, factor, &cancelled)?;
        let mut true_residual = vec![[0.; 3]; n];
        for i in 0..n {
            for axis in 0..3 {
                true_residual[i][axis] = rhs[i][axis] - ax[i][axis];
            }
        }
        let residual_norm = dot(&true_residual, &true_residual).sqrt();
        if !residual_norm.is_finite() || residual_norm > threshold {
            return Err(Error::Numerical("dynamic elasticity true residual"));
        }
        let mut displacement = predicted;
        let mut velocity = vec![[0.; 3]; n];
        for i in 0..n {
            for axis in 0..3 {
                if !body.fixed[i][axis] {
                    displacement[i][axis] += factor * x[i][axis];
                    velocity[i][axis] = self.velocity_m_s[i][axis]
                        + 0.5 * dt * (self.acceleration_m_s2[i][axis] + x[i][axis]);
                }
            }
        }
        check_field(&velocity, n).map_err(|_| Error::Numerical("dynamic elasticity velocity"))?;
        let evaluation = evaluate(
            body.mesh,
            body.material,
            &displacement,
            body.options,
            &cancelled,
        )?;
        let kinetic_energy = kinetic(&body.mass_kg, &velocity)?;
        let mut work = 0.;
        let mut reaction = vec![[0.; 3]; n];
        for (i, force) in next_force.iter().enumerate() {
            for (axis, &f) in force.iter().enumerate() {
                work += 0.5
                    * (self.force_n[i][axis] + f)
                    * (displacement[i][axis] - self.displacement_m[i][axis]);
                if body.fixed[i][axis] {
                    reaction[i][axis] = evaluation.internal_force_n[i][axis] - f;
                }
            }
        }
        let energy_residual = (kinetic_energy + evaluation.strain_energy_j)
            - (self.kinetic_energy_j + self.strain_energy_j)
            - work;
        if !work.is_finite()
            || !energy_residual.is_finite()
            || reaction.iter().flatten().any(|v| !v.is_finite())
        {
            return Err(Error::Numerical("dynamic elasticity energy or reaction"));
        }
        check_cancel(&cancelled)?;
        let diagnostics = Diagnostics {
            initial_kinetic_energy_j: self.kinetic_energy_j,
            final_kinetic_energy_j: kinetic_energy,
            initial_strain_energy_j: self.strain_energy_j,
            final_strain_energy_j: evaluation.strain_energy_j,
            external_work_j: work,
            energy_residual_j: energy_residual,
            free_residual_norm_n: residual_norm,
            rhs_norm_n: rhs_norm,
            iterations,
            reaction_force_n: reaction,
            maximum_strain: evaluation.maximum_strain,
        };
        let state = State {
            body,
            time_s: next_time,
            displacement_m: displacement,
            velocity_m_s: velocity,
            acceleration_m_s2: x,
            force_n: next_force.to_vec(),
            kinetic_energy_j: kinetic_energy,
            strain_energy_j: evaluation.strain_energy_j,
        };
        Ok(Trial { state, diagnostics })
    }
}
