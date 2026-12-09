//! P1 finite-strain neo-Hookean/Miehe material and tetrahedral operators.
//!
//! This provides force, energy and tangent evaluation together with bounded
//! static and dynamic solvers, including a standalone matching-interface FSI
//! path. They are not clinically validated. Near-incompressible displacement
//! elements may lock.
//! Coordinates, displacements and forces use SI.
pub mod active;
pub mod dynamics;
pub mod static_solve;
use hemo_core::{Error, Result};
use hemo_geom::volume::TetrahedralMesh;
use nalgebra::Matrix3;

/// Isotropic moduli derived from Young's modulus and Poisson ratio.
#[derive(Clone, Copy, Debug)]
pub struct Material {
    pub young_modulus_pa: f64,
    pub poisson_ratio: f64,
}

impl Material {
    fn moduli(self) -> Result<(f64, f64)> {
        let e = self.young_modulus_pa;
        let nu = self.poisson_ratio;
        if !e.is_finite() || e <= 0.0 || !nu.is_finite() || nu <= -1.0 || nu > 0.49 {
            return Err(Error::InvalidInput("hyperelastic material"));
        }
        let mu = e / (2.0 * (1.0 + nu));
        let bulk = e / (3.0 * (1.0 - 2.0 * nu));
        if !mu.is_finite() || mu <= 0.0 || !bulk.is_finite() || bulk <= 0.0 {
            return Err(Error::InvalidInput("hyperelastic material range"));
        }
        Ok((mu, bulk))
    }
}

#[derive(Clone, Copy, Debug)]
pub struct Limits {
    pub maximum_vertices: usize,
    pub maximum_cells: usize,
    /// Reject cells at or below this positive determinant of deformation.
    pub minimum_jacobian: f64,
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            maximum_vertices: 50_000,
            maximum_cells: 100_000,
            minimum_jacobian: 1e-8,
        }
    }
}

/// Energy is per reference volume, and stress is first Piola–Kirchhoff.
#[derive(Clone, Copy, Debug)]
pub struct MaterialResponse {
    pub jacobian: f64,
    pub energy_density_j_m3: f64,
    pub first_piola_pa: [[f64; 3]; 3],
}

#[derive(Clone, Copy, Debug)]
pub struct CellState {
    pub deformation_gradient: [[f64; 3]; 3],
    pub response: MaterialResponse,
}

#[derive(Debug)]
pub struct Evaluation {
    pub cells: Vec<CellState>,
    pub internal_force_n: Vec<[f64; 3]>,
    pub strain_energy_j: f64,
    pub minimum_jacobian: f64,
}

fn matrix(value: [[f64; 3]; 3]) -> Matrix3<f64> {
    Matrix3::from_row_slice(&[
        value[0][0],
        value[0][1],
        value[0][2],
        value[1][0],
        value[1][1],
        value[1][2],
        value[2][0],
        value[2][1],
        value[2][2],
    ])
}
fn rows(value: &Matrix3<f64>) -> [[f64; 3]; 3] {
    std::array::from_fn(|i| std::array::from_fn(|j| value[(i, j)]))
}
fn contraction(a: &Matrix3<f64>, b: &Matrix3<f64>) -> f64 {
    a.iter().zip(b.iter()).map(|(x, y)| x * y).sum()
}
fn finite(m: &Matrix3<f64>) -> bool {
    m.iter().all(|x| x.is_finite())
}

// x - ln(1+x), evaluated without cancellation near the reference state.
fn miehe_volume_energy(x: f64) -> f64 {
    if x.abs() < 1e-4 {
        x * x * (0.5 + x * (-1.0 / 3.0 + x * (0.25 + x * (-0.2 + x / 6.0))))
    } else {
        x - x.ln_1p()
    }
}

// exp(x) - 1 - x without cancellation for small x.
fn expm1_minus_x(x: f64) -> f64 {
    if x.abs() < 0.05 {
        x * x
            * (0.5
                + x * (1.0 / 6.0
                    + x * (1.0 / 24.0
                        + x * (1.0 / 120.0
                            + x * (1.0 / 720.0
                                + x * (1.0 / 5040.0 + x * (1.0 / 40320.0 + x / 362880.0)))))))
    } else {
        x.exp_m1() - x
    }
}

struct Terms {
    f: Matrix3<f64>,
    inverse_transpose: Matrix3<f64>,
    jacobian: f64,
    invariant: f64,
    isochoric_scale: f64,
    mu: f64,
    bulk: f64,
}

fn terms(material: Material, f: Matrix3<f64>, minimum_jacobian: f64) -> Result<Terms> {
    let (mu, bulk) = material.moduli()?;
    if !finite(&f) {
        return Err(Error::InvalidInput("hyperelastic deformation gradient"));
    }
    let jacobian = f.determinant();
    if !jacobian.is_finite() || jacobian <= minimum_jacobian {
        return Err(Error::Numerical(
            "hyperelastic nonpositive or small Jacobian",
        ));
    }
    let inverse_transpose = f
        .try_inverse()
        .ok_or(Error::Numerical("hyperelastic inverse"))?
        .transpose();
    let invariant = contraction(&f, &f);
    let isochoric_scale = jacobian.powf(-2.0 / 3.0);
    if !finite(&inverse_transpose) || !invariant.is_finite() || !isochoric_scale.is_finite() {
        return Err(Error::Numerical("hyperelastic deformation overflow"));
    }
    Ok(Terms {
        f,
        inverse_transpose,
        jacobian,
        invariant,
        isochoric_scale,
        mu,
        bulk,
    })
}

fn response(t: &Terms) -> Result<MaterialResponse> {
    // Expand around the identity so the linear terms in the isochoric
    // invariant cancel algebraically, before floating-point evaluation.
    // Stress and tangent continue to use the original material law.
    let h = t.f - Matrix3::identity();
    let small = h.iter().all(|value| value.abs() < 0.05);
    let (iso, volume_change) = if small {
        let trace = h.trace();
        let quadratic_j = 0.5 * (trace * trace - (h * h).trace());
        let cubic_j = h.determinant();
        let delta_j = trace + quadratic_j + cubic_j;
        let norm_squared = contraction(&h, &h);
        let delta_i = 2.0 * trace + norm_squared;
        let q = -2.0 / 3.0 * delta_j.ln_1p();
        let delta_scale = q.exp_m1();
        let iso = 2.0 * miehe_volume_energy(delta_j) - 2.0 * (quadratic_j + cubic_j)
            + norm_squared
            + 3.0 * expm1_minus_x(q)
            + delta_scale * delta_i;
        (iso, delta_j)
    } else {
        (t.isochoric_scale * t.invariant - 3.0, t.jacobian - 1.0)
    };
    if !iso.is_finite()
        || iso < -64.0 * f64::EPSILON * (t.isochoric_scale * t.invariant).abs().max(3.0)
    {
        return Err(Error::Numerical("hyperelastic isochoric energy"));
    }
    let energy = 0.5 * t.mu * iso.max(0.0) + t.bulk * miehe_volume_energy(volume_change);
    let stress = t.mu * t.isochoric_scale * (t.f - t.inverse_transpose * (t.invariant / 3.0))
        + t.bulk * (t.jacobian - 1.0) * t.inverse_transpose;
    if !energy.is_finite() || energy < 0.0 || !finite(&stress) {
        return Err(Error::Numerical("hyperelastic response overflow"));
    }
    Ok(MaterialResponse {
        jacobian: t.jacobian,
        energy_density_j_m3: energy,
        first_piola_pa: rows(&stress),
    })
}

fn tangent(t: &Terms, h: &Matrix3<f64>) -> Result<Matrix3<f64>> {
    if !finite(h) {
        return Err(Error::InvalidInput("hyperelastic tangent direction"));
    }
    let alpha = contraction(&t.inverse_transpose, h);
    let fdoth = contraction(&t.f, h);
    let dq = -t.inverse_transpose * h.transpose() * t.inverse_transpose;
    let iso_base = t.f - t.inverse_transpose * (t.invariant / 3.0);
    let result = t.mu
        * t.isochoric_scale
        * (h - t.inverse_transpose * (2.0 * fdoth / 3.0)
            - dq * (t.invariant / 3.0)
            - iso_base * (2.0 * alpha / 3.0))
        + t.bulk * (t.inverse_transpose * (t.jacobian * alpha) + dq * (t.jacobian - 1.0));
    if !finite(&result) {
        return Err(Error::Numerical("hyperelastic tangent overflow"));
    }
    Ok(result)
}

/// Evaluate the constitutive law at a positive-determinant deformation gradient.
pub fn material_response(
    material: Material,
    deformation_gradient: [[f64; 3]; 3],
) -> Result<MaterialResponse> {
    response(&terms(material, matrix(deformation_gradient), 0.0)?)
}

/// Directional derivative of first Piola stress with respect to `F`.
pub fn material_tangent_action(
    material: Material,
    deformation_gradient: [[f64; 3]; 3],
    direction: [[f64; 3]; 3],
) -> Result<[[f64; 3]; 3]> {
    Ok(rows(&tangent(
        &terms(material, matrix(deformation_gradient), 0.0)?,
        &matrix(direction),
    )?))
}

fn validate(
    mesh: &TetrahedralMesh,
    material: Material,
    limits: Limits,
    fields: &[&[[f64; 3]]],
) -> Result<()> {
    material.moduli()?;
    if limits.maximum_vertices == 0
        || limits.maximum_cells == 0
        || mesh.vertices_m().len() > limits.maximum_vertices
        || mesh.cells().len() > limits.maximum_cells
    {
        return Err(Error::ResourceLimit("hyperelastic mesh limit"));
    }
    if !limits.minimum_jacobian.is_finite()
        || limits.minimum_jacobian <= 0.0
        || limits.minimum_jacobian >= 1.0
    {
        return Err(Error::InvalidInput("hyperelastic Jacobian limit"));
    }
    if fields.iter().any(|field| {
        field.len() != mesh.vertices_m().len() || field.iter().flatten().any(|x| !x.is_finite())
    }) {
        return Err(Error::InvalidInput("hyperelastic field"));
    }
    Ok(())
}

fn gradient(field: &[[f64; 3]], ids: [u32; 4], gradients: &[[f64; 3]; 4]) -> Matrix3<f64> {
    let mut result = Matrix3::zeros();
    let origin = field[ids[0] as usize];
    for a in 1..4 {
        for i in 0..3 {
            for j in 0..3 {
                result[(i, j)] += (field[ids[a] as usize][i] - origin[i]) * gradients[a][j];
            }
        }
    }
    result
}

/// Evaluate energy, nodal internal forces and cell stresses for a P1 field.
pub fn evaluate(
    mesh: &TetrahedralMesh,
    material: Material,
    displacement_m: &[[f64; 3]],
    limits: Limits,
    cancelled: impl Fn() -> bool,
) -> Result<Evaluation> {
    super::check_cancel(&cancelled)?;
    validate(mesh, material, limits, &[displacement_m])?;
    let mut forces = vec![[0.0; 3]; displacement_m.len()];
    let mut states = Vec::with_capacity(mesh.cells().len());
    let mut energy = 0.0;
    let mut min_j = f64::INFINITY;
    for (index, (&ids, geom)) in mesh.cells().iter().zip(mesh.cell_geometry()).enumerate() {
        if index % 1024 == 0 {
            super::check_cancel(&cancelled)?;
        }
        let f =
            Matrix3::identity() + gradient(displacement_m, ids, geom.basis_gradients_per_meter());
        let state = response(&terms(material, f, limits.minimum_jacobian)?)?;
        min_j = min_j.min(state.jacobian);
        energy += geom.volume_m3() * state.energy_density_j_m3;
        for (a, &id) in ids.iter().enumerate() {
            for (i, force) in forces[id as usize].iter_mut().enumerate() {
                *force += geom.volume_m3()
                    * (0..3)
                        .map(|j| {
                            state.first_piola_pa[i][j] * geom.basis_gradients_per_meter()[a][j]
                        })
                        .sum::<f64>();
            }
        }
        states.push(CellState {
            deformation_gradient: rows(&f),
            response: state,
        });
    }
    if !energy.is_finite() || !min_j.is_finite() || forces.iter().flatten().any(|x| !x.is_finite())
    {
        return Err(Error::Numerical("hyperelastic assembly overflow"));
    }
    super::check_cancel(&cancelled)?;
    Ok(Evaluation {
        cells: states,
        internal_force_n: forces,
        strain_energy_j: energy,
        minimum_jacobian: min_j,
    })
}

/// Apply the exact material tangent to a nodal displacement direction.
pub fn tangent_action(
    mesh: &TetrahedralMesh,
    material: Material,
    displacement_m: &[[f64; 3]],
    direction_m: &[[f64; 3]],
    limits: Limits,
    cancelled: impl Fn() -> bool,
) -> Result<Vec<[f64; 3]>> {
    super::check_cancel(&cancelled)?;
    validate(mesh, material, limits, &[displacement_m, direction_m])?;
    let mut result = vec![[0.0; 3]; displacement_m.len()];
    for (index, (&ids, geom)) in mesh.cells().iter().zip(mesh.cell_geometry()).enumerate() {
        if index % 1024 == 0 {
            super::check_cancel(&cancelled)?;
        }
        let f =
            Matrix3::identity() + gradient(displacement_m, ids, geom.basis_gradients_per_meter());
        let direction = gradient(direction_m, ids, geom.basis_gradients_per_meter());
        let dp = tangent(&terms(material, f, limits.minimum_jacobian)?, &direction)?;
        for (a, &id) in ids.iter().enumerate() {
            for i in 0..3 {
                result[id as usize][i] += geom.volume_m3()
                    * (0..3)
                        .map(|j| dp[(i, j)] * geom.basis_gradients_per_meter()[a][j])
                        .sum::<f64>();
            }
        }
    }
    if result.iter().flatten().any(|x| !x.is_finite()) {
        return Err(Error::Numerical("hyperelastic tangent assembly overflow"));
    }
    super::check_cancel(&cancelled)?;
    Ok(result)
}
