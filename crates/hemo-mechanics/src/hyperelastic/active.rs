//! Prescribed fiber-directed active stress for finite-strain P1 solids.
//!
//! Per reference cell, `P_active = T F f0 ⊗ f0`, where `f0` is a unit
//! reference fiber and `T` is a prescribed nonnegative second-Piola stress
//! coefficient. The supplied tension is held fixed during each solve. Its
//! work is active work, not stored passive strain energy; no electrophysiology
//! or constitutive law for tension is implied.
use super::{
    Evaluation, Limits, Material, evaluate as passive_evaluate, gradient,
    tangent_action as passive_tangent,
};
use hemo_core::{Error, Result};
use hemo_geom::volume::TetrahedralMesh;
use nalgebra::{Matrix3, Vector3};

/// One reference fiber and prescribed stress coefficient per tetrahedron.
#[derive(Clone, Copy, Debug)]
pub struct Field<'a> {
    pub reference_fibers: &'a [[f64; 3]],
    pub tension_pa: &'a [f64],
}

impl Field<'_> {
    fn validate(self, mesh: &TetrahedralMesh, cancelled: &impl Fn() -> bool) -> Result<()> {
        if self.reference_fibers.len() != mesh.cells().len()
            || self.tension_pa.len() != mesh.cells().len()
        {
            return Err(Error::InvalidInput("active fiber field length"));
        }
        for (index, (fiber, tension)) in self
            .reference_fibers
            .iter()
            .zip(self.tension_pa)
            .enumerate()
        {
            if index % 1024 == 0 {
                crate::check_cancel(cancelled)?;
            }
            let norm2 = fiber.iter().map(|x| x * x).sum::<f64>();
            if !norm2.is_finite()
                || (norm2 - 1.0).abs() > 1e-8
                || !tension.is_finite()
                || *tension < 0.0
            {
                return Err(Error::InvalidInput("active fiber or tension"));
            }
        }
        Ok(())
    }
}

// Reassemble the active part directly, avoiding cancellation against a much
// larger passive force. The evaluation must belong to the same mesh and field
// and must have been computed at the desired displacement by the caller.
pub(super) fn force_from_evaluation(
    mesh: &TetrahedralMesh,
    field: Field<'_>,
    evaluation: &Evaluation,
    cancelled: impl Fn() -> bool,
) -> Result<Vec<[f64; 3]>> {
    crate::check_cancel(&cancelled)?;
    field.validate(mesh, &cancelled)?;
    if evaluation.cells.len() != mesh.cells().len() {
        return Err(Error::InvalidInput("active evaluation length"));
    }
    let mut result = vec![[0.; 3]; mesh.vertices_m().len()];
    for (index, ((&ids, geom), state)) in mesh
        .cells()
        .iter()
        .zip(mesh.cell_geometry())
        .zip(&evaluation.cells)
        .enumerate()
    {
        if index % 1024 == 0 {
            crate::check_cancel(&cancelled)?;
        }
        let fiber = Vector3::from_row_slice(&field.reference_fibers[index]);
        let stress: Matrix3<f64> = field.tension_pa[index]
            * (super::matrix(state.deformation_gradient) * fiber)
            * fiber.transpose();
        if !super::finite(&stress) {
            return Err(Error::Numerical("active stress overflow"));
        }
        for (a, &id) in ids.iter().enumerate() {
            let grad = Vector3::from_row_slice(&geom.basis_gradients_per_meter()[a]);
            let force = geom.volume_m3() * stress * grad;
            for i in 0..3 {
                result[id as usize][i] += force[i];
            }
        }
    }
    if result.iter().flatten().any(|x| !x.is_finite()) {
        return Err(Error::Numerical("active force overflow"));
    }
    crate::check_cancel(&cancelled)?;
    Ok(result)
}

/// Passive energy, combined passive/active stress, and combined internal force.
/// Each cell's energy density and the total strain energy are passive only;
/// they are not the potential whose derivative is the combined stress.
pub fn evaluate(
    mesh: &TetrahedralMesh,
    material: Material,
    displacement_m: &[[f64; 3]],
    field: Field<'_>,
    limits: Limits,
    cancelled: impl Fn() -> bool,
) -> Result<Evaluation> {
    crate::check_cancel(&cancelled)?;
    field.validate(mesh, &cancelled)?;
    let mut result = passive_evaluate(mesh, material, displacement_m, limits, &cancelled)?;
    for (index, ((&ids, geom), state)) in mesh
        .cells()
        .iter()
        .zip(mesh.cell_geometry())
        .zip(&mut result.cells)
        .enumerate()
    {
        if index % 1024 == 0 {
            crate::check_cancel(&cancelled)?;
        }
        let fiber = Vector3::from_row_slice(&field.reference_fibers[index]);
        let f = super::matrix(state.deformation_gradient);
        let stress: Matrix3<f64> = field.tension_pa[index] * (f * fiber) * fiber.transpose();
        if !super::finite(&stress) {
            return Err(Error::Numerical("active stress overflow"));
        }
        for i in 0..3 {
            for j in 0..3 {
                state.response.first_piola_pa[i][j] += stress[(i, j)];
            }
        }
        for (a, &id) in ids.iter().enumerate() {
            let grad = Vector3::from_row_slice(&geom.basis_gradients_per_meter()[a]);
            let force = geom.volume_m3() * stress * grad;
            for i in 0..3 {
                result.internal_force_n[id as usize][i] += force[i];
            }
        }
    }
    if result
        .internal_force_n
        .iter()
        .flatten()
        .any(|x| !x.is_finite())
        || result
            .cells
            .iter()
            .flat_map(|c| c.response.first_piola_pa.iter().flatten())
            .any(|x| !x.is_finite())
    {
        return Err(Error::Numerical("active force overflow"));
    }
    crate::check_cancel(&cancelled)?;
    Ok(result)
}

/// Exact directional derivative of combined force at fixed prescribed tension.
pub fn tangent_action(
    mesh: &TetrahedralMesh,
    material: Material,
    displacement_m: &[[f64; 3]],
    direction_m: &[[f64; 3]],
    field: Field<'_>,
    limits: Limits,
    cancelled: impl Fn() -> bool,
) -> Result<Vec<[f64; 3]>> {
    crate::check_cancel(&cancelled)?;
    field.validate(mesh, &cancelled)?;
    let mut result = passive_tangent(
        mesh,
        material,
        displacement_m,
        direction_m,
        limits,
        &cancelled,
    )?;
    for (index, (&ids, geom)) in mesh.cells().iter().zip(mesh.cell_geometry()).enumerate() {
        if index % 1024 == 0 {
            crate::check_cancel(&cancelled)?;
        }
        let fiber = Vector3::from_row_slice(&field.reference_fibers[index]);
        let h = gradient(direction_m, ids, geom.basis_gradients_per_meter());
        let dp: Matrix3<f64> = field.tension_pa[index] * (h * fiber) * fiber.transpose();
        if !super::finite(&dp) {
            return Err(Error::Numerical("active tangent overflow"));
        }
        for (a, &id) in ids.iter().enumerate() {
            let grad = Vector3::from_row_slice(&geom.basis_gradients_per_meter()[a]);
            let force = geom.volume_m3() * dp * grad;
            for i in 0..3 {
                result[id as usize][i] += force[i];
            }
        }
    }
    if result.iter().flatten().any(|x| !x.is_finite()) {
        return Err(Error::Numerical("active tangent assembly overflow"));
    }
    crate::check_cancel(&cancelled)?;
    Ok(result)
}
