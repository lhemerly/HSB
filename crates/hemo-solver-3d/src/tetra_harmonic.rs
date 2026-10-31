//! Bounded P1 harmonic extension of prescribed tetrahedral boundary motion.
//!
//! The extension solves a scalar Laplace problem for each displacement
//! component on the old mesh. It does not establish mesh admissibility; pass
//! its result to `tetra_ale::Kinematics` to check the entire motion interval.
use hemo_core::{Error, Result};
use hemo_geom::volume::TetrahedralMesh;

#[derive(Debug, Clone, Copy)]
pub struct Options {
    pub maximum_iterations_per_component: usize,
    pub maximum_cell_applications: usize,
    /// Tolerance for the Euclidean norm of the free-node discrete residual.
    pub relative_residual: f64,
    pub absolute_residual_m2: f64,
}
impl Default for Options {
    fn default() -> Self {
        Self {
            maximum_iterations_per_component: 1000,
            maximum_cell_applications: 10_000_000,
            relative_residual: 1e-10,
            absolute_residual_m2: 1e-15,
        }
    }
}

#[derive(Debug)]
pub struct Extension {
    pub displacement_m: Vec<[f64; 3]>,
    pub iterations: [usize; 3],
    pub residual_norm_m2: [f64; 3],
}

fn apply(
    mesh: &TetrahedralMesh,
    x: &[f64],
    work: &mut usize,
    limit: usize,
    cancelled: &impl Fn() -> bool,
) -> Result<Vec<f64>> {
    *work = work
        .checked_add(mesh.cells().len())
        .ok_or(Error::ResourceLimit("harmonic extension work"))?;
    if *work > limit {
        return Err(Error::ResourceLimit("harmonic extension work"));
    }
    let mut result = vec![0.; x.len()];
    for (i, (cell, geom)) in mesh.cells().iter().zip(mesh.cell_geometry()).enumerate() {
        if i % 1024 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let gradients = geom.basis_gradients_per_meter();
        let mut gradient = [0.; 3];
        for (vertex, grad) in cell.iter().zip(gradients) {
            for k in 0..3 {
                gradient[k] += x[*vertex as usize] * grad[k];
            }
        }
        for (vertex, grad) in cell.iter().zip(gradients) {
            result[*vertex as usize] +=
                geom.volume_m3() * (0..3).map(|k| grad[k] * gradient[k]).sum::<f64>();
        }
    }
    if result.iter().any(|v| !v.is_finite()) {
        return Err(Error::Numerical("harmonic extension overflow"));
    }
    Ok(result)
}

fn dot(a: &[f64], b: &[f64]) -> Result<f64> {
    let v: f64 = a.iter().zip(b).map(|(x, y)| x * y).sum();
    if v.is_finite() {
        Ok(v)
    } else {
        Err(Error::Numerical("harmonic extension overflow"))
    }
}

/// Boundary values are supplied in volume vertex order; entries at interior
/// vertices are ignored. Every exterior vertex is prescribed, including ports.
pub fn extend(
    mesh: &TetrahedralMesh,
    boundary_displacement_m: &[[f64; 3]],
    options: Options,
    cancelled: impl Fn() -> bool,
) -> Result<Extension> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    let n = mesh.vertices_m().len();
    if n > 40_000 || mesh.cells().len() > 100_000 {
        return Err(Error::ResourceLimit("harmonic extension mesh"));
    }
    if boundary_displacement_m.len() != n
        || boundary_displacement_m
            .iter()
            .flatten()
            .any(|x| !x.is_finite())
        || options.maximum_iterations_per_component == 0
        || options.maximum_iterations_per_component > 10_000
        || options.maximum_cell_applications == 0
        || options.maximum_cell_applications > 100_000_000
        || !options.relative_residual.is_finite()
        || !(0. ..=0.1).contains(&options.relative_residual)
        || !options.absolute_residual_m2.is_finite()
        || options.absolute_residual_m2 < 0.
    {
        return Err(Error::InvalidInput("harmonic extension inputs"));
    }
    let mut fixed = vec![false; n];
    for face in mesh.boundary_faces() {
        for v in face.vertices() {
            fixed[v as usize] = true;
        }
    }
    let mut diagonal = vec![0.; n];
    for (cell, geom) in mesh.cells().iter().zip(mesh.cell_geometry()) {
        for (&v, g) in cell.iter().zip(geom.basis_gradients_per_meter()) {
            diagonal[v as usize] += geom.volume_m3() * g.iter().map(|x| x * x).sum::<f64>();
        }
    }
    if diagonal.iter().any(|x| !x.is_finite() || *x <= 0.) {
        return Err(Error::Numerical("harmonic extension diagonal"));
    }
    let mut displacement = vec![[0.; 3]; n];
    let mut iterations = [0; 3];
    let mut residual_norm = [0.; 3];
    let mut work = 0usize;
    for axis in 0..3 {
        let mut x: Vec<f64> = (0..n)
            .map(|i| {
                if fixed[i] {
                    boundary_displacement_m[i][axis]
                } else {
                    0.
                }
            })
            .collect();
        let boundary_action = apply(
            mesh,
            &x,
            &mut work,
            options.maximum_cell_applications,
            &cancelled,
        )?;
        let mut r: Vec<f64> = (0..n)
            .map(|i| if fixed[i] { 0. } else { -boundary_action[i] })
            .collect();
        let rhs_norm = dot(&r, &r)?.sqrt();
        let tolerance = options
            .absolute_residual_m2
            .max(options.relative_residual * rhs_norm);
        if !tolerance.is_finite() {
            return Err(Error::Numerical("harmonic extension tolerance"));
        }
        let mut z: Vec<f64> = (0..n).map(|i| r[i] / diagonal[i]).collect();
        let mut p = z.clone();
        let mut rz = dot(&r, &z)?;
        while dot(&r, &r)?.sqrt() > tolerance {
            if cancelled() {
                return Err(Error::Cancelled);
            }
            if iterations[axis] >= options.maximum_iterations_per_component {
                return Err(Error::Numerical("harmonic extension did not converge"));
            }
            let ap = apply(
                mesh,
                &p,
                &mut work,
                options.maximum_cell_applications,
                &cancelled,
            )?;
            let denominator = dot(&p, &ap)?;
            if denominator <= 0. || rz <= 0. {
                return Err(Error::Numerical("harmonic extension breakdown"));
            }
            let alpha = rz / denominator;
            for i in 0..n {
                if !fixed[i] {
                    x[i] += alpha * p[i];
                    r[i] -= alpha * ap[i];
                }
            }
            z.iter_mut()
                .enumerate()
                .for_each(|(i, value)| *value = r[i] / diagonal[i]);
            let next_rz = dot(&r, &z)?;
            let beta = next_rz / rz;
            for i in 0..n {
                p[i] = z[i] + beta * p[i];
            }
            rz = next_rz;
            iterations[axis] += 1;
        }
        let actual = apply(
            mesh,
            &x,
            &mut work,
            options.maximum_cell_applications,
            &cancelled,
        )?;
        let free: Vec<f64> = (0..n)
            .map(|i| if fixed[i] { 0. } else { actual[i] })
            .collect();
        residual_norm[axis] = dot(&free, &free)?.sqrt();
        if residual_norm[axis] > tolerance {
            return Err(Error::Numerical("harmonic extension true residual"));
        }
        for i in 0..n {
            displacement[i][axis] = x[i];
        }
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(Extension {
        displacement_m: displacement,
        iterations,
        residual_norm_m2: residual_norm,
    })
}
