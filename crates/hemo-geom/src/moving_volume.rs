//! Prescribed linear vertex motion and outward swept-volume accounting.
//!
//! This is a geometric trial, not an ALE fluid solver. Faces include all cuts
//! and ports. Local cell Jacobians are checked over the complete interval, but
//! nonadjacent cell intersections are not certified.
use crate::{
    Point3,
    volume::{TetrahedralMesh, VolumeLimits},
};
use hemo_core::{Error, Result};

#[derive(Debug, Clone, Copy)]
pub struct MotionOptions {
    pub mesh_limits: VolumeLimits,
    pub maximum_boundary_faces: usize,
    /// Minimum allowed determinant of the deformation gradient, relative to
    /// the reference cell. A small floating-point guard is added to this limit.
    pub minimum_jacobian_ratio: f64,
    /// Maximum coordinate-component discrepancy from requested displacement.
    pub maximum_displacement_rounding_m: f64,
    pub absolute_volume_tolerance_m3: f64,
    pub relative_volume_tolerance: f64,
}

impl Default for MotionOptions {
    fn default() -> Self {
        Self {
            mesh_limits: VolumeLimits::default(),
            maximum_boundary_faces: 1_000_000,
            minimum_jacobian_ratio: 1e-6,
            maximum_displacement_rounding_m: 1e-12,
            absolute_volume_tolerance_m3: 1e-15,
            relative_volume_tolerance: 1e-10,
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct FaceMotion {
    pub boundary_face: usize,
    /// Integrated mesh-volume flux, positive in the reference outward direction.
    pub swept_volume_m3: f64,
    pub average_mesh_volume_flux_m3_s: f64,
    /// Constant material velocity at this linear triangle's centroid.
    pub centroid_velocity_m_s: [f64; 3],
}

#[derive(Debug)]
pub struct MotionTrial<'a> {
    reference: &'a TetrahedralMesh,
    endpoint: TetrahedralMesh,
    pub faces: Vec<FaceMotion>,
    duration_s: f64,
    pub initial_volume_m3: f64,
    pub endpoint_volume_m3: f64,
    pub total_swept_volume_m3: f64,
    pub conservation_residual_m3: f64,
    pub minimum_jacobian_ratio: f64,
    pub maximum_displacement_rounding_m: f64,
}

impl<'a> MotionTrial<'a> {
    /// Exact immutable reference mesh used to create this trial.
    pub fn reference(&self) -> &'a TetrahedralMesh {
        self.reference
    }
    pub fn duration_s(&self) -> f64 {
        self.duration_s
    }
    pub fn endpoint(&self) -> &TetrahedralMesh {
        &self.endpoint
    }
    /// Explicitly take the re-admitted endpoint geometry.
    pub fn into_endpoint(self) -> TetrahedralMesh {
        self.endpoint
    }
}

fn cancel(f: &impl Fn() -> bool) -> Result<()> {
    if f() { Err(Error::Cancelled) } else { Ok(()) }
}

#[derive(Default)]
struct Sum {
    value: f64,
    correction: f64,
}
impl Sum {
    fn add(&mut self, x: f64) {
        let y = x - self.correction;
        let t = self.value + y;
        self.correction = (t - self.value) - y;
        self.value = t;
    }
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn difference(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| a[i] - b[i])
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}
fn determinant(g: [[f64; 3]; 3]) -> f64 {
    dot(g[0], cross(g[1], g[2]))
}

// det(I+sG) = 1 + c1 s + c2 s² + c3 s³.
fn minimum_jacobian(g: [[f64; 3]; 3], minimum: f64) -> Result<f64> {
    if g.iter().flatten().any(|x| !x.is_finite()) {
        return Err(Error::Numerical("motion gradient overflow"));
    }
    let c1 = g[0][0] + g[1][1] + g[2][2];
    let c2 = g[0][0] * g[1][1] - g[0][1] * g[1][0] + g[0][0] * g[2][2] - g[0][2] * g[2][0]
        + g[1][1] * g[2][2]
        - g[1][2] * g[2][1];
    let c3 = determinant(g);
    if [c1, c2, c3].iter().any(|x| !x.is_finite()) {
        return Err(Error::Numerical("motion Jacobian polynomial overflow"));
    }
    let evaluate = |s: f64| ((c3 * s + c2) * s + c1) * s + 1.;
    let mut result = 1f64.min(evaluate(1.));
    let (a, b, c) = (3. * c3, 2. * c2, c1);
    let scale = a.abs().max(b.abs()).max(c.abs());
    if !scale.is_finite() {
        return Err(Error::Numerical("motion Jacobian derivative overflow"));
    }
    let mut consider = |root: f64| {
        if root.is_finite() && root > 0. && root < 1. {
            result = result.min(evaluate(root));
        }
    };
    if scale > 0. {
        let (a, b, c) = (a / scale, b / scale, c / scale);
        if a == 0. {
            if b != 0. {
                consider(-c / b);
            }
        } else {
            let raw = b * b - 4. * a * c;
            let guard = 64. * f64::EPSILON * (b * b + (4. * a * c).abs() + 1.);
            if raw >= -guard {
                let square = raw.max(0.).sqrt();
                let q = -0.5 * (b + square.copysign(b));
                if q == 0. {
                    consider(-b / (2. * a));
                } else {
                    consider(q / a);
                    consider(c / q);
                }
            }
        }
    }
    let guard = 64. * f64::EPSILON * (1. + c1.abs() + c2.abs() + c3.abs());
    if !result.is_finite() || !guard.is_finite() || result <= minimum + guard {
        return Err(Error::InvalidInput("motion cell Jacobian below limit"));
    }
    Ok(result)
}

/// Create a separate endpoint and face-motion ledger for linear vertex paths.
/// `displacement_m` is per original vertex and `duration_s` is physical time.
pub fn trial<'a>(
    mesh: &'a TetrahedralMesh,
    displacement_m: &[[f64; 3]],
    duration_s: f64,
    options: MotionOptions,
    cancelled: impl Fn() -> bool,
) -> Result<MotionTrial<'a>> {
    cancel(&cancelled)?;
    if options.maximum_boundary_faces == 0
        || mesh.boundary_faces().len() > options.maximum_boundary_faces
        || mesh.vertices_m().len() > options.mesh_limits.maximum_vertices
        || mesh.cells().len() > options.mesh_limits.maximum_cells
        || mesh
            .cells()
            .len()
            .checked_mul(4)
            .is_none_or(|n| n > options.mesh_limits.maximum_face_records)
    {
        return Err(Error::ResourceLimit("motion mesh size"));
    }
    if !duration_s.is_finite()
        || duration_s <= 0.
        || displacement_m.len() != mesh.vertices_m().len()
        || displacement_m.iter().flatten().any(|x| !x.is_finite())
        || !options.minimum_jacobian_ratio.is_finite()
        || !(0. ..1.).contains(&options.minimum_jacobian_ratio)
        || !options.maximum_displacement_rounding_m.is_finite()
        || options.maximum_displacement_rounding_m < 0.
        || !options.absolute_volume_tolerance_m3.is_finite()
        || options.absolute_volume_tolerance_m3 < 0.
        || !options.relative_volume_tolerance.is_finite()
        || !(0. ..=1e-3).contains(&options.relative_volume_tolerance)
    {
        return Err(Error::InvalidInput("motion input or tolerance"));
    }
    let mut positions = Vec::with_capacity(displacement_m.len());
    let mut effective = Vec::with_capacity(displacement_m.len());
    let mut max_rounding: f64 = 0.;
    for (i, (p, d)) in mesh.vertices_m().iter().zip(displacement_m).enumerate() {
        if i % 4096 == 0 {
            cancel(&cancelled)?;
        }
        let next = [p.x + d[0], p.y + d[1], p.z + d[2]];
        let delta = difference(next, [p.x, p.y, p.z]);
        if next.iter().chain(delta.iter()).any(|x| !x.is_finite()) {
            return Err(Error::Numerical("motion coordinate overflow"));
        }
        for axis in 0..3 {
            max_rounding = max_rounding.max((delta[axis] - d[axis]).abs());
        }
        positions.push(Point3::new(next[0], next[1], next[2]));
        effective.push(delta);
    }
    if max_rounding > options.maximum_displacement_rounding_m {
        return Err(Error::InvalidInput(
            "motion endpoint rounding exceeds limit",
        ));
    }
    let mut min_jac: f64 = 1.;
    for (i, (ids, geom)) in mesh.cells().iter().zip(mesh.cell_geometry()).enumerate() {
        if i % 4096 == 0 {
            cancel(&cancelled)?;
        }
        let mut gradient = [[0.; 3]; 3];
        let origin = effective[ids[0] as usize];
        for j in 1..4 {
            let d = difference(effective[ids[j] as usize], origin);
            let basis = geom.basis_gradients_per_meter()[j];
            for (row, amount) in gradient.iter_mut().zip(d) {
                for (entry, derivative) in row.iter_mut().zip(basis) {
                    *entry += amount * derivative;
                }
            }
        }
        min_jac = min_jac.min(minimum_jacobian(gradient, options.minimum_jacobian_ratio)?);
    }
    let endpoint = TetrahedralMesh::new(
        positions,
        mesh.cells().to_vec(),
        options.mesh_limits,
        &cancelled,
    )?;
    if endpoint.boundary_faces().len() != mesh.boundary_faces().len()
        || endpoint
            .boundary_faces()
            .iter()
            .zip(mesh.boundary_faces())
            .any(|(a, b)| a.vertices() != b.vertices() || a.cell() != b.cell())
    {
        return Err(Error::Numerical("motion boundary identity changed"));
    }
    let mut initial = Sum::default();
    let mut final_volume = Sum::default();
    let mut delta = Sum::default();
    for (a, b) in mesh.cell_geometry().iter().zip(endpoint.cell_geometry()) {
        initial.add(a.volume_m3());
        final_volume.add(b.volume_m3());
        delta.add(b.volume_m3() - a.volume_m3());
    }
    let mut swept = Sum::default();
    let mut faces = Vec::with_capacity(mesh.boundary_faces().len());
    for (i, face) in mesh.boundary_faces().iter().enumerate() {
        if i % 4096 == 0 {
            cancel(&cancelled)?;
        }
        let ids = face.vertices().map(|x| x as usize);
        let p = ids.map(|x| {
            let p = mesh.vertices_m()[x];
            [p.x, p.y, p.z]
        });
        let d = ids.map(|x| effective[x]);
        let edge1 = difference(p[1], p[0]);
        let edge2 = difference(p[2], p[0]);
        let change1 = difference(d[1], d[0]);
        let change2 = difference(d[2], d[0]);
        let area = |s: f64| {
            cross(
                std::array::from_fn(|j| edge1[j] + s * change1[j]),
                std::array::from_fn(|j| edge2[j] + s * change2[j]),
            )
        };
        let (a, b, c) = (area(0.), area(0.5), area(1.));
        let mean: [f64; 3] = std::array::from_fn(|j| d[0][j] / 3. + d[1][j] / 3. + d[2][j] / 3.);
        let integrated_area: [f64; 3] = std::array::from_fn(|j| (a[j] + 4. * b[j] + c[j]) / 12.);
        let amount = dot(mean, integrated_area);
        let velocity = mean.map(|x| x / duration_s);
        let flux = amount / duration_s;
        if !amount.is_finite() || !flux.is_finite() || velocity.iter().any(|x| !x.is_finite()) {
            return Err(Error::Numerical("motion swept volume overflow"));
        }
        swept.add(amount);
        faces.push(FaceMotion {
            boundary_face: i,
            swept_volume_m3: amount,
            average_mesh_volume_flux_m3_s: flux,
            centroid_velocity_m_s: velocity,
        });
    }
    let residual = swept.value - delta.value;
    let tolerance = options.absolute_volume_tolerance_m3
        + options.relative_volume_tolerance * initial.value.max(final_volume.value);
    if [
        initial.value,
        final_volume.value,
        delta.value,
        swept.value,
        residual,
        tolerance,
    ]
    .iter()
    .any(|x| !x.is_finite())
        || residual.abs() > tolerance
    {
        return Err(Error::Numerical("motion geometric conservation"));
    }
    cancel(&cancelled)?;
    Ok(MotionTrial {
        reference: mesh,
        endpoint,
        faces,
        duration_s,
        initial_volume_m3: initial.value,
        endpoint_volume_m3: final_volume.value,
        total_swept_volume_m3: swept.value,
        conservation_residual_m3: residual,
        minimum_jacobian_ratio: min_jac,
        maximum_displacement_rounding_m: max_rounding,
    })
}
