//! Bounded linear or quadratic tetrahedral mesh motion and volume checks.
use crate::tetra_p2;
use hemo_core::{Error, Result};
use hemo_geom::{
    Point3,
    volume::{TetrahedralMesh, VolumeLimits},
};
use nalgebra::Vector3;
use std::ptr;

#[derive(Debug, Clone, Copy)]
pub struct Limits {
    pub minimum_jacobian_ratio: f64,
    pub absolute_volume_tolerance_m3: f64,
    pub relative_volume_tolerance: f64,
    pub endpoint_mesh: VolumeLimits,
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            minimum_jacobian_ratio: 0.05,
            absolute_volume_tolerance_m3: 1e-15,
            relative_volume_tolerance: 1e-11,
            endpoint_mesh: VolumeLimits::default(),
        }
    }
}
#[derive(Debug)]
pub struct Kinematics<'m> {
    old: &'m TetrahedralMesh,
    endpoint: TetrahedralMesh,
    initial_vertex_velocity: Vec<[f64; 3]>,
    vertex_velocity: Vec<[f64; 3]>,
    dt: f64,
    minimum_jacobian_ratio: f64,
    initial_volume_m3: f64,
    final_volume_m3: f64,
    swept_volume_m3: f64,
    face_swept_volume_m3: Vec<f64>,
}
fn det(a: Vector3<f64>, b: Vector3<f64>, c: Vector3<f64>) -> f64 {
    a.dot(&b.cross(&c))
}
fn critical_points(c: [f64; 4]) -> Vec<f64> {
    let scale = c.iter().fold(0f64, |m, x| m.max(x.abs()));
    if scale == 0. || !scale.is_finite() {
        return Vec::new();
    }
    let c = c.map(|x| x / scale);
    let a = 3. * c[3];
    let b = 2. * c[2];
    let d = c[1];
    let mut roots = Vec::with_capacity(2);
    if a == 0. {
        if b != 0. {
            roots.push(-d / b);
        }
        return roots;
    }
    let scale = a.abs().max(b.abs()).max(d.abs());
    if scale == 0. || !scale.is_finite() {
        return roots;
    }
    let (a, b, d) = (a / scale, b / scale, d / scale);
    let discriminant = b * b - 4. * a * d;
    if discriminant < 0. || !discriminant.is_finite() {
        return roots;
    }
    let sqrt = discriminant.sqrt();
    let q = -0.5 * (b + sqrt.copysign(b));
    if q == 0. {
        roots.push(-b / (2. * a));
    } else {
        roots.push(q / a);
        roots.push(d / q);
    }
    roots
}

// Convert power coefficients of a degree-six polynomial to Bernstein form.
// The convex hull of its Bernstein coefficients bounds it on the interval.
fn bernstein6(power: [f64; 7]) -> [f64; 7] {
    const BINOMIAL: [[f64; 7]; 7] = [
        [1., 0., 0., 0., 0., 0., 0.],
        [1., 1., 0., 0., 0., 0., 0.],
        [1., 2., 1., 0., 0., 0., 0.],
        [1., 3., 3., 1., 0., 0., 0.],
        [1., 4., 6., 4., 1., 0., 0.],
        [1., 5., 10., 10., 5., 1., 0.],
        [1., 6., 15., 20., 15., 6., 1.],
    ];
    std::array::from_fn(|k| {
        (0..=k)
            .map(|i| power[i] * BINOMIAL[k][i] / BINOMIAL[6][i])
            .sum()
    })
}

fn bound_jacobian(
    power: [f64; 7],
    determinant_condition: f64,
    minimum: f64,
    budget: &mut usize,
    cancelled: &impl Fn() -> bool,
) -> Result<f64> {
    let coeff = bernstein6(power);
    if coeff.iter().any(|v| !v.is_finite()) {
        return Err(Error::Numerical("ALE quadratic Jacobian coefficients"));
    }
    let magnitude = power
        .iter()
        .map(|v| v.abs())
        .sum::<f64>()
        .max(1.)
        .max(determinant_condition);
    if !magnitude.is_finite() {
        return Err(Error::Numerical("ALE quadratic Jacobian scale"));
    }
    let mut stack = vec![(coeff, 0usize)];
    let mut lower = f64::INFINITY;
    while let Some((b, depth)) = stack.pop() {
        if *budget == 0 {
            return Err(Error::ResourceLimit("ALE quadratic Jacobian subdivisions"));
        }
        *budget -= 1;
        if *budget & 1023 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let margin = 512. * f64::EPSILON * magnitude * (depth + 1) as f64;
        let lo = b.iter().fold(f64::INFINITY, |a, v| a.min(*v));
        if !margin.is_finite() || b[0] <= minimum + margin || b[6] <= minimum + margin {
            return Err(Error::InvalidInput(
                "ALE quadratic collapsed or uncertifiable cell",
            ));
        }
        if lo > minimum + margin {
            lower = lower.min(lo - margin);
            continue;
        }
        if depth >= 32 {
            return Err(Error::Numerical("ALE quadratic Jacobian bound unresolved"));
        }
        let mut work = b;
        let mut left = [0.; 7];
        let mut right = [0.; 7];
        left[0] = work[0];
        right[6] = work[6];
        for level in 1..=6 {
            for i in 0..=(6 - level) {
                work[i] = 0.5 * work[i] + 0.5 * work[i + 1];
            }
            left[level] = work[0];
            right[6 - level] = work[6 - level];
        }
        stack.push((right, depth + 1));
        stack.push((left, depth + 1));
    }
    if !lower.is_finite() {
        return Err(Error::Numerical("ALE quadratic Jacobian bound"));
    }
    Ok(lower)
}
impl<'m> Kinematics<'m> {
    /// Quadratic trajectory with prescribed initial vertex velocity and
    /// endpoint displacement. The endpoint velocity is `2*d/dt - v0`.
    /// A bounded Bernstein subdivision checks the degree-six determinant on
    /// the whole interval; unresolved or numerically ambiguous paths fail.
    /// The reported bound includes a floating-point safety margin, but is not
    /// a formal interval-arithmetic proof.
    pub fn new_quadratic(
        old: &'m TetrahedralMesh,
        displacement: &[[f64; 3]],
        initial_velocity_m_s: &[[f64; 3]],
        dt: f64,
        limits: Limits,
        maximum_subintervals: usize,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let n = old.vertices_m().len();
        if displacement.len() != n
            || initial_velocity_m_s.len() != n
            || displacement
                .iter()
                .chain(initial_velocity_m_s)
                .flatten()
                .any(|v| !v.is_finite())
            || !dt.is_finite()
            || dt <= 0.
            || !limits.minimum_jacobian_ratio.is_finite()
            || !(0. ..1.).contains(&limits.minimum_jacobian_ratio)
            || limits.minimum_jacobian_ratio == 0.
            || [
                limits.absolute_volume_tolerance_m3,
                limits.relative_volume_tolerance,
            ]
            .iter()
            .any(|v| !v.is_finite() || *v < 0.)
            || maximum_subintervals == 0
            || maximum_subintervals > 10_000_000
        {
            return Err(Error::InvalidInput("ALE quadratic mesh motion inputs"));
        }
        let mut endpoint_vertices = Vec::with_capacity(n);
        let mut initial_delta = Vec::with_capacity(n);
        let mut quadratic_delta = Vec::with_capacity(n);
        let mut endpoint_velocity = Vec::with_capacity(n);
        for i in 0..n {
            if i % 4096 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            let p = old.vertices_m()[i];
            let first = Vector3::from_row_slice(&initial_velocity_m_s[i]) * dt;
            let total = Vector3::from_row_slice(&displacement[i]);
            let second = total - first;
            let next = Point3::new(p.x + total.x, p.y + total.y, p.z + total.z);
            let v = (total + second) / dt;
            if next
                .coords
                .iter()
                .chain(first.iter())
                .chain(second.iter())
                .chain(v.iter())
                .any(|x| !x.is_finite())
            {
                return Err(Error::Numerical("ALE quadratic vertex motion overflow"));
            }
            endpoint_vertices.push(next);
            initial_delta.push(first);
            quadratic_delta.push(second);
            endpoint_velocity.push([v.x, v.y, v.z]);
        }
        let mut minimum = 1f64;
        let mut budget = maximum_subintervals;
        for (i, ids) in old.cells().iter().enumerate() {
            if i % 1024 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            let x = ids.map(|v| old.vertices_m()[v as usize]);
            let first = ids.map(|v| initial_delta[v as usize]);
            let second = ids.map(|v| quadratic_delta[v as usize]);
            let e: [[Vector3<f64>; 3]; 3] = std::array::from_fn(|axis| {
                [
                    x[axis + 1] - x[0],
                    first[axis + 1] - first[0],
                    second[axis + 1] - second[0],
                ]
            });
            let scale = e
                .iter()
                .flatten()
                .flat_map(|v| v.iter())
                .fold(0f64, |a, b| a.max(b.abs()));
            if !scale.is_finite() || scale <= 0. {
                return Err(Error::Numerical("ALE quadratic cell scale"));
            }
            let e = e.map(|row| row.map(|v| v / scale));
            let mut c = [0.; 7];
            for a in 0..3 {
                for b in 0..3 {
                    for cidx in 0..3 {
                        c[a + b + cidx] += det(e[0][a], e[1][b], e[2][cidx]);
                    }
                }
            }
            if c[0] == 0. || c.iter().any(|v| !v.is_finite()) {
                return Err(Error::Numerical("ALE quadratic Jacobian coefficients"));
            }
            let initial = c[0];
            for value in &mut c {
                *value /= initial;
            }
            minimum = minimum.min(bound_jacobian(
                c,
                1. / initial.abs(),
                limits.minimum_jacobian_ratio,
                &mut budget,
                &cancelled,
            )?);
        }
        let endpoint = TetrahedralMesh::new(
            endpoint_vertices,
            old.cells().to_vec(),
            limits.endpoint_mesh,
            &cancelled,
        )?;
        let initial_volume: f64 = old.cell_geometry().iter().map(|g| g.volume_m3()).sum();
        let final_volume: f64 = endpoint.cell_geometry().iter().map(|g| g.volume_m3()).sum();
        let mut swept = 0.;
        let mut face_swept = Vec::with_capacity(old.boundary_faces().len());
        let offset = 0.5 * (3f64 / 5.).sqrt();
        for (i, face) in old.boundary_faces().iter().enumerate() {
            if i % 4096 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            let ids = face.vertices();
            let x = ids.map(|v| old.vertices_m()[v as usize]);
            let first = ids.map(|v| initial_delta[v as usize]);
            let second = ids.map(|v| quadratic_delta[v as usize]);
            let old_area = (x[1] - x[0]).cross(&(x[2] - x[0])) * 0.5;
            if old_area.dot(&Vector3::from_row_slice(&face.outward_normal())) <= 0. {
                return Err(Error::Numerical("ALE quadratic boundary orientation"));
            }
            let mut face_volume = 0.;
            for (t, weight) in [
                (0.5 - offset, 5. / 18.),
                (0.5, 4. / 9.),
                (0.5 + offset, 5. / 18.),
            ] {
                let e1 =
                    (x[1] - x[0]) + (first[1] - first[0]) * t + (second[1] - second[0]) * t * t;
                let e2 =
                    (x[2] - x[0]) + (first[2] - first[0]) * t + (second[2] - second[0]) * t * t;
                let average_velocity = (first.iter().copied().sum::<Vector3<f64>>()
                    + second.iter().copied().sum::<Vector3<f64>>() * (2. * t))
                    / (3. * dt);
                face_volume += dt * weight * average_velocity.dot(&e1.cross(&e2)) * 0.5;
            }
            swept += face_volume;
            face_swept.push(face_volume);
        }
        let tolerance = limits.absolute_volume_tolerance_m3
            + limits.relative_volume_tolerance
                * initial_volume
                    .abs()
                    .max(final_volume.abs())
                    .max(swept.abs());
        if [initial_volume, final_volume, swept, tolerance]
            .iter()
            .any(|v| !v.is_finite())
            || initial_volume <= 0.
            || final_volume <= 0.
            || (final_volume - initial_volume - swept).abs() > tolerance
        {
            return Err(Error::Numerical("ALE quadratic swept volume mismatch"));
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(Self {
            old,
            endpoint,
            initial_vertex_velocity: initial_velocity_m_s.to_vec(),
            vertex_velocity: endpoint_velocity,
            dt,
            minimum_jacobian_ratio: minimum,
            initial_volume_m3: initial_volume,
            final_volume_m3: final_volume,
            swept_volume_m3: swept,
            face_swept_volume_m3: face_swept,
        })
    }
    /// `displacement` is endpoint minus old vertex position. Motion is linear
    /// in time, and cells retain their vertex order and identity.
    pub fn new(
        old: &'m TetrahedralMesh,
        displacement: &[[f64; 3]],
        dt: f64,
        limits: Limits,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        if displacement.len() != old.vertices_m().len()
            || displacement.iter().flatten().any(|v| !v.is_finite())
            || !dt.is_finite()
            || dt <= 0.
            || !limits.minimum_jacobian_ratio.is_finite()
            || !(0. ..1.).contains(&limits.minimum_jacobian_ratio)
            || limits.minimum_jacobian_ratio == 0.
            || [
                limits.absolute_volume_tolerance_m3,
                limits.relative_volume_tolerance,
            ]
            .iter()
            .any(|v| !v.is_finite() || *v < 0.)
        {
            return Err(Error::InvalidInput("ALE mesh motion inputs"));
        }
        let mut endpoint_vertices = Vec::with_capacity(displacement.len());
        let mut velocity = Vec::with_capacity(displacement.len());
        for (i, (p, d)) in old.vertices_m().iter().zip(displacement).enumerate() {
            if i % 4096 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            let next = Point3::new(p.x + d[0], p.y + d[1], p.z + d[2]);
            let v = d.map(|x| x / dt);
            if next.coords.iter().chain(&v).any(|x| !x.is_finite()) {
                return Err(Error::Numerical("ALE vertex motion overflow"));
            }
            endpoint_vertices.push(next);
            velocity.push(v);
        }
        let mut minimum = 1f64;
        for (i, ids) in old.cells().iter().enumerate() {
            if i % 1024 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            let x = ids.map(|id| old.vertices_m()[id as usize]);
            let d = ids.map(|id| Vector3::from_row_slice(&displacement[id as usize]));
            let e = [x[1] - x[0], x[2] - x[0], x[3] - x[0]];
            let v = [d[1] - d[0], d[2] - d[0], d[3] - d[0]];
            let c = [
                det(e[0], e[1], e[2]),
                det(v[0], e[1], e[2]) + det(e[0], v[1], e[2]) + det(e[0], e[1], v[2]),
                det(v[0], v[1], e[2]) + det(v[0], e[1], v[2]) + det(e[0], v[1], v[2]),
                det(v[0], v[1], v[2]),
            ];
            if c.iter().any(|v| !v.is_finite()) || c[0] == 0. {
                return Err(Error::Numerical("ALE Jacobian coefficients"));
            }
            let mut points = vec![0., 1.];
            points.extend(
                critical_points(c)
                    .into_iter()
                    .filter(|t| t.is_finite() && *t > 0. && *t < 1.),
            );
            for t in points {
                let ratio = (((c[3] * t + c[2]) * t + c[1]) * t + c[0]) / c[0];
                if !ratio.is_finite() || ratio <= limits.minimum_jacobian_ratio {
                    return Err(Error::InvalidInput(
                        "ALE inverted or collapsed cell during motion",
                    ));
                }
                minimum = minimum.min(ratio);
            }
        }
        let endpoint = TetrahedralMesh::new(
            endpoint_vertices,
            old.cells().to_vec(),
            limits.endpoint_mesh,
            &cancelled,
        )?;
        let initial_volume = old
            .cell_geometry()
            .iter()
            .map(|g| g.volume_m3())
            .sum::<f64>();
        let final_volume = endpoint
            .cell_geometry()
            .iter()
            .map(|g| g.volume_m3())
            .sum::<f64>();
        let mut swept = 0.;
        let mut face_swept = Vec::with_capacity(old.boundary_faces().len());
        let half = 0.5 / 3f64.sqrt();
        for (i, face) in old.boundary_faces().iter().enumerate() {
            if i % 4096 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            let ids = face.vertices();
            let original = ids.map(|v| old.vertices_m()[v as usize]);
            let delta = ids.map(|v| Vector3::from_row_slice(&displacement[v as usize]));
            let avg = (delta[0] + delta[1] + delta[2]) / (3. * dt);
            let old_area = (original[1] - original[0]).cross(&(original[2] - original[0])) * 0.5;
            if old_area.dot(&Vector3::from_row_slice(&face.outward_normal())) <= 0. {
                return Err(Error::Numerical("ALE boundary orientation"));
            }
            let mut face_volume = 0.;
            for t in [0.5 - half, 0.5 + half] {
                let e1 = (original[1] - original[0]) + (delta[1] - delta[0]) * t;
                let e2 = (original[2] - original[0]) + (delta[2] - delta[0]) * t;
                face_volume += 0.25 * dt * avg.dot(&e1.cross(&e2));
            }
            swept += face_volume;
            face_swept.push(face_volume);
        }
        let tolerance = limits.absolute_volume_tolerance_m3
            + limits.relative_volume_tolerance
                * initial_volume
                    .abs()
                    .max(final_volume.abs())
                    .max(swept.abs());
        if [initial_volume, final_volume, swept, tolerance]
            .iter()
            .any(|v| !v.is_finite())
            || initial_volume <= 0.
            || final_volume <= 0.
            || (final_volume - initial_volume - swept).abs() > tolerance
        {
            return Err(Error::Numerical("ALE swept volume mismatch"));
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(Self {
            old,
            endpoint,
            initial_vertex_velocity: velocity.clone(),
            vertex_velocity: velocity,
            dt,
            minimum_jacobian_ratio: minimum,
            initial_volume_m3: initial_volume,
            final_volume_m3: final_volume,
            swept_volume_m3: swept,
            face_swept_volume_m3: face_swept,
        })
    }
    pub fn old_mesh(&self) -> &'m TetrahedralMesh {
        self.old
    }
    pub fn endpoint_mesh(&self) -> &TetrahedralMesh {
        &self.endpoint
    }
    pub fn into_endpoint_mesh(self) -> TetrahedralMesh {
        self.endpoint
    }
    pub fn vertex_velocity_m_s(&self) -> &[[f64; 3]] {
        &self.vertex_velocity
    }
    pub fn timestep_s(&self) -> f64 {
        self.dt
    }
    pub fn minimum_jacobian_ratio(&self) -> f64 {
        self.minimum_jacobian_ratio
    }
    pub fn initial_volume_m3(&self) -> f64 {
        self.initial_volume_m3
    }
    pub fn final_volume_m3(&self) -> f64 {
        self.final_volume_m3
    }
    pub fn swept_volume_m3(&self) -> f64 {
        self.swept_volume_m3
    }
    /// Time-integrated mesh flux on each boundary face, in boundary-face order.
    pub fn boundary_face_swept_volume_m3(&self) -> &[f64] {
        &self.face_swept_volume_m3
    }
    /// Interpolate P1 vertex motion to the endpoint model's shared P2 edges.
    pub fn p2_mesh_velocity(
        &self,
        model: &tetra_p2::Model<'_>,
        cancelled: impl Fn() -> bool,
    ) -> Result<Vec<[f64; 3]>> {
        self.interpolate_mesh_velocity(model, &self.vertex_velocity, cancelled)
    }
    /// Midpoint velocity of the quadratic trajectory, on endpoint P2 nodes.
    pub fn p2_midpoint_mesh_velocity(
        &self,
        model: &tetra_p2::Model<'_>,
        cancelled: impl Fn() -> bool,
    ) -> Result<Vec<[f64; 3]>> {
        let middle: Vec<[f64; 3]> = self
            .initial_vertex_velocity
            .iter()
            .zip(&self.vertex_velocity)
            .map(|(a, b)| std::array::from_fn(|k| 0.5 * a[k] + 0.5 * b[k]))
            .collect();
        self.interpolate_mesh_velocity(model, &middle, cancelled)
    }
    fn interpolate_mesh_velocity(
        &self,
        model: &tetra_p2::Model<'_>,
        vertex_velocity: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<Vec<[f64; 3]>> {
        if !ptr::eq(model.mesh(), &self.endpoint) {
            return Err(Error::InvalidInput("ALE endpoint model identity"));
        }
        let mut out = vec![[f64::NAN; 3]; model.nodes_m().len()];
        out[..vertex_velocity.len()].copy_from_slice(vertex_velocity);
        let edges = [(0, 1), (0, 2), (0, 3), (1, 2), (1, 3), (2, 3)];
        for (i, cell) in self.endpoint.cells().iter().enumerate() {
            if i % 1024 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            let local = model
                .cell_velocity_nodes(i)
                .ok_or(Error::InvalidInput("ALE P2 cell"))?;
            for (j, (a, b)) in edges.iter().enumerate() {
                let va = vertex_velocity[cell[*a] as usize];
                let vb = vertex_velocity[cell[*b] as usize];
                let w = std::array::from_fn(|k| va[k] / 2. + vb[k] / 2.);
                let index = local[4 + j];
                if out[index][0].is_finite() && out[index] != w {
                    return Err(Error::Numerical("ALE shared edge velocity"));
                }
                out[index] = w;
            }
        }
        if out.iter().flatten().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("ALE P2 mesh velocity"));
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(out)
    }
    /// Map an old P2 field by persistent vertex and edge identity, not by
    /// assuming that the endpoint model assigned identical node indices.
    pub fn map_old_p2_velocity(
        &self,
        old_state: &tetra_p2::State<'_, '_>,
        endpoint_model: &tetra_p2::Model<'_>,
        cancelled: impl Fn() -> bool,
    ) -> Result<Vec<[f64; 3]>> {
        self.map_old_p2_field(
            old_state,
            old_state.velocity_m_s(),
            endpoint_model,
            cancelled,
        )
    }
    fn map_old_p2_field(
        &self,
        old_state: &tetra_p2::State<'_, '_>,
        values: &[[f64; 3]],
        endpoint_model: &tetra_p2::Model<'_>,
        cancelled: impl Fn() -> bool,
    ) -> Result<Vec<[f64; 3]>> {
        let old_model = old_state.model();
        if !ptr::eq(old_model.mesh(), self.old) || !ptr::eq(endpoint_model.mesh(), &self.endpoint) {
            return Err(Error::InvalidInput("ALE P2 state or endpoint identity"));
        }
        if old_model.nodes_m().len() != endpoint_model.nodes_m().len()
            || values.len() != old_model.nodes_m().len()
        {
            return Err(Error::InvalidInput("ALE P2 topology"));
        }
        let mut mapped = vec![[f64::NAN; 3]; endpoint_model.nodes_m().len()];
        for (i, _) in self.old.cells().iter().enumerate() {
            if i % 1024 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            let old_nodes = old_model
                .cell_velocity_nodes(i)
                .ok_or(Error::InvalidInput("ALE old P2 cell"))?;
            let new_nodes = endpoint_model
                .cell_velocity_nodes(i)
                .ok_or(Error::InvalidInput("ALE new P2 cell"))?;
            for (&a, &b) in old_nodes.iter().zip(&new_nodes) {
                let value = values[a];
                if mapped[b][0].is_finite() && mapped[b] != value {
                    return Err(Error::Numerical("ALE inconsistent P2 mapping"));
                }
                mapped[b] = value;
            }
        }
        if mapped.iter().flatten().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("ALE incomplete P2 mapping"));
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(mapped)
    }
    /// Apply the certified motion to an old model-bound P2 state and run a
    /// trial on the endpoint model using the corresponding mesh velocity.
    pub fn trial_p2<'a, 'e>(
        &'a self,
        endpoint_model: &'a tetra_p2::Model<'e>,
        old_state: &tetra_p2::State<'_, '_>,
        inputs: tetra_p2::Inputs<'_>,
        traction: &[[f64; 3]],
        mode: tetra_p2::Mode,
        cancelled: impl Fn() -> bool,
    ) -> Result<tetra_p2::Trial<'a, 'e>> {
        self.trial_p2_with_boundary_traction(
            endpoint_model,
            old_state,
            inputs,
            tetra_p2::BoundaryTraction::Constant(traction),
            mode,
            cancelled,
        )
    }
    /// Apply the certified motion with constant or quadratic face traction.
    pub fn trial_p2_with_boundary_traction<'a, 'e>(
        &'a self,
        endpoint_model: &'a tetra_p2::Model<'e>,
        old_state: &tetra_p2::State<'_, '_>,
        inputs: tetra_p2::Inputs<'_>,
        traction: tetra_p2::BoundaryTraction<'_>,
        mode: tetra_p2::Mode,
        cancelled: impl Fn() -> bool,
    ) -> Result<tetra_p2::Trial<'a, 'e>> {
        let mapped = self.map_old_p2_velocity(old_state, endpoint_model, &cancelled)?;
        let mesh_velocity = self.p2_mesh_velocity(endpoint_model, &cancelled)?;
        let rebound = endpoint_model.initialize(&mapped, old_state.time_s())?;
        endpoint_model.trial_ale_with_boundary_traction(
            &rebound,
            self.dt,
            inputs,
            tetra_p2::AleBoundaryInputs {
                traction,
                mesh_velocity: &mesh_velocity,
            },
            mode,
            cancelled,
        )
    }
    /// Apply a certified backward-Euler ALE Stokes trial with a linear-solver
    /// hint in the endpoint model's P2/P1 ordering. The hint does not replace
    /// the old state or any acceptance checks.
    #[allow(clippy::too_many_arguments)]
    pub fn trial_p2_stokes_with_initial_guess<'a, 'e>(
        &'a self,
        endpoint_model: &'a tetra_p2::Model<'e>,
        old_state: &tetra_p2::State<'_, '_>,
        inputs: tetra_p2::Inputs<'_>,
        traction: tetra_p2::BoundaryTraction<'_>,
        guess: tetra_p2::LinearGuess<'_>,
        cancelled: impl Fn() -> bool,
    ) -> Result<tetra_p2::Trial<'a, 'e>> {
        let mapped = self.map_old_p2_velocity(old_state, endpoint_model, &cancelled)?;
        let mesh_velocity = self.p2_mesh_velocity(endpoint_model, &cancelled)?;
        let rebound = endpoint_model.initialize(&mapped, old_state.time_s())?;
        endpoint_model.trial_ale_stokes_with_initial_guess(
            &rebound,
            self.dt,
            inputs,
            tetra_p2::AleBoundaryInputs {
                traction,
                mesh_velocity: &mesh_velocity,
            },
            guess,
            cancelled,
        )
    }
    /// Midpoint momentum, using trajectory midpoint mesh velocity and
    /// mapped endpoint pressure and momentum-reaction history.
    pub fn trial_p2_midpoint<'a, 'e>(
        &'a self,
        endpoint_model: &'a tetra_p2::Model<'e>,
        old_state: &tetra_p2::State<'_, '_>,
        inputs: tetra_p2::Inputs<'_>,
        traction: &[[f64; 3]],
        mode: tetra_p2::Mode,
        cancelled: impl Fn() -> bool,
    ) -> Result<tetra_p2::Trial<'a, 'e>> {
        self.trial_p2_midpoint_with_boundary_traction(
            endpoint_model,
            old_state,
            inputs,
            tetra_p2::BoundaryTraction::Constant(traction),
            mode,
            cancelled,
        )
    }
    /// Midpoint motion with constant or quadratic midpoint face traction.
    pub fn trial_p2_midpoint_with_boundary_traction<'a, 'e>(
        &'a self,
        endpoint_model: &'a tetra_p2::Model<'e>,
        old_state: &tetra_p2::State<'_, '_>,
        inputs: tetra_p2::Inputs<'_>,
        traction: tetra_p2::BoundaryTraction<'_>,
        mode: tetra_p2::Mode,
        cancelled: impl Fn() -> bool,
    ) -> Result<tetra_p2::Trial<'a, 'e>> {
        let velocity = self.map_old_p2_velocity(old_state, endpoint_model, &cancelled)?;
        let prior = old_state
            .momentum_residual_n()
            .ok_or(Error::InvalidInput("ALE midpoint prior reaction"))?;
        let residual = self.map_old_p2_field(old_state, prior, endpoint_model, &cancelled)?;
        let rebound = endpoint_model.initialize_with_momentum_residual(
            &velocity,
            old_state.pressure_pa(),
            &residual,
            old_state.time_s(),
        )?;
        let mesh_velocity = self.p2_midpoint_mesh_velocity(endpoint_model, &cancelled)?;
        endpoint_model.trial_ale_midpoint_with_boundary_traction(
            &rebound,
            self.dt,
            inputs,
            tetra_p2::AleBoundaryInputs {
                traction,
                mesh_velocity: &mesh_velocity,
            },
            mode,
            cancelled,
        )
    }
}

#[cfg(test)]
mod tests {
    use super::critical_points;
    #[test]
    fn jacobian_extrema_do_not_overflow_derivative_coefficients() {
        let c = [1e307, -5e307, 2e307, 8e307];
        let roots = critical_points(c);
        assert!(
            roots
                .iter()
                .any(|&t| t > 0. && t < 1. && ((8. * t + 2.) * t - 5.) * t + 1. < 0.)
        );
    }
}
