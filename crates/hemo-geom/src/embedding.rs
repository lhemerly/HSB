//! Geometric triangle intersection checks in addition to half-edge manifoldness.
use crate::{HalfEdgeMesh, Point3, SurfaceIndex, Vector3};
use hemo_core::{Error, Result};

/// Reject intersections except along the triangles' shared indexed simplex.
/// Tolerance defines the unresolved geometric scale; this is f64, not exact arithmetic.
pub fn validate_embedding(
    surface: &HalfEdgeMesh,
    tolerance_m: f64,
    maximum_work: usize,
) -> Result<usize> {
    if !tolerance_m.is_finite() || tolerance_m <= 0.0 || maximum_work == 0 {
        return Err(Error::InvalidInput("surface intersection controls"));
    }
    let mesh = surface.mesh();
    let magnitude = mesh
        .vertices()
        .iter()
        .flat_map(|p| p.iter())
        .fold(1e-30_f64, |a, b| a.max(b.abs()));
    if tolerance_m < 32.0 * f64::EPSILON * magnitude {
        return Err(Error::InvalidInput(
            "surface tolerance below coordinate precision",
        ));
    }
    SurfaceIndex::new(mesh).overlapping_pairs(tolerance_m, maximum_work, |a, b| {
        let ia = mesh.triangles()[a];
        let ib = mesh.triangles()[b];
        let pa = ia.map(|i| mesh.vertices()[i as usize]);
        let pb = ib.map(|i| mesh.vertices()[i as usize]);
        if (0..3).any(|k| {
            let lo = |p: &[Point3<f64>; 3]| p.iter().map(|v| v[k]).fold(f64::INFINITY, f64::min);
            let hi =
                |p: &[Point3<f64>; 3]| p.iter().map(|v| v[k]).fold(f64::NEG_INFINITY, f64::max);
            lo(&pa) > hi(&pb) + tolerance_m || lo(&pb) > hi(&pa) + tolerance_m
        }) {
            return Ok(());
        }
        let shared: Vec<_> = ia
            .iter()
            .filter(|i| ib.contains(i))
            .map(|&i| mesh.vertices()[i as usize])
            .collect();
        for point in intersections(pa, pb, tolerance_m) {
            let allowed = match shared.as_slice() {
                [p] => (point - p).norm() <= 8.0 * tolerance_m,
                [a, b] => segment_distance(point, *a, *b) <= 8.0 * tolerance_m,
                _ => false,
            };
            if !allowed {
                return Err(Error::InvalidInput(
                    "self-intersecting or touching surface triangles",
                ));
            }
        }
        Ok(())
    })
}
fn segment_distance(p: Point3<f64>, a: Point3<f64>, b: Point3<f64>) -> f64 {
    let d = b - a;
    (p - (a + d * ((p - a).dot(&d) / d.norm_squared()).clamp(0.0, 1.0))).norm()
}
fn normal(t: &[Point3<f64>; 3]) -> Vector3<f64> {
    (t[1] - t[0]).cross(&(t[2] - t[0])).normalize()
}
fn inside(p: Point3<f64>, t: &[Point3<f64>; 3], n: Vector3<f64>, tol: f64) -> bool {
    (0..3).all(|i| {
        let edge = t[(i + 1) % 3] - t[i];
        edge.cross(&(p - t[i])).dot(&n) >= -tol * edge.norm()
    })
}
fn intersections(a: [Point3<f64>; 3], b: [Point3<f64>; 3], tol: f64) -> Vec<Point3<f64>> {
    let na = normal(&a);
    let nb = normal(&b);
    let da = a.map(|p| (p - b[0]).dot(&nb));
    let db = b.map(|p| (p - a[0]).dot(&na));
    if [da, db]
        .iter()
        .any(|ds| ds.iter().all(|d| *d > tol) || ds.iter().all(|d| *d < -tol))
    {
        return vec![];
    }
    let mut points = Vec::new();
    if da.iter().chain(&db).all(|d| d.abs() <= tol) {
        for p in a {
            if inside(p, &b, nb, tol) {
                points.push(p);
            }
        }
        for p in b {
            if inside(p, &a, na, tol) {
                points.push(p);
            }
        }
        let axis = (0..3)
            .max_by(|&i, &j| na[i].abs().total_cmp(&na[j].abs()))
            .unwrap();
        let u = (axis + 1) % 3;
        let v = (axis + 2) % 3;
        let cross = |x: Vector3<f64>, y: Vector3<f64>| x[u] * y[v] - x[v] * y[u];
        for i in 0..3 {
            for j in 0..3 {
                let x = a[(i + 1) % 3] - a[i];
                let y = b[(j + 1) % 3] - b[j];
                let d = b[j] - a[i];
                let det = cross(x, y);
                if det.abs() <= 1e-14 * x.norm() * y.norm() {
                    continue;
                }
                let t = cross(d, y) / det;
                let s = cross(d, x) / det;
                if t >= -tol / x.norm()
                    && t <= 1.0 + tol / x.norm()
                    && s >= -tol / y.norm()
                    && s <= 1.0 + tol / y.norm()
                {
                    points.push(a[i] + x * t.clamp(0.0, 1.0));
                }
            }
        }
    } else {
        for (t, other, n, ds) in [(a, b, nb, da), (b, a, na, db)] {
            for i in 0..3 {
                let j = (i + 1) % 3;
                if ds[i].abs() <= tol && inside(t[i], &other, n, tol) {
                    points.push(t[i]);
                }
                if ds[i] * ds[j] < 0.0 {
                    let p = t[i] + (t[j] - t[i]) * (ds[i] / (ds[i] - ds[j]));
                    if inside(p, &other, n, tol) {
                        points.push(p);
                    }
                }
            }
        }
    }
    points
}
