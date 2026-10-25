//! Cubic Bézier spline tubes with adaptive centerline chords and transported frames.
use crate::{HalfEdgeMesh, Point3, TriangleMesh, Vector3, embedding::validate_embedding};
use hemo_core::{Error, Result, error::positive};

#[derive(Debug, Clone, Copy)]
pub struct CubicBezier {
    controls: [Point3<f64>; 4],
}
impl CubicBezier {
    pub fn new(controls: [Point3<f64>; 4]) -> Result<Self> {
        if controls
            .iter()
            .flat_map(|p| p.iter())
            .any(|v| !v.is_finite() || v.abs() > 1e6)
        {
            return Err(Error::InvalidInput("spline control coordinates"));
        }
        positive((controls[1] - controls[0]).norm(), "spline start tangent")?;
        positive((controls[3] - controls[2]).norm(), "spline end tangent")?;
        Ok(Self { controls })
    }
    pub fn controls(&self) -> &[Point3<f64>; 4] {
        &self.controls
    }
    pub fn sample(&self, t: f64) -> Result<CurveSample> {
        if !t.is_finite() || !(0.0..=1.0).contains(&t) {
            return Err(Error::InvalidInput("spline parameter"));
        }
        let p = self.controls;
        let u = 1.0 - t;
        // Relative coordinates preserve translation precision.
        let position_m = p[0]
            + (p[1] - p[0]) * (3.0 * u * u * t)
            + (p[2] - p[0]) * (3.0 * u * t * t)
            + (p[3] - p[0]) * t.powi(3);
        let derivative = (p[1] - p[0]) * (3.0 * u * u)
            + (p[2] - p[1]) * (6.0 * u * t)
            + (p[3] - p[2]) * (3.0 * t * t);
        let tangent = derivative
            .try_normalize(1e-30)
            .ok_or(Error::InvalidInput("spline has a stationary tangent"))?;
        Ok(CurveSample {
            parameter: t,
            position_m,
            tangent,
        })
    }
}
#[derive(Debug, Clone, Copy)]
pub struct CurveSample {
    pub parameter: f64,
    pub position_m: Point3<f64>,
    pub tangent: Vector3<f64>,
}
#[derive(Debug, Clone, Copy)]
pub struct TubeOptions {
    pub maximum_chord_m: f64,
    pub curve_tolerance_m: f64,
    pub radial_segments: usize,
    pub maximum_rings: usize,
    pub validation_tolerance_m: f64,
    pub maximum_validation_work: usize,
}
impl Default for TubeOptions {
    fn default() -> Self {
        Self {
            maximum_chord_m: 0.001,
            curve_tolerance_m: 1e-5,
            radial_segments: 24,
            maximum_rings: 4096,
            validation_tolerance_m: 1e-9,
            maximum_validation_work: 10_000_000,
        }
    }
}
pub struct SplineTube {
    pub surface: HalfEdgeMesh,
    pub samples: Vec<CurveSample>,
    pub radius_m: f64,
    pub chord_length_m: f64,
    pub validation_work: usize,
}
/// Produce a closed polygonal lumen. The requested radius is the ring vertex
/// radius; the polygon's inradius is radius*cos(pi/radial_segments).
pub fn spline_tube(curve: CubicBezier, radius_m: f64, options: TubeOptions) -> Result<SplineTube> {
    for v in [
        radius_m,
        options.maximum_chord_m,
        options.curve_tolerance_m,
        options.validation_tolerance_m,
    ] {
        positive(v, "spline tube controls")?;
    }
    if !(8..=1024).contains(&options.radial_segments)
        || !(2..=16_384).contains(&options.maximum_rings)
        || options.maximum_validation_work == 0
        || radius_m <= 8.0 * options.validation_tolerance_m
    {
        return Err(Error::InvalidInput("spline tube resolution"));
    }
    let mut parameters = vec![0.0];
    let mut stack = vec![(curve.controls, 0.0, 1.0, 0)];
    while let Some((p, a, b, depth)) = stack.pop() {
        let chord = p[3] - p[0];
        let length = chord.norm();
        let distance = |q: Point3<f64>| {
            if length > 0.0 {
                (q - (p[0] + chord * ((q - p[0]).dot(&chord) / length.powi(2)).clamp(0.0, 1.0)))
                    .norm()
            } else {
                (q - p[0]).norm()
            }
        };
        let flatness = distance(p[1]).max(distance(p[2]));
        let directions = [
            curve.sample(a)?.tangent,
            curve.sample(0.5 * (a + b))?.tangent,
            curve.sample(b)?.tangent,
        ];
        let turn_ok =
            directions[0].dot(&directions[1]) > 0.98 && directions[1].dot(&directions[2]) > 0.98;
        // A quadratic Bezier derivative stays in its control-vector convex
        // hull. Positive projections certify a nonzero forward derivative
        // throughout the interval, including between sampled tangents.
        let regular = p
            .windows(2)
            .all(|edge| (edge[1] - edge[0]).dot(&chord) > 0.0);
        if length > 0.0
            && length <= options.maximum_chord_m
            && flatness <= options.curve_tolerance_m
            && turn_ok
            && regular
        {
            parameters.push(b);
        } else {
            if depth >= 24 {
                return Err(Error::ResourceLimit("spline subdivision depth"));
            }
            let ab = p[0] + (p[1] - p[0]) * 0.5;
            let bc = p[1] + (p[2] - p[1]) * 0.5;
            let cd = p[2] + (p[3] - p[2]) * 0.5;
            let abc = ab + (bc - ab) * 0.5;
            let bcd = bc + (cd - bc) * 0.5;
            let mid = abc + (bcd - abc) * 0.5;
            let m = 0.5 * (a + b);
            stack.push(([mid, bcd, cd, p[3]], m, b, depth + 1));
            stack.push(([p[0], ab, abc, mid], a, m, depth + 1));
        }
        if parameters.len() + stack.len() > options.maximum_rings {
            return Err(Error::ResourceLimit("spline ring count"));
        }
    }
    let samples = parameters
        .into_iter()
        .map(|t| curve.sample(t))
        .collect::<Result<Vec<_>>>()?;
    let n = options.radial_segments;
    let count = samples
        .len()
        .checked_mul(n)
        .ok_or(Error::ResourceLimit("spline mesh size"))?;
    if count + 2 > 5_000_000 || 2 * count > 10_000_000 {
        return Err(Error::ResourceLimit("spline mesh size"));
    }
    let mut vertices = Vec::with_capacity(count + 2);
    let first = samples[0].tangent;
    let axis = (0..3)
        .min_by(|&a, &b| first[a].abs().total_cmp(&first[b].abs()))
        .unwrap();
    let mut reference = Vector3::zeros();
    reference[axis] = 1.0;
    let mut normal = first.cross(&reference).normalize();
    let mut previous = first;
    for sample in &samples {
        let cross = previous.cross(&sample.tangent);
        let sin = cross.norm();
        let cos = previous.dot(&sample.tangent).clamp(-1.0, 1.0);
        if cos < 0.0 {
            return Err(Error::InvalidInput("unresolved spline turn"));
        }
        if sin > 1e-14 {
            let axis = cross / sin;
            normal =
                normal * cos + axis.cross(&normal) * sin + axis * (axis.dot(&normal) * (1.0 - cos));
        }
        normal = (normal - sample.tangent * normal.dot(&sample.tangent)).normalize();
        let binormal = sample.tangent.cross(&normal);
        for j in 0..n {
            let angle = std::f64::consts::TAU * j as f64 / n as f64;
            vertices.push(
                sample.position_m + (normal * angle.cos() + binormal * angle.sin()) * radius_m,
            );
        }
        previous = sample.tangent;
    }
    vertices.push(samples[0].position_m);
    vertices.push(samples.last().unwrap().position_m);
    let mut triangles = Vec::with_capacity(2 * count);
    for ring in 0..samples.len() - 1 {
        for j in 0..n {
            let a = (ring * n + j) as u32;
            let b = (ring * n + (j + 1) % n) as u32;
            triangles.extend([[a, b, b + n as u32], [a, b + n as u32, a + n as u32]]);
        }
    }
    for j in 0..n {
        triangles.push([count as u32, ((j + 1) % n) as u32, j as u32]);
        triangles.push([
            (count + 1) as u32,
            (count - n + j) as u32,
            (count - n + (j + 1) % n) as u32,
        ]);
    }
    let surface = HalfEdgeMesh::new(TriangleMesh::new(vertices, triangles)?)?;
    let validation_work = validate_embedding(
        &surface,
        options.validation_tolerance_m,
        options.maximum_validation_work,
    )?;
    if !surface.is_closed() || surface.signed_volume_m3()? <= 0.0 {
        return Err(Error::Numerical("invalid spline tube orientation"));
    }
    let chord_length_m = samples
        .windows(2)
        .map(|s| (s[1].position_m - s[0].position_m).norm())
        .sum();
    Ok(SplineTube {
        surface,
        samples,
        radius_m,
        chord_length_m,
        validation_work,
    })
}
