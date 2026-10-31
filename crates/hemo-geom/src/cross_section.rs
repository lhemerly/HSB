//! Explicit polygonal plane sections; no anatomical or clinical inference.
use crate::{HalfEdgeMesh, Point3, Vector3};
use hemo_core::{Error, Result};
use std::collections::{BTreeMap, BTreeSet};

type Edge = (u32, u32);
type XY = [f64; 2];

/// Explicit numerical and work bounds. Tolerance and coordinates use metres.
#[derive(Debug, Clone, Copy)]
pub struct SectionOptions {
    pub tolerance_m: f64,
    pub maximum_faces: usize,
    pub maximum_segments: usize,
    pub maximum_pair_checks: usize,
}
impl Default for SectionOptions {
    fn default() -> Self {
        Self {
            tolerance_m: 1e-10,
            maximum_faces: 2_000_000,
            maximum_segments: 2048,
            maximum_pair_checks: 2_100_000,
        }
    }
}

/// A selected simple polygon from a plane section, measured in the mesh frame.
#[derive(Debug, Clone)]
pub struct CrossSection {
    pub origin_m: Point3<f64>,
    pub unit_normal: Vector3<f64>,
    pub area_m2: f64,
    pub perimeter_m: f64,
    pub equivalent_radius_m: f64,
    pub nearest_boundary_m: f64,
    pub selected_segments: usize,
    pub contour_count: usize,
}

fn sub(a: XY, b: XY) -> XY {
    [a[0] - b[0], a[1] - b[1]]
}
fn dot(a: XY, b: XY) -> f64 {
    a[0] * b[0] + a[1] * b[1]
}
fn cross(a: XY, b: XY) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}
fn norm(a: XY) -> f64 {
    dot(a, a).sqrt()
}
fn distance_to_segment(p: XY, a: XY, b: XY) -> f64 {
    let ab = sub(b, a);
    let t = (dot(sub(p, a), ab) / dot(ab, ab)).clamp(0., 1.);
    norm(sub(p, [a[0] + t * ab[0], a[1] + t * ab[1]]))
}
fn touches(a: XY, b: XY, c: XY, d: XY, tol: f64) -> bool {
    if a[0].max(b[0]) + tol < c[0].min(d[0])
        || c[0].max(d[0]) + tol < a[0].min(b[0])
        || a[1].max(b[1]) + tol < c[1].min(d[1])
        || c[1].max(d[1]) + tol < a[1].min(b[1])
    {
        return false;
    }
    let ab = sub(b, a);
    let cd = sub(d, c);
    let threshold = tol * norm(ab).max(norm(cd));
    let (x1, x2, y1, y2) = (
        cross(ab, sub(c, a)),
        cross(ab, sub(d, a)),
        cross(cd, sub(a, c)),
        cross(cd, sub(b, c)),
    );
    if ((x1 > threshold && x2 < -threshold) || (x1 < -threshold && x2 > threshold))
        && ((y1 > threshold && y2 < -threshold) || (y1 < -threshold && y2 > threshold))
    {
        return true;
    }
    distance_to_segment(a, c, d) <= tol
        || distance_to_segment(b, c, d) <= tol
        || distance_to_segment(c, a, b) <= tol
        || distance_to_segment(d, a, b) <= tol
}

fn inside(p: XY, polygon: &[XY], tol: f64, work: &mut usize, limit: usize) -> Result<bool> {
    let mut contained = false;
    for i in 0..polygon.len() {
        *work = work
            .checked_add(1)
            .ok_or(Error::ResourceLimit("section work"))?;
        if *work > limit {
            return Err(Error::ResourceLimit("section work"));
        }
        let a = polygon[i];
        let b = polygon[(i + 1) % polygon.len()];
        if distance_to_segment(p, a, b) <= tol {
            return Err(Error::InvalidInput("section point on contour"));
        }
        if (a[1] > p[1]) != (b[1] > p[1])
            && p[0] < a[0] + (p[1] - a[1]) * (b[0] - a[0]) / (b[1] - a[1])
        {
            contained = !contained;
        }
    }
    Ok(contained)
}

/// Measure the single simple contour enclosing `origin`, rejecting ambiguous
/// and unresolved configurations. This does not check whole-mesh embedding.
pub fn measure(
    surface: &HalfEdgeMesh,
    origin: Point3<f64>,
    normal: Vector3<f64>,
    options: SectionOptions,
) -> Result<CrossSection> {
    let tol = options.tolerance_m;
    if !tol.is_finite()
        || !(1e-14..=1e-3).contains(&tol)
        || options.maximum_faces == 0
        || options.maximum_faces > 10_000_000
        || !(3..=4096).contains(&options.maximum_segments)
        || options.maximum_pair_checks == 0
        || options.maximum_pair_checks > 10_000_000
        || origin
            .coords
            .iter()
            .any(|v| !v.is_finite() || v.abs() > 1e6)
        || normal.iter().any(|v| !v.is_finite() || v.abs() > 1e6)
    {
        return Err(Error::InvalidInput("section options or plane"));
    }
    let n = normal
        .try_normalize(1e-20)
        .ok_or(Error::InvalidInput("section normal"))?;
    let mesh = surface.mesh();
    if mesh.triangles().len() > options.maximum_faces {
        return Err(Error::ResourceLimit("section faces"));
    }
    let scale = mesh
        .vertices()
        .iter()
        .flat_map(|p| p.coords.iter())
        .chain(origin.coords.iter())
        .fold(1e-6_f64, |a, x| a.max(x.abs()));
    if tol < 32. * f64::EPSILON * scale {
        return Err(Error::InvalidInput(
            "section tolerance below coordinate precision",
        ));
    }
    let axis = (0..3)
        .min_by(|&a, &b| n[a].abs().total_cmp(&n[b].abs()))
        .expect("three axes");
    let mut reference = Vector3::zeros();
    reference[axis] = 1.;
    let u = n.cross(&reference).normalize();
    let v = n.cross(&u);
    let distances = mesh
        .vertices()
        .iter()
        .map(|p| (p - origin).dot(&n))
        .collect::<Vec<_>>();
    if distances.iter().any(|d| !d.is_finite() || d.abs() <= tol) {
        return Err(Error::InvalidInput("section plane near mesh vertex"));
    }
    let mut points: BTreeMap<Edge, XY> = BTreeMap::new();
    let mut neighbors: BTreeMap<Edge, Vec<Edge>> = BTreeMap::new();
    let mut segments: BTreeSet<(Edge, Edge)> = BTreeSet::new();
    for tri in mesh.triangles() {
        let mut cuts = Vec::with_capacity(2);
        for i in 0..3 {
            let a = tri[i];
            let b = tri[(i + 1) % 3];
            let da = distances[a as usize];
            let db = distances[b as usize];
            if (da > 0.) == (db > 0.) {
                continue;
            }
            let key = if a < b { (a, b) } else { (b, a) };
            points.entry(key).or_insert_with(|| {
                let p = mesh.vertices()[key.0 as usize];
                let q = mesh.vertices()[key.1 as usize];
                let t = distances[key.0 as usize]
                    / (distances[key.0 as usize] - distances[key.1 as usize]);
                let d = p + (q - p) * t - origin;
                [d.dot(&u), d.dot(&v)]
            });
            cuts.push(key);
        }
        if cuts.is_empty() {
            continue;
        }
        if cuts.len() != 2 || cuts[0] == cuts[1] {
            return Err(Error::Numerical("section triangle intersection"));
        }
        let key = if cuts[0] < cuts[1] {
            (cuts[0], cuts[1])
        } else {
            (cuts[1], cuts[0])
        };
        if !segments.insert(key) {
            return Err(Error::InvalidInput("duplicate section segment"));
        }
        if segments.len() > options.maximum_segments {
            return Err(Error::ResourceLimit("section segments"));
        }
        neighbors.entry(cuts[0]).or_default().push(cuts[1]);
        neighbors.entry(cuts[1]).or_default().push(cuts[0]);
    }
    if segments.is_empty() || neighbors.values().any(|x| x.len() != 2) {
        return Err(Error::InvalidInput("section contours are not closed"));
    }
    if points.values().flatten().any(|x| !x.is_finite())
        || segments
            .iter()
            .any(|&(a, b)| norm(sub(points[&a], points[&b])) <= tol)
    {
        return Err(Error::InvalidInput("section segment too short"));
    }
    let all = segments.iter().copied().collect::<Vec<_>>();
    let mut work = 0usize;
    for i in 0..all.len() {
        for j in i + 1..all.len() {
            work = work
                .checked_add(1)
                .ok_or(Error::ResourceLimit("section work"))?;
            if work > options.maximum_pair_checks {
                return Err(Error::ResourceLimit("section work"));
            }
            let (a, b) = all[i];
            let (c, d) = all[j];
            let shared = if a == c || a == d {
                Some(a)
            } else if b == c || b == d {
                Some(b)
            } else {
                None
            };
            if let Some(k) = shared {
                let other1 = if a == k { b } else { a };
                let other2 = if c == k { d } else { c };
                let x = sub(points[&other1], points[&k]);
                let y = sub(points[&other2], points[&k]);
                if cross(x, y).abs() <= tol * norm(x).max(norm(y)) && dot(x, y) > 0. {
                    return Err(Error::InvalidInput("overlapping adjacent section edges"));
                }
            } else if touches(points[&a], points[&b], points[&c], points[&d], tol) {
                return Err(Error::InvalidInput("intersecting section contours"));
            }
        }
    }
    let mut seen = BTreeSet::new();
    let mut polygons: Vec<Vec<XY>> = Vec::new();
    for &start in neighbors.keys() {
        if seen.contains(&start) {
            continue;
        }
        let mut polygon = Vec::new();
        let mut current = start;
        let mut previous = None;
        loop {
            if !seen.insert(current) {
                return Err(Error::InvalidInput("repeated contour node"));
            }
            polygon.push(points[&current]);
            let links = &neighbors[&current];
            let next = if Some(links[0]) == previous {
                links[1]
            } else {
                links[0]
            };
            previous = Some(current);
            current = next;
            if current == start {
                break;
            }
        }
        if polygon.len() < 3 {
            return Err(Error::InvalidInput("section contour too small"));
        }
        polygons.push(polygon);
    }
    for i in 0..polygons.len() {
        for j in 0..polygons.len() {
            if i != j
                && inside(
                    polygons[i][0],
                    &polygons[j],
                    tol,
                    &mut work,
                    options.maximum_pair_checks,
                )?
            {
                return Err(Error::Unsupported("nested section contours"));
            }
        }
    }
    let mut selected = None;
    for (i, p) in polygons.iter().enumerate() {
        if inside([0., 0.], p, tol, &mut work, options.maximum_pair_checks)? {
            if selected.replace(i).is_some() {
                return Err(Error::InvalidInput("ambiguous section seed"));
            }
        }
    }
    let polygon =
        &polygons[selected.ok_or(Error::InvalidInput("section seed outside contours"))?];
    let mut twice_area = 0.;
    let mut perimeter = 0.;
    let mut clearance = f64::INFINITY;
    for i in 0..polygon.len() {
        let a = polygon[i];
        let b = polygon[(i + 1) % polygon.len()];
        twice_area += cross(a, b);
        perimeter += norm(sub(b, a));
        clearance = clearance.min(distance_to_segment([0., 0.], a, b));
    }
    let area = twice_area.abs() / 2.;
    if !area.is_finite() || area <= tol * tol || !perimeter.is_finite() || !clearance.is_finite() {
        return Err(Error::Numerical("section area"));
    }
    Ok(CrossSection {
        origin_m: origin,
        unit_normal: n,
        area_m2: area,
        perimeter_m: perimeter,
        equivalent_radius_m: (area / std::f64::consts::PI).sqrt(),
        nearest_boundary_m: clearance,
        selected_segments: polygon.len(),
        contour_count: polygons.len(),
    })
}
