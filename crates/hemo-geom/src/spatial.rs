use crate::{HalfEdgeMesh, Point3, TriangleMesh, Vector3};
use hemo_core::{Error, Result};

#[derive(Debug, Clone, Copy)]
struct Bounds {
    min: Point3<f64>,
    max: Point3<f64>,
}
impl Bounds {
    fn segment_intersects(&self, start: Point3<f64>, d: Vector3<f64>, eps: f64) -> bool {
        // Barycentric tolerance permits both triangle coordinates to be
        // slightly negative, so one triangle-scale epsilon is insufficient.
        let padding = 3.0 * eps * (d.norm() + (self.max - self.min).norm());
        let mut near: f64 = 0.0;
        let mut far: f64 = 1.0;
        for i in 0..3 {
            if d[i] == 0.0 {
                if start[i] < self.min[i] - padding || start[i] > self.max[i] + padding {
                    return false;
                }
            } else {
                let a = (self.min[i] - padding - start[i]) / d[i];
                let b = (self.max[i] + padding - start[i]) / d[i];
                near = near.max(a.min(b));
                far = far.min(a.max(b));
            }
        }
        near <= far
    }
    fn distance_squared(&self, p: Point3<f64>) -> f64 {
        (0..3)
            .map(|i| {
                (self.min[i] - p[i])
                    .max(0.0)
                    .max(p[i] - self.max[i])
                    .powi(2)
            })
            .sum()
    }
    fn ray_intersects(&self, p: Point3<f64>, direction: Vector3<f64>) -> bool {
        let mut near: f64 = 0.0;
        let mut far = f64::INFINITY;
        for i in 0..3 {
            if direction[i].abs() < 1e-30 {
                if p[i] < self.min[i] || p[i] > self.max[i] {
                    return false;
                }
            } else {
                let a = (self.min[i] - p[i]) / direction[i];
                let b = (self.max[i] - p[i]) / direction[i];
                near = near.max(a.min(b));
                far = far.min(a.max(b));
            }
        }
        far >= near
    }
}

struct Node {
    bounds: Bounds,
    start: usize,
    end: usize,
    children: Option<(usize, usize)>,
}

#[derive(Debug, Clone, Copy)]
pub struct ClosestPoint {
    pub point: Point3<f64>,
    pub face: usize,
    pub distance_m: f64,
}

/// Bounded finite-segment query. Tolerance is dimensionless relative to segment
/// and triangle scale; this is not an exact-predicate intersection test.
#[derive(Debug, Clone, Copy)]
pub struct SegmentOptions {
    pub relative_tolerance: f64,
    pub maximum_work: usize,
    pub maximum_hits: usize,
}

#[derive(Debug, Clone, Copy)]
pub struct SegmentHit {
    pub face: usize,
    /// Position is `start + fraction * (end - start)`; may lie just outside
    /// [0, 1] within the declared numerical tolerance.
    pub fraction: f64,
}

#[derive(Debug)]
pub struct SegmentHits {
    /// Coincident intersections on different triangles are retained.
    pub hits: Vec<SegmentHit>,
    /// A near-parallel triangle may intersect the segment; do not classify it
    /// from the other hits alone. This is deliberately conservative.
    pub uncertain_parallel: bool,
    pub work: usize,
}

/// Median-split triangle BVH. Borrows an immutable mesh so it cannot become stale.
pub struct SurfaceIndex<'a> {
    mesh: &'a TriangleMesh,
    nodes: Vec<Node>,
    faces: Vec<usize>,
}
impl<'a> SurfaceIndex<'a> {
    /// Unique broad-phase pairs, including adjacent faces. Work includes node
    /// visits and leaf comparisons; the caller validates actual intersections.
    pub(crate) fn overlapping_pairs(
        &self,
        tolerance: f64,
        maximum_work: usize,
        mut check: impl FnMut(usize, usize) -> Result<()>,
    ) -> Result<usize> {
        let overlaps = |a: &Bounds, b: &Bounds| {
            (0..3).all(|i| a.min[i] <= b.max[i] + tolerance && b.min[i] <= a.max[i] + tolerance)
        };
        let mut stack = vec![(0, 0)];
        let mut work = 0usize;
        while let Some((a, b)) = stack.pop() {
            work = work
                .checked_add(1)
                .ok_or(Error::ResourceLimit("surface intersection work"))?;
            if work > maximum_work {
                return Err(Error::ResourceLimit("surface intersection work"));
            }
            let (a_node, b_node) = (&self.nodes[a], &self.nodes[b]);
            if !overlaps(&a_node.bounds, &b_node.bounds) {
                continue;
            }
            match (a_node.children, b_node.children) {
                (Some((l, r)), _) if a == b => stack.extend([(l, l), (l, r), (r, r)]),
                (Some((l, r)), _) => stack.extend([(l, b), (r, b)]),
                (_, Some((l, r))) => stack.extend([(a, l), (a, r)]),
                (None, None) => {
                    for i in a_node.start..a_node.end {
                        for j in b_node.start..b_node.end {
                            if a == b && i >= j {
                                continue;
                            }
                            work = work
                                .checked_add(1)
                                .ok_or(Error::ResourceLimit("surface intersection work"))?;
                            if work > maximum_work {
                                return Err(Error::ResourceLimit("surface intersection work"));
                            }
                            check(self.faces[i], self.faces[j])?;
                        }
                    }
                }
            }
        }
        Ok(work)
    }
    pub fn new(mesh: &'a TriangleMesh) -> Self {
        let mut result = Self {
            mesh,
            nodes: Vec::new(),
            faces: (0..mesh.triangles().len()).collect(),
        };
        result.build(0, result.faces.len());
        result
    }
    fn build(&mut self, start: usize, end: usize) -> usize {
        let mut min = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let mut max = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
        for &face in &self.faces[start..end] {
            for p in self.mesh.triangle_points(face).expect("valid face") {
                for axis in 0..3 {
                    min[axis] = min[axis].min(p[axis]);
                    max[axis] = max[axis].max(p[axis]);
                }
            }
        }
        let index = self.nodes.len();
        self.nodes.push(Node {
            bounds: Bounds { min, max },
            start,
            end,
            children: None,
        });
        if end - start > 8 {
            let axis = (0..3)
                .max_by(|&a, &b| (max[a] - min[a]).total_cmp(&(max[b] - min[b])))
                .expect("three dimensions");
            let middle = (start + end) / 2;
            let mesh = self.mesh;
            let centroid = |face| {
                mesh.triangle_points(face)
                    .expect("valid face")
                    .iter()
                    .map(|p| p[axis])
                    .sum::<f64>()
                    / 3.0
            };
            self.faces[start..end].select_nth_unstable_by(middle - start, |&a, &b| {
                centroid(a).total_cmp(&centroid(b))
            });
            let left = self.build(start, middle);
            let right = self.build(middle, end);
            self.nodes[index].children = Some((left, right));
        }
        index
    }
    pub fn closest_point(&self, p: Point3<f64>) -> Result<ClosestPoint> {
        validate_point(p)?;
        let mut best = ClosestPoint {
            point: self.mesh.vertices()[0],
            face: 0,
            distance_m: f64::INFINITY,
        };
        let mut stack = vec![0];
        while let Some(index) = stack.pop() {
            let node = &self.nodes[index];
            if node.bounds.distance_squared(p) > best.distance_m.powi(2) {
                continue;
            }
            if let Some((a, b)) = node.children {
                let (near, far) = if self.nodes[a].bounds.distance_squared(p)
                    < self.nodes[b].bounds.distance_squared(p)
                {
                    (a, b)
                } else {
                    (b, a)
                };
                stack.extend([far, near]);
            } else {
                for &face in &self.faces[node.start..node.end] {
                    let point =
                        triangle_closest(p, self.mesh.triangle_points(face).expect("valid face"));
                    let distance_m = (point - p).norm();
                    if distance_m < best.distance_m {
                        best = ClosestPoint {
                            point,
                            face,
                            distance_m,
                        };
                    }
                }
            }
        }
        Ok(best)
    }
    pub fn ray_distances(&self, origin: Point3<f64>, direction: Vector3<f64>) -> Result<Vec<f64>> {
        validate_point(origin)?;
        if direction.iter().any(|v| !v.is_finite()) || (direction.norm() - 1.0).abs() > 1e-6 {
            return Err(Error::InvalidInput(
                "ray direction must be a finite unit vector",
            ));
        }
        let mut hits = Vec::new();
        let mut stack = vec![0];
        while let Some(index) = stack.pop() {
            let node = &self.nodes[index];
            if !node.bounds.ray_intersects(origin, direction) {
                continue;
            }
            if let Some((a, b)) = node.children {
                stack.extend([a, b]);
            } else {
                for &face in &self.faces[node.start..node.end] {
                    if let Some(t) = triangle_ray(
                        origin,
                        direction,
                        self.mesh.triangle_points(face).expect("valid face"),
                    ) {
                        hits.push(t);
                    }
                }
            }
        }
        hits.sort_by(f64::total_cmp);
        hits.dedup_by(|a, b| (*a - *b).abs() < 1e-10 * a.abs().max(b.abs()).max(1e-3));
        Ok(hits)
    }
    pub fn segment_hits(
        &self,
        start: Point3<f64>,
        end: Point3<f64>,
        options: SegmentOptions,
        cancelled: impl Fn() -> bool,
    ) -> Result<SegmentHits> {
        validate_point(start)?;
        validate_point(end)?;
        let d = end - start;
        let length = d.norm();
        let eps = options.relative_tolerance;
        if !length.is_finite()
            || length <= 0.0
            || !eps.is_finite()
            || !(1e-14..=1e-6).contains(&eps)
            || options.maximum_work == 0
            || options.maximum_hits == 0
        {
            return Err(Error::InvalidInput("segment query or limits"));
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let mut output = SegmentHits {
            hits: Vec::new(),
            uncertain_parallel: false,
            work: 0,
        };
        let mut stack = vec![0];
        while let Some(index) = stack.pop() {
            output.work = output
                .work
                .checked_add(1)
                .ok_or(Error::ResourceLimit("segment work"))?;
            if output.work > options.maximum_work {
                return Err(Error::ResourceLimit("segment work"));
            }
            if output.work & 4095 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            let node = &self.nodes[index];
            if !node.bounds.segment_intersects(start, d, eps) {
                continue;
            }
            if let Some((a, b)) = node.children {
                stack.extend([a, b]);
                continue;
            }
            for &face in &self.faces[node.start..node.end] {
                output.work = output
                    .work
                    .checked_add(1)
                    .ok_or(Error::ResourceLimit("segment work"))?;
                if output.work > options.maximum_work {
                    return Err(Error::ResourceLimit("segment work"));
                }
                if output.work & 4095 == 0 && cancelled() {
                    return Err(Error::Cancelled);
                }
                let [a, b, c] = self.mesh.triangle_points(face).expect("valid face");
                let e1 = b - a;
                let e2 = c - a;
                let p = d.cross(&e2);
                let det = e1.dot(&p);
                if det.abs() <= 1e-12 * length * e1.norm() * e2.norm() {
                    let bounds = Bounds {
                        min: Point3::from(std::array::from_fn::<_, 3, _>(|i| {
                            a[i].min(b[i]).min(c[i])
                        })),
                        max: Point3::from(std::array::from_fn::<_, 3, _>(|i| {
                            a[i].max(b[i]).max(c[i])
                        })),
                    };
                    if bounds.segment_intersects(start, d, eps) {
                        let n = e1.cross(&e2);
                        let s0 = n.dot(&(start - a));
                        let s1 = n.dot(&(end - a));
                        let plane_eps = n.norm()
                            * (eps * (length + e1.norm() + e2.norm())
                                + 32.0 * f64::EPSILON * ((start - a).norm() + length));
                        if s0.min(s1) <= plane_eps && s0.max(s1) >= -plane_eps {
                            output.uncertain_parallel = true;
                        }
                    }
                    continue;
                }
                let tvec = start - a;
                let u = tvec.dot(&p) / det;
                let q = tvec.cross(&e1);
                let v = d.dot(&q) / det;
                let fraction = e2.dot(&q) / det;
                if !u.is_finite() || !v.is_finite() || !fraction.is_finite() {
                    return Err(Error::Numerical("segment intersection overflow"));
                }
                if u >= -eps
                    && v >= -eps
                    && u + v <= 1.0 + eps
                    && fraction >= -eps
                    && fraction <= 1.0 + eps
                {
                    if output.hits.len() >= options.maximum_hits {
                        return Err(Error::ResourceLimit("segment hits"));
                    }
                    output.hits.push(SegmentHit { face, fraction });
                }
            }
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        output
            .hits
            .sort_by(|a, b| a.fraction.total_cmp(&b.fraction).then(a.face.cmp(&b.face)));
        Ok(output)
    }
    /// Parity classification, with boundary points considered inside. Requires
    /// that the exact indexed mesh has been validated as a closed manifold.
    pub fn contains(&self, topology: &HalfEdgeMesh, p: Point3<f64>) -> Result<bool> {
        if !std::ptr::eq(topology.mesh(), self.mesh) || !topology.is_closed() {
            return Err(Error::InvalidInput(
                "containment requires the indexed closed manifold",
            ));
        }
        if self.closest_point(p)?.distance_m < 1e-12 {
            return Ok(true);
        }
        // Three generic rays avoid a single accidental edge/vertex intersection.
        let directions = [
            Vector3::new(1.0, 0.371, 0.529),
            Vector3::new(0.237, 1.0, 0.719),
            Vector3::new(0.643, 0.419, 1.0),
        ];
        let mut inside = 0;
        for direction in directions {
            if self.ray_distances(p, direction.normalize())?.len() % 2 == 1 {
                inside += 1;
            }
        }
        Ok(inside >= 2)
    }
}

fn validate_point(p: Point3<f64>) -> Result<()> {
    if p.iter().any(|v| !v.is_finite() || v.abs() > 1e6) {
        return Err(Error::InvalidInput(
            "query point must be finite and in numerical range",
        ));
    }
    Ok(())
}

fn triangle_ray(p: Point3<f64>, d: Vector3<f64>, [a, b, c]: [Point3<f64>; 3]) -> Option<f64> {
    let e1 = b - a;
    let e2 = c - a;
    let cross = d.cross(&e2);
    let determinant = e1.dot(&cross);
    if determinant.abs() <= 1e-12 * e1.norm() * e2.norm() {
        return None;
    }
    let offset = p - a;
    let u = offset.dot(&cross) / determinant;
    if !(-1e-12..=1.0 + 1e-12).contains(&u) {
        return None;
    }
    let q = offset.cross(&e1);
    let v = d.dot(&q) / determinant;
    if v < -1e-12 || u + v > 1.0 + 1e-12 {
        return None;
    }
    let t = e2.dot(&q) / determinant;
    (t > 1e-12).then_some(t)
}

// Closest point by Voronoi regions of the triangle (Ericson's formulation).
fn triangle_closest(p: Point3<f64>, [a, b, c]: [Point3<f64>; 3]) -> Point3<f64> {
    let ab = b - a;
    let ac = c - a;
    let ap = p - a;
    let d1 = ab.dot(&ap);
    let d2 = ac.dot(&ap);
    if d1 <= 0.0 && d2 <= 0.0 {
        return a;
    }
    let bp = p - b;
    let d3 = ab.dot(&bp);
    let d4 = ac.dot(&bp);
    if d3 >= 0.0 && d4 <= d3 {
        return b;
    }
    let vc = d1 * d4 - d3 * d2;
    if vc <= 0.0 && d1 >= 0.0 && d3 <= 0.0 {
        return a + ab * (d1 / (d1 - d3));
    }
    let cp = p - c;
    let d5 = ab.dot(&cp);
    let d6 = ac.dot(&cp);
    if d6 >= 0.0 && d5 <= d6 {
        return c;
    }
    let vb = d5 * d2 - d1 * d6;
    if vb <= 0.0 && d2 >= 0.0 && d6 <= 0.0 {
        return a + ac * (d2 / (d2 - d6));
    }
    let va = d3 * d6 - d5 * d4;
    if va <= 0.0 && d4 - d3 >= 0.0 && d5 - d6 >= 0.0 {
        return b + (c - b) * ((d4 - d3) / (d4 - d3 + d5 - d6));
    }
    let denom = 1.0 / (va + vb + vc);
    a + ab * (vb * denom) + ac * (vc * denom)
}
