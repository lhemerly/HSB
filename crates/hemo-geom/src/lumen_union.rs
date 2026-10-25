//! Union physical wall into a tagged lumen without consuming artificial caps.
//! CSG support is not unique ancestry: bidirectional triangle-area coverage
//! checks every retained cap, including disconnected and nonplanar patches.
use crate::{
    HalfEdgeMesh, Point3, PointIndex, SurfaceIndex,
    csg::{
        BooleanDiagnostics, BooleanOperation, BooleanOptions, MeshBoolean, Operand, SourceFace,
        validate_solid,
    },
    lumen::{LumenFace, LumenSurface},
};
use hemo_core::{Error, Result, error::positive};
use std::collections::BTreeMap;

#[derive(Debug, Clone, Copy)]
pub struct LumenUnionOptions {
    pub boolean: BooleanOptions,
    /// Cap face-pair visits and vertex lookups; not a wall-clock deadline.
    pub maximum_boundary_work: usize,
}
impl Default for LumenUnionOptions {
    fn default() -> Self {
        Self {
            boolean: Default::default(),
            maximum_boundary_work: 20_000_000,
        }
    }
}
#[derive(Debug, Clone, serde::Serialize)]
pub struct BoundaryPreservation {
    /// Input patch index -> output patch index, in boundary_patches() order.
    pub patch_mapping: Vec<usize>,
    pub input_cap_triangles: usize,
    pub output_cap_triangles: usize,
    pub boundary_work: usize,
    pub snapped_vertices: usize,
    pub maximum_snap_m: f64,
    pub maximum_uncovered_area_m2: f64,
    pub maximum_cap_vertex_distance_m: f64,
}
pub struct LumenUnion {
    pub lumen: LumenSurface,
    /// Geometric support before later deformation or junction smoothing.
    pub sources: Vec<SourceFace>,
    pub boolean: BooleanDiagnostics,
    pub boundaries: BoundaryPreservation,
}

/// The right operand is a closed solid made of physical wall. No artificial
/// boundary may be removed, enlarged, merged or split. Retriangulation within
/// the same cap is allowed, subject to bounded coplanarity/coverage checks.
/// New physical-wall source IDs are allocated above every existing wall ID.
pub fn union_wall(
    host: &LumenSurface,
    wall: &HalfEdgeMesh,
    backend: &(impl MeshBoolean + ?Sized),
    options: LumenUnionOptions,
) -> Result<LumenUnion> {
    positive(options.boolean.tolerance_m, "lumen union tolerance")?;
    if options.maximum_boundary_work == 0 {
        return Err(Error::ResourceLimit("lumen union boundary work"));
    }
    let result = backend.compute(host.solid(), wall, BooleanOperation::Union, options.boolean)?;
    let solid = result
        .surface
        .ok_or(Error::Numerical("empty lumen union"))?;
    if result.sources.len() != solid.mesh().triangles().len() {
        return Err(Error::InvalidInput("lumen union source count"));
    }
    let first_wall = host
        .face_roles()
        .iter()
        .filter_map(|r| match r {
            LumenFace::Wall { source_face } => Some(*source_face),
            _ => None,
        })
        .max()
        .map_or(Ok(0), |id| {
            id.checked_add(1)
                .ok_or(Error::ResourceLimit("wall provenance IDs"))
        })?;
    let roles = result
        .sources
        .iter()
        .map(|s| match s.operand {
            Operand::Left => host
                .face_roles()
                .get(s.triangle)
                .copied()
                .ok_or(Error::InvalidInput("unknown union source face")),
            Operand::Right => {
                if s.triangle >= wall.mesh().triangles().len() {
                    return Err(Error::InvalidInput("unknown union source face"));
                }
                Ok(LumenFace::Wall {
                    source_face: first_wall
                        .checked_add(s.triangle)
                        .ok_or(Error::ResourceLimit("wall provenance IDs"))?,
                })
            }
        })
        .collect::<Result<Vec<_>>>()?;
    let tagged = LumenSurface::from_parts(solid, roles)?;
    let mut budget = Budget {
        used: 0,
        maximum: options.maximum_boundary_work,
    };
    let old_fixed = host.fixed_boundary_vertices();
    let old_points: Vec<_> = host
        .solid()
        .mesh()
        .vertices()
        .iter()
        .zip(old_fixed)
        .filter_map(|(&p, fixed)| fixed.then_some(p))
        .collect();
    let mut points = tagged.solid().mesh().vertices().to_vec();
    let (mut snapped, mut maximum_snap) = (0, 0.0_f64);
    if !old_points.is_empty() {
        let index = PointIndex::new(&old_points)?;
        for (i, fixed) in tagged.fixed_boundary_vertices().into_iter().enumerate() {
            if fixed {
                budget.charge(1)?;
                let near = index.nearest(points[i])?;
                // Restore existing cap/rim vertices exactly after backend
                // normalization. New triangulation vertices remain subject to
                // coverage validation; they need not be old mesh vertices.
                if near.distance_m <= options.boolean.tolerance_m {
                    maximum_snap = maximum_snap.max(near.distance_m);
                    snapped += usize::from(points[i] != old_points[near.index]);
                    points[i] = old_points[near.index];
                }
            }
        }
    }
    let tagged = LumenSurface::from_parts(
        tagged.solid().with_vertices(points)?,
        tagged.face_roles().to_vec(),
    )?;
    let mut boundaries =
        preserve_boundaries(host, &tagged, options.boolean.tolerance_m, &mut budget)?;
    validate_solid(
        tagged.solid(),
        options.boolean.tolerance_m,
        options.boolean.maximum_validation_work,
    )?;
    boundaries.snapped_vertices = snapped;
    boundaries.maximum_snap_m = maximum_snap;
    Ok(LumenUnion {
        lumen: tagged,
        sources: result.sources,
        boolean: result.diagnostics,
        boundaries,
    })
}

struct Budget {
    used: usize,
    maximum: usize,
}
impl Budget {
    fn charge(&mut self, n: usize) -> Result<()> {
        self.used = self
            .used
            .checked_add(n)
            .ok_or(Error::ResourceLimit("lumen union boundary work"))?;
        if self.used > self.maximum {
            return Err(Error::ResourceLimit("lumen union boundary work"));
        }
        Ok(())
    }
}
fn area(p: [Point3<f64>; 3]) -> f64 {
    (p[1] - p[0]).cross(&(p[2] - p[0])).norm() * 0.5
}
fn perimeter(p: [Point3<f64>; 3]) -> f64 {
    (p[1] - p[0]).norm() + (p[2] - p[1]).norm() + (p[0] - p[2]).norm()
}
fn cross(a: [f64; 2], b: [f64; 2]) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}
fn sub(a: [f64; 2], b: [f64; 2]) -> [f64; 2] {
    [a[0] - b[0], a[1] - b[1]]
}

// Convex triangle clipping in the first triangle's local plane. No sample-only
// containment test: an output face bridging a hole or a semantic rim leaves
// uncovered area and is rejected, in either direction.
fn overlap(a: [Point3<f64>; 3], b: [Point3<f64>; 3], tolerance: f64) -> f64 {
    let n = (a[1] - a[0]).cross(&(a[2] - a[0])).normalize();
    let m = (b[1] - b[0]).cross(&(b[2] - b[0])).normalize();
    if n.dot(&m) < 1.0 - 1e-8 || b.iter().any(|p| (p - a[0]).dot(&n).abs() > tolerance) {
        return 0.0;
    }
    let x = (a[1] - a[0]).normalize();
    let y = n.cross(&x);
    let project = |p: Point3<f64>| [(p - a[0]).dot(&x), (p - a[0]).dot(&y)];
    let clip = a.map(project);
    let mut polygon = b.map(project).to_vec();
    for i in 0..3 {
        let origin = clip[i];
        let edge = sub(clip[(i + 1) % 3], origin);
        let input = std::mem::take(&mut polygon);
        if input.is_empty() {
            return 0.0;
        }
        let mut previous = *input.last().expect("nonempty polygon");
        let mut dp = cross(edge, sub(previous, origin));
        for current in input {
            let dc = cross(edge, sub(current, origin));
            if (dp >= 0.0) != (dc >= 0.0) {
                let t = dp / (dp - dc);
                polygon.push([
                    previous[0] + t * (current[0] - previous[0]),
                    previous[1] + t * (current[1] - previous[1]),
                ]);
            }
            if dc >= 0.0 {
                polygon.push(current);
            }
            previous = current;
            dp = dc;
        }
    }
    if polygon.len() < 3 {
        return 0.0;
    }
    (1..polygon.len() - 1)
        .map(|i| cross(sub(polygon[i], polygon[0]), sub(polygon[i + 1], polygon[0])))
        .sum::<f64>()
        .abs()
        * 0.5
}

fn preserve_boundaries(
    host: &LumenSurface,
    output: &LumenSurface,
    tolerance: f64,
    budget: &mut Budget,
) -> Result<BoundaryPreservation> {
    let old = host.boundary_patches();
    let new = output.boundary_patches();
    if old.len() != new.len() {
        return Err(Error::InvalidInput(
            "lumen union changed boundary patch count",
        ));
    }
    let faces = |l: &LumenSurface| {
        l.face_roles()
            .iter()
            .enumerate()
            .filter_map(|(i, r)| (!matches!(r, LumenFace::Wall { .. })).then_some(i))
            .collect::<Vec<_>>()
    };
    let a = faces(host);
    let b = faces(output);
    let mut maximum_cap_distance = 0.0_f64;
    if !a.is_empty() && !b.is_empty() {
        let old_caps = host.select_faces(&a)?;
        let new_caps = output.select_faces(&b)?;
        let old_index = SurfaceIndex::new(&old_caps);
        let new_index = SurfaceIndex::new(&new_caps);
        for (points, index) in [
            (old_caps.vertices(), &new_index),
            (new_caps.vertices(), &old_index),
        ] {
            for &point in points {
                budget.charge(1)?;
                let distance = index.closest_point(point)?.distance_m;
                maximum_cap_distance = maximum_cap_distance.max(distance);
                if distance > tolerance {
                    return Err(Error::InvalidInput(
                        "lumen union moved an artificial boundary",
                    ));
                }
            }
        }
    }
    let mut old_at = vec![usize::MAX; host.face_roles().len()];
    let mut new_at = vec![usize::MAX; output.face_roles().len()];
    for (p, patch) in old.iter().enumerate() {
        for &f in &patch.faces {
            old_at[f] = p;
        }
    }
    for (p, patch) in new.iter().enumerate() {
        for &f in &patch.faces {
            new_at[f] = p;
        }
    }
    let mut old_covered = vec![0.0; a.len()];
    let mut new_covered = vec![0.0; b.len()];
    let mut mapping = BTreeMap::new();
    let mut reverse = BTreeMap::new();
    for (i, &f) in a.iter().enumerate() {
        let pa = host.solid().mesh().triangle_points(f).expect("face");
        for (j, &g) in b.iter().enumerate() {
            budget.charge(1)?;
            if host.face_roles()[f] != output.face_roles()[g] {
                continue;
            }
            let pb = output.solid().mesh().triangle_points(g).expect("face");
            let shared = overlap(pa, pb, tolerance);
            old_covered[i] += shared;
            new_covered[j] += shared;
            if shared > tolerance.powi(2)
                && (mapping
                    .insert(old_at[f], new_at[g])
                    .is_some_and(|p| p != new_at[g])
                    || reverse
                        .insert(new_at[g], old_at[f])
                        .is_some_and(|p| p != old_at[f]))
            {
                return Err(Error::InvalidInput(
                    "lumen union merged or split boundary patches",
                ));
            }
        }
    }
    let mut maximum_uncovered = 0.0_f64;
    for (l, faces, covered) in [(host, &a, &old_covered), (output, &b, &new_covered)] {
        for (&f, &coverage) in faces.iter().zip(covered) {
            let p = l.solid().mesh().triangle_points(f).expect("face");
            let expected = area(p);
            let error = (expected - coverage).abs();
            maximum_uncovered = maximum_uncovered.max(error);
            // A tolerance-wide strip along a triangle perimeter bounds accepted
            // area roundoff. This is a geometric tolerance, not exact CSG.
            if error > tolerance * perimeter(p) + 128.0 * f64::EPSILON * expected {
                return Err(Error::InvalidInput(
                    "lumen union changed artificial boundary coverage",
                ));
            }
        }
    }
    if mapping.len() != old.len()
        || reverse.len() != new.len()
        || mapping.iter().any(|(&a, &b)| old[a].kind != new[b].kind)
    {
        return Err(Error::InvalidInput("lumen union lost boundary identity"));
    }
    Ok(BoundaryPreservation {
        patch_mapping: (0..old.len()).map(|i| mapping[&i]).collect(),
        input_cap_triangles: a.len(),
        output_cap_triangles: b.len(),
        boundary_work: budget.used,
        snapped_vertices: 0,
        maximum_snap_m: 0.0,
        maximum_uncovered_area_m2: maximum_uncovered,
        maximum_cap_vertex_distance_m: maximum_cap_distance,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn triangle_coverage_checks_area_and_orientation_in_three_dimensions() {
        let p = |x, y| Point3::new(x, y, 0.0);
        let a = [p(0.0, 0.0), p(1.0, 0.0), p(0.0, 1.0)];
        let b = [p(0.0, 0.0), p(1.0, 0.0), p(1.0, 1.0)];
        assert!((overlap(a, b, 1e-9) - 0.25).abs() < 1e-15);
        assert!((overlap(b, a, 1e-9) - 0.25).abs() < 1e-15);
        assert!((overlap(a, a, 1e-9) - 0.5).abs() < 1e-15);
        assert_eq!(overlap(a, [a[0], a[2], a[1]], 1e-9), 0.0);
        let transform = |p: Point3<f64>| Point3::new(p.z + 1.0, p.x + 2.0, p.y - 3.0);
        assert!((overlap(a.map(transform), b.map(transform), 1e-9) - 0.25).abs() < 1e-15);
        assert_eq!(
            overlap(a, a.map(|p| p + crate::Vector3::new(0.0, 0.0, 1e-8)), 1e-9),
            0.0
        );
        assert_eq!(
            overlap(a, [p(1.0, 0.0), p(2.0, 0.0), p(1.0, 1.0)], 1e-9),
            0.0
        );
    }
}
