//! Bounded diagonal flips for thin, planar triangle pairs.
//! Coordinates, boundary edges, component topology and face count are retained.
//! This is not an embedding validator or a general self-intersection repair.
use crate::{HalfEdgeMesh, Point3, TriangleMesh, Vector3};
use hemo_core::{Error, Result, error::positive};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug, Clone, Copy)]
pub struct PlanarRemeshOptions {
    pub minimum_altitude_m: f64,
    /// Also visit triangles with area2 / longest_edge_squared below this value.
    /// Zero selects by absolute altitude alone.
    pub minimum_quality: f64,
    pub plane_tolerance_m: f64,
    /// Sum of twice the allowed plane residual for all accepted flips.
    /// A conservative surface-deviation budget; vertices never move.
    pub maximum_surface_deviation_m: f64,
    /// Face/edge visits and local proposals, not an instruction or time bound.
    pub maximum_work: usize,
}
impl Default for PlanarRemeshOptions {
    fn default() -> Self {
        Self {
            minimum_altitude_m: 1e-9,
            minimum_quality: 0.01,
            plane_tolerance_m: 1e-14,
            maximum_surface_deviation_m: 1e-10,
            maximum_work: 2_000_000,
        }
    }
}
#[derive(Debug, Clone, Default, serde::Serialize)]
pub struct PlanarRemeshDiagnostics {
    pub flips: usize,
    pub work: usize,
    pub maximum_plane_residual_m: f64,
    pub surface_deviation_bound_m: f64,
}
pub struct PlanarRemesh {
    pub surface: HalfEdgeMesh,
    pub diagnostics: PlanarRemeshDiagnostics,
}
type Edge = (u32, u32);
fn edge(a: u32, b: u32) -> Edge {
    (a.min(b), a.max(b))
}
fn edges(t: [u32; 3]) -> [Edge; 3] {
    [edge(t[0], t[1]), edge(t[1], t[2]), edge(t[2], t[0])]
}
fn normal(t: [Point3<f64>; 3]) -> Vector3<f64> {
    (t[1] - t[0]).cross(&(t[2] - t[0]))
}
fn measures(t: [Point3<f64>; 3]) -> (f64, f64) {
    let longest = (0..3)
        .map(|i| (t[(i + 1) % 3] - t[i]).norm_squared())
        .fold(0.0_f64, f64::max);
    let area = normal(t).norm();
    (area / longest.sqrt(), area / longest)
}
fn thin(t: [Point3<f64>; 3], options: PlanarRemeshOptions) -> bool {
    let (altitude, quality) = measures(t);
    altitude <= options.minimum_altitude_m || quality < options.minimum_quality
}
fn charge(d: &mut PlanarRemeshDiagnostics, n: usize, max: usize) -> Result<()> {
    d.work = d
        .work
        .checked_add(n)
        .ok_or(Error::ResourceLimit("planar remesh work"))?;
    if d.work > max {
        return Err(Error::ResourceLimit("planar remesh work"));
    }
    Ok(())
}

/// Only convex, consistently oriented, coplanar pairs are eligible. Each flip
/// must increase the smaller area/longest-edge-squared quality by at least 25%.
/// Existing diagonals and all boundary edges are protected. The caller must
/// validate the resulting embedding and any face-associated domain labels.
pub fn improve_thin_triangles(
    input: &HalfEdgeMesh,
    options: PlanarRemeshOptions,
) -> Result<PlanarRemesh> {
    positive(options.minimum_altitude_m, "planar remesh altitude")?;
    positive(options.plane_tolerance_m, "planar remesh plane tolerance")?;
    positive(
        options.maximum_surface_deviation_m,
        "planar remesh deviation budget",
    )?;
    if options.plane_tolerance_m > options.minimum_altitude_m * 0.01
        || !options.minimum_quality.is_finite()
        || !(0.0..=1.0).contains(&options.minimum_quality)
        || options.maximum_work == 0
    {
        return Err(Error::InvalidInput("invalid planar remesh controls"));
    }
    let mut diagnostics = PlanarRemeshDiagnostics::default();
    let points = input.mesh().vertices();
    charge(
        &mut diagnostics,
        input.mesh().triangles().len().saturating_mul(4),
        options.maximum_work,
    )?;
    let mut faces = input.mesh().triangles().to_vec();
    let mut incidence: BTreeMap<Edge, Vec<usize>> = BTreeMap::new();
    let mut pending = BTreeSet::new();
    for (i, &t) in faces.iter().enumerate() {
        for e in edges(t) {
            incidence.entry(e).or_default().push(i);
        }
        if thin(t.map(|i| points[i as usize]), options) {
            pending.insert(i);
        }
    }
    while let Some(face) = pending.pop_first() {
        charge(&mut diagnostics, 1, options.maximum_work)?;
        let old = faces[face];
        let old_points = old.map(|i| points[i as usize]);
        if !thin(old_points, options) {
            continue;
        }
        let mut order = [0, 1, 2];
        order.sort_by(|&a, &b| {
            (old_points[(b + 1) % 3] - old_points[b])
                .norm_squared()
                .total_cmp(&(old_points[(a + 1) % 3] - old_points[a]).norm_squared())
        });
        for k in order {
            charge(&mut diagnostics, 1, options.maximum_work)?;
            let [a, b, c] = [old[k], old[(k + 1) % 3], old[(k + 2) % 3]];
            let neighbors = &incidence[&edge(a, b)];
            if neighbors.len() != 2 {
                continue;
            }
            let other = if neighbors[0] == face {
                neighbors[1]
            } else {
                neighbors[0]
            };
            let old_other = faces[other];
            let d = *old_other
                .iter()
                .find(|&&i| i != a && i != b)
                .expect("triangle");
            if c == d || incidence.contains_key(&edge(c, d)) {
                continue;
            }
            let new = [[c, d, b], [d, c, a]];
            let opposite = old_other.map(|i| points[i as usize]);
            let na = normal(old_points);
            let nb = normal(opposite);
            let reference = if na.norm_squared() >= nb.norm_squared() {
                na
            } else {
                nb
            };
            let n = reference.normalize();
            if na.dot(&n) <= 0.0 || nb.dot(&n) <= 0.0 {
                continue;
            }
            let origin = points[a as usize];
            let residual = [a, b, c, d]
                .into_iter()
                .map(|i| (points[i as usize] - origin).dot(&n).abs())
                .fold(0.0_f64, f64::max);
            if residual > options.plane_tolerance_m {
                continue;
            }
            let candidates = new.map(|t| t.map(|i| points[i as usize]));
            if candidates.iter().any(|t| normal(*t).dot(&n) <= 0.0) {
                continue;
            }
            let previous = measures(old_points).1.min(measures(opposite).1);
            let next = measures(candidates[0]).1.min(measures(candidates[1]).1);
            if !next.is_finite() || next <= previous * 1.25 || next <= 1e-12 {
                continue;
            }
            let deviation = diagnostics.surface_deviation_bound_m + 2.0 * options.plane_tolerance_m;
            if !deviation.is_finite() || deviation > options.maximum_surface_deviation_m {
                return Err(Error::ResourceLimit("planar remesh deviation budget"));
            }
            charge(&mut diagnostics, 12, options.maximum_work)?;
            for (i, t) in [(face, old), (other, old_other)] {
                for e in edges(t) {
                    let members = incidence.get_mut(&e).expect("existing edge");
                    members.retain(|&f| f != i);
                    if members.is_empty() {
                        incidence.remove(&e);
                    }
                }
            }
            for (i, t) in [(face, new[0]), (other, new[1])] {
                faces[i] = t;
                for e in edges(t) {
                    incidence.entry(e).or_default().push(i);
                }
                pending.insert(i);
            }
            // An unchanged thin neighbor may now have a better adjacent pair.
            for t in new {
                for e in edges(t) {
                    charge(&mut diagnostics, 1, options.maximum_work)?;
                    pending.extend(incidence[&e].iter().copied());
                }
            }
            diagnostics.flips += 1;
            diagnostics.surface_deviation_bound_m = deviation;
            diagnostics.maximum_plane_residual_m =
                diagnostics.maximum_plane_residual_m.max(residual);
            break;
        }
    }
    charge(
        &mut diagnostics,
        faces.len().saturating_mul(4).saturating_add(points.len()),
        options.maximum_work,
    )?;
    let surface = HalfEdgeMesh::new(TriangleMesh::new(points.to_vec(), faces)?)?;
    if surface.boundary_loops() != input.boundary_loops() {
        return Err(Error::Numerical("planar remesh changed a boundary"));
    }
    Ok(PlanarRemesh {
        surface,
        diagnostics,
    })
}
