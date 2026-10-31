//! Bounded overlap integration for admitted fixed-reference patches.
//! A mortar can assemble coplanar pairs or explicit common charts over
//! nonmatching faceted surfaces into one completely covered interface.
//!
//! Floating-point coverage checks are tolerance-based, not exact predicates.
use crate::surface_traction::{FluidSample, FluidTractionTransfer, StructuralSample};
use hemo_core::{Error, Result};
use hemo_geom::volume::TetrahedralMesh;
use std::collections::HashSet;

mod chart;
mod mortar;
pub use chart::ChartPatch;
#[cfg(feature = "p2-surface-traction")]
pub use mortar::MortarP2Reactions;
pub use mortar::{
    CoplanarMortar, MortarDiagnostics, MortarGeometryDiagnostics, MortarOptions, MortarTransfer,
    ObjectiveMidpointDiagnostics, ObjectiveMidpointForce, ObjectiveMidpointForceLimits,
    ObjectiveMidpointOptions, ObjectiveMidpointStep, ObjectiveMortar, ObjectiveOptions,
    ObjectiveSecant, ObjectiveSecantDiagnostics, ObjectiveSecantOptions, ObjectiveState,
    ObjectiveStep, ObjectiveStepOptions, RigidCorrectionOptions,
};
#[cfg(feature = "p2-fsi-circulation")]
pub(crate) use mortar::{MortarDefinition, ObjectiveMidpointStepHistory, ObjectiveStepHistory};

const MAX_PAIRS: usize = 2_000_000;
const MAX_SAMPLES: usize = 1_000_000;
const NORMAL_TOLERANCE: f64 = 1e-10;
const BARY_TOLERANCE: f64 = 1e-10;
const QUAD: [[f64; 3]; 3] = [
    [2. / 3., 1. / 6., 1. / 6.],
    [1. / 6., 2. / 3., 1. / 6.],
    [1. / 6., 1. / 6., 2. / 3.],
];
type P2 = [f64; 2];

#[derive(Debug, Clone, Copy)]
pub struct OverlapOptions {
    /// Maximum reference-plane and mapping gap, metres.
    pub distance_tolerance_m: f64,
    /// Relative per-face area coverage and within-patch overlap tolerance.
    pub relative_area_tolerance: f64,
    /// Maximum candidate face-pair checks, including within-patch checks.
    pub maximum_pair_checks: usize,
}

/// One complete pair of coplanar patches in a faceted interface.
/// Faces may be shared by vertices across patches, but not by face index.
#[derive(Debug, Clone, Copy)]
pub struct SurfacePatch<'a> {
    pub fluid_faces: &'a [usize],
    pub solid_faces: &'a [usize],
}

#[derive(Debug)]
pub struct CoplanarOverlap<'a> {
    pub transfer: FluidTractionTransfer<'a>,
    pub overlap_area_m2: f64,
    pub maximum_relative_coverage_error: f64,
    pub pair_checks: usize,
}

#[derive(Clone)]
struct Triangle {
    face: usize,
    points: [P2; 3],
    area: f64,
}

fn sub(a: P2, b: P2) -> P2 {
    [a[0] - b[0], a[1] - b[1]]
}
fn cross(a: P2, b: P2) -> f64 {
    a[0] * b[1] - a[1] * b[0]
}
fn signed_area(a: P2, b: P2, c: P2) -> f64 {
    cross(sub(b, a), sub(c, a))
}
fn dot3(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}
fn difference(a: [f64; 3], b: [f64; 3]) -> Result<[f64; 3]> {
    let d = std::array::from_fn(|i| a[i] - b[i]);
    if d.iter().any(|x| !x.is_finite()) {
        return Err(Error::Numerical("overlap coordinate range"));
    }
    Ok(d)
}
fn cancelled(f: &impl Fn() -> bool) -> Result<()> {
    if f() { Err(Error::Cancelled) } else { Ok(()) }
}

fn select(mesh: &TetrahedralMesh, faces: &[usize]) -> Result<()> {
    if faces.is_empty() {
        return Err(Error::InvalidInput("empty interface patch"));
    }
    let mut seen = HashSet::with_capacity(faces.len());
    for &i in faces {
        if i >= mesh.boundary_faces().len() || !seen.insert(i) {
            return Err(Error::InvalidInput("duplicate or invalid patch face"));
        }
    }
    Ok(())
}

// Convex triangle clipping; zero-area contact is retained then removed on triangulation.
fn intersect(subject: &Triangle, clip: &Triangle) -> Result<Vec<P2>> {
    let mut polygon = subject.points.to_vec();
    let orientation = signed_area(clip.points[0], clip.points[1], clip.points[2]).signum();
    for j in 0..3 {
        if polygon.is_empty() {
            break;
        }
        let a = clip.points[j];
        let b = clip.points[(j + 1) % 3];
        let side = |p: P2| orientation * cross(sub(b, a), sub(p, a));
        let input = std::mem::take(&mut polygon);
        let mut prev = *input
            .last()
            .ok_or(Error::Numerical("empty clipping polygon"))?;
        let mut dp = side(prev);
        for &cur in &input {
            let dc = side(cur);
            if (dp >= 0.) != (dc >= 0.) {
                let t = dp / (dp - dc);
                let p = [
                    prev[0] + t * (cur[0] - prev[0]),
                    prev[1] + t * (cur[1] - prev[1]),
                ];
                if !t.is_finite() || p.iter().any(|x| !x.is_finite()) {
                    return Err(Error::Numerical("surface clipping overflow"));
                }
                polygon.push(p);
            }
            if dc >= 0. {
                polygon.push(cur);
            }
            prev = cur;
            dp = dc;
        }
        if polygon.len() > 12 {
            return Err(Error::Numerical("surface clipping vertex count"));
        }
    }
    Ok(polygon)
}

fn polygon_area(p: &[P2]) -> f64 {
    if p.len() < 3 {
        return 0.;
    }
    (1..p.len() - 1)
        .map(|i| signed_area(p[0], p[i], p[i + 1]).abs() * 0.5)
        .sum()
}

fn barycentric(p: P2, t: &Triangle) -> Result<[f64; 3]> {
    let [a, b, c] = t.points;
    let det = signed_area(a, b, c);
    let w1 = cross(sub(p, a), sub(c, a)) / det;
    let w2 = cross(sub(b, a), sub(p, a)) / det;
    let mut w = [1. - w1 - w2, w1, w2];
    if w.iter()
        .any(|v| !v.is_finite() || *v < -BARY_TOLERANCE || *v > 1. + BARY_TOLERANCE)
    {
        return Err(Error::Numerical("overlap barycentric coordinates"));
    }
    for v in &mut w {
        *v = v.clamp(0., 1.);
    }
    let sum: f64 = w.iter().sum();
    Ok(w.map(|v| v / sum))
}

/// Build a complete coplanar interface; selected patches must cover each other.
pub fn build<'a>(
    fluid: &'a TetrahedralMesh,
    solid: &'a TetrahedralMesh,
    fluid_faces: &[usize],
    solid_faces: &[usize],
    options: OverlapOptions,
    cancelled_fn: impl Fn() -> bool,
) -> Result<CoplanarOverlap<'a>> {
    build_with_rows(
        fluid,
        solid,
        fluid_faces,
        solid_faces,
        options,
        cancelled_fn,
    )
    .map(|(overlap, _)| overlap)
}

// Assemble independent plane overlaps into a single sample set. Distinct
// groups on the same plane must be combined by the caller: otherwise separate
// per-group coverage checks would not detect duplicated geometric area.
fn build_faceted_with_rows<'a>(
    fluid: &'a TetrahedralMesh,
    solid: &'a TetrahedralMesh,
    patches: &[SurfacePatch<'_>],
    options: OverlapOptions,
    cancelled_fn: impl Fn() -> bool,
) -> Result<(CoplanarOverlap<'a>, Vec<StructuralSample>, Vec<usize>)> {
    cancelled(&cancelled_fn)?;
    if patches.is_empty()
        || !options.distance_tolerance_m.is_finite()
        || options.distance_tolerance_m <= 0.
        || !options.relative_area_tolerance.is_finite()
        || options.relative_area_tolerance <= 0.
        || options.relative_area_tolerance > 1e-8
        || options.maximum_pair_checks == 0
        || options.maximum_pair_checks > MAX_PAIRS
    {
        return Err(Error::InvalidInput("faceted overlap options"));
    }
    let cross_checks = patches
        .len()
        .checked_mul(patches.len().saturating_sub(1))
        .and_then(|n| n.checked_div(2))
        .ok_or(Error::ResourceLimit("surface pair checks"))?;
    if cross_checks > options.maximum_pair_checks {
        return Err(Error::ResourceLimit("surface pair checks"));
    }
    let mut total_checks = cross_checks;
    for (i, patch) in patches.iter().enumerate() {
        if i % 4096 == 0 {
            cancelled(&cancelled_fn)?;
        }
        let n = patch.fluid_faces.len();
        let m = patch.solid_faces.len();
        let within_fluid = n
            .checked_mul(n.saturating_sub(1))
            .and_then(|v| v.checked_div(2));
        let within_solid = m
            .checked_mul(m.saturating_sub(1))
            .and_then(|v| v.checked_div(2));
        let cross = n.checked_mul(m);
        total_checks = within_fluid
            .and_then(|a| within_solid.and_then(|b| a.checked_add(b)))
            .and_then(|a| cross.and_then(|b| a.checked_add(b)))
            .and_then(|a| total_checks.checked_add(a))
            .ok_or(Error::ResourceLimit("surface pair checks"))?;
    }
    if total_checks > options.maximum_pair_checks {
        return Err(Error::ResourceLimit("surface pair checks"));
    }
    let mut seen_fluid = HashSet::new();
    let mut seen_solid = HashSet::new();
    let mut planes = Vec::with_capacity(patches.len());
    let mut fluid_faces = Vec::new();
    for patch in patches {
        cancelled(&cancelled_fn)?;
        select(fluid, patch.fluid_faces)?;
        select(solid, patch.solid_faces)?;
        for &face in patch.fluid_faces {
            if !seen_fluid.insert(face) {
                return Err(Error::InvalidInput("duplicate faceted fluid face"));
            }
            fluid_faces.push(face);
        }
        for &face in patch.solid_faces {
            if !seen_solid.insert(face) {
                return Err(Error::InvalidInput("duplicate faceted solid face"));
            }
        }
        let face = fluid.boundary_faces()[patch.fluid_faces[0]];
        let p = fluid.vertices_m()[face.vertices()[0] as usize];
        planes.push(([p.x, p.y, p.z], face.outward_normal()));
    }
    let mut checked = 0;
    for i in 0..planes.len() {
        for j in i + 1..planes.len() {
            checked += 1;
            if checked % 4096 == 0 {
                cancelled(&cancelled_fn)?;
            }
            let (a, na) = planes[i];
            let (b, nb) = planes[j];
            if dot3(na, nb).abs() >= 1. - NORMAL_TOLERANCE
                && dot3(difference(b, a)?, na).abs() <= 2. * options.distance_tolerance_m
            {
                return Err(Error::InvalidInput(
                    "faceted patches share a reference plane",
                ));
            }
        }
    }
    let mut checks = cross_checks;
    let mut samples = Vec::new();
    let mut structural = Vec::new();
    let mut area = 0.;
    let mut max_error: f64 = 0.;
    for patch in patches {
        let remaining = options
            .maximum_pair_checks
            .checked_sub(checks)
            .ok_or(Error::ResourceLimit("surface pair checks"))?;
        if remaining == 0 {
            return Err(Error::ResourceLimit("surface pair checks"));
        }
        let (part, rows) = build_with_rows(
            fluid,
            solid,
            patch.fluid_faces,
            patch.solid_faces,
            OverlapOptions {
                maximum_pair_checks: remaining,
                ..options
            },
            &cancelled_fn,
        )?;
        checks = checks
            .checked_add(part.pair_checks)
            .ok_or(Error::ResourceLimit("surface pair checks"))?;
        if samples.len().saturating_add(rows.len()) > MAX_SAMPLES {
            return Err(Error::ResourceLimit("overlap quadrature samples"));
        }
        area += part.overlap_area_m2;
        max_error = max_error.max(part.maximum_relative_coverage_error);
        samples.extend_from_slice(part.transfer.samples());
        structural.extend(rows);
    }
    if !area.is_finite() || area <= 0. {
        return Err(Error::Numerical("interface area overflow"));
    }
    let transfer = FluidTractionTransfer::from_samples(
        fluid,
        solid,
        samples,
        &structural,
        options.distance_tolerance_m,
        1. - NORMAL_TOLERANCE,
        &cancelled_fn,
    )?;
    Ok((
        CoplanarOverlap {
            transfer,
            overlap_area_m2: area,
            maximum_relative_coverage_error: max_error,
            pair_checks: checks,
        },
        structural,
        fluid_faces,
    ))
}

fn build_with_rows<'a>(
    fluid: &'a TetrahedralMesh,
    solid: &'a TetrahedralMesh,
    fluid_faces: &[usize],
    solid_faces: &[usize],
    options: OverlapOptions,
    cancelled_fn: impl Fn() -> bool,
) -> Result<(CoplanarOverlap<'a>, Vec<StructuralSample>)> {
    cancelled(&cancelled_fn)?;
    if !options.distance_tolerance_m.is_finite()
        || options.distance_tolerance_m <= 0.
        || !options.relative_area_tolerance.is_finite()
        || options.relative_area_tolerance <= 0.
        || options.relative_area_tolerance > 1e-8
        || options.maximum_pair_checks == 0
        || options.maximum_pair_checks > MAX_PAIRS
    {
        return Err(Error::InvalidInput("coplanar overlap options"));
    }
    let n = fluid_faces.len();
    let m = solid_faces.len();
    let checks = n
        .checked_mul(n.saturating_sub(1))
        .and_then(|v| v.checked_div(2))
        .and_then(|v| {
            m.checked_mul(m.saturating_sub(1))
                .and_then(|z| z.checked_div(2))
                .and_then(|z| v.checked_add(z))
        })
        .and_then(|v| n.checked_mul(m).and_then(|z| v.checked_add(z)))
        .ok_or(Error::ResourceLimit("surface pair checks"))?;
    if checks > options.maximum_pair_checks {
        return Err(Error::ResourceLimit("surface pair checks"));
    }
    select(fluid, fluid_faces)?;
    select(solid, solid_faces)?;
    let f0 = fluid.boundary_faces()[fluid_faces[0]];
    let nodes = f0.vertices().map(|i| fluid.vertices_m()[i as usize]);
    let anchor = [nodes[0].x, nodes[0].y, nodes[0].z];
    let edge = difference([nodes[1].x, nodes[1].y, nodes[1].z], anchor)?;
    let edge_norm = edge[0].hypot(edge[1]).hypot(edge[2]);
    if !edge_norm.is_finite() || edge_norm <= 0. {
        return Err(Error::Numerical("reference plane basis"));
    }
    let u = edge.map(|x| x / edge_norm);
    let normal = f0.outward_normal();
    let v = [
        normal[1] * u[2] - normal[2] * u[1],
        normal[2] * u[0] - normal[0] * u[2],
        normal[0] * u[1] - normal[1] * u[0],
    ];
    let mut scale: f64 = 0.;
    for (mesh, faces, sign) in [(fluid, fluid_faces, 1.), (solid, solid_faces, -1.)] {
        for (idx, &face) in faces.iter().enumerate() {
            if idx % 4096 == 0 {
                cancelled(&cancelled_fn)?;
            }
            let f = mesh.boundary_faces()[face];
            if sign * dot3(f.outward_normal(), normal) < 1. - NORMAL_TOLERANCE {
                return Err(Error::InvalidInput(
                    "nonparallel or incompatible patch normals",
                ));
            }
            for id in f.vertices() {
                let p = mesh.vertices_m()[id as usize];
                let d = difference([p.x, p.y, p.z], anchor)?;
                if dot3(d, normal).abs() > options.distance_tolerance_m {
                    return Err(Error::InvalidInput("noncoplanar surface patches"));
                }
                scale = scale.max(dot3(d, u).abs()).max(dot3(d, v).abs());
            }
        }
    }
    if !scale.is_finite() || scale <= 0. {
        return Err(Error::Numerical("reference plane scale"));
    }
    let project = |mesh: &TetrahedralMesh, faces: &[usize]| -> Result<Vec<Triangle>> {
        let mut out = Vec::with_capacity(faces.len());
        for &face in faces {
            let f = mesh.boundary_faces()[face];
            let mut points = [[0.; 2]; 3];
            for (j, id) in f.vertices().iter().enumerate() {
                let p = mesh.vertices_m()[*id as usize];
                let d = difference([p.x, p.y, p.z], anchor)?;
                points[j] = [dot3(d, u) / scale, dot3(d, v) / scale];
            }
            let area = signed_area(points[0], points[1], points[2]).abs() * 0.5;
            if !area.is_finite() || area <= 0. {
                return Err(Error::Numerical("degenerate projected triangle"));
            }
            out.push(Triangle { face, points, area });
        }
        Ok(out)
    };
    let ft = project(fluid, fluid_faces)?;
    let st = project(solid, solid_faces)?;
    let mut pair_count = 0usize;
    for triangles in [&ft, &st] {
        for i in 0..triangles.len() {
            for j in i + 1..triangles.len() {
                pair_count += 1;
                if pair_count.is_multiple_of(4096) {
                    cancelled(&cancelled_fn)?;
                }
                let overlap = polygon_area(&intersect(&triangles[i], &triangles[j])?);
                if overlap
                    > options.relative_area_tolerance * triangles[i].area.min(triangles[j].area)
                {
                    return Err(Error::InvalidInput("overlapping faces in interface patch"));
                }
            }
        }
    }
    let mut fluid_area = vec![0.; n];
    let mut solid_area = vec![0.; m];
    let mut samples = Vec::new();
    let mut structural = Vec::new();
    for (i, a) in ft.iter().enumerate() {
        for (j, b) in st.iter().enumerate() {
            pair_count += 1;
            if pair_count.is_multiple_of(4096) {
                cancelled(&cancelled_fn)?;
            }
            let polygon = intersect(a, b)?;
            let area = polygon_area(&polygon);
            fluid_area[i] += area;
            solid_area[j] += area;
            if polygon.len() < 3 {
                continue;
            }
            for k in 1..polygon.len() - 1 {
                let triangle = [polygon[0], polygon[k], polygon[k + 1]];
                let partial = signed_area(triangle[0], triangle[1], triangle[2]).abs() * 0.5;
                if partial == 0. {
                    continue;
                }
                let weight = partial * scale * scale / 3.;
                if !weight.is_finite() || weight <= 0. {
                    return Err(Error::Numerical("overlap quadrature area"));
                }
                if samples.len().saturating_add(3) > MAX_SAMPLES {
                    return Err(Error::ResourceLimit("overlap quadrature samples"));
                }
                for q in QUAD {
                    let p = [
                        (0..3).map(|x| q[x] * triangle[x][0]).sum(),
                        (0..3).map(|x| q[x] * triangle[x][1]).sum(),
                    ];
                    let fb = barycentric(p, a)?;
                    let sb = barycentric(p, b)?;
                    let fv = fluid.boundary_faces()[a.face].vertices();
                    let position_m = std::array::from_fn(|axis| {
                        (0..3)
                            .map(|x| fb[x] * fluid.vertices_m()[fv[x] as usize][axis])
                            .sum()
                    });
                    samples.push(FluidSample {
                        face: a.face,
                        position_m,
                        barycentric: fb,
                        area_weight_m2: weight,
                    });
                    structural.push(StructuralSample {
                        face: b.face,
                        barycentric: sb,
                    });
                }
            }
        }
    }
    let mut maximum_error: f64 = 0.;
    for (triangle, covered) in ft.iter().zip(&fluid_area).chain(st.iter().zip(&solid_area)) {
        let error = (covered - triangle.area).abs() / triangle.area;
        if !error.is_finite() || error > options.relative_area_tolerance {
            return Err(Error::InvalidInput("incomplete interface coverage"));
        }
        maximum_error = maximum_error.max(error);
    }
    let overlap_area_m2 = fluid_area.iter().sum::<f64>() * scale * scale;
    if !overlap_area_m2.is_finite() || overlap_area_m2 <= 0. {
        return Err(Error::Numerical("interface area overflow"));
    }
    cancelled(&cancelled_fn)?;
    let transfer = FluidTractionTransfer::from_samples(
        fluid,
        solid,
        samples,
        &structural,
        options.distance_tolerance_m,
        1. - NORMAL_TOLERANCE,
        &cancelled_fn,
    )?;
    Ok((
        CoplanarOverlap {
            transfer,
            overlap_area_m2,
            maximum_relative_coverage_error: maximum_error,
            pair_checks: pair_count,
        },
        structural,
    ))
}
