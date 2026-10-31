//! Explicit common-chart overlap for nonmatching faceted reference surfaces.
use std::collections::HashSet;

use hemo_core::{Error, Result};
use hemo_geom::volume::TetrahedralMesh;

use super::{
    CoplanarOverlap, MAX_PAIRS, MAX_SAMPLES, OverlapOptions, QUAD, Triangle, barycentric,
    cancelled, intersect, polygon_area, select, signed_area,
};
use crate::surface_traction::{FluidSample, FluidTractionTransfer, StructuralSample};

/// One common two-dimensional chart over a pair of physical surface regions.
/// Coordinates are indexed by the corresponding volume-mesh vertex index;
/// only vertices referenced by the selected faces are read. Separate charts
/// may use different coordinates at seam vertices, but may not repeat a face.
#[derive(Debug, Clone, Copy)]
pub struct ChartPatch<'a> {
    pub fluid_faces: &'a [usize],
    pub solid_faces: &'a [usize],
    pub fluid_uv: &'a [[f64; 2]],
    pub solid_uv: &'a [[f64; 2]],
}

pub(super) fn build_charted_with_rows<'a>(
    fluid: &'a TetrahedralMesh,
    solid: &'a TetrahedralMesh,
    charts: &[ChartPatch<'_>],
    options: OverlapOptions,
    minimum_opposition_cos: f64,
    cancelled_fn: impl Fn() -> bool,
) -> Result<(CoplanarOverlap<'a>, Vec<StructuralSample>, Vec<usize>)> {
    cancelled(&cancelled_fn)?;
    if charts.is_empty()
        || !options.distance_tolerance_m.is_finite()
        || options.distance_tolerance_m <= 0.
        || !options.relative_area_tolerance.is_finite()
        || options.relative_area_tolerance <= 0.
        || options.relative_area_tolerance > 1e-8
        || options.maximum_pair_checks == 0
        || options.maximum_pair_checks > MAX_PAIRS
        || !minimum_opposition_cos.is_finite()
        || !(0. ..=1.).contains(&minimum_opposition_cos)
        || minimum_opposition_cos == 0.
    {
        return Err(Error::InvalidInput("charted overlap options"));
    }
    let mut pair_checks = 0usize;
    for (i, chart) in charts.iter().enumerate() {
        if i % 4096 == 0 {
            cancelled(&cancelled_fn)?;
        }
        let n = chart.fluid_faces.len();
        let m = chart.solid_faces.len();
        if n == 0 || m == 0 {
            return Err(Error::InvalidInput("empty interface chart"));
        }
        let count = n
            .checked_mul(n.saturating_sub(1))
            .and_then(|x| x.checked_div(2))
            .and_then(|a| {
                m.checked_mul(m.saturating_sub(1))
                    .and_then(|x| x.checked_div(2))
                    .and_then(|b| a.checked_add(b))
            })
            .and_then(|a| n.checked_mul(m).and_then(|b| a.checked_add(b)))
            .ok_or(Error::ResourceLimit("surface pair checks"))?;
        pair_checks = pair_checks
            .checked_add(count)
            .ok_or(Error::ResourceLimit("surface pair checks"))?;
        if pair_checks > options.maximum_pair_checks {
            return Err(Error::ResourceLimit("surface pair checks"));
        }
    }
    let mut seen_fluid = HashSet::new();
    let mut seen_solid = HashSet::new();
    let mut fluid_faces = Vec::new();
    let mut samples = Vec::new();
    let mut structural = Vec::new();
    let mut total_area = 0.;
    let mut maximum_error: f64 = 0.;
    let mut visited = 0usize;
    for chart in charts {
        cancelled(&cancelled_fn)?;
        if chart.fluid_uv.len() != fluid.vertices_m().len()
            || chart.solid_uv.len() != solid.vertices_m().len()
        {
            return Err(Error::InvalidInput("charted coordinate count"));
        }
        select(fluid, chart.fluid_faces)?;
        select(solid, chart.solid_faces)?;
        for &face in chart.fluid_faces {
            if !seen_fluid.insert(face) {
                return Err(Error::InvalidInput("duplicate charted fluid face"));
            }
            fluid_faces.push(face);
        }
        for &face in chart.solid_faces {
            if !seen_solid.insert(face) {
                return Err(Error::InvalidInput("duplicate charted solid face"));
            }
        }
        let origin =
            chart.fluid_uv[fluid.boundary_faces()[chart.fluid_faces[0]].vertices()[0] as usize];
        if origin.iter().any(|x| !x.is_finite()) {
            return Err(Error::InvalidInput("charted coordinates"));
        }
        let mut scale: f64 = 0.;
        for (mesh, faces, uv) in [
            (fluid, chart.fluid_faces, chart.fluid_uv),
            (solid, chart.solid_faces, chart.solid_uv),
        ] {
            for &face in faces {
                for v in mesh.boundary_faces()[face].vertices() {
                    let p = uv[v as usize];
                    if p.iter().any(|x| !x.is_finite()) {
                        return Err(Error::InvalidInput("charted coordinates"));
                    }
                    for axis in 0..2 {
                        let delta = p[axis] - origin[axis];
                        if !delta.is_finite() {
                            return Err(Error::Numerical("charted coordinate range"));
                        }
                        scale = scale.max(delta.abs());
                    }
                }
            }
        }
        if !scale.is_finite() || scale <= 0. {
            return Err(Error::InvalidInput("degenerate chart"));
        }
        let project =
            |mesh: &TetrahedralMesh, faces: &[usize], uv: &[[f64; 2]]| -> Result<Vec<Triangle>> {
                let mut out = Vec::with_capacity(faces.len());
                for &face in faces {
                    let points = mesh.boundary_faces()[face].vertices().map(|v| {
                        let p = uv[v as usize];
                        [(p[0] - origin[0]) / scale, (p[1] - origin[1]) / scale]
                    });
                    let area = signed_area(points[0], points[1], points[2]).abs() * 0.5;
                    if !area.is_finite() || area <= 0. {
                        return Err(Error::InvalidInput("degenerate chart triangle"));
                    }
                    out.push(Triangle { face, points, area });
                }
                Ok(out)
            };
        let ft = project(fluid, chart.fluid_faces, chart.fluid_uv)?;
        let st = project(solid, chart.solid_faces, chart.solid_uv)?;
        for triangles in [&ft, &st] {
            for i in 0..triangles.len() {
                for j in i + 1..triangles.len() {
                    visited += 1;
                    if visited.is_multiple_of(4096) {
                        cancelled(&cancelled_fn)?;
                    }
                    let overlap = polygon_area(&intersect(&triangles[i], &triangles[j])?);
                    if overlap
                        > options.relative_area_tolerance * triangles[i].area.min(triangles[j].area)
                    {
                        return Err(Error::InvalidInput("overlapping faces in chart"));
                    }
                }
            }
        }
        let mut fluid_area = vec![0.; ft.len()];
        let mut solid_area = vec![0.; st.len()];
        for (i, a) in ft.iter().enumerate() {
            for (j, b) in st.iter().enumerate() {
                visited += 1;
                if visited.is_multiple_of(4096) {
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
                    let tri = [polygon[0], polygon[k], polygon[k + 1]];
                    let partial = signed_area(tri[0], tri[1], tri[2]).abs() * 0.5;
                    if partial == 0. {
                        continue;
                    }
                    let weight = (partial / a.area) * fluid.boundary_faces()[a.face].area_m2() / 3.;
                    if !weight.is_finite() || weight <= 0. {
                        return Err(Error::Numerical("charted quadrature area"));
                    }
                    if samples.len().saturating_add(3) > MAX_SAMPLES {
                        return Err(Error::ResourceLimit("overlap quadrature samples"));
                    }
                    for q in QUAD {
                        let p = [
                            (0..3).map(|x| q[x] * tri[x][0]).sum(),
                            (0..3).map(|x| q[x] * tri[x][1]).sum(),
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
        for (triangle, covered) in ft.iter().zip(&fluid_area).chain(st.iter().zip(&solid_area)) {
            let error = (covered - triangle.area).abs() / triangle.area;
            if !error.is_finite() || error > options.relative_area_tolerance {
                return Err(Error::InvalidInput("incomplete chart coverage"));
            }
            maximum_error = maximum_error.max(error);
        }
        for triangle in &ft {
            total_area += fluid.boundary_faces()[triangle.face].area_m2();
        }
    }
    if visited != pair_checks {
        return Err(Error::Numerical("charted pair accounting"));
    }
    if !total_area.is_finite() || total_area <= 0. {
        return Err(Error::Numerical("interface area overflow"));
    }
    let transfer = FluidTractionTransfer::from_samples(
        fluid,
        solid,
        samples,
        &structural,
        options.distance_tolerance_m,
        minimum_opposition_cos,
        &cancelled_fn,
    )?;
    Ok((
        CoplanarOverlap {
            transfer,
            overlap_area_m2: total_area,
            maximum_relative_coverage_error: maximum_error,
            pair_checks,
        },
        structural,
        fluid_faces,
    ))
}
