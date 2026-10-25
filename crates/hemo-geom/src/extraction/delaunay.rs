//! Normalized 3D Delaunay backend. Kept private so a different tetrahedralizer
//! can replace it without changing the centerline interface.
use super::{ExtractionLimits, ExtractionStats};
use crate::{Point3, Vector3};
use hemo_core::{Error, Result};
use nalgebra::Matrix3;
use simple_delaunay_lib::delaunay_3d::{
    delaunay_struct_3d::DelaunayStructure3D, simplicial_struct_3d::Node,
};
use std::collections::HashSet;

pub(super) struct Tetrahedra {
    pub points: Vec<Point3<f64>>,
    pub cells: Vec<[usize; 4]>,
    pub adjacent: Vec<[Option<usize>; 4]>,
    pub origin: Point3<f64>,
    pub scale: f64,
}

pub(super) fn tetrahedralize(
    vertices: &[Point3<f64>],
    limits: ExtractionLimits,
    stats: &mut ExtractionStats,
) -> Result<Tetrahedra> {
    if vertices.len() > limits.surface_points.min(100_000) {
        return Err(Error::ResourceLimit("centerline surface points"));
    }
    let mut unique = HashSet::new();
    let mut points: Vec<_> = vertices
        .iter()
        .copied()
        .filter(|p| unique.insert([p.x, p.y, p.z].map(|v| if v == 0.0 { 0 } else { v.to_bits() })))
        .collect();
    if points.len() < 4 {
        return Err(Error::InvalidInput(
            "centerline requires four spatially independent points",
        ));
    }
    let mut origin = points[0];
    let mut upper = origin;
    for p in &points {
        for a in 0..3 {
            origin[a] = origin[a].min(p[a]);
            upper[a] = upper[a].max(p[a]);
        }
    }
    let scale = (upper - origin).max();
    if !scale.is_finite() || scale <= 1e-12 {
        return Err(Error::InvalidInput(
            "centerline surface extent is too small",
        ));
    }
    for p in &mut points {
        *p = Point3::from((*p - origin) / scale);
    }
    // Choose a well-spread initial tetrahedron explicitly. This also rejects
    // coplanar surfaces before entering the backend's incremental algorithm.
    let a = 0;
    let b = (1..points.len())
        .max_by(|&i, &j| {
            (points[i] - points[a])
                .norm_squared()
                .total_cmp(&(points[j] - points[a]).norm_squared())
        })
        .expect("four points");
    let ab = points[b] - points[a];
    let c = (0..points.len())
        .max_by(|&i, &j| {
            ab.cross(&(points[i] - points[a]))
                .norm_squared()
                .total_cmp(&ab.cross(&(points[j] - points[a])).norm_squared())
        })
        .expect("four points");
    let normal = ab.cross(&(points[c] - points[a]));
    let d = (0..points.len())
        .max_by(|&i, &j| {
            normal
                .dot(&(points[i] - points[a]))
                .abs()
                .total_cmp(&normal.dot(&(points[j] - points[a])).abs())
        })
        .expect("four points");
    if normal.dot(&(points[d] - points[a])).abs() < 1e-15 {
        return Err(Error::InvalidInput(
            "centerline surface is coplanar or numerically flat",
        ));
    }
    let initial = [a, b, c, d];
    let mut ordered: Vec<_> = initial.map(|i| points[i]).to_vec();
    // A deterministic spatial order improves locality; the backend applies its
    // Hilbert ordering inside each bounded batch.
    let mut rest: Vec<_> = (0..points.len()).filter(|i| !initial.contains(i)).collect();
    rest.sort_by_key(|&i| morton(points[i]));
    ordered.extend(rest.into_iter().map(|i| points[i]));
    points = ordered;
    let mut backend = DelaunayStructure3D::new();
    backend
        .insert_vertices(&points[..4].iter().map(array).collect(), false)
        .map_err(|_| Error::Numerical("Delaunay initialization"))?;
    check_cells(backend.get_simplicial().get_nb_tetrahedra(), limits)?;
    let mut work_score = 0usize;
    for chunk in points[4..].chunks(64) {
        let count = backend.get_simplicial().get_nb_tetrahedra();
        check_cells(count, limits)?;
        work_score = work_score.saturating_add(count.saturating_mul(chunk.len()));
        if work_score > limits.insertion_work {
            return Err(Error::ResourceLimit("Delaunay insertion work score"));
        }
        backend
            .insert_vertices(&chunk.iter().map(array).collect(), true)
            .map_err(|_| Error::Numerical("Delaunay surface insertion"))?;
        check_cells(backend.get_simplicial().get_nb_tetrahedra(), limits)?;
    }
    // Reject unexpected backend indexing changes rather than pairing cells with
    // the wrong physical coordinates.
    if backend.get_vertices().len() != points.len()
        || backend
            .get_vertices()
            .iter()
            .zip(&points)
            .any(|(a, b)| *a != array(b))
    {
        return Err(Error::Numerical("Delaunay vertex correspondence"));
    }
    let simplicial = backend.get_simplicial();
    let total = simplicial.get_nb_tetrahedra();
    let mut ids = vec![None; total];
    let mut cells = Vec::new();
    for (i, id) in ids.iter_mut().enumerate() {
        let t = simplicial
            .get_tetrahedron(i)
            .map_err(|_| Error::Numerical("Delaunay cell indexing"))?;
        if t.contains_infinity() {
            continue;
        }
        let mut cell = [0; 4];
        for (a, n) in cell.iter_mut().zip(t.nodes()) {
            *a = match n {
                Node::Value(i) if i < points.len() => i,
                _ => return Err(Error::Numerical("Delaunay cell vertex")),
            };
        }
        *id = Some(cells.len());
        cells.push(cell);
    }
    let mut adjacent = vec![[None; 4]; cells.len()];
    for (i, &id) in ids.iter().enumerate() {
        if let Some(id) = id {
            let t = simplicial
                .get_tetrahedron(i)
                .map_err(|_| Error::Numerical("Delaunay cell indexing"))?;
            for (j, f) in t.halftriangles().iter().enumerate() {
                let other = f.opposite().tetrahedron().ind();
                adjacent[id][j] = *ids
                    .get(other)
                    .ok_or(Error::Numerical("Delaunay face adjacency"))?;
            }
        }
    }
    stats.surface_points = points.len();
    stats.delaunay_tetrahedra = cells.len();
    stats.insertion_work_score = work_score;
    Ok(Tetrahedra {
        points,
        cells,
        adjacent,
        origin,
        scale,
    })
}

fn array(p: &Point3<f64>) -> [f64; 3] {
    [p.x, p.y, p.z]
}
fn check_cells(n: usize, limits: ExtractionLimits) -> Result<()> {
    if n > limits.tetrahedra.min(2_000_000) {
        Err(Error::ResourceLimit("Delaunay tetrahedron count"))
    } else {
        Ok(())
    }
}
fn morton(p: Point3<f64>) -> u64 {
    let q = [p.x, p.y, p.z].map(|v| (v.clamp(0.0, 1.0) * ((1u64 << 20) - 1) as f64) as u64);
    let mut code = 0;
    for b in 0..20 {
        for (axis, value) in q.iter().enumerate() {
            code |= ((value >> b) & 1) << (3 * b + axis);
        }
    }
    code
}

pub(super) fn circumcenter([a, b, c, d]: [Point3<f64>; 4]) -> Option<Point3<f64>> {
    let v = [b - a, c - a, d - a];
    let m = Matrix3::from_rows(&v.map(|v| v.transpose()));
    let relative = m.determinant().abs() / v.iter().map(Vector3::norm).product::<f64>();
    if !relative.is_finite() || relative < 1e-13 {
        return None;
    }
    let rhs = Vector3::new(
        v[0].norm_squared(),
        v[1].norm_squared(),
        v[2].norm_squared(),
    ) * 0.5;
    let offset = m.lu().solve(&rhs)?;
    let center = a + offset;
    center.iter().all(|v| v.is_finite()).then_some(center)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tetrahedralization_satisfies_empty_spheres_and_reciprocal_adjacency() {
        let points: Vec<_> = (0..71)
            .map(|i| {
                let t = i as f64;
                Point3::new(
                    42.0 + 0.02 * (t * 0.731).sin(),
                    -53.0 + 0.02 * (t * 1.217).cos(),
                    64.0 + 0.02 * (t * 0.379).sin(),
                )
            })
            .collect();
        let tets = tetrahedralize(
            &points,
            ExtractionLimits::default(),
            &mut ExtractionStats::default(),
        )
        .unwrap();
        assert!(tets.cells.len() > points.len());
        for (i, cell) in tets.cells.iter().enumerate() {
            let center = circumcenter(cell.map(|v| tets.points[v])).unwrap();
            let squared = (tets.points[cell[0]] - center).norm_squared();
            for &vertex in cell {
                assert!(
                    ((tets.points[vertex] - center).norm_squared() - squared).abs()
                        < 1e-10 * squared.max(1.0)
                );
            }
            for p in &tets.points {
                assert!((p - center).norm_squared() >= squared - 1e-10 * squared.max(1.0));
            }
            for &j in tets.adjacent[i].iter().flatten() {
                assert!(tets.adjacent[j].contains(&Some(i)));
                assert_eq!(cell.iter().filter(|v| tets.cells[j].contains(v)).count(), 3);
            }
        }
    }
}
