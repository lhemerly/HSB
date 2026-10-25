//! Recover dual edges obscured by flat tetrahedra in a degenerate triangulation.
//!
//! Merely joining the neighbors of discarded cells would create false chords.
//! Instead, candidates must have three non-collinear common surface sites and
//! empty, equidistant spheres at both endpoints (within the merge tolerance).
//! Squared-distance differences are affine along a segment: these predicates
//! certify that the whole segment belongs to the same Voronoi edge. Lumen and
//! wall-clearance checks still run in the caller. No coordinates are perturbed.
use super::{CenterlineOptions, ExtractionStats, delaunay::Tetrahedra};
use crate::{Point3, PointIndex, centerline::CenterlineNode};
use hemo_core::{Error, Result};
use std::collections::BTreeSet;

struct Budget {
    used: usize,
    limit: usize,
}
impl Budget {
    fn spend(&mut self) -> Result<()> {
        self.used += 1;
        if self.used > self.limit {
            return Err(Error::ResourceLimit("flat-cell Voronoi recovery work"));
        }
        Ok(())
    }
}

pub(super) fn recover_edges(
    cells: &Tetrahedra,
    cell_nodes: &[Option<usize>],
    flat: &[bool],
    nodes: &[CenterlineNode],
    options: CenterlineOptions,
    stats: &mut ExtractionStats,
) -> Result<Vec<(usize, usize)>> {
    if !flat.iter().any(|&v| v) {
        return Ok(Vec::new());
    }
    let mut budget = Budget {
        used: 0,
        limit: options.limits.degeneracy_work.min(64_000_000),
    };
    // Merged cospherical cells collectively supply each dual vertex's sites.
    let mut supports = vec![Vec::<usize>::new(); nodes.len()];
    for (cell, node) in cells.cells.iter().zip(cell_nodes) {
        if let Some(n) = node {
            supports[*n].extend_from_slice(cell);
        }
    }
    for sites in &mut supports {
        sites.sort_unstable();
        sites.dedup();
    }
    let mut visited = vec![false; flat.len()];
    let mut candidates = BTreeSet::new();
    for seed in 0..flat.len() {
        if !flat[seed] || visited[seed] {
            continue;
        }
        visited[seed] = true;
        let mut pending = vec![seed];
        let mut boundary = BTreeSet::new();
        while let Some(i) = pending.pop() {
            for &j in cells.adjacent[i].iter().flatten() {
                budget.spend()?;
                if flat[j] {
                    if !visited[j] {
                        visited[j] = true;
                        pending.push(j);
                    }
                } else if let Some(n) = cell_nodes[j] {
                    boundary.insert(n);
                }
            }
        }
        let boundary: Vec<_> = boundary.into_iter().collect();
        for (i, &a) in boundary.iter().enumerate() {
            for &b in &boundary[i + 1..] {
                budget.spend()?;
                candidates.insert((a, b));
                if candidates.len() > options.limits.voronoi_edges.min(4_000_000) {
                    return Err(Error::ResourceLimit("flat-cell Voronoi candidate count"));
                }
            }
        }
    }
    let index = PointIndex::new(&cells.points)?;
    let mut edges = Vec::new();
    for (a, b) in candidates {
        let mut common = Vec::new();
        let (mut i, mut j) = (0, 0);
        while i < supports[a].len() && j < supports[b].len() {
            budget.spend()?;
            match supports[a][i].cmp(&supports[b][j]) {
                std::cmp::Ordering::Less => i += 1,
                std::cmp::Ordering::Greater => j += 1,
                std::cmp::Ordering::Equal => {
                    common.push(cells.points[supports[a][i]]);
                    i += 1;
                    j += 1;
                }
            }
        }
        let endpoints =
            [a, b].map(|n| Point3::from((nodes[n].position_m - cells.origin) / cells.scale));
        if certified_edge(&common, endpoints, &index, options.merge_relative_tolerance)? {
            edges.push((a, b));
        }
    }
    stats.degeneracy_work = budget.used;
    Ok(edges)
}

fn certified_edge(
    common: &[Point3<f64>],
    endpoints: [Point3<f64>; 2],
    sites: &PointIndex,
    tolerance: f64,
) -> Result<bool> {
    if common.len() < 3 {
        return Ok(false);
    }
    let ab = common[1] - common[0];
    let Some(c) = common[2..].iter().find(|&&c| {
        let ac = c - common[0];
        ab.cross(&ac).norm_squared() > 1e-12 * ab.norm_squared() * ac.norm_squared()
    }) else {
        return Ok(false);
    };
    let triangle = [common[0], common[1], *c];
    for center in endpoints {
        let squared = triangle.map(|p| (p - center).norm_squared());
        let threshold = 8.0 * tolerance * squared[0].sqrt() + 1e-14;
        if squared.iter().any(|r| (*r - squared[0]).abs() > threshold) {
            return Ok(false);
        }
        let nearest = sites.nearest_k(center, 1)?;
        if nearest[0].distance_m.powi(2) < squared[0] - threshold {
            return Ok(false);
        }
    }
    Ok(true)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dual_certificate_requires_empty_spheres_and_three_noncollinear_common_sites() {
        let ring = vec![
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(-1.0, 0.0, 0.0),
            Point3::new(0.0, -1.0, 0.0),
        ];
        let centers = [Point3::new(0.0, 0.0, -0.5), Point3::new(0.0, 0.0, 0.5)];
        let index = PointIndex::new(&ring).unwrap();
        assert!(certified_edge(&ring, centers, &index, 1e-9).unwrap());
        assert!(!certified_edge(&ring[..2], centers, &index, 1e-9).unwrap());
        let collinear = [
            Point3::new(-1.0, 0.0, 0.0),
            Point3::origin(),
            Point3::new(1.0, 0.0, 0.0),
        ];
        assert!(!certified_edge(&collinear, centers, &index, 1e-9).unwrap());
        let off_axis = [centers[0], Point3::new(0.01, 0.0, 0.5)];
        assert!(!certified_edge(&ring, off_axis, &index, 1e-9).unwrap());
        let mut occupied = ring.clone();
        occupied.push(Point3::origin());
        let index = PointIndex::new(&occupied).unwrap();
        assert!(!certified_edge(&ring, centers, &index, 1e-9).unwrap());
    }
}
