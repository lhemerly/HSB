use super::{VOLUME_SCHEMA, VolumeRecord, Work, distance_squared};
use hemo_core::{Error, Result};

#[derive(Clone, Copy)]
struct Face {
    vertices: [u32; 3],
    opposite: u32,
    cell: u32,
}

/// Checks element degeneracy, face incidence, opposite-side adjacency, one
/// face-connected component and complete boundary labels. It does not prove
/// nonintersection of nonadjacent tetrahedra or suitability for the checkpoint.
pub(super) fn validate(record: &VolumeRecord, work: &mut Work<'_>) -> Result<()> {
    if record.schema != VOLUME_SCHEMA {
        return Err(Error::Unsupported("SEGNN volume schema"));
    }
    let limits = work.limits;
    let n = record.positions.len();
    let cells = record.tetrahedra.len();
    if limits.maximum_nodes == 0
        || limits.maximum_tetrahedra == 0
        || limits.maximum_face_records == 0
        || limits.maximum_edge_candidates == 0
        || limits.maximum_fps_distances == 0
        || limits.maximum_spatial_work == 0
    {
        return Err(Error::InvalidInput("SEGNN preprocessing limits"));
    }
    if n > limits.maximum_nodes
        || n > i32::MAX as usize
        || cells > limits.maximum_tetrahedra
        || cells > u32::MAX as usize
        || cells
            .checked_mul(4)
            .is_none_or(|s| s > limits.maximum_face_records)
        || cells
            .checked_mul(8)
            .is_none_or(|s| s > limits.maximum_edge_candidates)
    {
        return Err(Error::ResourceLimit("SEGNN volume size"));
    }
    if n < 4 || cells == 0 || record.positions.iter().flatten().any(|v| !v.is_finite()) {
        return Err(Error::InvalidInput("SEGNN volume positions or cells"));
    }
    let mut minimum = record.positions[0];
    let mut maximum = minimum;
    for &point in &record.positions {
        for axis in 0..3 {
            minimum[axis] = minimum[axis].min(point[axis]);
            maximum[axis] = maximum[axis].max(point[axis]);
        }
    }
    let extent_squared = distance_squared(minimum, maximum);
    if !extent_squared.is_finite() || extent_squared <= 0.0 {
        return Err(Error::InvalidInput("SEGNN volume coordinate range"));
    }
    // Exact duplicate f32 locations break nearest-cluster correspondence and FPS.
    // Normalize signed zeros before comparing their bitwise representations.
    let mut positions: Vec<_> = record
        .positions
        .iter()
        .map(|p| p.map(|v| if v == 0.0 { 0 } else { v.to_bits() }))
        .collect();
    positions.sort_unstable();
    if positions.windows(2).any(|p| p[0] == p[1]) {
        return Err(Error::InvalidInput("SEGNN coincident volume vertices"));
    }
    drop(positions);
    work.check()?;
    let mut faces = Vec::with_capacity(cells * 4);
    let mut used = vec![false; n];
    let mut minimum_volume = f64::INFINITY;
    for (i, tetrahedron) in record.tetrahedra.iter().enumerate() {
        if i % 4096 == 0 {
            work.check()?;
        }
        if tetrahedron.iter().any(|&v| v as usize >= n) {
            return Err(Error::InvalidInput("SEGNN tetrahedron index"));
        }
        let mut ids = *tetrahedron;
        ids.sort_unstable();
        if ids.windows(2).any(|p| p[0] == p[1]) {
            return Err(Error::InvalidInput("SEGNN repeated tetrahedron vertex"));
        }
        let points = tetrahedron.map(|v| record.positions[v as usize].map(f64::from));
        let determinant = orient(points[0], points[1], points[2], points[3]);
        let mut edge_squared = 0.0f64;
        for a in 0..4 {
            for b in a + 1..4 {
                let d = subtract(points[a], points[b]);
                edge_squared = edge_squared.max(dot(d, d));
            }
        }
        if !determinant.is_finite()
            || determinant.abs() <= 1e-12 * edge_squared * edge_squared.sqrt()
        {
            return Err(Error::InvalidInput("SEGNN degenerate tetrahedron"));
        }
        minimum_volume = minimum_volume.min(determinant.abs());
        for &v in tetrahedron {
            used[v as usize] = true;
        }
        for omitted in 0..4 {
            let mut vertices = [0; 3];
            let mut out = 0;
            for (j, &v) in tetrahedron.iter().enumerate() {
                if j != omitted {
                    vertices[out] = v;
                    out += 1;
                }
            }
            vertices.sort_unstable();
            faces.push(Face {
                vertices,
                opposite: tetrahedron[omitted],
                cell: i as u32,
            });
        }
    }
    if used.contains(&false) {
        return Err(Error::InvalidInput("SEGNN unused volume vertex"));
    }
    faces.sort_unstable_by_key(|f| f.vertices);
    work.check()?;
    let mut parents: Vec<_> = (0..cells).collect();
    let mut ranks = vec![0u8; cells];
    let mut boundary = vec![false; n];
    let mut boundary_faces = 0;
    let mut start = 0;
    while start < faces.len() {
        if start % 4096 < 2 {
            work.check()?;
        }
        let mut end = start + 1;
        while end < faces.len() && faces[end].vertices == faces[start].vertices {
            end += 1;
        }
        match end - start {
            1 => {
                boundary_faces += 1;
                for v in faces[start].vertices {
                    boundary[v as usize] = true;
                }
            }
            2 => {
                let a = faces[start];
                let b = faces[start + 1];
                let triangle = a
                    .vertices
                    .map(|v| record.positions[v as usize].map(f64::from));
                let side = |opposite| {
                    orient(
                        triangle[0],
                        triangle[1],
                        triangle[2],
                        record.positions[opposite as usize].map(f64::from),
                    )
                };
                if (side(a.opposite) > 0.0) == (side(b.opposite) > 0.0) {
                    return Err(Error::InvalidInput(
                        "SEGNN duplicate or same-side tetrahedra",
                    ));
                }
                unite(&mut parents, &mut ranks, a.cell as usize, b.cell as usize);
            }
            _ => return Err(Error::InvalidInput("SEGNN nonmanifold tetrahedron face")),
        }
        start = end;
    }
    let component = find(&mut parents, 0);
    for i in 1..cells {
        if i % 4096 == 0 {
            work.check()?;
        }
        if find(&mut parents, i) != component {
            return Err(Error::InvalidInput(
                "SEGNN disconnected tetrahedron complex",
            ));
        }
    }
    let mut labelled = vec![false; n];
    for ids in [
        &record.boundaries.inlet,
        &record.boundaries.wall,
        &record.boundaries.outlets,
    ] {
        if ids.is_empty() || ids.len() > n {
            return Err(Error::InvalidInput("SEGNN boundary vertex set"));
        }
        let mut sorted = ids.clone();
        sorted.sort_unstable();
        if sorted.windows(2).any(|p| p[0] == p[1]) {
            return Err(Error::InvalidInput("SEGNN duplicate boundary vertex"));
        }
        for &id in ids {
            if id as usize >= n || !boundary[id as usize] {
                return Err(Error::InvalidInput("SEGNN nonboundary label"));
            }
            labelled[id as usize] = true;
        }
    }
    if labelled != boundary {
        return Err(Error::InvalidInput("SEGNN incomplete boundary labels"));
    }
    work.diagnostics.input_nodes = n;
    work.diagnostics.tetrahedra = cells;
    work.diagnostics.boundary_faces = boundary_faces;
    work.diagnostics.boundary_vertices = boundary.iter().filter(|v| **v).count();
    work.diagnostics.minimum_absolute_six_volume_source_units = minimum_volume;
    Ok(())
}

fn subtract(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| a[i] - b[i])
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn orient(a: [f64; 3], b: [f64; 3], c: [f64; 3], d: [f64; 3]) -> f64 {
    let b = subtract(b, a);
    let c = subtract(c, a);
    let d = subtract(d, a);
    dot(
        [
            b[1] * c[2] - b[2] * c[1],
            b[2] * c[0] - b[0] * c[2],
            b[0] * c[1] - b[1] * c[0],
        ],
        d,
    )
}
fn find(parents: &mut [usize], mut i: usize) -> usize {
    while parents[i] != i {
        parents[i] = parents[parents[i]];
        i = parents[i];
    }
    i
}
fn unite(parents: &mut [usize], ranks: &mut [u8], a: usize, b: usize) {
    let mut a = find(parents, a);
    let mut b = find(parents, b);
    if a == b {
        return;
    }
    if ranks[a] < ranks[b] {
        std::mem::swap(&mut a, &mut b);
    }
    parents[b] = a;
    if ranks[a] == ranks[b] {
        ranks[a] += 1;
    }
}
