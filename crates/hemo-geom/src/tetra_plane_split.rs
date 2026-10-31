//! Convex halfspace pieces and exact P1 volume weights for one tetrahedron.
//! This does not tetrahedralize or assemble a conforming output mesh.
use std::collections::BTreeMap;

use hemo_core::{Error, Result};

use crate::volume::TetrahedralMesh;

#[derive(Debug, Clone, Copy)]
pub struct SplitOptions {
    pub plane_tolerance_m: f64,
    pub relative_conservation_tolerance: f64,
}

impl Default for SplitOptions {
    fn default() -> Self {
        Self {
            plane_tolerance_m: 1e-12,
            relative_conservation_tolerance: 1e-9,
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct CutPoint {
    /// Sorted original volume vertex indices; fraction starts at edge[0].
    pub edge: [u32; 2],
    pub fraction: f64,
    pub position_m: [f64; 3],
}

#[derive(Debug, Clone, Copy)]
pub struct PieceMoments {
    pub volume_m3: f64,
    /// Integral of each original tetrahedron's P1 basis function, in the
    /// original `mesh.cells()[cell]` vertex order. Their sum is the volume.
    pub p1_weights_m3: [f64; 4],
}

#[derive(Debug)]
pub struct TetraPlaneSplit {
    pub cell: u32,
    pub cap: Vec<CutPoint>,
    pub cap_area_m2: f64,
    pub positive: PieceMoments,
    pub negative: PieceMoments,
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Key {
    Original(u32),
    Edge([u32; 2]),
}
#[derive(Debug, Clone, Copy)]
struct Vertex {
    key: Key,
    point: [f64; 3],
    bary: [f64; 4],
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a[0] * b[0] + a[1] * b[1] + a[2] * b[2]
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

fn moments(faces: &[Vec<Vertex>]) -> Result<PieceMoments> {
    let mut unique = BTreeMap::new();
    for face in faces {
        for v in face {
            unique.insert(v.key, *v);
        }
    }
    if unique.len() < 4 {
        return Err(Error::Numerical("cut piece vertices"));
    }
    let count = unique.len() as f64;
    let center: [f64; 3] =
        std::array::from_fn(|k| unique.values().map(|v| v.point[k]).sum::<f64>() / count);
    let cb: [f64; 4] =
        std::array::from_fn(|k| unique.values().map(|v| v.bary[k]).sum::<f64>() / count);
    if center.iter().chain(cb.iter()).any(|x| !x.is_finite()) {
        return Err(Error::Numerical("cut piece centroid"));
    }
    let mut volume = 0.;
    let mut weights = [0.; 4];
    for face in faces {
        if face.len() < 3 {
            return Err(Error::Numerical("cut piece face"));
        }
        for j in 1..face.len() - 1 {
            let a = face[0];
            let b = face[j];
            let c = face[j + 1];
            let v = dot(
                sub(a.point, center),
                cross(sub(b.point, center), sub(c.point, center)),
            )
            .abs()
                / 6.;
            if !v.is_finite() || v <= 0. {
                return Err(Error::Numerical("degenerate cut tetrahedron"));
            }
            volume += v;
            for k in 0..4 {
                weights[k] += v * (cb[k] + a.bary[k] + b.bary[k] + c.bary[k]) / 4.;
            }
        }
    }
    if !volume.is_finite() || volume <= 0. || weights.iter().any(|w| !w.is_finite() || *w < 0.) {
        return Err(Error::Numerical("cut piece moments"));
    }
    Ok(PieceMoments {
        volume_m3: volume,
        p1_weights_m3: weights,
    })
}

/// Split a selected crossing cell into its two halfspace moment descriptions.
/// The cap is ordered around the plane normal; its edge IDs are global to the
/// original mesh. Conservation checks are relative to original cell volume.
pub fn split_cell(
    mesh: &TetrahedralMesh,
    cell: u32,
    origin_m: [f64; 3],
    normal: [f64; 3],
    options: SplitOptions,
    cancelled: impl Fn() -> bool,
) -> Result<TetraPlaneSplit> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if origin_m.iter().chain(normal.iter()).any(|x| !x.is_finite())
        || (dot(normal, normal) - 1.).abs() > 1e-12
        || !options.plane_tolerance_m.is_finite()
        || options.plane_tolerance_m <= 0.
        || !options.relative_conservation_tolerance.is_finite()
        || !(1e-14..=1e-6).contains(&options.relative_conservation_tolerance)
    {
        return Err(Error::InvalidInput("tetra plane split parameters"));
    }
    let ids = *mesh
        .cells()
        .get(cell as usize)
        .ok_or(Error::InvalidInput("tetra plane split cell"))?;
    let mut vertices = Vec::with_capacity(4);
    let mut signed = [0.; 4];
    for i in 0..4 {
        let p = mesh.vertices_m()[ids[i] as usize];
        let point = [p.x, p.y, p.z];
        signed[i] = dot(sub(point, origin_m), normal);
        if !signed[i].is_finite() || signed[i].abs() <= options.plane_tolerance_m {
            return Err(Error::InvalidInput("tetra plane touches vertex"));
        }
        let mut bary = [0.; 4];
        bary[i] = 1.;
        vertices.push(Vertex {
            key: Key::Original(ids[i]),
            point,
            bary,
        });
    }
    if !signed.iter().any(|s| *s < 0.) || !signed.iter().any(|s| *s > 0.) {
        return Err(Error::InvalidInput("tetra does not cross plane"));
    }
    let mut cuts = BTreeMap::<[u32; 2], (Vertex, f64)>::new();
    for i in 0..4 {
        for j in i + 1..4 {
            if (signed[i] < 0.) == (signed[j] < 0.) {
                continue;
            }
            // Compute both the fraction and position from the same globally
            // ordered endpoints. Adjacent cells may list an edge in opposite
            // directions; using 1-t there can round differently and produce
            // distinct vertices when their cut pieces are assembled.
            let (lo, hi) = if ids[i] < ids[j] { (i, j) } else { (j, i) };
            let fraction = signed[lo] / (signed[lo] - signed[hi]);
            if !fraction.is_finite() || fraction <= 0. || fraction >= 1. {
                return Err(Error::Numerical("tetra edge cut fraction"));
            }
            let edge = [ids[lo], ids[hi]];
            let point = std::array::from_fn(|k| {
                vertices[lo].point[k] + fraction * (vertices[hi].point[k] - vertices[lo].point[k])
            });
            if point.iter().any(|x| !x.is_finite()) || fraction <= 0. || fraction >= 1. {
                return Err(Error::Numerical("tetra cut point"));
            }
            let mut bary = [0.; 4];
            bary[lo] = 1. - fraction;
            bary[hi] = fraction;
            cuts.insert(
                edge,
                (
                    Vertex {
                        key: Key::Edge(edge),
                        point,
                        bary,
                    },
                    fraction,
                ),
            );
        }
    }
    if !(3..=4).contains(&cuts.len()) {
        return Err(Error::Numerical("tetra cap vertices"));
    }
    let mut cap: Vec<_> = cuts.values().map(|&(v, _)| v).collect();
    let center: [f64; 3] =
        std::array::from_fn(|k| cap.iter().map(|v| v.point[k]).sum::<f64>() / cap.len() as f64);
    let axis_index = (0..3)
        .min_by(|&a, &b| normal[a].abs().total_cmp(&normal[b].abs()))
        .unwrap();
    let mut axis = [0.; 3];
    axis[axis_index] = 1.;
    let mut u = cross(normal, axis);
    let length = dot(u, u).sqrt();
    for x in &mut u {
        *x /= length;
    }
    let v = cross(normal, u);
    cap.sort_by(|a, b| {
        let a = sub(a.point, center);
        let b = sub(b.point, center);
        dot(a, v)
            .atan2(dot(a, u))
            .total_cmp(&dot(b, v).atan2(dot(b, u)))
    });
    let mut cap_area = 0.;
    for i in 1..cap.len() - 1 {
        let a = cross(
            sub(cap[i].point, cap[0].point),
            sub(cap[i + 1].point, cap[0].point),
        );
        cap_area += dot(a, a).sqrt() / 2.;
    }
    if !cap_area.is_finite() || cap_area <= 0. {
        return Err(Error::Numerical("tetra cap area"));
    }
    let mut positive = vec![cap.clone()];
    let mut negative = vec![cap.clone()];
    for face in [[0, 1, 2], [0, 1, 3], [0, 2, 3], [1, 2, 3]] {
        for (want_positive, output) in [(true, &mut positive), (false, &mut negative)] {
            let mut polygon = Vec::with_capacity(4);
            for k in 0..3 {
                let previous = face[(k + 2) % 3];
                let current = face[k];
                let p = (signed[previous] > 0.) == want_positive;
                let c = (signed[current] > 0.) == want_positive;
                if p != c {
                    let edge = if ids[previous] < ids[current] {
                        [ids[previous], ids[current]]
                    } else {
                        [ids[current], ids[previous]]
                    };
                    polygon.push(
                        cuts.get(&edge)
                            .ok_or(Error::Numerical("missing cut edge"))?
                            .0,
                    );
                }
                if c {
                    polygon.push(vertices[current]);
                }
            }
            if polygon.len() >= 3 {
                output.push(polygon);
            }
        }
    }
    let positive = moments(&positive)?;
    let negative = moments(&negative)?;
    let original = mesh.cell_geometry()[cell as usize].volume_m3();
    let tolerance = original * options.relative_conservation_tolerance;
    if !tolerance.is_finite()
        || tolerance <= 0.
        || (positive.volume_m3 + negative.volume_m3 - original).abs() > tolerance
        || (0..4).any(|i| {
            (positive.p1_weights_m3[i] + negative.p1_weights_m3[i] - original / 4.).abs()
                > tolerance
        })
    {
        return Err(Error::Numerical("tetra cut conservation"));
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    let cap = cap
        .iter()
        .map(|v| {
            let Key::Edge(edge) = v.key else {
                unreachable!()
            };
            CutPoint {
                edge,
                fraction: cuts[&edge].1,
                position_m: v.point,
            }
        })
        .collect();
    Ok(TetraPlaneSplit {
        cell,
        cap,
        cap_area_m2: cap_area,
        positive,
        negative,
    })
}
