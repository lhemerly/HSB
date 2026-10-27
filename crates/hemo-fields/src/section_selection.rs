//! Select tetrahedra whose plane polygons lie entirely inside a disk.
//! Ambiguous plane/rim cases are rejected instead of silently clipped.
use hemo_core::{Error, Result};
use hemo_geom::volume::TetrahedralMesh;

use super::dot;

#[derive(Debug, Clone, Copy)]
pub struct DiskSelectionLimits {
    pub maximum_scanned_cells: usize,
    pub maximum_selected_cells: usize,
}

impl Default for DiskSelectionLimits {
    fn default() -> Self {
        Self {
            maximum_scanned_cells: 5_000_000,
            maximum_selected_cells: 100_000,
        }
    }
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [a[0] - b[0], a[1] - b[1], a[2] - b[2]]
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn check(cancelled: &impl Fn() -> bool) -> Result<()> {
    if cancelled() {
        Err(Error::Cancelled)
    } else {
        Ok(())
    }
}

/// Select whole section polygons within the disk, in ascending mesh cell order.
/// The two tolerances are in metres; candidates closer than either tolerance
/// to the plane's vertices or the rim are rejected. No partial disk clipping,
/// connectedness, anatomical meaning or nonintersection is established.
pub fn select_disk_cells(
    mesh: &TetrahedralMesh,
    origin_m: [f64; 3],
    normal: [f64; 3],
    radius_m: f64,
    tolerance_m: f64,
    limits: DiskSelectionLimits,
    cancelled: impl Fn() -> bool,
) -> Result<Vec<u32>> {
    check(&cancelled)?;
    if limits.maximum_scanned_cells == 0
        || limits.maximum_selected_cells == 0
        || origin_m.iter().chain(normal.iter()).any(|x| !x.is_finite())
        || (dot(normal, normal) - 1.0).abs() > 1e-12
        || !radius_m.is_finite()
        || !tolerance_m.is_finite()
        || tolerance_m <= 0.0
        || radius_m <= tolerance_m
        || !(radius_m + tolerance_m).is_finite()
    {
        return Err(Error::InvalidInput("section disk parameters"));
    }
    if mesh.cells().len() > limits.maximum_scanned_cells || mesh.cells().len() > u32::MAX as usize {
        return Err(Error::ResourceLimit("section disk scan"));
    }
    let axis_index = (0..3)
        .min_by(|&a, &b| normal[a].abs().total_cmp(&normal[b].abs()))
        .unwrap();
    let mut axis = [0.0; 3];
    axis[axis_index] = 1.0;
    let mut u = cross(normal, axis);
    let un = dot(u, u).sqrt();
    for x in &mut u {
        *x /= un;
    }
    let v = cross(normal, u);
    let mut selected = Vec::new();
    for (index, ids) in mesh.cells().iter().enumerate() {
        if index % 4096 == 0 {
            check(&cancelled)?;
        }
        let mut p = [[0.; 3]; 4];
        let mut s = [0.; 4];
        let mut xy = [[0.; 2]; 4];
        for i in 0..4 {
            let x = mesh.vertices_m()[ids[i] as usize];
            p[i] = [x.x, x.y, x.z];
            let d = sub(p[i], origin_m);
            s[i] = dot(d, normal);
            xy[i] = [dot(d, u), dot(d, v)];
            if !s[i].is_finite() || xy[i].iter().any(|x| !x.is_finite()) {
                return Err(Error::Numerical("section disk geometry"));
            }
        }
        let near = s.iter().any(|x| x.abs() <= tolerance_m);
        if near {
            let mut nearest = [0.; 2];
            for k in 0..2 {
                let min = xy.iter().map(|x| x[k]).fold(f64::INFINITY, f64::min);
                let max = xy.iter().map(|x| x[k]).fold(f64::NEG_INFINITY, f64::max);
                nearest[k] = if min > 0.0 {
                    min
                } else if max < 0.0 {
                    -max
                } else {
                    0.0
                };
            }
            if nearest[0].hypot(nearest[1]) <= radius_m + tolerance_m {
                return Err(Error::InvalidInput(
                    "disk section plane touches a cell vertex",
                ));
            }
            continue;
        }
        if !s.iter().any(|x| *x < 0.0) || !s.iter().any(|x| *x > 0.0) {
            continue;
        }
        let mut poly = Vec::with_capacity(4);
        for i in 0..4 {
            for j in i + 1..4 {
                if (s[i] < 0.0) == (s[j] < 0.0) {
                    continue;
                }
                let t = s[i] / (s[i] - s[j]);
                if !t.is_finite() || t <= 0.0 || t >= 1.0 {
                    return Err(Error::Numerical("section disk intersection"));
                }
                let q = [
                    xy[i][0] + t * (xy[j][0] - xy[i][0]),
                    xy[i][1] + t * (xy[j][1] - xy[i][1]),
                ];
                if q.iter().any(|x| !x.is_finite()) {
                    return Err(Error::Numerical("section disk projection"));
                }
                poly.push(q);
            }
        }
        if !(3..=4).contains(&poly.len()) {
            return Err(Error::Numerical("section disk polygon"));
        }
        let centroid = [
            poly.iter().map(|p| p[0]).sum::<f64>() / poly.len() as f64,
            poly.iter().map(|p| p[1]).sum::<f64>() / poly.len() as f64,
        ];
        if centroid.iter().any(|x| !x.is_finite()) {
            return Err(Error::Numerical("section disk centroid"));
        }
        poly.sort_by(|a, b| {
            (a[1] - centroid[1])
                .atan2(a[0] - centroid[0])
                .total_cmp(&(b[1] - centroid[1]).atan2(b[0] - centroid[0]))
        });
        let max = poly
            .iter()
            .map(|p| p[0].hypot(p[1]))
            .fold(0.0_f64, f64::max);
        if !max.is_finite() {
            return Err(Error::Numerical("section disk radius"));
        }
        if max < radius_m - tolerance_m {
            if selected.len() >= limits.maximum_selected_cells {
                return Err(Error::ResourceLimit("section disk selection"));
            }
            selected.push(index as u32);
            continue;
        }
        let mut nearest = f64::INFINITY;
        let mut positive = false;
        let mut negative = false;
        for i in 0..poly.len() {
            let a = poly[i];
            let b = poly[(i + 1) % poly.len()];
            let d = [b[0] - a[0], b[1] - a[1]];
            let length2 = d[0] * d[0] + d[1] * d[1];
            if !length2.is_finite() || length2 <= 0.0 {
                return Err(Error::Numerical("section disk edge"));
            }
            let t = (-(a[0] * d[0] + a[1] * d[1]) / length2).clamp(0.0, 1.0);
            let dist = (a[0] + t * d[0]).hypot(a[1] + t * d[1]);
            let orientation = a[0] * b[1] - a[1] * b[0];
            if !dist.is_finite() || !orientation.is_finite() {
                return Err(Error::Numerical("section disk range"));
            }
            nearest = nearest.min(dist);
            positive |= orientation > 0.0;
            negative |= orientation < 0.0;
        }
        let contains_center = !(positive && negative);
        if contains_center || nearest <= radius_m + tolerance_m {
            return Err(Error::InvalidInput("section polygon intersects disk rim"));
        }
    }
    check(&cancelled)?;
    Ok(selected)
}
