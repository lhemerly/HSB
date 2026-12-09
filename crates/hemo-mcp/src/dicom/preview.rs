//! Voxel-cell exterior faces on the exact source affine. Each label has its own
//! primitive, including opposing faces at shared tissue interfaces. These are
//! editable preview surfaces, not a conforming solid mechanics boundary.
use super::{Diagnostic, canceled};
use hemo_io::dicom_workflow::{RegisteredLabels, SeriesGrid};
use serde_json::{Value, json};
use std::collections::{BTreeMap, HashMap};
use std::sync::atomic::AtomicBool;

const MAX_QUADS: usize = 700_000;
pub(super) const MAX_GLB_BYTES: usize = MAX_QUADS * (4 * 12 + 6 * 4) + 2_000_000;

#[derive(Default)]
struct Surface {
    vertices: HashMap<[usize; 3], u32>,
    positions: Vec<[f32; 3]>,
    indices: Vec<u32>,
}

impl Surface {
    fn vertex(&mut self, grid: &SeriesGrid, corner: [usize; 3]) -> u32 {
        *self.vertices.entry(corner).or_insert_with(|| {
            let mut point = grid.origin_m;
            // Image origin is the centre of voxel (0,0,0).
            for (index, axis) in corner.iter().zip(&grid.axes_m) {
                for (coord, direction) in point.iter_mut().zip(axis) {
                    *coord += (*index as f64 - 0.5) * direction;
                }
            }
            let id = self.positions.len() as u32;
            self.positions
                .push([point[0] as f32, point[2] as f32, -point[1] as f32]);
            id
        })
    }

    fn face(&mut self, grid: &SeriesGrid, voxel: [usize; 3], normal: usize, positive: bool) {
        let mut p = voxel;
        p[normal] += usize::from(positive);
        let u = (normal + 1) % 3;
        let v = (normal + 2) % 3;
        let a = self.vertex(grid, p);
        p[u] += 1;
        let b = self.vertex(grid, p);
        p[v] += 1;
        let c = self.vertex(grid, p);
        p[u] -= 1;
        let d = self.vertex(grid, p);
        let triangles = if positive {
            [a, b, c, a, c, d]
        } else {
            [a, c, b, a, d, c]
        };
        self.indices.extend_from_slice(&triangles);
    }
}

pub(super) fn build(
    grid: &SeriesGrid,
    labels: &RegisteredLabels,
    provenance: Value,
    stop: &AtomicBool,
) -> Result<Vec<u8>, Diagnostic> {
    let dims = grid.dimensions;
    let steps = [1, dims[0], dims[0] * dims[1]];
    let mut surfaces = BTreeMap::<u8, Surface>::new();
    let mut quads = 0;
    for (z, slice) in labels.voxels.chunks_exact(steps[2]).enumerate() {
        canceled(stop)?;
        for (offset, &label) in slice.iter().enumerate() {
            if label == 0 {
                continue;
            }
            let voxel = [offset % dims[0], offset / dims[0], z];
            let i = z * steps[2] + offset;
            for axis in 0..3 {
                let neighbors = [
                    voxel[axis] == 0 || labels.voxels[i - steps[axis]] != label,
                    voxel[axis] + 1 == dims[axis] || labels.voxels[i + steps[axis]] != label,
                ];
                for (positive, visible) in neighbors.into_iter().enumerate() {
                    if visible {
                        quads += 1;
                        if quads > MAX_QUADS {
                            return Err(Diagnostic::new(
                                "resource_limit",
                                "Preview exceeds the 700,000 voxel-face limit",
                            ));
                        }
                        surfaces
                            .entry(label)
                            .or_default()
                            .face(grid, voxel, axis, positive == 1);
                    }
                }
            }
        }
    }
    if surfaces.is_empty() {
        return Err(Diagnostic::new(
            "empty_labels",
            "No foreground voxels in the label map",
        ));
    }
    let mut bin = Vec::new();
    let (mut views, mut accessors, mut meshes, mut nodes, mut materials) =
        (vec![], vec![], vec![], vec![], vec![]);
    let colors = [
        [0.77, 0.28, 0.22],
        [0.79, 0.55, 0.44],
        [0.57, 0.18, 0.28],
        [0.39, 0.57, 0.77],
        [0.22, 0.40, 0.64],
    ];
    for (label, surface) in surfaces {
        canceled(stop)?;
        let name = labels.labels.get(&label).ok_or_else(|| {
            Diagnostic::new("undeclared_label", "Voxel label has no declared name")
        })?;
        let n = meshes.len();
        let offset = bin.len();
        let mut min = [f32::INFINITY; 3];
        let mut max = [f32::NEG_INFINITY; 3];
        for point in &surface.positions {
            for (axis, value) in point.iter().enumerate() {
                min[axis] = min[axis].min(*value);
                max[axis] = max[axis].max(*value);
                bin.extend_from_slice(&value.to_le_bytes());
            }
        }
        views.push(
            json!({"buffer":0,"byteOffset":offset,"byteLength":bin.len()-offset,"target":34962}),
        );
        accessors.push(json!({"bufferView":2*n,"componentType":5126,"count":surface.positions.len(),"type":"VEC3","min":min,"max":max}));
        let offset = bin.len();
        let count = surface.indices.len();
        for index in surface.indices {
            bin.extend_from_slice(&index.to_le_bytes());
        }
        views.push(
            json!({"buffer":0,"byteOffset":offset,"byteLength":bin.len()-offset,"target":34963}),
        );
        accessors
            .push(json!({"bufferView":2*n+1,"componentType":5125,"count":count,"type":"SCALAR"}));
        let [r, g, b] = colors[n % colors.len()];
        materials.push(json!({"name":name,"pbrMetallicRoughness":{"baseColorFactor":[r,g,b,1.0],"metallicFactor":0.0,"roughnessFactor":0.8}}));
        meshes.push(json!({"name":name,"primitives":[{"attributes":{"POSITION":2*n},"indices":2*n+1,"material":n}]}));
        nodes.push(json!({"name":name,"mesh":n,"extras":{"label":label}}));
    }
    let doc = json!({"asset":{"version":"2.0","generator":"HEART DICOM voxel preview","extras":provenance},"scene":0,
        "scenes":[{"nodes":(0..nodes.len()).collect::<Vec<_>>()}],"nodes":nodes,"meshes":meshes,"materials":materials,
        "buffers":[{"byteLength":bin.len()}],"bufferViews":views,"accessors":accessors});
    let mut header = serde_json::to_vec(&doc).expect("serializable JSON");
    header.resize(header.len().next_multiple_of(4), b' ');
    let len = 28 + header.len() + bin.len();
    if len > MAX_GLB_BYTES {
        return Err(Diagnostic::new(
            "resource_limit",
            "Preview GLB exceeds the byte budget",
        ));
    }
    let mut glb = Vec::with_capacity(len);
    glb.extend_from_slice(b"glTF");
    glb.extend_from_slice(&2_u32.to_le_bytes());
    glb.extend_from_slice(&(len as u32).to_le_bytes());
    glb.extend_from_slice(&(header.len() as u32).to_le_bytes());
    glb.extend_from_slice(b"JSON");
    glb.extend(header);
    glb.extend_from_slice(&(bin.len() as u32).to_le_bytes());
    glb.extend_from_slice(b"BIN\0");
    glb.extend(bin);
    Ok(glb)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn adjacent_voxels_share_vertices_and_keep_outward_winding_and_si_scale() {
        let grid = SeriesGrid {
            dimensions: [2, 1, 1],
            origin_m: [0.010, 0.020, -0.030],
            axes_m: [[0., 0.002, 0.], [-0.003, 0., 0.], [0., 0., 0.004]],
            source_sha256: vec![],
            series_uid: "test".into(),
            frame_uid: "test".into(),
        };
        let labels = RegisteredLabels {
            voxels: vec![5, 5],
            labels: BTreeMap::from([(5, "declared tissue".into())]),
            review_status: "reviewed".into(),
            labelmap_sha256: String::new(),
            provenance: String::new(),
        };
        let glb = build(
            &grid,
            &labels,
            json!({"simulation_ready":false}),
            &AtomicBool::new(false),
        )
        .unwrap();
        let len = u32::from_le_bytes(glb[12..16].try_into().unwrap()) as usize;
        let meta: Value = serde_json::from_slice(&glb[20..20 + len]).unwrap();
        assert_eq!(meta["nodes"][0]["name"], "declared tissue");
        assert_eq!(meta["accessors"][0]["count"], 12);
        assert_eq!(meta["accessors"][1]["count"], 60); // 10 exterior quads
        let bin = &glb[28 + len..];
        let offset = meta["bufferViews"][1]["byteOffset"].as_u64().unwrap() as usize;
        let points: Vec<[f64; 3]> = bin[..offset]
            .chunks_exact(12)
            .map(|xyz| {
                std::array::from_fn(|i| {
                    f32::from_le_bytes(xyz[i * 4..i * 4 + 4].try_into().unwrap()) as f64
                })
            })
            .collect();
        let center = [0.010, -0.030, -0.021];
        for t in bin[offset..].chunks_exact(12) {
            let [a, b, c]: [[f64; 3]; 3] = std::array::from_fn(|i| {
                points[u32::from_le_bytes(t[i * 4..i * 4 + 4].try_into().unwrap()) as usize]
            });
            let p: [f64; 3] = std::array::from_fn(|i| b[i] - a[i]);
            let q: [f64; 3] = std::array::from_fn(|i| c[i] - a[i]);
            let dot: f64 = (0..3)
                .map(|i| {
                    (a[i] - center[i])
                        * (p[(i + 1) % 3] * q[(i + 2) % 3] - p[(i + 2) % 3] * q[(i + 1) % 3])
                })
                .sum();
            assert!(dot > 0.0, "triangle faces toward interior");
        }
        for (i, extent) in [0.003, 0.004, 0.004].into_iter().enumerate() {
            assert!(
                (meta["accessors"][0]["max"][i].as_f64().unwrap()
                    - meta["accessors"][0]["min"][i].as_f64().unwrap()
                    - extent)
                    .abs()
                    < 1e-8
            );
        }
    }
}
