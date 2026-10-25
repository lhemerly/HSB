use hemo_core::{Length, uom::si::length::meter};
use hemo_geom::{
    centerline::{Branch, CenterlineGraph, CenterlineNode},
    *,
};
use hemo_intervene::graft::*;
pub fn fixture() -> (HalfEdgeMesh, CenterlineGraph, BypassPlan) {
    let n = 24;
    let rings = 17;
    let points = (0..rings)
        .flat_map(|j| {
            (0..n).map(move |i| {
                let angle = std::f64::consts::TAU * i as f64 / n as f64;
                Point3::new(
                    0.002 * angle.cos(),
                    0.002 * angle.sin(),
                    0.04 * j as f64 / (rings - 1) as f64,
                )
            })
        })
        .collect();
    let mut triangles = Vec::new();
    for j in 0..rings - 1 {
        for i in 0..n {
            let a = (j * n + i) as u32;
            let b = (j * n + (i + 1) % n) as u32;
            triangles.extend([[a, b, b + n as u32], [a, b + n as u32, a + n as u32]]);
        }
    }
    let host = HalfEdgeMesh::new(TriangleMesh::new(points, triangles).unwrap()).unwrap();
    let graph = CenterlineGraph::new(
        vec![
            CenterlineNode {
                position_m: Point3::origin(),
                radius_m: 0.002,
            },
            CenterlineNode {
                position_m: Point3::new(0., 0., 0.04),
                radius_m: 0.002,
            },
        ],
        vec![Branch {
            id: 7,
            nodes: vec![0, 1],
        }],
    )
    .unwrap();
    let plan = BypassPlan {
        proximal: LandingSite {
            branch_id: 7,
            normalized_s: 0.25,
        },
        distal: LandingSite {
            branch_id: 7,
            normalized_s: 0.75,
        },
        control_points_m: [Point3::new(0.012, 0., 0.01), Point3::new(0.012, 0., 0.03)],
        lumen_radius: Length::new::<meter>(0.0006),
    };
    (host, graph, plan)
}
