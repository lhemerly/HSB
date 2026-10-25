#[path = "graft.rs"]
pub mod graft_fixture;
use hemo_core::{Length, uom::si::length::meter};
use hemo_geom::{centerline::*, surface_ops::*, *};
use hemo_intervene::{graft::*, resection::*};
pub fn fixture(copies: usize) -> ResectionGeometry {
    let (surface, graph, _) = graft_fixture::fixture();
    let mut vertices = Vec::new();
    let mut faces = Vec::new();
    let mut nodes = Vec::new();
    let mut branches = Vec::new();
    for i in 0..copies {
        let offset = Vector3::new(i as f64 * 0.012, 0.0, 0.0);
        let v = vertices.len() as u32;
        let n = nodes.len();
        vertices.extend(surface.mesh().vertices().iter().map(|p| p + offset));
        faces.extend(surface.mesh().triangles().iter().map(|t| t.map(|i| i + v)));
        nodes.extend(graph.nodes().iter().map(|p| CenterlineNode {
            position_m: p.position_m + offset,
            radius_m: p.radius_m,
        }));
        branches.push(Branch {
            id: 7 + i as u32,
            nodes: vec![n, n + 1],
        });
    }
    construct_resection(
        &HalfEdgeMesh::new(TriangleMesh::new(vertices, faces).unwrap()).unwrap(),
        &CenterlineGraph::new(nodes, branches).unwrap(),
        &[
            ClipPlane::new(Point3::new(0.0, 0.0, 0.031), Vector3::z()).unwrap(),
            ClipPlane::new(Point3::new(0.0, 0.0, 0.0315), Vector3::new(0.0, 1.0, 1.0)).unwrap(),
        ],
        Default::default(),
    )
    .unwrap()
}
pub fn plan(graph: &CenterlineGraph, cross: bool) -> BypassPlan {
    let proximal = LandingSite {
        branch_id: 7,
        normalized_s: if cross { 0.413 } else { 0.25 },
    };
    let distal = LandingSite {
        branch_id: if cross { 8 } else { 7 },
        normalized_s: if cross { 0.587 } else { 0.75 },
    };
    let a = graph
        .sample(proximal.branch_id, proximal.normalized_s)
        .unwrap()
        .position_m;
    let b = graph
        .sample(distal.branch_id, distal.normalized_s)
        .unwrap()
        .position_m;
    let control_points_m = if cross {
        [
            a + Vector3::new(0.004, 0.004, 0.0),
            b + Vector3::new(-0.004, 0.004, 0.0),
        ]
    } else {
        [
            a + Vector3::new(0.0, -0.012, 0.0),
            b + Vector3::new(0.0, -0.012, 0.0),
        ]
    };
    BypassPlan {
        proximal,
        distal,
        control_points_m,
        lumen_radius: Length::new::<meter>(0.0006),
    }
}
