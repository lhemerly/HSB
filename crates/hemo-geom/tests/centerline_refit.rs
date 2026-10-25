use hemo_core::Error;
use hemo_geom::{centerline::*, centerline_refit::*, csg::*, *};
#[path = "common/solids.rs"]
mod solids;
fn graph(points: &[[f64; 3]]) -> CenterlineGraph {
    CenterlineGraph::new(
        points
            .iter()
            .map(|p| CenterlineNode {
                position_m: Point3::from(*p),
                radius_m: 0.01,
            })
            .collect(),
        vec![Branch {
            id: 5,
            nodes: (0..points.len()).collect(),
        }],
    )
    .unwrap()
}
fn open_box() -> HalfEdgeMesh {
    let closed = solids::cube(
        Point3::new(-0.001, -0.001, 0.0),
        Point3::new(0.001, 0.001, 0.04),
    );
    HalfEdgeMesh::new(
        TriangleMesh::new(
            closed.mesh().vertices().to_vec(),
            closed.mesh().triangles()[4..].to_vec(),
        )
        .unwrap(),
    )
    .unwrap()
}
#[test]
fn measures_actual_clearance_without_moving_graph_or_consuming_ports() {
    let surface = open_box();
    let source = graph(&[[0.0, 0.0, 0.0], [0.0, 0.0, 0.02], [0.0, 0.0, 0.04]]);
    let result = refit_clearances(&surface, &source, Default::default()).unwrap();
    assert_eq!(result.diagnostics.nodes, 3);
    assert_eq!(result.diagnostics.segments, 2);
    assert!(result.diagnostics.queries > 9);
    for (a, b) in source.nodes().iter().zip(result.graph.nodes()) {
        assert_eq!(a.position_m, b.position_m);
        assert!((b.radius_m - 0.001).abs() < 1e-15);
        assert_eq!(a.radius_m, 0.01);
    }
    assert_eq!(result.graph.branches()[0].nodes, source.branches()[0].nodes);
    let internal_cap = graph(&[[0.0, 0.0, 0.01], [0.0, 0.0, 0.0], [0.0, 0.0, 0.02]]);
    assert!(refit_clearances(&surface, &internal_cap, Default::default()).is_err());
}
#[test]
fn rejects_a_segment_leaving_and_reentering_the_lumen_and_query_exhaustion() {
    let a = solids::cube(
        Point3::new(-0.008, -0.001, -0.001),
        Point3::new(0.001, 0.001, 0.001),
    );
    let b = solids::cube(
        Point3::new(-0.001, -0.001, -0.001),
        Point3::new(0.001, 0.008, 0.001),
    );
    let union = Boolmesh
        .compute(&a, &b, BooleanOperation::Union, Default::default())
        .unwrap()
        .surface
        .unwrap();
    let crossing = graph(&[[-0.006, 0.0, 0.0], [0.0, 0.006, 0.0]]);
    assert!(matches!(
        refit_clearances(&union, &crossing, Default::default()),
        Err(Error::InvalidInput(
            "centerline segment crosses lumen boundary"
        ))
    ));
    let straight = graph(&[[0.0, 0.0, 0.0], [0.0, 0.0, 0.04]]);
    assert!(matches!(
        refit_clearances(
            &open_box(),
            &straight,
            RefitOptions {
                maximum_queries: 1,
                ..Default::default()
            }
        ),
        Err(Error::ResourceLimit(_))
    ));
}
#[test]
fn certifies_whole_segments_instead_of_only_wide_endpoint_samples() {
    let mut vertices = Vec::new();
    let mut triangles = Vec::new();
    let around = 12;
    for (j, radius) in [0.002, 0.0003, 0.002].into_iter().enumerate() {
        for i in 0..around {
            let angle = std::f64::consts::TAU * i as f64 / around as f64;
            vertices.push(Point3::new(
                radius * angle.cos(),
                radius * angle.sin(),
                j as f64 * 0.02,
            ));
            if j < 2 {
                let a = (j * around + i) as u32;
                let b = (j * around + (i + 1) % around) as u32;
                triangles.extend([
                    [a, b, b + around as u32],
                    [a, b + around as u32, a + around as u32],
                ]);
            }
        }
    }
    let surface = HalfEdgeMesh::new(TriangleMesh::new(vertices, triangles).unwrap()).unwrap();
    let sparse = graph(&[[0.0, 0.0, 0.0], [0.0, 0.0, 0.04]]);
    assert!(matches!(
        refit_clearances(
            &surface,
            &sparse,
            RefitOptions {
                minimum_radius_m: 0.0005,
                ..Default::default()
            }
        ),
        Err(Error::InvalidInput(
            "centerline segment lacks wall clearance"
        ))
    ));
}
