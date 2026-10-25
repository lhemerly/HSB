use hemo_geom::{centerline::*, *};

fn tetra(offset: Vector3<f64>) -> TriangleMesh {
    TriangleMesh::new(
        vec![
            Point3::new(0.0, 0.0, 0.0) + offset,
            Point3::new(1.0, 0.0, 0.0) + offset,
            Point3::new(0.0, 1.0, 0.0) + offset,
            Point3::new(0.0, 0.0, 1.0) + offset,
        ],
        vec![[0, 2, 1], [0, 1, 3], [0, 3, 2], [1, 2, 3]],
    )
    .unwrap()
}

#[test]
fn half_edges_close_and_volume_is_translation_invariant() {
    for offset in [Vector3::zeros(), Vector3::new(123.0, -456.0, 789.0)] {
        let mesh = HalfEdgeMesh::new(tetra(offset)).unwrap();
        assert!(mesh.is_closed());
        assert!((mesh.signed_volume_m3().unwrap() - 1.0 / 6.0).abs() < 1e-12);
        for (i, edge) in mesh.half_edges().iter().enumerate() {
            let twin = edge.twin.unwrap();
            assert_eq!(mesh.half_edges()[twin].twin, Some(i));
            assert_eq!(
                mesh.half_edges()[mesh.half_edges()[twin].next].origin,
                edge.origin
            );
        }
    }
}

#[test]
fn open_boundary_and_inconsistent_winding_are_detected() {
    let source = tetra(Vector3::zeros());
    let open =
        TriangleMesh::new(source.vertices().to_vec(), source.triangles()[..3].to_vec()).unwrap();
    let topology = HalfEdgeMesh::new(open).unwrap();
    assert_eq!(topology.boundary_loops().len(), 1);
    assert_eq!(topology.boundary_loops()[0].len(), 3);
    assert!(topology.signed_volume_m3().is_err());
    let mut faces = source.triangles().to_vec();
    faces[0].swap(0, 1);
    assert!(
        HalfEdgeMesh::new(TriangleMesh::new(source.vertices().to_vec(), faces).unwrap()).is_err()
    );
}

#[test]
fn rejects_bowtie_vertex_and_degenerate_faces() {
    let mesh = TriangleMesh::new(
        vec![
            Point3::origin(),
            Point3::new(1.0, 0.0, 0.0),
            Point3::new(0.0, 1.0, 0.0),
            Point3::new(-1.0, 0.0, 0.0),
            Point3::new(0.0, -1.0, 0.0),
        ],
        vec![[0, 1, 2], [0, 3, 4]],
    )
    .unwrap();
    assert!(HalfEdgeMesh::new(mesh).is_err());
    assert!(
        TriangleMesh::new(
            vec![
                Point3::origin(),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(2.0, 0.0, 0.0)
            ],
            vec![[0, 1, 2]]
        )
        .is_err()
    );
}

#[test]
fn bvh_nearest_ray_and_inside_queries_agree_with_analytic_tetrahedron() {
    let topology = HalfEdgeMesh::new(tetra(Vector3::zeros())).unwrap();
    let index = SurfaceIndex::new(topology.mesh());
    let nearest = index.closest_point(Point3::new(0.2, 0.2, -0.4)).unwrap();
    assert!((nearest.point - Point3::new(0.2, 0.2, 0.0)).norm() < 1e-12);
    assert!((nearest.distance_m - 0.4).abs() < 1e-12);
    assert!(
        index
            .contains(&topology, Point3::new(0.1, 0.1, 0.1))
            .unwrap()
    );
    assert!(
        !index
            .contains(&topology, Point3::new(1.0, 1.0, 1.0))
            .unwrap()
    );
    let hits = index
        .ray_distances(Point3::new(0.2, 0.2, -1.0), Vector3::z())
        .unwrap();
    assert_eq!(hits.len(), 2);
    assert!((hits[0] - 1.0).abs() < 1e-12);
    assert!((hits[1] - 1.6).abs() < 1e-12);
}

#[test]
fn arc_length_sampling_uses_distance_and_frames_remain_orthonormal() {
    let graph = CenterlineGraph::new(
        vec![
            CenterlineNode {
                position_m: Point3::new(0.0, 0.0, 0.0),
                radius_m: 0.001,
            },
            CenterlineNode {
                position_m: Point3::new(0.0, 0.0, 0.01),
                radius_m: 0.002,
            },
            CenterlineNode {
                position_m: Point3::new(0.0, 0.0, 0.04),
                radius_m: 0.005,
            },
        ],
        vec![Branch {
            id: 8,
            nodes: vec![0, 1, 2],
        }],
    )
    .unwrap();
    let middle = graph.sample(8, 0.5).unwrap();
    assert!((middle.position_m.z - 0.02).abs() < 1e-12);
    assert!((middle.radius_m - 0.003).abs() < 1e-12);
    for frame in graph.frames(8).unwrap() {
        assert!((frame.tangent.norm() - 1.0).abs() < 1e-12);
        assert!((frame.normal.norm() - 1.0).abs() < 1e-12);
        assert!((frame.binormal.norm() - 1.0).abs() < 1e-12);
        assert!(frame.tangent.dot(&frame.normal).abs() < 1e-12);
        assert_eq!(frame.curvature_per_m, 0.0);
    }
    assert!(graph.sample(8, 1.1).is_err());
}

#[test]
fn branch_junctions_are_explicit() {
    let nodes = [
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.0, 0.0, 1.0),
        Point3::new(1.0, 0.0, 2.0),
        Point3::new(-1.0, 0.0, 2.0),
    ]
    .into_iter()
    .map(|position_m| CenterlineNode {
        position_m,
        radius_m: 0.001,
    })
    .collect();
    let graph = CenterlineGraph::new(
        nodes,
        vec![
            Branch {
                id: 1,
                nodes: vec![0, 1],
            },
            Branch {
                id: 2,
                nodes: vec![1, 2],
            },
            Branch {
                id: 3,
                nodes: vec![1, 3],
            },
        ],
    )
    .unwrap();
    assert_eq!(graph.bifurcations(), vec![1]);
}

#[test]
fn bvh_internal_nodes_match_planar_distance_and_rays() {
    let mut vertices = Vec::new();
    for y in 0..11 {
        for x in 0..11 {
            vertices.push(Point3::new(x as f64 / 10.0, y as f64 / 10.0, 0.0));
        }
    }
    let mut faces = Vec::new();
    for y in 0..10 {
        for x in 0..10 {
            let a = 11 * y + x;
            faces.extend([[a, a + 1, a + 12], [a, a + 12, a + 11]]);
        }
    }
    let mesh = TriangleMesh::new(vertices, faces).unwrap();
    let index = SurfaceIndex::new(&mesh);
    for i in 0..30 {
        let x = (i as f64 * 0.173).fract();
        let y = (i as f64 * 0.269).fract();
        let nearest = index.closest_point(Point3::new(x, y, 0.123)).unwrap();
        assert!((nearest.distance_m - 0.123).abs() < 1e-12);
        let hits = index
            .ray_distances(Point3::new(x, y, 0.123), -Vector3::z())
            .unwrap();
        assert_eq!(hits.len(), 1);
        assert!((hits[0] - 0.123).abs() < 1e-12);
    }
}

#[test]
fn curved_centerline_frames_recover_circular_curvature() {
    let nodes = (0..31)
        .map(|i| {
            let angle = i as f64 * 0.03;
            CenterlineNode {
                position_m: Point3::new(0.02 * angle.cos(), 0.02 * angle.sin(), 0.0),
                radius_m: 0.001,
            }
        })
        .collect();
    let graph = CenterlineGraph::new(
        nodes,
        vec![Branch {
            id: 0,
            nodes: (0..31).collect(),
        }],
    )
    .unwrap();
    for frame in &graph.frames(0).unwrap()[2..29] {
        assert!((frame.curvature_per_m / 50.0 - 1.0).abs() < 0.001);
        assert!((frame.tangent.cross(&frame.normal) - frame.binormal).norm() < 1e-12);
        assert!(frame.tangent.dot(&frame.normal).abs() < 1e-12);
    }
}
