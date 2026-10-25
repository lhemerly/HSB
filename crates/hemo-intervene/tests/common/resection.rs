use hemo_geom::{
    HalfEdgeMesh, Point3, TriangleMesh,
    centerline::{Branch, CenterlineGraph, CenterlineNode},
};
pub fn fixture() -> (HalfEdgeMesh, CenterlineGraph) {
    let points = vec![
        [-0.001, -0.001, 0.0],
        [0.001, -0.001, 0.0],
        [0.001, 0.001, 0.0],
        [-0.001, 0.001, 0.0],
        [-0.001, -0.001, 0.04],
        [0.001, -0.001, 0.04],
        [0.001, 0.001, 0.04],
        [-0.001, 0.001, 0.04],
    ];
    let surface = HalfEdgeMesh::new(
        TriangleMesh::new(
            points.into_iter().map(Point3::from).collect(),
            vec![
                [0, 1, 5],
                [0, 5, 4],
                [3, 7, 6],
                [3, 6, 2],
                [0, 4, 7],
                [0, 7, 3],
                [1, 2, 6],
                [1, 6, 5],
            ],
        )
        .unwrap(),
    )
    .unwrap();
    let graph = CenterlineGraph::new(
        (0..5)
            .map(|i| CenterlineNode {
                position_m: Point3::new(0.0, 0.0, 0.01 * i as f64),
                radius_m: 0.001,
            })
            .collect(),
        vec![Branch {
            id: 7,
            nodes: (0..5).collect(),
        }],
    )
    .unwrap();
    (surface, graph)
}
