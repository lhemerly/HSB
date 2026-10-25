use hemo_geom::{centerline::*, extraction::*, *};

fn torus() -> (HalfEdgeMesh, CenterlineGraph) {
    let (around, sides) = (32, 12);
    let mut points = Vec::new();
    let mut faces = Vec::new();
    for i in 0..around {
        let theta = std::f64::consts::TAU * i as f64 / around as f64;
        for j in 0..sides {
            let phi = std::f64::consts::TAU * j as f64 / sides as f64;
            let r = 0.008 + 0.001 * phi.cos();
            points.push(Point3::new(
                r * theta.cos(),
                r * theta.sin(),
                0.001 * phi.sin(),
            ));
            let a = (i * sides + j) as u32;
            let b = (((i + 1) % around) * sides + j) as u32;
            let c = (((i + 1) % around) * sides + (j + 1) % sides) as u32;
            let d = (i * sides + (j + 1) % sides) as u32;
            faces.extend([[a, b, c], [a, c, d]]);
        }
    }
    let surface = HalfEdgeMesh::new(TriangleMesh::new(points, faces).unwrap()).unwrap();
    let nodes = (0..around)
        .map(|i| {
            let theta = std::f64::consts::TAU * i as f64 / around as f64;
            // Deliberately off-center guide samples. Junctions stay at the actual
            // torus axis; the rebuilt paths must improve the interior positions.
            CenterlineNode {
                position_m: Point3::new(
                    0.008 * theta.cos(),
                    0.008 * theta.sin(),
                    if i % 8 == 0 { 0.0 } else { 0.0002 },
                ),
                radius_m: 0.0001,
            }
        })
        .collect();
    let branches = (0..4)
        .map(|i| Branch {
            id: 10 + i as u32,
            nodes: (i * 8..=i * 8 + 8).map(|j| j % around).collect(),
        })
        .collect();
    (surface, CenterlineGraph::new(nodes, branches).unwrap())
}
#[test]
fn guided_voronoi_refresh_preserves_a_cycle_and_recovers_off_center_samples() {
    let (surface, reference) = torus();
    let result = VoronoiCenterlines
        .refresh_topology(&surface, &reference, Default::default(), Default::default())
        .unwrap();
    assert_eq!(result.graph.branches().len(), 4);
    assert_eq!(result.junctions.len(), 4);
    assert!(result.diagnostics.extraction.delaunay_tetrahedra > 0);
    assert!(result.diagnostics.extraction.voronoi_edges > 0);
    let count = result
        .graph
        .branches()
        .iter()
        .map(|b| b.nodes.len() - 1)
        .sum::<usize>();
    assert_eq!(count + 1 - result.graph.nodes().len(), 1);
    for old in reference.branches() {
        let new = result
            .graph
            .branches()
            .iter()
            .find(|b| b.id == old.id)
            .unwrap();
        assert_eq!(new.nodes[0], result.junctions[&old.nodes[0]]);
        assert_eq!(
            new.nodes.last().unwrap(),
            &result.junctions[old.nodes.last().unwrap()]
        );
        assert_eq!(
            result.graph.nodes()[new.nodes[0]].position_m,
            reference.nodes()[old.nodes[0]].position_m
        );
    }
    assert!(
        result
            .graph
            .nodes()
            .iter()
            .all(|n| n.position_m.z.abs() < 1e-8)
    );
    assert!(result.graph.nodes().iter().all(|n| n.radius_m > 0.0008));
    assert!(result.diagnostics.maximum_sample_deviation_m > 0.0001);
    // Stable branch IDs/order and exact geometric results despite input order.
    let mut branches = reference.branches().to_vec();
    branches.reverse();
    let reordered = CenterlineGraph::new(reference.nodes().to_vec(), branches).unwrap();
    let repeat = VoronoiCenterlines
        .refresh_topology(&surface, &reordered, Default::default(), Default::default())
        .unwrap();
    assert_eq!(result.graph.nodes().len(), repeat.graph.nodes().len());
    for (a, b) in result.graph.nodes().iter().zip(repeat.graph.nodes()) {
        assert_eq!(a.position_m, b.position_m);
        assert_eq!(a.radius_m, b.radius_m);
    }
}
#[test]
fn refresh_rejects_unrecoverable_guides_and_respects_work_limits() {
    let (surface, reference) = torus();
    for options in [
        TopologyRefreshOptions {
            maximum_branches: 3,
            ..Default::default()
        },
        TopologyRefreshOptions {
            maximum_projection_work: 1,
            ..Default::default()
        },
        TopologyRefreshOptions {
            maximum_search_work: 1,
            ..Default::default()
        },
        TopologyRefreshOptions {
            maximum_embedding_work: 1,
            ..Default::default()
        },
        TopologyRefreshOptions {
            maximum_deviation_m: 1e-8,
            ..Default::default()
        },
    ] {
        assert!(
            VoronoiCenterlines
                .refresh_topology(&surface, &reference, Default::default(), options)
                .is_err()
        );
    }
    let mut nodes = reference.nodes().to_vec();
    nodes[0].position_m = Point3::origin();
    let impossible = CenterlineGraph::new(nodes, reference.branches().to_vec()).unwrap();
    assert!(
        VoronoiCenterlines
            .refresh_topology(
                &surface,
                &impossible,
                Default::default(),
                Default::default()
            )
            .is_err()
    );
}
