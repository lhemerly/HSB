use hemo_core::Error;
use hemo_geom::{
    Point3,
    geodesic::{GraphLimits, QueryLimits, QuotientLimits, VolumeEdgeGraph},
    volume::TetrahedralMesh,
};
use std::cell::Cell;

fn tetra() -> TetrahedralMesh {
    TetrahedralMesh::new(
        vec![
            Point3::origin(),
            Point3::new(1., 0., 0.),
            Point3::new(0., 1., 0.),
            Point3::new(0., 0., 1.),
        ],
        vec![[0, 1, 2, 3]],
        Default::default(),
        || false,
    )
    .unwrap()
}

#[test]
fn exact_tetrahedral_distances_gradients_and_source_order() {
    let mesh = tetra();
    let graph = VolumeEdgeGraph::new(&mesh, Default::default(), || false).unwrap();
    assert_eq!(graph.row_offsets(), &[0, 3, 6, 9, 12]);
    assert_eq!(
        graph.neighbour_vertices(),
        &[1, 2, 3, 0, 2, 3, 0, 1, 3, 0, 1, 2]
    );
    let paths = graph
        .shortest_paths(&[0], Default::default(), || false)
        .unwrap();
    assert_eq!(paths.reachable_vertices(), 4);
    assert_eq!(paths.edge_visits(), 12);
    assert!(paths.maximum_queue_vertices() <= 4);
    for i in 0..4 {
        assert_eq!(
            paths.distance_m(i).unwrap(),
            Some(if i == 0 { 0. } else { 1. })
        );
        assert_eq!(paths.nearest_source(i).unwrap(), Some(0));
        assert_eq!(
            paths.predecessor(i).unwrap(),
            if i == 0 { None } else { Some(0) }
        );
    }
    for gradient in paths.local_gradients(&[0, 1, 2, 3], || false).unwrap() {
        for value in gradient {
            assert!((value - 1.).abs() < 1e-14);
        }
    }
    assert!(paths.distance_m(4).is_err());
    assert!(paths.nearest_source(4).is_err());
    assert!(paths.predecessor(4).is_err());
    let a = graph
        .shortest_paths(&[2, 1], Default::default(), || false)
        .unwrap();
    let b = graph
        .shortest_paths(&[1, 2], Default::default(), || false)
        .unwrap();
    assert_eq!(a.source_vertices(), &[1, 2]);
    for i in 0..4 {
        assert_eq!(a.distance_m(i).unwrap(), b.distance_m(i).unwrap());
        assert_eq!(a.nearest_source(i).unwrap(), b.nearest_source(i).unwrap());
        assert_eq!(a.predecessor(i).unwrap(), b.predecessor(i).unwrap());
    }
    assert_eq!(a.nearest_source(0).unwrap(), Some(1));
    assert_eq!(a.nearest_source(3).unwrap(), Some(1));
    assert_eq!(
        a.quotient_edges(Default::default(), || false).unwrap(),
        vec![[0, 1], [1, 0]]
    );
}

fn grid() -> TetrahedralMesh {
    let mut points = Vec::new();
    for z in 0..4 {
        for y in 0..4 {
            for x in 0..4 {
                let (x, y, z) = (x as f64, y as f64, z as f64);
                points.push(Point3::new(
                    x + 0.03 * y * z,
                    1.2 * y + 0.02 * x * z,
                    0.8 * z + 0.01 * x * y,
                ));
            }
        }
    }
    let index = |p: [u32; 3]| p[0] + 4 * p[1] + 16 * p[2];
    let mut cells = Vec::new();
    for z in 0..3 {
        for y in 0..3 {
            for x in 0..3 {
                for order in [
                    [0, 1, 2],
                    [0, 2, 1],
                    [1, 0, 2],
                    [1, 2, 0],
                    [2, 0, 1],
                    [2, 1, 0],
                ] {
                    let mut p = [x, y, z];
                    let mut ids = [index(p); 4];
                    for (slot, axis) in order.into_iter().enumerate() {
                        p[axis] += 1;
                        ids[slot + 1] = index(p);
                    }
                    cells.push(ids);
                }
            }
        }
    }
    TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap()
}

#[test]
fn grid_paths_match_independent_dense_floyd_warshall_and_certificates() {
    let mesh = grid();
    let n = mesh.vertices_m().len();
    let graph = VolumeEdgeGraph::new(&mesh, Default::default(), || false).unwrap();
    let mut dense = vec![vec![f64::INFINITY; n]; n];
    for (i, row) in dense.iter_mut().enumerate() {
        row[i] = 0.;
    }
    for cell in mesh.cells() {
        for &i in cell {
            for &j in cell {
                dense[i as usize][j as usize] =
                    (mesh.vertices_m()[i as usize] - mesh.vertices_m()[j as usize]).norm();
            }
        }
    }
    for k in 0..n {
        for i in 0..n {
            for j in 0..n {
                dense[i][j] = dense[i][j].min(dense[i][k] + dense[k][j]);
            }
        }
    }
    for seeds in [vec![0], vec![63], vec![7, 24, 51], vec![0, 5, 16, 34, 63]] {
        let paths = graph
            .shortest_paths(&seeds, Default::default(), || false)
            .unwrap();
        assert_eq!(paths.reachable_vertices(), n);
        assert_eq!(paths.edge_visits(), graph.neighbour_vertices().len());
        assert!(paths.maximum_queue_vertices() <= n);
        for (node, _) in dense.iter().enumerate() {
            let expected = seeds
                .iter()
                .map(|&s| dense[s as usize][node])
                .fold(f64::INFINITY, f64::min);
            let actual = paths.distance_m(node).unwrap().unwrap();
            assert!((actual - expected).abs() < 2e-13);
            let source = paths.nearest_source(node).unwrap().unwrap();
            assert!(seeds.contains(&source));
            assert!((dense[source as usize][node] - actual).abs() < 2e-13);
            let mut cursor = node;
            let mut length = 0.;
            let mut visited = vec![false; n];
            while let Some(parent) = paths.predecessor(cursor).unwrap() {
                assert!(!visited[cursor]);
                visited[cursor] = true;
                let row = graph.row_offsets()[cursor]..graph.row_offsets()[cursor + 1];
                assert!(graph.neighbour_vertices()[row].contains(&parent));
                length += (mesh.vertices_m()[cursor] - mesh.vertices_m()[parent as usize]).norm();
                cursor = parent as usize;
            }
            assert_eq!(cursor, source as usize);
            assert!((length - actual).abs() < 2e-13);
        }
        let quotient = paths.quotient_edges(Default::default(), || false).unwrap();
        assert!(quotient.windows(2).all(|pair| pair[0] < pair[1]));
        for &[a, b] in &quotient {
            assert!(a != b && quotient.binary_search(&[b, a]).is_ok());
        }
    }
}

#[test]
fn distance_and_gradient_follow_units_and_rigid_coordinates() {
    let original = tetra();
    let transformed = TetrahedralMesh::new(
        original
            .vertices_m()
            .iter()
            .map(|p| Point3::new(10. - 2.5 * p.x, -7. - 2.5 * p.y, 3. + 2.5 * p.z))
            .collect(),
        original.cells().to_vec(),
        Default::default(),
        || false,
    )
    .unwrap();
    let graph = VolumeEdgeGraph::new(&transformed, Default::default(), || false).unwrap();
    let paths = graph
        .shortest_paths(&[0], Default::default(), || false)
        .unwrap();
    for i in 1..4 {
        assert_eq!(paths.distance_m(i).unwrap(), Some(2.5));
    }
    for value in paths.local_gradients(&[0, 1, 2, 3], || false).unwrap() {
        for (a, b) in value.into_iter().zip([-1., -1., 1.]) {
            assert!((a - b).abs() < 1e-14);
        }
    }
}

#[test]
fn disconnected_components_are_explicit_and_not_silently_dropped() {
    let original = tetra();
    let mut points = original.vertices_m().to_vec();
    points.extend(
        original
            .vertices_m()
            .iter()
            .map(|p| Point3::new(p.x + 3., p.y, p.z)),
    );
    let mesh = TetrahedralMesh::new(
        points,
        vec![[0, 1, 2, 3], [4, 5, 6, 7]],
        Default::default(),
        || false,
    )
    .unwrap();
    let graph = VolumeEdgeGraph::new(&mesh, Default::default(), || false).unwrap();
    let paths = graph
        .shortest_paths(&[0], Default::default(), || false)
        .unwrap();
    assert_eq!(paths.reachable_vertices(), 4);
    assert_eq!(paths.distance_m(4).unwrap(), None);
    assert_eq!(paths.nearest_source(4).unwrap(), None);
    assert!(paths.quotient_edges(Default::default(), || false).is_err());
    assert!(paths.local_gradients(&[4], || false).is_err());
    let covered = graph
        .shortest_paths(&[0, 4], Default::default(), || false)
        .unwrap();
    assert_eq!(covered.reachable_vertices(), 8);
    assert!(
        covered
            .quotient_edges(Default::default(), || false)
            .unwrap()
            .is_empty()
    );
}

#[test]
fn limits_bad_indices_and_cancelled_queries_preserve_the_graph() {
    let mesh = tetra();
    for limits in [
        GraphLimits {
            maximum_vertices: 3,
            ..Default::default()
        },
        GraphLimits {
            maximum_edge_candidates: 5,
            ..Default::default()
        },
        GraphLimits {
            maximum_directed_edges: 11,
            ..Default::default()
        },
        GraphLimits {
            maximum_vertices: 0,
            ..Default::default()
        },
    ] {
        assert!(VolumeEdgeGraph::new(&mesh, limits, || false).is_err());
    }
    assert!(matches!(
        VolumeEdgeGraph::new(&mesh, Default::default(), || true),
        Err(Error::Cancelled)
    ));
    let graph = VolumeEdgeGraph::new(&mesh, Default::default(), || false).unwrap();
    let before = (
        graph.row_offsets().to_vec(),
        graph.neighbour_vertices().to_vec(),
        graph.edge_lengths_m().to_vec(),
    );
    for seeds in [&[][..], &[4][..], &[0, 0][..]] {
        assert!(
            graph
                .shortest_paths(seeds, Default::default(), || false)
                .is_err()
        );
    }
    for limits in [
        QueryLimits {
            maximum_sources: 1,
            ..Default::default()
        },
        QueryLimits {
            maximum_edge_visits: 11,
            ..Default::default()
        },
        QueryLimits {
            maximum_edge_visits: 0,
            ..Default::default()
        },
    ] {
        assert!(graph.shortest_paths(&[0, 1], limits, || false).is_err());
    }
    let calls = Cell::new(0);
    assert!(matches!(
        graph.shortest_paths(&[0], Default::default(), || {
            calls.set(calls.get() + 1);
            calls.get() == 2
        }),
        Err(Error::Cancelled)
    ));
    let paths = graph
        .shortest_paths(&[1, 2], Default::default(), || false)
        .unwrap();
    for limits in [
        QuotientLimits {
            maximum_edge_candidates: 1,
            ..Default::default()
        },
        QuotientLimits {
            maximum_directed_edges: 1,
            ..Default::default()
        },
        QuotientLimits {
            maximum_directed_edges: 0,
            ..Default::default()
        },
    ] {
        assert!(paths.quotient_edges(limits, || false).is_err());
    }
    assert!(matches!(
        paths.quotient_edges(Default::default(), || true),
        Err(Error::Cancelled)
    ));
    assert!(matches!(
        paths.local_gradients(&[0], || true),
        Err(Error::Cancelled)
    ));
    for vertices in [&[][..], &[4][..], &[0, 0][..]] {
        assert!(paths.local_gradients(vertices, || false).is_err());
    }
    assert_eq!(
        before,
        (
            graph.row_offsets().to_vec(),
            graph.neighbour_vertices().to_vec(),
            graph.edge_lengths_m().to_vec()
        )
    );
}
