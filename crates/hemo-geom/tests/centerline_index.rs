use hemo_geom::{
    Point3,
    centerline::{Branch, CenterlineGraph, CenterlineNode},
    centerline_index::CenterlineIndex,
};

#[test]
fn indexed_nearest_distinct_branches_match_analytic_parallel_lines() {
    let mut nodes = Vec::new();
    let mut branches = Vec::new();
    for i in 0..12 {
        let mut ids = Vec::new();
        for j in 0..21 {
            ids.push(nodes.len());
            nodes.push(CenterlineNode {
                position_m: Point3::new(i as f64 * 0.003, 0.0, 0.04 * (j as f64 / 20.0).powi(2)),
                radius_m: 0.001,
            });
        }
        branches.push(Branch {
            id: (100 - i * 3) as u32,
            nodes: ids,
        });
    }
    branches.reverse();
    let graph = CenterlineGraph::new(nodes, branches).unwrap();
    let index = CenterlineIndex::new(&graph);
    for n in 0..100 {
        let p = Point3::new(
            -0.0015 + n as f64 * 0.0004,
            0.001 * (n as f64).sin(),
            -0.005 + n as f64 * 0.0006,
        );
        let mut expected = (0..12)
            .map(|i| {
                let projected = Point3::new(i as f64 * 0.003, 0.0, p.z.clamp(0.0, 0.04));
                ((p - projected).norm(), (100 - i * 3) as u32, projected)
            })
            .collect::<Vec<_>>();
        expected.sort_by(|a, b| a.0.total_cmp(&b.0).then(a.1.cmp(&b.1)));
        let (first, second) = index.nearest_branches(p).unwrap();
        for (hit, expected) in [first, second.unwrap()].iter().zip(&expected) {
            assert_eq!(hit.branch_id, expected.1);
            assert!((hit.distance_m - expected.0).abs() < 1e-14);
            assert!((hit.position_m - expected.2).norm() < 1e-14);
            assert!((hit.normalized_s - p.z.clamp(0.0, 0.04) / 0.04).abs() < 1e-12);
        }
    }
    assert!(
        index
            .nearest_branches(Point3::new(f64::NAN, 0.0, 0.0))
            .is_err()
    );
    assert!(index.project_on_branch(999, Point3::origin()).is_err());
}

#[test]
fn finite_segment_projection_is_not_nearest_sampled_node() {
    let graph = CenterlineGraph::new(
        vec![
            CenterlineNode {
                position_m: Point3::new(0.0, 0.0, 0.0),
                radius_m: 0.001,
            },
            CenterlineNode {
                position_m: Point3::new(0.0, 0.0, 0.1),
                radius_m: 0.001,
            },
            CenterlineNode {
                position_m: Point3::new(0.01, 0.0, 0.049),
                radius_m: 0.001,
            },
            CenterlineNode {
                position_m: Point3::new(0.01, 0.0, 0.051),
                radius_m: 0.001,
            },
        ],
        vec![
            Branch {
                id: 7,
                nodes: vec![0, 1],
            },
            Branch {
                id: 3,
                nodes: vec![2, 3],
            },
        ],
    )
    .unwrap();
    let index = CenterlineIndex::new(&graph);
    let (hit, second) = index
        .nearest_branches(Point3::new(0.001, 0.0, 0.05))
        .unwrap();
    assert_eq!(hit.branch_id, 7);
    assert_eq!(second.unwrap().branch_id, 3);
    assert!((hit.normalized_s - 0.5).abs() < 1e-15);
    let tie = index
        .nearest_branches(Point3::new(0.005, 0.0, 0.05))
        .unwrap();
    assert_eq!(tie.0.branch_id, 3);
    assert_eq!(tie.1.unwrap().branch_id, 7);
}
