mod common;
use hemo_core::Error;
use hemo_geom::{
    Point3, Vector3,
    centerline::{Branch, CenterlineGraph, CenterlineNode},
    centerline_refit::refit_clearances,
    csg::validate_solid,
    surface_ops::{ClipPlane, cap_boundaries, clip_surface},
};
use hemo_intervene::resection_topology::*;

fn node(x: f64, z: f64) -> CenterlineNode {
    CenterlineNode {
        position_m: Point3::new(x, 0.0, z),
        radius_m: 0.002 + z * 0.01,
    }
}
fn graph(points: &[(f64, f64)]) -> CenterlineGraph {
    CenterlineGraph::new(
        points.iter().map(|&(x, z)| node(x, z)).collect(),
        vec![Branch {
            id: 7,
            nodes: (0..points.len()).collect(),
        }],
    )
    .unwrap()
}
fn straight() -> CenterlineGraph {
    graph(&[
        (0.0, 0.0),
        (0.0, 0.01),
        (0.0, 0.02),
        (0.0, 0.03),
        (0.0, 0.04),
    ])
}
fn plane(axis: usize, coordinate: f64, sign: f64) -> ClipPlane {
    let mut point = Point3::origin();
    point[axis] = coordinate;
    let mut normal = Vector3::zeros();
    normal[axis] = sign;
    ClipPlane::new(point, normal).unwrap()
}
fn check_samples(source: &CenterlineGraph, output: &ResectionTopology) {
    for branch in source.branches() {
        for p in output.correspondence.pieces(branch.id).unwrap() {
            for i in 0..=20 {
                let s = i as f64 / 20.0;
                let a = source
                    .sample(
                        branch.id,
                        p.source_start_s + (p.source_end_s - p.source_start_s) * s,
                    )
                    .unwrap();
                let b = output.graph.sample(p.branch_id, s).unwrap();
                assert!((a.position_m - b.position_m).norm() < 1e-15);
                assert!((a.radius_m - b.radius_m).abs() < 1e-15);
            }
        }
    }
}
#[test]
fn two_planes_preserve_arc_radius_and_annotation_intersections_without_reusing_removed_ports() {
    let source = straight();
    let before = serde_json::to_vec(&source).unwrap();
    let out = clip_topology(
        &source,
        &[plane(2, 0.0275, 1.0), plane(2, 0.005, -1.0)],
        Default::default(),
    )
    .unwrap();
    check_samples(&source, &out);
    assert_eq!(out.components, vec![vec![7]]);
    assert_eq!(out.cut_terminals.len(), 2);
    assert_eq!(out.cut_terminals[0].planes, vec![1]);
    assert_eq!(out.cut_terminals[1].planes, vec![0]);
    assert!((out.graph.branch_length_m(7).unwrap() - 0.0225).abs() < 1e-15);
    let p = out.correspondence.pieces(7).unwrap()[0];
    assert_eq!((p.source_start_s, p.source_end_s), (0.125, 0.6875));
    for end in [false, true] {
        assert_eq!(out.correspondence.retained_port(7, end).unwrap(), None);
        assert!(out.correspondence.map_port(7, end).is_err());
    }
    assert!(
        out.correspondence
            .map_interval(7, 0.7, 1.0)
            .unwrap()
            .is_empty()
    );
    let mapped = out.correspondence.map_interval(7, 0.0, 0.5).unwrap();
    assert_eq!(mapped.len(), 1);
    assert_eq!(
        (mapped[0].source_start_s, mapped[0].source_end_s),
        (0.125, 0.5)
    );
    assert!((mapped[0].end_s - 2.0 / 3.0).abs() < 1e-15);
    let exact = ResectionTopologyOptions {
        maximum_plane_tests: out.diagnostics.plane_tests,
        ..Default::default()
    };
    let cuts = [plane(2, 0.0275, 1.0), plane(2, 0.005, -1.0)];
    clip_topology(&source, &cuts, exact).unwrap();
    assert!(
        clip_topology(
            &source,
            &cuts,
            ResectionTopologyOptions {
                maximum_plane_tests: exact.maximum_plane_tests - 1,
                ..exact
            }
        )
        .is_err()
    );
    assert_eq!(serde_json::to_vec(&source).unwrap(), before);
}
#[test]
fn repeated_crossings_keep_all_components_and_ports_but_not_removed_interval_gaps() {
    let source = graph(&[
        (-0.02, 0.0),
        (0.02, 0.01),
        (-0.02, 0.02),
        (0.02, 0.03),
        (-0.02, 0.04),
    ]);
    let out = clip_topology(&source, &[plane(0, 0.005, 1.0)], Default::default()).unwrap();
    check_samples(&source, &out);
    assert_eq!(out.components, vec![vec![0], vec![1], vec![7]]);
    assert_eq!(out.cut_terminals.len(), 4);
    assert_eq!(out.correspondence.retained_port(7, false).unwrap(), Some(7));
    assert_eq!(out.correspondence.retained_port(7, true).unwrap(), Some(1));
    let pieces = out.correspondence.pieces(7).unwrap();
    for (p, (a, b, id)) in
        pieces
            .iter()
            .zip([(0.0, 0.15625, 7), (0.34375, 0.65625, 0), (0.84375, 1.0, 1)])
    {
        assert!((p.source_start_s - a).abs() < 1e-15);
        assert!((p.source_end_s - b).abs() < 1e-15);
        assert_eq!(p.branch_id, id);
    }
    assert!(
        out.correspondence
            .map_interval(7, 0.2, 0.3)
            .unwrap()
            .is_empty()
    );
    assert_eq!(
        out.correspondence.map_interval(7, 0.1, 0.9).unwrap().len(),
        3
    );
    assert!(out.correspondence.retained_port(999, false).is_err());
    // Removed IDs remain reserved even when another branch produces new pieces.
    let mut nodes = source.nodes().to_vec();
    nodes.extend([node(0.03, 0.06), node(0.03, 0.07)]);
    let mut branches = source.branches().to_vec();
    branches.push(Branch {
        id: 0,
        nodes: vec![5, 6],
    });
    let extra = CenterlineGraph::new(nodes, branches).unwrap();
    let out = clip_topology(&extra, &[plane(0, 0.005, 1.0)], Default::default()).unwrap();
    assert_eq!(out.components, vec![vec![1], vec![2], vec![7]]);
    assert!(out.correspondence.pieces(0).unwrap().is_empty());
    assert!(matches!(
        clip_topology(
            &source,
            &[plane(0, 0.005, 1.0)],
            ResectionTopologyOptions {
                maximum_nodes: 5,
                ..Default::default()
            }
        ),
        Err(Error::ResourceLimit(_))
    ));
}
#[test]
fn cycle_removal_and_branch_order_keep_stable_identity_and_shared_junctions() {
    let nodes = vec![
        node(-0.01, -0.01),
        node(0.01, -0.01),
        node(0.01, 0.01),
        node(-0.01, 0.01),
    ];
    let branches = vec![
        Branch {
            id: 7,
            nodes: vec![0, 1],
        },
        Branch {
            id: 0,
            nodes: vec![1, 2],
        },
        Branch {
            id: 9,
            nodes: vec![2, 3],
        },
        Branch {
            id: u32::MAX,
            nodes: vec![3, 0],
        },
    ];
    let source = CenterlineGraph::new(nodes.clone(), branches.clone()).unwrap();
    let out = clip_topology(&source, &[plane(0, 0.0, 1.0)], Default::default()).unwrap();
    check_samples(&source, &out);
    assert_eq!(out.components, vec![vec![7, 9, u32::MAX]]);
    assert_eq!(out.graph.nodes().len(), 4);
    assert_eq!(out.graph.branches().len(), 3);
    assert_eq!(out.cut_terminals.len(), 2);
    assert_eq!(out.diagnostics.removed_branches, 1);
    assert!(out.correspondence.pieces(0).unwrap().is_empty());
    assert_eq!(out.correspondence.retained_port(0, true).unwrap(), None);
    let reversed = CenterlineGraph::new(nodes, branches.into_iter().rev().collect()).unwrap();
    let again = clip_topology(&reversed, &[plane(0, 0.0, 1.0)], Default::default()).unwrap();
    assert_eq!(
        serde_json::to_value(&out.graph).unwrap(),
        serde_json::to_value(&again.graph).unwrap()
    );
    assert_eq!(
        serde_json::to_value(&out.correspondence).unwrap(),
        serde_json::to_value(&again.correspondence).unwrap()
    );
    let y = CenterlineGraph::new(
        vec![
            node(0.0, 0.0),
            node(0.0, 0.02),
            node(-0.02, 0.04),
            node(0.02, 0.04),
        ],
        vec![
            Branch {
                id: 5,
                nodes: vec![0, 1],
            },
            Branch {
                id: 6,
                nodes: vec![1, 2],
            },
            Branch {
                id: 7,
                nodes: vec![1, 3],
            },
        ],
    )
    .unwrap();
    let cut = clip_topology(&y, &[plane(0, 0.01, 1.0)], Default::default()).unwrap();
    assert_eq!(cut.graph.bifurcations().len(), 1);
    assert_eq!(cut.cut_terminals.len(), 1);
    let removed = clip_topology(&y, &[plane(2, 0.015, 1.0)], Default::default()).unwrap();
    assert_eq!(removed.diagnostics.removed_branches, 2);
    assert_eq!(removed.components, vec![vec![5]]);
}
#[test]
fn exact_sample_cut_reversed_orientation_and_unaffected_branch_are_explicit() {
    let source = straight();
    let out = clip_topology(&source, &[plane(2, 0.02, 1.0)], Default::default()).unwrap();
    assert_eq!(out.graph.nodes().len(), 3);
    check_samples(&source, &out);
    assert_eq!(out.cut_terminals[0].source_normalized_s, 0.5);
    let reverse = CenterlineGraph::new(
        source.nodes().to_vec(),
        vec![Branch {
            id: 7,
            nodes: (0..5).rev().collect(),
        }],
    )
    .unwrap();
    let out = clip_topology(&reverse, &[plane(2, 0.02, 1.0)], Default::default()).unwrap();
    assert!(!out.cut_terminals[0].at_end);
    check_samples(&reverse, &out);
    assert_eq!(out.correspondence.retained_port(7, false).unwrap(), None);
    assert_eq!(out.correspondence.retained_port(7, true).unwrap(), Some(7));
    let out = clip_topology(&source, &[plane(2, 0.05, 1.0)], Default::default()).unwrap();
    assert_eq!(
        serde_json::to_value(&source).unwrap(),
        serde_json::to_value(&out.graph).unwrap()
    );
    assert!(out.cut_terminals.is_empty());
}
#[test]
fn ambiguous_touches_empty_output_short_pieces_and_budgets_fail_without_mutation() {
    let source = straight();
    let before = serde_json::to_vec(&source).unwrap();
    for p in [
        plane(2, 0.0, 1.0),
        plane(2, -0.01, 1.0),
        plane(2, 0.02, 1.0),
        plane(2, 0.0000005, 1.0),
    ] {
        let options = if p.point_m().z == 0.02 {
            ResectionTopologyOptions {
                maximum_plane_tests: 1,
                ..Default::default()
            }
        } else {
            Default::default()
        };
        assert!(clip_topology(&source, &[p], options).is_err());
    }
    assert!(clip_topology(&source, &[], Default::default()).is_err());
    let p = [plane(2, 0.015, 1.0)];
    for options in [
        ResectionTopologyOptions {
            maximum_nodes: 4,
            ..Default::default()
        },
        ResectionTopologyOptions {
            maximum_planes: 0,
            ..Default::default()
        },
        ResectionTopologyOptions {
            minimum_piece_length_m: 1e-10,
            ..Default::default()
        },
        ResectionTopologyOptions {
            tolerance_m: f64::NAN,
            ..Default::default()
        },
    ] {
        assert!(clip_topology(&source, &p, options).is_err());
    }
    let folded = graph(&[(-0.01, 0.0), (0.01, 0.01), (-0.01, 0.02)]);
    assert!(matches!(
        clip_topology(
            &folded,
            &[plane(0, 0.0, 1.0)],
            ResectionTopologyOptions {
                maximum_branches: 1,
                ..Default::default()
            }
        ),
        Err(Error::ResourceLimit(_))
    ));
    let tangent = graph(&[(-0.01, 0.0), (0.0, 0.01), (-0.01, 0.02)]);
    assert!(clip_topology(&tangent, &[plane(0, 0.0, 1.0)], Default::default()).is_err());
    let coplanar = graph(&[(-0.01, 0.0), (0.0, 0.01), (0.0, 0.02), (-0.01, 0.03)]);
    assert!(clip_topology(&coplanar, &[plane(0, 0.0, 1.0)], Default::default()).is_err());
    assert_eq!(serde_json::to_vec(&source).unwrap(), before);
}
#[test]
fn clipped_graph_matches_real_clipped_lumen_and_cut_cap_keeps_external_port_open() {
    let (surface, _, _) = common::fixture(25, 16, 1, Vector3::zeros());
    let source = straight();
    let cut = plane(2, 0.0275, 1.0);
    let topology = clip_topology(&source, &[cut], Default::default()).unwrap();
    let wall = clip_surface(&surface, cut, false, Default::default()).unwrap();
    let checked = refit_clearances(&wall, &topology.graph, Default::default()).unwrap();
    assert_eq!(checked.graph.nodes().len(), 4);
    let capped = clip_surface(&surface, cut, true, Default::default()).unwrap();
    assert_eq!(capped.boundary_loops().len(), 1);
    for &index in &capped.boundary_loops()[0] {
        assert_eq!(capped.mesh().vertices()[index as usize].z, 0.0);
    }
    validate_solid(
        &cap_boundaries(&capped, Default::default()).unwrap(),
        1e-9,
        20_000_000,
    )
    .unwrap();
    assert!(checked.graph.nodes().iter().all(|n| n.radius_m > 0.0009));
    assert!((checked.graph.nodes().last().unwrap().position_m.z - 0.0275).abs() < 1e-15);
}
