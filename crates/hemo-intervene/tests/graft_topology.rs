use hemo_core::Error;
use hemo_geom::{
    Point3,
    centerline::{Branch, CenterlineGraph, CenterlineNode},
};
use hemo_intervene::{graft::LandingSite, graft_topology::*};

fn node(x: f64, z: f64) -> CenterlineNode {
    CenterlineNode {
        position_m: Point3::new(x, 0.0, z),
        radius_m: 0.002 + z * 0.01,
    }
}
fn host() -> CenterlineGraph {
    CenterlineGraph::new(
        (0..5).map(|i| node(0.0, i as f64 * 0.01)).collect(),
        vec![Branch {
            id: 7,
            nodes: vec![0, 1, 2, 3, 4],
        }],
    )
    .unwrap()
}
fn sites(a: f64, b: f64) -> [LandingSite; 2] {
    [
        LandingSite {
            branch_id: 7,
            normalized_s: a,
        },
        LandingSite {
            branch_id: 7,
            normalized_s: b,
        },
    ]
}
fn path(graph: &CenterlineGraph, sites: [LandingSite; 2]) -> Vec<CenterlineNode> {
    let a = graph
        .sample(sites[0].branch_id, sites[0].normalized_s)
        .unwrap();
    let b = graph
        .sample(sites[1].branch_id, sites[1].normalized_s)
        .unwrap();
    vec![a, node(0.012, (a.position_m.z + b.position_m.z) * 0.5), b]
}
fn cycle_rank(graph: &CenterlineGraph) -> usize {
    graph
        .branches()
        .iter()
        .map(|b| b.nodes.len() - 1)
        .sum::<usize>()
        + 1
        - graph.nodes().len()
}
fn terminals(graph: &CenterlineGraph) -> Vec<usize> {
    let mut degree = vec![0; graph.nodes().len()];
    for b in graph.branches() {
        for edge in b.nodes.windows(2) {
            degree[edge[0]] += 1;
            degree[edge[1]] += 1;
        }
    }
    degree
        .iter()
        .enumerate()
        .filter_map(|(i, &d)| (d == 1).then_some(i))
        .collect()
}
fn check_correspondence(host: &CenterlineGraph, result: &GraftTopology) {
    for b in host.branches() {
        let pieces = result.correspondence.pieces(b.id).unwrap();
        assert_eq!(pieces[0].branch_id, b.id);
        assert_eq!(pieces[0].source_start_s, 0.0);
        assert_eq!(pieces.last().unwrap().source_end_s, 1.0);
        for pair in pieces.windows(2) {
            assert_eq!(pair[0].source_end_s, pair[1].source_start_s);
        }
        let mut length = 0.0;
        for p in pieces {
            length += result.graph.branch_length_m(p.branch_id).unwrap();
            for k in 0..=10 {
                let t = k as f64 / 10.0;
                let expected = host
                    .sample(
                        b.id,
                        p.source_start_s + (p.source_end_s - p.source_start_s) * t,
                    )
                    .unwrap();
                let actual = result.graph.sample(p.branch_id, t).unwrap();
                assert!((expected.position_m - actual.position_m).norm() < 1e-15);
                assert!((expected.radius_m - actual.radius_m).abs() < 1e-15);
            }
        }
        assert!((length - host.branch_length_m(b.id).unwrap()).abs() < 1e-15);
    }
    assert_eq!(terminals(host), terminals(&result.graph));
    assert_eq!(cycle_rank(&result.graph), cycle_rank(host) + 1);
    for (a, b) in host.nodes().iter().zip(result.graph.nodes()) {
        assert_eq!(a.position_m, b.position_m);
        assert_eq!(a.radius_m, b.radius_m);
    }
}

#[test]
fn splits_preserve_host_geometry_radii_ports_and_interval_coverage() {
    let graph = host();
    for selected in [sites(0.25, 0.75), sites(0.273, 0.761), sites(0.75, 0.25)] {
        let result = attach_graft(
            &graph,
            selected,
            &path(&graph, selected),
            Default::default(),
        )
        .unwrap();
        check_correspondence(&graph, &result);
        assert_eq!(result.graph.branches().len(), 4);
        let graft = result
            .graph
            .branches()
            .iter()
            .find(|b| b.id == result.graft_branch_id)
            .unwrap();
        assert_eq!(
            [graft.nodes[0], *graft.nodes.last().unwrap()],
            result.attachment_nodes
        );
        let mapped = result.correspondence.map_interval(7, 0.1, 0.9).unwrap();
        assert_eq!(mapped.len(), 3);
        let mut covered = 0.0;
        for m in mapped {
            assert!(m.start_s >= 0.0 && m.end_s <= 1.0 && m.start_s < m.end_s);
            covered += m.source_end_s - m.source_start_s;
            let start = graph.sample(7, m.source_start_s).unwrap();
            let target = result.graph.sample(m.branch_id, m.start_s).unwrap();
            assert!((start.position_m - target.position_m).norm() < 1e-15);
        }
        assert!((covered - 0.8).abs() < 1e-15);
        assert_eq!(result.correspondence.map_port(7, false).unwrap(), 7);
        let last = result.correspondence.map_port(7, true).unwrap();
        assert_eq!(
            result.graph.sample(last, 1.0).unwrap().position_m,
            graph.sample(7, 1.0).unwrap().position_m
        );
    }
    let result = attach_graft(
        &graph,
        sites(0.25, 0.75),
        &path(&graph, sites(0.25, 0.75)),
        Default::default(),
    )
    .unwrap();
    let middle = result.correspondence.map_interval(7, 0.25, 0.75).unwrap();
    assert_eq!(middle.len(), 1);
    assert_eq!((middle[0].start_s, middle[0].end_s), (0.0, 1.0));
    assert!(result.correspondence.map_interval(7, 0.5, 0.5).is_err());
    assert!(result.correspondence.map_interval(999, 0.0, 1.0).is_err());
    assert!(
        result
            .correspondence
            .map_interval(7, f64::NAN, 1.0)
            .is_err()
    );
}

#[test]
fn arc_mapping_preserves_bends_and_nonuniform_radius_profiles() {
    let graph = CenterlineGraph::new(
        vec![
            CenterlineNode {
                position_m: Point3::new(0.0, 0.0, 0.0),
                radius_m: 0.002,
            },
            CenterlineNode {
                position_m: Point3::new(0.003, 0.001, 0.01),
                radius_m: 0.0012,
            },
            CenterlineNode {
                position_m: Point3::new(-0.002, 0.003, 0.025),
                radius_m: 0.0028,
            },
            CenterlineNode {
                position_m: Point3::new(0.0, 0.0, 0.04),
                radius_m: 0.0017,
            },
        ],
        vec![Branch {
            id: 7,
            nodes: vec![0, 1, 2, 3],
        }],
    )
    .unwrap();
    for i in 0..16 {
        let selected = sites(0.05 + 0.01 * i as f64, 0.65 + 0.013 * i as f64);
        let result = attach_graft(
            &graph,
            selected,
            &path(&graph, selected),
            Default::default(),
        )
        .unwrap();
        check_correspondence(&graph, &result);
    }
}

#[test]
fn existing_junctions_cross_branch_grafts_and_repeated_loops_keep_identity() {
    let graph = CenterlineGraph::new(
        vec![
            node(0.0, 0.0),
            node(0.0, 0.02),
            node(-0.02, 0.04),
            node(0.02, 0.04),
        ],
        vec![
            Branch {
                id: u32::MAX,
                nodes: vec![1, 3],
            },
            Branch {
                id: 7,
                nodes: vec![0, 1],
            },
            Branch {
                id: 0,
                nodes: vec![1, 2],
            },
        ],
    )
    .unwrap();
    let selected = [
        LandingSite {
            branch_id: 7,
            normalized_s: 0.4,
        },
        LandingSite {
            branch_id: u32::MAX,
            normalized_s: 0.6,
        },
    ];
    let result = attach_graft(
        &graph,
        selected,
        &path(&graph, selected),
        Default::default(),
    )
    .unwrap();
    check_correspondence(&graph, &result);
    let mut reordered = graph.branches().to_vec();
    reordered.reverse();
    let reordered = CenterlineGraph::new(graph.nodes().to_vec(), reordered).unwrap();
    let again = attach_graft(
        &reordered,
        selected,
        &path(&reordered, selected),
        Default::default(),
    )
    .unwrap();
    assert_eq!(
        serde_json::to_value(&result.graph).unwrap(),
        serde_json::to_value(&again.graph).unwrap()
    );
    assert_eq!(result.graft_branch_id, again.graft_branch_id);
    assert_eq!(result.correspondence.pieces(0).unwrap().len(), 1);
    assert_eq!(result.correspondence.map_port(0, true).unwrap(), 0);
    // A second graft can start at the original degree-three junction. No tree
    // compression is performed and the first graft cycle remains present.
    let selected = [
        LandingSite {
            branch_id: 0,
            normalized_s: 0.0,
        },
        LandingSite {
            branch_id: result.graft_branch_id,
            normalized_s: 0.5,
        },
    ];
    let twice = attach_graft(
        &result.graph,
        selected,
        &path(&result.graph, selected),
        Default::default(),
    )
    .unwrap();
    check_correspondence(&result.graph, &twice);
    assert_eq!(cycle_rank(&twice.graph), 2);
    assert_eq!(twice.attachment_nodes[0], 1);
}

#[test]
fn bounded_sample_snapping_is_reported_and_size_limits_use_actual_output() {
    let graph = host();
    let options = GraftTopologyOptions {
        maximum_nodes: 6,
        maximum_branches: 4,
        ..Default::default()
    };
    let selected = sites(0.25 + 0.5e-9 / 0.04, 0.75);
    let result = attach_graft(&graph, selected, &path(&graph, selected), options).unwrap();
    assert_eq!(result.attachment_nodes, [1, 3]);
    assert_eq!(result.effective_sites[0].normalized_s, 0.25);
    assert_eq!(result.graph.nodes().len(), 6);
    assert!(matches!(
        attach_graft(
            &graph,
            sites(0.3, 0.7),
            &path(&graph, sites(0.3, 0.7)),
            options
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        attach_graft(
            &graph,
            selected,
            &path(&graph, selected),
            GraftTopologyOptions {
                maximum_branches: 3,
                ..options
            }
        ),
        Err(Error::ResourceLimit(_))
    ));
}

#[test]
fn invalid_attachment_graphs_paths_and_limits_leave_inputs_intact() {
    let graph = host();
    let before = serde_json::to_value(&graph).unwrap();
    for selected in [
        sites(0.0, 0.75),
        sites(0.25, 1.0),
        sites(0.25, 0.25),
        sites(0.25, 0.25 + 1e-6),
        sites(1e-6, 0.75),
    ] {
        assert!(
            attach_graft(
                &graph,
                selected,
                &path(&graph, selected),
                Default::default()
            )
            .is_err()
        );
    }
    let selected = sites(0.25, 0.75);
    let original = path(&graph, selected);
    for mutate in [0, 1, 2, 3] {
        let mut invalid = original.clone();
        match mutate {
            0 => invalid[0].position_m.x += 0.01,
            1 => invalid[1].radius_m = f64::NAN,
            2 => invalid[1].position_m.z = f64::INFINITY,
            _ => invalid[1] = invalid[0],
        }
        assert!(attach_graft(&graph, selected, &invalid, Default::default()).is_err());
    }
    assert!(attach_graft(&graph, selected, &[], Default::default()).is_err());
    let mut unknown = selected;
    unknown[0].branch_id = 42;
    assert!(attach_graft(&graph, unknown, &original, Default::default()).is_err());
    assert!(
        attach_graft(
            &graph,
            selected,
            &original,
            GraftTopologyOptions {
                endpoint_tolerance_m: f64::NAN,
                ..Default::default()
            }
        )
        .is_err()
    );
    let disconnected = CenterlineGraph::new(
        vec![
            node(0.0, 0.0),
            node(0.0, 0.02),
            node(0.02, 0.0),
            node(0.02, 0.02),
        ],
        vec![
            Branch {
                id: 7,
                nodes: vec![0, 1],
            },
            Branch {
                id: 8,
                nodes: vec![2, 3],
            },
        ],
    )
    .unwrap();
    let cross = [
        LandingSite {
            branch_id: 7,
            normalized_s: 0.5,
        },
        LandingSite {
            branch_id: 8,
            normalized_s: 0.5,
        },
    ];
    let joined = attach_graft(
        &disconnected,
        cross,
        &path(&disconnected, cross),
        Default::default(),
    )
    .unwrap();
    assert!(joined.joins_components);
    assert_eq!(joined.graph.branches().len(), 5);
    let edges: usize = joined
        .graph
        .branches()
        .iter()
        .map(|b| b.nodes.len() - 1)
        .sum();
    assert_eq!(edges + 1, joined.graph.nodes().len());
    for id in [7, 8] {
        for end in [false, true] {
            assert!(joined.correspondence.map_port(id, end).is_ok());
        }
    }
    // Two branch coordinates can denote the same shared junction node.
    let junction = CenterlineGraph::new(
        vec![node(0.0, 0.0), node(0.0, 0.02), node(0.0, 0.04)],
        vec![
            Branch {
                id: 7,
                nodes: vec![0, 1],
            },
            Branch {
                id: 8,
                nodes: vec![1, 2],
            },
        ],
    )
    .unwrap();
    let same = [
        LandingSite {
            branch_id: 7,
            normalized_s: 1.0,
        },
        LandingSite {
            branch_id: 8,
            normalized_s: 0.0,
        },
    ];
    assert!(attach_graft(&junction, same, &path(&junction, same), Default::default()).is_err());
    assert_eq!(before, serde_json::to_value(&graph).unwrap());
}
