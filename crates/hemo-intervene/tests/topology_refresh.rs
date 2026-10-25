#[path = "common/graft.rs"]
mod common;
use hemo_core::{Length, uom::si::length::meter};
use hemo_geom::{centerline_refit::refit_clearances, csg::Boolmesh, extraction::*};
use hemo_intervene::{graft::*, graft_topology::*, revision::*, *};

#[test]
fn expanded_graft_refreshes_real_voronoi_paths_without_losing_the_bypass() {
    let (surface, reference, plan) = common::fixture();
    let graft =
        construct_bypass(&surface, &reference, plan, &Boolmesh, Default::default()).unwrap();
    let path = graft
        .graft_samples
        .iter()
        .map(|s| hemo_geom::centerline::CenterlineNode {
            position_m: s.position_m,
            radius_m: plan.lumen_radius.value,
        })
        .collect::<Vec<_>>();
    let topology = attach_graft(
        &reference,
        [plan.proximal, plan.distal],
        &path,
        Default::default(),
    )
    .unwrap();
    let reference = refit_clearances(&graft.surface, &topology.graph, Default::default())
        .unwrap()
        .graph;
    let branch = topology.graft_branch_id;
    let field = ExpansionField::from_branch(&reference, branch, 0.2, 0.8, 0.0009, 0.0001).unwrap();
    let weights = branch_influence(
        &graft.surface,
        &reference,
        &field,
        BranchInterval::new(branch, 0.2, 0.8).unwrap(),
        Length::new::<meter>(0.001),
        Length::new::<meter>(1e-9),
        2_000_000_000,
    )
    .unwrap();
    let deformed = CpuDeformer
        .deform(&graft.surface, &field, &weights, Default::default())
        .unwrap();
    assert!(deformed.stats.moved_vertices > 0);
    let refreshed = VoronoiCenterlines
        .refresh_topology(
            &deformed.surface,
            &reference,
            Default::default(),
            Default::default(),
        )
        .unwrap();
    assert_eq!(refreshed.graph.branches().len(), 4);
    assert_eq!(refreshed.junctions.len(), 4);
    let edges = refreshed
        .graph
        .branches()
        .iter()
        .map(|b| b.nodes.len() - 1)
        .sum::<usize>();
    assert_eq!(edges + 1 - refreshed.graph.nodes().len(), 1);
    let before = reference.sample(branch, 0.5).unwrap();
    let after = refreshed.graph.sample(branch, 0.5).unwrap();
    assert!(
        after.radius_m > before.radius_m * 1.3,
        "{} -> {}",
        before.radius_m,
        after.radius_m
    );
    assert!(refreshed.diagnostics.maximum_sample_deviation_m > 1e-7);
}
