#[path = "common/graft.rs"]
mod common;
use hemo_core::{
    uom::si::{length::meter, pressure::pascal},
    wall::ElasticWall,
    *,
};
use hemo_geom::{csg::*, extraction::*, *};
use hemo_intervene::{CpuDeformer, graft::*, revision::*};
use std::sync::OnceLock;
fn wall(e: f64) -> ElasticWall {
    ElasticWall::new(
        Pressure::new::<pascal>(e),
        Length::new::<meter>(0.0002),
        0.5,
    )
    .unwrap()
}
fn root() -> AnatomyRevision {
    static ROOT: OnceLock<AnatomyRevision> = OnceLock::new();
    ROOT.get_or_init(|| {
        let (s, _, _) = common::fixture();
        let request = CenterlineRequest::from_inlet_boundary(&s, 0).unwrap();
        AnatomyRevision::extract(s, request, wall(300_000.0), Default::default()).unwrap()
    })
    .clone()
}
fn engine() -> InterventionEngine<'static> {
    InterventionEngine::new(&CpuDeformer, &VoronoiCenterlines, Default::default()).unwrap()
}
fn bypass(root: &AnatomyRevision) -> Intervention {
    let a = root.centerlines().sample(0, 0.25).unwrap().position_m;
    let b = root.centerlines().sample(0, 0.75).unwrap().position_m;
    Intervention::BypassGraft {
        plan: BypassPlan {
            proximal: LandingSite {
                branch_id: 0,
                normalized_s: 0.25,
            },
            distal: LandingSite {
                branch_id: 0,
                normalized_s: 0.75,
            },
            control_points_m: [
                a + Vector3::new(0.012, 0.0, 0.0),
                b + Vector3::new(0.012, 0.0, 0.0),
            ],
            lumen_radius: Length::new::<meter>(0.0006),
        },
        effective_wall: wall(600_000.0),
    }
}
#[test]
fn bypass_transfers_material_history_resistance_and_measures_final_wall_clearance() {
    let root = root();
    let engine = engine();
    let prior = engine
        .apply_batch(
            &root,
            &[
                Intervention::Stent {
                    interval: BranchInterval::new(0, 0.1, 0.9).unwrap(),
                    target_radius: Length::new::<meter>(0.001),
                    blend: Length::new::<meter>(0.0),
                    effective_wall: wall(900_000.0),
                },
                Intervention::Occlude {
                    branch_id: 0,
                    restriction: FlowRestriction::ResistanceMultiplier(3.0),
                },
            ],
        )
        .unwrap();
    let result = engine.apply_batch(&prior, &[bypass(&prior)]).unwrap();
    assert_eq!(result.parent_id(), Some(prior.id()));
    assert_eq!(result.root_id(), root.id());
    assert_eq!(result.generation(), 2);
    assert_eq!(result.history().len(), 3);
    let evidence = result.history()[2].bypass.as_ref().unwrap();
    let pieces = evidence.branch_correspondence.pieces(0).unwrap();
    assert_eq!(pieces.len(), 3);
    assert_eq!(result.history()[0].current_intervals().len(), 3);
    assert_eq!(result.history()[1].current_intervals().len(), 3);
    for interval in result.history()[0].current_intervals() {
        let section = result
            .section(
                interval.branch_id(),
                0.5 * (interval.start_s() + interval.end_s()),
            )
            .unwrap();
        assert_eq!(section.wall, wall(900_000.0));
        assert_eq!(
            section.restriction,
            FlowRestriction::ResistanceMultiplier(3.0)
        );
    }
    assert_eq!(
        result.section(evidence.graft_branch_id, 0.5).unwrap().wall,
        wall(600_000.0)
    );
    assert_eq!(
        result
            .section(evidence.graft_branch_id, 0.5)
            .unwrap()
            .restriction,
        FlowRestriction::ResistanceMultiplier(1.0)
    );
    assert_eq!(result.map_terminal_from(&prior, 0, false).unwrap(), 0);
    let end = pieces.last().unwrap().branch_id;
    assert_eq!(result.map_terminal_from(&root, 0, true).unwrap(), end);
    assert_eq!(root.map_terminal_from(&result, end, true).unwrap(), 0);
    let index = SurfaceIndex::new(result.surface().mesh());
    for node in result.centerlines().nodes() {
        assert!(
            (index.closest_point(node.position_m).unwrap().distance_m - node.radius_m).abs()
                < 1e-15
        );
    }
    assert_eq!(prior.history().len(), 2);
    assert_eq!(prior.centerlines().branches().len(), 1);
    let changed = engine
        .apply_batch(
            &result,
            &[Intervention::Occlude {
                branch_id: evidence.graft_branch_id,
                restriction: FlowRestriction::ResistanceMultiplier(2.0),
            }],
        )
        .unwrap();
    assert_eq!(
        changed
            .section(evidence.graft_branch_id, 0.5)
            .unwrap()
            .restriction,
        FlowRestriction::ResistanceMultiplier(2.0)
    );
    let expanded = engine
        .apply_batch(
            &result,
            &[
                Intervention::Stent {
                    interval: BranchInterval::new(evidence.graft_branch_id, 0.2, 0.8).unwrap(),
                    target_radius: Length::new::<meter>(0.0008),
                    blend: Length::new::<meter>(0.0),
                    effective_wall: wall(900_000.0),
                },
                Intervention::Angioplasty {
                    branch_id: evidence.graft_branch_id,
                    center_s: 0.5,
                    balloon_length: Length::new::<meter>(0.006),
                    nominal_radius: Length::new::<meter>(0.001),
                    blend: Length::new::<meter>(0.0),
                    retained_fraction: 0.5,
                },
            ],
        )
        .unwrap();
    assert_eq!(expanded.centerlines().branches().len(), 4);
    assert_eq!(expanded.history().len(), 5);
    assert!(
        expanded.history()[3..].iter().all(|a| a
            .centerline_refresh
            .as_ref()
            .unwrap()
            .topology
            .is_some())
    );
    let before = result.section(evidence.graft_branch_id, 0.5).unwrap();
    let after = expanded.section(evidence.graft_branch_id, 0.5).unwrap();
    assert!(after.radius.value > before.radius.value * 1.3);
    assert_eq!(after.wall, wall(900_000.0));
    assert_eq!(expanded.history()[0].current_intervals().len(), 3);
    assert_eq!(
        expanded.map_terminal_from(&root, 0, false).unwrap(),
        result.map_terminal_from(&root, 0, false).unwrap()
    );
    assert_eq!(
        expanded.map_terminal_from(&root, 0, true).unwrap(),
        result.map_terminal_from(&root, 0, true).unwrap()
    );
    assert_eq!(result.history().len(), 3);
}
#[test]
fn a_closed_branch_barrier_stays_at_its_original_distal_port() {
    let root = root();
    let e = engine();
    let prior = e
        .apply_batch(
            &root,
            &[Intervention::Occlude {
                branch_id: 0,
                restriction: FlowRestriction::Closed,
            }],
        )
        .unwrap();
    let result = e.apply_batch(&prior, &[bypass(&prior)]).unwrap();
    let d = result.history().last().unwrap().bypass.as_ref().unwrap();
    let pieces = d.branch_correspondence.pieces(0).unwrap();
    for (i, p) in pieces.iter().enumerate() {
        assert_eq!(
            result.section(p.branch_id, 0.5).unwrap().restriction,
            if i + 1 == pieces.len() {
                FlowRestriction::Closed
            } else {
                FlowRestriction::ResistanceMultiplier(1.0)
            }
        );
    }
}
struct Failure;
impl MeshBoolean for Failure {
    fn compute(
        &self,
        _: &HalfEdgeMesh,
        _: &HalfEdgeMesh,
        _: BooleanOperation,
        _: BooleanOptions,
    ) -> Result<BooleanResult> {
        Err(Error::Numerical("injected CSG failure"))
    }
}
#[test]
fn failing_bypass_late_actions_and_annotation_limits_never_publish_partial_revisions() {
    let root = root();
    let action = bypass(&root);
    let before = root.surface().mesh().vertices().to_vec();
    assert!(
        engine()
            .with_boolean_backend(&Failure)
            .apply_batch(&root, std::slice::from_ref(&action))
            .is_err()
    );
    assert!(
        engine()
            .apply_batch(
                &root,
                &[
                    action.clone(),
                    Intervention::Occlude {
                        branch_id: 999,
                        restriction: FlowRestriction::Closed
                    }
                ]
            )
            .is_err()
    );
    let limited = InterventionEngine::new(
        &CpuDeformer,
        &VoronoiCenterlines,
        RevisionOptions {
            maximum_annotations: 1,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(matches!(
        limited.apply_batch(&root, &[action]),
        Err(Error::ResourceLimit(_))
    ));
    assert_eq!(root.generation(), 0);
    assert!(root.history().is_empty());
    assert_eq!(root.surface().mesh().vertices(), before);
}
