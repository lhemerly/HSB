#[path = "common/graft.rs"]
mod common;
use hemo_core::{
    uom::si::{length::meter, pressure::pascal},
    wall::ElasticWall,
    *,
};
use hemo_geom::{extraction::*, lumen::LumenFace, surface_ops::ClipPlane, *};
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
fn cut(z: f64, sign: f64) -> Intervention {
    Intervention::Resection {
        planes: vec![ClipPlane::new(Point3::new(0.0, 0.0, z), Vector3::z() * sign).unwrap()],
    }
}
fn graft(root: &AnatomyRevision) -> Intervention {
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
fn truncation_transfers_material_history_and_terminal_identity_without_donating_a_removed_closure()
{
    let root = root();
    let before = serde_json::to_value(root.surface().mesh()).unwrap();
    let e = engine();
    let prior = e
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
                    restriction: FlowRestriction::Closed,
                },
            ],
        )
        .unwrap();
    let revised = e.apply_batch(&prior, &[cut(0.025, 1.0)]).unwrap();
    assert_eq!(revised.parent_id(), Some(prior.id()));
    assert_eq!(revised.generation(), 2);
    assert_eq!(revised.root_id(), root.id());
    assert_eq!(revised.terminals().len(), 2);
    assert_eq!(
        revised.terminal(0, false).unwrap().id,
        root.terminal(0, false).unwrap().id
    );
    assert!(revised.terminal(0, true).unwrap().sealed);
    assert_ne!(
        revised.terminal(0, true).unwrap().id,
        root.terminal(0, true).unwrap().id
    );
    assert_eq!(
        revised.retained_terminal_from(&root, 0, true).unwrap(),
        None
    );
    assert_eq!(revised.map_terminal_from(&root, 0, false).unwrap(), 0);
    assert!(root.map_terminal_from(&revised, 0, true).is_err());
    assert_eq!(
        revised.section(0, 0.5).unwrap().restriction,
        FlowRestriction::ResistanceMultiplier(1.0)
    );
    assert_eq!(revised.section(0, 0.5).unwrap().wall, wall(900_000.0));
    let patch = revised.wall_patches()[0].interval();
    assert!(
        (revised
            .centerlines()
            .sample(0, patch.start_s())
            .unwrap()
            .position_m
            .z
            - 0.004)
            .abs()
            < 1e-10
    );
    assert_eq!(patch.end_s(), 1.0);
    assert_eq!(revised.history()[0].current_intervals().len(), 1);
    assert!(revised.history()[2].applied_interval.is_none());
    assert_eq!(revised.history()[2].current_intervals().len(), 1);
    let reverse = e.apply_batch(&prior, &[cut(0.015, -1.0)]).unwrap();
    assert_eq!(
        reverse.section(0, 0.5).unwrap().restriction,
        FlowRestriction::Closed
    );
    assert!(reverse.terminal(0, false).unwrap().sealed);
    assert_eq!(
        reverse.terminal(0, true).unwrap().id,
        root.terminal(0, true).unwrap().id
    );
    assert_eq!(serde_json::to_value(root.surface().mesh()).unwrap(), before);
    assert!(root.lumen().is_none());
}
#[test]
fn repeated_resection_keeps_old_caps_out_of_wall_clearance_and_preserves_surviving_cut_ids() {
    let root = root();
    let e = engine();
    let first = e.apply_batch(&root, &[cut(0.031, 1.0)]).unwrap();
    let second = e.apply_batch(&first, &[cut(0.009123, -1.0)]).unwrap();
    assert_eq!(
        second.terminal(0, true).unwrap().id,
        first.terminal(0, true).unwrap().id
    );
    assert!(second.terminals().all(|t| t.sealed));
    assert!(second.surface().is_closed());
    let third = e.apply_batch(&second, &[cut(0.023171, 1.0)]).unwrap();
    assert_eq!(
        third.terminal(0, false).unwrap().id,
        second.terminal(0, false).unwrap().id
    );
    assert_ne!(
        third.terminal(0, true).unwrap().id,
        second.terminal(0, true).unwrap().id
    );
    assert_eq!(
        third.history()[2].resection.as_ref().unwrap().plane_ids,
        vec![2]
    );
    assert!(
        third
            .lumen()
            .unwrap()
            .face_roles()
            .iter()
            .all(|r| !matches!(r, LumenFace::CutPlane { plane: 0 }))
    );
    let lumen = third.lumen().unwrap();
    let wall = lumen.wall_mesh().unwrap();
    let index = SurfaceIndex::new(&wall);
    for node in third.centerlines().nodes() {
        assert!(
            (index.closest_point(node.position_m).unwrap().distance_m - node.radius_m).abs()
                < 1e-15
        );
        assert!(node.radius_m > 0.0018);
    }
    assert_eq!(first.surface().boundary_loops().len(), 1);
    assert_eq!(first.history().len(), 1);
}
#[test]
fn resection_of_bypass_keeps_all_components_and_splits_graft_annotations() {
    let root = root();
    let e = engine();
    let bypass = e.apply_batch(&root, &[graft(&root)]).unwrap();
    let graft_id = bypass.history()[0].bypass.as_ref().unwrap().graft_branch_id;
    let prior = e
        .apply_batch(
            &bypass,
            &[Intervention::Occlude {
                branch_id: graft_id,
                restriction: FlowRestriction::ResistanceMultiplier(3.0),
            }],
        )
        .unwrap();
    let split = e
        .apply_batch(
            &prior,
            &[Intervention::Resection {
                planes: vec![ClipPlane::new(Point3::new(0.006, 0.0, 0.0), Vector3::x()).unwrap()],
            }],
        )
        .unwrap();
    let d = split.history()[2].resection.as_ref().unwrap();
    assert_eq!(d.branch_correspondence.pieces(graft_id).unwrap().len(), 2);
    assert_eq!(split.history()[0].current_intervals().len(), 2);
    assert_eq!(split.history()[1].current_intervals().len(), 2);
    assert_eq!(split.history()[2].current_intervals().len(), 2);
    for part in d.branch_correspondence.pieces(graft_id).unwrap() {
        assert_eq!(
            split.section(part.branch_id, 0.5).unwrap().wall,
            wall(600_000.0)
        );
        assert_eq!(
            split.section(part.branch_id, 0.5).unwrap().restriction,
            FlowRestriction::ResistanceMultiplier(3.0)
        );
    }
    for end in [false, true] {
        assert!(split.map_terminal_from(&root, 0, end).is_ok());
    }
    let middle = e
        .apply_batch(&prior, &[cut(0.025, 1.0), cut(0.015, -1.0)])
        .unwrap();
    assert_eq!(
        middle
            .history()
            .last()
            .unwrap()
            .resection
            .as_ref()
            .unwrap()
            .components
            .len(),
        2
    );
    assert_eq!(middle.terminals().len(), 4);
    assert!(middle.terminals().all(|t| t.sealed));
    assert_eq!(middle.history().len(), 4);
    // Both original host end branches disappear rather than inheriting new IDs.
    assert_eq!(middle.history()[2].current_intervals().len(), 2);
}
#[test]
fn invalid_later_actions_and_annotation_limits_leave_the_source_revision_unchanged() {
    let root = root();
    let e = engine();
    let first = e.apply_batch(&root, &[cut(0.031, 1.0)]).unwrap();
    let before = serde_json::to_value(first.surface().mesh()).unwrap();
    let id = first.terminal(0, true).unwrap().id;
    assert!(
        e.apply_batch(
            &first,
            &[
                cut(0.023, 1.0),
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
        limited.apply_batch(&first, &[cut(0.023, 1.0)]),
        Err(Error::ResourceLimit("revision annotations"))
    ));
    let mut invalid = graft(&first);
    if let Intervention::BypassGraft { plan, .. } = &mut invalid {
        plan.proximal.branch_id = 999;
    }
    assert!(e.apply_batch(&first, &[invalid]).is_err());
    assert_eq!(
        serde_json::to_value(first.surface().mesh()).unwrap(),
        before
    );
    assert_eq!(first.terminal(0, true).unwrap().id, id);
    assert_eq!(first.history().len(), 1);
}

fn check_fixed_boundaries(before: &AnatomyRevision, after: &AnatomyRevision) {
    let a = before.lumen().unwrap();
    let b = after.lumen().unwrap();
    assert_eq!(a.face_roles(), b.face_roles());
    assert_eq!(a.solid().mesh().triangles(), b.solid().mesh().triangles());
    for (i, fixed) in a.fixed_boundary_vertices().iter().enumerate() {
        if *fixed {
            assert_eq!(
                a.solid().mesh().vertices()[i],
                b.solid().mesh().vertices()[i]
            );
        }
    }
    for terminal in before.terminals() {
        let next = after.terminal(terminal.branch_id, terminal.at_end).unwrap();
        assert_eq!(terminal.id, next.id);
        assert_eq!(terminal.sealed, next.sealed);
        let endpoint = |revision: &AnatomyRevision| {
            let branch = revision
                .centerlines()
                .branches()
                .iter()
                .find(|b| b.id == terminal.branch_id)
                .unwrap();
            revision.centerlines().nodes()[if terminal.at_end {
                *branch.nodes.last().unwrap()
            } else {
                branch.nodes[0]
            }]
            .position_m
        };
        assert_eq!(endpoint(before), endpoint(after));
    }
    let last = after.history().last().unwrap();
    assert!(last.deformation.as_ref().unwrap().moved_vertices > 0);
    assert!(
        last.centerline_refresh
            .as_ref()
            .unwrap()
            .topology
            .as_ref()
            .unwrap()
            .extraction
            .voronoi_edges
            > 0
    );
}

#[test]
fn expansion_after_nonplanar_resection_preserves_caps_and_can_be_cut_again() {
    let root = root();
    let e = engine();
    let cut = e
        .apply_batch(
            &root,
            &[Intervention::Resection {
                planes: vec![
                    ClipPlane::new(Point3::new(0.0, 0.0, 0.031), Vector3::z()).unwrap(),
                    ClipPlane::new(Point3::new(0.0, 0.0, 0.0315), Vector3::new(1.0, 0.0, 1.0))
                        .unwrap(),
                ],
            }],
        )
        .unwrap();
    let before = serde_json::to_value(cut.lumen().unwrap().solid().mesh()).unwrap();
    let expanded = e
        .apply_batch(
            &cut,
            &[Intervention::Stent {
                interval: BranchInterval::new(0, 0.0, 1.0).unwrap(),
                target_radius: Length::new::<meter>(0.0025),
                blend: Length::new::<meter>(0.0),
                effective_wall: wall(900_000.0),
            }],
        )
        .unwrap();
    check_fixed_boundaries(&cut, &expanded);
    assert_eq!(
        serde_json::to_value(cut.lumen().unwrap().solid().mesh()).unwrap(),
        before
    );
    assert!(expanded.centerlines().sample(0, 0.5).unwrap().radius_m > 0.0024);
    assert_eq!(expanded.section(0, 0.5).unwrap().wall, wall(900_000.0));
    assert_eq!(expanded.surface().boundary_loops().len(), 1);
    let recut = e
        .apply_batch(
            &expanded,
            &[Intervention::Resection {
                planes: vec![
                    ClipPlane::new(Point3::new(0.0, 0.0, 0.023171), Vector3::z()).unwrap(),
                ],
            }],
        )
        .unwrap();
    assert_eq!(recut.history().len(), 3);
    assert!(recut.centerlines().sample(0, 0.5).unwrap().radius_m > 0.0024);
    assert_eq!(
        recut.terminal(0, false).unwrap().id,
        root.terminal(0, false).unwrap().id
    );
    assert_ne!(
        recut.terminal(0, true).unwrap().id,
        cut.terminal(0, true).unwrap().id
    );
    assert_eq!(recut.history()[1].current_intervals().len(), 1);
}

#[test]
fn expansion_refreshes_disconnected_host_and_graft_remnants_with_material_and_history() {
    let root = root();
    let e = engine();
    let bypass = e.apply_batch(&root, &[graft(&root)]).unwrap();
    let graft_id = bypass.history()[0].bypass.as_ref().unwrap().graft_branch_id;
    let middle = e
        .apply_batch(&bypass, &[cut(0.02513, 1.0), cut(0.01487, -1.0)])
        .unwrap();
    assert_eq!(middle.centerlines().branches().len(), 2);
    let expanded = e
        .apply_batch(
            &middle,
            &[Intervention::Stent {
                interval: BranchInterval::new(graft_id, 0.1, 0.9).unwrap(),
                target_radius: Length::new::<meter>(0.0009),
                blend: Length::new::<meter>(0.0001),
                effective_wall: wall(900_000.0),
            }],
        )
        .unwrap();
    check_fixed_boundaries(&middle, &expanded);
    assert!(
        expanded
            .centerlines()
            .sample(graft_id, 0.5)
            .unwrap()
            .radius_m
            > middle.centerlines().sample(graft_id, 0.5).unwrap().radius_m * 1.3
    );
    let host_id = expanded
        .centerlines()
        .branches()
        .iter()
        .find(|b| b.id != graft_id)
        .unwrap()
        .id;
    let balloon = e
        .apply_batch(
            &expanded,
            &[Intervention::Angioplasty {
                branch_id: host_id,
                center_s: 0.5,
                balloon_length: Length::new::<meter>(0.006),
                nominal_radius: Length::new::<meter>(0.0025),
                blend: Length::new::<meter>(0.0),
                retained_fraction: 0.8,
            }],
        )
        .unwrap();
    check_fixed_boundaries(&expanded, &balloon);
    assert_eq!(
        hemo_geom::surface_ops::connected_components(balloon.lumen().unwrap().solid()).len(),
        2
    );
    assert_eq!(balloon.centerlines().branches().len(), 2);
    assert_eq!(
        balloon.section(host_id, 0.5).unwrap().wall,
        root.section(0, 0.5).unwrap().wall
    );
    assert_eq!(
        balloon.section(graft_id, 0.5).unwrap().wall,
        wall(900_000.0)
    );
    assert!(balloon.centerlines().sample(host_id, 0.5).unwrap().radius_m > 0.0023);
    assert_eq!(balloon.terminals().filter(|t| t.sealed).count(), 4);
    assert_eq!(balloon.history()[0].current_intervals().len(), 1);
    assert_eq!(balloon.history().len(), 5);
}

#[test]
fn failed_lumen_refresh_and_later_action_leave_all_source_data_unchanged() {
    let root = root();
    let e = engine();
    let source = e.apply_batch(&root, &[cut(0.031, 1.0)]).unwrap();
    let snapshot = serde_json::to_value(source.lumen().unwrap().solid().mesh()).unwrap();
    let action = Intervention::Stent {
        interval: BranchInterval::new(0, 0.1, 0.9).unwrap(),
        target_radius: Length::new::<meter>(0.0025),
        blend: Length::new::<meter>(0.0),
        effective_wall: wall(900_000.0),
    };
    let limited = InterventionEngine::new(
        &CpuDeformer,
        &VoronoiCenterlines,
        RevisionOptions {
            topology_refresh: TopologyRefreshOptions {
                maximum_projection_work: 1,
                ..Default::default()
            },
            ..Default::default()
        },
    )
    .unwrap();
    assert!(matches!(
        limited.apply_batch(&source, std::slice::from_ref(&action)),
        Err(Error::ResourceLimit(_))
    ));
    assert!(
        e.apply_batch(
            &source,
            &[
                action,
                Intervention::Occlude {
                    branch_id: 999,
                    restriction: FlowRestriction::Closed
                }
            ]
        )
        .is_err()
    );
    assert_eq!(
        serde_json::to_value(source.lumen().unwrap().solid().mesh()).unwrap(),
        snapshot
    );
    assert_eq!(source.history().len(), 1);
    assert!(source.wall_patches().is_empty());
    assert_eq!(source.generation(), 1);
}

fn cap_coordinates(a: &AnatomyRevision) -> Vec<[u64; 3]> {
    let l = a.lumen().unwrap();
    let mut points = l
        .fixed_boundary_vertices()
        .iter()
        .enumerate()
        .filter(|(_, fixed)| **fixed)
        .map(|(i, _)| {
            let p = l.solid().mesh().vertices()[i];
            [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]
        })
        .collect::<Vec<_>>();
    points.sort();
    points.dedup();
    points
}
fn check_graft_terminals(before: &AnatomyRevision, after: &AnatomyRevision) {
    assert_eq!(cap_coordinates(before), cap_coordinates(after));
    assert_eq!(before.terminals().len(), after.terminals().len());
    for t in before.terminals() {
        let id = after
            .map_terminal_from(before, t.branch_id, t.at_end)
            .unwrap();
        let new = after.terminal(id, t.at_end).unwrap();
        assert_eq!(new.id, t.id);
        assert_eq!(new.sealed, t.sealed);
        let s = if t.at_end { 1.0 } else { 0.0 };
        assert_eq!(
            before
                .centerlines()
                .sample(t.branch_id, s)
                .unwrap()
                .position_m,
            after.centerlines().sample(id, s).unwrap().position_m
        );
    }
}
#[test]
fn bypass_after_nonplanar_resection_preserves_cap_identity_and_supports_later_operations() {
    let root = root();
    let e = engine();
    let resected = e
        .apply_batch(
            &root,
            &[Intervention::Resection {
                planes: vec![
                    ClipPlane::new(Point3::new(0., 0., 0.031), Vector3::z()).unwrap(),
                    ClipPlane::new(Point3::new(0., 0., 0.0315), Vector3::new(0., 1., 1.)).unwrap(),
                ],
            }],
        )
        .unwrap();
    let action = graft(&resected);
    let revised = e.apply_batch(&resected, &[action]).unwrap();
    check_graft_terminals(&resected, &revised);
    let diag = revised.history().last().unwrap().bypass.as_ref().unwrap();
    let tagged = diag.tagged.as_ref().unwrap();
    assert!(!tagged.joins_components);
    assert_eq!((tagged.input_components, tagged.output_components), (1, 1));
    assert_eq!(tagged.terminal_bindings.len(), 2);
    assert_eq!(
        revised.section(diag.graft_branch_id, 0.5).unwrap().wall,
        wall(600_000.)
    );
    let expanded = e
        .apply_batch(
            &revised,
            &[Intervention::Stent {
                interval: BranchInterval::new(diag.graft_branch_id, 0.2, 0.8).unwrap(),
                target_radius: Length::new::<meter>(0.0008),
                blend: Length::new::<meter>(0.0),
                effective_wall: wall(900_000.),
            }],
        )
        .unwrap();
    check_fixed_boundaries(&revised, &expanded);
    assert!(
        expanded
            .centerlines()
            .sample(diag.graft_branch_id, 0.5)
            .unwrap()
            .radius_m
            > 0.0007
    );
    let recut = e.apply_batch(&expanded, &[cut(0.028171, 1.0)]).unwrap();
    assert_eq!(recut.history().len(), 4);
    assert_eq!(resected.history().len(), 1);
}
#[test]
fn bypass_joins_cut_remnants_and_transfers_material_and_terminal_ancestry() {
    let root = root();
    let e = engine();
    let first = e.apply_batch(&root, &[graft(&root)]).unwrap();
    let graft_id = first.history()[0].bypass.as_ref().unwrap().graft_branch_id;
    let source = e
        .apply_batch(&first, &[cut(0.02513, 1.0), cut(0.01487, -1.0)])
        .unwrap();
    let host_id = source
        .centerlines()
        .branches()
        .iter()
        .find(|b| b.id != graft_id)
        .unwrap()
        .id;
    let a = source
        .centerlines()
        .sample(host_id, 0.32)
        .unwrap()
        .position_m;
    let b = source
        .centerlines()
        .sample(graft_id, 0.66)
        .unwrap()
        .position_m;
    let action = Intervention::BypassGraft {
        plan: BypassPlan {
            proximal: LandingSite {
                branch_id: host_id,
                normalized_s: 0.32,
            },
            distal: LandingSite {
                branch_id: graft_id,
                normalized_s: 0.66,
            },
            control_points_m: [
                a + Vector3::new(0.003, -0.003, 0.0),
                b + Vector3::new(-0.003, -0.003, 0.0),
            ],
            lumen_radius: Length::new::<meter>(0.00025),
        },
        effective_wall: wall(1_200_000.),
    };
    // The same explicit plan now succeeds through planar retriangulation.
    // Disabling recovery retains the original unresolved-contact rejection.
    let mut unresolved = action.clone();
    if let Intervention::BypassGraft { plan, .. } = &mut unresolved {
        plan.proximal.normalized_s = 0.413;
        plan.distal.normalized_s = 0.587;
        let a = source
            .centerlines()
            .sample(host_id, 0.413)
            .unwrap()
            .position_m;
        let b = source
            .centerlines()
            .sample(graft_id, 0.587)
            .unwrap()
            .position_m;
        plan.control_points_m = [
            a + Vector3::new(0.003, 0.004, 0.0),
            b + Vector3::new(-0.003, 0.004, 0.0),
        ];
    }
    let recovered = e
        .apply_batch(&source, std::slice::from_ref(&unresolved))
        .unwrap();
    check_graft_terminals(&source, &recovered);
    assert!(
        recovered
            .history()
            .last()
            .unwrap()
            .bypass
            .as_ref()
            .unwrap()
            .boolean
            .repair
            .as_ref()
            .unwrap()
            .flips
            > 0
    );
    let strict = InterventionEngine::new(
        &CpuDeformer,
        &VoronoiCenterlines,
        RevisionOptions {
            bypass: BypassOptions {
                boolean: hemo_geom::csg::BooleanOptions {
                    maximum_repair_work: 0,
                    ..Default::default()
                },
                ..Default::default()
            },
            ..Default::default()
        },
    )
    .unwrap();
    assert!(matches!(
        strict.apply_batch(&source, &[unresolved]),
        Err(Error::InvalidInput(
            "self-intersecting or touching surface triangles"
        ))
    ));
    let before = serde_json::to_value(source.lumen().unwrap().solid().mesh()).unwrap();
    let joined = e
        .apply_batch(&source, std::slice::from_ref(&action))
        .unwrap();
    check_graft_terminals(&source, &joined);
    let diag = joined.history().last().unwrap().bypass.as_ref().unwrap();
    let tagged = diag.tagged.as_ref().unwrap();
    assert!(tagged.joins_components);
    assert_eq!((tagged.input_components, tagged.output_components), (2, 1));
    assert_eq!(joined.terminals().filter(|t| t.sealed).count(), 4);
    for piece in diag.branch_correspondence.pieces(graft_id).unwrap() {
        assert_eq!(
            joined.section(piece.branch_id, 0.5).unwrap().wall,
            wall(600_000.)
        );
    }
    assert_eq!(
        joined.section(diag.graft_branch_id, 0.5).unwrap().wall,
        wall(1_200_000.)
    );
    assert_eq!(joined.history()[0].current_intervals().len(), 2);
    assert!(
        e.apply_batch(
            &source,
            &[
                action,
                Intervention::Occlude {
                    branch_id: 999,
                    restriction: FlowRestriction::Closed
                }
            ]
        )
        .is_err()
    );
    assert_eq!(
        serde_json::to_value(source.lumen().unwrap().solid().mesh()).unwrap(),
        before
    );
    assert_eq!(source.history().len(), 3);
}
#[test]
fn tagged_bypass_boundary_and_correspondence_budgets_fail_without_revision_mutation() {
    let source = engine().apply_batch(&root(), &[cut(0.031, 1.0)]).unwrap();
    let before = serde_json::to_value(source.lumen().unwrap().solid().mesh()).unwrap();
    for options in [
        RevisionOptions {
            maximum_graft_boundary_work: 1,
            ..Default::default()
        },
        RevisionOptions {
            lumen_binding: hemo_intervene::lumen_binding::LumenBindingOptions {
                maximum_correspondence_work: 1,
                ..Default::default()
            },
            ..Default::default()
        },
    ] {
        let e = InterventionEngine::new(&CpuDeformer, &VoronoiCenterlines, options).unwrap();
        assert!(matches!(
            e.apply_batch(&source, &[graft(&source)]),
            Err(Error::ResourceLimit(_))
        ));
        assert_eq!(
            serde_json::to_value(source.lumen().unwrap().solid().mesh()).unwrap(),
            before
        );
        assert_eq!(source.history().len(), 1);
    }
}
