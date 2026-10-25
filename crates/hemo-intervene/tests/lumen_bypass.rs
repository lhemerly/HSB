#[path = "common/lumen_bypass.rs"]
mod common;
use common::{fixture, plan};
use hemo_geom::{centerline::*, centerline_refit::*, csg::*, surface_ops::*, *};
use hemo_intervene::{graft::*, graft_topology::*, resection::*};

fn check(copies: usize, cross: bool) {
    let host = fixture(copies);
    let before = serde_json::to_value(host.lumen.solid().mesh()).unwrap();
    let plan = plan(&host.topology.graph, cross);
    let result = construct_lumen_bypass(
        &host.lumen,
        &host.topology.graph,
        plan,
        &Boolmesh,
        Default::default(),
    )
    .unwrap();
    assert_eq!(result.input_components, copies);
    assert_eq!(result.output_components, copies - usize::from(cross));
    assert_eq!(result.joins_components, cross);
    assert_eq!(result.boundaries.patch_mapping.len(), copies * 2);
    assert!(result.smoothing.moved_vertices > 0);
    let old = host.lumen.boundary_patches();
    let new = result.lumen.boundary_patches();
    for (i, &j) in result.boundaries.patch_mapping.iter().enumerate() {
        assert_eq!(old[i].kind, new[j].kind);
    }
    // Every old cap/rim vertex remains at its exact physical coordinate.
    let fixed = host.lumen.fixed_boundary_vertices();
    for (i, fixed) in fixed.into_iter().enumerate() {
        if fixed {
            assert!(
                result
                    .lumen
                    .solid()
                    .mesh()
                    .vertices()
                    .contains(&host.lumen.solid().mesh().vertices()[i])
            );
        }
    }
    let path = result
        .graft_samples
        .iter()
        .map(|s| CenterlineNode {
            position_m: s.position_m,
            radius_m: plan.lumen_radius.value,
        })
        .collect::<Vec<_>>();
    let attached = attach_graft(
        &host.topology.graph,
        [plan.proximal, plan.distal],
        &path,
        Default::default(),
    )
    .unwrap();
    assert_eq!(attached.joins_components, cross);
    let fitted = refit_lumen(&result.lumen, &attached.graph, Default::default()).unwrap();
    let wall = result.lumen.wall_mesh().unwrap();
    let index = SurfaceIndex::new(&wall);
    for node in fitted.graph.nodes() {
        assert!(
            (node.radius_m - index.closest_point(node.position_m).unwrap().distance_m).abs()
                < 1e-15
        );
    }
    let recut = resect_lumen(
        &result.lumen,
        &fitted.graph,
        &[ClipPlane::new(Point3::new(0.0, 0.0, 0.028171), Vector3::z()).unwrap()],
        Default::default(),
    )
    .unwrap();
    assert_eq!(recut.topology.components.len(), copies - usize::from(cross));
    assert_eq!(recut.terminals.len(), copies * 2);
    assert_eq!(
        serde_json::to_value(host.lumen.solid().mesh()).unwrap(),
        before
    );
}
#[test]
fn loop_after_nonplanar_resection_preserves_caps_and_supports_a_later_cut() {
    check(1, false);
}
#[test]
fn graft_joins_two_resected_components_and_preserves_the_third() {
    check(3, true);
}
#[test]
fn loop_within_one_resected_component_retains_unrelated_components() {
    check(2, false);
}
#[test]
fn cap_consumption_and_boundary_budget_fail_without_mutating_the_lumen() {
    let host = fixture(1);
    let before = serde_json::to_value(host.lumen.solid().mesh()).unwrap();
    let mut graft = plan(&host.topology.graph, false);
    assert!(matches!(
        construct_lumen_bypass(
            &host.lumen,
            &host.topology.graph,
            graft,
            &Boolmesh,
            LumenBypassOptions {
                maximum_boundary_work: 1,
                ..Default::default()
            }
        ),
        Err(hemo_core::Error::ResourceLimit(_))
    ));
    graft.control_points_m = [Point3::new(0.0, 0.0, 0.06), Point3::new(0.0, 0.0, 0.07)];
    assert!(
        construct_lumen_bypass(
            &host.lumen,
            &host.topology.graph,
            graft,
            &Boolmesh,
            Default::default()
        )
        .is_err()
    );
    assert_eq!(
        serde_json::to_value(host.lumen.solid().mesh()).unwrap(),
        before
    );
}

#[test]
fn aligned_backend_contact_is_retriangulated_without_changing_caps_or_remnants() {
    let host = fixture(3);
    let before = serde_json::to_value(host.lumen.solid().mesh()).unwrap();
    let mut graft = plan(&host.topology.graph, true);
    graft.proximal.normalized_s = 0.5;
    graft.distal.normalized_s = 0.5;
    let a = host.topology.graph.sample(7, 0.5).unwrap().position_m;
    let b = host.topology.graph.sample(8, 0.5).unwrap().position_m;
    graft.control_points_m = [
        a + Vector3::new(0.004, 0.004, 0.0),
        b + Vector3::new(-0.004, 0.004, 0.0),
    ];
    let repaired = construct_lumen_bypass(
        &host.lumen,
        &host.topology.graph,
        graft,
        &Boolmesh,
        Default::default(),
    )
    .unwrap();
    assert!(repaired.boolean.repair.as_ref().unwrap().flips > 0);
    let path = repaired
        .graft_samples
        .iter()
        .map(|s| CenterlineNode {
            position_m: s.position_m,
            radius_m: graft.lumen_radius.value,
        })
        .collect::<Vec<_>>();
    let attached = attach_graft(
        &host.topology.graph,
        [graft.proximal, graft.distal],
        &path,
        Default::default(),
    )
    .unwrap();
    let fitted = refit_lumen(&repaired.lumen, &attached.graph, Default::default()).unwrap();
    let binding = hemo_intervene::lumen_binding::bind_lumen(
        &repaired.lumen,
        &fitted.graph,
        Default::default(),
    )
    .unwrap();
    assert_eq!(binding.terminals.len(), 6);
    assert_eq!(repaired.output_components, 2);
    for (i, fixed) in host.lumen.fixed_boundary_vertices().into_iter().enumerate() {
        if fixed {
            assert!(
                repaired
                    .lumen
                    .solid()
                    .mesh()
                    .vertices()
                    .contains(&host.lumen.solid().mesh().vertices()[i])
            );
        }
    }
    // Disabling the bounded retriangulation preserves the original rejection.
    assert!(matches!(
        construct_lumen_bypass(
            &host.lumen,
            &host.topology.graph,
            graft,
            &Boolmesh,
            LumenBypassOptions {
                graft: BypassOptions {
                    boolean: BooleanOptions {
                        maximum_repair_work: 0,
                        ..Default::default()
                    },
                    ..Default::default()
                },
                ..Default::default()
            }
        ),
        Err(hemo_core::Error::InvalidInput(
            "self-intersecting or touching surface triangles"
        ))
    ));
    assert!(matches!(
        construct_lumen_bypass(
            &host.lumen,
            &host.topology.graph,
            graft,
            &Boolmesh,
            LumenBypassOptions {
                graft: BypassOptions {
                    boolean: BooleanOptions {
                        maximum_repair_work: 1,
                        ..Default::default()
                    },
                    ..Default::default()
                },
                ..Default::default()
            }
        ),
        Err(hemo_core::Error::ResourceLimit("planar remesh work"))
    ));
    assert_eq!(
        serde_json::to_value(host.lumen.solid().mesh()).unwrap(),
        before
    );
}
