#[path = "common/resection.rs"]
mod common;
#[path = "common/graft.rs"]
mod graft;
use hemo_geom::{centerline::*, csg::Boolmesh, lumen::*, surface_ops::*, *};
use hemo_intervene::{graft::construct_bypass, graft_topology::attach_graft, resection::*};

fn plane(z: f64) -> ClipPlane {
    ClipPlane::new(Point3::new(0.0, 0.0, z), Vector3::z()).unwrap()
}
#[test]
fn nonplanar_closures_and_plane_intersection_terminals_bind_to_one_patch() {
    let (surface, graph) = common::fixture();
    let before = serde_json::to_value(surface.mesh()).unwrap();
    for z in [0.025, 0.0255] {
        let out = construct_resection(
            &surface,
            &graph,
            &[
                plane(0.025),
                ClipPlane::new(Point3::new(0.0, 0.0, z), Vector3::new(1.0, 0.0, 1.0)).unwrap(),
            ],
            Default::default(),
        )
        .unwrap();
        assert_eq!(out.terminals.len(), 2);
        assert_eq!(out.patches.len(), 2);
        assert_eq!(out.plane_ids, vec![0, 1]);
        assert_eq!(out.diagnostics.retained_terminals, 1);
        assert_eq!(out.diagnostics.removed_terminals, 1);
        let terminal = out.terminals.iter().find(|t| t.at_end).unwrap();
        assert_eq!(
            out.patches[terminal.patch].kind,
            BoundaryKind::Cut { planes: vec![0, 1] }
        );
        assert!(
            out.topology
                .graph
                .nodes()
                .iter()
                .all(|n| (n.radius_m - 0.001).abs() < 1e-15)
        );
        assert_eq!(
            out.lumen.display_surface().unwrap().boundary_loops().len(),
            1
        );
        let next = resect_lumen(
            &out.lumen,
            &out.topology.graph,
            &[plane(0.021)],
            Default::default(),
        )
        .unwrap();
        assert_eq!(next.plane_ids, vec![2]);
        assert_eq!(next.terminals.len(), 2);
        assert!(
            next.lumen
                .face_roles()
                .iter()
                .all(|r| !matches!(r, LumenFace::CutPlane { plane: 0 | 1 }))
        );
        let terminal = next.terminals.iter().find(|t| t.at_end).unwrap();
        assert_eq!(
            next.patches[terminal.patch].kind,
            BoundaryKind::Cut { planes: vec![2] }
        );
        assert!((next.topology.graph.nodes()[terminal.node].position_m.z - 0.021).abs() < 1e-15);
    }
    assert_eq!(serde_json::to_value(surface.mesh()).unwrap(), before);
}
#[test]
fn cut_bypass_caps_match_every_terminal_and_disconnected_component() {
    let (surface, graph, plan) = graft::fixture();
    let geometry = construct_bypass(&surface, &graph, plan, &Boolmesh, Default::default()).unwrap();
    assert!(matches!(
        construct_resection(
            &geometry.surface,
            &graph,
            &[plane(0.023)],
            Default::default()
        ),
        Err(hemo_core::Error::InvalidInput(
            "mesh handle count and graph cycle rank disagree"
        ))
    ));
    let path = geometry
        .graft_samples
        .iter()
        .map(|p| CenterlineNode {
            position_m: p.position_m,
            radius_m: plan.lumen_radius.value,
        })
        .collect::<Vec<_>>();
    let graph = attach_graft(
        &graph,
        [plan.proximal, plan.distal],
        &path,
        Default::default(),
    )
    .unwrap()
    .graph;
    for (cuts, components, terminals, ports) in [
        (vec![plane(0.023)], 1, 3, 1),
        (
            vec![
                plane(0.025),
                ClipPlane::new(Point3::new(0.0, 0.0, 0.015), -Vector3::z()).unwrap(),
            ],
            2,
            4,
            0,
        ),
        (
            vec![ClipPlane::new(Point3::new(0.006, 0.0, 0.0), Vector3::x()).unwrap()],
            1,
            4,
            2,
        ),
    ] {
        let out =
            construct_resection(&geometry.surface, &graph, &cuts, Default::default()).unwrap();
        assert_eq!(out.topology.components.len(), components);
        assert_eq!(connected_components(out.lumen.solid()).len(), components);
        assert_eq!(out.terminals.len(), terminals);
        assert_eq!(out.patches.len(), terminals);
        assert_eq!(
            out.lumen.display_surface().unwrap().boundary_loops().len(),
            ports
        );
        assert_eq!(
            out.terminals
                .iter()
                .map(|t| t.patch)
                .collect::<std::collections::BTreeSet<_>>()
                .len(),
            terminals
        );
    }
}
#[test]
fn unrepresented_caps_wrong_terminal_locations_and_work_limits_fail_atomically() {
    let (surface, graph) = common::fixture();
    let before = serde_json::to_value(surface.mesh()).unwrap();
    // A lateral cut intersects physical wall but no centerline: its new cap
    // cannot silently become an unrelated closed solver port.
    assert!(
        construct_resection(
            &surface,
            &graph,
            &[ClipPlane::new(Point3::new(0.0005, 0.0, 0.0), Vector3::x()).unwrap()],
            Default::default()
        )
        .is_err()
    );
    assert!(matches!(
        construct_resection(
            &surface,
            &graph,
            &[ClipPlane::new(Point3::new(5e-9, 0.0, 0.0), Vector3::x()).unwrap()],
            Default::default()
        ),
        Err(hemo_core::Error::InvalidInput(
            "graph terminal touches a boundary patch rim"
        ))
    ));
    let missing = CenterlineGraph::new(
        vec![
            CenterlineNode {
                position_m: Point3::new(0.0, 0.0, 0.005),
                radius_m: 0.001,
            },
            CenterlineNode {
                position_m: Point3::new(0.0, 0.0, 0.035),
                radius_m: 0.001,
            },
        ],
        vec![Branch {
            id: 7,
            nodes: vec![0, 1],
        }],
    )
    .unwrap();
    assert!(construct_resection(&surface, &missing, &[plane(0.025)], Default::default()).is_err());
    for options in [
        ResectionOptions {
            maximum_correspondence_work: 1,
            ..Default::default()
        },
        ResectionOptions {
            maximum_boundary_patches: 1,
            ..Default::default()
        },
        ResectionOptions {
            matching_tolerance_m: 0.001,
            ..Default::default()
        },
    ] {
        assert!(construct_resection(&surface, &graph, &[plane(0.025)], options).is_err());
    }
    let valid = construct_resection(&surface, &graph, &[plane(0.025)], Default::default()).unwrap();
    let work = valid.diagnostics.correspondence_work;
    construct_resection(
        &surface,
        &graph,
        &[plane(0.025)],
        ResectionOptions {
            maximum_correspondence_work: work,
            ..Default::default()
        },
    )
    .unwrap();
    assert!(
        construct_resection(
            &surface,
            &graph,
            &[plane(0.025)],
            ResectionOptions {
                maximum_correspondence_work: work - 1,
                ..Default::default()
            }
        )
        .is_err()
    );
    assert_eq!(serde_json::to_value(surface.mesh()).unwrap(), before);
}
