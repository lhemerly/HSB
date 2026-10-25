use hemo_core::Error;
use hemo_geom::{csg::*, surface_ops::*, *};
use hemo_intervene::graft::*;
#[path = "common/graft.rs"]
mod common;
use common::fixture;

#[test]
fn spline_graft_creates_one_handle_preserves_ports_and_smooths_only_junctions() {
    let (host, graph, plan) = fixture();
    let points = host.mesh().vertices().to_vec();
    let faces = host.mesh().triangles().to_vec();
    let baseline = construct_bypass(
        &host,
        &graph,
        plan,
        &Boolmesh,
        BypassOptions {
            smoothing: JunctionSmoothing {
                iterations: 0,
                ..Default::default()
            },
            ..Default::default()
        },
    )
    .unwrap();
    let result =
        construct_bypass(&host, &graph, plan, &Boolmesh, BypassOptions::default()).unwrap();
    assert_eq!(host.mesh().vertices(), points);
    assert_eq!(host.mesh().triangles(), faces);
    assert_eq!(result.surface.boundary_loops().len(), 2);
    assert_eq!(result.boundary_mapping.len(), 2);
    for (i, &j) in result.boundary_mapping.iter().enumerate() {
        let original = host.boundary_loops()[i]
            .iter()
            .map(|&v| host.mesh().vertices()[v as usize])
            .collect::<Vec<_>>();
        let output = result.surface.boundary_loops()[j]
            .iter()
            .map(|&v| result.surface.mesh().vertices()[v as usize])
            .collect::<Vec<_>>();
        assert_eq!(original.len(), output.len());
        assert!(output.iter().all(|p| original.contains(p)));
    }
    let closed = cap_boundaries(&result.surface, Default::default()).unwrap();
    assert!(closed.is_closed());
    assert_eq!(connected_components(&closed).len(), 1);
    assert_eq!(
        closed.mesh().vertices().len() as i64 - closed.half_edges().len() as i64 / 2
            + closed.mesh().triangles().len() as i64,
        0
    );
    let index = SurfaceIndex::new(closed.mesh());
    for s in &result.graft_samples {
        assert!(index.contains(&closed, s.position_m).unwrap());
    }
    assert!(index.contains(&closed, Point3::new(0., 0., 0.02)).unwrap());
    assert!(
        !index
            .contains(&closed, Point3::new(0.004, 0., 0.02))
            .unwrap()
    );
    assert_eq!(result.smoothing.completed_iterations, 2);
    assert!(result.smoothing.moved_vertices > 0);
    assert!(result.smoothing.maximum_displacement_m <= 0.0001);
    assert!(result.smoothing.moved_vertices <= result.smoothing.selected_vertices);
    assert_eq!(
        baseline.surface.mesh().triangles(),
        result.surface.mesh().triangles()
    );
    let changed = baseline
        .surface
        .mesh()
        .vertices()
        .iter()
        .zip(result.surface.mesh().vertices())
        .filter(|(a, b)| a != b)
        .count();
    assert_eq!(changed, result.smoothing.moved_vertices);
    assert!(changed < result.surface.mesh().vertices().len() / 2);
    assert_eq!(
        result.face_sources.len(),
        result.surface.mesh().triangles().len()
    );
}
#[test]
fn disconnected_extra_contacts_and_invalid_landing_plans_do_not_mutate_host() {
    let (host, graph, mut plan) = fixture();
    let points = host.mesh().vertices().to_vec();
    plan.control_points_m = [Point3::new(0., 0., 0.015), Point3::new(0., 0., 0.025)];
    assert!(construct_bypass(&host, &graph, plan, &Boolmesh, Default::default()).is_err());
    plan.control_points_m = [Point3::new(0.012, 0., 0.01), Point3::new(-0.012, 0., 0.03)];
    assert!(construct_bypass(&host, &graph, plan, &Boolmesh, Default::default()).is_err());
    plan.proximal.normalized_s = 0.0;
    assert!(construct_bypass(&host, &graph, plan, &Boolmesh, Default::default()).is_err());
    plan.proximal.branch_id = 999;
    assert!(construct_bypass(&host, &graph, plan, &Boolmesh, Default::default()).is_err());
    assert_eq!(points, host.mesh().vertices());
}
struct Failure;
impl MeshBoolean for Failure {
    fn compute(
        &self,
        _: &HalfEdgeMesh,
        _: &HalfEdgeMesh,
        _: BooleanOperation,
        _: BooleanOptions,
    ) -> hemo_core::Result<BooleanResult> {
        Err(Error::Numerical("injected boolean failure"))
    }
}
#[test]
fn backend_failure_and_resolution_limits_preserve_host_geometry() {
    let (host, graph, plan) = fixture();
    let vertices = host.mesh().vertices().to_vec();
    assert!(matches!(
        construct_bypass(&host, &graph, plan, &Failure, Default::default()),
        Err(Error::Numerical("injected boolean failure"))
    ));
    assert!(
        construct_bypass(
            &host,
            &graph,
            plan,
            &Boolmesh,
            BypassOptions {
                boolean: BooleanOptions {
                    maximum_face_pairs: 100,
                    ..Default::default()
                },
                ..Default::default()
            }
        )
        .is_err()
    );
    assert_eq!(vertices, host.mesh().vertices());
}

#[test]
fn nonplanar_spline_and_rigid_coordinate_changes_preserve_bypass_geometry() {
    let (host, graph, mut plan) = fixture();
    plan.control_points_m = [
        Point3::new(0.012, 0.004, 0.01),
        Point3::new(0.012, -0.004, 0.03),
    ];
    let options = BypassOptions {
        smoothing: JunctionSmoothing {
            iterations: 0,
            ..Default::default()
        },
        ..Default::default()
    };
    let original = construct_bypass(&host, &graph, plan, &Boolmesh, options).unwrap();
    let transform = |p: Point3<f64>| Point3::new(p.z + 1.0, p.x - 2.0, p.y + 3.0);
    let moved = host
        .with_vertices(
            host.mesh()
                .vertices()
                .iter()
                .copied()
                .map(transform)
                .collect(),
        )
        .unwrap();
    let moved_graph = hemo_geom::centerline::CenterlineGraph::new(
        graph
            .nodes()
            .iter()
            .map(|n| hemo_geom::centerline::CenterlineNode {
                position_m: transform(n.position_m),
                radius_m: n.radius_m,
            })
            .collect(),
        graph.branches().to_vec(),
    )
    .unwrap();
    plan.control_points_m = plan.control_points_m.map(transform);
    let translated = construct_bypass(&moved, &moved_graph, plan, &Boolmesh, options).unwrap();
    let volume = |s: &HalfEdgeMesh| {
        cap_boundaries(s, Default::default())
            .unwrap()
            .signed_volume_m3()
            .unwrap()
    };
    assert!((volume(&translated.surface) / volume(&original.surface) - 1.0).abs() < 1e-7);
    assert_eq!(translated.boundary_mapping.len(), 2);
}
