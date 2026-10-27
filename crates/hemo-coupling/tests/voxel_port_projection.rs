#![cfg(feature = "voxel-geometry")]
use hemo_coupling::voxel_port_projection::{Input, diagnose};
use hemo_geom::voxel_links::FaceLabel;
use hemo_solver_3d::voxel::sparse::pressure::BoundaryNode;

fn node(a: [u32; 3], b: [u32; 3], port_id: u32) -> BoundaryNode {
    let idx = |v: [u32; 3]| (v[2] * 6 + v[1]) * 6 + v[0];
    BoundaryNode {
        dense_index: idx(a),
        adjacent_interior_dense_index: idx(b),
        port_id,
    }
}
fn inputs<'a>(
    area: &'a [[f64; 3]],
    labels: &'a [FaceLabel],
    nodes: &'a [BoundaryNode],
    ports: &'a [u32],
    h: f64,
) -> Input<'a> {
    Input {
        dimensions: [6; 3],
        spacing_m: h,
        face_area_vectors_m2: area,
        face_labels: labels,
        nodes,
        port_ids: ports,
    }
}
#[test]
fn axial_and_oblique_components_and_scale_are_explicit() {
    let areas = [[2., 0., 0.], [0., -3., 4.], [1., 0., 0.]];
    let labels = [FaceLabel::Port(2), FaceLabel::Port(3), FaceLabel::Wall];
    let nodes = [
        node([1, 1, 1], [2, 1, 1], 2),
        node([1, 2, 1], [2, 2, 1], 2),
        node([3, 2, 2], [3, 3, 2], 3),
        node([3, 2, 3], [3, 2, 4], 3),
    ];
    let result = diagnose(inputs(&areas, &labels, &nodes, &[3, 2], 0.5), || false).unwrap();
    assert_eq!(result.iter().map(|r| r.port_id).collect::<Vec<_>>(), [2, 3]);
    let a = &result[0];
    assert_eq!(a.source_area_m2, 2.);
    assert_eq!(a.projected_area_m2, [2., 0., 0.]);
    assert_eq!(a.node_axis_counts, [2, 0, 0]);
    assert_eq!(a.node_area_proxy_m2, [0.5, 0., 0.]);
    assert_eq!(a.proxy_to_projection, [Some(0.25), None, None]);
    assert_eq!(a.source_area_in_grid_squares, 8.);
    let b = &result[1];
    assert_eq!(b.source_area_m2, 5.);
    assert_eq!(b.projected_area_m2, [0., 3., 4.]);
    assert_eq!(b.node_axis_counts, [0, 1, 1]);
    assert_eq!(
        b.proxy_to_projection,
        [None, Some(0.25 / 3.), Some(0.25 / 4.)]
    );
    let no_nodes = diagnose(inputs(&areas, &labels, &[], &[2, 3], 0.5), || false).unwrap();
    assert_eq!(no_nodes[0].node_axis_counts, [0, 0, 0]);
    assert_eq!(no_nodes[0].proxy_to_projection, [Some(0.), None, None]);
    let finer = diagnose(inputs(&areas, &labels, &nodes, &[2, 3], 0.25), || false).unwrap();
    assert_eq!(
        finer[0].source_area_in_grid_squares,
        4. * a.source_area_in_grid_squares
    );
    assert_eq!(finer[0].node_area_proxy_m2[0], a.node_area_proxy_m2[0] / 4.);
}
#[test]
fn invalid_inputs_and_cancellation_are_rejected() {
    let labels = [FaceLabel::Port(2)];
    let areas = [[1., 0., 0.]];
    let nodes = [node([1, 1, 1], [2, 1, 1], 2)];
    let ports = [2];
    assert!(diagnose(inputs(&areas, &labels, &nodes, &ports, 0.5), || true).is_err());
    assert!(
        diagnose(
            inputs(&[[f64::NAN, 0., 0.]], &labels, &nodes, &ports, 0.5),
            || false
        )
        .is_err()
    );
    assert!(
        diagnose(
            inputs(&[[0., 0., 0.]], &labels, &nodes, &ports, 0.5),
            || false
        )
        .is_err()
    );
    assert!(diagnose(inputs(&areas, &labels, &nodes, &ports, 0.), || false).is_err());
    assert!(diagnose(inputs(&areas, &labels, &nodes, &[2, 2], 0.5), || false).is_err());
    assert!(
        diagnose(
            inputs(&areas, &labels, &[nodes[0], nodes[0]], &ports, 0.5),
            || false
        )
        .is_err()
    );
    assert!(
        diagnose(
            inputs(
                &areas,
                &labels,
                &[node([1, 1, 1], [2, 2, 1], 2)],
                &ports,
                0.5
            ),
            || false
        )
        .is_err()
    );
    assert!(
        diagnose(
            inputs(
                &areas,
                &labels,
                &[node([0, 1, 1], [5, 0, 1], 2)],
                &ports,
                0.5
            ),
            || false
        )
        .is_err()
    );
    assert!(diagnose(inputs(&areas, &labels, &nodes, &[3], 0.5), || false).is_err());
    assert!(
        diagnose(
            inputs(&areas, &[FaceLabel::Unspecified], &nodes, &ports, 0.5),
            || false
        )
        .is_err()
    );
}
