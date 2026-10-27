use hemo_core::Error;
use hemo_geom::{
    Point3,
    tetra_port_graph::{Limits, analyze},
    volume::TetrahedralMesh,
    voxel_links::FaceLabel,
};
use std::cell::Cell;
fn fixture() -> TetrahedralMesh {
    let p = vec![
        Point3::new(0., 0., 0.),
        Point3::new(1., 0., 0.),
        Point3::new(0., 1., 0.),
        Point3::new(0., 0., 1.),
        Point3::new(0., 0., -1.),
        Point3::new(3., 0., 0.),
        Point3::new(4., 0., 0.),
        Point3::new(3., 1., 0.),
        Point3::new(3., 0., 1.),
    ];
    TetrahedralMesh::new(
        p,
        vec![[0, 1, 2, 3], [0, 2, 1, 4], [5, 6, 7, 8]],
        Default::default(),
        || false,
    )
    .unwrap()
}
#[test]
fn face_components_and_split_port() {
    let m = fixture();
    let mut labels = vec![FaceLabel::Wall; m.boundary_faces().len()];
    let first = m
        .boundary_faces()
        .iter()
        .position(|f| f.cell() == 0)
        .unwrap();
    let second = m
        .boundary_faces()
        .iter()
        .position(|f| f.cell() == 1)
        .unwrap();
    let other = m
        .boundary_faces()
        .iter()
        .position(|f| f.cell() == 2)
        .unwrap();
    labels[first] = FaceLabel::Port(1);
    labels[second] = FaceLabel::Port(2);
    labels[other] = FaceLabel::Port(1);
    let g = analyze(&m, &labels, &[1, 2, 3], Limits::default(), || false).unwrap();
    assert_eq!(g.component_by_cell, vec![0, 0, 1]);
    assert_eq!(
        g.components.iter().map(|c| c.cells).collect::<Vec<_>>(),
        vec![2, 1]
    );
    assert_eq!(g.ports[0].components, vec![0, 1]);
    assert_eq!(g.ports[0].faces, 2);
    assert_eq!(g.ports[1].components, vec![0]);
    assert!(g.ports[2].components.is_empty());
    assert_eq!(g.witness_edges.len(), 1);
    let mut edge = g.witness_edges[0];
    edge.sort();
    assert_eq!(edge, [0, 1]);
}
#[test]
fn no_shared_face_means_disconnected() {
    let m = fixture();
    let labels = vec![FaceLabel::Wall; m.boundary_faces().len()];
    let g = analyze(&m, &labels, &[], Limits::default(), || false).unwrap();
    assert_eq!(g.components.len(), 2);
}
#[test]
fn rejects_bad_labels_limits_and_cancel() {
    let m = fixture();
    let mut labels = vec![FaceLabel::Wall; m.boundary_faces().len()];
    assert!(
        analyze(
            &m,
            &labels[..labels.len() - 1],
            &[1],
            Limits::default(),
            || false
        )
        .is_err()
    );
    assert!(analyze(&m, &labels, &[1, 1], Limits::default(), || false).is_err());
    labels[0] = FaceLabel::Port(2);
    assert!(analyze(&m, &labels, &[1], Limits::default(), || false).is_err());
    labels[0] = FaceLabel::Unspecified;
    assert!(analyze(&m, &labels, &[1], Limits::default(), || false).is_err());
    labels[0] = FaceLabel::Wall;
    assert!(matches!(
        analyze(
            &m,
            &labels,
            &[],
            Limits {
                maximum_cells: 2,
                ..Default::default()
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        analyze(
            &m,
            &labels,
            &[],
            Limits {
                maximum_face_records: 11,
                ..Default::default()
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    let calls = Cell::new(0);
    assert!(matches!(
        analyze(&m, &labels, &[], Limits::default(), || {
            calls.set(calls.get() + 1);
            calls.get() > 2
        }),
        Err(Error::Cancelled)
    ));
}
