use hemo_core::Error;
use hemo_geom::{
    Point3,
    tetra_exclusion_graph::analyze_excluding,
    tetra_port_graph::{Limits, analyze},
    volume::TetrahedralMesh,
    voxel_links::FaceLabel,
};

fn fixture() -> TetrahedralMesh {
    let p = vec![
        Point3::new(0., 0., 0.),
        Point3::new(1., 0., 0.),
        Point3::new(0., 1., 0.),
        Point3::new(0., 0., 1.),
        Point3::new(0., 0., -1.),
        Point3::new(0., -1., 0.),
        Point3::new(3., 0., 0.),
        Point3::new(4., 0., 0.),
        Point3::new(3., 1., 0.),
        Point3::new(3., 0., 1.),
    ];
    TetrahedralMesh::new(
        p,
        vec![[0, 1, 2, 3], [0, 2, 1, 4], [0, 1, 3, 5], [6, 7, 8, 9]],
        Default::default(),
        || false,
    )
    .unwrap()
}

#[test]
fn exclusion_exposes_exact_shared_faces_and_lost_ports() {
    let mesh = fixture();
    let mut labels = vec![FaceLabel::Wall; mesh.boundary_faces().len()];
    for (cell, id) in [(0, 1), (1, 2), (2, 3), (3, 4)] {
        let i = mesh
            .boundary_faces()
            .iter()
            .position(|f| f.cell() == cell)
            .unwrap();
        labels[i] = FaceLabel::Port(id);
    }
    let g = analyze_excluding(
        &mesh,
        &labels,
        &[1, 2, 3, 4],
        &[0],
        Limits::default(),
        10,
        || false,
    )
    .unwrap();
    assert_eq!(g.component_by_cell, vec![None, Some(0), Some(1), Some(2)]);
    assert_eq!(
        g.components.iter().map(|c| c.cells).collect::<Vec<_>>(),
        [1, 1, 1]
    );
    assert_eq!(g.exposed_faces.len(), 2);
    assert_eq!(
        g.exposed_faces
            .iter()
            .map(|x| x.vertices)
            .collect::<Vec<_>>(),
        vec![[0, 1, 2], [0, 1, 3]]
    );
    assert!(
        g.exposed_faces
            .iter()
            .all(|x| x.excluded_cell == 0 && (x.active_cell == 1 || x.active_cell == 2))
    );
    assert_eq!(g.excluded_port_faces.get(&1), Some(&1));
    assert!(g.ports[0].components.is_empty());
    assert_eq!(g.ports[1].components, vec![0]);
    assert_eq!(g.ports[2].components, vec![1]);
    assert_eq!(g.ports[3].components, vec![2]);
    assert_eq!(g.excluded_boundary_faces, 2);
    assert!(g.witness_edges.is_empty());
}

#[test]
fn empty_exclusion_matches_original_graph_and_order_is_irrelevant() {
    let mesh = fixture();
    let labels = vec![FaceLabel::Wall; mesh.boundary_faces().len()];
    let old = analyze(&mesh, &labels, &[], Limits::default(), || false).unwrap();
    let g = analyze_excluding(&mesh, &labels, &[], &[], Limits::default(), 100, || false).unwrap();
    assert_eq!(
        g.component_by_cell,
        old.component_by_cell
            .iter()
            .map(|&x| Some(x))
            .collect::<Vec<_>>()
    );
    assert_eq!(g.components, old.components);
    assert_eq!(g.witness_edges, old.witness_edges);
    assert!(g.exposed_faces.is_empty());
    let a = analyze_excluding(&mesh, &labels, &[], &[1, 2], Limits::default(), 100, || {
        false
    })
    .unwrap();
    let b = analyze_excluding(&mesh, &labels, &[], &[2, 1], Limits::default(), 100, || {
        false
    })
    .unwrap();
    assert_eq!(a.component_by_cell, b.component_by_cell);
    assert_eq!(a.exposed_faces, b.exposed_faces);
}

#[test]
fn rejects_invalid_exclusions_labels_limits_and_cancellation() {
    let mesh = fixture();
    let mut labels = vec![FaceLabel::Wall; mesh.boundary_faces().len()];
    assert!(
        analyze_excluding(&mesh, &labels, &[], &[0, 0], Limits::default(), 10, || {
            false
        })
        .is_err()
    );
    assert!(
        analyze_excluding(&mesh, &labels, &[], &[99], Limits::default(), 10, || false).is_err()
    );
    assert!(
        analyze_excluding(
            &mesh,
            &labels,
            &[],
            &[0, 1, 2, 3],
            Limits::default(),
            10,
            || false
        )
        .is_err()
    );
    assert!(matches!(
        analyze_excluding(&mesh, &labels, &[], &[0], Limits::default(), 1, || false),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        analyze_excluding(
            &mesh,
            &labels,
            &[],
            &[],
            Limits {
                maximum_cells: 1,
                ..Default::default()
            },
            10,
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    labels[0] = FaceLabel::Port(7);
    assert!(analyze_excluding(&mesh, &labels, &[], &[], Limits::default(), 10, || false).is_err());
    labels[0] = FaceLabel::Unspecified;
    assert!(analyze_excluding(&mesh, &labels, &[], &[], Limits::default(), 10, || false).is_err());
    labels[0] = FaceLabel::Wall;
    let calls = std::cell::Cell::new(0usize);
    assert!(matches!(
        analyze_excluding(&mesh, &labels, &[], &[], Limits::default(), 10, || {
            calls.set(calls.get() + 1);
            calls.get() == 3
        }),
        Err(Error::Cancelled)
    ));
}
