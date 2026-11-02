use hemo_core::Error;
use hemo_geom::{
    Point3,
    volume::{TetrahedralMesh, VolumeLimits},
};
use std::cell::Cell;

fn points() -> Vec<Point3<f64>> {
    vec![
        Point3::origin(),
        Point3::new(1., 0., 0.),
        Point3::new(0., 1., 0.),
        Point3::new(0., 0., 1.),
    ]
}
fn make(p: Vec<Point3<f64>>, t: Vec<[u32; 4]>) -> hemo_core::Result<TetrahedralMesh> {
    TetrahedralMesh::new(p, t, Default::default(), || false)
}

#[test]
fn explicit_solid_complex_preserves_edge_attached_bodies_and_element_checks() {
    let mut p = points();
    p.extend([Point3::new(0., -1., 0.), Point3::new(0., 0., -1.)]);
    let cells = vec![[0, 1, 2, 3], [0, 1, 4, 5]];
    assert!(make(p.clone(), cells.clone()).is_err());
    let m = TetrahedralMesh::new_solid_face_complex(
        p.clone(),
        cells.clone(),
        Default::default(),
        || false,
    )
    .unwrap();
    assert_eq!(m.vertices_m(), p);
    assert_eq!(m.cells(), cells);
    assert_eq!(m.boundary_faces().len(), 8);
    assert!((m.cell_geometry().iter().map(|g| g.volume_m3()).sum::<f64>() - 1. / 3.).abs() < 1e-15);
    for face in m.boundary_faces() {
        let center = m.cells()[face.cell() as usize]
            .iter()
            .map(|&v| p[v as usize].coords)
            .sum::<hemo_geom::Vector3<f64>>()
            / 4.;
        let a = p[face.vertices()[0] as usize];
        assert!(hemo_geom::Vector3::from(face.outward_normal()).dot(&(center - a.coords)) < 0.);
    }
    assert!(
        TetrahedralMesh::new_solid_face_complex(
            p,
            vec![[0, 1, 2, 3], [0, 1, 2, 3]],
            Default::default(),
            || false,
        )
        .is_err()
    );
}

#[test]
fn all_cell_permutations_preserve_shape_gradients_and_outward_boundary() {
    let base = make(points(), vec![[0, 1, 2, 3]]).unwrap();
    for a in 0..4 {
        for b in 0..4 {
            for c in 0..4 {
                for d in 0..4 {
                    let ids = [a, b, c, d];
                    let mut sorted = ids;
                    sorted.sort_unstable();
                    if sorted != [0, 1, 2, 3] {
                        continue;
                    }
                    let mesh = make(points(), vec![ids]).unwrap();
                    assert!((mesh.cell_geometry()[0].volume_m3() - 1. / 6.).abs() < 1e-15);
                    let grad = mesh.cell_geometry()[0].basis_gradients_per_meter();
                    for row in 0..3 {
                        for (col, _) in grad[0].iter().enumerate() {
                            let value: f64 = (0..4)
                                .map(|i| mesh.vertices_m()[ids[i] as usize][row] * grad[i][col])
                                .sum();
                            assert!((value - if row == col { 1. } else { 0. }).abs() < 1e-14);
                        }
                    }
                    for (f, g) in mesh.boundary_faces().iter().zip(base.boundary_faces()) {
                        assert_eq!(f.vertices(), g.vertices());
                        assert_eq!(f.outward_normal(), g.outward_normal());
                        let [a, b, c] = f.vertices().map(|i| mesh.vertices_m()[i as usize]);
                        let center = Point3::from((a.coords + b.coords + c.coords) / 3.);
                        let interior = Point3::new(0.25, 0.25, 0.25);
                        let n = hemo_geom::Vector3::from(f.outward_normal());
                        assert!(n.dot(&(interior - center)) < 0.);
                    }
                    let surface = mesh.boundary_surface().unwrap();
                    assert_eq!(surface.volume_vertex_indices, vec![0, 1, 2, 3]);
                    assert_eq!(
                        surface.mesh.triangles(),
                        base.boundary_surface().unwrap().mesh.triangles()
                    );
                }
            }
        }
    }
}

#[test]
fn internal_faces_are_removed_and_disjoint_components_are_supported() {
    let mut p = points();
    p.push(Point3::new(0., 0., -1.));
    let mesh = make(p, vec![[0, 1, 2, 3], [0, 2, 1, 4]]).unwrap();
    assert_eq!(mesh.boundary_faces().len(), 6);
    assert!(!mesh.boundary_faces().iter().any(|f| {
        let mut v = f.vertices();
        v.sort_unstable();
        v == [0, 1, 2]
    }));
    let mut p = points();
    p.extend(
        points()
            .into_iter()
            .map(|p| p + hemo_geom::Vector3::new(3., 0., 0.)),
    );
    let mesh = make(p, vec![[0, 1, 2, 3], [4, 5, 6, 7]]).unwrap();
    assert_eq!(mesh.boundary_faces().len(), 8);
    assert!(
        (mesh
            .cell_geometry()
            .iter()
            .map(|c| c.volume_m3())
            .sum::<f64>()
            - 1. / 3.)
            .abs()
            < 1e-15
    );
}

#[test]
fn volume_admission_rejects_invalid_elements_faces_and_boundary_vertex_fans() {
    assert!(make(points(), vec![[0, 1, 2, 4]]).is_err());
    assert!(make(points(), vec![[0, 1, 1, 3]]).is_err());
    assert!(make(points(), vec![[0, 1, 2, 3]; 2]).is_err());
    let mut p = points();
    p[3].z = 0.;
    assert!(make(p, vec![[0, 1, 2, 3]]).is_err());
    let mut p = points();
    p[3].z = 1e-15;
    assert!(make(p, vec![[0, 1, 2, 3]]).is_err());
    let mut p = points();
    p[3].z = f64::NAN;
    assert!(make(p, vec![[0, 1, 2, 3]]).is_err());
    let mut p = points();
    p[3] = p[2];
    assert!(make(p, vec![[0, 1, 2, 3]]).is_err());
    let mut p = points();
    p.push(Point3::new(5., 5., 5.));
    assert!(make(p, vec![[0, 1, 2, 3]]).is_err());
    let mut p = points();
    p.push(Point3::new(0.1, 0.1, 2.));
    assert!(matches!(
        make(p.clone(), vec![[0, 1, 2, 3], [0, 1, 2, 4]]),
        Err(Error::InvalidInput("duplicate or same-side tetrahedra"))
    ));
    p.push(Point3::new(0., 0., -1.));
    assert!(matches!(
        make(p, vec![[0, 1, 2, 3], [0, 1, 2, 4], [0, 1, 2, 5]]),
        Err(Error::InvalidInput("nonmanifold tetrahedral face"))
    ));
    let mut p = points();
    p.extend([
        Point3::new(-1., 0., 0.),
        Point3::new(0., -1., 0.),
        Point3::new(0., 0., -1.),
    ]);
    assert!(matches!(
        make(p, vec![[0, 1, 2, 3], [0, 4, 5, 6]]),
        Err(Error::InvalidInput("disconnected vertex fan"))
    ));
}

#[test]
fn volume_limits_and_cancellation_return_no_mesh() {
    let limits = [
        VolumeLimits {
            maximum_vertices: 3,
            ..Default::default()
        },
        VolumeLimits {
            maximum_cells: 0,
            ..Default::default()
        },
        VolumeLimits {
            maximum_face_records: 3,
            ..Default::default()
        },
        VolumeLimits {
            minimum_relative_determinant: f64::NAN,
            ..Default::default()
        },
    ];
    for limit in limits {
        assert!(TetrahedralMesh::new(points(), vec![[0, 1, 2, 3]], limit, || false).is_err());
    }
    assert!(matches!(
        TetrahedralMesh::new(points(), vec![[0, 1, 2, 3]], Default::default(), || true),
        Err(Error::Cancelled)
    ));
    let calls = Cell::new(0);
    assert!(matches!(
        TetrahedralMesh::new(points(), vec![[0, 1, 2, 3]], Default::default(), || {
            calls.set(calls.get() + 1);
            calls.get() == 3
        }),
        Err(Error::Cancelled)
    ));
}
