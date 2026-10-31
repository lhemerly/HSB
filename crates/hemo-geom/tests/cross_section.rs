use hemo_core::Error;
use hemo_geom::{
    HalfEdgeMesh, Point3, TriangleMesh, Vector3,
    cross_section::{SectionOptions, measure},
};
use std::f64::consts::{PI, TAU};

fn prisms(specs: &[(f64, f64, f64, f64)], n: usize) -> HalfEdgeMesh {
    let mut vertices = Vec::new();
    let mut faces = Vec::new();
    for &(cx, cy, a, b) in specs {
        let base = vertices.len() as u32;
        for z in [0., 0.04] {
            for i in 0..n {
                let t = TAU * i as f64 / n as f64;
                vertices.push(Point3::new(cx + a * t.cos(), cy + b * t.sin(), z));
            }
        }
        for i in 0..n as u32 {
            let j = (i + 1) % n as u32;
            let k = base + i;
            let l = base + j;
            let top = n as u32;
            faces.extend([[k, l, l + top], [k, l + top, k + top]]);
        }
    }
    HalfEdgeMesh::new(TriangleMesh::new(vertices, faces).unwrap()).unwrap()
}
fn options() -> SectionOptions {
    SectionOptions {
        tolerance_m: 1e-11,
        ..SectionOptions::default()
    }
}
fn area(a: f64, b: f64, n: usize) -> f64 {
    n as f64 * 0.5 * a * b * (TAU / n as f64).sin()
}

#[test]
fn noncircular_area_matches_polygon_and_converges_to_ellipse() {
    let (a, b) = (0.004, 0.002);
    let mut previous = f64::INFINITY;
    for n in [12, 24, 48, 96] {
        let mesh = prisms(&[(0., 0., a, b)], n);
        let x = measure(&mesh, Point3::new(0., 0., 0.02), Vector3::z(), options()).unwrap();
        assert!((x.area_m2 - area(a, b, n)).abs() < 1e-17);
        assert_eq!(x.contour_count, 1);
        assert_eq!(x.selected_segments, 2 * n);
        let err = (x.area_m2 - PI * a * b).abs();
        assert!(err < previous);
        previous = err;
        assert!(x.equivalent_radius_m > b && x.equivalent_radius_m < a);
    }
    assert!(previous / (PI * a * b) < 0.001);
}

#[test]
fn oblique_section_and_rigid_transform_preserve_area() {
    let mesh = prisms(&[(0., 0., 0.004, 0.002)], 48);
    let p = Point3::new(0., 0., 0.02);
    let n = Vector3::new(0.3, 0.2, 1.0);
    let x = measure(&mesh, p, n, options()).unwrap();
    assert!((x.area_m2 / (area(0.004, 0.002, 48) * n.norm() / n.z) - 1.).abs() < 1e-12);
    let rotate = nalgebra::Rotation3::from_euler_angles(0.4, -0.7, 0.2);
    let shift = Vector3::new(2., -3., 1.);
    let vertices = mesh
        .mesh()
        .vertices()
        .iter()
        .map(|x| Point3::from(rotate * x.coords + shift))
        .collect();
    let moved =
        HalfEdgeMesh::new(TriangleMesh::new(vertices, mesh.mesh().triangles().to_vec()).unwrap())
            .unwrap();
    let y = measure(
        &moved,
        Point3::from(rotate * p.coords + shift),
        rotate * n,
        options(),
    )
    .unwrap();
    assert!((x.area_m2 / y.area_m2 - 1.).abs() < 1e-11);
    assert!((x.perimeter_m / y.perimeter_m - 1.).abs() < 1e-11);
}

#[test]
fn selects_one_disjoint_contour_and_rejects_nested_or_outside() {
    let mesh = prisms(&[(0., 0., 0.004, 0.002), (0.02, 0., 0.003, 0.001)], 32);
    let x = measure(&mesh, Point3::new(0.02, 0., 0.02), Vector3::z(), options()).unwrap();
    assert_eq!(x.contour_count, 2);
    assert!((x.area_m2 - area(0.003, 0.001, 32)).abs() < 1e-17);
    assert!(measure(&mesh, Point3::new(0.01, 0., 0.02), Vector3::z(), options()).is_err());
    let nested = prisms(&[(0., 0., 0.004, 0.004), (0., 0., 0.001, 0.001)], 32);
    assert!(matches!(
        measure(
            &nested,
            Point3::new(0.002, 0., 0.02),
            Vector3::z(),
            options()
        ),
        Err(Error::Unsupported(_))
    ));
}

#[test]
fn rejects_ambiguous_geometry_and_enforces_limits() {
    let mesh = prisms(&[(0., 0., 0.004, 0.002)], 32);
    let p = Point3::new(0., 0., 0.02);
    assert!(measure(&mesh, Point3::new(0., 0., 0.), Vector3::z(), options()).is_err());
    assert!(measure(&mesh, Point3::new(0.004, 0., 0.02), Vector3::z(), options()).is_err());
    assert!(measure(&mesh, p, Vector3::zeros(), options()).is_err());
    assert!(measure(&mesh, p, Vector3::new(f64::NAN, 0., 1.), options()).is_err());
    let mut o = options();
    o.maximum_faces = 1;
    assert!(matches!(
        measure(&mesh, p, Vector3::z(), o),
        Err(Error::ResourceLimit(_))
    ));
    let mut o = options();
    o.maximum_segments = 3;
    assert!(matches!(
        measure(&mesh, p, Vector3::z(), o),
        Err(Error::ResourceLimit(_))
    ));
    let mut o = options();
    o.maximum_pair_checks = 10;
    assert!(matches!(
        measure(&mesh, p, Vector3::z(), o),
        Err(Error::ResourceLimit(_))
    ));
    let mut triangles = mesh.mesh().triangles().to_vec();
    triangles.drain(0..2);
    let open =
        HalfEdgeMesh::new(TriangleMesh::new(mesh.mesh().vertices().to_vec(), triangles).unwrap())
            .unwrap();
    assert!(measure(&open, p, Vector3::z(), options()).is_err());
}

#[test]
fn rejects_crossing_polygon_and_small_tolerance_for_large_coordinates() {
    let ring = [[0., 0.], [0.004, 0.003], [0., 0.004], [0.003, 0.]];
    let mut vertices = Vec::new();
    for z in [0., 0.04] {
        for xy in ring {
            vertices.push(Point3::new(xy[0], xy[1], z));
        }
    }
    let mut faces = Vec::new();
    for i in 0..4u32 {
        let j = (i + 1) % 4;
        faces.extend([[i, j, j + 4], [i, j + 4, i + 4]]);
    }
    let crossed = HalfEdgeMesh::new(TriangleMesh::new(vertices, faces).unwrap()).unwrap();
    assert!(
        measure(
            &crossed,
            Point3::new(0.001, 0.001, 0.02),
            Vector3::z(),
            options()
        )
        .is_err()
    );
    let mesh = prisms(&[(0., 0., 0.004, 0.002)], 16);
    let shift = Vector3::new(1e5, 0., 0.);
    let vertices = mesh.mesh().vertices().iter().map(|p| p + shift).collect();
    let shifted =
        HalfEdgeMesh::new(TriangleMesh::new(vertices, mesh.mesh().triangles().to_vec()).unwrap())
            .unwrap();
    assert!(
        measure(
            &shifted,
            Point3::new(1e5, 0., 0.02),
            Vector3::z(),
            options()
        )
        .is_err()
    );
}

#[test]
fn concave_contour_is_measured_without_convex_hull_inflation() {
    let ring = [
        [0., 0.],
        [0.004, 0.],
        [0.004, 0.001],
        [0.001, 0.001],
        [0.001, 0.004],
        [0., 0.004],
    ];
    let mut vertices = Vec::new();
    for z in [0., 0.04] {
        for p in ring {
            vertices.push(Point3::new(p[0], p[1], z));
        }
    }
    let mut triangles = Vec::new();
    for i in 0..6u32 {
        let j = (i + 1) % 6;
        triangles.extend([[i, j, j + 6], [i, j + 6, i + 6]]);
    }
    let mesh = HalfEdgeMesh::new(TriangleMesh::new(vertices, triangles).unwrap()).unwrap();
    let result = measure(
        &mesh,
        Point3::new(0.0005, 0.003, 0.02),
        Vector3::z(),
        options(),
    )
    .unwrap();
    assert!((result.area_m2 - 7e-6).abs() < 1e-18);
    assert!(
        measure(
            &mesh,
            Point3::new(0.003, 0.003, 0.02),
            Vector3::z(),
            options()
        )
        .is_err()
    );
}
