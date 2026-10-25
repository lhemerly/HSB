#[path = "common/solids.rs"]
mod solids;
use hemo_core::Error;
use hemo_geom::{csg::*, embedding::validate_embedding, surface_ops::connected_components, *};
use solids::cube;
fn check_sources(result: &BooleanResult, a: &HalfEdgeMesh, b: &HalfEdgeMesh) {
    let mesh = result.surface.as_ref().unwrap().mesh();
    assert_eq!(result.sources.len(), mesh.triangles().len());
    for (i, source) in result.sources.iter().enumerate() {
        let original = match source.operand {
            Operand::Left => a,
            Operand::Right => b,
        };
        let [p, q, r] = original.mesh().triangle_points(source.triangle).unwrap();
        let normal = (q - p).cross(&(r - p)).normalize();
        for x in mesh.triangle_points(i).unwrap() {
            assert!((x - p).dot(&normal).abs() < 1e-8);
        }
    }
}
#[test]
fn boolean_overlap_volumes_and_source_support_match_analytic_cubes() {
    for (offset, size) in [
        (Vector3::zeros(), 1.0),
        (Vector3::new(3000., -2000., 1000.), 0.002),
    ] {
        let a = cube(
            Point3::from(offset),
            Point3::from(offset + Vector3::repeat(size)),
        );
        let b = cube(
            Point3::from(offset + Vector3::new(0.5 * size, 0., 0.)),
            Point3::from(offset + Vector3::new(1.5 * size, size, size)),
        );
        let old = a.mesh().vertices().to_vec();
        for (operation, volume) in [
            (BooleanOperation::Union, 1.5),
            (BooleanOperation::Intersection, 0.5),
            (BooleanOperation::Difference, 0.5),
        ] {
            let result = Boolmesh
                .compute(&a, &b, operation, Default::default())
                .unwrap();
            let s = result.surface.as_ref().unwrap();
            assert!(s.is_closed());
            assert!((s.signed_volume_m3().unwrap() / size.powi(3) - volume).abs() < 1e-8);
            check_sources(&result, &a, &b);
        }
        assert_eq!(old, a.mesh().vertices());
    }
}
#[test]
fn empty_coincident_disjoint_and_void_results_have_explicit_solid_semantics() {
    let a = cube(Point3::origin(), Point3::new(1., 1., 1.));
    let b = cube(Point3::new(2., 0., 0.), Point3::new(3., 1., 1.));
    assert!(
        Boolmesh
            .compute(&a, &b, BooleanOperation::Intersection, Default::default())
            .unwrap()
            .surface
            .is_none()
    );
    assert!(
        Boolmesh
            .compute(&a, &a, BooleanOperation::Difference, Default::default())
            .unwrap()
            .surface
            .is_none()
    );
    for op in [BooleanOperation::Union, BooleanOperation::Intersection] {
        let s = Boolmesh
            .compute(&a, &a, op, Default::default())
            .unwrap()
            .surface
            .unwrap();
        assert!((s.signed_volume_m3().unwrap() - 1.0).abs() < 1e-12);
    }
    let union = Boolmesh
        .compute(&a, &b, BooleanOperation::Union, Default::default())
        .unwrap()
        .surface
        .unwrap();
    assert_eq!(connected_components(&union).len(), 2);
    let inner = cube(Point3::new(0.25, 0.25, 0.25), Point3::new(0.75, 0.75, 0.75));
    let void = Boolmesh
        .compute(&a, &inner, BooleanOperation::Difference, Default::default())
        .unwrap()
        .surface
        .unwrap();
    assert_eq!(connected_components(&void).len(), 2);
    assert!((void.signed_volume_m3().unwrap() - 0.875).abs() < 1e-12);
    assert!(
        !SurfaceIndex::new(void.mesh())
            .contains(&void, Point3::new(0.5, 0.5, 0.5))
            .unwrap()
    );
    // Nested outward shells do not represent the same valid void.
    let mut points = a.mesh().vertices().to_vec();
    let offset = points.len() as u32;
    points.extend(inner.mesh().vertices());
    let mut faces = a.mesh().triangles().to_vec();
    faces.extend(
        inner
            .mesh()
            .triangles()
            .iter()
            .map(|t| t.map(|v| v + offset)),
    );
    let overlapping = HalfEdgeMesh::new(TriangleMesh::new(points, faces).unwrap()).unwrap();
    assert!(validate_solid(&overlapping, 1e-9, 10000).is_err());
}
#[test]
fn embedding_rejects_crossings_folded_neighbors_and_unindexed_contacts() {
    let a = [
        Point3::new(0., 0., 0.),
        Point3::new(1., 0., 0.),
        Point3::new(0., 1., 0.),
    ];
    for (b, valid) in [
        (
            [
                Point3::new(0., 0., 1.),
                Point3::new(1., 0., 1.),
                Point3::new(0., 1., 1.),
            ],
            true,
        ),
        (
            [
                Point3::new(0.2, 0.2, -1.),
                Point3::new(0.2, 0.2, 1.),
                Point3::new(0.8, 0.2, 0.),
            ],
            false,
        ),
        (
            [
                Point3::new(0., 0., 0.),
                Point3::new(-1., 0., 0.),
                Point3::new(0., -1., 0.),
            ],
            false,
        ),
    ] {
        let s = HalfEdgeMesh::new(
            TriangleMesh::new(a.into_iter().chain(b).collect(), vec![[0, 1, 2], [3, 4, 5]])
                .unwrap(),
        )
        .unwrap();
        assert_eq!(validate_embedding(&s, 1e-9, 10000).is_ok(), valid);
    }
    for (y, valid) in [(-1., true), (0.5, false)] {
        let mut points = a.to_vec();
        points.push(Point3::new(0.5, y, 0.));
        let s = HalfEdgeMesh::new(TriangleMesh::new(points, vec![[0, 1, 2], [1, 0, 3]]).unwrap())
            .unwrap();
        assert_eq!(validate_embedding(&s, 1e-9, 10000).is_ok(), valid);
    }
}
#[test]
fn invalid_orientation_open_surfaces_and_work_limits_fail_without_mutation() {
    let a = cube(Point3::origin(), Point3::new(1., 1., 1.));
    let reverse = HalfEdgeMesh::new(
        TriangleMesh::new(
            a.mesh().vertices().to_vec(),
            a.mesh()
                .triangles()
                .iter()
                .map(|t| [t[0], t[2], t[1]])
                .collect(),
        )
        .unwrap(),
    )
    .unwrap();
    assert!(validate_solid(&reverse, 1e-9, 10000).is_err());
    for options in [
        BooleanOptions {
            maximum_face_pairs: 100,
            ..Default::default()
        },
        BooleanOptions {
            maximum_validation_work: 1,
            ..Default::default()
        },
        BooleanOptions {
            maximum_output_triangles: 1,
            ..Default::default()
        },
    ] {
        assert!(matches!(
            Boolmesh.compute(&a, &a, BooleanOperation::Union, options),
            Err(Error::ResourceLimit(_))
        ));
    }
    let open = HalfEdgeMesh::new(
        TriangleMesh::new(
            vec![
                Point3::origin(),
                Point3::new(1., 0., 0.),
                Point3::new(0., 1., 0.),
            ],
            vec![[0, 1, 2]],
        )
        .unwrap(),
    )
    .unwrap();
    assert!(
        Boolmesh
            .compute(&open, &a, BooleanOperation::Union, Default::default())
            .is_err()
    );
    assert_eq!(a.mesh().triangles().len(), 12);
}

#[test]
fn intersection_bvh_finds_a_local_crossing_among_many_distant_components() {
    let mut vertices = Vec::new();
    let mut faces = Vec::new();
    for i in 0..32 {
        let x = 10.0 * i as f64;
        let index = vertices.len() as u32;
        vertices.extend([
            Point3::new(x, 0., 0.),
            Point3::new(x + 1., 0., 0.),
            Point3::new(x, 1., 0.),
        ]);
        faces.push([index, index + 1, index + 2]);
    }
    let separated =
        HalfEdgeMesh::new(TriangleMesh::new(vertices.clone(), faces.clone()).unwrap()).unwrap();
    assert!(validate_embedding(&separated, 1e-9, 10000).is_ok());
    let index = vertices.len() as u32;
    vertices.extend([
        Point3::new(0.2, 0.2, -1.),
        Point3::new(0.2, 0.2, 1.),
        Point3::new(0.8, 0.2, 0.),
    ]);
    faces.push([index, index + 1, index + 2]);
    let crossing = HalfEdgeMesh::new(TriangleMesh::new(vertices, faces).unwrap()).unwrap();
    assert!(validate_embedding(&crossing, 1e-9, 10000).is_err());
}
