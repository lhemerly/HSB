use hemo_core::Error;
use hemo_geom::{embedding::validate_embedding, planar_remesh::*, *};

fn patch(height: f64, lift: f64) -> HalfEdgeMesh {
    HalfEdgeMesh::new(
        TriangleMesh::new(
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(1.0, 0.0, 0.0),
                Point3::new(0.25, height, 0.0),
                Point3::new(0.5, 1.0, lift),
            ],
            vec![[0, 1, 2], [1, 0, 3]],
        )
        .unwrap(),
    )
    .unwrap()
}
#[test]
fn planar_diagonal_flip_preserves_coordinates_boundary_area_and_orientation() {
    let source = patch(-1e-10, 0.0);
    let output = improve_thin_triangles(&source, Default::default()).unwrap();
    assert_eq!(output.diagnostics.flips, 1);
    assert_eq!(output.surface.mesh().vertices(), source.mesh().vertices());
    assert_eq!(output.surface.boundary_loops(), source.boundary_loops());
    assert_eq!(output.surface.mesh().triangles().len(), 2);
    assert!((output.surface.mesh().surface_area_m2() - 0.50000000005).abs() < 1e-15);
    for f in 0..2 {
        let [a, b, c] = output.surface.mesh().triangle_points(f).unwrap();
        assert!((b - a).cross(&(c - a)).z < -0.2);
    }
    validate_embedding(&output.surface, 1e-9, 10000).unwrap();
    assert_eq!(source.mesh().triangles(), &[[0, 1, 2], [1, 0, 3]]);
}
#[test]
fn folds_nonplanar_patches_and_existing_diagonals_are_not_retriangulated() {
    for source in [patch(1e-10, 0.0), patch(-1e-10, 0.001), patch(-0.1, 0.0)] {
        let output = improve_thin_triangles(&source, Default::default()).unwrap();
        assert_eq!(output.diagnostics.flips, 0);
        assert_eq!(output.surface.mesh().triangles(), source.mesh().triangles());
    }
    let base = patch(-1e-10, 0.0);
    let tetra = HalfEdgeMesh::new(
        TriangleMesh::new(
            base.mesh().vertices().to_vec(),
            vec![[0, 1, 2], [1, 0, 3], [2, 1, 3], [0, 2, 3]],
        )
        .unwrap(),
    )
    .unwrap();
    let output = improve_thin_triangles(&tetra, Default::default()).unwrap();
    assert_eq!(output.diagnostics.flips, 0);
    assert_eq!(output.surface.mesh().triangles(), tetra.mesh().triangles());
}
#[test]
fn remeshing_does_not_hide_unrelated_crossings_and_is_bounded() {
    let base = patch(-1e-10, 0.0);
    let mut points = base.mesh().vertices().to_vec();
    points.extend([
        Point3::new(0.4, 0.2, -0.1),
        Point3::new(0.4, 0.2, 0.1),
        Point3::new(0.6, 0.2, 0.0),
    ]);
    let source = HalfEdgeMesh::new(
        TriangleMesh::new(points, vec![[0, 1, 2], [1, 0, 3], [4, 5, 6]]).unwrap(),
    )
    .unwrap();
    let output = improve_thin_triangles(&source, Default::default()).unwrap();
    assert_eq!(output.diagnostics.flips, 1);
    assert!(validate_embedding(&output.surface, 1e-9, 10000).is_err());
    assert!(matches!(
        improve_thin_triangles(
            &source,
            PlanarRemeshOptions {
                maximum_work: 1,
                ..Default::default()
            }
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert_eq!(
        source.mesh().triangles(),
        &[[0, 1, 2], [1, 0, 3], [4, 5, 6]]
    );
}

#[test]
fn cumulative_deviation_budget_and_rigid_coordinate_changes_are_explicit() {
    let input = patch(-1e-10, 0.0);
    assert!(matches!(
        improve_thin_triangles(
            &input,
            PlanarRemeshOptions {
                maximum_surface_deviation_m: 1e-15,
                ..Default::default()
            }
        ),
        Err(Error::ResourceLimit("planar remesh deviation budget"))
    ));
    for scale in [0.001, 1.0, 100.0] {
        let rotation = nalgebra::UnitQuaternion::from_axis_angle(
            &nalgebra::Unit::new_normalize(Vector3::new(1.0, 2.0, 3.0)),
            0.71,
        );
        let points = input
            .mesh()
            .vertices()
            .iter()
            .map(|p| {
                Point3::from(rotation * (p.coords * scale) + Vector3::new(3.0, -2.0, 5.0) * scale)
            })
            .collect();
        let source = HalfEdgeMesh::new(
            TriangleMesh::new(points, input.mesh().triangles().to_vec()).unwrap(),
        )
        .unwrap();
        let out = improve_thin_triangles(
            &source,
            PlanarRemeshOptions {
                minimum_altitude_m: 1e-9 * scale,
                plane_tolerance_m: 1e-13 * scale,
                maximum_surface_deviation_m: 1e-10 * scale,
                ..Default::default()
            },
        )
        .unwrap();
        assert_eq!(out.diagnostics.flips, 1);
        assert_eq!(out.surface.mesh().vertices(), source.mesh().vertices());
        assert_eq!(out.surface.boundary_loops(), source.boundary_loops());
        assert!(
            (out.surface.mesh().surface_area_m2() / scale.powi(2) - 0.50000000005).abs() < 1e-13
        );
        assert!(out.diagnostics.surface_deviation_bound_m <= 1e-10 * scale);
    }
}

#[test]
fn aspect_ratio_selection_repairs_needles_above_the_absolute_altitude() {
    let input = patch(-0.001, 0.0);
    let absolute_only = improve_thin_triangles(
        &input,
        PlanarRemeshOptions {
            minimum_quality: 0.0,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(absolute_only.diagnostics.flips, 0);
    let improved = improve_thin_triangles(&input, Default::default()).unwrap();
    assert_eq!(improved.diagnostics.flips, 1);
    assert_eq!(improved.surface.mesh().vertices(), input.mesh().vertices());
    validate_embedding(&improved.surface, 1e-9, 10000).unwrap();
    for quality in [-1.0, 1.1, f64::NAN] {
        assert!(
            improve_thin_triangles(
                &input,
                PlanarRemeshOptions {
                    minimum_quality: quality,
                    ..Default::default()
                }
            )
            .is_err()
        );
    }
}
