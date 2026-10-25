use hemo_core::Error;
use hemo_geom::{surface_ops::*, *};
use std::f64::consts::TAU;

fn prism(ring: &[[f64; 2]], height: f64) -> HalfEdgeMesh {
    let n = ring.len() as u32;
    let vertices = [0.0, height]
        .into_iter()
        .flat_map(|z| ring.iter().map(move |p| Point3::new(p[0], p[1], z)))
        .collect();
    let faces = (0..n)
        .flat_map(|i| {
            let j = (i + 1) % n;
            [[i, j, n + j], [i, n + j, n + i]]
        })
        .collect();
    HalfEdgeMesh::new(TriangleMesh::new(vertices, faces).unwrap()).unwrap()
}

fn tube(n: usize) -> HalfEdgeMesh {
    let ring: Vec<_> = (0..n)
        .map(|i| {
            let a = TAU * i as f64 / n as f64;
            [0.003 * a.cos(), 0.003 * a.sin()]
        })
        .collect();
    prism(&ring, 0.04)
}

#[test]
fn planar_caps_close_a_concave_vessel_and_preserve_source_geometry() {
    // An L-shaped cross-section cannot be capped by a centroid fan.
    let source = prism(
        &[
            [0.0, 0.0],
            [0.004, 0.0],
            [0.004, 0.001],
            [0.001, 0.001],
            [0.001, 0.004],
            [0.0, 0.004],
        ],
        0.01,
    );
    let before = source.mesh().vertices().to_vec();
    assert_eq!(source.boundary_loops().len(), 2);
    let capped = cap_boundaries(&source, SurfaceOptions::default()).unwrap();
    assert!(capped.is_closed());
    assert!((capped.signed_volume_m3().unwrap() / (7e-6 * 0.01) - 1.0).abs() < 1e-12);
    assert_eq!(capped.mesh().vertices(), before);
    assert_eq!(source.mesh().vertices(), before);
    assert_eq!(source.boundary_loops().len(), 2);
    let index = SurfaceIndex::new(capped.mesh());
    assert!(
        !index
            .contains(&capped, Point3::new(0.003, 0.003, 0.005))
            .unwrap()
    );
    assert!(
        index
            .contains(&capped, Point3::new(0.0005, 0.003, 0.005))
            .unwrap()
    );
}

#[test]
fn clipping_closed_cylinder_conserves_expected_volume_and_handles_exact_vertices() {
    let source = cap_boundaries(&tube(40), SurfaceOptions::default()).unwrap();
    let volume = source.signed_volume_m3().unwrap();
    for (point, normal) in [
        (Point3::new(0.0, 0.0, 0.02), Vector3::z()),
        (Point3::origin(), Vector3::x()),
        (Point3::origin(), Vector3::y()),
    ] {
        let clipped = clip_surface(
            &source,
            ClipPlane::new(point, normal).unwrap(),
            true,
            SurfaceOptions::default(),
        )
        .unwrap();
        assert!(clipped.is_closed());
        assert!((clipped.signed_volume_m3().unwrap() / volume - 0.5).abs() < 1e-10);
        for p in clipped.mesh().vertices() {
            assert!((p - point).dot(&normal) <= 1e-12);
        }
    }
    assert_eq!(source.signed_volume_m3().unwrap(), volume);
}

#[test]
fn cut_cap_keeps_existing_ports_open_and_oblique_cut_is_oriented() {
    let source = tube(32);
    let plane = ClipPlane::new(Point3::new(0.0, 0.0, 0.02), Vector3::new(0.3, 0.2, 1.0)).unwrap();
    let open = clip_surface(&source, plane, false, SurfaceOptions::default()).unwrap();
    assert_eq!(open.boundary_loops().len(), 2);
    let cut = clip_surface(&source, plane, true, SurfaceOptions::default()).unwrap();
    assert_eq!(cut.boundary_loops().len(), 1);
    assert!(
        cut.boundary_loops()[0]
            .iter()
            .all(|&i| cut.mesh().vertices()[i as usize].z == 0.0)
    );
    let all_closed = cap_boundaries(&cut, SurfaceOptions::default()).unwrap();
    let baseline = cap_boundaries(&source, SurfaceOptions::default()).unwrap();
    assert!(
        (all_closed.signed_volume_m3().unwrap() / baseline.signed_volume_m3().unwrap() - 0.5).abs()
            < 1e-10
    );
}

fn torus() -> HalfEdgeMesh {
    let (n, m) = (48u32, 24u32);
    let mut vertices = Vec::new();
    for i in 0..n {
        for j in 0..m {
            let (u, v) = (TAU * i as f64 / n as f64, TAU * j as f64 / m as f64);
            let r = 0.01 + 0.002 * v.cos();
            vertices.push(Point3::new(r * u.cos(), r * u.sin(), 0.002 * v.sin()));
        }
    }
    let mut triangles = Vec::new();
    for i in 0..n {
        for j in 0..m {
            let (a, b, c, d) = (
                i * m + j,
                (i + 1) % n * m + j,
                (i + 1) % n * m + (j + 1) % m,
                i * m + (j + 1) % m,
            );
            triangles.extend([[a, b, c], [a, c, d]]);
        }
    }
    HalfEdgeMesh::new(TriangleMesh::new(vertices, triangles).unwrap()).unwrap()
}

#[test]
fn constrained_cap_preserves_a_hole_in_nested_contours() {
    let source = torus();
    let half = clip_surface(
        &source,
        ClipPlane::new(Point3::origin(), Vector3::z()).unwrap(),
        true,
        SurfaceOptions::default(),
    )
    .unwrap();
    assert!(half.is_closed());
    assert!(
        (half.signed_volume_m3().unwrap() / source.signed_volume_m3().unwrap() - 0.5).abs() < 1e-10
    );
    let index = SurfaceIndex::new(half.mesh());
    assert!(!index.contains(&half, Point3::origin()).unwrap());
    // A ray through the central hole must not hit a cap disk.
    assert!(
        index
            .ray_distances(Point3::new(0.0, 0.0, -0.003), Vector3::z())
            .unwrap()
            .is_empty()
    );
    assert_eq!(connected_components(&half).len(), 1);
}

#[test]
fn capping_rejects_nonplanar_crossing_contours_and_resource_limits() {
    let original = tube(16);
    let mut positions = original.mesh().vertices().to_vec();
    positions[0].z += 0.001;
    let warped = HalfEdgeMesh::new(original.mesh().with_vertices(positions).unwrap()).unwrap();
    assert!(matches!(
        cap_boundaries(&warped, SurfaceOptions::default()),
        Err(Error::Unsupported(_))
    ));
    let crossing = prism(
        &[[0.0, 0.0], [0.004, 0.003], [0.0, 0.004], [0.003, 0.0]],
        0.01,
    );
    assert!(cap_boundaries(&crossing, SurfaceOptions::default()).is_err());
    assert!(matches!(
        cap_boundaries(
            &original,
            SurfaceOptions {
                max_boundary_vertices: 3,
                ..SurfaceOptions::default()
            }
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        cap_boundaries(
            &original,
            SurfaceOptions {
                max_triangles: original.mesh().triangles().len(),
                ..SurfaceOptions::default()
            }
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(ClipPlane::new(Point3::origin(), Vector3::zeros()).is_err());
    assert!(
        clip_surface(
            &original,
            ClipPlane::new(Point3::new(0.0, 0.0, -1.0), Vector3::z()).unwrap(),
            true,
            SurfaceOptions::default()
        )
        .is_err()
    );
}

#[test]
fn distant_plane_and_coplanar_end_preserve_the_closed_volume() {
    let source = cap_boundaries(&tube(16), SurfaceOptions::default()).unwrap();
    for z in [0.04, 1.0] {
        let cut = clip_surface(
            &source,
            ClipPlane::new(Point3::new(0.0, 0.0, z), Vector3::z()).unwrap(),
            true,
            SurfaceOptions::default(),
        )
        .unwrap();
        assert!(cut.is_closed());
        assert_eq!(
            cut.mesh().triangles().len(),
            source.mesh().triangles().len()
        );
        assert!(
            (cut.signed_volume_m3().unwrap() - source.signed_volume_m3().unwrap()).abs() < 1e-20
        );
    }
}
