use hemo_geom::{centerline::*, centerline_refit::*, lumen::*, surface_ops::*, *};
#[path = "common/solids.rs"]
mod solids;
fn open_box() -> HalfEdgeMesh {
    let cube = solids::cube(
        Point3::new(-0.001, -0.001, 0.0),
        Point3::new(0.001, 0.001, 0.04),
    );
    HalfEdgeMesh::new(
        TriangleMesh::new(
            cube.mesh().vertices().to_vec(),
            cube.mesh().triangles()[4..].to_vec(),
        )
        .unwrap(),
    )
    .unwrap()
}
fn graph(zs: &[f64]) -> CenterlineGraph {
    CenterlineGraph::new(
        zs.iter()
            .map(|&z| CenterlineNode {
                position_m: Point3::new(0.0, 0.0, z),
                radius_m: 0.01,
            })
            .collect(),
        vec![Branch {
            id: 7,
            nodes: (0..zs.len()).collect(),
        }],
    )
    .unwrap()
}
#[test]
fn clip_face_sources_preserve_original_support_and_identify_only_new_caps() {
    let source = solids::cube(
        Point3::new(-0.001, -0.001, 0.0),
        Point3::new(0.001, 0.001, 0.04),
    );
    let before = (
        source.mesh().vertices().to_vec(),
        source.mesh().triangles().to_vec(),
    );
    let plane = ClipPlane::new(Point3::new(0.0, 0.0, 0.023), Vector3::z()).unwrap();
    let out = clip_surface_with_sources(&source, plane, true, Default::default()).unwrap();
    assert_eq!(out.sources.len(), out.surface.mesh().triangles().len());
    assert!(out.sources.contains(&ClipFaceSource::Cap));
    for (f, origin) in out.sources.iter().enumerate() {
        let points = out.surface.mesh().triangle_points(f).unwrap();
        match *origin {
            ClipFaceSource::Original(old) => {
                let [a, b, c] = source.mesh().triangle_points(old).unwrap();
                let normal = (b - a).cross(&(c - a)).normalize();
                assert!(points.iter().all(|p| (p - a).dot(&normal).abs() < 1e-15));
            }
            ClipFaceSource::Cap => assert!(
                points
                    .iter()
                    .all(|p| plane.signed_distance_m(*p).abs() < 1e-15)
            ),
        }
    }
    assert!((out.surface.signed_volume_m3().unwrap() - 0.002 * 0.002 * 0.023).abs() < 1e-20);
    assert_eq!(before.0, source.mesh().vertices());
    assert_eq!(before.1, source.mesh().triangles());
}
#[test]
fn intersecting_caps_form_one_patch_and_wall_measurements_exclude_artificial_faces() {
    let source = open_box();
    let lumen = LumenSurface::from_surface(&source, Default::default()).unwrap();
    assert_eq!(lumen.boundary_patches().len(), 2);
    let displayed = lumen.display_surface().unwrap();
    assert_eq!(
        displayed.mesh().triangles().len(),
        source.mesh().triangles().len()
    );
    for f in 0..source.mesh().triangles().len() {
        assert_eq!(
            source.mesh().triangle_points(f),
            displayed.mesh().triangle_points(f)
        );
    }
    let plane = ClipPlane::new(Point3::new(0.0, 0.0, 0.025), Vector3::z()).unwrap();
    let first = lumen.clip(plane, 3, Default::default()).unwrap();
    let second = first
        .clip(
            ClipPlane::new(Point3::new(0.0, 0.0, 0.0255), Vector3::new(1.0, 0.0, 1.0)).unwrap(),
            4,
            Default::default(),
        )
        .unwrap();
    let patches = second.boundary_patches();
    assert_eq!(patches.len(), 2);
    assert!(
        patches
            .iter()
            .any(|p| p.kind == BoundaryKind::Cut { planes: vec![3, 4] })
    );
    let wall = HalfEdgeMesh::new(second.wall_mesh().unwrap()).unwrap();
    assert!(cap_boundaries(&wall, Default::default()).is_err());
    let result = refit_lumen(
        &second,
        &graph(&[0.0, 0.01, 0.02, 0.025]),
        Default::default(),
    )
    .unwrap();
    assert!(
        result
            .graph
            .nodes()
            .iter()
            .all(|n| (n.radius_m - 0.001).abs() < 1e-15)
    );
    assert!(refit_lumen(&second, &graph(&[0.0, 0.025, 0.02]), Default::default()).is_err());
    assert!(second.clip(plane, 3, Default::default()).is_err());
    assert!(second.select_faces(&[]).is_err());
    assert!(second.select_faces(&[0, 0]).is_err());
    assert!(second.select_faces(&[usize::MAX]).is_err());
    assert_eq!(lumen.boundary_patches().len(), 2);
    assert!(
        lumen
            .face_roles()
            .iter()
            .all(|r| !matches!(r, LumenFace::CutPlane { .. }))
    );
}
#[test]
fn multi_ring_original_caps_are_explicitly_rejected_without_weakening_general_capping() {
    let mut vertices = Vec::new();
    let mut triangles = Vec::new();
    let n = 16;
    for (shell, radius) in [0.002, 0.001].into_iter().enumerate() {
        let base = vertices.len() as u32;
        for z in [0.0, 0.01] {
            for i in 0..n {
                let t = std::f64::consts::TAU * i as f64 / n as f64;
                vertices.push(Point3::new(radius * t.cos(), radius * t.sin(), z));
            }
        }
        for i in 0..n {
            let a = base + i;
            let b = base + (i + 1) % n;
            for mut t in [[a, b, b + n], [a, b + n, a + n]] {
                if shell == 1 {
                    t.swap(1, 2);
                }
                triangles.push(t);
            }
        }
    }
    let surface = HalfEdgeMesh::new(TriangleMesh::new(vertices, triangles).unwrap()).unwrap();
    assert!(
        cap_boundaries(&surface, Default::default())
            .unwrap()
            .is_closed()
    );
    assert!(matches!(
        LumenSurface::from_surface(&surface, Default::default()),
        Err(hemo_core::Error::Unsupported(_))
    ));
}
