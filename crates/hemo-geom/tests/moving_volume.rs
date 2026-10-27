use hemo_core::Error;
use hemo_geom::{
    Point3,
    moving_volume::{MotionOptions, trial},
    volume::TetrahedralMesh,
};
use std::cell::Cell;

fn cube() -> TetrahedralMesh {
    let idx = |x: usize, y: usize, z: usize| -> u32 { (z * 4 + y * 2 + x) as u32 };
    let mut points = Vec::new();
    for z in 0..=1 {
        for y in 0..=1 {
            for x in 0..=1 {
                points.push(Point3::new(x as f64, y as f64, z as f64));
            }
        }
    }
    let mut cells = Vec::new();
    for perm in [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ] {
        let mut p = [0, 0, 0];
        let a = idx(p[0], p[1], p[2]);
        p[perm[0]] += 1;
        let b = idx(p[0], p[1], p[2]);
        p[perm[1]] += 1;
        let c = idx(p[0], p[1], p[2]);
        p[perm[2]] += 1;
        let d = idx(p[0], p[1], p[2]);
        cells.push([a, b, c, d]);
    }
    TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap()
}
fn tetra() -> TetrahedralMesh {
    TetrahedralMesh::new(
        vec![
            Point3::new(0., 0., 0.),
            Point3::new(1., 0., 0.),
            Point3::new(0., 1., 0.),
            Point3::new(0., 0., 1.),
        ],
        vec![[0, 1, 2, 3]],
        Default::default(),
        || false,
    )
    .unwrap()
}
fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} != {b} (tol {tol})");
}
fn group(
    mesh: &TetrahedralMesh,
    faces: &[hemo_geom::moving_volume::FaceMotion],
    axis: usize,
    side: f64,
) -> f64 {
    mesh.boundary_faces()
        .iter()
        .zip(faces)
        .filter(|(f, _)| {
            f.vertices()
                .iter()
                .all(|id| mesh.vertices_m()[*id as usize][axis] == side)
        })
        .map(|(_, m)| m.swept_volume_m3)
        .sum()
}

#[test]
fn affine_cube_expansion_has_analytical_boundary_fluxes_and_reverses() {
    let mesh = cube();
    let d: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| [0.1 * p.x, 0.2 * p.y, -0.1 * p.z])
        .collect();
    let result = trial(&mesh, &d, 0.25, MotionOptions::default(), || false).unwrap();
    close(result.initial_volume_m3, 1., 1e-12);
    close(result.endpoint_volume_m3, 1.188, 1e-12);
    close(result.total_swept_volume_m3, 0.188, 1e-12);
    let expected = [
        0.10433333333333333,
        0.19933333333333333,
        -0.11566666666666667,
    ];
    for (axis, value) in expected.into_iter().enumerate() {
        close(group(&mesh, &result.faces, axis, 1.), value, 1e-12);
        close(group(&mesh, &result.faces, axis, 0.), 0., 1e-12);
    }
    for f in &result.faces {
        close(
            f.average_mesh_volume_flux_m3_s,
            f.swept_volume_m3 / 0.25,
            1e-12,
        );
    }
    assert!(result.conservation_residual_m3.abs() <= 1e-12);
    assert!(result.minimum_jacobian_ratio >= 1. - 1e-12);
    let reverse: Vec<_> = mesh
        .vertices_m()
        .iter()
        .zip(result.endpoint().vertices_m())
        .map(|(a, b)| [a.x - b.x, a.y - b.y, a.z - b.z])
        .collect();
    let recovered = trial(
        result.endpoint(),
        &reverse,
        0.25,
        MotionOptions::default(),
        || false,
    )
    .unwrap();
    close(
        recovered.total_swept_volume_m3,
        -result.total_swept_volume_m3,
        1e-12,
    );
    for (a, b) in recovered
        .endpoint()
        .vertices_m()
        .iter()
        .zip(mesh.vertices_m())
    {
        for i in 0..3 {
            close(a[i], b[i], 1e-12);
        }
    }
}

#[test]
fn rigid_translation_has_nonzero_canceling_port_motion() {
    let mesh = cube();
    let d = vec![[0.125, 0.25, -0.375]; mesh.vertices_m().len()];
    let r = trial(&mesh, &d, 0.5, MotionOptions::default(), || false).unwrap();
    close(r.total_swept_volume_m3, 0., 1e-14);
    for (axis, amount) in [0.125, 0.25, -0.375].into_iter().enumerate() {
        close(group(&mesh, &r.faces, axis, 1.), amount, 1e-14);
        close(group(&mesh, &r.faces, axis, 0.), -amount, 1e-14);
    }
    for f in r.faces {
        for (v, d) in f.centroid_velocity_m_s.iter().zip([0.125, 0.25, -0.375]) {
            close(*v, d / 0.5, 1e-14);
        }
    }
}

fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| a[i] - b[i])
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}

#[test]
fn nonuniform_tetra_matches_independent_two_point_gauss_swept_faces() {
    let mesh = tetra();
    let displacement = [
        [0.01, -0.02, 0.03],
        [0.2, -0.05, 0.1],
        [0.07, 0.1, -0.05],
        [-0.04, 0.03, 0.15],
    ];
    let r = trial(&mesh, &displacement, 0.8, MotionOptions::default(), || {
        false
    })
    .unwrap();
    let p: Vec<[f64; 3]> = mesh.vertices_m().iter().map(|v| [v.x, v.y, v.z]).collect();
    let q: Vec<[f64; 3]> = r
        .endpoint()
        .vertices_m()
        .iter()
        .map(|v| [v.x, v.y, v.z])
        .collect();
    let expected_volume = dot(sub(q[1], q[0]), cross(sub(q[2], q[0]), sub(q[3], q[0]))) / 6.;
    close(r.endpoint_volume_m3, expected_volume, 1e-14);
    let gauss = [0.5 - 0.5 / 3f64.sqrt(), 0.5 + 0.5 / 3f64.sqrt()];
    for (face, motion) in mesh.boundary_faces().iter().zip(&r.faces) {
        let ids = face.vertices().map(|v| v as usize);
        let delta = ids.map(|i| sub(q[i], p[i]));
        let mean = std::array::from_fn(|k| (delta[0][k] + delta[1][k] + delta[2][k]) / 3.);
        let mut integral = 0.;
        for s in gauss {
            let point = |i: usize| std::array::from_fn(|k| p[ids[i]][k] + s * delta[i][k]);
            let area = cross(sub(point(1), point(0)), sub(point(2), point(0)));
            integral += dot(mean, area) / 4.;
        }
        close(motion.swept_volume_m3, integral, 1e-14);
    }
    assert!(r.conservation_residual_m3.abs() <= 1e-14);
}

#[test]
fn rejects_intermediate_inversion_even_if_endpoint_is_valid() {
    let mesh = cube();
    for (gx, gy) in [(-4., -2.), (-2., -2.)] {
        let d: Vec<_> = mesh
            .vertices_m()
            .iter()
            .map(|p| [gx * p.x, gy * p.y, 0.])
            .collect();
        let end = mesh
            .vertices_m()
            .iter()
            .zip(&d)
            .map(|(p, d)| Point3::new(p.x + d[0], p.y + d[1], p.z + d[2]))
            .collect();
        assert!(
            TetrahedralMesh::new(end, mesh.cells().to_vec(), Default::default(), || false).is_ok()
        );
        assert!(matches!(
            trial(&mesh, &d, 1., MotionOptions::default(), || false),
            Err(Error::InvalidInput("motion cell Jacobian below limit"))
        ));
    }
}

#[test]
fn measures_positive_interior_jacobian_minimum_and_enforces_limit() {
    let mesh = cube();
    // F(s) in the xy-plane is [[1-s,-s],[s,1-s]], whose determinant
    // (1-s)^2+s^2 reaches 0.5 at s=0.5, despite unit endpoint volumes.
    let d: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| [-p.x - p.y, p.x - p.y, 0.])
        .collect();
    let r = trial(&mesh, &d, 1., MotionOptions::default(), || false).unwrap();
    close(r.minimum_jacobian_ratio, 0.5, 1e-13);
    close(r.endpoint_volume_m3, 1., 1e-13);
    let strict = MotionOptions {
        minimum_jacobian_ratio: 0.6,
        ..MotionOptions::default()
    };
    assert!(matches!(
        trial(&mesh, &d, 1., strict, || false),
        Err(Error::InvalidInput("motion cell Jacobian below limit"))
    ));
}

#[test]
fn invalid_inputs_resource_limits_rounding_and_cancellation_leave_mesh_unchanged() {
    let mesh = cube();
    let original = mesh.vertices_m().to_vec();
    let d = vec![[0.; 3]; original.len()];
    assert!(trial(&mesh, &d[..1], 1., MotionOptions::default(), || false).is_err());
    assert!(trial(&mesh, &d, 0., MotionOptions::default(), || false).is_err());
    let mut bad = d.clone();
    bad[0][0] = f64::NAN;
    assert!(trial(&mesh, &bad, 1., MotionOptions::default(), || false).is_err());
    let limited = MotionOptions {
        maximum_boundary_faces: 1,
        ..MotionOptions::default()
    };
    assert!(matches!(
        trial(&mesh, &d, 1., limited, || false),
        Err(Error::ResourceLimit(_))
    ));
    let no_rounding = MotionOptions {
        maximum_displacement_rounding_m: 0.,
        ..MotionOptions::default()
    };
    let tiny = vec![[1e-20, 0., 0.]; original.len()];
    assert!(trial(&mesh, &tiny, 1., no_rounding, || false).is_err());
    let calls = Cell::new(0);
    assert!(matches!(
        trial(&mesh, &d, 1., MotionOptions::default(), || {
            let n = calls.get() + 1;
            calls.set(n);
            n >= 3
        }),
        Err(Error::Cancelled)
    ));
    assert_eq!(mesh.vertices_m(), original);
}
