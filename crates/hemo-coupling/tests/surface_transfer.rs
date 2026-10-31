use hemo_core::Error;
use hemo_coupling::surface_transfer::{SurfacePoint, SurfaceTransfer};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{Constraint, FaceTraction, Material, Options, solve};

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn sum(v: &[[f64; 3]]) -> [f64; 3] {
    std::array::from_fn(|i| v.iter().map(|x| x[i]).sum())
}
fn close(a: [f64; 3], b: [f64; 3], tol: f64) {
    for i in 0..3 {
        assert!((a[i] - b[i]).abs() <= tol, "{a:?} != {b:?}");
    }
}
fn moment(points: &[[f64; 3]], forces: &[[f64; 3]], origin: [f64; 3]) -> [f64; 3] {
    sum(&points
        .iter()
        .zip(forces)
        .map(|(p, f)| cross(std::array::from_fn(|i| p[i] - origin[i]), *f))
        .collect::<Vec<_>>())
}

fn fixture() -> (Vec<[f64; 3]>, Vec<[f64; 3]>, Vec<SurfacePoint>) {
    let nodes = vec![[0., 0., 0.], [2., 0., 0.], [0., 1., 0.], [2., 1., 0.]];
    let points = vec![
        [0.5, 0.25, 0.],
        [1.4, 0.2, 0.],
        [1.6, 0.8, 0.],
        [1., 0.5, 0.],
    ];
    let rows = vec![
        SurfacePoint {
            structural_vertices: [0, 1, 2],
            weights: [0.5, 0.25, 0.25],
        },
        SurfacePoint {
            structural_vertices: [0, 1, 2],
            weights: [0.1, 0.7, 0.2],
        },
        SurfacePoint {
            structural_vertices: [1, 3, 2],
            weights: [0.2, 0.6, 0.2],
        },
        SurfacePoint {
            structural_vertices: [1, 3, 2],
            weights: [0.5, 0., 0.5],
        },
    ];
    (nodes, points, rows)
}

#[test]
fn affine_fields_force_moment_and_virtual_work() {
    let (nodes, points, rows) = fixture();
    let map = SurfaceTransfer::new(&nodes, &points, &rows, 1e-14).unwrap();
    let affine = |p: [f64; 3]| {
        [
            1. + 2. * p[0] - p[1],
            -1. + p[0] + 3. * p[1],
            0.2 - 4. * p[0] + 0.5 * p[1],
        ]
    };
    let kinematics: Vec<_> = nodes.iter().copied().map(affine).collect();
    let mapped = map.interpolate(&kinematics).unwrap();
    for (got, p) in mapped.iter().zip(&points) {
        close(*got, affine(*p), 1e-12);
    }
    let forces = [[1., -3., 2.], [0.5, 2., -1.], [-4., 0.5, 3.], [2., 4., -3.]];
    let loads = map.distribute_forces(&forces).unwrap();
    // Explicit independent weighted sums for this fixture.
    let expected = [
        [0.55, -1.3, 0.9],
        [
            0.25 + 0.35 - 0.8 + 1.,
            -0.75 + 1.4 + 0.1 + 2.,
            0.5 - 0.7 + 0.6 - 1.5,
        ],
        [
            0.25 + 0.1 - 0.8 + 1.,
            -0.75 + 0.4 + 0.1 + 2.,
            0.5 - 0.2 + 0.6 - 1.5,
        ],
        [-2.4, 0.3, 1.8],
    ];
    for (a, b) in loads.iter().zip(expected) {
        close(*a, b, 1e-12);
    }
    close(sum(&loads), sum(&forces), 1e-12);
    for origin in [[0., 0., 0.], [3., -2., 1.]] {
        close(
            moment(&nodes, &loads, origin),
            moment(&points, &forces, origin),
            1e-12,
        );
    }
    let non_affine = [
        [0.2, -0.1, 0.3],
        [1., 2., -1.],
        [-3., 0.4, 0.8],
        [0.1, -0.6, 2.],
    ];
    let work_solid: f64 = non_affine
        .iter()
        .zip(&loads)
        .map(|(u, f)| dot(*u, *f))
        .sum();
    let work_sample: f64 = map
        .interpolate(&non_affine)
        .unwrap()
        .iter()
        .zip(&forces)
        .map(|(u, f)| dot(*u, *f))
        .sum();
    assert!((work_solid - work_sample).abs() < 1e-12);
    let reversed = forces.map(|f| f.map(|v| -v));
    let reversed_loads = map.distribute_forces(&reversed).unwrap();
    for (a, b) in reversed_loads.iter().zip(&loads) {
        close(*a, b.map(|x| -x), 1e-12);
    }
    let reversed_work: f64 = non_affine
        .iter()
        .zip(&reversed_loads)
        .map(|(u, f)| dot(*u, *f))
        .sum();
    assert!(work_solid.abs() > 1e-3 && (work_solid + reversed_work).abs() < 1e-12);
}

#[test]
fn permitted_gap_bounds_moment_discrepancy() {
    let (nodes, mut points, rows) = fixture();
    points[0][2] = 1e-4;
    let map = SurfaceTransfer::new(&nodes, &points, &rows, 1.01e-4).unwrap();
    assert!((map.maximum_reference_gap_m() - 1e-4).abs() < 1e-14);
    let forces = [[1., -3., 2.], [0.5, 2., -1.], [-4., 0.5, 3.], [2., 4., -3.]];
    let loads = map.distribute_forces(&forces).unwrap();
    close(sum(&loads), sum(&forces), 1e-12);
    let displacement = [[1., 2., 3.], [3., 4., 2.], [2., -1., 3.], [0., 1., 5.]];
    let structure_work: f64 = displacement
        .iter()
        .zip(&loads)
        .map(|(u, f)| dot(*u, *f))
        .sum();
    let sample_work: f64 = map
        .interpolate(&displacement)
        .unwrap()
        .iter()
        .zip(&forces)
        .map(|(u, f)| dot(*u, *f))
        .sum();
    assert!((structure_work - sample_work).abs() < 1e-12);
    let a = moment(&points, &forces, [0.; 3]);
    let b = moment(&nodes, &loads, [0.; 3]);
    let delta = ((a[0] - b[0]).powi(2) + (a[1] - b[1]).powi(2) + (a[2] - b[2]).powi(2)).sqrt();
    assert!(delta <= 1e-4 * dot(forces[0], forces[0]).sqrt() + 1e-12 && delta > 0.);
    assert!(SurfaceTransfer::new(&nodes, &points, &rows, 0.9e-4).is_err());
}

#[test]
fn invalid_and_overflowing_inputs_are_rejected() {
    let (nodes, points, rows) = fixture();
    let map = SurfaceTransfer::new(&nodes, &points, &rows, 1e-14).unwrap();
    assert!(map.interpolate(&[[0.; 3]; 3]).is_err());
    assert!(map.distribute_forces(&[[0.; 3]; 3]).is_err());
    assert!(map.interpolate(&[[f64::NAN; 3]; 4]).is_err());
    assert!(map.distribute_forces(&[[f64::INFINITY; 3]; 4]).is_err());
    assert!(matches!(
        map.distribute_forces(&[[f64::MAX; 3]; 4]),
        Err(Error::Numerical(_))
    ));
    for bad in [
        SurfacePoint {
            structural_vertices: [0, 0, 2],
            weights: [0.5, 0.25, 0.25],
        },
        SurfacePoint {
            structural_vertices: [0, 1, 9],
            weights: [0.5, 0.25, 0.25],
        },
        SurfacePoint {
            structural_vertices: [0, 1, 2],
            weights: [-0.1, 0.6, 0.5],
        },
        SurfacePoint {
            structural_vertices: [0, 1, 2],
            weights: [0.3, 0.3, 0.3],
        },
        SurfacePoint {
            structural_vertices: [0, 1, 2],
            weights: [f64::NAN, 0.5, 0.5],
        },
    ] {
        let mut invalid = rows.clone();
        invalid[0] = bad;
        assert!(SurfaceTransfer::new(&nodes, &points, &invalid, 1e-14).is_err());
    }
    let degenerate = [[0., 0., 0.], [1., 0., 0.], [2., 0., 0.]];
    let row = [SurfacePoint {
        structural_vertices: [0, 1, 2],
        weights: [1., 0., 0.],
    }];
    assert!(SurfaceTransfer::new(&degenerate, &[[0.; 3]], &row, 1e-14).is_err());
    assert!(SurfaceTransfer::new(&nodes, &points, &rows, f64::NAN).is_err());
    assert!(SurfaceTransfer::new(&[], &[], &[], 0.).is_err());
    assert_eq!(map.distribute_forces(&[[0.; 3]; 4]).unwrap(), [[0.; 3]; 4]);
}

#[test]
fn transferred_quadrature_matches_mechanics_face_traction() {
    let nodes = vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
    let mesh = TetrahedralMesh::new(
        nodes
            .iter()
            .map(|p| Point3::new(p[0], p[1], p[2]))
            .collect(),
        vec![[0, 1, 2, 3]],
        Default::default(),
        || false,
    )
    .unwrap();
    let (face, geometry) = mesh
        .boundary_faces()
        .iter()
        .enumerate()
        .find(|(_, f)| {
            let mut indices = f.vertices();
            indices.sort();
            indices == [1, 2, 3]
        })
        .unwrap();
    let indices = geometry.vertices().map(|v| v as usize);
    let map = SurfaceTransfer::new(
        &nodes,
        &[[1. / 3., 1. / 3., 1. / 3.]],
        &[SurfacePoint {
            structural_vertices: indices,
            weights: [1. / 3.; 3],
        }],
        1e-14,
    )
    .unwrap();
    let traction = [100., -50., 200.];
    let sample_force = traction.map(|x| x * geometry.area_m2());
    let nodal = map.distribute_forces(&[sample_force]).unwrap();
    let expected: Vec<[f64; 3]> = (0..4)
        .map(|i| {
            if indices.contains(&i) {
                sample_force.map(|x| x / 3.)
            } else {
                [0.; 3]
            }
        })
        .collect();
    for (a, b) in nodal.iter().zip(expected) {
        close(*a, b, 1e-12);
    }
    let supports =
        [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)].map(|(vertex, axis)| Constraint {
            vertex,
            axis,
            displacement_m: 0.,
        });
    let material = Material {
        young_modulus_pa: 1e6,
        poisson_ratio: 0.3,
    };
    let via_map = solve(
        &mesh,
        material,
        &nodal,
        &[],
        &supports,
        Options::default(),
        || false,
    )
    .unwrap();
    let via_face = solve(
        &mesh,
        material,
        &[[0.; 3]; 4],
        &[FaceTraction {
            face,
            traction_pa: traction,
        }],
        &supports,
        Options::default(),
        || false,
    )
    .unwrap();
    for (a, b) in via_map.displacement_m.iter().zip(&via_face.displacement_m) {
        close(*a, *b, 1e-12);
    }
    for (a, b) in via_map
        .reaction_force_n
        .iter()
        .zip(&via_face.reaction_force_n)
    {
        close(*a, *b, 1e-12);
    }
    assert!(
        (via_map.strain_energy_j - via_face.strain_energy_j).abs()
            <= via_face.strain_energy_j.abs() * 1e-12
    );
}

#[test]
fn mapped_endpoint_forces_drive_dynamic_solid_with_conjugate_work() {
    use hemo_mechanics::dynamics::{Acceptance, DynamicBody, FixedDof};
    let nodes = vec![[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., 1.]];
    let mesh = TetrahedralMesh::new(
        nodes
            .iter()
            .map(|p| Point3::new(p[0], p[1], p[2]))
            .collect(),
        vec![[0, 1, 2, 3]],
        Default::default(),
        || false,
    )
    .unwrap();
    let sample = [[1. / 3., 1. / 3., 1. / 3.]];
    let map = SurfaceTransfer::new(
        &nodes,
        &sample,
        &[SurfacePoint {
            structural_vertices: [1, 2, 3],
            weights: [1. / 3.; 3],
        }],
        1e-14,
    )
    .unwrap();
    let fixed = [
        FixedDof { vertex: 0, axis: 0 },
        FixedDof { vertex: 0, axis: 1 },
        FixedDof { vertex: 0, axis: 2 },
    ];
    let body = DynamicBody::new(
        &mesh,
        Material {
            young_modulus_pa: 1e6,
            poisson_ratio: 0.3,
        },
        1000.,
        &fixed,
        Options {
            relative_tolerance: 1e-12,
            absolute_tolerance_n: 1e-12,
            ..Options::default()
        },
        || false,
    )
    .unwrap();
    let zero = vec![[0.; 3]; 4];
    let mut state = body.initial_state(&zero, &zero, &zero, || false).unwrap();
    let mut sample_force = [0., 0., 0.];
    let mut work = 0.;
    for step in 1..=20 {
        let next_force = [0.03 * step as f64, -0.01 * step as f64, 0.02 * step as f64];
        let structural = map.distribute_forces(&[next_force]).unwrap();
        let old_sample = map.interpolate(state.displacement_m()).unwrap()[0];
        let trial = state.trial_step(0.001, &structural, || false).unwrap();
        let reported_work = trial.diagnostics().external_work_j;
        let next = trial
            .commit(Acceptance {
                relative_energy_residual: 1e-9,
                absolute_energy_residual_j: 1e-13,
            })
            .unwrap();
        let new_sample = map.interpolate(next.displacement_m()).unwrap()[0];
        let expected: f64 = (0..3)
            .map(|a| 0.5 * (sample_force[a] + next_force[a]) * (new_sample[a] - old_sample[a]))
            .sum();
        assert!((reported_work - expected).abs() < 1e-16);
        work += reported_work;
        sample_force = next_force;
        state = next;
    }
    assert!(work > 0.);
    assert!((state.kinetic_energy_j() + state.strain_energy_j() - work).abs() < 1e-12);
}
