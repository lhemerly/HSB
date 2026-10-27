use hemo_core::Error;
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{Constraint, FaceTraction, Material, Options, evaluate, solve};
use std::cell::Cell;

const E: f64 = 1e6;
const NU: f64 = 0.3;
const STRESS: f64 = 1e3;

fn cube(n: usize) -> TetrahedralMesh {
    let width = n + 1;
    let index =
        |x: usize, y: usize, z: usize| -> u32 { (z * width * width + y * width + x) as u32 };
    let mut points = Vec::new();
    for z in 0..=n {
        for y in 0..=n {
            for x in 0..=n {
                points.push(Point3::new(
                    x as f64 / n as f64,
                    y as f64 / n as f64,
                    z as f64 / n as f64,
                ));
            }
        }
    }
    let mut cells = Vec::new();
    for z in 0..n {
        for y in 0..n {
            for x in 0..n {
                for perm in [
                    [0, 1, 2],
                    [0, 2, 1],
                    [1, 0, 2],
                    [1, 2, 0],
                    [2, 0, 1],
                    [2, 1, 0],
                ] {
                    let mut p = [x, y, z];
                    let a = index(p[0], p[1], p[2]);
                    p[perm[0]] += 1;
                    let b = index(p[0], p[1], p[2]);
                    p[perm[1]] += 1;
                    let c = index(p[0], p[1], p[2]);
                    p[perm[2]] += 1;
                    let d = index(p[0], p[1], p[2]);
                    cells.push([a, b, c, d]);
                }
            }
        }
    }
    TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap()
}

fn material() -> Material {
    Material {
        young_modulus_pa: E,
        poisson_ratio: NU,
    }
}

fn anchor(n: usize) -> Vec<Constraint> {
    let index = |x: usize, y: usize, z: usize| z * (n + 1) * (n + 1) + y * (n + 1) + x;
    [
        (index(0, 0, 0), 0),
        (index(0, 0, 0), 1),
        (index(0, 0, 0), 2),
        (index(n, 0, 0), 1),
        (index(n, 0, 0), 2),
        (index(0, n, 0), 2),
    ]
    .into_iter()
    .map(|(vertex, axis)| Constraint {
        vertex,
        axis,
        displacement_m: 0.,
    })
    .collect()
}

fn traction(mesh: &TetrahedralMesh) -> Vec<FaceTraction> {
    mesh.boundary_faces()
        .iter()
        .enumerate()
        .map(|(face, value)| FaceTraction {
            face,
            traction_pa: [STRESS * value.outward_normal()[0], 0., 0.],
        })
        .collect()
}

#[test]
fn uniaxial_patch_recovers_displacement_stress_energy_and_force_balance() {
    for n in [2, 4] {
        let mesh = cube(n);
        let loads = traction(&mesh);
        let forces = vec![[0.; 3]; mesh.vertices_m().len()];
        let solution = solve(
            &mesh,
            material(),
            &forces,
            &loads,
            &anchor(n),
            Options::default(),
            || false,
        )
        .unwrap();
        let mut max_error = 0f64;
        for (point, u) in mesh.vertices_m().iter().zip(&solution.displacement_m) {
            let expected = [
                STRESS / E * point[0],
                -NU * STRESS / E * point[1],
                -NU * STRESS / E * point[2],
            ];
            for i in 0..3 {
                max_error = max_error.max((u[i] - expected[i]).abs());
            }
        }
        assert!(max_error <= 1e-9, "n={n} displacement error {max_error}");
        let mut stress_error = 0f64;
        for state in &solution.cell_state {
            for i in 0..3 {
                for j in 0..3 {
                    let target = if i == 0 && j == 0 { STRESS } else { 0. };
                    stress_error = stress_error.max((state.stress_pa[i][j] - target).abs());
                }
            }
        }
        assert!(stress_error <= 1e-3, "n={n} stress error {stress_error}");
        assert!((solution.strain_energy_j - STRESS * STRESS / (2. * E)).abs() <= 1e-8);
        assert!(solution.free_residual_norm_n <= 1e-6);
        let mut total = [0.; 3];
        for reaction in &solution.reaction_force_n {
            for a in 0..3 {
                total[a] += reaction[a];
            }
        }
        for load in &loads {
            let area = mesh.boundary_faces()[load.face].area_m2();
            for (value, traction) in total.iter_mut().zip(load.traction_pa) {
                *value += area * traction;
            }
        }
        assert!(
            total.iter().all(|x| x.abs() <= 1e-6),
            "force imbalance {total:?}"
        );
    }
}

#[test]
fn prescribed_affine_shear_and_rigid_rotation_have_expected_strain() {
    let mesh = cube(2);
    let mut constraints = Vec::new();
    for (vertex, p) in mesh.vertices_m().iter().enumerate() {
        if (0..3).any(|a| p[a] == 0. || p[a] == 1.) {
            for axis in 0..3 {
                constraints.push(Constraint {
                    vertex,
                    axis,
                    displacement_m: if axis == 0 { 0.001 * p[1] } else { 0. },
                });
            }
        }
    }
    let zero = vec![[0.; 3]; mesh.vertices_m().len()];
    let solved = solve(
        &mesh,
        material(),
        &zero,
        &[],
        &constraints,
        Options::default(),
        || false,
    )
    .unwrap();
    for (p, u) in mesh.vertices_m().iter().zip(&solved.displacement_m) {
        assert!((u[0] - 0.001 * p[1]).abs() <= 1e-9 && u[1].abs() <= 1e-9 && u[2].abs() <= 1e-9);
    }
    let shear = E / (2. * (1. + NU)) * 0.001;
    for state in &solved.cell_state {
        assert!((state.stress_pa[0][1] - shear).abs() <= 1e-3);
        assert!((state.stress_pa[1][0] - shear).abs() <= 1e-3);
    }
    let mut total = [0.; 3];
    for r in &solved.reaction_force_n {
        for a in 0..3 {
            total[a] += r[a];
        }
    }
    assert!(total.iter().all(|x| x.abs() <= 1e-6));
    let rotation: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| [-0.01 * p[1], 0.01 * p[0], 0.])
        .collect();
    let evaluation = evaluate(&mesh, material(), &rotation, Options::default(), || false).unwrap();
    assert!(evaluation.maximum_strain <= 1e-14);
    assert!(
        evaluation
            .cells
            .iter()
            .flat_map(|c| c.stress_pa.iter().flatten())
            .all(|x| x.abs() < 1e-8)
    );
}

#[test]
fn zero_and_invalid_solutions_do_not_mutate_inputs() {
    let mesh = cube(2);
    let zero = vec![[0.; 3]; mesh.vertices_m().len()];
    let constraints = anchor(2);
    let solution = solve(
        &mesh,
        material(),
        &zero,
        &[],
        &constraints,
        Options::default(),
        || false,
    )
    .unwrap();
    assert_eq!(solution.iterations, 0);
    assert_eq!(solution.strain_energy_j, 0.);
    assert!(solution.displacement_m.iter().flatten().all(|x| *x == 0.));
    assert!(matches!(
        solve(
            &mesh,
            material(),
            &zero,
            &[],
            &constraints[..3],
            Options::default(),
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    let mut duplicate = constraints.clone();
    duplicate.push(constraints[0]);
    assert!(matches!(
        solve(
            &mesh,
            material(),
            &zero,
            &[],
            &duplicate,
            Options::default(),
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        solve(
            &mesh,
            material(),
            &zero,
            &[FaceTraction {
                face: usize::MAX,
                traction_pa: [0.; 3]
            }],
            &constraints,
            Options::default(),
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    let same = FaceTraction {
        face: 0,
        traction_pa: [0.; 3],
    };
    assert!(matches!(
        solve(
            &mesh,
            material(),
            &zero,
            &[same, same],
            &constraints,
            Options::default(),
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        solve(
            &mesh,
            Material {
                young_modulus_pa: E,
                poisson_ratio: 0.5
            },
            &zero,
            &[],
            &constraints,
            Options::default(),
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        solve(
            &mesh,
            material(),
            &zero[..1],
            &[],
            &constraints,
            Options::default(),
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    let nan = vec![[f64::NAN, 0., 0.]; mesh.vertices_m().len()];
    assert!(matches!(
        solve(
            &mesh,
            material(),
            &nan,
            &[],
            &constraints,
            Options::default(),
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        solve(
            &mesh,
            material(),
            &zero,
            &[],
            &constraints,
            Options::default(),
            || true
        ),
        Err(Error::Cancelled)
    ));
    let checks = Cell::new(0);
    let stop = || {
        let value = checks.get() + 1;
        checks.set(value);
        value >= 4
    };
    assert!(matches!(
        solve(
            &mesh,
            material(),
            &zero,
            &[],
            &constraints,
            Options::default(),
            stop
        ),
        Err(Error::Cancelled)
    ));
    let low_strain = Options {
        maximum_strain: 0.0001,
        ..Default::default()
    };
    assert!(matches!(
        solve(
            &mesh,
            material(),
            &zero,
            &traction(&mesh),
            &constraints,
            low_strain,
            || false
        ),
        Err(Error::Numerical(_))
    ));
    let limited = Options {
        maximum_iterations: 1,
        relative_tolerance: 1e-14,
        absolute_tolerance_n: 1e-14,
        ..Default::default()
    };
    assert!(matches!(
        solve(
            &mesh,
            material(),
            &zero,
            &traction(&mesh),
            &constraints,
            limited,
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    let work_limited = Options {
        maximum_cell_applications: 1,
        ..Default::default()
    };
    assert!(matches!(
        solve(
            &mesh,
            material(),
            &zero,
            &[],
            &constraints,
            work_limited,
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(evaluate(&mesh, material(), &zero, work_limited, || false).is_ok());
    assert!(zero.iter().flatten().all(|x| *x == 0.));
}

#[test]
fn disconnected_component_requires_its_own_rigid_constraints() {
    let mut vertices = Vec::new();
    for dx in [0., 2.] {
        vertices.extend([
            Point3::new(dx, 0., 0.),
            Point3::new(dx + 1., 0., 0.),
            Point3::new(dx, 1., 0.),
            Point3::new(dx, 0., 1.),
        ]);
    }
    let mesh = TetrahedralMesh::new(
        vertices,
        vec![[0, 1, 2, 3], [4, 5, 6, 7]],
        Default::default(),
        || false,
    )
    .unwrap();
    let zero = vec![[0.; 3]; 8];
    let fixed = [(0, 0), (0, 1), (0, 2), (1, 1), (1, 2), (2, 2)].map(|(vertex, axis)| Constraint {
        vertex,
        axis,
        displacement_m: 0.,
    });
    assert!(matches!(
        solve(
            &mesh,
            material(),
            &zero,
            &[],
            &fixed,
            Options::default(),
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    let mut both = fixed.to_vec();
    both.extend(fixed.iter().map(|c| Constraint {
        vertex: c.vertex + 4,
        ..*c
    }));
    assert!(
        solve(
            &mesh,
            material(),
            &zero,
            &[],
            &both,
            Options::default(),
            || false
        )
        .is_ok()
    );
}
