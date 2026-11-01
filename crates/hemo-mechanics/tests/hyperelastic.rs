use hemo_core::Error;
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::Constraint;
use hemo_mechanics::hyperelastic::static_solve::{Options as StaticOptions, solve};
use hemo_mechanics::hyperelastic::{
    Limits, Material, evaluate, material_response, material_tangent_action, tangent_action,
};

fn mesh() -> TetrahedralMesh {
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
fn material() -> Material {
    Material {
        young_modulus_pa: 1e6,
        poisson_ratio: 0.3,
    }
}
fn close(a: f64, b: f64, rel: f64, abs: f64) {
    assert!(
        (a - b).abs() <= abs + rel * a.abs().max(b.abs()),
        "{a} != {b}"
    );
}
fn mul(a: [[f64; 3]; 3], b: [[f64; 3]; 3]) -> [[f64; 3]; 3] {
    std::array::from_fn(|i| std::array::from_fn(|j| (0..3).map(|k| a[i][k] * b[k][j]).sum()))
}

#[test]
fn tiny_shear_retains_its_analytical_energy() {
    let mat = material();
    let mu = mat.young_modulus_pa / (2.0 * (1.0 + mat.poisson_ratio));
    for shear in [1e-10_f64, 1e-8, 1e-5, 0.000999999, 0.001000001] {
        let response =
            material_response(mat, [[1.0, shear, 0.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]]).unwrap();
        close(
            response.energy_density_j_m3,
            0.5 * mu * shear * shear,
            2e-9,
            0.0,
        );
        close(response.first_piola_pa[0][1], mu * shear, 1e-12, 0.0);
    }
}

// Reference energies independently computed from the direct material formula
// using 65-digit decimal arithmetic and the exact binary64 matrix entries.
#[test]
fn mixed_small_strains_match_high_precision_energy() {
    let cases = [
        (-0.04, 11.171543573297093),
        (-0.0079, 0.4254749311661574),
        (-0.001001, 0.0067972649786251305),
        (-0.0005, 0.001695316132291065),
        (0.0005, 0.0016941077097145773),
        (0.001001, 0.0067875685617517995),
        (0.0079, 0.4207083278906968),
        (0.04, 10.55213668480145),
        (0.049999999, 16.380163259996017),
        (0.050000001, 16.38016454918413),
    ];
    for (d, expected) in cases {
        let result = material_response(
            Material {
                young_modulus_pa: 10000.0,
                poisson_ratio: 0.3,
            },
            [
                [1.0 + d, 0.3 * d, 0.0],
                [0.0, 1.0 - 0.7 * d, 0.0],
                [0.0, 0.0, 1.0 + 0.2 * d],
            ],
        )
        .unwrap();
        close(result.energy_density_j_m3, expected, 2e-12, 0.0);
    }
}

#[test]
fn tiny_uniform_dilation_retains_volumetric_energy() {
    let mat = material();
    let bulk = mat.young_modulus_pa / (3.0 * (1.0 - 2.0 * mat.poisson_ratio));
    let stretch = 1.0_f64 + 1e-6;
    let h = stretch - 1.0;
    let delta_j = 3.0 * h + 3.0 * h * h + h * h * h;
    let expected = bulk * delta_j * delta_j * (0.5 - delta_j / 3.0 + delta_j * delta_j / 4.0);
    let response = material_response(
        mat,
        [
            [stretch, 0.0, 0.0],
            [0.0, stretch, 0.0],
            [0.0, 0.0, stretch],
        ],
    )
    .unwrap();
    close(response.energy_density_j_m3, expected, 1e-8, 1e-18);
}

#[test]
fn stress_is_energy_gradient_and_tangent_is_stress_derivative() {
    for f in [
        [[1.2, 0.15, -0.05], [0.02, 0.9, 0.12], [0.03, -0.04, 1.1]],
        [[0.8, -0.08, 0.], [0.02, 1.3, 0.04], [0.01, 0., 0.95]],
    ] {
        let response = material_response(material(), f).unwrap();
        let epsilon = 1e-6;
        for i in 0..3 {
            for j in 0..3 {
                let mut plus = f;
                let mut minus = f;
                plus[i][j] += epsilon;
                minus[i][j] -= epsilon;
                let derivative = (material_response(material(), plus)
                    .unwrap()
                    .energy_density_j_m3
                    - material_response(material(), minus)
                        .unwrap()
                        .energy_density_j_m3)
                    / (2.0 * epsilon);
                close(response.first_piola_pa[i][j], derivative, 1e-7, 1e-4);
            }
        }
        let h = [[0.1, -0.2, 0.3], [0.15, 0.08, -0.12], [0.04, 0.06, -0.09]];
        let action = material_tangent_action(material(), f, h).unwrap();
        let mut plus = f;
        let mut minus = f;
        for i in 0..3 {
            for j in 0..3 {
                plus[i][j] += epsilon * h[i][j];
                minus[i][j] -= epsilon * h[i][j];
            }
        }
        let pplus = material_response(material(), plus).unwrap().first_piola_pa;
        let pminus = material_response(material(), minus).unwrap().first_piola_pa;
        for i in 0..3 {
            for j in 0..3 {
                close(
                    action[i][j],
                    (pplus[i][j] - pminus[i][j]) / (2.0 * epsilon),
                    1e-7,
                    1e-4,
                );
            }
        }
    }
}

#[test]
fn rigid_rotation_has_zero_energy_and_response_is_objective() {
    let q = [[0., -1., 0.], [1., 0., 0.], [0., 0., 1.]];
    let rigid = material_response(material(), q).unwrap();
    close(rigid.energy_density_j_m3, 0., 0., 1e-9);
    for x in rigid.first_piola_pa.into_iter().flatten() {
        close(x, 0., 0., 1e-9);
    }
    let f = [[1.1, 0.2, 0.], [0., 0.9, 0.1], [0.03, 0., 1.05]];
    let before = material_response(material(), f).unwrap();
    let after = material_response(material(), mul(q, f)).unwrap();
    close(
        before.energy_density_j_m3,
        after.energy_density_j_m3,
        1e-13,
        1e-9,
    );
    let expected = mul(q, before.first_piola_pa);
    for (a, b) in after
        .first_piola_pa
        .into_iter()
        .flatten()
        .zip(expected.into_iter().flatten())
    {
        close(a, b, 1e-13, 1e-8);
    }
}

#[test]
fn tetrahedral_force_and_tangent_match_energy_and_force_differences() {
    let mesh = mesh();
    let displacement = [
        [0.1, -0.2, 0.3],
        [0.3, -0.18, 0.31],
        [0.25, -0.3, 0.27],
        [0.05, -0.08, 0.4],
    ];
    let direction = [
        [0.04, 0.03, -0.02],
        [-0.01, 0.08, 0.02],
        [0.07, -0.03, 0.01],
        [0.02, 0.04, -0.06],
    ];
    let state = evaluate(&mesh, material(), &displacement, Limits::default(), || {
        false
    })
    .unwrap();
    let action = tangent_action(
        &mesh,
        material(),
        &displacement,
        &direction,
        Limits::default(),
        || false,
    )
    .unwrap();
    let epsilon = 1e-6;
    let plus: Vec<_> = displacement
        .iter()
        .zip(&direction)
        .map(|(u, d)| std::array::from_fn(|i| u[i] + epsilon * d[i]))
        .collect();
    let minus: Vec<_> = displacement
        .iter()
        .zip(&direction)
        .map(|(u, d)| std::array::from_fn(|i| u[i] - epsilon * d[i]))
        .collect();
    let a = evaluate(&mesh, material(), &plus, Limits::default(), || false).unwrap();
    let b = evaluate(&mesh, material(), &minus, Limits::default(), || false).unwrap();
    let work: f64 = state
        .internal_force_n
        .iter()
        .zip(&direction)
        .flat_map(|(f, d)| (0..3).map(move |i| f[i] * d[i]))
        .sum();
    close(
        work,
        (a.strain_energy_j - b.strain_energy_j) / (2.0 * epsilon),
        1e-7,
        1e-5,
    );
    for (vertex, values) in action.iter().enumerate() {
        for (axis, value) in values.iter().enumerate() {
            close(
                *value,
                (a.internal_force_n[vertex][axis] - b.internal_force_n[vertex][axis])
                    / (2.0 * epsilon),
                1e-7,
                1e-5,
            );
        }
    }
    for axis in 0..3 {
        close(
            state.internal_force_n.iter().map(|f| f[axis]).sum(),
            0.,
            0.,
            1e-9,
        );
    }
}

#[test]
fn rejects_inverted_fields_limits_and_cancellation() {
    let mesh = mesh();
    let zero = [[0.; 3]; 4];
    assert!(material_response(material(), [[-1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]).is_err());
    assert!(
        material_response(
            Material {
                young_modulus_pa: 0.,
                poisson_ratio: 0.3
            },
            [[1., 0., 0.], [0., 1., 0.], [0., 0., 1.]]
        )
        .is_err()
    );
    assert!(evaluate(&mesh, material(), &zero[..3], Limits::default(), || false).is_err());
    assert!(
        evaluate(
            &mesh,
            material(),
            &zero,
            Limits {
                maximum_cells: 0,
                ..Default::default()
            },
            || false
        )
        .is_err()
    );
    assert!(matches!(
        evaluate(&mesh, material(), &zero, Limits::default(), || true),
        Err(Error::Cancelled)
    ));
}

#[test]
fn nonlinear_static_solve_recovers_a_known_large_deformation() {
    let mesh = mesh();
    let mut target = [[0.0; 3]; 4];
    target[1][0] = 0.25;
    let reference = evaluate(&mesh, material(), &target, Limits::default(), || false).unwrap();
    let mut loads = [[0.0; 3]; 4];
    loads[1][0] = reference.internal_force_n[1][0];
    let constraints: Vec<_> = (0..4)
        .flat_map(|vertex| {
            (0..3).filter_map(move |axis| {
                (vertex != 1 || axis != 0).then_some(Constraint {
                    vertex,
                    axis,
                    displacement_m: 0.0,
                })
            })
        })
        .collect();
    let options = StaticOptions {
        relative_tolerance: 1e-11,
        absolute_tolerance_n: 1e-9,
        ..Default::default()
    };
    let result = solve(
        &mesh,
        material(),
        &[[0.0; 3]; 4],
        &loads,
        &constraints,
        options,
        || false,
    )
    .unwrap();
    close(result.displacement_m[1][0], target[1][0], 1e-10, 1e-12);
    assert!(result.iterations > 0 && result.linear_iterations > 0);
    assert!(
        result.free_residual_norm_n
            <= options.absolute_tolerance_n + options.relative_tolerance * loads[1][0].abs()
    );
    close(
        result.evaluation.strain_energy_j,
        reference.strain_energy_j,
        1e-10,
        1e-8,
    );
    for axis in 0..3 {
        close(
            result
                .reaction_force_n
                .iter()
                .zip(&loads)
                .map(|(r, f)| r[axis] + f[axis])
                .sum(),
            0.,
            0.,
            1e-6,
        );
    }
    let mut duplicated = constraints.clone();
    duplicated.push(constraints[0]);
    assert!(
        solve(
            &mesh,
            material(),
            &[[0.0; 3]; 4],
            &loads,
            &duplicated,
            options,
            || false
        )
        .is_err()
    );
    assert!(matches!(
        solve(
            &mesh,
            material(),
            &[[0.0; 3]; 4],
            &loads,
            &constraints,
            StaticOptions {
                maximum_cell_applications: 1,
                ..options
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        solve(
            &mesh,
            material(),
            &[[0.0; 3]; 4],
            &loads,
            &constraints,
            options,
            || true
        ),
        Err(Error::Cancelled)
    ));
}
