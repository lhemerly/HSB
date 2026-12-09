use hemo_core::Error;
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{
    Constraint,
    hyperelastic::{
        Limits, Material, active,
        static_solve::{Options, solve_active},
    },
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

#[test]
fn active_stress_has_expected_force_rotation_and_consistent_tangent() {
    let mesh = mesh();
    let fibers = [[1., 0., 0.]];
    let tension = [1000.];
    let field = active::Field {
        reference_fibers: &fibers,
        tension_pa: &tension,
    };
    let zero = [[0.; 3]; 4];
    let state =
        active::evaluate(&mesh, material(), &zero, field, Limits::default(), || false).unwrap();
    close(state.strain_energy_j, 0., 0., 1e-9);
    close(
        state.cells[0].response.first_piola_pa[0][0],
        1000.,
        0.,
        1e-9,
    );
    close(state.internal_force_n[0][0], -1000. / 6., 0., 1e-9);
    close(state.internal_force_n[1][0], 1000. / 6., 0., 1e-9);
    let rotated = [[0., 0., 0.], [-1., 1., 0.], [-1., -1., 0.], [0., 0., 0.]];
    let rotation = active::evaluate(
        &mesh,
        material(),
        &rotated,
        field,
        Limits::default(),
        || false,
    )
    .unwrap();
    close(
        rotation.cells[0].response.first_piola_pa[1][0],
        1000.,
        0.,
        1e-8,
    );
    close(
        rotation.cells[0].response.first_piola_pa[0][0],
        0.,
        0.,
        1e-8,
    );
    let u = [
        [0., 0., 0.],
        [0.08, 0.02, 0.],
        [-0.02, 0.03, 0.01],
        [0., 0.01, -0.02],
    ];
    let d = [
        [0.04, 0.03, -0.02],
        [-0.01, 0.08, 0.02],
        [0.07, -0.03, 0.01],
        [0.02, 0.04, -0.06],
    ];
    let action =
        active::tangent_action(&mesh, material(), &u, &d, field, Limits::default(), || {
            false
        })
        .unwrap();
    let eps = 1e-6;
    let plus: Vec<_> = u
        .iter()
        .zip(&d)
        .map(|(x, h)| std::array::from_fn(|i| x[i] + eps * h[i]))
        .collect();
    let minus: Vec<_> = u
        .iter()
        .zip(&d)
        .map(|(x, h)| std::array::from_fn(|i| x[i] - eps * h[i]))
        .collect();
    let p = active::evaluate(&mesh, material(), &plus, field, Limits::default(), || false).unwrap();
    let m = active::evaluate(&mesh, material(), &minus, field, Limits::default(), || {
        false
    })
    .unwrap();
    for (i, row) in action.iter().enumerate() {
        for (j, &val) in row.iter().enumerate() {
            close(
                val,
                (p.internal_force_n[i][j] - m.internal_force_n[i][j]) / (2. * eps),
                2e-7,
                1e-5,
            );
        }
    }
}

#[test]
fn active_fiber_shortens_a_free_degree_and_rejects_invalid_inputs() {
    let mesh = mesh();
    let fibers = [[1., 0., 0.]];
    let tension = [10_000.];
    let field = active::Field {
        reference_fibers: &fibers,
        tension_pa: &tension,
    };
    let zero = [[0.; 3]; 4];
    let mut constraints = Vec::new();
    for vertex in 0..4 {
        for axis in 0..3 {
            if (vertex, axis) != (1, 0) {
                constraints.push(Constraint {
                    vertex,
                    axis,
                    displacement_m: 0.,
                });
            }
        }
    }
    let options = Options {
        absolute_tolerance_n: 1e-7,
        ..Default::default()
    };
    let sol = solve_active(
        &mesh,
        material(),
        &zero,
        &zero,
        &constraints,
        field,
        options,
        || false,
    )
    .unwrap();
    let stretch = 1. + sol.displacement_m[1][0];
    assert!(stretch > 0.9 && stretch < 1.0);
    let passive = hemo_mechanics::hyperelastic::material_response(
        material(),
        [[stretch, 0., 0.], [0., 1., 0.], [0., 0., 1.]],
    )
    .unwrap();
    close(
        passive.first_piola_pa[0][0] + tension[0] * stretch,
        0.,
        0.,
        1e-5,
    );
    assert!(sol.free_residual_norm_n <= 1e-7);
    let bad_fibers = [[2., 0., 0.]];
    let bad = active::Field {
        reference_fibers: &bad_fibers,
        tension_pa: &tension,
    };
    assert!(matches!(
        active::evaluate(&mesh, material(), &zero, bad, Limits::default(), || false),
        Err(Error::InvalidInput(_))
    ));
    let negative = [-1.];
    let bad = active::Field {
        reference_fibers: &fibers,
        tension_pa: &negative,
    };
    assert!(matches!(
        active::evaluate(&mesh, material(), &zero, bad, Limits::default(), || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(active::evaluate(&mesh, material(), &zero, field, Limits::default(), || true).is_err());
    let small_budget = Options {
        maximum_cell_applications: 1,
        ..options
    };
    assert!(matches!(
        solve_active(
            &mesh,
            material(),
            &zero,
            &zero,
            &constraints,
            field,
            small_budget,
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
}

#[test]
fn cellwise_fibers_are_distinct_and_zero_tension_recovers_passive_response() {
    let mesh = TetrahedralMesh::new(
        vec![
            Point3::new(0., 0., 0.),
            Point3::new(1., 0., 0.),
            Point3::new(0., 1., 0.),
            Point3::new(0., 0., 1.),
            Point3::new(0., 0., -1.),
        ],
        vec![[0, 1, 2, 3], [0, 2, 1, 4]],
        Default::default(),
        || false,
    )
    .unwrap();
    let fibers = [[1., 0., 0.], [0., -1., 0.]];
    let tension = [1000., 2000.];
    let zero = [[0.; 3]; 5];
    let state = active::evaluate(
        &mesh,
        material(),
        &zero,
        active::Field {
            reference_fibers: &fibers,
            tension_pa: &tension,
        },
        Limits::default(),
        || false,
    )
    .unwrap();
    close(
        state.cells[0].response.first_piola_pa[0][0],
        1000.,
        0.,
        1e-8,
    );
    close(
        state.cells[1].response.first_piola_pa[1][1],
        2000.,
        0.,
        1e-8,
    );
    close(state.cells[1].response.first_piola_pa[0][0], 0., 0., 1e-8);
    for axis in 0..3 {
        close(
            state.internal_force_n.iter().map(|f| f[axis]).sum(),
            0.,
            0.,
            1e-9,
        );
    }
    let no_tension = [0., 0.];
    let passive =
        hemo_mechanics::hyperelastic::evaluate(&mesh, material(), &zero, Limits::default(), || {
            false
        })
        .unwrap();
    let inactive = active::evaluate(
        &mesh,
        material(),
        &zero,
        active::Field {
            reference_fibers: &fibers,
            tension_pa: &no_tension,
        },
        Limits::default(),
        || false,
    )
    .unwrap();
    assert_eq!(passive.internal_force_n, inactive.internal_force_n);
    assert_eq!(passive.strain_energy_j, inactive.strain_energy_j);
    let short = active::Field {
        reference_fibers: &fibers[..1],
        tension_pa: &tension,
    };
    assert!(matches!(
        active::evaluate(&mesh, material(), &zero, short, Limits::default(), || false),
        Err(Error::InvalidInput(_))
    ));
}
