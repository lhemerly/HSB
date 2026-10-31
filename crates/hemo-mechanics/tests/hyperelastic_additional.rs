use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{
    Constraint,
    hyperelastic::{
        Material, material_response, material_tangent_action,
        static_solve::{Options, solve},
    },
};

fn close(actual: f64, expected: f64, tolerance: f64) {
    assert!(
        (actual - expected).abs() <= tolerance,
        "{actual} != {expected}"
    );
}

#[test]
fn dilation_has_analytical_pressure_and_zero_deviatoric_stress() {
    let e = 1e6;
    let nu = 0.3;
    let bulk = e / (3.0 * (1.0 - 2.0 * nu));
    let stretch: f64 = 1.2;
    let j = stretch.powi(3);
    let response = material_response(
        Material {
            young_modulus_pa: e,
            poisson_ratio: nu,
        },
        [[stretch, 0., 0.], [0., stretch, 0.], [0., 0., stretch]],
    )
    .unwrap();
    let expected_stress = bulk * (j - 1.0) / stretch;
    let expected_energy = bulk * (j - j.ln() - 1.0);
    close(response.energy_density_j_m3, expected_energy, 1e-8);
    for i in 0..3 {
        for k in 0..3 {
            close(
                response.first_piola_pa[i][k],
                if i == k { expected_stress } else { 0.0 },
                1e-8,
            );
        }
    }
}

#[test]
fn tangent_obeys_energy_hessian_symmetry() {
    let m = Material {
        young_modulus_pa: 1e6,
        poisson_ratio: 0.3,
    };
    let f = [[1.1, 0.13, -0.02], [0.03, 0.9, 0.04], [0., 0.02, 1.2]];
    let h = [[0.1, -0.2, 0.05], [0.07, 0.2, 0.], [-0.03, 0.04, 0.11]];
    let k = [[-0.03, 0.06, 0.1], [0.04, -0.1, 0.12], [0.08, 0.01, -0.04]];
    let dh = material_tangent_action(m, f, h).unwrap();
    let dk = material_tangent_action(m, f, k).unwrap();
    let h_dk: f64 = h
        .iter()
        .flatten()
        .zip(dk.iter().flatten())
        .map(|(a, b)| a * b)
        .sum();
    let k_dh: f64 = k
        .iter()
        .flatten()
        .zip(dh.iter().flatten())
        .map(|(a, b)| a * b)
        .sum();
    close(h_dk, k_dh, 1e-8);
}

#[test]
fn nonlinear_solver_matches_analytical_uniaxial_load() {
    let mesh = TetrahedralMesh::new(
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
    .unwrap();
    let e = 1e6;
    let nu = 0.3;
    let stretch: f64 = 1.25;
    let mu = e / (2.0 * (1.0 + nu));
    let bulk = e / (3.0 * (1.0 - 2.0 * nu));
    let invariant = stretch * stretch + 2.0;
    let p11 = mu * stretch.powf(-2.0 / 3.0) * (stretch - invariant / (3.0 * stretch))
        + bulk * (stretch - 1.0) / stretch;
    let mut load = [[0.; 3]; 4];
    load[1][0] = p11 / 6.0;
    let fixed: Vec<_> = (0..4)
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
    let result = solve(
        &mesh,
        Material {
            young_modulus_pa: e,
            poisson_ratio: nu,
        },
        &[[0.; 3]; 4],
        &load,
        &fixed,
        Options {
            relative_tolerance: 1e-11,
            absolute_tolerance_n: 1e-9,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    close(result.displacement_m[1][0], stretch - 1.0, 1e-10);
}
