use hemo_core::Error;
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{
    dynamics::FixedDof,
    hyperelastic::{
        Material,
        dynamics::{Acceptance, DynamicBody},
        static_solve::Options,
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
fn options() -> Options {
    Options {
        relative_tolerance: 0.0,
        absolute_tolerance_n: 1e-7,
        linear_relative_tolerance: 1e-8,
        ..Default::default()
    }
}
fn acceptance() -> Acceptance {
    Acceptance {
        relative_energy_residual: 1e-3,
        absolute_energy_residual_j: 1e-10,
    }
}
fn fixed() -> Vec<FixedDof> {
    (0..4)
        .flat_map(|vertex| {
            (0..3).filter_map(move |axis| {
                (vertex != 1 || axis != 0).then_some(FixedDof { vertex, axis })
            })
        })
        .collect()
}
fn close(a: f64, b: f64, tolerance: f64) {
    assert!((a - b).abs() <= tolerance, "{a} != {b}");
}

// Independent scalar equation: P11 for F = diag(1+q,1,1), tetra
// reference volume 1/6 and lumped mass rho/24 at its only free DOF.
fn acceleration(q: f64) -> f64 {
    let e = 1e6;
    let nu = 0.3;
    let mu = e / (2. * (1. + nu));
    let bulk = e / (3. * (1. - 2. * nu));
    let s = 1. + q;
    let p = mu * s.powf(-2. / 3.) * (s - (s * s + 2.) / (3. * s)) + bulk * (s - 1.) / s;
    -p / 6. / (1000. / 24.)
}
fn reference(end: f64, steps: usize) -> (f64, f64) {
    let dt = end / steps as f64;
    let (mut q, mut v) = (0.05, 0.0);
    for _ in 0..steps {
        let k1 = (v, acceleration(q));
        let k2 = (v + dt * k1.1 / 2., acceleration(q + dt * k1.0 / 2.));
        let k3 = (v + dt * k2.1 / 2., acceleration(q + dt * k2.0 / 2.));
        let k4 = (v + dt * k3.1, acceleration(q + dt * k3.0));
        q += dt * (k1.0 + 2. * k2.0 + 2. * k3.0 + k4.0) / 6.;
        v += dt * (k1.1 + 2. * k2.1 + 2. * k3.1 + k4.1) / 6.;
    }
    (q, v)
}
fn run_oscillator(steps: usize) -> (f64, f64, f64) {
    let mesh = mesh();
    let body = DynamicBody::new(&mesh, material(), 1000., &fixed(), options(), || false).unwrap();
    let mut displacement = [[0.; 3]; 4];
    displacement[1][0] = 0.05;
    let zero = [[0.; 3]; 4];
    let mut state = body
        .initial_state(&displacement, &zero, &zero, || false)
        .unwrap();
    let initial_energy = state.kinetic_energy_j() + state.strain_energy_j();
    for _ in 0..steps {
        let trial = state
            .trial_step(0.05 / steps as f64, &zero, || false)
            .unwrap();
        assert!(trial.diagnostics().free_residual_norm_n < 1.01e-7);
        state = trial.commit(acceptance()).unwrap();
    }
    (
        state.displacement_m()[1][0],
        state.velocity_m_s()[1][0],
        ((state.kinetic_energy_j() + state.strain_energy_j()) / initial_energy - 1.).abs(),
    )
}

#[test]
fn nonlinear_oscillator_converges_to_independent_rk4() {
    let reference = reference(0.05, 100_000);
    let a = run_oscillator(100);
    let b = run_oscillator(200);
    let c = run_oscillator(400);
    let ea = (a.0 - reference.0).abs();
    let eb = (b.0 - reference.0).abs();
    let ec = (c.0 - reference.0).abs();
    assert!(
        ea / eb > 3.5 && eb / ec > 3.5 && ec < 1e-5,
        "{ea} {eb} {ec}"
    );
    assert!((c.1 - reference.1).abs() < 1e-3, "{} {}", c.1, reference.1);
    assert!(c.2 < 1e-4, "{}", c.2);
}

#[test]
fn free_rigid_translation_is_exact_and_preserves_energy() {
    let mesh = mesh();
    let body = DynamicBody::new(&mesh, material(), 1000., &[], options(), || false).unwrap();
    let u = [[0.; 3]; 4];
    let v = [[0.4, -0.2, 0.1]; 4];
    let f = [[0.; 3]; 4];
    let old = body.initial_state(&u, &v, &f, || false).unwrap();
    let trial = old.trial_step(0.01, &f, || false).unwrap();
    assert!(trial.diagnostics().energy_residual_j.abs() < 1e-10);
    let next = trial
        .commit(Acceptance {
            relative_energy_residual: 1e-8,
            absolute_energy_residual_j: 1e-10,
        })
        .unwrap();
    for (i, expected) in v.iter().enumerate() {
        for (j, value) in expected.iter().enumerate() {
            close(next.displacement_m()[i][j], 0.01 * value, 1e-12);
            close(next.velocity_m_s()[i][j], *value, 1e-10);
        }
    }
    close(next.time_s(), 0.01, 0.0);
    close(old.time_s(), 0., 0.0);
}

#[test]
fn uniform_constant_acceleration_tracks_applied_force_and_work() {
    let mesh = mesh();
    let body = DynamicBody::new(&mesh, material(), 1000., &[], options(), || false).unwrap();
    let u = [[0.; 3]; 4];
    let velocity = [[0.4, -0.2, 0.1]; 4];
    let acceleration = [0.3, -0.1, 0.2];
    let force: Vec<_> = body
        .lumped_mass_kg()
        .iter()
        .map(|m| acceleration.map(|a| m * a))
        .collect();
    let old = body.initial_state(&u, &velocity, &force, || false).unwrap();
    let trial = old.trial_step(0.01, &force, || false).unwrap();
    assert!(trial.diagnostics().energy_residual_j.abs() < 1e-9);
    let next = trial
        .commit(Acceptance {
            relative_energy_residual: 1e-8,
            absolute_energy_residual_j: 1e-9,
        })
        .unwrap();
    for (i, initial) in velocity.iter().enumerate() {
        for (j, &expected_acceleration) in acceleration.iter().enumerate() {
            close(
                next.displacement_m()[i][j],
                0.01 * initial[j] + 0.5 * 0.01_f64.powi(2) * expected_acceleration,
                1e-11,
            );
            close(
                next.velocity_m_s()[i][j],
                initial[j] + 0.01 * expected_acceleration,
                1e-9,
            );
            close(next.acceleration_m_s2()[i][j], expected_acceleration, 1e-7);
        }
    }
}

#[test]
fn invalid_inputs_and_failed_acceptance_preserve_previous_state() {
    let mesh = mesh();
    let body = DynamicBody::new(&mesh, material(), 1000., &fixed(), options(), || false).unwrap();
    let mut u = [[0.; 3]; 4];
    u[1][0] = 0.05;
    let zero = [[0.; 3]; 4];
    let state = body.initial_state(&u, &zero, &zero, || false).unwrap();
    assert!(state.trial_step(0., &zero, || false).is_err());
    assert!(matches!(
        state.trial_step(0.001, &zero, || true),
        Err(Error::Cancelled)
    ));
    assert!(
        state
            .trial_step(0.005, &zero, || false)
            .unwrap()
            .commit(Acceptance {
                relative_energy_residual: 0.,
                absolute_energy_residual_j: 0.
            })
            .is_err()
    );
    assert_eq!(state.time_s(), 0.);
    assert_eq!(state.displacement_m(), &u);
    let mut bad = u;
    bad[1][0] = -1.1;
    assert!(body.initial_state(&bad, &zero, &zero, || false).is_err());
    assert!(DynamicBody::new(&mesh, material(), 0., &fixed(), options(), || false).is_err());
}
