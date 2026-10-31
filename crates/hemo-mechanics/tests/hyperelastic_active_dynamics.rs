use hemo_core::Error;
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{
    dynamics::FixedDof,
    hyperelastic::{
        Material, active,
        dynamics::{Acceptance, DynamicBody},
        material_response,
        static_solve::Options,
    },
};
use std::f64::consts::PI;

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
        young_modulus_pa: 100.,
        poisson_ratio: 0.3,
    }
}
fn fixed() -> Vec<FixedDof> {
    let mut fixed = vec![];
    for vertex in 0..4 {
        for axis in 0..3 {
            if (vertex, axis) != (1, 0) {
                fixed.push(FixedDof { vertex, axis });
            }
        }
    }
    fixed
}
fn options() -> Options {
    Options {
        absolute_tolerance_n: 1e-9,
        relative_tolerance: 1e-11,
        linear_relative_tolerance: 1e-10,
        ..Default::default()
    }
}
fn tension(t: f64) -> f64 {
    12. * (PI * t / 0.05).sin().powi(2)
}
fn rhs(t: f64, state: [f64; 2]) -> [f64; 2] {
    let stretch = 1. + state[0];
    let passive = material_response(material(), [[stretch, 0., 0.], [0., 1., 0.], [0., 0., 1.]])
        .unwrap()
        .first_piola_pa[0][0];
    [state[1], -4. * (passive + tension(t) * stretch)]
}
fn reference() -> [f64; 2] {
    let mut x = [0., 0.];
    let dt = 0.05 / 10000.;
    for i in 0..10000 {
        let t = i as f64 * dt;
        let a = rhs(t, x);
        let b = rhs(t + dt / 2., [x[0] + dt * a[0] / 2., x[1] + dt * a[1] / 2.]);
        let c = rhs(t + dt / 2., [x[0] + dt * b[0] / 2., x[1] + dt * b[1] / 2.]);
        let d = rhs(t + dt, [x[0] + dt * c[0], x[1] + dt * c[1]]);
        for j in 0..2 {
            x[j] += dt * (a[j] + 2. * b[j] + 2. * c[j] + d[j]) / 6.;
        }
    }
    x
}
fn run(n: usize) -> ([f64; 2], f64) {
    let mesh = mesh();
    let body = DynamicBody::new(&mesh, material(), 1., &fixed(), options(), || false).unwrap();
    let fibers = [[1., 0., 0.]];
    let initial = [0.];
    let zero = [[0.; 3]; 4];
    let mut state = body
        .initial_active_state(
            &zero,
            &zero,
            &zero,
            active::Field {
                reference_fibers: &fibers,
                tension_pa: &initial,
            },
            || false,
        )
        .unwrap();
    let dt = 0.05 / n as f64;
    let mut work = 0.;
    for i in 1..=n {
        let old_u = state.displacement_m()[1][0];
        let old_tension = state.tension_pa()[0];
        let next = [tension(i as f64 * dt)];
        let trial = state.trial_step(dt, &zero, &next, || false).unwrap();
        let diag = trial.diagnostics();
        assert_eq!(diag.external_work_j, 0.);
        assert!(diag.free_residual_norm_n <= 1e-9);
        let balance = diag.final_kinetic_energy_j + diag.final_passive_strain_energy_j
            - diag.initial_kinetic_energy_j
            - diag.initial_passive_strain_energy_j
            - diag.external_work_j
            - diag.active_work_j;
        assert!((balance - diag.energy_residual_j).abs() < 1e-15);
        let active_work = diag.active_work_j;
        work += active_work;
        state = trial
            .commit(Acceptance {
                relative_energy_residual: 0.1,
                absolute_energy_residual_j: 1e-8,
            })
            .unwrap();
        let new_u = state.displacement_m()[1][0];
        let expected_force = next[0] * (1. + new_u) / 6.;
        let expected_work =
            -0.5 * (old_tension * (1. + old_u) / 6. + expected_force) * (new_u - old_u);
        assert!((state.active_force_n()[1][0] - expected_force).abs() < 1e-14);
        assert!((active_work - expected_work).abs() < 1e-14);
    }
    (
        [state.displacement_m()[1][0], state.velocity_m_s()[1][0]],
        work,
    )
}

#[test]
fn time_varying_active_tension_converges_to_independent_rk4() {
    let reference = reference();
    let (coarse, _) = run(160);
    let (fine, work) = run(320);
    let coarse_error = (coarse[0] - reference[0])
        .abs()
        .max((coarse[1] - reference[1]).abs());
    let fine_error = (fine[0] - reference[0])
        .abs()
        .max((fine[1] - reference[1]).abs());
    assert!(
        fine_error < coarse_error * 0.35,
        "coarse={coarse_error} fine={fine_error}"
    );
    assert!(
        fine_error < 1e-5 && work > 0.,
        "fine={fine_error} work={work}"
    );
}

#[test]
fn initial_active_acceleration_and_failed_trials_leave_the_state_intact() {
    let mesh = mesh();
    let body = DynamicBody::new(&mesh, material(), 1., &fixed(), options(), || false).unwrap();
    let fibers = [[1., 0., 0.]];
    let initial = [10.];
    let zero = [[0.; 3]; 4];
    let state = body
        .initial_active_state(
            &zero,
            &zero,
            &zero,
            active::Field {
                reference_fibers: &fibers,
                tension_pa: &initial,
            },
            || false,
        )
        .unwrap();
    assert!((state.acceleration_m_s2()[1][0] + 40.).abs() < 1e-12);
    assert!((state.active_force_n()[1][0] - 10. / 6.).abs() < 1e-12);
    assert!(state.trial_step(0., &zero, &initial, || false).is_err());
    assert!(state.trial_step(0.001, &zero, &[-1.], || false).is_err());
    assert!(state.trial_step(0.001, &zero, &[], || false).is_err());
    assert!(state.trial_step(0.001, &zero, &initial, || true).is_err());
    let trial = state.trial_step(0.001, &zero, &initial, || false).unwrap();
    assert!(
        trial
            .commit(Acceptance {
                relative_energy_residual: 0.,
                absolute_energy_residual_j: 0.
            })
            .is_err()
    );
    assert_eq!(state.time_s(), 0.);
    assert_eq!(state.tension_pa(), &initial);
    assert_eq!(state.displacement_m(), &zero);
    let limit = (options().maximum_linear_iterations + options().maximum_backtracks + 2)
        * options().maximum_newton_iterations
        + 1;
    let budget_options = Options {
        maximum_cell_applications: 4 * limit + 1,
        ..options()
    };
    let bounded =
        DynamicBody::new(&mesh, material(), 1., &fixed(), budget_options, || false).unwrap();
    let s = bounded
        .initial_active_state(
            &zero,
            &zero,
            &zero,
            active::Field {
                reference_fibers: &fibers,
                tension_pa: &initial,
            },
            || false,
        )
        .unwrap();
    assert!(matches!(
        s.trial_step(0.001, &zero, &initial, || false),
        Err(Error::ResourceLimit(_))
    ));
}

#[test]
fn zero_activation_tracks_passive_dynamics() {
    let mesh = mesh();
    let body = DynamicBody::new(&mesh, material(), 1., &fixed(), options(), || false).unwrap();
    let mut fibers = [[1., 0., 0.]];
    let inactive = [0.];
    let force = [[0.; 3]; 4];
    let displacement = [[0.; 3]; 4];
    let mut velocity = [[0.; 3]; 4];
    velocity[1][0] = 0.01;
    let mut active_state = body
        .initial_active_state(
            &displacement,
            &velocity,
            &force,
            active::Field {
                reference_fibers: &fibers,
                tension_pa: &inactive,
            },
            || false,
        )
        .unwrap();
    fibers[0] = [0., 1., 0.];
    assert_eq!(fibers[0], [0., 1., 0.]);
    assert_eq!(active_state.reference_fibers(), &[[1., 0., 0.]]);
    let mut passive_state = body
        .initial_state(&displacement, &velocity, &force, || false)
        .unwrap();
    let acceptance = Acceptance {
        relative_energy_residual: 0.1,
        absolute_energy_residual_j: 1e-8,
    };
    for _ in 0..10 {
        let trial = active_state
            .trial_step(0.0005, &force, &inactive, || false)
            .unwrap();
        assert_eq!(trial.diagnostics().active_work_j, 0.);
        active_state = trial.commit(acceptance).unwrap();
        passive_state = passive_state
            .trial_step(0.0005, &force, || false)
            .unwrap()
            .commit(acceptance)
            .unwrap();
        for (a, b) in active_state
            .displacement_m()
            .iter()
            .flatten()
            .zip(passive_state.displacement_m().iter().flatten())
        {
            assert!((a - b).abs() < 1e-12);
        }
        for (a, b) in active_state
            .velocity_m_s()
            .iter()
            .flatten()
            .zip(passive_state.velocity_m_s().iter().flatten())
        {
            assert!((a - b).abs() < 1e-12);
        }
    }
}
