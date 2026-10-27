#![cfg(feature = "elastic-cavity")]
use hemo_core::Error;
use hemo_coupling::elastic_cavity::{CavityCase, Config};
use std::cell::Cell;

fn exact(c: Config) -> (f64, f64) {
    let k = c.young_modulus_pa * (1. - c.poisson_ratio)
        / ((1. + c.poisson_ratio) * (1. - 2. * c.poisson_ratio));
    let b = k + c.reference_fluid_bulk_modulus_pa - c.reference_pressure_pa;
    let u = 2. * c.reference_pressure_pa / (b + (b * b + 4. * k * c.reference_pressure_pa).sqrt());
    (u, k * u)
}
fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} != {b}, tol {tol}");
}

#[test]
fn nonlinear_pressure_feedback_matches_independent_closed_form() {
    let case = CavityCase::new().unwrap();
    for relaxation in [0.5, 1.] {
        let config = Config {
            pressure_relaxation: relaxation,
            ..Config::default()
        };
        let (u, p) = exact(config);
        let answer = case.solve(config, || false).unwrap();
        close(answer.pressure_pa, p, 2e-8);
        close(answer.fluid_volume_m3, 1. + u, 2e-12);
        assert!(
            answer.pressure_residual_pa <= 1e-8
                && answer.iterations > 1
                && answer.iterations <= config.maximum_iterations
        );
        assert!(answer.maximum_interface_displacement_error_m <= 1e-11);
        assert!(answer.maximum_cell_geometric_residual_m3 <= 1e-12);
        close(
            answer.fluid_interface_work_j,
            answer.structural_load_work_j,
            1e-10,
        );
        close(
            answer.structural_load_work_j,
            2. * answer.elastic_strain_energy_j,
            1e-10,
        );
        close(
            answer.fluid_interface_work_j,
            answer.pressure_volume_work_j,
            1e-10,
        );
        for (point, displacement) in case
            .solid_mesh()
            .vertices_m()
            .iter()
            .zip(&answer.solid_displacement_m)
        {
            close(displacement[0], if point.x == 1. { u } else { 0. }, 2e-12);
            close(displacement[1], 0., 1e-14);
            close(displacement[2], 0., 1e-14);
        }
    }
}

#[test]
fn zero_pressure_and_zero_bulk_controls_match_exact_solutions() {
    let case = CavityCase::new().unwrap();
    for config in [
        Config {
            reference_pressure_pa: 0.,
            ..Config::default()
        },
        Config {
            reference_fluid_bulk_modulus_pa: 0.,
            ..Config::default()
        },
    ] {
        let answer = case.solve(config, || false).unwrap();
        let (u, p) = exact(config);
        close(answer.pressure_pa, p, 2e-8);
        close(answer.fluid_volume_m3, 1. + u, 2e-12);
        close(
            answer.structural_load_work_j,
            2. * answer.elastic_strain_energy_j,
            1e-10,
        );
    }
}

#[test]
fn nonconvergence_and_cancellation_do_not_mutate_the_case() {
    let case = CavityCase::new().unwrap();
    let fluid = case.fluid_mesh().vertices_m().to_vec();
    let solid = case.solid_mesh().vertices_m().to_vec();
    let config = Config {
        maximum_iterations: 1,
        ..Config::default()
    };
    let err = case.solve(config, || false).unwrap_err();
    assert!(matches!(
        err.cause,
        Error::ResourceLimit("cavity pressure iteration limit")
    ));
    assert_eq!(err.completed_iterations, 1);
    assert!(err.last_pressure_residual_pa.unwrap() > 1e-8);
    let calls = Cell::new(0);
    let cancelled = case
        .solve(Config::default(), || {
            let n = calls.get() + 1;
            calls.set(n);
            n >= 20
        })
        .unwrap_err();
    assert_eq!(cancelled.cause, Error::Cancelled);
    assert_eq!(case.fluid_mesh().vertices_m(), fluid);
    assert_eq!(case.solid_mesh().vertices_m(), solid);
    let a = case.solve(Config::default(), || false).unwrap();
    let b = case.solve(Config::default(), || false).unwrap();
    assert_eq!(a.pressure_pa, b.pressure_pa);
    assert_eq!(a.solid_displacement_m, b.solid_displacement_m);
}

#[test]
fn cancellation_immediately_before_acceptance_returns_no_solution() {
    let case = CavityCase::new().unwrap();
    let config = Config {
        reference_fluid_bulk_modulus_pa: 0.,
        ..Config::default()
    };
    let calls = Cell::new(0usize);
    let accepted = case
        .solve(config, || {
            calls.set(calls.get() + 1);
            false
        })
        .unwrap();
    let last_call = calls.get();
    let replay = Cell::new(0usize);
    let failure = case
        .solve(config, || {
            let n = replay.get() + 1;
            replay.set(n);
            n >= last_call
        })
        .unwrap_err();
    assert_eq!(failure.cause, Error::Cancelled);
    assert_eq!(failure.completed_iterations, accepted.iterations);
    assert!(failure.last_pressure_residual_pa.unwrap() <= 1e-8);
}

#[test]
fn invalid_and_unsupported_parameters_never_return_a_solution() {
    let case = CavityCase::new().unwrap();
    let default = Config::default();
    for bad in [
        Config {
            young_modulus_pa: 0.,
            ..default
        },
        Config {
            poisson_ratio: 0.5,
            ..default
        },
        Config {
            reference_pressure_pa: -1.,
            ..default
        },
        Config {
            reference_fluid_bulk_modulus_pa: f64::NAN,
            ..default
        },
        Config {
            pressure_relaxation: 0.,
            ..default
        },
        Config {
            maximum_iterations: 0,
            ..default
        },
    ] {
        assert!(case.solve(bad, || false).is_err());
    }
}
