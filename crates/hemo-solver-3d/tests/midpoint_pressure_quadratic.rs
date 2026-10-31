#![cfg(feature = "tetra-stokes")]
use hemo_solver_3d::tetra_p2::pressure_estimate::estimate_endpoint_quadratic;

#[test]
fn exact_quadratic_at_unequal_midpoints_and_large_finite_steps() {
    // Step intervals: [-0.6,-0.3], [-0.3,-0.1], [-0.1,0.0].
    let f = |t: f64| 2.0 + 3.0 * t - 4.0 * t * t;
    let a = [f(-0.45)];
    let b = [f(-0.2)];
    let c = [f(-0.05)];
    let result = estimate_endpoint_quadratic([&a, &b, &c], [0.3, 0.2, 0.1]).unwrap();
    assert!((result[0] - f(0.0)).abs() < 1e-14);
    assert!(
        (estimate_endpoint_quadratic([&[1.0], &[1.0], &[1.0]], [f64::MAX; 3]).unwrap()[0] - 1.0)
            .abs()
            < 1e-14
    );
}

#[test]
fn cubic_error_decreases_at_third_order() {
    let error = |h: f64| {
        let old = [(-2.5 * h).powi(3)];
        let prev = [(-1.5 * h).powi(3)];
        let current = [(-0.5 * h).powi(3)];
        estimate_endpoint_quadratic([&old, &prev, &current], [h; 3]).unwrap()[0].abs()
    };
    assert!((error(0.5) / error(0.25) - 8.0).abs() < 1e-12);
}

#[test]
fn invalid_values_shapes_and_extreme_step_amplification_are_rejected() {
    assert!(estimate_endpoint_quadratic([&[], &[], &[]], [1.0; 3]).is_err());
    assert!(estimate_endpoint_quadratic([&[1.0], &[1.0, 2.0], &[1.0]], [1.0; 3]).is_err());
    assert!(estimate_endpoint_quadratic([&[1.0], &[f64::NAN], &[1.0]], [1.0; 3]).is_err());
    assert!(estimate_endpoint_quadratic([&[1.0], &[1.0], &[1.0]], [0.0, 1.0, 1.0]).is_err());
    assert!(estimate_endpoint_quadratic([&[1.0], &[1.0], &[1.0]], [1e-12, 1e-12, 1.0]).is_err());
    assert!(
        estimate_endpoint_quadratic([&[f64::MAX], &[-f64::MAX], &[f64::MAX]], [1.0; 3]).is_err()
    );
}
