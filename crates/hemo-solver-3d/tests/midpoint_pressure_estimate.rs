#![cfg(feature = "tetra-stokes")]
use hemo_solver_3d::tetra_p2::pressure_estimate::estimate_endpoint;

#[test]
fn unequal_steps_recover_constant_and_linear_fields() {
    // Previous midpoint t=-0.3; current midpoint t=0.1; endpoint t=0.2.
    let p = estimate_endpoint(&[3.0, 2.0 - 0.3 * 7.0], 0.6, &[3.0, 2.0 + 0.1 * 7.0], 0.2).unwrap();
    assert_eq!(p[0], 3.0);
    assert!((p[1] - 3.4).abs() < 1e-14);
}

#[test]
fn quadratic_estimate_has_second_order_error() {
    let err = |h: f64| {
        let p = estimate_endpoint(&[(-0.5 * h).powi(2)], h, &[(0.5 * h).powi(2)], h).unwrap()[0];
        (p - h * h).abs()
    };
    assert!((err(0.5) / err(0.25) - 4.0).abs() < 1e-12);
}

#[test]
fn invalid_shapes_steps_values_and_overflow_are_rejected() {
    assert!(estimate_endpoint(&[], 1.0, &[], 1.0).is_err());
    assert!(estimate_endpoint(&[1.0], 1.0, &[1.0, 2.0], 1.0).is_err());
    assert!(estimate_endpoint(&[1.0], 0.0, &[1.0], 1.0).is_err());
    assert!(estimate_endpoint(&[1.0], f64::INFINITY, &[1.0], 1.0).is_err());
    assert!(estimate_endpoint(&[f64::NAN], 1.0, &[1.0], 1.0).is_err());
    assert!(estimate_endpoint(&[-f64::MAX], 1.0, &[f64::MAX], 1.0).is_err());
    assert!(estimate_endpoint(&vec![0.0; 40_001], 1.0, &vec![0.0; 40_001], 1.0).is_err());
    assert_eq!(
        estimate_endpoint(&[1.0], f64::MAX, &[1.0], f64::MAX).unwrap(),
        vec![1.0]
    );
}
