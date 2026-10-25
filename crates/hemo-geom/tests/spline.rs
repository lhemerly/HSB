use hemo_geom::{spline::*, *};
#[test]
fn coarse_sampling_cannot_hide_two_internal_stationary_points() {
    // x'(t)=0.01*(t-0.2)*(t-0.4). The tangents at 0, 0.5 and 1 point
    // forward, but the curve reverses between its two stationary points.
    let p1 = 0.01 * 0.08 / 3.0;
    let p2 = p1 - 0.01 * 0.22 / 3.0;
    let p3 = p2 + 0.01 * 0.48 / 3.0;
    let curve = CubicBezier::new([
        Point3::origin(),
        Point3::new(p1, 0., 0.),
        Point3::new(p2, 0., 0.),
        Point3::new(p3, 0., 0.),
    ])
    .unwrap();
    assert!(
        spline_tube(
            curve,
            0.0001,
            TubeOptions {
                maximum_chord_m: 0.01,
                curve_tolerance_m: 0.001,
                ..Default::default()
            }
        )
        .is_err()
    );
}
#[test]
fn straight_spline_tube_has_exact_polygonal_volume_and_fixed_ring_radius() {
    let curve = CubicBezier::new([
        Point3::origin(),
        Point3::new(0., 0., 0.01),
        Point3::new(0., 0., 0.02),
        Point3::new(0., 0., 0.03),
    ])
    .unwrap();
    let tube = spline_tube(curve, 0.002, Default::default()).unwrap();
    let expected = 0.5 * 24.0 * 0.002_f64.powi(2) * (std::f64::consts::TAU / 24.0).sin() * 0.03;
    assert!((tube.surface.signed_volume_m3().unwrap() / expected - 1.).abs() < 1e-12);
    assert!((tube.chord_length_m - 0.03).abs() < 1e-14);
    for (i, sample) in tube.samples.iter().enumerate() {
        for p in &tube.surface.mesh().vertices()[24 * i..24 * (i + 1)] {
            assert!(((p - sample.position_m).norm() - 0.002).abs() < 1e-14);
        }
    }
}
#[test]
fn bent_spline_tube_refines_toward_independent_swept_volume_integral() {
    let p = [
        Point3::new(0., 0., 0.),
        Point3::new(0.02, 0., 0.),
        Point3::new(0.02, 0., 0.02),
        Point3::new(0., 0., 0.02),
    ];
    let curve = CubicBezier::new(p).unwrap();
    let radius = 0.0005_f64;
    let speed = |t: f64| {
        let d = (p[1] - p[0]) * (3. * (1. - t).powi(2))
            + (p[2] - p[1]) * (6. * t * (1. - t))
            + (p[3] - p[2]) * (3. * t * t);
        d.norm()
    };
    let n = 10000;
    let length = (0..=n)
        .map(|i| {
            speed(i as f64 / n as f64)
                * if i == 0 || i == n {
                    1.
                } else if i % 2 == 0 {
                    2.
                } else {
                    4.
                }
        })
        .sum::<f64>()
        / (3. * n as f64);
    let exact = std::f64::consts::PI * radius * radius * length;
    let mut errors = Vec::new();
    for (chord, tol, radial) in [(0.004, 1e-4, 12), (0.001, 1e-6, 48)] {
        let tube = spline_tube(
            curve,
            radius,
            TubeOptions {
                maximum_chord_m: chord,
                curve_tolerance_m: tol,
                radial_segments: radial,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(
            tube.samples
                .windows(2)
                .all(|s| s[0].parameter < s[1].parameter
                    && (s[1].position_m - s[0].position_m).norm() <= chord)
        );
        errors.push((tube.surface.signed_volume_m3().unwrap() / exact - 1.).abs());
    }
    assert!(errors[1] < errors[0] / 4., "{errors:?}");
    assert!(errors[1] < 0.004, "{errors:?}");
}
#[test]
fn spline_limits_stationary_points_and_overlapping_sweeps_are_rejected() {
    let curve = CubicBezier::new([
        Point3::origin(),
        Point3::new(1., 0., 0.),
        Point3::new(-1., 0., 0.),
        Point3::origin(),
    ])
    .unwrap();
    assert!(spline_tube(curve, 0.1, Default::default()).is_err());
    let curve = CubicBezier::new([
        Point3::origin(),
        Point3::new(0.01, 0., 0.),
        Point3::new(0.01, 0., 0.001),
        Point3::new(0., 0., 0.001),
    ])
    .unwrap();
    assert!(spline_tube(curve, 0.002, Default::default()).is_err());
    assert!(
        spline_tube(
            curve,
            0.0001,
            TubeOptions {
                maximum_rings: 2,
                ..Default::default()
            }
        )
        .is_err()
    );
}
