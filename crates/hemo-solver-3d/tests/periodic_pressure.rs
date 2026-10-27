#![cfg(feature = "spectral-pressure")]
use hemo_core::Error;
use hemo_solver_3d::{
    Config, State,
    periodic_pressure::{PeriodicPressureConfig, recover_periodic_pressure},
};
use std::{cell::Cell, f64::consts::PI};

fn config(n: usize) -> PeriodicPressureConfig {
    PeriodicPressureConfig {
        cells_per_axis: n,
        box_length_m: 0.004,
        density_kg_m3: 1060.,
    }
}
fn l2_error(a: &[f64], b: &[f64]) -> f64 {
    let numerator = a.iter().zip(b).map(|(x, y)| (x - y).powi(2)).sum::<f64>();
    let denominator = b.iter().map(|x| x * x).sum::<f64>();
    (numerator / denominator).sqrt()
}
fn fields(n: usize, beltrami: bool) -> (Vec<[f64; 3]>, Vec<f64>) {
    let mut velocity = Vec::new();
    let mut pressure = Vec::new();
    let amp = 0.005;
    let rho = 1060.;
    for z in 0..n {
        for y in 0..n {
            for x in 0..n {
                let [xx, yy, zz] = [x, y, z].map(|i| 2. * PI * (i as f64 + 0.5) / n as f64);
                let u = if beltrami {
                    [
                        amp * (zz.sin() + yy.cos()),
                        amp * (xx.sin() + zz.cos()),
                        amp * (yy.sin() + xx.cos()),
                    ]
                } else {
                    [amp * xx.sin() * yy.cos(), -amp * xx.cos() * yy.sin(), 0.]
                };
                let p = if beltrami {
                    -0.5 * rho * u.iter().map(|v| v * v).sum::<f64>()
                } else {
                    rho * amp * amp / 4. * ((2. * xx).cos() + (2. * yy).cos())
                };
                velocity.push(u);
                pressure.push(p);
            }
        }
    }
    let mean = pressure.iter().sum::<f64>() / pressure.len() as f64;
    for p in &mut pressure {
        *p -= mean;
    }
    (velocity, pressure)
}

#[test]
fn analytical_periodic_fields_and_odd_grid() {
    for n in [8, 11, 12, 16, 24] {
        for beltrami in [false, true] {
            let (u, pressure) = fields(n, beltrami);
            let out = recover_periodic_pressure(config(n), &u, || false).unwrap();
            assert!(
                l2_error(&out.pressure_pa, &pressure) < 1e-10,
                "n={n} beltrami={beltrami}"
            );
            assert!(out.diagnostics.relative_velocity_change < 1e-10);
            assert!(out.diagnostics.relative_poisson_residual < 1e-10);
            assert!(out.diagnostics.normalized_spectral_divergence < 1e-10);
            assert!(out.pressure_pa.iter().sum::<f64>().abs() < 1e-11);
        }
    }
}

#[test]
fn zero_uniform_and_high_frequency_filter() {
    let n = 12;
    for v in [[0., 0., 0.], [0.003, -0.002, 0.001]] {
        let data = vec![v; n * n * n];
        let out = recover_periodic_pressure(config(n), &data, || false).unwrap();
        assert!(out.pressure_pa.iter().all(|p| p.abs() < 1e-20));
        assert!(out.diagnostics.normalized_spectral_divergence < 1e-10);
    }
    let mut u = vec![[0.; 3]; n * n * n];
    for z in 0..n {
        for y in 0..n {
            for x in 0..n {
                u[(z * n + y) * n + x][0] =
                    0.005 * (5. * 2. * PI * (y as f64 + 0.5) / n as f64).sin();
            }
        }
    }
    let out = recover_periodic_pressure(config(n), &u, || false).unwrap();
    assert!(
        out.projected_velocity_m_s
            .iter()
            .flatten()
            .all(|v| v.abs() < 1e-14)
    );
    assert!((out.diagnostics.relative_velocity_change - 1.).abs() < 1e-12);
}

#[test]
fn admission_overflow_cancellation_and_state_purity() {
    let n = 8;
    let mut u = vec![[0.; 3]; n * n * n];
    assert!(matches!(
        recover_periodic_pressure(config(7), &u, || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        recover_periodic_pressure(config(51), &u, || false),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        recover_periodic_pressure(config(n), &u[..1], || false),
        Err(Error::InvalidInput(_))
    ));
    u[0][0] = f64::NAN;
    assert!(recover_periodic_pressure(config(n), &u, || false).is_err());
    u[0][0] = f64::MAX;
    assert!(matches!(
        recover_periodic_pressure(config(n), &u, || false),
        Err(Error::Numerical(_))
    ));
    u[0][0] = f64::MIN_POSITIVE;
    assert!(matches!(
        recover_periodic_pressure(config(n), &u, || false),
        Err(Error::Numerical(_))
    ));
    let (u, _) = fields(n, true);
    let before = u.clone();
    let calls = Cell::new(0);
    assert!(matches!(
        recover_periodic_pressure(config(n), &u, || {
            calls.set(calls.get() + 1);
            calls.get() > 10
        }),
        Err(Error::Cancelled)
    ));
    assert_eq!(u, before);
    let base = Config {
        dimensions: [n, n, n],
        spacing_m: 0.004 / n as f64,
        timestep_s: 0.0001,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let density = vec![1.; n * n * n];
    let state = State::initialize(base.clone(), &density, &u).unwrap();
    let prior = state.populations().to_vec();
    let _ = state.diagnostic_periodic_pressure(|| false).unwrap();
    assert_eq!(state.populations(), prior);
    assert_eq!(state.steps(), 0);
    let trial = state.trial_cpu(2, || false).unwrap();
    let from_state = trial
        .state()
        .diagnostic_periodic_pressure(|| false)
        .unwrap();
    let from_fields = recover_periodic_pressure(
        config(n),
        &trial.state().fields().unwrap().velocity_m_s,
        || false,
    )
    .unwrap();
    assert_eq!(from_state.pressure_pa, from_fields.pressure_pa);
    assert_eq!(
        from_state.projected_velocity_m_s,
        from_fields.projected_velocity_m_s
    );
    assert_eq!(state.populations(), prior);
    let mut wall = base.clone();
    wall.wall_y = true;
    let wall_state = State::initialize(wall, &density, &u).unwrap();
    assert!(matches!(
        wall_state.diagnostic_periodic_pressure(|| false),
        Err(Error::InvalidInput(_))
    ));
    let mut rectangular = base;
    rectangular.dimensions = [8, 8, 9];
    let rect =
        State::initialize(rectangular, &vec![1.; 8 * 8 * 9], &vec![[0.; 3]; 8 * 8 * 9]).unwrap();
    assert!(matches!(
        rect.diagnostic_periodic_pressure(|| false),
        Err(Error::InvalidInput(_))
    ));
}

#[test]
fn pressure_is_invariant_to_uniform_velocity() {
    let n = 12;
    let (u, pressure) = fields(n, false);
    for drift in [[1., -0.75, 0.25], [100., -75., 25.]] {
        let shifted: Vec<_> = u
            .iter()
            .map(|v| std::array::from_fn(|i| v[i] + drift[i]))
            .collect();
        let out = recover_periodic_pressure(config(n), &shifted, || false).unwrap();
        let error = l2_error(&out.pressure_pa, &pressure);
        assert!(error < 1e-9, "drift={drift:?} error={error:e}");
        for (actual, expected) in out.projected_velocity_m_s.iter().zip(&shifted) {
            for axis in 0..3 {
                assert!((actual[axis] - expected[axis]).abs() < 1e-11);
            }
        }
    }
}

#[test]
fn weak_fluctuations_on_a_realistic_background_keep_their_pressure() {
    let n = 12;
    let (mut u, mut pressure) = fields(n, false);
    // Pressure scales quadratically with velocity; the background is uniform.
    for v in &mut u {
        for component in v {
            *component *= 0.0002;
        }
    }
    for p in &mut pressure {
        *p *= 0.0002_f64.powi(2);
    }
    for v in &mut u {
        for (component, drift) in v.iter_mut().zip([0.5, -0.375, 0.125]) {
            *component += drift;
        }
    }
    let out = recover_periodic_pressure(config(n), &u, || false).unwrap();
    let error = l2_error(&out.pressure_pa, &pressure);
    assert!(error < 1e-9, "relative pressure error={error:e}");
}

#[test]
fn pressure_translation_invariance_survives_projection_and_filtering() {
    let n = 12;
    let (mut u, _) = fields(n, false);
    for z in 0..n {
        for y in 0..n {
            for x in 0..n {
                let angle = 2. * PI * (x as f64 + 0.5) / n as f64;
                let index = (z * n + y) * n + x;
                u[index][0] += 0.002 * angle.sin(); // non-solenoidal
                u[index][1] += 0.001 * (5. * angle).cos(); // removed by cutoff
            }
        }
    }
    let base = recover_periodic_pressure(config(n), &u, || false).unwrap();
    assert!(base.diagnostics.relative_velocity_change > 0.1);
    let drift = [0.5, -0.375, 0.125];
    let shifted: Vec<_> = u
        .iter()
        .map(|v| std::array::from_fn(|i| v[i] + drift[i]))
        .collect();
    let out = recover_periodic_pressure(config(n), &shifted, || false).unwrap();
    assert!(l2_error(&out.pressure_pa, &base.pressure_pa) < 1e-10);
    for (a, b) in out
        .projected_velocity_m_s
        .iter()
        .zip(&base.projected_velocity_m_s)
    {
        for i in 0..3 {
            assert!((a[i] - (b[i] + drift[i])).abs() < 1e-13);
        }
    }
}
