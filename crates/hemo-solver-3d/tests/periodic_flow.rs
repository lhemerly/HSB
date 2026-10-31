#![cfg(feature = "spectral-pressure")]
use hemo_core::Error;
use hemo_solver_3d::periodic_flow::{PeriodicFlow, PeriodicFlowConfig};
use std::{cell::Cell, f64::consts::PI};
const L: f64 = 0.004;
const RHO: f64 = 1060.;
const NU: f64 = 0.004 / RHO;
fn config(n: usize) -> PeriodicFlowConfig {
    PeriodicFlowConfig {
        cells_per_axis: n,
        box_length_m: L,
        density_kg_m3: RHO,
        kinematic_viscosity_m2_s: NU,
    }
}
fn abc(n: usize, t: f64, drift: [f64; 3], amplitudes: [f64; 3]) -> (Vec<[f64; 3]>, Vec<f64>) {
    let mut u = Vec::new();
    let mut p = Vec::new();
    let decay = (-NU * (2. * PI / L).powi(2) * t).exp();
    for z in 0..n {
        for y in 0..n {
            for x in 0..n {
                let q = [x, y, z].map(|i| L * (i as f64 + 0.5) / n as f64);
                let q = std::array::from_fn::<_, 3, _>(|i| 2. * PI * (q[i] - drift[i] * t) / L);
                let v = [
                    amplitudes[0] * q[2].sin() + amplitudes[2] * q[1].cos(),
                    amplitudes[1] * q[0].sin() + amplitudes[0] * q[2].cos(),
                    amplitudes[2] * q[1].sin() + amplitudes[1] * q[0].cos(),
                ]
                .map(|v| v * decay);
                u.push(std::array::from_fn(|i| v[i] + drift[i]));
                p.push(-0.5 * RHO * v.iter().map(|x| x * x).sum::<f64>());
            }
        }
    }
    let mean = p.iter().sum::<f64>() / p.len() as f64;
    for v in &mut p {
        *v -= mean;
    }
    (u, p)
}
fn vel_error(u: &[[f64; 3]], v: &[[f64; 3]], drift: [f64; 3]) -> f64 {
    let (mut err, mut scale) = (0., 0.);
    for (a, b) in u.iter().zip(v) {
        for i in 0..3 {
            err += (a[i] - b[i]).powi(2);
            scale += (b[i] - drift[i]).powi(2);
        }
    }
    (err / scale).sqrt()
}
fn p_error(a: &[f64], b: &[f64]) -> f64 {
    (a.iter().zip(b).map(|(a, b)| (a - b).powi(2)).sum::<f64>()
        / b.iter().map(|b| b * b).sum::<f64>())
    .sqrt()
}
#[test]
fn beltrami_pressure_and_velocity() {
    for n in [8, 16, 32] {
        let (u, _) = abc(n, 0., [0.; 3], [0.005; 3]);
        let mut s = PeriodicFlow::new(config(n), &u, || false).unwrap();
        for _ in 0..100 {
            s.advance(0.0005, || false).unwrap();
        }
        let (exact, p) = abc(n, 0.05, [0.; 3], [0.005; 3]);
        let got = s.velocity(|| false).unwrap();
        let pressure = s.pressure(|| false).unwrap();
        assert!(vel_error(&got, &exact, [0.; 3]) < 1e-9);
        assert!(p_error(&pressure.pressure_pa, &p) < 1e-9);
        assert!(pressure.diagnostics.normalized_spectral_divergence < 1e-10);
    }
}
#[test]
fn shear_decay_is_analytic() {
    for n in [8, 16, 32] {
        let mut initial = Vec::new();
        for _z in 0..n {
            for y in 0..n {
                for _x in 0..n {
                    initial.push([
                        0.005 * (2. * PI * (y as f64 + 0.5) / n as f64).sin(),
                        0.,
                        0.,
                    ]);
                }
            }
        }
        let mut state = PeriodicFlow::new(config(n), &initial, || false).unwrap();
        for _ in 0..20 {
            state.advance(0.0005, || false).unwrap();
        }
        let decay = (-NU * (2. * PI / L).powi(2) * 0.01).exp();
        let exact: Vec<_> = initial.iter().map(|v| v.map(|x| x * decay)).collect();
        assert!(vel_error(&state.velocity(|| false).unwrap(), &exact, [0.; 3]) < 1e-9);
        assert!(
            state
                .pressure(|| false)
                .unwrap()
                .pressure_pa
                .iter()
                .all(|p| p.abs() < 1e-10)
        );
    }
}
#[test]
fn translation_converges_at_fourth_order() {
    let drift = [0.012, -0.008, 0.005];
    for n in [12, 24] {
        let (u, _) = abc(n, 0., drift, [0.004, 0.005, 0.006]);
        let mut errors = Vec::new();
        for steps in [8, 16, 32] {
            let mut s = PeriodicFlow::new(config(n), &u, || false).unwrap();
            for _ in 0..steps {
                s.advance(0.004 / steps as f64, || false).unwrap();
            }
            let (v, p) = abc(n, 0.004, drift, [0.004, 0.005, 0.006]);
            let pressure = s.pressure(|| false).unwrap();
            errors.push(vel_error(&s.velocity(|| false).unwrap(), &v, drift));
            assert!(p_error(&pressure.pressure_pa, &p) < 1e-7);
        }
        assert!(
            errors[2] < 1e-7 && errors[0] / errors[1] > 10. && errors[1] / errors[2] > 10.,
            "{n} {errors:?}"
        );
    }
}
#[test]
fn admission_and_atomic_step() {
    let n = 8;
    let (u, _) = abc(n, 0., [0.; 3], [0.005; 3]);
    let mut s = PeriodicFlow::new(config(n), &u, || false).unwrap();
    let before = s.velocity(|| false).unwrap();
    assert!(matches!(
        s.advance(0., || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        s.advance(1., || false),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(s.advance(0.0001, || true), Err(Error::Cancelled)));
    let calls = Cell::new(0);
    assert!(matches!(
        s.advance(0.0001, || {
            calls.set(calls.get() + 1);
            calls.get() > 25
        }),
        Err(Error::Cancelled)
    ));
    assert_eq!(s.time_s(), 0.);
    assert_eq!(s.velocity(|| false).unwrap(), before);
    let mut v = u.clone();
    for (i, row) in v.iter_mut().enumerate() {
        row[0] += (2. * PI * ((i % n) as f64 + 0.5) / n as f64).sin() * 0.001;
    }
    assert!(matches!(
        PeriodicFlow::new(config(n), &v, || false),
        Err(Error::InvalidInput(_))
    ));
    let mut v = u.clone();
    v[0][0] = f64::NAN;
    assert!(matches!(
        PeriodicFlow::new(config(n), &v, || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        PeriodicFlow::new(config(n), &u, || true),
        Err(Error::Cancelled)
    ));
    let mut invalid = config(n);
    invalid.cells_per_axis = 64;
    assert!(matches!(
        PeriodicFlow::new(invalid, &u, || false),
        Err(Error::ResourceLimit(_))
    ));
}
