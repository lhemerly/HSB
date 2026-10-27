use hemo_core::{boundary::*, *};
use hemo_solver_0d::{IntegratorOptions, circuit::*};
use uom::si::{pressure::pascal, time::second, volume::cubic_meter};

fn v(value: f64) -> Volume {
    Volume::new::<cubic_meter>(value)
}

fn vascular() -> Compartment {
    Compartment {
        unstressed_volume: v(1e-4),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(1e-8).unwrap(),
            reference_pressure: Pressure::new::<pascal>(0.),
        },
    }
}

fn edge(forward: f64, reverse: f64) -> Connection {
    Connection {
        from: 0,
        to: 1,
        forward_resistance: Resistance::from_si(forward).unwrap(),
        reverse_resistance: Resistance::from_si(reverse).unwrap(),
    }
}

fn options() -> IntegratorOptions {
    IntegratorOptions {
        relative_tolerance: 1e-10,
        absolute_tolerance: 1e-15,
        ..Default::default()
    }
}

#[test]
fn passive_two_link_equilibration_preserves_direction_and_time_origin() {
    let circuit = ClosedLoop::new(
        vec![vascular(); 2],
        vec![edge(1.5e8, 1.5e8), edge(3e8, 3e8)],
    )
    .unwrap();
    let times = [5., 5.25, 6., 7.];
    for (initial, sign) in [([3e-4, 1e-4], 1.), ([1e-4, 3e-4], -1.)] {
        let result = circuit
            .simulate_with_directional_transfers(&initial.map(v), &times, options())
            .unwrap();
        assert_eq!(result.times_seconds, times);
        for (i, t) in times.iter().enumerate() {
            let transfer = 1e-4 * (1. - (-2. * (t - 5.)).exp());
            let expected = [transfer * 2. / 3., transfer / 3.];
            assert!((result.volumes_m3[i][0] - (initial[0] - sign * transfer)).abs() < 1e-11);
            for (j, expected_link) in expected.iter().enumerate() {
                let (active, inactive) = if sign > 0. {
                    (
                        result.cumulative_forward_m3[i][j],
                        result.cumulative_reverse_m3[i][j],
                    )
                } else {
                    (
                        result.cumulative_reverse_m3[i][j],
                        result.cumulative_forward_m3[i][j],
                    )
                };
                assert!((active - expected_link).abs() < 1e-11);
                assert!(inactive.abs() < 1e-14);
            }
        }
    }
}

// Independent fixed-step RK4, written in scalar SI equations rather than
// invoking ClosedLoop or the adaptive solver's right-hand side.
fn reference_rhs(t: f64, state: [f64; 4]) -> [f64; 4] {
    let phase = t.rem_euclid(1.);
    let activation = if phase < 0.5 {
        (std::f64::consts::PI * phase / 0.5).sin().powi(2)
    } else {
        0.
    };
    let e = 1e8 + 9e8 * activation;
    let p0 = e * (state[0] - 1e-4);
    let p1 = (state[1] - 1e-4) / 1e-8;
    let diff = p0 - p1;
    let flow = diff / if diff >= 0. { 2e9 } else { 3e9 };
    [-flow, flow, flow.max(0.), (-flow).max(0.)]
}

fn reference(step: f64) -> Vec<[f64; 4]> {
    let per_sample = (0.125 / step).round() as usize;
    let mut state = [1.5e-4, 1.5e-4, 0., 0.];
    let mut output = vec![state];
    for i in 0..(per_sample * 16) {
        let t = i as f64 * step;
        let k1 = reference_rhs(t, state);
        let k2 = reference_rhs(
            t + step / 2.,
            std::array::from_fn(|j| state[j] + step * k1[j] / 2.),
        );
        let k3 = reference_rhs(
            t + step / 2.,
            std::array::from_fn(|j| state[j] + step * k2[j] / 2.),
        );
        let k4 = reference_rhs(t + step, std::array::from_fn(|j| state[j] + step * k3[j]));
        for j in 0..4 {
            state[j] += step * (k1[j] + 2. * k2[j] + 2. * k3[j] + k4[j]) / 6.;
        }
        if (i + 1) % per_sample == 0 {
            output.push(state);
        }
    }
    output
}

#[test]
fn reversing_flow_matches_independent_fixed_step_references() {
    let chamber = Compartment {
        unstressed_volume: v(1e-4),
        pressure_law: PressureLaw::Chamber {
            elastance: Elastance {
                minimum_pa_per_m3: 1e8,
                maximum_pa_per_m3: 1e9,
                period: Time::new::<second>(1.),
                active_fraction: 0.5,
                phase: 0.,
            },
        },
    };
    let circuit = ClosedLoop::new(vec![chamber, vascular()], vec![edge(2e9, 3e9)]).unwrap();
    let times: Vec<_> = (0..=16).map(|i| i as f64 * 0.125).collect();
    let result = circuit
        .simulate_with_directional_transfers(&[v(1.5e-4), v(1.5e-4)], &times, options())
        .unwrap();
    let coarse = reference(1e-4);
    let fine = reference(5e-5);
    for direction in [2, 3] {
        assert!((coarse[16][direction] - fine[16][direction]).abs() <= 1e-10);
    }
    for (i, reference_sample) in fine.iter().enumerate() {
        let forward = result.cumulative_forward_m3[i][0];
        let reverse = result.cumulative_reverse_m3[i][0];
        let net = forward - reverse;
        assert!((forward - reference_sample[2]).abs() <= 2e-10);
        assert!((reverse - reference_sample[3]).abs() <= 2e-10);
        assert!((result.volumes_m3[i][0] - 1.5e-4 + net).abs() <= 1e-11);
        assert!((result.volumes_m3[i][1] - 1.5e-4 - net).abs() <= 1e-11);
        assert!((result.volumes_m3[i].iter().sum::<f64>() - 3e-4).abs() <= 1e-11);
        assert!(
            result.volumes_m3[i]
                .iter()
                .all(|x| x.is_finite() && *x > 0.)
        );
        assert!(forward.is_finite() && reverse.is_finite());
        if i > 0 {
            assert!(forward + 1e-12 >= result.cumulative_forward_m3[i - 1][0]);
            assert!(reverse + 1e-12 >= result.cumulative_reverse_m3[i - 1][0]);
        }
    }
    assert!(result.cumulative_forward_m3[16][0] > 1e-8);
    assert!(result.cumulative_reverse_m3[16][0] > 1e-8);
}

#[test]
fn invalid_inputs_and_work_budget_fail_without_trajectory() {
    let circuit = ClosedLoop::new(vec![vascular(); 2], vec![edge(1e8, 1e8)]).unwrap();
    assert!(
        circuit
            .simulate_with_directional_transfers(&[v(1e-4)], &[0., 1.], options())
            .is_err()
    );
    assert!(
        circuit
            .simulate_with_directional_transfers(&[v(1e-4), v(-1.)], &[0., 1.], options())
            .is_err()
    );
    assert!(
        circuit
            .simulate_with_directional_transfers(&[v(1e-4), v(2e-4)], &[1., 0.], options())
            .is_err()
    );
    assert!(
        circuit
            .simulate_with_directional_transfers(
                &[v(1e-4), v(2e-4)],
                &[0., 1.],
                IntegratorOptions {
                    maximum_attempts: 1,
                    ..options()
                }
            )
            .is_err()
    );
}
