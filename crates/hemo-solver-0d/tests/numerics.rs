use hemo_core::{boundary::*, waveform::Waveform, *};
use hemo_solver_0d::{circuit::*, rcr::RcrModel, *};
use uom::si::{pressure::pascal, time::second, volume::cubic_meter};

#[test]
fn rcr_matches_analytic_step_response_and_steady_state() {
    let rcr = WindkesselRcr {
        proximal: Resistance::from_si(1e7).unwrap(),
        distal: Resistance::from_si(1e8).unwrap(),
        compliance: Compliance::from_si(1e-8).unwrap(),
        venous_pressure: Pressure::new::<pascal>(500.0),
    };
    let model = RcrModel::new(
        rcr,
        Waveform::new(vec![0.0, 10.0], vec![1e-4; 2], false).unwrap(),
    )
    .unwrap();
    let times: Vec<_> = (0..=100).map(|i| i as f64 / 10.0).collect();
    let result = model
        .simulate(
            Pressure::new::<pascal>(500.0),
            &times,
            IntegratorOptions::default(),
        )
        .unwrap();
    for (i, (&t, state)) in times.iter().zip(&result.capacitor.states).enumerate() {
        let expected = 500.0 + 1e4 * (1.0 - (-t).exp());
        assert!((state[0] - expected).abs() < 1e-5);
        assert!((result.inlet_pressure_pa[i] - expected - 1000.0).abs() < 1e-5);
    }
}

#[test]
fn closed_circuit_conserves_volume_and_equilibrates() {
    let c = Compliance::from_si(1e-8).unwrap();
    let compartment = Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(1e-4),
        pressure_law: PressureLaw::Vascular {
            compliance: c,
            reference_pressure: Pressure::new::<pascal>(0.0),
        },
    };
    let model = ClosedLoop::new(
        vec![compartment; 2],
        vec![Connection {
            from: 0,
            to: 1,
            forward_resistance: Resistance::from_si(1e8).unwrap(),
            reverse_resistance: Resistance::from_si(1e8).unwrap(),
        }],
    )
    .unwrap();
    let times: Vec<_> = (0..=100).map(|i| i as f64 / 10.0).collect();
    let trajectory = model
        .simulate(
            &[
                Volume::new::<cubic_meter>(3e-4),
                Volume::new::<cubic_meter>(1e-4),
            ],
            &times,
            IntegratorOptions {
                absolute_tolerance: 1e-14,
                ..Default::default()
            },
        )
        .unwrap();
    for (&t, state) in times.iter().zip(&trajectory.states) {
        assert!((state.iter().sum::<f64>() - 4e-4).abs() < 1e-17);
        assert!((state[0] - (2e-4 + 1e-4 * (-2.0 * t).exp())).abs() < 1e-12);
    }
}

#[test]
fn leaky_valves_and_time_varying_elastance() {
    let valve = Connection {
        from: 0,
        to: 1,
        forward_resistance: Resistance::from_si(1e7).unwrap(),
        reverse_resistance: Resistance::from_si(1e10).unwrap(),
    };
    assert_eq!(valve.flow_m3_s(1000.0, 0.0), 1e-4);
    assert_eq!(valve.flow_m3_s(0.0, 1000.0), -1e-7);
    let elastance = Elastance {
        minimum_pa_per_m3: 1e7,
        maximum_pa_per_m3: 1e9,
        period: Time::new::<second>(1.0),
        active_fraction: 0.4,
        phase: 0.0,
    };
    elastance.validate().unwrap();
    assert_eq!(elastance.at(0.0), 1e7);
    assert_eq!(elastance.at(0.2), 1e9);
    assert!((elastance.at(1.2) / 1e9 - 1.0).abs() < 1e-12);
}

struct Exponential;
impl OdeSystem for Exponential {
    fn dimension(&self) -> usize {
        1
    }
    fn rhs(&self, _: f64, y: &[f64], d: &mut [f64]) -> Result<()> {
        d[0] = -10.0 * y[0];
        Ok(())
    }
}

#[test]
fn adaptive_solver_rejects_large_steps_and_respects_budget() {
    let options = IntegratorOptions {
        initial_step_seconds: 0.5,
        maximum_step_seconds: 0.5,
        relative_tolerance: 1e-9,
        absolute_tolerance: 1e-12,
        ..Default::default()
    };
    let result = solve(&Exponential, &[1.0], &[0.0, 1.0], options).unwrap();
    assert!(result.rejected_steps > 0);
    assert!((result.states[1][0] - (-10.0_f64).exp()).abs() < 1e-11);
    assert!(
        solve(
            &Exponential,
            &[1.0],
            &[0.0, 1.0],
            IntegratorOptions {
                maximum_attempts: 1,
                ..options
            }
        )
        .is_err()
    );
    assert!(solve(&Exponential, &[f64::NAN], &[0.0, 1.0], options).is_err());
}

#[test]
fn parallel_cases_preserve_order_and_isolate_errors() {
    let make = |duration| {
        RcrModel::new(
            WindkesselRcr {
                proximal: Resistance::from_si(1e7).unwrap(),
                distal: Resistance::from_si(1e8).unwrap(),
                compliance: Compliance::from_si(1e-8).unwrap(),
                venous_pressure: pressure_from_mmhg(5.0),
            },
            Waveform::new(vec![0.0, duration], vec![1e-4; 2], false).unwrap(),
        )
        .unwrap()
    };
    let cases = vec![
        (make(2.0), pressure_from_mmhg(80.0)),
        (make(0.5), pressure_from_mmhg(80.0)),
        (make(2.0), pressure_from_mmhg(100.0)),
    ];
    let results = hemo_solver_0d::rcr::simulate_batch(&cases, &[0.0, 1.0], Default::default());
    assert!(results[0].is_ok());
    assert!(results[1].is_err());
    assert!(results[2].is_ok());
    assert!(
        results[2].as_ref().unwrap().capacitor.states[1][0]
            > results[0].as_ref().unwrap().capacitor.states[1][0]
    );
}

#[test]
fn four_chamber_systemic_pulmonary_loop_pulses_and_conserves_blood() {
    // Explicitly synthetic eight-compartment circulation. Numerical acceptance
    // fixture only; these parameters are not patient calibration defaults.
    let pressure = |mmhg| pressure_from_mmhg(mmhg);
    let volume = |ml| Volume::new::<cubic_meter>(ml * 1e-6);
    let resistance = |mmhg_s_ml| Resistance::from_si(mmhg_s_ml * PA_PER_MMHG * 1e6).unwrap();
    let vascular = |unstressed_ml, compliance_ml_mmhg| Compartment {
        unstressed_volume: volume(unstressed_ml),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(compliance_ml_mmhg * 1e-6 / PA_PER_MMHG).unwrap(),
            reference_pressure: pressure(0.0),
        },
    };
    let chamber = |minimum, maximum, atrium| Compartment {
        unstressed_volume: volume(10.0),
        pressure_law: PressureLaw::Chamber {
            elastance: Elastance {
                minimum_pa_per_m3: minimum * PA_PER_MMHG * 1e6,
                maximum_pa_per_m3: maximum * PA_PER_MMHG * 1e6,
                period: Time::new::<second>(0.8),
                active_fraction: if atrium { 0.2 } else { 0.4 },
                phase: if atrium { 0.75 } else { 0.0 },
            },
        },
    };
    // LV, systemic arteries/veins, RA, RV, pulmonary arteries/veins, LA.
    let compartments = vec![
        chamber(0.06, 2.0, false),
        vascular(700.0, 1.5),
        vascular(2500.0, 100.0),
        chamber(0.05, 0.25, true),
        chamber(0.03, 0.8, false),
        vascular(100.0, 5.0),
        vascular(400.0, 25.0),
        chamber(0.05, 0.25, true),
    ];
    let links = [
        (0, 1, 0.01, true),
        (1, 2, 1.0, false),
        (2, 3, 0.02, false),
        (3, 4, 0.005, true),
        (4, 5, 0.005, true),
        (5, 6, 0.1, false),
        (6, 7, 0.005, false),
        (7, 0, 0.005, true),
    ]
    .into_iter()
    .map(|(from, to, r, valve)| Connection {
        from,
        to,
        forward_resistance: resistance(r),
        reverse_resistance: resistance(if valve { r * 1e4 } else { r }),
    })
    .collect();
    let initial: Vec<_> = [93.0, 835.0, 3000.0, 90.0, 176.0, 175.0, 550.0, 130.0]
        .into_iter()
        .map(volume)
        .collect();
    let total = initial.iter().map(|v| v.value).sum::<f64>();
    let model = ClosedLoop::new(compartments, links).unwrap();
    let times: Vec<_> = (0..=1600).map(|i| i as f64 * 0.01).collect();
    let trajectory = model
        .simulate(
            &initial,
            &times,
            IntegratorOptions {
                absolute_tolerance: 1e-13,
                ..Default::default()
            },
        )
        .unwrap();
    for state in &trajectory.states {
        assert!((state.iter().sum::<f64>() / total - 1.0).abs() < 1e-11);
        assert!(state.iter().all(|v| *v > 0.0));
    }
    let final_cycle: Vec<_> = trajectory.states[1520..]
        .iter()
        .zip(&times[1520..])
        .map(|(state, &t)| model.pressures_pa(t, state).unwrap())
        .collect();
    let range = |node| {
        let values = final_cycle.iter().map(|p| p[node]);
        values.clone().fold(f64::NEG_INFINITY, f64::max) - values.fold(f64::INFINITY, f64::min)
    };
    assert!(range(1) > pressure(10.0).value);
    assert!(range(5) > pressure(2.0).value);
    let mean_systemic = final_cycle
        .iter()
        .map(|p| model.connections()[1].flow_m3_s(p[1], p[2]))
        .sum::<f64>()
        / final_cycle.len() as f64;
    let mean_pulmonary = final_cycle
        .iter()
        .map(|p| model.connections()[5].flow_m3_s(p[5], p[6]))
        .sum::<f64>()
        / final_cycle.len() as f64;
    assert!(mean_systemic > 0.0 && mean_pulmonary > 0.0);
    assert!((mean_systemic / mean_pulmonary - 1.0).abs() < 0.1);
}
