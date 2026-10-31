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
fn explicit_components_preserve_separate_mass_and_restriction_invariants() {
    let c = Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(1e-4),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(1e-8).unwrap(),
            reference_pressure: Pressure::new::<pascal>(0.),
        },
    };
    let edge = |from, to| Connection {
        from,
        to,
        forward_resistance: Resistance::from_si(1e8).unwrap(),
        reverse_resistance: Resistance::from_si(1e8).unwrap(),
    };
    let links = vec![edge(0, 1), edge(2, 3)];
    assert!(matches!(
        ClosedLoop::new(vec![c; 4], links.clone()),
        Err(Error::InvalidInput("disconnected circulation graph"))
    ));
    let model = ClosedLoop::new_components(vec![c; 4], links).unwrap();
    assert_eq!(model.connected_component_count(), 2);
    let mut rhs = [0.; 4];
    model.rhs(0., &[3e-4, 1e-4, 4e-4, 2e-4], &mut rhs).unwrap();
    assert!(rhs[0] < 0. && rhs[2] < 0.);
    assert!((rhs[0] + rhs[1]).abs() < 1e-20 && (rhs[2] + rhs[3]).abs() < 1e-20);
    let trajectory = model
        .simulate(
            &[
                Volume::new::<cubic_meter>(3e-4),
                Volume::new::<cubic_meter>(1e-4),
                Volume::new::<cubic_meter>(4e-4),
                Volume::new::<cubic_meter>(2e-4),
            ],
            &[0., 0.2, 0.5],
            IntegratorOptions {
                absolute_tolerance: 1e-14,
                ..Default::default()
            },
        )
        .unwrap();
    for state in trajectory.states {
        assert!((state[0] + state[1] - 4e-4).abs() < 1e-17);
        assert!((state[2] + state[3] - 6e-4).abs() < 1e-17);
    }
    let modified = model.with_scaled_vascular_compliance(0, 2.).unwrap();
    assert_eq!(modified.connected_component_count(), 2);
    assert!(
        model
            .with_restricted_connection(0, FlowRestriction::Closed)
            .is_err()
    );
    let (replacement, removed) = model
        .without_connection_for_external_replacement(0)
        .unwrap();
    assert_eq!((removed.from, removed.to), (0, 1));
    assert_eq!(replacement.connected_component_count(), 3);
    assert_eq!(replacement.connections().len(), 1);
    assert_eq!(model.connections().len(), 2);
    assert!(
        model
            .without_connection_for_external_replacement(2)
            .is_err()
    );
    let parallel =
        ClosedLoop::new_components(vec![c; 4], vec![edge(0, 1), edge(1, 0), edge(2, 3)]).unwrap();
    assert!(matches!(
        parallel.without_connection_for_external_replacement(0),
        Err(Error::InvalidInput(
            "ambiguous parallel replacement connection"
        ))
    ));
    let disconnected = ClosedLoop::new_components(vec![c; 4], vec![]).unwrap();
    assert_eq!(disconnected.connected_component_count(), 4);
    disconnected.rhs(0., &[2e-4; 4], &mut rhs).unwrap();
    assert_eq!(rhs, [0.; 4]);
}

#[test]
fn hydraulic_interventions_are_independent_and_keep_the_rest_of_the_graph() {
    let c = Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(1e-4),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(1e-8).unwrap(),
            reference_pressure: Pressure::new::<pascal>(0.),
        },
    };
    let edge = |from, to, r| Connection {
        from,
        to,
        forward_resistance: Resistance::from_si(r).unwrap(),
        reverse_resistance: Resistance::from_si(r * 2.).unwrap(),
    };
    let original = ClosedLoop::new(
        vec![c; 3],
        vec![edge(0, 1, 1e8), edge(1, 2, 2e8), edge(0, 2, 3e8)],
    )
    .unwrap();
    let partial = original
        .with_restricted_connection(2, FlowRestriction::ResistanceMultiplier(4.))
        .unwrap();
    let closed = original
        .with_restricted_connection(2, FlowRestriction::Closed)
        .unwrap();
    assert_eq!(original.connections().len(), 3);
    assert_eq!(original.connections()[2].forward_resistance.si(), 3e8);
    assert_eq!(partial.connections()[2].forward_resistance.si(), 12e8);
    assert_eq!(partial.connections()[2].reverse_resistance.si(), 24e8);
    assert_eq!(partial.connections()[0].forward_resistance.si(), 1e8);
    assert_eq!(closed.connections().len(), 2);
    assert!(
        closed
            .with_restricted_connection(0, FlowRestriction::Closed)
            .is_err()
    );
    assert!(
        original
            .with_restricted_connection(3, FlowRestriction::Closed)
            .is_err()
    );
    assert!(
        original
            .with_restricted_connection(2, FlowRestriction::ResistanceMultiplier(0.5))
            .is_err()
    );
    assert!(
        original
            .with_restricted_connection(2, FlowRestriction::ResistanceMultiplier(f64::INFINITY))
            .is_err()
    );
    assert!(
        original
            .with_restricted_connection(2, FlowRestriction::ResistanceMultiplier(f64::MAX))
            .is_err()
    );
}

#[test]
fn integrated_transfers_match_analytical_equilibration_and_reverse_flow() {
    let c = Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(1e-4),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(1e-8).unwrap(),
            reference_pressure: Pressure::new::<pascal>(0.),
        },
    };
    // Two parallel links split the same total flow in a 2:1 ratio.
    let edge = |r| Connection {
        from: 0,
        to: 1,
        forward_resistance: Resistance::from_si(r).unwrap(),
        reverse_resistance: Resistance::from_si(r).unwrap(),
    };
    let model = ClosedLoop::new(vec![c; 2], vec![edge(1.5e8), edge(3e8)]).unwrap();
    let times = [5., 5.25, 6., 7.];
    let options = IntegratorOptions {
        absolute_tolerance: 1e-15,
        relative_tolerance: 1e-10,
        ..Default::default()
    };
    for (a, b, sign) in [(3e-4, 1e-4, 1.), (1e-4, 3e-4, -1.)] {
        let initial = [Volume::new::<cubic_meter>(a), Volume::new::<cubic_meter>(b)];
        let result = model
            .simulate_with_transfers(&initial, &times, options)
            .unwrap();
        assert_eq!(result.times_seconds, times);
        assert_eq!(result.cumulative_transfer_m3[0], vec![0., 0.]);
        for (i, &t) in times.iter().enumerate() {
            let expected = sign * 1e-4 * (1. - (-2. * (t - 5.)).exp());
            let flow = &result.cumulative_transfer_m3[i];
            assert!((flow[0] + flow[1] - expected).abs() < 1e-13);
            assert!((flow[0] - 2. * flow[1]).abs() < 1e-13);
            assert!((result.volumes_m3[i][0] - a + flow[0] + flow[1]).abs() < 1e-16);
            assert!((result.volumes_m3[i][1] - b - flow[0] - flow[1]).abs() < 1e-16);
        }
        assert_eq!(initial[0].value, a);
    }
    let initial = [
        Volume::new::<cubic_meter>(3e-4),
        Volume::new::<cubic_meter>(1e-4),
    ];
    assert!(
        model
            .simulate_with_transfers(&initial[..1], &times, options)
            .is_err()
    );
    assert!(
        model
            .simulate_with_transfers(&initial, &[], options)
            .is_err()
    );
    assert!(
        model
            .simulate_with_transfers(
                &initial,
                &times,
                IntegratorOptions {
                    maximum_attempts: 1,
                    ..options
                }
            )
            .is_err()
    );
    assert_eq!(model.connections().len(), 2);
}

#[test]
fn passive_circuit_energy_matches_analytical_dissipation() {
    let c = Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(1e-4),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(1e-8).unwrap(),
            reference_pressure: Pressure::new::<pascal>(200.),
        },
    };
    let link = Connection {
        from: 0,
        to: 1,
        forward_resistance: Resistance::from_si(1e8).unwrap(),
        reverse_resistance: Resistance::from_si(1e8).unwrap(),
    };
    let model = ClosedLoop::new(vec![c; 2], vec![link]).unwrap();
    let times = [5., 5.1, 5.5, 6.];
    let options = IntegratorOptions {
        absolute_tolerance: 1e-15,
        relative_tolerance: 1e-10,
        ..Default::default()
    };
    for (a, b) in [(3e-4, 1e-4), (1e-4, 3e-4)] {
        let initial = [Volume::new::<cubic_meter>(a), Volume::new::<cubic_meter>(b)];
        let result = model
            .simulate_with_energy(&initial, &times, options, 1e4)
            .unwrap();
        let windowed = model
            .simulate_with_windowed_energy(&initial, &times, options, 1e4, 0.2)
            .unwrap();
        assert_eq!(result.energy_pressure_scale_pa, 1e4);
        assert_eq!(result.cumulative_dissipation_j[0], vec![0.]);
        let u0 = result.stored_energy_j[0].iter().sum::<f64>();
        for (i, t) in times.iter().enumerate() {
            let exact = 1. - (-4. * (t - 5.)).exp();
            let diss = result.cumulative_dissipation_j[i][0];
            let u = result.stored_energy_j[i].iter().sum::<f64>();
            assert!((diss - exact).abs() < 1e-8);
            assert!((u - u0 + diss).abs() < 1e-8);
            assert_eq!(result.cumulative_activation_j[i], vec![0., 0.]);
            assert!((windowed.cumulative_dissipation_j[i][0] - exact).abs() < 1e-8);
            assert!(
                (windowed.cumulative_transfer_m3[i][0] - result.cumulative_transfer_m3[i][0]).abs()
                    < 1e-13
            );
        }
        assert!(
            model
                .simulate_with_energy(&initial, &times, options, 0.)
                .is_err()
        );
        for bad in [0., -1., f64::NAN, f64::INFINITY] {
            assert!(
                model
                    .simulate_with_windowed_energy(&initial, &times, options, 1e4, bad)
                    .is_err()
            );
        }
        assert!(
            model
                .simulate_with_windowed_energy(
                    &initial,
                    &times,
                    IntegratorOptions {
                        maximum_attempts: 3,
                        ..options
                    },
                    1e4,
                    0.2
                )
                .is_err()
        );
        assert!(
            model
                .simulate_with_energy(&initial, &times, options, f64::NAN)
                .is_err()
        );
        assert!(
            model
                .simulate_with_energy(&initial[..1], &times, options, 1e4)
                .is_err()
        );
        assert!(
            model
                .simulate_with_energy(
                    &initial,
                    &times,
                    IntegratorOptions {
                        maximum_attempts: 1,
                        ..options
                    },
                    1e4
                )
                .is_err()
        );
    }
    assert!(model.stored_energy_j(f64::NAN, &[1e-4, 1e-4]).is_err());
}

#[test]
fn time_varying_chamber_energy_balances_activation_and_dissipation() {
    let chamber = |lo, hi, phase| Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(1e-5),
        pressure_law: PressureLaw::Chamber {
            elastance: Elastance {
                minimum_pa_per_m3: lo,
                maximum_pa_per_m3: hi,
                period: Time::new::<second>(0.8),
                active_fraction: 0.4,
                phase,
            },
        },
    };
    let link = Connection {
        from: 0,
        to: 1,
        forward_resistance: Resistance::from_si(1e8).unwrap(),
        reverse_resistance: Resistance::from_si(3e8).unwrap(),
    };
    let model = ClosedLoop::new(
        vec![chamber(1e7, 3e8, 0.1), chamber(1e7, 1e7, 0.)],
        vec![link],
    )
    .unwrap();
    let initial = [
        Volume::new::<cubic_meter>(1e-4),
        Volume::new::<cubic_meter>(1.2e-4),
    ];
    let times: Vec<_> = (0..=400).map(|i| i as f64 * 0.004).collect();
    let result = model
        .simulate_with_energy(
            &initial,
            &times,
            IntegratorOptions {
                absolute_tolerance: 1e-15,
                relative_tolerance: 1e-9,
                ..Default::default()
            },
            1e4,
        )
        .unwrap();
    let u0 = result.stored_energy_j[0].iter().sum::<f64>();
    for i in 0..times.len() {
        let u = result.stored_energy_j[i].iter().sum::<f64>();
        let work = result.cumulative_activation_j[i].iter().sum::<f64>();
        let diss = result.cumulative_dissipation_j[i][0];
        assert!((u - u0 - work + diss).abs() < 1e-7);
        if i > 0 {
            assert!(diss + 1e-12 >= result.cumulative_dissipation_j[i - 1][0]);
        }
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
