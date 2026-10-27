mod common;
use common::*;
use hemo_core::{Error, Time, boundary::FlowRestriction, uom::si::time::second};
use hemo_solver_1d::network::AdvanceBudget;

#[test]
fn equilibrium_and_directional_resistive_ports_are_orientation_independent() {
    for reversed in [false, true] {
        let mut equilibrium = passive([90.0, 90.0], 0.001, reversed);
        let initial = equilibrium.total_volume().value;
        equilibrium.advance(Time::new::<second>(0.1)).unwrap();
        assert!((equilibrium.total_volume().value - initial).abs() < 1e-16);
        for p in equilibrium.port_states().unwrap() {
            assert!(p.outward_flow.value.abs() < 1e-14);
        }
        let mut moving = passive([120.0, 60.0], 0.0001, reversed);
        let ports = moving.port_states().unwrap();
        assert!(ports[0].outward_flow.value < 0.0 && ports[1].outward_flow.value > 0.0);
        for (port, r) in ports.iter().zip([resistance(0.01), resistance(0.1)]) {
            let mismatch = port.vessel_pressure.value
                - port.compartment_pressure.value
                - r.si() * port.outward_flow.value;
            assert!(mismatch.abs() < 1e-5, "port residual {mismatch}");
        }
        let result = moving.advance(Time::new::<second>(0.02)).unwrap();
        assert!(
            (result.circuit_volume_change.value + result.network.external_volume_in.value).abs()
                < 2e-17
        );
        assert!(result.total_volume_balance_error.value.abs() < 2e-17);
        assert!(moving.volumes_m3().iter().all(|v| *v > 0.0));
    }
}

#[test]
fn entire_coupled_state_rolls_back_on_cancellation_and_exhausted_work() {
    let mut model = heart(0.0001, 16);
    let before = format!("{model:?}");
    let calls = std::cell::Cell::new(0);
    let error = model
        .advance_bounded(
            Time::new::<second>(0.2),
            || {
                calls.set(calls.get() + 1);
                if calls.get() > 150 {
                    Err(Error::Cancelled)
                } else {
                    Ok(())
                }
            },
            AdvanceBudget {
                maximum_steps: 1_000_000,
                maximum_attempts: 2_000_000,
            },
        )
        .unwrap_err();
    assert_eq!(error, Error::Cancelled);
    assert_eq!(format!("{model:?}"), before);
    assert!(
        model
            .advance_bounded(
                Time::new::<second>(0.2),
                || Ok(()),
                AdvanceBudget {
                    maximum_steps: 1,
                    maximum_attempts: 2
                }
            )
            .is_err()
    );
    assert_eq!(format!("{model:?}"), before);
    model.advance(Time::new::<second>(0.01)).unwrap();
    assert_eq!(model.time_seconds(), 0.01);
}

#[test]
fn heart_and_artery_exchange_converges_under_time_refinement() {
    let mut results = Vec::new();
    for h in [0.0002, 0.0001, 0.00005, 0.000025] {
        let mut model = heart(h, 16);
        let report = model.advance(Time::new::<second>(0.2)).unwrap();
        assert!(report.total_volume_balance_error.value.abs() < 2e-15);
        let mut state = model.volumes_m3().to_vec();
        state.extend(
            model.network().segments()[0]
                .vessel()
                .cells()
                .map(|v| v.area.value * 0.25 / 16.0),
        );
        results.push(state);
    }
    let reference = &results[3];
    let errors = results[..3]
        .iter()
        .map(|v| {
            v.iter()
                .zip(reference)
                .map(|(a, b)| (a - b).abs())
                .fold(0.0, f64::max)
        })
        .collect::<Vec<_>>();
    eprintln!("time refinement max volume errors m3: {errors:?}");
    assert!(errors[1] < 0.6 * errors[0] && errors[2] < 0.6 * errors[1]);
}

#[test]
fn four_chamber_loop_generates_arterial_waves_and_responds_to_vascular_load() {
    let mut means = Vec::new();
    for multiplier in [1.0, 250.0] {
        let mut model = heart(0.001, 24);
        model
            .set_restriction(7, FlowRestriction::ResistanceMultiplier(multiplier))
            .unwrap();
        let initial = model.total_volume().value;
        model.advance(Time::new::<second>(15.2)).unwrap();
        let mut pressures = Vec::new();
        let mut flows = Vec::new();
        for _ in 0..80 {
            model.advance(Time::new::<second>(0.01)).unwrap();
            let ports = model.port_states().unwrap();
            pressures.push(ports[0].vessel_pressure.value);
            flows.push(-ports[0].outward_flow.value);
            assert!((model.total_volume().value / initial - 1.0).abs() < 1e-10);
            assert!(model.volumes_m3().iter().all(|v| *v > 0.0));
        }
        let pulse = pressures.iter().copied().fold(f64::NEG_INFINITY, f64::max)
            - pressures.iter().copied().fold(f64::INFINITY, f64::min);
        assert!(pulse > hemo_core::pressure_from_mmhg(10.0).value);
        let mean = flows.iter().sum::<f64>() / flows.len() as f64;
        assert!(mean > 0.0 && flows.iter().any(|q| *q < 0.0));
        eprintln!("load {multiplier}: mean aortic inflow {mean} m3/s, pulse {pulse} Pa");
        means.push(mean);
    }
    assert!(
        means[1] < 0.97 * means[0],
        "feedback must change cardiac output: {means:?}"
    );
}

#[test]
fn occluded_ports_stop_exchange_and_circuit_decay_matches_exact_rc_solution() {
    use hemo_core::{Volume, uom::si::volume::cubic_meter};
    use hemo_coupling::{Circulation, CirculationOptions, PortConnection};
    use hemo_solver_0d::circuit::{ClosedLoop, Connection};
    use hemo_solver_1d::network::{Network, NetworkNode};
    let model = ClosedLoop::new(
        vec![vascular(100.0, 2.0), vascular(200.0, 4.0)],
        vec![Connection {
            from: 0,
            to: 1,
            forward_resistance: resistance(0.5),
            reverse_resistance: resistance(0.5),
        }],
    )
    .unwrap();
    let initial = [volume(340.0), volume(440.0)];
    let exact = hemo_core::pressure_from_mmhg(80.0 + 40.0 * (-0.3_f64).exp()).value;
    let independent = model
        .simulate(
            &initial,
            &[0.0, 0.2],
            hemo_solver_0d::IntegratorOptions {
                absolute_tolerance: 1e-15,
                relative_tolerance: 1e-10,
                ..Default::default()
            },
        )
        .unwrap();
    let reference = model.pressures_pa(0.2, &independent.states[1]).unwrap()[0];
    assert!((reference - exact).abs() < 1e-5);
    let mut errors = Vec::new();
    for h in [0.001, 0.0005] {
        let base = network(8, false, Default::default());
        let mut closed = Network::new(
            base.segments().to_vec(),
            vec![NetworkNode::Closed, NetworkNode::External],
            Default::default(),
        )
        .unwrap();
        closed.set_restriction(7, FlowRestriction::Closed).unwrap();
        let mut circulation = Circulation::new(
            closed,
            model.clone(),
            &initial,
            vec![PortConnection {
                network_node: 1,
                compartment: 0,
                vessel_to_compartment: resistance(0.1),
                compartment_to_vessel: resistance(0.1),
            }],
            CirculationOptions {
                maximum_step: Time::new::<second>(h),
                ..Default::default()
            },
        )
        .unwrap();
        let vessel_volume = circulation.network().vessel_volume();
        let advance = circulation.advance(Time::new::<second>(0.2)).unwrap();
        assert_eq!(
            advance.network.external_volume_in,
            Volume::new::<cubic_meter>(0.0)
        );
        assert_eq!(circulation.network().vessel_volume(), vessel_volume);
        let port = circulation.port_states().unwrap()[0];
        assert!(port.blocked && port.outward_flow.value == 0.0);
        errors.push((circulation.pressures().unwrap()[0].value - exact).abs());
    }
    eprintln!("occluded RC decay errors Pa: {errors:?}");
    assert!(errors[1] < 0.3 * errors[0] && errors[1] < 0.001);
}

#[test]
fn construction_rejects_missing_duplicate_wrong_and_fixed_reservoir_ports() {
    use hemo_core::{
        Volume,
        boundary::{Compliance, WindkesselRcr},
        uom::si::volume::cubic_meter,
    };
    use hemo_coupling::{Circulation, CirculationOptions, PortConnection};
    use hemo_solver_1d::network::{Network, NetworkNode};
    let valid = passive([90.0, 90.0], 0.001, false);
    let volumes = valid
        .volumes_m3()
        .iter()
        .copied()
        .map(Volume::new::<cubic_meter>)
        .collect::<Vec<_>>();
    let first = PortConnection {
        network_node: 0,
        compartment: 0,
        vessel_to_compartment: resistance(0.1),
        compartment_to_vessel: resistance(0.1),
    };
    let outlet_port = PortConnection {
        network_node: 1,
        compartment: 1,
        ..first
    };
    let make = |ports, volumes: &[Volume], options| {
        Circulation::new(
            valid.network().clone(),
            valid.circuit().clone(),
            volumes,
            ports,
            options,
        )
    };
    for ports in [
        vec![],
        vec![first],
        vec![first, first],
        vec![
            first,
            PortConnection {
                network_node: usize::MAX,
                ..outlet_port
            },
        ],
        vec![
            first,
            PortConnection {
                compartment: 128,
                ..outlet_port
            },
        ],
    ] {
        assert!(make(ports, &volumes, Default::default()).is_err());
    }
    assert!(
        make(
            vec![first, outlet_port],
            &[volume(0.0), volume(100.0)],
            Default::default()
        )
        .is_err()
    );
    assert!(
        make(
            vec![first, outlet_port],
            &volumes,
            CirculationOptions {
                maximum_step: Time::new::<second>(f64::NAN),
                ..Default::default()
            }
        )
        .is_err()
    );
    let rcr = Network::new(
        valid.network().segments().to_vec(),
        vec![
            NetworkNode::External,
            NetworkNode::Rcr {
                parameters: WindkesselRcr {
                    proximal: resistance(0.1),
                    distal: resistance(1.0),
                    compliance: Compliance::from_si(1e-8).unwrap(),
                    venous_pressure: hemo_core::pressure_from_mmhg(5.0),
                },
                initial_capacitor_pressure: hemo_core::pressure_from_mmhg(90.0),
            },
        ],
        Default::default(),
    )
    .unwrap();
    assert!(
        Circulation::new(
            rcr,
            valid.circuit().clone(),
            &volumes,
            vec![first],
            Default::default()
        )
        .is_err()
    );
}

#[test]
fn resistive_single_vessel_and_network_paths_agree_on_actual_cell_updates() {
    use hemo_solver_1d::{Boundary, Vessel, network::NetworkOptions};
    let mut network = network(
        16,
        false,
        NetworkOptions {
            extrapolate_characteristics: false,
            ..Default::default()
        },
    );
    let source = network.segments()[0].vessel();
    let mut vessel =
        Vessel::new(source.tube(), source.cells().collect(), Default::default()).unwrap();
    let boundary = |node| Boundary::Resistive {
        pressure: hemo_core::pressure_from_mmhg(if node == 0 { 120.0 } else { 60.0 }),
        outward_resistance: resistance(0.1),
        inward_resistance: resistance(0.01),
    };
    let duration = Time::new::<second>(1e-6);
    network
        .advance(duration, |node, _| Ok(boundary(node)))
        .unwrap();
    vessel
        .advance(duration, |_| Ok((boundary(0), boundary(1))))
        .unwrap();
    for (a, b) in network.segments()[0].vessel().cells().zip(vessel.cells()) {
        assert_eq!(a.area, b.area);
        assert_eq!(a.flow, b.flow);
    }
    assert_ne!(
        vessel.cells().next().unwrap().area,
        vessel.tube().reference_area()
    );
}

#[test]
fn accepted_network_substep_trace_is_complete_or_absent() {
    let mut short = passive([120.0, 60.0], 0.0001, false);
    let a = short.advance(Time::new::<second>(0.001)).unwrap().network;
    let trace = a.accepted_step_durations_seconds.unwrap();
    assert_eq!(trace.len(), a.steps);
    assert!(
        trace
            .iter()
            .all(|dt| dt.is_finite() && *dt > 0. && *dt <= 0.0001)
    );
    assert!((trace.iter().sum::<f64>() - 0.001).abs() < 1e-15);
    let mut long = passive([120.0, 60.0], 0.0001, false);
    let b = long.advance(Time::new::<second>(0.02)).unwrap().network;
    assert!(b.steps > 64);
    assert!(b.accepted_step_durations_seconds.is_none());
}
