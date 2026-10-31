use hemo_core::boundary::{Compliance, FlowRestriction, Resistance, WindkesselRcr};
use hemo_core::uom::si::{
    area::square_meter, dynamic_viscosity::pascal_second, length::meter,
    mass_density::kilogram_per_cubic_meter, pressure::pascal, time::second,
    volume_rate::cubic_meter_per_second,
};
use hemo_core::*;
use hemo_solver_1d::{Boundary, CellState, Tube, coupling::*, network::*};

fn tube(length: f64, area: f64, mu: f64) -> Tube {
    Tube::new(
        Length::new::<meter>(length),
        Area::new::<square_meter>(area),
        Pressure::new::<pascal>(10_000.0),
        Pressure::new::<pascal>(50_000.0),
        MassDensity::new::<kilogram_per_cubic_meter>(1000.0),
        DynamicViscosity::new::<pascal_second>(mu),
    )
    .unwrap()
}
fn state(a: f64, q: f64) -> CellState {
    CellState {
        area: Area::new::<square_meter>(a),
        flow: VolumeRate::new::<cubic_meter_per_second>(q),
    }
}
fn at_head(tube: Tube, q: f64, h: f64, model: JunctionModel) -> CellState {
    let (mut lo, mut hi) = (
        tube.reference_area().value * 0.2,
        tube.reference_area().value * 5.0,
    );
    for _ in 0..100 {
        let a = (lo + hi) * 0.5;
        let p = tube.pressure(Area::new::<square_meter>(a)).unwrap().value
            + if matches!(model, JunctionModel::TotalPressure) {
                500.0 * (q / a).powi(2)
            } else {
                0.0
            };
        if p < h {
            lo = a;
        } else {
            hi = a;
        }
    }
    state((lo + hi) * 0.5, q)
}
#[test]
fn junction_recovers_manufactured_states_in_both_flow_directions() {
    for model in [JunctionModel::StaticPressure, JunctionModel::TotalPressure] {
        for direction in [-1.0, 1.0] {
            let ends = [VesselEnd::End, VesselEnd::Start, VesselEnd::End];
            let flows = [3e-6, 1e-6, -2e-6].map(|q| q * direction);
            let ports = (0..3)
                .map(|i| {
                    let tube = tube(0.1, 1e-4 * (1.0 + i as f64 * 0.2), 0.004);
                    CharacteristicPort {
                        tube,
                        interior: at_head(tube, flows[i], 12_000.0, model),
                        end: ends[i],
                    }
                })
                .collect::<Vec<_>>();
            let solution = solve_junction(&ports, model, Default::default()).unwrap();
            assert!((solution.common_head.value - 12_000.0).abs() < 1e-6);
            assert!(solution.maximum_head_mismatch.value < 1e-6);
            for (actual, expected) in solution.states.iter().zip(&ports) {
                assert!((actual.area.value / expected.interior.area.value - 1.0).abs() < 1e-10);
                assert!((actual.flow.value - expected.interior.flow.value).abs() < 1e-14);
            }
            assert!(
                (solution.states[0].flow.value - solution.states[1].flow.value
                    + solution.states[2].flow.value)
                    .abs()
                    < 1e-20
            );
        }
    }
    let t = tube(1.0, 1e-4, 0.004);
    let bad = CharacteristicPort {
        tube: t,
        interior: state(1e-4, 0.001),
        end: VesselEnd::End,
    };
    assert!(
        solve_junction(
            &[bad, bad],
            JunctionModel::TotalPressure,
            Default::default()
        )
        .is_err()
    );
}
fn bifurcation(cells: usize, daughter_area: f64, closed: bool, pulse: bool) -> Network {
    let parent = tube(1.0, 1e-4, 1e-12);
    let initial = (0..cells)
        .map(|i| {
            let x = (i as f64 + 0.5) / cells as f64;
            let da = if pulse {
                1e-8 * (-((x - 0.35) / 0.04).powi(2)).exp()
            } else {
                0.0
            };
            state(1e-4 + da, 5.0 * da)
        })
        .collect();
    let segments = vec![
        NetworkSegment::new(10, 0, 1, parent, initial).unwrap(),
        NetworkSegment::new(
            20,
            1,
            2,
            tube(1.0, daughter_area, 1e-12),
            vec![state(daughter_area, 0.0); cells],
        )
        .unwrap(),
        NetworkSegment::new(
            30,
            1,
            3,
            tube(1.0, daughter_area, 1e-12),
            vec![state(daughter_area, 0.0); cells],
        )
        .unwrap(),
    ];
    let terminal = if closed {
        NetworkNode::Closed
    } else {
        NetworkNode::External
    };
    Network::new(
        segments,
        vec![
            terminal,
            NetworkNode::Junction(JunctionModel::TotalPressure),
            terminal,
            terminal,
        ],
        Default::default(),
    )
    .unwrap()
}
#[test]
fn bifurcation_equilibrium_and_closed_network_volume_are_preserved() {
    let mut equilibrium = bifurcation(32, 0.5e-4, true, false);
    let report = equilibrium
        .advance(Time::new::<second>(0.2), |_, _| panic!("no external nodes"))
        .unwrap();
    for s in equilibrium.segments() {
        for c in s.vessel().cells() {
            assert!((c.area.value / s.vessel().tube().reference_area().value - 1.0).abs() < 1e-12);
            assert!(c.flow.value.abs() < 1e-15);
        }
    }
    assert!(report.volume_balance_error.value.abs() < 1e-16);
    let mut waves = bifurcation(80, 0.4e-4, true, true);
    let initial = waves.stored_volume().value;
    let report = waves
        .advance(Time::new::<second>(0.6), |_, _| panic!("closed network"))
        .unwrap();
    assert!((waves.stored_volume().value / initial - 1.0).abs() < 2e-12);
    assert!(report.maximum_junction_head_mismatch_pa < 1e-5);
    assert!(report.maximum_junction_flow_residual_m3_s < 1e-14);
}
#[test]
fn bifurcation_reflection_agrees_with_linear_impedance_theory() {
    for daughter_area in [0.5e-4, 0.4e-4] {
        let mut network = bifurcation(240, daughter_area, false, true);
        let report = network
            .advance(Time::new::<second>(0.2), |_, _| Ok(Boundary::Transmissive))
            .unwrap();
        let parent = network.segment(10).unwrap().vessel();
        let reflected = parent
            .cells()
            .enumerate()
            .filter(|(i, _)| {
                let x = (*i as f64 + 0.5) / 240.0;
                x > 0.45 && x < 0.85
            })
            .map(|(_, c)| parent.tube().pressure(c.area).unwrap().value - 10_000.0)
            .fold(f64::NEG_INFINITY, f64::max);
        let incoming = 50_000.0 * ((1.0_f64 + 1e-4).sqrt() - 1.0);
        let expected = (1e-4 - 2.0 * daughter_area) / (1e-4 + 2.0 * daughter_area);
        assert!(
            (reflected / incoming - expected).abs() < 0.015,
            "observed {}, expected {expected}",
            reflected / incoming
        );
        assert!(report.volume_balance_error.value.abs() < 1e-15);
        let ports = network
            .boundary_states(|_, _| Ok(Boundary::Transmissive))
            .unwrap();
        assert!(
            (ports[0].end.flow.value - ports[1].start.flow.value - ports[2].start.flow.value).abs()
                < 1e-20
        );
    }
}
#[test]
fn transmitted_pulse_converges_under_network_grid_refinement() {
    let error = |cells| {
        let mut network = bifurcation(cells, 0.5e-4, false, true);
        network
            .advance(Time::new::<second>(0.2), |_, _| Ok(Boundary::Transmissive))
            .unwrap();
        let daughter = network.segment(20).unwrap().vessel();
        daughter
            .cells()
            .enumerate()
            .map(|(i, c)| {
                let x = (i as f64 + 0.5) / cells as f64;
                // Linearized matched-impedance network: pressure transmission
                // coefficient is one and the peak reaches x=0.35 at t=0.2 s.
                let expected = 2.5 * (-((x - 0.35) / 0.04).powi(2)).exp();
                let actual = daughter.tube().pressure(c.area).unwrap().value - 10_000.0;
                (actual - expected).abs() / 2.5
            })
            .sum::<f64>()
            / cells as f64
    };
    let coarse = error(160);
    let fine = error(320);
    println!("transmitted pulse normalized L1: N=160 {coarse:e}, N=320 {fine:e}");
    assert!(fine < 0.6 * coarse, "coarse {coarse}, fine {fine}");
    assert!(fine < 0.01);
}
fn rcr() -> WindkesselRcr {
    WindkesselRcr {
        proximal: Resistance::from_si(1e8).unwrap(),
        distal: Resistance::from_si(4e8).unwrap(),
        compliance: Compliance::from_si(2e-9).unwrap(),
        venous_pressure: Pressure::new::<pascal>(10_000.0),
    }
}

#[test]
fn external_port_volume_ledger_tracks_both_orientations_and_blocked_ports() {
    for q in [-2e-7, 2e-7] {
        let t = tube(0.1, 1e-4, 1e-12);
        let segment = NetworkSegment::new(9, 0, 1, t, vec![state(1e-4, q); 20]).unwrap();
        let mut net = Network::new(
            vec![segment],
            vec![NetworkNode::External, NetworkNode::External],
            Default::default(),
        )
        .unwrap();
        let report = net
            .advance(Time::new::<second>(0.02), |_, _| {
                Ok(Boundary::Flow(VolumeRate::new::<cubic_meter_per_second>(q)))
            })
            .unwrap();
        let ports = report.external_port_volumes.as_ref().unwrap();
        assert_eq!(ports.len(), 2);
        assert_eq!((ports[0].node, ports[1].node), (0, 1));
        assert!((ports[0].volume_in.value - q * 0.02).abs() < 1e-18);
        assert!((ports[1].volume_in.value + q * 0.02).abs() < 1e-18);
        assert!(
            (ports.iter().map(|p| p.volume_in.value).sum::<f64>()
                - report.external_volume_in.value)
                .abs()
                < 1e-18
        );
        #[cfg(feature = "checkpoint-serde")]
        {
            let encoded = serde_json::to_string(&report).unwrap();
            assert!(!encoded.contains("external_port_volumes"));
            let restored: NetworkAdvance = serde_json::from_str(&encoded).unwrap();
            assert!(restored.external_port_volumes.is_none());
            assert_eq!(
                restored.external_volume_in.value,
                report.external_volume_in.value
            );
        }
    }
    let t = tube(0.1, 1e-4, 1e-12);
    let segment = NetworkSegment::new(9, 0, 1, t, vec![state(1e-4, 0.); 20]).unwrap();
    let mut net = Network::new(
        vec![segment],
        vec![NetworkNode::External, NetworkNode::External],
        Default::default(),
    )
    .unwrap();
    net.set_restriction(9, FlowRestriction::Closed).unwrap();
    let report = net
        .advance(Time::new::<second>(0.001), |node, _| {
            assert_eq!(node, 0);
            Ok(Boundary::Flow(VolumeRate::new::<cubic_meter_per_second>(
                0.,
            )))
        })
        .unwrap();
    let ports = report.external_port_volumes.unwrap();
    assert_eq!(ports.len(), 2);
    assert_eq!(ports[1].node, 1);
    assert_eq!(ports[1].volume_in.value, 0.);
}
fn rcr_network(q: f64, cells: usize) -> Network {
    let p = rcr();
    let pc = p.venous_pressure.value + p.distal.si() * q;
    let pressure = pc + p.proximal.si() * q;
    let t = tube(0.1, 1e-4, 1e-12);
    let a = t
        .area_at_pressure(Pressure::new::<pascal>(pressure))
        .unwrap()
        .value;
    Network::new(
        vec![NetworkSegment::new(5, 0, 1, t, vec![state(a, q); cells]).unwrap()],
        vec![
            NetworkNode::External,
            NetworkNode::Rcr {
                parameters: p,
                initial_capacitor_pressure: Pressure::new::<pascal>(pc),
            },
        ],
        Default::default(),
    )
    .unwrap()
}
#[test]
fn rcr_steady_state_and_joint_volume_ledger_match_analytic_balance() {
    let q = 2e-7;
    let mut network = rcr_network(q, 40);
    let report = network
        .advance(Time::new::<second>(0.4), |_, _| {
            Ok(Boundary::Flow(VolumeRate::new::<cubic_meter_per_second>(q)))
        })
        .unwrap();
    assert!((network.capacitor_pressure(1).unwrap().value - 10_080.0).abs() < 2e-6);
    let ports = network
        .boundary_states(|_, _| Ok(Boundary::Flow(VolumeRate::new::<cubic_meter_per_second>(q))))
        .unwrap();
    let distal = ports[0].end;
    let pressure = network
        .segment(5)
        .unwrap()
        .vessel()
        .tube()
        .pressure(distal.area)
        .unwrap()
        .value;
    assert!(
        (pressure
            - network.capacitor_pressure(1).unwrap().value
            - rcr().proximal.si() * distal.flow.value)
            .abs()
            < 2e-6
    );
    assert!((report.external_volume_in.value - q * 0.4).abs() < 1e-18);
    assert!((report.distal_volume_out.value - q * 0.4).abs() < 1e-14);
    assert!(report.volume_balance_error.value.abs() < 1e-16);
}
#[test]
fn rcr_allows_reverse_flow_at_either_vessel_end() {
    for q in [-2e-7, 2e-7] {
        for reversed in [false, true] {
            let p = rcr();
            let pc = p.venous_pressure.value + p.distal.si() * q;
            let t = tube(0.1, 1e-4, 1e-12);
            let a = t
                .area_at_pressure(Pressure::new::<pascal>(pc + p.proximal.si() * q))
                .unwrap()
                .value;
            let (start, end, local_flow) = if reversed { (1, 0, -q) } else { (0, 1, q) };
            let mut network = Network::new(
                vec![
                    NetworkSegment::new(5, start, end, t, vec![state(a, local_flow); 40]).unwrap(),
                ],
                vec![
                    NetworkNode::External,
                    NetworkNode::Rcr {
                        parameters: p,
                        initial_capacitor_pressure: Pressure::new::<pascal>(pc),
                    },
                ],
                Default::default(),
            )
            .unwrap();
            let report = network
                .advance(Time::new::<second>(0.04), |_, _| {
                    Ok(Boundary::Flow(VolumeRate::new::<cubic_meter_per_second>(
                        local_flow,
                    )))
                })
                .unwrap();
            assert!((network.capacitor_pressure(1).unwrap().value - pc).abs() < 2e-6);
            assert!((report.external_volume_in.value - q * 0.04).abs() < 1e-18);
            assert!((report.distal_volume_out.value - q * 0.04).abs() < 1e-14);
            assert!(report.volume_balance_error.value.abs() < 1e-16);
        }
    }
}
#[test]
fn unsteady_rcr_capacitor_matches_independent_adaptive_0d_replay() {
    use hemo_core::waveform::Waveform;
    use hemo_solver_0d::{IntegratorOptions, rcr::RcrModel};
    let replay_error = |sample_step: f64, count: usize| {
        let mut network = rcr_network(2e-7, 40);
        let initial_pc = network.capacitor_pressure(1).unwrap();
        let boundary = |_, t: f64| {
            Ok(Boundary::Flow(VolumeRate::new::<cubic_meter_per_second>(
                2e-7 + 1e-7 * (std::f64::consts::TAU * t / 0.2).sin(),
            )))
        };
        let mut times = vec![0.0];
        let mut terminal_flows = vec![network.boundary_states(boundary).unwrap()[0].end.flow.value];
        let mut capacitor_pressures = vec![initial_pc.value];
        for i in 1..=count {
            let target = i as f64 * sample_step;
            let report = network
                .advance(
                    Time::new::<second>(target - network.time_seconds()),
                    boundary,
                )
                .unwrap();
            assert!(report.volume_balance_error.value.abs() < 1e-17);
            times.push(target);
            terminal_flows.push(network.boundary_states(boundary).unwrap()[0].end.flow.value);
            capacitor_pressures.push(network.capacitor_pressure(1).unwrap().value);
        }
        // Actual terminal flow is replayed through a separate adaptive RK4 solver.
        // This tests capacitor integration, not an independent arterial prediction.
        let replay = RcrModel::new(
            rcr(),
            Waveform::new(times.clone(), terminal_flows, false).unwrap(),
        )
        .unwrap()
        .simulate(
            initial_pc,
            &times,
            IntegratorOptions {
                relative_tolerance: 1e-11,
                absolute_tolerance: 1e-9,
                maximum_step_seconds: 0.0002,
                ..Default::default()
            },
        )
        .unwrap();
        replay
            .capacitor
            .states
            .iter()
            .zip(capacitor_pressures)
            .map(|(a, b)| (a[0] - b).abs())
            .fold(0.0, f64::max)
    };
    let coarse = replay_error(0.001, 400);
    let fine = replay_error(0.000125, 3200);
    println!("unsteady RCR replay maximum capacitor error: coarse {coarse:e}, fine {fine:e} Pa");
    assert!(fine < 0.3 * coarse);
    assert!(fine < 0.002);
}
#[test]
fn occluded_rcr_capacitor_still_drains_with_analytic_time_constant() {
    let p = rcr();
    let t = tube(0.1, 1e-4, 0.004);
    let mut network = Network::new(
        vec![NetworkSegment::new(5, 0, 1, t, vec![state(1e-4, 0.0); 20]).unwrap()],
        vec![
            NetworkNode::Closed,
            NetworkNode::Rcr {
                parameters: p,
                initial_capacitor_pressure: Pressure::new::<pascal>(11_000.0),
            },
        ],
        Default::default(),
    )
    .unwrap();
    network.set_restriction(5, FlowRestriction::Closed).unwrap();
    let report = network
        .advance(Time::new::<second>(0.5), |_, _| {
            panic!("no active external boundary")
        })
        .unwrap();
    let expected = 10_000.0 + 1000.0 * (-0.5 / (p.distal.si() * p.compliance.si())).exp();
    assert!((network.capacitor_pressure(1).unwrap().value - expected).abs() < 1e-3);
    assert!(report.volume_balance_error.value.abs() < 1e-16);
    assert!(report.distal_volume_out.value > 0.0);
    let ports = network.boundary_states(|_, _| unreachable!()).unwrap();
    assert_eq!(ports[0].end.flow.value, 0.0);
}
fn ring(multiplier: f64) -> Network {
    let t = tube(1.0, 1e-4, 0.004);
    let segments = (0..3)
        .map(|i| {
            NetworkSegment::new(i as u32, i, (i + 1) % 3, t, vec![state(1e-4, 1e-6); 64]).unwrap()
        })
        .collect();
    let mut network = Network::new(
        segments,
        vec![NetworkNode::Junction(JunctionModel::TotalPressure); 3],
        Default::default(),
    )
    .unwrap();
    for i in 0..3 {
        network
            .set_restriction(i, FlowRestriction::ResistanceMultiplier(multiplier))
            .unwrap();
    }
    network
}
#[test]
fn loop_network_resistance_multiplier_matches_uniform_drag_decay() {
    for multiplier in [1.0, 3.0] {
        let mut network = ring(multiplier);
        let volume = network.stored_volume().value;
        let report = network
            .advance(Time::new::<second>(0.1), |_, _| panic!("periodic ring"))
            .unwrap();
        let rate = multiplier * 8.0 * std::f64::consts::PI * 0.004 / (1000.0 * 1e-4);
        let expected = 1e-6 * (-rate * 0.1).exp();
        for s in network.segments() {
            for c in s.vessel().cells() {
                assert!((c.area.value / 1e-4 - 1.0).abs() < 1e-11);
                assert!((c.flow.value / expected - 1.0).abs() < 2e-6);
            }
        }
        assert!((network.stored_volume().value / volume - 1.0).abs() < 1e-12);
        assert!(report.volume_balance_error.value.abs() < 1e-16);
    }
    let mut closed = ring(1.0);
    closed.set_restriction(1, FlowRestriction::Closed).unwrap();
    let report = closed
        .advance(Time::new::<second>(0.1), |_, _| unreachable!())
        .unwrap();
    let states = closed.boundary_states(|_, _| unreachable!()).unwrap();
    assert_eq!(states[1].end.flow.value, 0.0);
    assert_eq!(states[2].start.flow.value, 0.0);
    assert!(report.volume_balance_error.value.abs() < 1e-16);
}
#[test]
fn late_boundary_failure_rolls_back_every_vessel_capacitor_and_clock() {
    let mut network = rcr_network(2e-7, 40);
    let original = network.clone();
    let result = network.advance(Time::new::<second>(0.02), |_, t| {
        if t > 0.003 {
            Err(Error::InvalidInput("injected boundary failure"))
        } else {
            Ok(Boundary::Flow(VolumeRate::new::<cubic_meter_per_second>(
                3e-7,
            )))
        }
    });
    assert!(result.is_err());
    assert_eq!(network.time_seconds(), 0.0);
    assert_eq!(
        network.capacitor_pressure(1),
        original.capacitor_pressure(1)
    );
    let cells = |n: &Network| {
        n.segment(5)
            .unwrap()
            .vessel()
            .cells()
            .map(|c| (c.area.value, c.flow.value))
            .collect::<Vec<_>>()
    };
    assert_eq!(cells(&network), cells(&original));
    assert!(
        network
            .set_restriction(5, FlowRestriction::ResistanceMultiplier(f64::INFINITY))
            .is_err()
    );
    network
        .advance(Time::new::<second>(0.02), |_, _| {
            Ok(Boundary::Flow(VolumeRate::new::<cubic_meter_per_second>(
                2e-7,
            )))
        })
        .unwrap();
    assert_eq!(network.time_seconds(), 0.02);
}

#[test]
fn construction_limits_and_step_budget_fail_without_partial_state() {
    let t = tube(0.1, 1e-4, 0.004);
    let segment = || NetworkSegment::new(5, 0, 1, t, vec![state(1e-4, 0.0); 40]).unwrap();
    let nodes = || vec![NetworkNode::Closed; 2];
    assert!(Network::new(vec![segment(), segment()], nodes(), Default::default()).is_err());
    assert!(
        Network::new(
            vec![segment()],
            vec![NetworkNode::Closed],
            Default::default()
        )
        .is_err()
    );
    assert!(
        Network::new(
            vec![segment()],
            vec![NetworkNode::Junction(JunctionModel::TotalPressure); 2],
            Default::default()
        )
        .is_err()
    );
    assert!(
        Network::new(
            vec![segment()],
            nodes(),
            NetworkOptions {
                maximum_cells: 39,
                ..Default::default()
            }
        )
        .is_err()
    );
    let mut network = Network::new(
        vec![segment()],
        nodes(),
        NetworkOptions {
            maximum_steps: 1,
            maximum_attempts: 1,
            ..Default::default()
        },
    )
    .unwrap();
    let volume = network.stored_volume();
    assert!(matches!(
        network.advance(Time::new::<second>(0.1), |_, _| unreachable!()),
        Err(Error::ResourceLimit(_))
    ));
    assert_eq!(network.time_seconds(), 0.0);
    assert_eq!(network.stored_volume(), volume);
    assert_eq!(network.segment(5).unwrap().vessel().time_seconds(), 0.0);

    let mut p = rcr();
    p.compliance = Compliance::from_si(1e300).unwrap();
    assert!(
        Network::new(
            vec![segment()],
            vec![
                NetworkNode::Closed,
                NetworkNode::Rcr {
                    parameters: p,
                    initial_capacitor_pressure: Pressure::new::<pascal>(1e300)
                }
            ],
            Default::default()
        )
        .is_err()
    );
}

#[test]
fn cooperative_control_and_per_call_budgets_leave_no_partial_advance() {
    use std::cell::Cell;
    let mut network = rcr_network(2e-7, 40);
    let initial = network.clone();
    let polls = Cell::new(0);
    let boundary = |_, _| {
        Ok(Boundary::Flow(VolumeRate::new::<cubic_meter_per_second>(
            3e-7,
        )))
    };
    let result = network.advance_controlled(Time::new::<second>(0.02), boundary, || {
        polls.set(polls.get() + 1);
        if polls.get() > 30 {
            Err(Error::Cancelled)
        } else {
            Ok(())
        }
    });
    assert_eq!(result.unwrap_err(), Error::Cancelled);
    assert_eq!(network.time_seconds(), 0.0);
    assert_eq!(network.capacitor_pressure(1), initial.capacitor_pressure(1));
    assert_eq!(network.stored_volume(), initial.stored_volume());
    let result = network.advance_bounded(
        Time::new::<second>(0.02),
        boundary,
        || Ok(()),
        AdvanceBudget {
            maximum_steps: 1,
            maximum_attempts: 2,
        },
    );
    assert!(matches!(result, Err(Error::ResourceLimit(_))));
    assert_eq!(network.time_seconds(), 0.0);
    // Tight per-call limits must not permanently change configured limits.
    network
        .advance(Time::new::<second>(0.02), boundary)
        .unwrap();
    assert_eq!(network.time_seconds(), 0.02);
}

#[test]
fn limited_network_preserves_equilibrium_and_closed_wave_volume() {
    for scheme in [
        SpatialScheme::LimitedFiniteVolume,
        SpatialScheme::MonotonizedCentral,
        SpatialScheme::WenoZ5,
    ] {
        let mut equilibrium = bifurcation(32, 0.5e-4, true, false)
            .with_spatial_scheme(scheme)
            .unwrap();
        equilibrium
            .advance(Time::new::<second>(0.1), |_, _| panic!("closed"))
            .unwrap();
        for segment in equilibrium.segments() {
            for cell in segment.vessel().cells() {
                assert!(
                    (cell.area.value / segment.vessel().tube().reference_area().value - 1.0).abs()
                        < 1e-12
                );
                assert!(cell.flow.value.abs() < 1e-15);
            }
        }
        let mut wave = bifurcation(80, 0.4e-4, true, true)
            .with_spatial_scheme(scheme)
            .unwrap();
        let volume = wave.stored_volume().value;
        let before: Vec<_> = wave.segments()[0]
            .vessel()
            .cells()
            .map(|c| c.flow.value)
            .collect();
        let report = wave
            .advance(Time::new::<second>(0.1), |_, _| panic!("closed"))
            .unwrap();
        assert!((wave.stored_volume().value - volume).abs() < 1e-15);
        assert!(report.volume_balance_error.value.abs() < 1e-15);
        assert!(
            wave.segments()[0]
                .vessel()
                .cells()
                .zip(before)
                .any(|(c, q)| (c.flow.value - q).abs() > 1e-10)
        );
    }
}

#[test]
fn limited_checkpoint_identity_and_failed_advance_are_transactional() {
    let template = bifurcation(32, 0.5e-4, true, true);
    assert_ne!(
        template
            .clone()
            .with_spatial_scheme(SpatialScheme::LimitedFiniteVolume)
            .unwrap()
            .closed_checkpoint_layout()
            .unwrap(),
        template
            .with_spatial_scheme(SpatialScheme::MonotonizedCentral)
            .unwrap()
            .closed_checkpoint_layout()
            .unwrap()
    );
    for scheme in [
        SpatialScheme::LimitedFiniteVolume,
        SpatialScheme::MonotonizedCentral,
        SpatialScheme::WenoZ5,
    ] {
        let standard = bifurcation(32, 0.5e-4, true, true);
        let mut limited = standard.clone().with_spatial_scheme(scheme).unwrap();
        assert_ne!(
            standard.closed_checkpoint_layout().unwrap(),
            limited.closed_checkpoint_layout().unwrap()
        );
        let before = format!("{limited:?}");
        let result = limited.advance_controlled(
            Time::new::<second>(0.1),
            |_, _| panic!("closed"),
            || Err(Error::Cancelled),
        );
        assert!(matches!(result, Err(Error::Cancelled)));
        assert_eq!(format!("{limited:?}"), before);
        limited
            .advance(Time::new::<second>(0.02), |_, _| panic!("closed"))
            .unwrap();
        let bytes = limited.closed_checkpoint_state().unwrap();
        let mut restored = standard
            .with_spatial_scheme(scheme)
            .unwrap()
            .closed_checkpoint_restore(&bytes)
            .unwrap();
        assert_eq!(
            limited.closed_checkpoint_layout().unwrap(),
            restored.closed_checkpoint_layout().unwrap()
        );
        assert_eq!(bytes, restored.closed_checkpoint_state().unwrap());
        limited
            .advance(Time::new::<second>(0.01), |_, _| panic!("closed"))
            .unwrap();
        restored
            .advance(Time::new::<second>(0.01), |_, _| panic!("closed"))
            .unwrap();
        assert_eq!(
            limited.closed_checkpoint_state().unwrap(),
            restored.closed_checkpoint_state().unwrap()
        );
    }
}

#[test]
fn limited_scheme_rejects_excess_cfl() {
    for scheme in [
        SpatialScheme::LimitedFiniteVolume,
        SpatialScheme::MonotonizedCentral,
        SpatialScheme::WenoZ5,
    ] {
        let vessel = tube(1.0, 1e-4, 0.004);
        let network = Network::new(
            vec![NetworkSegment::new(1, 0, 1, vessel, vec![state(1e-4, 0.); 16]).unwrap()],
            vec![NetworkNode::Closed, NetworkNode::Closed],
            NetworkOptions {
                cfl: 0.9,
                ..Default::default()
            },
        )
        .unwrap();
        assert!(network.with_spatial_scheme(scheme).is_err());
    }
}

fn limited_pulse_error(n: usize, scheme: SpatialScheme) -> f64 {
    let vessel = tube(1.0, 1e-4, 1e-12);
    let c = vessel.wave_speed_m_s(vessel.reference_area()).unwrap();
    let pulse = |x: f64| 1e-8 * (-((x - 0.3) / 0.05).powi(2)).exp();
    let cells = (0..n)
        .map(|i| {
            let da = pulse((i as f64 + 0.5) / n as f64);
            state(1e-4 + da, c * da)
        })
        .collect();
    let mut network = Network::new(
        vec![NetworkSegment::new(1, 0, 1, vessel, cells).unwrap()],
        vec![NetworkNode::External, NetworkNode::External],
        NetworkOptions::default(),
    )
    .unwrap()
    .with_spatial_scheme(scheme)
    .unwrap();
    network
        .advance(Time::new::<second>(0.04), |_, _| Ok(Boundary::Transmissive))
        .unwrap();
    (network.segments()[0]
        .vessel()
        .cells()
        .enumerate()
        .map(|(i, s)| (s.area.value - 1e-4 - pulse((i as f64 + 0.5) / n as f64 - c * 0.04)).powi(2))
        .sum::<f64>()
        / n as f64)
        .sqrt()
}

#[test]
fn limited_smooth_small_wave_converges_to_linear_travelling_solution() {
    for scheme in [
        SpatialScheme::LimitedFiniteVolume,
        SpatialScheme::MonotonizedCentral,
        SpatialScheme::WenoZ5,
    ] {
        let coarse = limited_pulse_error(100, scheme);
        let fine = limited_pulse_error(200, scheme);
        let finer = limited_pulse_error(400, scheme);
        assert!(
            fine < coarse * 0.7 && finer < fine * 0.7,
            "errors={coarse:e},{fine:e},{finer:e}"
        );
    }
}

#[test]
fn prescribed_flow_extrapolation_respects_both_outgoing_invariants() {
    let t = tube(0.1, 1e-4, 0.004);
    let cells = vec![
        state(1.001e-4, 2e-7),
        state(1.002e-4, 1e-7),
        state(1e-4, 0.),
        state(1e-4, 0.),
        state(1e-4, 0.),
        state(1e-4, 0.),
        state(0.999e-4, -1e-7),
        state(0.998e-4, -2e-7),
    ];
    let segment = NetworkSegment::new(0, 0, 1, t, cells.clone()).unwrap();
    let net = Network::new(
        vec![segment],
        vec![NetworkNode::External, NetworkNode::External],
        Default::default(),
    )
    .unwrap()
    .with_extrapolated_prescribed_flow(true)
    .unwrap();
    let given = |node, _| {
        Ok(Boundary::Flow(VolumeRate::new::<cubic_meter_per_second>(
            if node == 0 { 1.5e-7 } else { -1.5e-7 },
        )))
    };
    let face = net.boundary_states(given).unwrap()[0];
    for (port, end, adjacent, sign, q) in [
        (face.start, cells[0], cells[1], -1., 1.5e-7),
        (face.end, cells[7], cells[6], 1., -1.5e-7),
    ] {
        let invariant = |s: CellState| {
            s.flow.value / s.area.value + sign * 4. * t.wave_speed_m_s(s.area).unwrap()
        };
        let expected = 1.5 * invariant(end) - 0.5 * invariant(adjacent);
        assert_eq!(port.flow.value, q);
        assert!(
            (invariant(port) - expected).abs() < 1e-9,
            "outgoing invariant mismatch"
        );
        assert!(
            (invariant(port) - invariant(end)).abs() > 1e-6,
            "test needs a nonuniform invariant"
        );
    }
}

#[test]
fn extrapolated_flow_is_opt_in_and_does_not_change_other_boundary_kinds() {
    let t = tube(0.1, 1e-4, 0.004);
    let cells = vec![
        state(1.001e-4, 2e-7),
        state(1.002e-4, 1e-7),
        state(1e-4, 0.),
        state(1e-4, 0.),
        state(1e-4, 0.),
        state(1e-4, 0.),
        state(0.999e-4, -1e-7),
        state(0.998e-4, -2e-7),
    ];
    let make = |options| {
        Network::new(
            vec![NetworkSegment::new(0, 0, 1, t, cells.clone()).unwrap()],
            vec![NetworkNode::External, NetworkNode::External],
            options,
        )
        .unwrap()
    };
    let legacy = make(Default::default());
    let opt = legacy
        .clone()
        .with_extrapolated_prescribed_flow(true)
        .unwrap();
    let flow = |_, _| {
        Ok(Boundary::Flow(VolumeRate::new::<cubic_meter_per_second>(
            1.5e-7,
        )))
    };
    let old = legacy.boundary_states(flow).unwrap()[0];
    let new = opt.boundary_states(flow).unwrap()[0];
    assert!((old.start.area.value - new.start.area.value).abs() > 1e-12);
    for boundary in [
        Boundary::Closed,
        Boundary::Transmissive,
        Boundary::Pressure(Pressure::new::<pascal>(10_000.)),
    ] {
        let a = legacy.boundary_states(|_, _| Ok(boundary)).unwrap()[0];
        let b = opt.boundary_states(|_, _| Ok(boundary)).unwrap()[0];
        assert_eq!(a.start.area.value.to_bits(), b.start.area.value.to_bits());
        assert_eq!(a.start.flow.value.to_bits(), b.start.flow.value.to_bits());
        assert_eq!(a.end.area.value.to_bits(), b.end.area.value.to_bits());
        assert_eq!(a.end.flow.value.to_bits(), b.end.flow.value.to_bits());
    }
    let options = NetworkOptions {
        extrapolate_characteristics: false,
        ..Default::default()
    };
    assert!(
        make(options)
            .with_extrapolated_prescribed_flow(true)
            .is_err()
    );
    let old_layout = legacy.closed_checkpoint_layout().unwrap();
    let new_layout = opt.closed_checkpoint_layout().unwrap();
    assert_eq!(&old_layout[..8], b"HEMO1DL1");
    assert_eq!(&new_layout[..8], b"HEMO1DL4");
    assert_ne!(old_layout, new_layout);
}
