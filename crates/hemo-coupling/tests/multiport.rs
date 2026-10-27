mod common;
use common::{network, resistance, vascular, volume};
use hemo_core::uom::si::{pressure::pascal, time::second, volume_rate::cubic_meter_per_second};
use hemo_core::{Error, Pressure, Result, Time, VolumeRate};
use hemo_coupling::{CircuitBoundary, PortConnection, multiport::*};
use hemo_solver_0d::circuit::{ClosedLoop, Connection};
use hemo_solver_1d::{
    CellState,
    coupling::{CharacteristicPort, VesselEnd},
    dynamics::BoundaryDynamics,
    network::{AdvanceBudget, Network, NetworkNode, NetworkSegment},
};

fn sign(end: VesselEnd) -> f64 {
    if end == VesselEnd::Start { -1. } else { 1. }
}
fn q(value: f64) -> VolumeRate {
    VolumeRate::new::<cubic_meter_per_second>(value)
}

// Build a different interior state with the same outgoing invariant as a known
// target face. The solver must recover the target pressures, not its starting
// interior pressures. This is an analytic characteristic/resistor solution.
fn known_port(pressure: f64, outward: f64, end: VesselEnd) -> CharacteristicPort {
    let tube = network(8, false, Default::default()).segments()[0]
        .vessel()
        .tube();
    let target_area = tube
        .area_at_pressure(Pressure::new::<pascal>(pressure))
        .unwrap();
    let target_speed = tube.wave_speed_m_s(target_area).unwrap();
    let interior_area = tube.reference_area();
    let invariant = outward / target_area.value + 4. * target_speed;
    let flow = sign(end)
        * interior_area.value
        * (invariant - 4. * tube.wave_speed_m_s(interior_area).unwrap());
    CharacteristicPort {
        tube,
        interior: CellState {
            area: interior_area,
            flow: q(flow),
        },
        end,
    }
}

#[test]
fn nonlinear_characteristics_match_known_two_port_solution_in_both_orientations() {
    for ends in [
        [VesselEnd::Start, VesselEnd::End],
        [VesselEnd::End, VesselEnd::Start],
    ] {
        let ports = [
            known_port(14000., 2e-5, ends[0]),
            known_port(10000., -2e-5, ends[1]),
        ];
        let result = match_rigid_ports(
            &ports,
            |p, _| {
                let flow = (p[0].value - p[1].value) / 2e8;
                Ok(vec![q(-flow), q(flow)])
            },
            Default::default(),
            &|| Ok(()),
        )
        .unwrap();
        assert!(result.iterations > 0 && result.evaluations > 2);
        for (i, target) in [14000., 10000.].iter().enumerate() {
            assert!((result.pressures[i].value - target).abs() < 1e-6);
            ports[i].validate_matched_state(result.states[i]).unwrap();
        }
        assert!((sign(ends[0]) * result.states[0].flow.value - 2e-5).abs() < 1e-14);
        assert_eq!(
            result
                .states
                .iter()
                .zip(ends)
                .map(|(s, e)| sign(e) * s.flow.value)
                .sum::<f64>(),
            0.
        );
        assert!(result.maximum_flow_mismatch_m3_s <= 1e-14);
    }
}

#[test]
fn three_port_cross_coupling_recovers_analytic_pressure_and_exact_mass_balance() {
    let p = [14000., 12000., 10000.];
    let flow = [6e-6, 0., -6e-6];
    let ends = [VesselEnd::End, VesselEnd::Start, VesselEnd::End];
    let ports = (0..3)
        .map(|i| known_port(p[i], flow[i], ends[i]))
        .collect::<Vec<_>>();
    let result = match_rigid_ports(
        &ports,
        |p, _| {
            let mut flow = vec![
                q((p[1].value + p[2].value - 2. * p[0].value) * 1e-9),
                q((p[0].value + p[2].value - 2. * p[1].value) * 1e-9),
            ];
            flow.push(q(-flow[0].value - flow[1].value));
            Ok(flow)
        },
        Default::default(),
        &|| Ok(()),
    )
    .unwrap();
    for i in 0..3 {
        assert!((result.pressures[i].value - p[i]).abs() < 1e-6);
        assert!((sign(ends[i]) * result.states[i].flow.value - flow[i]).abs() < 1e-14);
    }
    assert_eq!(
        result
            .states
            .iter()
            .zip(ends)
            .map(|(s, e)| sign(e) * s.flow.value)
            .sum::<f64>(),
        0.
    );
}

#[test]
fn characteristic_derivative_matches_centered_difference_and_rejects_invalid_states() {
    for end in [VesselEnd::Start, VesselEnd::End] {
        let port = known_port(13000., 1e-5, end);
        let p = Pressure::new::<pascal>(13000.);
        let response = port.at_pressure(p).unwrap();
        let derivative = (port
            .at_pressure(Pressure::new::<pascal>(13000.1))
            .unwrap()
            .outward_flow
            .value
            - port
                .at_pressure(Pressure::new::<pascal>(12999.9))
                .unwrap()
                .outward_flow
                .value)
            / 0.2;
        assert!(response.flow_derivative_m3_s_pa < 0.);
        assert!((derivative / response.flow_derivative_m3_s_pa - 1.).abs() < 1e-8);
        let mut wrong = response.state;
        wrong.flow = q(wrong.flow.value + 1e-4);
        assert!(port.validate_matched_state(wrong).is_err());
        assert!(port.at_pressure(Pressure::new::<pascal>(f64::NAN)).is_err());
        let bounds = port.pressure_interval().unwrap();
        assert!(
            port.at_pressure(Pressure::new::<pascal>(bounds[0].value - 1.))
                .is_err()
        );
        assert!(
            port.at_pressure(Pressure::new::<pascal>(bounds[1].value + 1.))
                .is_err()
        );
        wrong.area.value = 0.;
        assert!(port.validate_matched_state(wrong).is_err());
    }
}

#[test]
fn final_allowed_newton_update_is_checked_before_iteration_exhaustion() {
    let tube = network(8, false, Default::default()).segments()[0]
        .vessel()
        .tube();
    let initial_pressure = tube.pressure(tube.reference_area()).unwrap().value;
    let port = known_port(initial_pressure + 0.01, 0., VesselEnd::End);
    let first = port
        .at_pressure(Pressure::new::<pascal>(initial_pressure))
        .unwrap();
    let trial_pressure =
        initial_pressure - first.outward_flow.value / first.flow_derivative_m3_s_pa;
    let trial = port
        .at_pressure(Pressure::new::<pascal>(trial_pressure))
        .unwrap();
    let options = MatchOptions {
        maximum_iterations: 1,
        ..Default::default()
    };
    // This case needs an update: the initial residual cannot meet the gate.
    assert!(first.outward_flow.value.abs() > options.flow_tolerance_m3_s / 4.);
    // Independent characteristic evaluation shows the one-update state meets
    // both the residual and estimated pressure-update limits.
    assert!(trial.outward_flow.value.abs() <= options.flow_tolerance_m3_s / 4.);
    assert!(
        (trial.outward_flow.value / trial.flow_derivative_m3_s_pa).abs()
            <= options.pressure_tolerance_pa
    );
    let solution = match_rigid_ports(&[port], |_, _| Ok(vec![q(0.)]), options, &|| Ok(())).unwrap();
    assert_eq!(solution.iterations, 1);
    assert!(solution.evaluations <= options.maximum_evaluations);
    assert!(solution.maximum_flow_mismatch_m3_s <= options.flow_tolerance_m3_s);
    assert_eq!(solution.states[0].flow.value, 0.);
    assert!((solution.pressures[0].value - trial_pressure).abs() <= options.pressure_tolerance_pa);

    let remaining_update = (trial.outward_flow.value / trial.flow_derivative_m3_s_pa).abs();
    assert!(remaining_update > 0.);
    assert!(matches!(
        match_rigid_ports(
            &[port],
            |_, _| Ok(vec![q(0.)]),
            MatchOptions {
                pressure_tolerance_pa: remaining_update * 0.1,
                ..options
            },
            &|| Ok(())
        ),
        Err(Error::Numerical("multiport matching did not converge"))
    ));
    // The final check and final map validation remain subject to the same
    // response-evaluation budget as every other map query.
    assert!(matches!(
        match_rigid_ports(
            &[port],
            |_, _| Ok(vec![q(0.)]),
            MatchOptions {
                maximum_evaluations: 3,
                ..options
            },
            &|| Ok(())
        ),
        Err(Error::ResourceLimit("multiport response evaluation budget"))
    ));
}

#[test]
fn final_update_is_checked_for_two_active_ports_with_both_orientations() {
    let tube = network(8, false, Default::default()).segments()[0]
        .vessel()
        .tube();
    let p0 = tube.pressure(tube.reference_area()).unwrap().value;
    let ends = [VesselEnd::Start, VesselEnd::End];
    let ports = [
        known_port(p0 + 0.005, 0., ends[0]),
        known_port(p0 - 0.005, 0., ends[1]),
    ];
    let options = MatchOptions {
        maximum_iterations: 1,
        ..Default::default()
    };
    for port in ports {
        let initial = port.at_pressure(Pressure::new::<pascal>(p0)).unwrap();
        assert!(initial.outward_flow.value.abs() > options.flow_tolerance_m3_s / 8.);
        let trial_p = p0 - initial.outward_flow.value / initial.flow_derivative_m3_s_pa;
        let trial = port.at_pressure(Pressure::new::<pascal>(trial_p)).unwrap();
        assert!(trial.outward_flow.value.abs() <= options.flow_tolerance_m3_s / 8.);
        assert!(
            (trial.outward_flow.value / trial.flow_derivative_m3_s_pa).abs()
                <= options.pressure_tolerance_pa
        );
    }
    let result =
        match_rigid_ports(&ports, |_, _| Ok(vec![q(0.), q(0.)]), options, &|| Ok(())).unwrap();
    assert_eq!(result.iterations, 1);
    assert_eq!(
        ends.iter()
            .zip(&result.states)
            .map(|(end, state)| sign(*end) * state.flow.value)
            .sum::<f64>(),
        0.
    );
    assert!(result.maximum_flow_mismatch_m3_s <= options.flow_tolerance_m3_s);
    for (port, state) in ports.iter().zip(&result.states) {
        port.validate_matched_state(*state).unwrap();
    }
}

#[test]
fn exhausted_update_with_large_residual_does_not_query_another_jacobian() {
    let tube = network(8, false, Default::default()).segments()[0]
        .vessel()
        .tube();
    let p0 = tube.pressure(tube.reference_area()).unwrap().value;
    let port = known_port(p0 + 100., 0., VesselEnd::End);
    let options = MatchOptions {
        maximum_iterations: 1,
        maximum_evaluations: 3,
        ..Default::default()
    };
    let initial = port.at_pressure(Pressure::new::<pascal>(p0)).unwrap();
    let p1 = p0 - initial.outward_flow.value / initial.flow_derivative_m3_s_pa;
    let after = port.at_pressure(Pressure::new::<pascal>(p1)).unwrap();
    assert!(after.outward_flow.value.abs() > options.flow_tolerance_m3_s / 4.);
    let calls = std::cell::Cell::new(0);
    let result = match_rigid_ports(
        &[port],
        |_, _| {
            calls.set(calls.get() + 1);
            Ok(vec![q(0.)])
        },
        options,
        &|| Ok(()),
    );
    assert!(matches!(
        result,
        Err(Error::Numerical("multiport matching did not converge"))
    ));
    assert_eq!(calls.get(), 3);
}

#[test]
fn matching_rejects_nonconservative_bad_dimension_nonfinite_and_exhausted_maps() {
    let ports = [
        known_port(14000., 2e-5, VesselEnd::End),
        known_port(10000., -2e-5, VesselEnd::Start),
    ];
    for output in [
        vec![q(0.)],
        vec![q(f64::NAN), q(0.)],
        vec![q(1e-5), q(1e-5)],
    ] {
        assert!(
            match_rigid_ports(
                &ports,
                |_, _| Ok(output.clone()),
                Default::default(),
                &|| Ok(())
            )
            .is_err()
        );
    }
    let map = |p: &[Pressure], _: &dyn Fn() -> Result<()>| {
        let flow = (p[0].value - p[1].value) / 2e8;
        Ok(vec![q(-flow), q(flow)])
    };
    assert!(matches!(
        match_rigid_ports(
            &ports,
            map,
            MatchOptions {
                maximum_evaluations: 1,
                ..Default::default()
            },
            &|| Ok(())
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(
        match_rigid_ports(
            &ports,
            map,
            MatchOptions {
                maximum_iterations: 1,
                ..Default::default()
            },
            &|| Ok(())
        )
        .is_err()
    );
    assert_eq!(
        match_rigid_ports(&ports, map, Default::default(), &|| Err(Error::Cancelled)).unwrap_err(),
        Error::Cancelled
    );
    assert!(match_rigid_ports(&[], map, Default::default(), &|| Ok(())).is_err());
    assert!(match_rigid_ports(&[ports[0]; 33], map, Default::default(), &|| Ok(())).is_err());
    assert!(
        match_rigid_ports(
            &ports,
            map,
            MatchOptions {
                flow_tolerance_m3_s: f64::NAN,
                ..Default::default()
            },
            &|| Ok(())
        )
        .is_err()
    );
}

#[derive(Debug, Clone)]
struct Resistor {
    r: f64,
    failure: Option<&'static str>,
}
impl RigidPressureFlow for Resistor {
    fn outward_flows(
        &self,
        time: Time,
        p: &[DomainPressure],
        control: &dyn Fn() -> Result<()>,
    ) -> Result<Vec<DomainFlow>> {
        control()?;
        if self.failure == Some("late") && time.value > 5e-5 {
            return Err(Error::Numerical("test delayed map failure"));
        }
        if self.failure == Some("always") {
            return Err(Error::Numerical("test unexpected map query"));
        }
        assert_eq!(p.iter().map(|p| p.port).collect::<Vec<_>>(), [10, 20]);
        let flow = match (p[0].pressure, p[1].pressure) {
            (Some(a), Some(b)) => (a.value - b.value) / self.r,
            _ => 0.,
        };
        let mut result = vec![
            DomainFlow {
                port: 10,
                outward_flow: q(-flow),
            },
            DomainFlow {
                port: 20,
                outward_flow: q(flow),
            },
        ];
        match self.failure {
            Some("identity") => result[0].port = 20,
            Some("leak") => result[0].outward_flow = q(1e-6),
            _ => {}
        }
        Ok(result)
    }
}
fn fixture(
    r: f64,
    reversed_second: bool,
    step: f64,
) -> (Network, RigidDomainBoundary<CircuitBoundary, Resistor>) {
    fixture_with_failure(r, reversed_second, step, None)
}
fn fixture_with_failure(
    r: f64,
    reversed_second: bool,
    step: f64,
    failure: Option<&'static str>,
) -> (Network, RigidDomainBoundary<CircuitBoundary, Resistor>) {
    let base = network(8, false, Default::default());
    let tube = base.segments()[0].vessel().tube();
    let initial = base.segments()[0].vessel().cells().collect::<Vec<_>>();
    let network = Network::new(
        vec![
            NetworkSegment::new(0, 0, 1, tube, initial.clone()).unwrap(),
            NetworkSegment::new(
                1,
                if reversed_second { 3 } else { 2 },
                if reversed_second { 2 } else { 3 },
                tube,
                initial,
            )
            .unwrap(),
        ],
        vec![NetworkNode::External; 4],
        Default::default(),
    )
    .unwrap();
    let circuit = ClosedLoop::new(
        vec![vascular(100., 2.), vascular(200., 4.)],
        vec![Connection {
            from: 0,
            to: 1,
            forward_resistance: resistance(0.5),
            reverse_resistance: resistance(0.5),
        }],
    )
    .unwrap();
    let boundary = CircuitBoundary::new(
        &network,
        circuit,
        &[volume(340.), volume(440.)],
        vec![
            PortConnection {
                network_node: 0,
                compartment: 0,
                vessel_to_compartment: resistance(0.01),
                compartment_to_vessel: resistance(0.01),
            },
            PortConnection {
                network_node: 3,
                compartment: 1,
                vessel_to_compartment: resistance(0.01),
                compartment_to_vessel: resistance(0.01),
            },
        ],
        Time::new::<second>(step),
    )
    .unwrap();
    let combined = RigidDomainBoundary::new(
        boundary,
        Resistor {
            r: resistance(r).si(),
            failure,
        },
        vec![
            DomainConnection {
                network_node: 1,
                domain_port: 10,
            },
            DomainConnection {
                network_node: 2,
                domain_port: 20,
            },
        ],
        Default::default(),
        Time::new::<second>(step),
    )
    .unwrap();
    (network, combined)
}
fn budget() -> AdvanceBudget {
    AdvanceBudget {
        maximum_steps: 100000,
        maximum_attempts: 200000,
    }
}

#[test]
fn rigid_stage_load_feeds_back_into_closed_circuit_and_conserves_shared_volume() {
    let mut final_volumes = Vec::new();
    for resistance in [0.02, 2.] {
        let (mut network, mut boundary) = fixture(resistance, false, 0.0002);
        let initial = network.vessel_volume().value + boundary.state().iter().sum::<f64>();
        let circuit_before = boundary.state().iter().sum::<f64>();
        let report = network
            .advance_coupled_bounded(Time::new::<second>(0.2), &mut boundary, || Ok(()), budget())
            .unwrap();
        let after = network.vessel_volume().value + boundary.state().iter().sum::<f64>();
        assert!((after - initial).abs() < 2e-17);
        assert!(
            (boundary.state().iter().sum::<f64>() - circuit_before
                + report.external_volume_in.value)
                .abs()
                < 2e-17
        );
        assert!(report.volume_balance_error.value.abs() < 2e-17);
        let faces = network
            .boundary_states_coupled(&boundary, || Ok(()))
            .unwrap();
        assert_eq!(faces[0].end.flow.value, faces[1].start.flow.value);
        let p0 = network.segments()[0]
            .vessel()
            .tube()
            .pressure(faces[0].end.area)
            .unwrap()
            .value;
        let p1 = network.segments()[1]
            .vessel()
            .tube()
            .pressure(faces[1].start.area)
            .unwrap()
            .value;
        assert!((p0 - p1 - boundary.model().r * faces[0].end.flow.value).abs() < 2e-5);
        final_volumes.push(boundary.state().to_vec());
    }
    assert!(
        (final_volumes[0][0] - final_volumes[1][0]).abs() > 1e-8,
        "load must feed back into the 0D state"
    );
}

#[test]
fn coupled_rigid_stage_refines_in_time() {
    let mut outputs = Vec::new();
    for step in [0.0008, 0.0004, 0.0002, 0.0001] {
        let (mut network, mut boundary) = fixture(0.2, false, step);
        network
            .advance_coupled_bounded(Time::new::<second>(0.1), &mut boundary, || Ok(()), budget())
            .unwrap();
        let mut state = boundary.state().to_vec();
        state.extend(
            network
                .segments()
                .iter()
                .flat_map(|s| s.vessel().cells().map(|c| c.area.value * 0.25 / 8.)),
        );
        outputs.push(state);
    }
    let reference = &outputs[3];
    let errors = outputs[..3]
        .iter()
        .map(|s| {
            s.iter()
                .zip(reference)
                .map(|(a, b)| (a - b).abs())
                .fold(0., f64::max)
        })
        .collect::<Vec<_>>();
    eprintln!("multiport time refinement volume errors: {errors:?}");
    assert!(errors[1] < 0.7 * errors[0] && errors[2] < 0.7 * errors[1]);
}

#[test]
fn occlusion_closes_domain_ports_in_either_orientation() {
    for both in [false, true] {
        let (mut network, mut boundary) =
            fixture_with_failure(0.2, true, 0.0001, if both { Some("always") } else { None });
        network
            .set_restriction(0, hemo_core::boundary::FlowRestriction::Closed)
            .unwrap();
        if both {
            network
                .set_restriction(1, hemo_core::boundary::FlowRestriction::Closed)
                .unwrap();
        }
        let initial = network.vessel_volume().value + boundary.state().iter().sum::<f64>();
        network
            .advance_coupled_bounded(
                Time::new::<second>(0.01),
                &mut boundary,
                || Ok(()),
                budget(),
            )
            .unwrap();
        let faces = network
            .boundary_states_coupled(&boundary, || Ok(()))
            .unwrap();
        assert_eq!(faces[0].end.flow.value, 0.);
        assert_eq!(faces[1].end.flow.value, 0.);
        assert!(
            (network.vessel_volume().value + boundary.state().iter().sum::<f64>() - initial).abs()
                < 2e-17
        );
    }
}

#[test]
fn invalid_or_failed_domain_stages_roll_back_both_owners() {
    for kind in ["late", "identity", "leak"] {
        let (mut network, mut boundary) = fixture_with_failure(0.2, false, 0.0001, Some(kind));
        let before = format!("{network:?}{boundary:?}");
        assert!(
            network
                .advance_coupled_bounded(
                    Time::new::<second>(0.01),
                    &mut boundary,
                    || Ok(()),
                    budget()
                )
                .is_err()
        );
        assert_eq!(format!("{network:?}{boundary:?}"), before);
    }
    let (mut network, mut boundary) = fixture(0.2, false, 0.0001);
    let before = format!("{network:?}{boundary:?}");
    let calls = std::cell::Cell::new(0);
    assert_eq!(
        network
            .advance_coupled_bounded(
                Time::new::<second>(0.01),
                &mut boundary,
                || {
                    calls.set(calls.get() + 1);
                    if calls.get() > 50 {
                        Err(Error::Cancelled)
                    } else {
                        Ok(())
                    }
                },
                budget()
            )
            .unwrap_err(),
        Error::Cancelled
    );
    assert_eq!(format!("{network:?}{boundary:?}"), before);
    assert!(
        network
            .advance_coupled_bounded(
                Time::new::<second>(0.01),
                &mut boundary,
                || Ok(()),
                AdvanceBudget {
                    maximum_steps: 1,
                    maximum_attempts: 2
                }
            )
            .is_err()
    );
    assert_eq!(format!("{network:?}{boundary:?}"), before);
}

#[test]
fn connection_and_limit_guards_reject_ambiguous_or_missing_bindings() {
    let (mut network, base) = fixture(0.2, false, 0.0001);
    let connections = vec![
        DomainConnection {
            network_node: 1,
            domain_port: 10,
        },
        DomainConnection {
            network_node: 2,
            domain_port: 20,
        },
    ];
    for bad in [
        vec![],
        vec![connections[0]],
        vec![connections[0]; 2],
        vec![
            connections[0],
            DomainConnection {
                network_node: 2,
                domain_port: 10,
            },
        ],
    ] {
        assert!(
            RigidDomainBoundary::new(
                base.outer().clone(),
                base.model().clone(),
                bad,
                Default::default(),
                Time::new::<second>(0.001)
            )
            .is_err()
        );
    }
    assert!(
        RigidDomainBoundary::new(
            base.outer().clone(),
            base.model().clone(),
            connections,
            Default::default(),
            Time::new::<second>(0.)
        )
        .is_err()
    );
    let mut missing = RigidDomainBoundary::new(
        base.outer().clone(),
        base.model().clone(),
        vec![
            DomainConnection {
                network_node: 1,
                domain_port: 10,
            },
            DomainConnection {
                network_node: 99,
                domain_port: 20,
            },
        ],
        Default::default(),
        Time::new::<second>(0.001),
    )
    .unwrap();
    let before = format!("{network:?}{missing:?}");
    assert!(
        network
            .advance_coupled_bounded(Time::new::<second>(0.01), &mut missing, || Ok(()), budget())
            .is_err()
    );
    assert_eq!(format!("{network:?}{missing:?}"), before);
    assert!(base.boundary(1, 0.).is_err());
}

#[test]
fn independent_rigid_domains_compose_without_duplicate_ode_updates() {
    let (base, boundary) = fixture(0.2, false, 0.0001);
    let tube = base.segments()[0].vessel().tube();
    let cells = base.segments()[0].vessel().cells().collect::<Vec<_>>();
    let mut network = Network::new(
        (0..3)
            .map(|i| NetworkSegment::new(i as u32, 2 * i, 2 * i + 1, tube, cells.clone()).unwrap())
            .collect(),
        vec![NetworkNode::External; 6],
        Default::default(),
    )
    .unwrap();
    let volumes = boundary
        .state()
        .iter()
        .map(|&v| hemo_core::Volume::new::<hemo_core::uom::si::volume::cubic_meter>(v))
        .collect::<Vec<_>>();
    let outer = CircuitBoundary::new(
        &network,
        boundary.outer().model().clone(),
        &volumes,
        vec![
            PortConnection {
                network_node: 0,
                compartment: 0,
                vessel_to_compartment: resistance(0.01),
                compartment_to_vessel: resistance(0.01),
            },
            PortConnection {
                network_node: 5,
                compartment: 1,
                vessel_to_compartment: resistance(0.01),
                compartment_to_vessel: resistance(0.01),
            },
        ],
        Time::new::<second>(0.0001),
    )
    .unwrap();
    let first = RigidDomainBoundary::new(
        outer,
        boundary.model().clone(),
        vec![
            DomainConnection {
                network_node: 1,
                domain_port: 10,
            },
            DomainConnection {
                network_node: 2,
                domain_port: 20,
            },
        ],
        Default::default(),
        Time::new::<second>(0.0001),
    )
    .unwrap();
    let mut second_domain = RigidDomainBoundary::new(
        first,
        boundary.model().clone(),
        vec![
            DomainConnection {
                network_node: 3,
                domain_port: 10,
            },
            DomainConnection {
                network_node: 4,
                domain_port: 20,
            },
        ],
        Default::default(),
        Time::new::<second>(0.0001),
    )
    .unwrap();
    let initial = network.vessel_volume().value + second_domain.state().iter().sum::<f64>();
    network
        .advance_coupled_bounded(
            Time::new::<second>(0.05),
            &mut second_domain,
            || Ok(()),
            budget(),
        )
        .unwrap();
    assert!(
        (network.vessel_volume().value + second_domain.state().iter().sum::<f64>() - initial).abs()
            < 2e-17
    );
    let faces = network
        .boundary_states_coupled(&second_domain, || Ok(()))
        .unwrap();
    assert_eq!(faces[0].end.flow.value, faces[1].start.flow.value);
    assert_eq!(faces[1].end.flow.value, faces[2].start.flow.value);
}
