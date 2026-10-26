use hemo_core::uom::si::{
    area::square_meter, dynamic_viscosity::pascal_second, length::meter,
    mass_density::kilogram_per_cubic_meter, pressure::pascal, time::second,
    volume_rate::cubic_meter_per_second,
};
use hemo_core::{Area, DynamicViscosity, Length, MassDensity, Pressure, Result, Time, VolumeRate};
use hemo_solver_1d::{
    Boundary, CellState, Tube,
    dynamics::{BoundaryDynamics, BoundaryExchange},
    network::{AdvanceBudget, Network, NetworkNode, NetworkSegment},
};

fn network() -> Network {
    let tube = Tube::new(
        Length::new::<meter>(0.1),
        Area::new::<square_meter>(1e-4),
        Pressure::new::<pascal>(10000.0),
        Pressure::new::<pascal>(80000.0),
        MassDensity::new::<kilogram_per_cubic_meter>(1060.0),
        DynamicViscosity::new::<pascal_second>(0.004),
    )
    .unwrap();
    Network::new(
        vec![
            NetworkSegment::new(
                0,
                0,
                1,
                tube,
                vec![
                    CellState {
                        area: tube.reference_area(),
                        flow: VolumeRate::new::<cubic_meter_per_second>(0.0)
                    };
                    8
                ],
            )
            .unwrap(),
        ],
        vec![NetworkNode::External, NetworkNode::External],
        Default::default(),
    )
    .unwrap()
}
#[derive(Clone, Debug)]
struct Driven {
    state: Vec<f64>, // clock and signed volume received by this test boundary
    bad_predictor: bool,
    nonfinite_rhs: bool,
}
impl BoundaryDynamics for Driven {
    fn state(&self) -> &[f64] {
        &self.state
    }
    fn set_state(&mut self, state: &[f64]) -> Result<()> {
        self.state = state.to_vec();
        if self.bad_predictor && state[0] > 0.0 {
            self.state.push(0.0);
        }
        Ok(())
    }
    fn boundary(&self, node: usize, _: f64) -> Result<Boundary> {
        Ok(Boundary::Pressure(Pressure::new::<pascal>(
            10000.0 + if node == 0 { 100.0 } else { -100.0 } + self.state[1] / 1e-9,
        )))
    }
    fn rhs(&self, _: f64, exchanges: &[BoundaryExchange], derivative: &mut [f64]) -> Result<()> {
        derivative[0] = 1.0;
        derivative[1] = if self.nonfinite_rhs {
            f64::NAN
        } else {
            exchanges.iter().map(|e| e.outward_flow.value).sum()
        };
        Ok(())
    }
    fn maximum_step_seconds(&self, _: f64) -> Result<f64> {
        Ok(if self.state[0] == 0.0 { 1e-4 } else { 1e-5 })
    }
}
fn budget() -> AdvanceBudget {
    AdvanceBudget {
        maximum_steps: 100,
        maximum_attempts: 200,
    }
}

#[test]
fn rejected_predictor_does_not_advance_boundary_clock_or_volume() {
    let mut network = network();
    let mut boundary = Driven {
        state: vec![0.0, 0.0],
        bad_predictor: false,
        nonfinite_rhs: false,
    };
    let report = network
        .advance_coupled_bounded(
            Time::new::<second>(1e-4),
            &mut boundary,
            || Ok(()),
            budget(),
        )
        .unwrap();
    assert!(report.attempts > report.steps);
    assert!((boundary.state[0] - network.time_seconds()).abs() < 1e-18);
    assert!((boundary.state[1] + report.external_volume_in.value).abs() < 1e-24);
    assert!(report.volume_balance_error.value.abs() < 1e-19);
}

#[test]
fn malformed_boundary_state_or_derivative_rolls_back_both_owners() {
    for (bad_predictor, nonfinite_rhs) in [(true, false), (false, true)] {
        let mut network = network();
        let before = format!("{network:?}");
        let mut boundary = Driven {
            state: vec![0.0, 0.0],
            bad_predictor,
            nonfinite_rhs,
        };
        let original = format!("{boundary:?}");
        assert!(
            network
                .advance_coupled_bounded(
                    Time::new::<second>(1e-4),
                    &mut boundary,
                    || Ok(()),
                    budget()
                )
                .is_err()
        );
        assert_eq!(format!("{network:?}"), before);
        assert_eq!(format!("{boundary:?}"), original);
    }
}

#[derive(Debug, Clone)]
struct BadJoint {
    inner: Driven,
    kind: &'static str,
}
impl BoundaryDynamics for BadJoint {
    fn state(&self) -> &[f64] {
        self.inner.state()
    }
    fn set_state(&mut self, state: &[f64]) -> Result<()> {
        self.inner.set_state(state)
    }
    fn boundary(&self, node: usize, time: f64) -> Result<Boundary> {
        self.inner.boundary(node, time)
    }
    fn rhs(&self, time: f64, exchanges: &[BoundaryExchange], derivative: &mut [f64]) -> Result<()> {
        assert!(exchanges.iter().all(|e| e.pressure.value.is_finite()));
        self.inner.rhs(time, exchanges, derivative)
    }
    fn maximum_step_seconds(&self, time: f64) -> Result<f64> {
        self.inner.maximum_step_seconds(time)
    }
    fn resolve_boundaries(
        &self,
        time: f64,
        ports: &[hemo_solver_1d::dynamics::ExternalPort],
        control: &dyn Fn() -> Result<()>,
    ) -> Result<Vec<hemo_solver_1d::dynamics::ExternalBoundaryResponse>> {
        use hemo_solver_1d::dynamics::ExternalBoundary;
        let mut result = self.inner.resolve_boundaries(time, ports, control)?;
        match self.kind {
            "missing" => {
                result.pop();
            }
            "duplicate" => result[1].node = result[0].node,
            "characteristic" => {
                let mut state = ports[0]
                    .characteristic()?
                    .at_pressure(Pressure::new::<pascal>(10000.))?
                    .state;
                state.flow.value += 1e-4;
                result[0].boundary = ExternalBoundary::Matched(state);
            }
            "blocked" => {
                result[1].boundary = ExternalBoundary::Prescribed(Boundary::Pressure(
                    Pressure::new::<pascal>(10000.),
                ))
            }
            _ => unreachable!(),
        }
        Ok(result)
    }
}

#[test]
fn malformed_joint_responses_never_commit_network_or_boundary_state() {
    for kind in ["missing", "duplicate", "characteristic", "blocked"] {
        let mut network = network();
        if kind == "blocked" {
            network
                .set_restriction(0, hemo_core::boundary::FlowRestriction::Closed)
                .unwrap();
        }
        let mut boundary = BadJoint {
            inner: Driven {
                state: vec![0., 0.],
                bad_predictor: false,
                nonfinite_rhs: false,
            },
            kind,
        };
        let before = format!("{network:?}{boundary:?}");
        assert!(
            network
                .advance_coupled_bounded(
                    Time::new::<second>(1e-4),
                    &mut boundary,
                    || Ok(()),
                    budget()
                )
                .is_err()
        );
        assert_eq!(format!("{network:?}{boundary:?}"), before);
    }
}
