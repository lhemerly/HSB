use hemo_core::{
    Area, DynamicViscosity, Error, Length, MassDensity, Pressure, Time, VolumeRate,
    boundary::{Compliance, FlowRestriction, Resistance, WindkesselRcr},
    uom::si::{
        area::square_meter, dynamic_viscosity::pascal_second, length::meter,
        mass_density::kilogram_per_cubic_meter, pressure::pascal, time::second,
        volume_rate::cubic_meter_per_second,
    },
};
use hemo_solver_1d::{
    Boundary, CellState, Tube,
    dynamics::{BoundaryDynamics, BoundaryExchange},
    network::{AdvanceBudget, Network, NetworkNode, NetworkOptions, NetworkSegment},
};
use std::cell::Cell;

#[derive(Clone, Debug)]
struct FixedPressure;
impl BoundaryDynamics for FixedPressure {
    fn state(&self) -> &[f64] {
        &[]
    }
    fn set_state(&mut self, s: &[f64]) -> hemo_core::Result<()> {
        if s.is_empty() {
            Ok(())
        } else {
            Err(Error::InvalidInput("state"))
        }
    }
    fn boundary(&self, _: usize, _: f64) -> hemo_core::Result<Boundary> {
        Ok(Boundary::Pressure(Pressure::new::<pascal>(0.3)))
    }
    fn rhs(&self, _: f64, _: &[BoundaryExchange], d: &mut [f64]) -> hemo_core::Result<()> {
        if d.is_empty() {
            Ok(())
        } else {
            Err(Error::InvalidInput("derivative"))
        }
    }
    fn maximum_step_seconds(&self, _: f64) -> hemo_core::Result<f64> {
        Ok(1.)
    }
}
#[derive(Clone, Debug)]
struct FixedClosed;
impl BoundaryDynamics for FixedClosed {
    fn state(&self) -> &[f64] {
        &[]
    }
    fn set_state(&mut self, s: &[f64]) -> hemo_core::Result<()> {
        FixedPressure.set_state(s)
    }
    fn boundary(&self, _: usize, _: f64) -> hemo_core::Result<Boundary> {
        Ok(Boundary::Closed)
    }
    fn rhs(&self, t: f64, e: &[BoundaryExchange], d: &mut [f64]) -> hemo_core::Result<()> {
        FixedPressure.rhs(t, e, d)
    }
    fn maximum_step_seconds(&self, _: f64) -> hemo_core::Result<f64> {
        Ok(1.)
    }
}
fn network(area: f64, flow: f64, mult: f64) -> Network {
    let tube = Tube::new(
        Length::new::<meter>(0.01),
        Area::new::<square_meter>(9e-6),
        Pressure::new::<pascal>(0.3),
        Pressure::new::<pascal>(100.),
        MassDensity::new::<kilogram_per_cubic_meter>(1060.),
        DynamicViscosity::new::<pascal_second>(0.004),
    )
    .unwrap();
    let cells = vec![
        CellState {
            area: Area::new::<square_meter>(area),
            flow: VolumeRate::new::<cubic_meter_per_second>(flow)
        };
        16
    ];
    let mut n = Network::new(
        vec![NetworkSegment::new(7, 0, 1, tube, cells).unwrap()],
        vec![NetworkNode::External, NetworkNode::External],
        NetworkOptions::default(),
    )
    .unwrap();
    n.set_restriction(7, FlowRestriction::ResistanceMultiplier(mult))
        .unwrap();
    n
}
fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() <= tol, "{a} != {b}, tolerance {tol}");
}
fn budget() -> AdvanceBudget {
    AdvanceBudget {
        maximum_steps: 100,
        maximum_attempts: 100,
    }
}

#[test]
fn uniform_flow_energy_and_viscosity_match_analytic_predictor() {
    let dt = 0.0001;
    let q = 1e-8;
    let a = 9e-6;
    let rho = 1060.;
    let mu = 0.004;
    for mult in [1., 2.] {
        for direction in [-1., 1.] {
            let flow = q * direction;
            let mut ordinary = network(a, flow, mult);
            let mut monitored = ordinary.clone();
            let mut x = FixedPressure;
            let mut y = FixedPressure;
            let plain = ordinary
                .advance_coupled_bounded(Time::new::<second>(dt), &mut x, || Ok(()), budget())
                .unwrap();
            let report = monitored
                .advance_coupled_bounded_with_vessel_energy(
                    Time::new::<second>(dt),
                    &mut y,
                    || Ok(()),
                    budget(),
                )
                .unwrap();
            assert!(plain.vessel_energy.is_none());
            assert_eq!(report.steps, 1);
            assert_eq!(format!("{ordinary:?}"), format!("{monitored:?}"));
            let e = report.vessel_energy.unwrap();
            close(e.initial_elastic_j, 0., 1e-24);
            close(
                e.initial_kinetic_j,
                0.01 * 0.5 * rho * flow * flow / a,
                1e-22,
            );
            let gamma = 8. * std::f64::consts::PI * mu / (rho * a) * mult;
            let predicted = flow * (1. - dt * gamma);
            let expected = 0.5
                * dt
                * 0.01
                * 8.
                * std::f64::consts::PI
                * mu
                * mult
                * (flow * flow + predicted * predicted)
                / (a * a);
            close(e.viscous_dissipation_j, expected, 1e-23);
            close(e.boundary_pressure_work_out_j, 0., 1e-22);
            close(e.boundary_kinetic_work_out_j, 0., 1e-22);
            let final_flow = monitored.segments()[0]
                .vessel()
                .cells()
                .next()
                .unwrap()
                .flow
                .value;
            let parts = e.decomposition;
            let expected_chain = 0.01 * 0.5 * rho / a * (final_flow - flow).powi(2);
            close(parts.chain_rule_remainder_j, expected_chain, 1e-24);
            close(parts.flux_and_boundary_work_j, 0., 1e-22);
            close(parts.boundary_correction_work_j, 0., 1e-22);
            close(
                parts.friction_and_stage_loss_j,
                0.01 * rho * flow / a * (final_flow - flow) + e.viscous_dissipation_j,
                1e-22,
            );
            close(parts.residual_reconstruction_error_j, 0., 1e-22);
            close(
                e.final_kinetic_j,
                0.01 * 0.5 * rho * final_flow * final_flow / a,
                1e-22,
            );
            close(
                e.unresolved_residual_j,
                (e.final_elastic_j - e.initial_elastic_j)
                    + (e.final_kinetic_j - e.initial_kinetic_j)
                    + e.viscous_dissipation_j
                    + e.boundary_pressure_work_out_j
                    + e.boundary_kinetic_work_out_j,
                1e-25,
            );
        }
    }
}

#[test]
fn equilibrium_and_rollback_are_transactional() {
    let mut state = network(9e-6, 0., 1.);
    let initial = format!("{state:?}");
    let mut dynamics = FixedPressure;
    let report = state
        .advance_coupled_bounded_with_vessel_energy(
            Time::new::<second>(0.001),
            &mut dynamics,
            || Ok(()),
            budget(),
        )
        .unwrap();
    let e = report.vessel_energy.unwrap();
    assert_eq!(e.viscous_dissipation_j, 0.);
    close(e.boundary_pressure_work_out_j, 0., 1e-25);
    close(e.boundary_kinetic_work_out_j, 0., 1e-25);
    close(e.unresolved_residual_j, 0., 1e-25);
    let mut test = network(9e-6, 0., 1.);
    let mut d = FixedPressure;
    assert!(
        test.advance_coupled_bounded_with_vessel_energy(
            Time::new::<second>(0.001),
            &mut d,
            || Ok(()),
            AdvanceBudget {
                maximum_steps: 0,
                maximum_attempts: 1
            }
        )
        .is_err()
    );
    assert_eq!(format!("{test:?}"), initial);
    let calls = Cell::new(0usize);
    let mut successful = network(9e-6, 0., 1.);
    let mut d = FixedPressure;
    successful
        .advance_coupled_bounded_with_vessel_energy(
            Time::new::<second>(0.001),
            &mut d,
            || {
                calls.set(calls.get() + 1);
                Ok(())
            },
            budget(),
        )
        .unwrap();
    let last = calls.get();
    let calls = Cell::new(0usize);
    let mut d = FixedPressure;
    let failure = test
        .advance_coupled_bounded_with_vessel_energy(
            Time::new::<second>(0.001),
            &mut d,
            || {
                calls.set(calls.get() + 1);
                if calls.get() >= last {
                    Err(Error::Cancelled)
                } else {
                    Ok(())
                }
            },
            budget(),
        )
        .unwrap_err();
    assert!(matches!(failure, Error::Cancelled));
    assert_eq!(format!("{test:?}"), initial);
}

#[test]
fn reference_area_elastic_energy_and_rcr_face_are_counted() {
    let x: f64 = 0.02;
    let area = 9e-6 * (1. + x).powi(2);
    let mut vessel = network(area, 0., 1.);
    let mut dynamics = FixedPressure;
    let report = vessel
        .advance_coupled_bounded_with_vessel_energy(
            Time::new::<second>(0.0001),
            &mut dynamics,
            || Ok(()),
            budget(),
        )
        .unwrap();
    let expected = 0.01 * 9e-6 * (0.3 * (2. * x + x * x) + 100. * (x * x + 2. * x * x * x / 3.));
    close(
        report.vessel_energy.unwrap().initial_elastic_j,
        expected,
        1e-21,
    );

    let tube = Tube::new(
        Length::new::<meter>(0.01),
        Area::new::<square_meter>(9e-6),
        Pressure::new::<pascal>(0.3),
        Pressure::new::<pascal>(100.),
        MassDensity::new::<kilogram_per_cubic_meter>(1060.),
        DynamicViscosity::new::<pascal_second>(0.004),
    )
    .unwrap();
    let cells = vec![
        CellState {
            area: tube.reference_area(),
            flow: VolumeRate::new::<cubic_meter_per_second>(1e-8)
        };
        16
    ];
    let rcr = WindkesselRcr {
        proximal: Resistance::from_si(1e6).unwrap(),
        distal: Resistance::from_si(1e6).unwrap(),
        compliance: Compliance::from_si(1e-6).unwrap(),
        venous_pressure: Pressure::new::<pascal>(0.28),
    };
    let mut network = Network::new(
        vec![NetworkSegment::new(1, 0, 1, tube, cells).unwrap()],
        vec![
            NetworkNode::External,
            NetworkNode::Rcr {
                parameters: rcr,
                initial_capacitor_pressure: Pressure::new::<pascal>(0.29),
            },
        ],
        NetworkOptions::default(),
    )
    .unwrap();
    let report = network
        .advance_coupled_bounded_with_vessel_energy(
            Time::new::<second>(0.0001),
            &mut FixedClosed,
            || Ok(()),
            budget(),
        )
        .unwrap();
    let e = report.vessel_energy.unwrap();
    assert!(e.boundary_pressure_work_out_j > 0. && e.boundary_kinetic_work_out_j > 0.);
}

#[test]
fn diagnostic_overflow_aborts_without_committing() {
    let mut network = network(9e-6, 1e200, 1.);
    let before = format!("{network:?}");
    let mut dynamics = FixedPressure;
    let failure = network
        .advance_coupled_bounded_with_vessel_energy(
            Time::new::<second>(0.0001),
            &mut dynamics,
            || Ok(()),
            budget(),
        )
        .unwrap_err();
    assert!(matches!(
        failure,
        Error::Numerical("network vessel stored energy overflow")
    ));
    assert_eq!(format!("{network:?}"), before);
}

#[test]
fn limited_flux_energy_diagnostics_preserve_trajectory_and_reconstruct_update() {
    use hemo_solver_1d::network::SpatialScheme;
    for scheme in [
        SpatialScheme::LimitedFiniteVolume,
        SpatialScheme::MonotonizedCentral,
        SpatialScheme::WenoZ5,
    ] {
        let mut plain = network(9e-6, 1e-8, 1.).with_spatial_scheme(scheme).unwrap();
        let mut monitored = plain.clone();
        let mut a = FixedClosed;
        let mut b = FixedClosed;
        let normal = plain
            .advance_coupled_bounded(Time::new::<second>(0.003), &mut a, || Ok(()), budget())
            .unwrap();
        let report = monitored
            .advance_coupled_bounded_with_vessel_energy(
                Time::new::<second>(0.003),
                &mut b,
                || Ok(()),
                budget(),
            )
            .unwrap();
        assert!(normal.steps > 1);
        assert_eq!(format!("{plain:?}"), format!("{monitored:?}"));
        let energy = report.vessel_energy.unwrap();
        assert!(energy.viscous_dissipation_j > 0.);
        assert!(energy.decomposition.residual_reconstruction_error_j.abs() < 1e-20);
        assert!(energy.decomposition.increment_reconstruction_work_j.abs() < 1e-20);
        assert!(report.volume_balance_error.value.abs() < 1e-17);
    }
}

#[test]
fn olufsen_energy_matches_integrated_pressure_and_diagnostic_trajectory() {
    use hemo_solver_1d::WallLaw;
    let a0 = 9e-6_f64;
    let pref = 0.3_f64;
    let stiffness = 100.0_f64;
    let length = 0.01_f64;
    let t = Tube::new(
        Length::new::<meter>(length),
        Area::new::<square_meter>(a0),
        Pressure::new::<pascal>(pref),
        Pressure::new::<pascal>(stiffness),
        MassDensity::new::<kilogram_per_cubic_meter>(1060.),
        DynamicViscosity::new::<pascal_second>(0.004),
    )
    .unwrap()
    .with_wall_law(WallLaw::Olufsen);
    let cells = (0..16)
        .map(|i| CellState {
            area: Area::new::<square_meter>(a0 * (1. + 0.01 * (i as f64 / 2.).sin())),
            flow: VolumeRate::new::<cubic_meter_per_second>(1e-9),
        })
        .collect();
    let mut plain = Network::new(
        vec![NetworkSegment::new(0, 0, 1, t, cells).unwrap()],
        vec![NetworkNode::Closed, NetworkNode::Closed],
        NetworkOptions::default(),
    )
    .unwrap();
    let stored = |net: &Network| {
        let mut e = 0.;
        for s in net.segments()[0].vessel().cells() {
            let x = (s.area.value / a0).sqrt() - 1.;
            e += length / 16. * a0 * (pref * (2. * x + x * x) + stiffness * x * x);
        }
        e
    };
    let initial = stored(&plain);
    let mut checked = plain.clone();
    let mut a = FixedClosed;
    let mut b = FixedClosed;
    plain
        .advance_coupled_bounded(Time::new::<second>(0.0001), &mut a, || Ok(()), budget())
        .unwrap();
    let report = checked
        .advance_coupled_bounded_with_vessel_energy(
            Time::new::<second>(0.0001),
            &mut b,
            || Ok(()),
            budget(),
        )
        .unwrap();
    assert_eq!(
        plain.closed_checkpoint_state().unwrap(),
        checked.closed_checkpoint_state().unwrap()
    );
    let energy = report.vessel_energy.unwrap();
    close(energy.initial_elastic_j, initial, 1e-18);
    close(energy.final_elastic_j, stored(&checked), 1e-18);
    assert!(energy.decomposition.residual_reconstruction_error_j.abs() < 1e-18);
    assert!(energy.decomposition.increment_reconstruction_work_j.abs() < 1e-18);
    for factor in [0.7_f64, 1., 1.4] {
        let area = a0 * factor;
        let delta = area * 1e-5;
        let potential = |a: f64| {
            let x = (a / a0).sqrt() - 1.;
            a0 * (pref * (2. * x + x * x) + stiffness * x * x)
        };
        let derivative = (potential(area + delta) - potential(area - delta)) / (2. * delta);
        assert!(
            (derivative - t.pressure(Area::new::<square_meter>(area)).unwrap().value).abs() < 1e-7
        );
    }
}
