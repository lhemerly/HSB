use hemo_core::*;
use hemo_solver_1d::*;
use uom::si::{
    area::square_meter, dynamic_viscosity::pascal_second, length::meter,
    mass_density::kilogram_per_cubic_meter, pressure::pascal, time::second,
    volume_rate::cubic_meter_per_second,
};

fn tube(viscosity: f64) -> Tube {
    Tube::new(
        Length::new::<meter>(1.0),
        Area::new::<square_meter>(1e-4),
        Pressure::new::<pascal>(1e4),
        Pressure::new::<pascal>(53000.0),
        MassDensity::new::<kilogram_per_cubic_meter>(1060.0),
        DynamicViscosity::new::<pascal_second>(viscosity),
    )
    .unwrap()
}
fn cell(a: f64, q: f64) -> CellState {
    CellState {
        area: Area::new::<square_meter>(a),
        flow: VolumeRate::new::<cubic_meter_per_second>(q),
    }
}

#[test]
fn tube_law_and_wave_speed_obey_analytic_derivative() {
    let tube = tube(0.004);
    for a in [0.5e-4, 1e-4, 2e-4] {
        let area = Area::new::<square_meter>(a);
        assert!(
            (tube
                .area_at_pressure(tube.pressure(area).unwrap())
                .unwrap()
                .value
                / a
                - 1.0)
                .abs()
                < 1e-12
        );
        let epsilon = a * 1e-5;
        let derivative = (tube
            .pressure(Area::new::<square_meter>(a + epsilon))
            .unwrap()
            .value
            - tube
                .pressure(Area::new::<square_meter>(a - epsilon))
                .unwrap()
                .value)
            / (2.0 * epsilon);
        let c = (a / 1060.0 * derivative).sqrt();
        assert!((tube.wave_speed_m_s(area).unwrap() / c - 1.0).abs() < 1e-9);
    }
}

#[test]
fn effective_wall_parameters_change_stiffness_and_wave_speed() {
    let wall = |modulus| {
        hemo_core::wall::ElasticWall::new(
            Pressure::new::<pascal>(modulus),
            Length::new::<meter>(0.0003),
            0.5,
        )
        .unwrap()
    };
    let section = Area::new::<square_meter>(std::f64::consts::PI * 0.003_f64.powi(2));
    let make = |material| {
        Tube::from_wall(
            Length::new::<meter>(0.04),
            section,
            Pressure::new::<pascal>(1e4),
            material,
            MassDensity::new::<kilogram_per_cubic_meter>(1000.0),
            DynamicViscosity::new::<pascal_second>(0.004),
        )
        .unwrap()
    };
    let baseline = make(wall(300_000.0));
    let stiffened = make(wall(1_200_000.0));
    assert!(
        (wall(300_000.0)
            .tube_stiffness(Length::new::<meter>(0.003))
            .unwrap()
            .value
            - 40_000.0)
            .abs()
            < 1e-9
    );
    assert!((baseline.wave_speed_m_s(section).unwrap() - 20.0_f64.sqrt()).abs() < 1e-12);
    assert!(
        (stiffened.wave_speed_m_s(section).unwrap() / baseline.wave_speed_m_s(section).unwrap()
            - 2.0)
            .abs()
            < 1e-12
    );
    let expanded = Area::new::<square_meter>(section.value * 1.21);
    assert!((stiffened.pressure(expanded).unwrap().value - 26_000.0).abs() < 1e-9);
    assert!(
        hemo_core::wall::ElasticWall::new(
            Pressure::new::<pascal>(-1.0),
            Length::new::<meter>(0.0003),
            0.5
        )
        .is_err()
    );
    assert!(
        hemo_core::wall::ElasticWall::new(
            Pressure::new::<pascal>(1.0),
            Length::new::<meter>(0.0003),
            0.6
        )
        .is_err()
    );
}

#[test]
fn zero_flow_equilibrium_is_preserved() {
    let mut vessel =
        Vessel::new(tube(0.004), vec![cell(1e-4, 0.0); 50], Default::default()).unwrap();
    vessel
        .advance(Time::new::<second>(0.2), |_| {
            Ok((Boundary::Transmissive, Boundary::Transmissive))
        })
        .unwrap();
    for state in vessel.cells() {
        assert_eq!(state.area.value, 1e-4);
        assert_eq!(state.flow.value, 0.0);
    }
}

fn pulse_error(n: usize) -> f64 {
    let tube = tube(1e-12);
    let wave_speed = tube.wave_speed_m_s(tube.reference_area()).unwrap();
    let pulse = |x: f64| 1e-4 * 1e-4 * (-((x - 0.3) / 0.05).powi(2)).exp();
    let initial = (0..n)
        .map(|i| {
            let da = pulse((i as f64 + 0.5) / n as f64);
            cell(1e-4 + da, wave_speed * da)
        })
        .collect();
    let mut vessel = Vessel::new(tube, initial, Default::default()).unwrap();
    vessel
        .advance(Time::new::<second>(0.04), |_| {
            Ok((Boundary::Transmissive, Boundary::Transmissive))
        })
        .unwrap();
    vessel
        .cells()
        .enumerate()
        .map(|(i, s)| {
            (s.area.value - 1e-4 - pulse((i as f64 + 0.5) / n as f64 - wave_speed * 0.04)).powi(2)
        })
        .sum::<f64>()
        .sqrt()
        / (n as f64).sqrt()
}

#[test]
fn small_amplitude_pulse_propagates_at_pwv_and_converges() {
    let coarse = pulse_error(100);
    let fine = pulse_error(200);
    assert!(fine < coarse * 0.4, "coarse={coarse}, fine={fine}");
    assert!(fine < 5e-11, "fine={fine}");
}

#[test]
fn flow_boundary_drives_vessel_and_failure_is_transactional() {
    let mut vessel =
        Vessel::new(tube(0.004), vec![cell(1e-4, 0.0); 50], Default::default()).unwrap();
    vessel
        .advance(Time::new::<second>(0.02), |t| {
            Ok((
                Boundary::Flow(VolumeRate::new::<cubic_meter_per_second>(
                    1e-5 * (t / 0.02).min(1.0),
                )),
                Boundary::Pressure(Pressure::new::<pascal>(1e4)),
            ))
        })
        .unwrap();
    assert!(vessel.cells().next().unwrap().flow.value > 0.0);
    let before: Vec<_> = vessel
        .cells()
        .map(|c| (c.area.value, c.flow.value))
        .collect();
    let time = vessel.time_seconds();
    assert!(
        vessel
            .advance(Time::new::<second>(0.1), |_| Ok((
                Boundary::Pressure(Pressure::new::<pascal>(-1e8)),
                Boundary::Transmissive
            )))
            .is_err()
    );
    assert_eq!(time, vessel.time_seconds());
    assert_eq!(
        before,
        vessel
            .cells()
            .map(|c| (c.area.value, c.flow.value))
            .collect::<Vec<_>>()
    );
}

#[test]
fn closed_ends_conserve_volume_during_wave_reflection() {
    let initial = (0..100)
        .map(|i| {
            let x = (i as f64 + 0.5) / 100.0;
            cell(
                1e-4 * (1.0 + 0.01 * (-((x - 0.7) / 0.06).powi(2)).exp()),
                0.0,
            )
        })
        .collect();
    let mut vessel = Vessel::new(tube(0.004), initial, Default::default()).unwrap();
    let volume = vessel.volume_m3();
    vessel
        .advance(Time::new::<second>(0.2), |_| {
            Ok((Boundary::Closed, Boundary::Closed))
        })
        .unwrap();
    assert!(
        (vessel.volume_m3() / volume - 1.0).abs() < 1e-12,
        "relative volume drift {}",
        vessel.volume_m3() / volume - 1.0
    );
}

#[test]
fn predictor_boundary_speed_is_checked_and_retried() {
    use std::cell::RefCell;
    let mut vessel = Vessel::new(
        tube(0.004),
        vec![cell(1e-4, 0.0); 50],
        SolverOptions {
            cfl: 0.5,
            maximum_steps: 100,
        },
    )
    .unwrap();
    let calls = RefCell::new(Vec::new());
    let steps = vessel
        .advance(Time::new::<second>(0.0018), |t| {
            calls.borrow_mut().push(t);
            Ok((
                Boundary::Pressure(Pressure::new::<pascal>(if t == 0.0 { 1e4 } else { 3e4 })),
                Boundary::Transmissive,
            ))
        })
        .unwrap();
    let calls = calls.into_inner();
    assert!(
        calls.windows(2).any(|p| p[1] < p[0]),
        "expected predictor retry; calls={calls:?}"
    );
    let c0 = (53000.0_f64 / (2.0 * 1060.0)).sqrt();
    let c1 = c0 * (1.0_f64 + 20000.0 / 53000.0).sqrt();
    let predictor_limit = 0.5 * (1.0 / 50.0) / (c1 + 4.0 * (c1 - c0));
    assert!(calls[1] > predictor_limit && calls[2] <= predictor_limit);
    assert!(steps > 1);
    assert_eq!(vessel.time_seconds(), 0.0018);
    assert!(
        vessel
            .cells()
            .all(|s| s.area.value > 0.0 && s.flow.value.is_finite())
    );
}

#[test]
fn retry_followed_by_step_budget_failure_rolls_back() {
    let mut vessel = Vessel::new(
        tube(0.004),
        vec![cell(1e-4, 0.0); 50],
        SolverOptions {
            cfl: 0.5,
            maximum_steps: 1,
        },
    )
    .unwrap();
    let initial = vessel
        .cells()
        .map(|s| (s.area.value, s.flow.value))
        .collect::<Vec<_>>();
    let result = vessel.advance(Time::new::<second>(0.0018), |t| {
        Ok((
            Boundary::Pressure(Pressure::new::<pascal>(if t == 0.0 { 1e4 } else { 3e4 })),
            Boundary::Transmissive,
        ))
    });
    assert!(matches!(result, Err(Error::ResourceLimit(_))));
    assert_eq!(vessel.time_seconds(), 0.0);
    assert_eq!(
        initial,
        vessel
            .cells()
            .map(|s| (s.area.value, s.flow.value))
            .collect::<Vec<_>>()
    );
}

#[test]
fn pathological_predictor_retries_are_bounded_and_transactional() {
    use std::cell::Cell;
    let mut vessel = Vessel::new(
        tube(0.004),
        vec![cell(1e-4, 0.0); 50],
        SolverOptions {
            cfl: 0.5,
            maximum_steps: 100,
        },
    )
    .unwrap();
    let calls = Cell::new(0);
    let result = vessel.advance(Time::new::<second>(0.0018), |t| {
        calls.set(calls.get() + 1);
        let pressure = if t == 0.0 {
            1e4
        } else {
            let c0 = (53000.0_f64 / (2.0 * 1060.0)).sqrt();
            let required_speed = 0.01 / (t * (1.0 - 2e-12));
            let c = (required_speed + 4.0 * c0) / 5.0;
            1e4 + 53000.0 * ((c / c0).powi(2) - 1.0)
        };
        Ok((
            Boundary::Pressure(Pressure::new::<pascal>(pressure)),
            Boundary::Transmissive,
        ))
    });
    assert!(matches!(result, Err(Error::ResourceLimit(_))));
    assert_eq!(calls.get(), 65);
    assert_eq!(vessel.time_seconds(), 0.0);
    assert!(
        vessel
            .cells()
            .all(|s| s.area.value == 1e-4 && s.flow.value == 0.0)
    );
}
