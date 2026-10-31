//! Synthetic upstream svOneDSolver tube-RCR quasi-steady comparison fixture.
use hemo_core::{
    Area, DynamicViscosity, Length, MassDensity, Pressure, Time, VolumeRate,
    boundary::{Compliance, Resistance, WindkesselRcr},
    uom::si::{
        area::square_meter, dynamic_viscosity::pascal_second, length::meter,
        mass_density::kilogram_per_cubic_meter, pressure::pascal, time::second,
        volume_rate::cubic_meter_per_second,
    },
};
use hemo_solver_1d::{
    Boundary, CellState, Tube,
    network::{Network, NetworkNode, NetworkSegment},
};

#[test]
fn upstream_tube_rcr_quasi_steady_profile() {
    let stiffness = match std::env::var("HEART_SVONED_STIFFNESS").as_deref() {
        Err(std::env::VarError::NotPresent) => 4e8 / 3.,
        Ok("matched") => {
            (4. / 3.) * (1e15 * (-20. * (1. / std::f64::consts::PI).sqrt()).exp() + 1e9) * 0.1
        }
        _ => panic!("unknown stiffness control"),
    };
    let tube = Tube::new(
        Length::new::<meter>(0.1),
        Area::new::<square_meter>(1e-4),
        Pressure::new::<pascal>(0.),
        Pressure::new::<pascal>(stiffness),
        MassDensity::new::<kilogram_per_cubic_meter>(1060.),
        DynamicViscosity::new::<pascal_second>(0.004),
    )
    .unwrap();
    let q = 1e-4;
    let cells = (0..50)
        .map(|i| {
            let x = 0.1 * (i as f64 + 0.5) / 50.;
            let p = q * (1e7 + 8. * std::f64::consts::PI * 0.004 * (0.1 - x) / 1e-8);
            CellState {
                area: tube.area_at_pressure(Pressure::new::<pascal>(p)).unwrap(),
                flow: VolumeRate::new::<cubic_meter_per_second>(q),
            }
        })
        .collect();
    let rcr = WindkesselRcr {
        proximal: Resistance::from_si(5e6).unwrap(),
        distal: Resistance::from_si(5e6).unwrap(),
        compliance: Compliance::from_si(1e-8).unwrap(),
        venous_pressure: Pressure::new::<pascal>(0.),
    };
    let segment = NetworkSegment::new(0, 0, 1, tube, cells).unwrap();
    let mut network = Network::new(
        vec![segment],
        vec![
            NetworkNode::External,
            NetworkNode::Rcr {
                parameters: rcr,
                initial_capacitor_pressure: Pressure::new::<pascal>(500.),
            },
        ],
        Default::default(),
    )
    .unwrap();
    let inlet = |_: usize, _: f64| Ok(Boundary::Flow(VolumeRate::new::<cubic_meter_per_second>(q)));
    let report = network.advance(Time::new::<second>(0.005), inlet).unwrap();
    let boundary = network.boundary_states(inlet).unwrap()[0];
    let cells=network.segments()[0].vessel().cells().map(|s| serde_json::json!({
        "area":s.area.value,"flow":s.flow.value,"pressure":tube.pressure(s.area).unwrap().value
    })).collect::<Vec<_>>();
    let pc = network.capacitor_pressure(1).unwrap().value;
    let boundary_pressure = tube.pressure(boundary.end.area).unwrap().value;
    println!(
        "SVONED_HEART {}",
        serde_json::json!({"time":network.time_seconds(),"stiffness_pa":stiffness,"cells":cells,
        "capacitor_pressure":pc,"outlet_flow":boundary.end.flow.value,"outlet_pressure":boundary_pressure,
        "volume_balance":report.volume_balance_error.value,"steps":report.steps,"attempts":report.attempts})
    );
    assert!((pc - 500.).abs() / 500. < 0.01);
    assert!(report.volume_balance_error.value.abs() < 1e-13);
    assert!((boundary_pressure - pc - 5e6 * boundary.end.flow.value).abs() < 0.01);
}
