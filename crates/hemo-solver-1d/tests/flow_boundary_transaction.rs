use hemo_core::{
    Area, DynamicViscosity, Error, Length, MassDensity, Pressure, Time, VolumeRate,
    uom::si::{
        area::square_meter, dynamic_viscosity::pascal_second, length::meter,
        mass_density::kilogram_per_cubic_meter, pressure::pascal, time::second,
        volume_rate::cubic_meter_per_second,
    },
};
use hemo_solver_1d::{
    Boundary, CellState, Tube,
    network::{Network, NetworkNode, NetworkOptions, NetworkSegment, SpatialScheme},
};

fn network() -> Network {
    let tube = Tube::new(
        Length::new::<meter>(0.1),
        Area::new::<square_meter>(1e-4),
        Pressure::new::<pascal>(0.),
        Pressure::new::<pascal>(4e5 / 3.),
        MassDensity::new::<kilogram_per_cubic_meter>(1060.),
        DynamicViscosity::new::<pascal_second>(0.004),
    )
    .unwrap();
    let state = CellState {
        area: Area::new::<square_meter>(1e-4),
        flow: VolumeRate::new::<cubic_meter_per_second>(0.),
    };
    Network::new(
        vec![NetworkSegment::new(0, 0, 1, tube, vec![state; 20]).unwrap()],
        vec![NetworkNode::External, NetworkNode::External],
        NetworkOptions::default(),
    )
    .unwrap()
}

#[test]
fn opt_in_failed_advance_restores_complete_checkpoint_state() {
    let mut net = network().with_extrapolated_prescribed_flow(true).unwrap();
    let layout = net.closed_checkpoint_layout().unwrap();
    let before = net.closed_checkpoint_state().unwrap();
    let result = net.advance(Time::new::<second>(0.01), |_, time| {
        if time > 0.002 {
            Err(Error::InvalidInput("injected late flow failure"))
        } else {
            Ok(Boundary::Flow(VolumeRate::new::<cubic_meter_per_second>(
                1e-7,
            )))
        }
    });
    assert!(result.is_err());
    assert_eq!(net.time_seconds(), 0.);
    assert_eq!(net.closed_checkpoint_layout().unwrap(), layout);
    assert_eq!(net.closed_checkpoint_state().unwrap(), before);
}

#[test]
fn each_spatial_method_has_distinct_legacy_and_opt_in_checkpoint_identity() {
    let cases = [
        (SpatialScheme::MacCormack, b"HEMO1DL1", b"HEMO1DL4"),
        (SpatialScheme::LimitedFiniteVolume, b"HEMO1DL2", b"HEMO1DL5"),
        (SpatialScheme::MonotonizedCentral, b"HEMO1DL3", b"HEMO1DL6"),
        (SpatialScheme::WenoZ5, b"HEMO1DL7", b"HEMO1DL8"),
    ];
    for (scheme, legacy_magic, opt_magic) in cases {
        let legacy = network().with_spatial_scheme(scheme).unwrap();
        let opt = legacy
            .clone()
            .with_extrapolated_prescribed_flow(true)
            .unwrap();
        assert_eq!(
            &legacy.closed_checkpoint_layout().unwrap()[..8],
            legacy_magic
        );
        assert_eq!(&opt.closed_checkpoint_layout().unwrap()[..8], opt_magic);
        assert_ne!(
            legacy.closed_checkpoint_layout().unwrap(),
            opt.closed_checkpoint_layout().unwrap()
        );
    }
}

#[test]
fn wenoz_rejects_negative_reconstructed_area_without_advancing() {
    let tube = Tube::new(
        Length::new::<meter>(0.1),
        Area::new::<square_meter>(1e-4),
        Pressure::new::<pascal>(0.),
        Pressure::new::<pascal>(4e5 / 3.),
        MassDensity::new::<kilogram_per_cubic_meter>(1060.),
        DynamicViscosity::new::<pascal_second>(0.004),
    )
    .unwrap();
    let values = [
        2.050349274160705e-5,
        0.0010767917726598592,
        1.442832173768551e-6,
        1.5596455273564827e-5,
        0.007930610609485567,
        0.007930610609485567,
        0.007930610609485567,
        0.007930610609485567,
    ];
    let cells = values.map(|x| CellState {
        area: Area::new::<square_meter>(1e-4 * x),
        flow: VolumeRate::new::<cubic_meter_per_second>(0.),
    });
    let mut net = Network::new(
        vec![NetworkSegment::new(0, 0, 1, tube, cells.to_vec()).unwrap()],
        vec![NetworkNode::Closed, NetworkNode::Closed],
        NetworkOptions::default(),
    )
    .unwrap()
    .with_spatial_scheme(SpatialScheme::WenoZ5)
    .unwrap();
    let before = net.closed_checkpoint_state().unwrap();
    assert!(
        net.advance(Time::new::<second>(1e-6), |_, _| panic!("closed"))
            .is_err()
    );
    assert_eq!(net.time_seconds(), 0.);
    assert_eq!(net.closed_checkpoint_state().unwrap(), before);
}
