use hemo_core::{
    Area, DynamicViscosity, Length, MassDensity, Pressure, VolumeRate,
    boundary::{Compliance, Resistance, WindkesselRcr},
    uom::si::{
        area::square_meter, dynamic_viscosity::pascal_second, length::meter,
        mass_density::kilogram_per_cubic_meter, pressure::pascal,
        volume_rate::cubic_meter_per_second,
    },
};
use hemo_solver_1d::{
    Boundary, CellState, Tube, WallLaw,
    coupling::{CharacteristicPort, JunctionModel, VesselEnd, solve_junction},
    network::{Network, NetworkNode, NetworkOptions, NetworkSegment},
};
fn tube(area: f64, law: WallLaw) -> Tube {
    Tube::new(
        Length::new::<meter>(0.1),
        Area::new::<square_meter>(area),
        Pressure::new::<pascal>(10000.),
        Pressure::new::<pascal>(100000.),
        MassDensity::new::<kilogram_per_cubic_meter>(1060.),
        DynamicViscosity::new::<pascal_second>(0.004),
    )
    .unwrap()
    .with_wall_law(law)
}
fn state(area: f64, q: f64) -> CellState {
    CellState {
        area: Area::new::<square_meter>(area),
        flow: VolumeRate::new::<cubic_meter_per_second>(q),
    }
}
#[test]
fn olufsen_port_static_response_preserves_invariants_and_derivative() {
    let t = tube(1e-4, WallLaw::Olufsen);
    for (end, n) in [(VesselEnd::Start, -1.), (VesselEnd::End, 1.)] {
        for q in [-2e-6, 2e-6] {
            let p = CharacteristicPort {
                tube: t,
                interior: state(1e-4, q),
                end,
            };
            let pressure = Pressure::new::<pascal>(10100.);
            let response = p.at_pressure(pressure).unwrap();
            let w = |s: CellState| {
                s.flow.value / s.area.value - n * 4. * t.wave_speed_m_s(s.area).unwrap()
            };
            assert!((w(response.state) - w(p.interior)).abs() < 1e-10);
            p.validate_matched_state(response.state).unwrap();
            let plus = p
                .at_pressure(Pressure::new::<pascal>(pressure.value + 0.1))
                .unwrap()
                .outward_flow
                .value;
            let minus = p
                .at_pressure(Pressure::new::<pascal>(pressure.value - 0.1))
                .unwrap()
                .outward_flow
                .value;
            let fd = (plus - minus) / 0.2;
            assert!((fd - response.flow_derivative_m3_s_pa).abs() < 1e-7 * fd.abs());
            let range = p.pressure_interval().unwrap();
            assert!(range[0].value < pressure.value && pressure.value < range[1].value);
        }
    }
}
#[test]
fn mixed_law_junction_matches_known_static_and_total_heads() {
    let parent = tube(1e-4, WallLaw::SquareRoot);
    let child = tube(0.5e-4, WallLaw::Olufsen);
    let q = 2e-6;
    let ports = [
        CharacteristicPort {
            tube: parent,
            interior: state(1e-4, q),
            end: VesselEnd::End,
        },
        CharacteristicPort {
            tube: child,
            interior: state(0.5e-4, q / 2.),
            end: VesselEnd::Start,
        },
        CharacteristicPort {
            tube: child,
            interior: state(0.5e-4, q / 2.),
            end: VesselEnd::Start,
        },
    ];
    for model in [JunctionModel::StaticPressure, JunctionModel::TotalPressure] {
        let result = solve_junction(&ports, model, Default::default()).unwrap();
        let expected = 10000.
            + if matches!(model, JunctionModel::TotalPressure) {
                0.5 * 1060. * (q / 1e-4_f64).powi(2)
            } else {
                0.
            };
        assert!((result.common_head.value - expected).abs() < 5e-6);
        for (face, p) in result.states.iter().zip(ports) {
            assert!((face.area.value - p.interior.area.value).abs() < 1e-12);
            assert!((face.flow.value - p.interior.flow.value).abs() < 1e-12);
        }
    }
}
#[test]
fn olufsen_rcr_and_resistance_match_both_port_orientations_and_flow_directions() {
    let t = tube(1e-4, WallLaw::Olufsen);
    let resistance = 2e8;
    for start in [true, false] {
        for q in [-2e-6, 2e-6] {
            let outward = if start { -q } else { q };
            let reservoir = 10000. - resistance * outward;
            let nodes = if start {
                vec![
                    NetworkNode::Rcr {
                        parameters: WindkesselRcr {
                            proximal: Resistance::from_si(resistance).unwrap(),
                            distal: Resistance::from_si(3e8).unwrap(),
                            compliance: Compliance::from_si(1e-9).unwrap(),
                            venous_pressure: Pressure::new::<pascal>(0.),
                        },
                        initial_capacitor_pressure: Pressure::new::<pascal>(reservoir),
                    },
                    NetworkNode::External,
                ]
            } else {
                vec![
                    NetworkNode::External,
                    NetworkNode::Rcr {
                        parameters: WindkesselRcr {
                            proximal: Resistance::from_si(resistance).unwrap(),
                            distal: Resistance::from_si(3e8).unwrap(),
                            compliance: Compliance::from_si(1e-9).unwrap(),
                            venous_pressure: Pressure::new::<pascal>(0.),
                        },
                        initial_capacitor_pressure: Pressure::new::<pascal>(reservoir),
                    },
                ]
            };
            let net = Network::new(
                vec![NetworkSegment::new(0, 0, 1, t, vec![state(1e-4, q); 8]).unwrap()],
                nodes,
                NetworkOptions::default(),
            )
            .unwrap();
            let f = net
                .boundary_states(|_, _| {
                    Ok(Boundary::Resistive {
                        pressure: Pressure::new::<pascal>(10000. + resistance * outward),
                        outward_resistance: Resistance::from_si(resistance).unwrap(),
                        inward_resistance: Resistance::from_si(resistance).unwrap(),
                    })
                })
                .unwrap()[0];
            let rcr = if start { f.start } else { f.end };
            assert!((rcr.area.value - 1e-4).abs() < 1e-12);
            assert!((rcr.flow.value - q).abs() < 1e-12);
        }
    }
}

#[test]
fn olufsen_prescribed_flow_boundary_extrapolates_correct_invariant() {
    let t = tube(1e-4, WallLaw::Olufsen);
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
    let net = Network::new(
        vec![NetworkSegment::new(0, 0, 1, t, cells.clone()).unwrap()],
        vec![NetworkNode::External, NetworkNode::External],
        Default::default(),
    )
    .unwrap()
    .with_extrapolated_prescribed_flow(true)
    .unwrap();
    let f = net
        .boundary_states(|node, _| {
            Ok(Boundary::Flow(VolumeRate::new::<cubic_meter_per_second>(
                if node == 0 { 1.5e-7 } else { -1.5e-7 },
            )))
        })
        .unwrap()[0];
    for (face, a, b, n, q) in [
        (f.start, cells[0], cells[1], -1., 1.5e-7),
        (f.end, cells[7], cells[6], 1., -1.5e-7),
    ] {
        let w =
            |s: CellState| s.flow.value / s.area.value - n * 4. * t.wave_speed_m_s(s.area).unwrap();
        assert_eq!(face.flow.value, q);
        assert!((w(face) - (1.5 * w(a) - 0.5 * w(b))).abs() < 1e-9);
    }
}

#[test]
fn mixed_wall_checkpoint_layout_is_distinct_and_preserves_segment_order() {
    let build = |laws: [WallLaw; 2]| {
        let segments = (0..2)
            .map(|i| {
                NetworkSegment::new(
                    i as u32,
                    i,
                    i + 1,
                    tube(1e-4, laws[i]),
                    vec![state(1e-4, 0.); 8],
                )
                .unwrap()
            })
            .collect();
        Network::new(
            segments,
            vec![
                NetworkNode::Closed,
                NetworkNode::Junction(JunctionModel::StaticPressure),
                NetworkNode::Closed,
            ],
            Default::default(),
        )
        .unwrap()
    };
    let old = build([WallLaw::SquareRoot, WallLaw::SquareRoot])
        .closed_checkpoint_layout()
        .unwrap();
    let a = build([WallLaw::SquareRoot, WallLaw::Olufsen])
        .closed_checkpoint_layout()
        .unwrap();
    let b = build([WallLaw::Olufsen, WallLaw::SquareRoot])
        .closed_checkpoint_layout()
        .unwrap();
    assert_eq!(&old[..8], b"HEMO1DL1");
    assert_eq!(&a[..8], b"HEMO1DO1");
    assert_eq!(&a[a.len() - 2..], &[0, 1]);
    assert_eq!(&b[b.len() - 2..], &[1, 0]);
    assert_ne!(a, b);
    assert_ne!(a, old);
}

#[test]
fn legacy_checkpoint_bytes_match_prior_format_exactly() {
    let net = Network::new(
        vec![
            NetworkSegment::new(
                7,
                0,
                1,
                tube(1e-4, WallLaw::SquareRoot),
                vec![state(1e-4, 0.); 8],
            )
            .unwrap(),
        ],
        vec![NetworkNode::Closed, NetworkNode::Closed],
        NetworkOptions::default(),
    )
    .unwrap();
    let mut expected = b"HEMO1DL1".to_vec();
    fn u(out: &mut Vec<u8>, x: u64) {
        out.extend_from_slice(&x.to_le_bytes());
    }
    fn f(out: &mut Vec<u8>, x: f64) {
        out.extend_from_slice(&x.to_le_bytes());
    }
    f(&mut expected, 0.5);
    for x in [1_000_000, 2_000_000, 1_000_000, 80] {
        u(&mut expected, x);
    }
    f(&mut expected, 1e-6);
    f(&mut expected, 1e-14);
    expected.push(1);
    u(&mut expected, 2);
    expected.extend_from_slice(&[1, 1]);
    u(&mut expected, 1);
    expected.extend_from_slice(&7u32.to_le_bytes());
    u(&mut expected, 0);
    u(&mut expected, 1);
    expected.push(0);
    f(&mut expected, 1.);
    for x in [0.1, 1e-4, 10000., 100000., 1060., 0.004, 0.5] {
        f(&mut expected, x);
    }
    u(&mut expected, 1_000_000);
    u(&mut expected, 8);
    assert_eq!(net.closed_checkpoint_layout().unwrap(), expected);
}
