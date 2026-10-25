#![allow(dead_code)]
use hemo_core::{
    boundary::{Compliance, Resistance},
    uom::si::{
        area::square_meter, dynamic_viscosity::pascal_second, length::meter,
        mass_density::kilogram_per_cubic_meter, time::second, volume::cubic_meter,
        volume_rate::cubic_meter_per_second,
    },
    *,
};
use hemo_coupling::{Circulation, CirculationOptions, PortConnection};
use hemo_solver_0d::circuit::{ClosedLoop, Compartment, Connection, Elastance, PressureLaw};
use hemo_solver_1d::{
    CellState, Tube,
    network::{Network, NetworkNode, NetworkOptions, NetworkSegment},
};
pub fn volume(ml: f64) -> Volume {
    Volume::new::<cubic_meter>(ml * 1e-6)
}
pub fn resistance(value: f64) -> Resistance {
    Resistance::from_si(value * PA_PER_MMHG * 1e6).unwrap()
}
pub fn vascular(unstressed: f64, compliance: f64) -> Compartment {
    Compartment {
        unstressed_volume: volume(unstressed),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(compliance * 1e-6 / PA_PER_MMHG).unwrap(),
            reference_pressure: pressure_from_mmhg(0.0),
        },
    }
}
pub fn network(cells: usize, reversed: bool, options: NetworkOptions) -> Network {
    let tube = Tube::new(
        Length::new::<meter>(0.25),
        Area::new::<square_meter>(std::f64::consts::PI * 0.012_f64.powi(2)),
        pressure_from_mmhg(90.0),
        pressure_from_mmhg(750.0),
        MassDensity::new::<kilogram_per_cubic_meter>(1060.0),
        DynamicViscosity::new::<pascal_second>(0.004),
    )
    .unwrap();
    Network::new(
        vec![
            NetworkSegment::new(
                7,
                usize::from(reversed),
                usize::from(!reversed),
                tube,
                vec![
                    CellState {
                        area: tube.reference_area(),
                        flow: VolumeRate::new::<cubic_meter_per_second>(0.0)
                    };
                    cells
                ],
            )
            .unwrap(),
        ],
        vec![NetworkNode::External, NetworkNode::External],
        options,
    )
    .unwrap()
}
pub fn passive(initial_pressures: [f64; 2], step: f64, reversed: bool) -> Circulation {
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
    Circulation::new(
        network(16, reversed, Default::default()),
        model,
        &[
            volume(100.0 + 2.0 * initial_pressures[0]),
            volume(200.0 + 4.0 * initial_pressures[1]),
        ],
        vec![
            PortConnection {
                network_node: 0,
                compartment: 0,
                vessel_to_compartment: resistance(0.2),
                compartment_to_vessel: resistance(0.01),
            },
            PortConnection {
                network_node: 1,
                compartment: 1,
                vessel_to_compartment: resistance(0.1),
                compartment_to_vessel: resistance(0.4),
            },
        ],
        CirculationOptions {
            maximum_step: Time::new::<second>(step),
            ..Default::default()
        },
    )
    .unwrap()
}
pub fn heart(step: f64, cells: usize) -> Circulation {
    // Explicit synthetic parameters, not inferred from cuff BP/CO or a patient.
    let chamber = |min, max, atrium| Compartment {
        unstressed_volume: volume(10.0),
        pressure_law: PressureLaw::Chamber {
            elastance: Elastance {
                minimum_pa_per_m3: min * PA_PER_MMHG * 1e6,
                maximum_pa_per_m3: max * PA_PER_MMHG * 1e6,
                period: Time::new::<second>(0.8),
                active_fraction: if atrium { 0.2 } else { 0.4 },
                phase: if atrium { 0.75 } else { 0.0 },
            },
        },
    };
    // LV, remaining systemic arteries, systemic veins, RA, RV, PA, PV, LA.
    let model = ClosedLoop::new(
        vec![
            chamber(0.06, 2.0, false),
            vascular(700.0, 1.5),
            vascular(2500.0, 100.0),
            chamber(0.05, 0.25, true),
            chamber(0.03, 0.8, false),
            vascular(100.0, 5.0),
            vascular(400.0, 25.0),
            chamber(0.05, 0.25, true),
        ],
        [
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
        .collect(),
    )
    .unwrap();
    let initial = [93.0, 835.0, 3000.0, 90.0, 176.0, 175.0, 550.0, 130.0].map(volume);
    Circulation::new(
        network(cells, false, Default::default()),
        model,
        &initial,
        vec![
            // The aortic valve replaces the old LV -> systemic-artery 0D edge.
            PortConnection {
                network_node: 0,
                compartment: 0,
                vessel_to_compartment: resistance(100.0),
                compartment_to_vessel: resistance(0.01),
            },
            PortConnection {
                network_node: 1,
                compartment: 1,
                vessel_to_compartment: resistance(0.01),
                compartment_to_vessel: resistance(0.01),
            },
        ],
        CirculationOptions {
            maximum_step: Time::new::<second>(step),
            ..Default::default()
        },
    )
    .unwrap()
}
