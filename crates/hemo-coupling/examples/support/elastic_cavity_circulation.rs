//! Fixed synthetic 0D/1D circulation for the elastic cavity tests and audit.
use hemo_core::{
    Area, DynamicViscosity, Length, MassDensity, Pressure, Time, Volume, VolumeRate,
    boundary::{Compliance, Resistance},
    uom::si::{
        area::square_meter, dynamic_viscosity::pascal_second, length::meter,
        mass_density::kilogram_per_cubic_meter, pressure::pascal, time::second,
        volume::cubic_meter, volume_rate::cubic_meter_per_second,
    },
};
use hemo_coupling::{
    Circulation, CirculationOptions, PortConnection,
    elastic_cavity::{dynamics::ModelConfig, network_cavity::Model},
};
use hemo_solver_0d::circuit::{ClosedLoop, Compartment, Connection, PressureLaw};
use hemo_solver_1d::{
    CellState, Tube,
    network::{Network, NetworkNode, NetworkOptions, NetworkSegment, SpatialScheme},
};

pub fn model() -> Model {
    Model::new(
        ModelConfig {
            inlet_resistance_pa_s_m3: 5e6,
            ..ModelConfig::default()
        },
        1,
    )
    .unwrap()
}
pub fn circulation(step: f64, reversed: bool, pressure: [f64; 2]) -> Circulation {
    circulation_with_cells(step, reversed, pressure, 16)
}
pub fn circulation_with_cells(
    step: f64,
    reversed: bool,
    pressure: [f64; 2],
    count: usize,
) -> Circulation {
    circulation_with_cells_and_scheme(step, reversed, pressure, count, SpatialScheme::MacCormack)
}
pub fn circulation_with_cells_and_scheme(
    step: f64,
    reversed: bool,
    pressure: [f64; 2],
    count: usize,
    scheme: SpatialScheme,
) -> Circulation {
    let compliances = [3.5e-7, 7.5e-7];
    let compartments = compliances.map(|c| Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(1e-4),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(c).unwrap(),
            reference_pressure: Pressure::new::<pascal>(0.),
        },
    });
    let r = Resistance::from_si(5e6).unwrap();
    let model = ClosedLoop::new(
        compartments.to_vec(),
        vec![Connection {
            from: 0,
            to: 1,
            forward_resistance: r,
            reverse_resistance: r,
        }],
    )
    .unwrap();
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
            flow: VolumeRate::new::<cubic_meter_per_second>(0.)
        };
        count
    ];
    let network = Network::new(
        vec![
            NetworkSegment::new(
                7,
                usize::from(reversed),
                usize::from(!reversed),
                tube,
                cells,
            )
            .unwrap(),
        ],
        vec![NetworkNode::External, NetworkNode::External],
        NetworkOptions::default(),
    )
    .unwrap()
    .with_spatial_scheme(scheme)
    .unwrap();
    let port = Resistance::from_si(1e6).unwrap();
    let ports = (0..2)
        .map(|i| PortConnection {
            network_node: i,
            compartment: i,
            vessel_to_compartment: port,
            compartment_to_vessel: port,
        })
        .collect();
    let volumes = [
        Volume::new::<cubic_meter>(1e-4 + compliances[0] * pressure[0]),
        Volume::new::<cubic_meter>(1e-4 + compliances[1] * pressure[1]),
    ];
    Circulation::new(
        network,
        model,
        &volumes,
        ports,
        CirculationOptions {
            maximum_step: Time::new::<second>(step),
            ..Default::default()
        },
    )
    .unwrap()
}
