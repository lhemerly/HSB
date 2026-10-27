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
    pressure_reservoir::{CouplingLimits, circulation::MultiscaleState},
};
use hemo_solver_0d::circuit::{ClosedLoop, Compartment, Connection, PressureLaw};
use hemo_solver_1d::{
    CellState, Tube,
    network::{AdvanceBudget, Network, NetworkNode, NetworkOptions, NetworkSegment},
};
use hemo_solver_3d::{
    Config,
    pressure_channel::{ChannelAcceptance, CollisionMode, PressureChannelState},
};

pub fn limits() -> CouplingLimits {
    CouplingLimits {
        pressure_tolerance_pa: 1e-5,
        probe_mass_tolerance_kg: 1e-13,
        global_relative_mass_tolerance: 1e-9,
        maximum_relative_collision_source: Some(1e-8),
        channel: ChannelAcceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_balance_residual: 1e-8,
        },
    }
}
pub fn budget() -> AdvanceBudget {
    AdvanceBudget {
        maximum_steps: 1_000_000,
        maximum_attempts: 2_000_000,
    }
}
pub fn parts(
    n: usize,
    steps: usize,
    gradient: f64,
    max_step: f64,
    reversed: bool,
    network_density: f64,
    seed: Option<Vec<f32>>,
) -> (PressureChannelState, Circulation) {
    let height = 0.0036;
    let h = height / n as f64;
    let dt = 0.12 / steps as f64;
    let length = (n - 1) as f64 * h;
    let cfg = Config {
        dimensions: [n, n, n],
        spacing_m: h,
        timestep_s: dt,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: true,
    };
    let scale = 1060. * (h / dt).powi(2) / 3.;
    let pressure = |x: usize| 0.3 + gradient * (x as f64 * h - length / 2.);
    let channel = if let Some(values) = seed {
        PressureChannelState::from_shifted(cfg, values, 0).unwrap()
    } else {
        let rho: Vec<_> = (0..n * n * n)
            .map(|i| 1. + pressure(i % n) / scale)
            .collect();
        PressureChannelState::initialize(cfg, &rho, &vec![[0.; 3]; n * n * n]).unwrap()
    }
    .with_collision_mode(CollisionMode::RestMassCorrection);
    let c = [3.5e-7, 7.5e-7];
    let compartments = c.map(|compliance| Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(1e-4),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(compliance).unwrap(),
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
        MassDensity::new::<kilogram_per_cubic_meter>(network_density),
        DynamicViscosity::new::<pascal_second>(0.004),
    )
    .unwrap();
    let init = vec![
        CellState {
            area: tube.reference_area(),
            flow: VolumeRate::new::<cubic_meter_per_second>(0.)
        };
        16
    ];
    let network = Network::new(
        vec![
            NetworkSegment::new(7, usize::from(reversed), usize::from(!reversed), tube, init)
                .unwrap(),
        ],
        vec![NetworkNode::External, NetworkNode::External],
        NetworkOptions::default(),
    )
    .unwrap();
    let port_r = Resistance::from_si(1e6).unwrap();
    let ports = (0..2)
        .map(|i| PortConnection {
            network_node: i,
            compartment: i,
            vessel_to_compartment: port_r,
            compartment_to_vessel: port_r,
        })
        .collect();
    let volumes = [
        Volume::new::<cubic_meter>(1e-4 + c[0] * pressure(0)),
        Volume::new::<cubic_meter>(1e-4 + c[1] * pressure(n - 1)),
    ];
    let circulation = Circulation::new(
        network,
        model,
        &volumes,
        ports,
        CirculationOptions {
            maximum_step: Time::new::<second>(max_step),
            ..Default::default()
        },
    )
    .unwrap();
    (channel, circulation)
}
pub fn build(
    n: usize,
    steps: usize,
    gradient: f64,
    max_step: f64,
    reversed: bool,
    network_density: f64,
    seed: Option<Vec<f32>>,
) -> MultiscaleState {
    let (channel, circulation) = parts(
        n,
        steps,
        gradient,
        max_step,
        reversed,
        network_density,
        seed,
    );
    MultiscaleState::new(channel, circulation, [0, 1], 1e-5).unwrap()
}
