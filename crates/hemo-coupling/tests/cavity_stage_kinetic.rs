#![cfg(feature = "elastic-cavity")]
#[allow(dead_code)]
#[path = "../examples/support/elastic_cavity_circulation.rs"]
mod fixture;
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
    elastic_cavity::{dynamics::StepOptions, network_cavity::WorkBudget},
};
use hemo_solver_0d::circuit::{ClosedLoop, Compartment, Connection, PressureLaw};
use hemo_solver_1d::{
    CellState, Tube,
    coupling::JunctionModel,
    network::{Network, NetworkNode, NetworkOptions, NetworkSegment},
};

fn tube(area: f64, stiffness: f64) -> Tube {
    Tube::new(
        Length::new::<meter>(0.005),
        Area::new::<square_meter>(area),
        Pressure::new::<pascal>(0.3),
        Pressure::new::<pascal>(stiffness),
        MassDensity::new::<kilogram_per_cubic_meter>(1060.),
        DynamicViscosity::new::<pascal_second>(0.004),
    )
    .unwrap()
}
fn heterogeneous(reverse: bool) -> (Circulation, [Tube; 2]) {
    let tubes = [tube(9e-6, 100.), tube(2.7e-6, 65.)];
    let segments = tubes
        .iter()
        .enumerate()
        .map(|(i, t)| {
            let (start, end) = if reverse { (i + 1, i) } else { (i, i + 1) };
            let cells = vec![
                CellState {
                    area: t.reference_area(),
                    flow: VolumeRate::new::<cubic_meter_per_second>(0.)
                };
                8
            ];
            NetworkSegment::new((10 + i) as u32, start, end, *t, cells).unwrap()
        })
        .collect();
    let network = Network::new(
        segments,
        vec![
            NetworkNode::External,
            NetworkNode::Junction(JunctionModel::StaticPressure),
            NetworkNode::External,
        ],
        NetworkOptions::default(),
    )
    .unwrap();
    let caps = [3.5e-7, 7.5e-7];
    let compartments = caps.map(|c| Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(1e-4),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(c).unwrap(),
            reference_pressure: Pressure::new::<pascal>(0.),
        },
    });
    let resistor = Resistance::from_si(5e6).unwrap();
    let model = ClosedLoop::new(
        compartments.to_vec(),
        vec![Connection {
            from: 0,
            to: 1,
            forward_resistance: resistor,
            reverse_resistance: resistor,
        }],
    )
    .unwrap();
    let ports = [0, 2]
        .into_iter()
        .enumerate()
        .map(|(compartment, node)| PortConnection {
            network_node: node,
            compartment,
            vessel_to_compartment: Resistance::from_si(1e6).unwrap(),
            compartment_to_vessel: Resistance::from_si(1e6).unwrap(),
        })
        .collect();
    let volumes = [
        Volume::new::<cubic_meter>(1e-4 + caps[0] * 0.069),
        Volume::new::<cubic_meter>(1e-4 + caps[1] * 0.531),
    ];
    (
        Circulation::new(
            network,
            model,
            &volumes,
            ports,
            CirculationOptions {
                maximum_step: Time::new::<second>(0.0005),
                ..Default::default()
            },
        )
        .unwrap(),
        tubes,
    )
}
fn kinetic(t: Tube, p: f64, q: f64) -> f64 {
    let area = t
        .area_at_pressure(Pressure::new::<pascal>(p))
        .unwrap()
        .value;
    0.5 * t.density().value * q * q * q / (area * area)
}
fn close(a: f64, b: f64, tol: f64) {
    assert!((a - b).abs() < tol, "{a} != {b}, tolerance {tol}");
}

#[test]
fn heterogeneous_port_stage_flux_matches_independent_single_step() {
    for reverse in [false, true] {
        for cavity_pressure in [0.1, 0.6] {
            let model = fixture::model();
            let (circulation, tubes) = heterogeneous(reverse);
            let old = model
                .initialize(circulation, cavity_pressure, || false)
                .unwrap();
            let init = old.circulation().pressures().unwrap();
            let old_volumes = old.circulation().volumes_m3();
            let ports = old.circulation().port_states().unwrap();
            let (bracket, dt) = if cavity_pressure < 0.3 {
                ([0., 0.5], 0.0005)
            } else {
                ([0.4, 0.7], 0.0005)
            };
            let trial = model
                .trial_with_stage_energy(
                    &old,
                    dt,
                    bracket,
                    StepOptions::default(),
                    WorkBudget::default(),
                    || false,
                )
                .unwrap();
            assert_eq!(trial.report().network.steps, 1);
            let final_volumes = trial.circulation().volumes_m3();
            let source = trial.report().circulation_source_m3 / dt;
            let p = [init[0].value, init[1].value];
            let q1 = [
                ports
                    .iter()
                    .find(|x| x.compartment == 0)
                    .unwrap()
                    .outward_flow
                    .value,
                ports
                    .iter()
                    .find(|x| x.compartment == 1)
                    .unwrap()
                    .outward_flow
                    .value,
            ];
            let r = (p[0] - p[1]) / 5e6;
            let f1 = [-r + q1[0], r + q1[1] + source];
            let predict = [p[0] + dt * f1[0] / 3.5e-7, p[1] + dt * f1[1] / 7.5e-7];
            let r2 = (predict[0] - predict[1]) / 5e6;
            let q2 = [
                2. * (final_volumes[0] - old_volumes[0]) / dt - f1[0] + r2,
                2. * (final_volumes[1] - old_volumes[1]) / dt - f1[1] - r2 - source,
            ];
            let mut expected = 0.;
            let mut wrong = 0.;
            for i in 0..2 {
                let p1 = ports
                    .iter()
                    .find(|x| x.compartment == i)
                    .unwrap()
                    .vessel_pressure
                    .value;
                let p2 = predict[i] + 1e6 * q2[i];
                expected +=
                    0.5 * dt * (kinetic(tubes[i], p1, q1[i]) + kinetic(tubes[i], p2, q2[i]));
                wrong += 0.5 * dt * (kinetic(tubes[0], p1, q1[i]) + kinetic(tubes[0], p2, q2[i]));
            }
            let e = trial.report().stage_energy.unwrap();
            close(e.vessel_kinetic_work_out_j, expected, 2e-21);
            close(
                e.vessel_total_work_out_j,
                e.vessel_pressure_work_out_j + expected,
                2e-21,
            );
            assert!(
                (expected - wrong).abs() > 1e-23,
                "heterogeneous tube check must distinguish a wrong binding"
            );
            assert!(
                q1[0] > 0. && q1[1] < 0.,
                "both port-flow directions should occur"
            );
        }
    }
}

#[test]
fn junction_work_is_not_silently_discarded() {
    let model = fixture::model();
    let (circulation, _) = heterogeneous(false);
    let mut state = model.initialize(circulation, 0.1, || false).unwrap();
    let mut internal_kinetic = 0.;
    for _ in 0..24 {
        let trial = model
            .trial_with_stage_energy(
                &state,
                0.0025,
                [0., 0.5],
                StepOptions::default(),
                WorkBudget::default(),
                || false,
            )
            .unwrap();
        let stage = trial.report().stage_energy.unwrap();
        let vessel = trial.report().network.vessel_energy.unwrap();
        close(
            vessel.boundary_pressure_work_out_j,
            stage.vessel_pressure_work_out_j,
            1e-16,
        );
        internal_kinetic += vessel.boundary_kinetic_work_out_j - stage.vessel_kinetic_work_out_j;
        state = trial.commit();
    }
    assert!(
        internal_kinetic.abs() > 1e-22,
        "junction kinetic work was not resolved: {internal_kinetic}"
    );
}
