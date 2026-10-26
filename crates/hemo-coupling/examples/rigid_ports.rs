//! Synthetic four-chamber/1D loop with a separately supplied rigid port map.
//! The port map is an explicit resistor fixture, not a 3D flow solver.
#[path = "../tests/common/mod.rs"]
mod common;
use hemo_core::uom::si::{time::second, volume::cubic_meter, volume_rate::cubic_meter_per_second};
use hemo_core::{Result, Time, Volume, VolumeRate};
use hemo_coupling::{CircuitBoundary, PortConnection, multiport::*};
use hemo_solver_1d::{
    dynamics::BoundaryDynamics,
    network::{AdvanceBudget, Network, NetworkNode, NetworkSegment},
};
use serde_json::{Value, json};

#[derive(Clone)]
struct Resistor {
    resistance_pa_s_m3: f64,
}
impl RigidPressureFlow for Resistor {
    fn outward_flows(
        &self,
        _: Time,
        ports: &[DomainPressure],
        control: &dyn Fn() -> Result<()>,
    ) -> Result<Vec<DomainFlow>> {
        control()?;
        if ports.len() != 2 || ports[0].port != 101 || ports[1].port != 202 {
            return Err(hemo_core::Error::InvalidInput(
                "fixture domain port identities",
            ));
        }
        let q = match (ports[0].pressure, ports[1].pressure) {
            (Some(a), Some(b)) => (a.value - b.value) / self.resistance_pa_s_m3,
            _ => 0.,
        };
        Ok(vec![
            DomainFlow {
                port: 101,
                outward_flow: VolumeRate::new::<cubic_meter_per_second>(-q),
            },
            DomainFlow {
                port: 202,
                outward_flow: VolumeRate::new::<cubic_meter_per_second>(q),
            },
        ])
    }
}
type Coupled = RigidDomainBoundary<CircuitBoundary, Resistor>;
fn create(resistance: f64, step: f64) -> Result<(Network, Coupled)> {
    let heart = common::heart(step, 16);
    let vessel = heart.network().segments()[0].vessel();
    let state = vessel.cells().collect::<Vec<_>>();
    let network = Network::new(
        vec![
            NetworkSegment::new(7, 0, 1, vessel.tube(), state.clone())?,
            NetworkSegment::new(8, 2, 3, vessel.tube(), state)?,
        ],
        vec![NetworkNode::External; 4],
        Default::default(),
    )?;
    let initial = heart
        .volumes_m3()
        .iter()
        .copied()
        .map(Volume::new::<cubic_meter>)
        .collect::<Vec<_>>();
    let boundary = CircuitBoundary::new(
        &network,
        heart.circuit().clone(),
        &initial,
        vec![
            PortConnection {
                network_node: 0,
                compartment: 0,
                vessel_to_compartment: common::resistance(100.),
                compartment_to_vessel: common::resistance(0.01),
            },
            PortConnection {
                network_node: 3,
                compartment: 1,
                vessel_to_compartment: common::resistance(0.01),
                compartment_to_vessel: common::resistance(0.01),
            },
        ],
        Time::new::<second>(step),
    )?;
    let domain = RigidDomainBoundary::new(
        boundary,
        Resistor {
            resistance_pa_s_m3: common::resistance(resistance).si(),
        },
        vec![
            DomainConnection {
                network_node: 1,
                domain_port: 101,
            },
            DomainConnection {
                network_node: 2,
                domain_port: 202,
            },
        ],
        Default::default(),
        Time::new::<second>(step),
    )?;
    Ok((network, domain))
}
fn budget() -> AdvanceBudget {
    AdvanceBudget {
        maximum_steps: 1_000_000,
        maximum_attempts: 2_000_000,
    }
}
fn sample(network: &Network, boundary: &Coupled) -> Result<Value> {
    let faces = network.boundary_states_coupled(boundary, || Ok(()))?;
    let mut ports = Vec::new();
    for (segment, face) in network.segments().iter().zip(faces) {
        for (node, state, sign) in [
            (segment.start_node(), face.start, -1.),
            (segment.end_node(), face.end, 1.),
        ] {
            ports.push(json!({"network_node":node,"pressure_pa":segment.vessel().tube().pressure(state.area)?.value,
                "area_m2":state.area.value,"outward_flow_m3_s":sign*state.flow.value}));
        }
    }
    let compartments = boundary
        .outer()
        .model()
        .pressures_pa(network.time_seconds(), boundary.state())?;
    Ok(json!({"time_seconds":network.time_seconds(),"ports":ports,
        "compartment_volumes_m3":boundary.state(),"compartment_pressures_pa":compartments,
        "segments":network.segments().iter().map(|s| json!({"id":s.id(),"length_m":s.vessel().tube().length().value,
            "cells_area_m2_flow_m3_s":s.vessel().cells().map(|c| [c.area.value,c.flow.value]).collect::<Vec<_>>()})).collect::<Vec<_>>(),
        "vessel_volume_m3":network.vessel_volume().value,
        "total_volume_m3":network.vessel_volume().value+boundary.state().iter().sum::<f64>()}))
}
fn run(resistance: f64) -> Result<Value> {
    let (mut network, mut boundary) = create(resistance, 0.001)?;
    let initial = network.vessel_volume().value + boundary.state().iter().sum::<f64>();
    let warm = network.advance_coupled_bounded(
        Time::new::<second>(3.2),
        &mut boundary,
        || Ok(()),
        budget(),
    )?;
    let mut samples = vec![sample(&network, &boundary)?];
    let mut reports = Vec::new();
    for _ in 0..80 {
        let before = boundary.state().iter().sum::<f64>();
        let r = network.advance_coupled_bounded(
            Time::new::<second>(0.01),
            &mut boundary,
            || Ok(()),
            budget(),
        )?;
        reports.push(json!({"steps":r.steps,"attempts":r.attempts,"network_external_volume_in_m3":r.external_volume_in.value,
            "network_volume_balance_error_m3":r.volume_balance_error.value,
            "circuit_volume_change_m3":boundary.state().iter().sum::<f64>()-before}));
        samples.push(sample(&network, &boundary)?);
    }
    Ok(
        json!({"domain_resistance_pa_s_m3":boundary.model().resistance_pa_s_m3,"initial_total_volume_m3":initial,
        "warmup_seconds":3.2,"warmup_steps":warm.steps,"warmup_attempts":warm.attempts,"samples":samples,"reports":reports}),
    )
}
fn main() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let mut refinement = Vec::new();
    for step in [0.0002, 0.0001, 0.00005, 0.000025] {
        let (mut network, mut boundary) = create(0.2, step)?;
        let advance = network.advance_coupled_bounded(
            Time::new::<second>(0.1),
            &mut boundary,
            || Ok(()),
            budget(),
        )?;
        refinement.push(json!({"maximum_step_seconds":step,"steps":advance.steps,"attempts":advance.attempts,"sample":sample(&network,&boundary)?}));
    }
    let record = json!({"schema":"hemo-rigid-multiport-workflow-v1","data_kind":"synthetic_resistor_fixture",
        "domain_is_3d_solver":false,"external_publication":false,"pressure_convention":"static SI pressure at physical faces",
        "domain_port_ids":[101,202],"domain_network_nodes":[1,2],"circuit_network_nodes":[0,3],
        "circuit_compartments":[0,1],"circuit_resistances_pa_s_m3":[[common::resistance(100.).si(),common::resistance(0.01).si()],[common::resistance(0.01).si(),common::resistance(0.01).si()]],
        "cases":[run(0.01)?,run(0.5)?],"time_refinement":refinement,
        "limits":{"maximum_ports":32,"maximum_iterations":32,"maximum_evaluations":2048,"pressure_tolerance_pa":1e-6,"flow_tolerance_m3_s":1e-14},
        "limitations":["No patient calibration, trained pressure model, volume fields or clinical validation.",
            "The supplied map has zero storage and no accepted-step history; no compliant or stateful 3D time integrator is implemented.",
            "Existing MacCormack/Heun stages with algebraic multiport matching, not a globally implicit 3D Navier-Stokes solve.",
            "Static-pressure/flow matching does not establish complete interface energy conservation."]});
    println!("{}", serde_json::to_string_pretty(&record)?);
    Ok(())
}
