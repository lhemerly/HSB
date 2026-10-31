#[allow(dead_code)]
#[path = "../../hemo-lifecycle/tests/common/mod.rs"]
mod common;

use hemo_core::{Time, uom::si::time::second};
use hemo_service::{
    cardiac::ClosedCirculationInput,
    configuration::{describe, parse},
};
use hemo_twin_state::{
    SimulationRequest,
    assembly::{BoundaryConditions, NetworkConfiguration},
};
use serde_json::{Value, json};

fn closed() -> NetworkConfiguration {
    let mut config = common::twin().configuration().clone();
    let input: ClosedCirculationInput =
        serde_json::from_str(include_str!("fixtures/closed-circuit.json")).unwrap();
    let (circuit, inlet, outlet) = input.convert(Time::new::<second>(0.8)).unwrap();
    let ports = config
        .boundaries
        .entries()
        .keys()
        .enumerate()
        .map(|(i, &p)| (p, if i == 0 { inlet } else { outlet }))
        .collect();
    config.boundaries = BoundaryConditions::closed_circulation(circuit, ports).unwrap();
    config
}

fn parse_value(v: &Value) -> hemo_core::Result<NetworkConfiguration> {
    parse(&serde_json::to_vec(v).unwrap())
}

#[test]
fn exported_open_and_closed_configurations_round_trip_exactly() {
    for config in [common::twin().configuration().clone(), closed()] {
        let value = describe(&config).unwrap();
        assert_eq!(describe(&parse_value(&value).unwrap()).unwrap(), value);
    }
    let mut open = common::twin().configuration().clone();
    let entries = open
        .boundaries
        .entries()
        .iter()
        .enumerate()
        .map(|(i, (&port, _))| {
            let changed = if i == 0 {
                hemo_twin_state::assembly::TerminalCondition::Pressure(
                    hemo_core::waveform::Waveform::new(
                        vec![0.0, 1.0],
                        vec![10000.0, 10000.0],
                        true,
                    )
                    .unwrap(),
                )
            } else {
                hemo_twin_state::assembly::TerminalCondition::Transmissive
            };
            (port, changed)
        })
        .collect();
    open.boundaries = BoundaryConditions::new(entries).unwrap();
    let value = describe(&open).unwrap();
    assert_eq!(describe(&parse_value(&value).unwrap()).unwrap(), value);
}

#[test]
fn restored_configuration_runs_the_same_open_and_closed_models() {
    for config in [common::twin().configuration().clone(), closed()] {
        let mut original = common::twin();
        let mut restored = common::twin();
        let saved = describe(&config).unwrap();
        original.reconfigure(config).unwrap();
        restored.reconfigure(parse_value(&saved).unwrap()).unwrap();
        let request = SimulationRequest {
            duration: Time::new::<second>(0.01),
            sample_interval: Time::new::<second>(0.002),
        };
        let job = original.prepare_simulation().unwrap().execute(request);
        let a = original.commit_simulation(job).unwrap();
        let job = restored.prepare_simulation().unwrap().execute(request);
        let b = restored.commit_simulation(job).unwrap();
        assert_eq!(a.frames.len(), b.frames.len());
        for (a, b) in a.frames.iter().zip(&b.frames) {
            assert_eq!(a.time_seconds, b.time_seconds);
            assert_eq!(a.branches.len(), b.branches.len());
            for (a, b) in a.branches.iter().zip(&b.branches) {
                assert_eq!(a.inlet_pressure.value, b.inlet_pressure.value);
                assert_eq!(a.outlet_flow.value, b.outlet_flow.value);
            }
            if let (Some(a), Some(b)) = (&a.circuit, &b.circuit) {
                assert_eq!(
                    a.volumes.iter().map(|v| v.value).collect::<Vec<_>>(),
                    b.volumes.iter().map(|v| v.value).collect::<Vec<_>>()
                );
            } else {
                assert!(a.circuit.is_none() && b.circuit.is_none());
            }
        }
    }
}

#[test]
fn malformed_or_incompatible_records_fail_without_partial_interpretation() {
    let open = describe(common::twin().configuration()).unwrap();
    let circuit = describe(&closed()).unwrap();
    let mut invalid = open.clone();
    invalid["version"] = json!(2);
    assert!(parse_value(&invalid).is_err());
    let mut invalid = open.clone();
    invalid["unknown"] = json!(true);
    assert!(parse_value(&invalid).is_err());
    let mut invalid = open.clone();
    invalid["assembly"]["network"]["cfl"] = json!(1.0);
    assert!(parse_value(&invalid).is_err());
    let mut invalid = open.clone();
    invalid["boundaries"][1] = invalid["boundaries"][0].clone();
    assert!(parse_value(&invalid).is_err());
    let mut invalid = open.clone();
    invalid["boundaries"][0]["condition"]["times_seconds"] = json!([0.0, 0.0]);
    assert!(parse_value(&invalid).is_err());
    let mut invalid = circuit.clone();
    invalid["circuit"]["initial_volumes_m3"] = json!([0.0001]);
    assert!(parse_value(&invalid).is_err());
    let mut invalid = circuit.clone();
    invalid["boundaries"][0]["condition"]["compartment"] = json!(999);
    assert!(parse_value(&invalid).is_err());
    let mut invalid = circuit.clone();
    invalid["boundaries"][0]["condition"] = json!({"kind":"closed"});
    invalid["boundaries"][1]["condition"] = json!({"kind":"transmissive"});
    assert!(parse_value(&invalid).is_err());
    assert!(parse(&vec![b' '; 16_000_001]).is_err());
    let mut invalid = open;
    invalid["boundaries"][0]["branch_id"] = json!(u32::MAX);
    let config = parse_value(&invalid).unwrap();
    let mut twin = common::twin();
    let generation = twin.generation();
    assert!(twin.reconfigure(config).is_err());
    assert_eq!(twin.generation(), generation);
}

#[test]
fn imported_limits_cannot_exceed_target_or_change_circulation_mode() {
    let base = common::twin().configuration().clone();
    let mut enlarged = base.clone();
    enlarged.assembly.network.maximum_cells += 1;
    assert!(hemo_service::configuration::check_limits(&base, &enlarged).is_err());
    assert!(hemo_service::configuration::check_limits(&base, &closed()).is_err());
    let base = closed();
    let mut enlarged = base.clone();
    let mut circuit = enlarged.boundaries.circuit().unwrap().clone();
    circuit.options.maximum_steps += 1;
    circuit.options.maximum_attempts += 1;
    let ports = enlarged
        .boundaries
        .entries()
        .iter()
        .map(|(&p, c)| match c {
            hemo_twin_state::assembly::TerminalCondition::Circuit(c) => (p, *c),
            _ => unreachable!(),
        })
        .collect();
    enlarged.boundaries = BoundaryConditions::closed_circulation(circuit, ports).unwrap();
    assert!(hemo_service::configuration::check_limits(&base, &enlarged).is_err());
}
