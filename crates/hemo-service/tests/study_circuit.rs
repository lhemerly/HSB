#[allow(dead_code)]
#[path = "../../hemo-lifecycle/tests/common/mod.rs"]
mod common;

use hemo_core::{Time, uom::si::time::second};
use hemo_service::{
    cardiac::ClosedCirculationInput,
    study::{ScenarioSpec, build_scenarios},
};
use hemo_solver_0d::circuit::PressureLaw;
use hemo_twin_state::assembly::{BoundaryConditions, NetworkConfiguration, TerminalCondition};
use serde_json::json;

fn closed() -> NetworkConfiguration {
    let mut base = common::twin().configuration().clone();
    let input: ClosedCirculationInput =
        serde_json::from_str(include_str!("fixtures/closed-circuit.json")).unwrap();
    let (circuit, inlet, outlet) = input.convert(Time::new::<second>(0.8)).unwrap();
    let ports = base
        .boundaries
        .entries()
        .keys()
        .enumerate()
        .map(|(i, &port)| (port, if i == 0 { inlet } else { outlet }))
        .collect();
    base.boundaries = BoundaryConditions::closed_circulation(circuit, ports).unwrap();
    base
}

#[test]
fn study_scales_asymmetric_chamber_without_changing_its_timing() {
    let mut record = hemo_service::configuration::describe(&closed()).unwrap();
    let compartments = record["circuit"]["compartments"].as_array_mut().unwrap();
    let chamber = compartments
        .iter_mut()
        .find(|c| c["pressure_law"]["kind"] == "chamber")
        .unwrap();
    let old = &chamber["pressure_law"];
    chamber["pressure_law"] = json!({"kind":"asymmetric_chamber",
        "minimum_elastance_pa_per_m3":old["minimum_elastance_pa_per_m3"],
        "maximum_elastance_pa_per_m3":old["maximum_elastance_pa_per_m3"],
        "period_seconds":0.8,"start_seconds":0.08,"contraction_seconds":0.12,"relaxation_seconds":0.28});
    let base = hemo_service::configuration::parse(&serde_json::to_vec(&record).unwrap()).unwrap();
    let spec: ScenarioSpec =
        serde_json::from_value(json!({"name":"changed", "circuit_elastance_factor":1.2})).unwrap();
    let changed = build_scenarios(vec![spec], &base)
        .unwrap()
        .remove(0)
        .configuration;
    let changed = hemo_service::configuration::describe(&changed).unwrap();
    let before = record["circuit"]["compartments"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["pressure_law"]["kind"] == "asymmetric_chamber")
        .unwrap();
    let after = changed["circuit"]["compartments"]
        .as_array()
        .unwrap()
        .iter()
        .find(|c| c["pressure_law"]["kind"] == "asymmetric_chamber")
        .unwrap();
    let before = &before["pressure_law"];
    let after = &after["pressure_law"];
    assert_eq!(
        after["minimum_elastance_pa_per_m3"].as_f64().unwrap(),
        before["minimum_elastance_pa_per_m3"].as_f64().unwrap() * 1.2
    );
    assert_eq!(
        after["maximum_elastance_pa_per_m3"].as_f64().unwrap(),
        before["maximum_elastance_pa_per_m3"].as_f64().unwrap() * 1.2
    );
    for key in [
        "period_seconds",
        "start_seconds",
        "contraction_seconds",
        "relaxation_seconds",
    ] {
        assert_eq!(after[key], before[key]);
    }
}

#[test]
fn closed_assumptions_scale_requested_quantities_without_mutating_source() {
    let base = closed();
    let original_volumes: Vec<_> = base
        .boundaries
        .circuit()
        .unwrap()
        .initial_volumes
        .iter()
        .map(|v| v.value)
        .collect();
    let spec: ScenarioSpec = serde_json::from_value(json!({"name":"changed", "circuit_initial_volume_factor":1.1, "circuit_resistance_factor":2.0, "circuit_compliance_factor":0.5, "circuit_elastance_factor":1.2})).unwrap();
    let changed = build_scenarios(vec![spec], &base)
        .unwrap()
        .remove(0)
        .configuration;
    let before = base.boundaries.circuit().unwrap();
    let after = changed.boundaries.circuit().unwrap();
    let record = hemo_service::configuration::describe(&changed).unwrap();
    assert_eq!(
        record["circuit"]["compartments"].as_array().unwrap().len(),
        after.model.compartments().len()
    );
    assert_eq!(
        record["circuit"]["connections"][0]["forward_resistance_pa_s_per_m3"],
        after.model.connections()[0].forward_resistance.si()
    );
    assert_eq!(
        record["circuit"]["initial_volumes_m3"][0],
        after.initial_volumes[0].value
    );
    for (a, b) in before.initial_volumes.iter().zip(&after.initial_volumes) {
        assert_eq!(b.value, a.value * 1.1);
    }
    for (a, b) in before
        .model
        .connections()
        .iter()
        .zip(after.model.connections())
    {
        assert_eq!(b.forward_resistance.si(), a.forward_resistance.si() * 2.0);
        assert_eq!(b.reverse_resistance.si(), a.reverse_resistance.si() * 2.0);
        assert_eq!((a.from, a.to), (b.from, b.to));
    }
    for (a, b) in before
        .model
        .compartments()
        .iter()
        .zip(after.model.compartments())
    {
        assert_eq!(a.unstressed_volume.value, b.unstressed_volume.value);
        match (a.pressure_law, b.pressure_law) {
            (
                PressureLaw::Vascular {
                    compliance: ac,
                    reference_pressure: ap,
                },
                PressureLaw::Vascular {
                    compliance: bc,
                    reference_pressure: bp,
                },
            ) => {
                assert_eq!(bc.si(), ac.si() * 0.5);
                assert_eq!(bp.value, ap.value);
            }
            (PressureLaw::Chamber { elastance: a }, PressureLaw::Chamber { elastance: b }) => {
                assert_eq!(b.minimum_pa_per_m3, a.minimum_pa_per_m3 * 1.2);
                assert_eq!(b.maximum_pa_per_m3, a.maximum_pa_per_m3 * 1.2);
                assert_eq!(b.period.value, a.period.value);
            }
            _ => panic!("compartment law changed"),
        }
    }
    for (port, condition) in base.boundaries.entries() {
        match (condition, &changed.boundaries.entries()[port]) {
            (TerminalCondition::Circuit(a), TerminalCondition::Circuit(b)) => {
                assert_eq!(a.compartment, b.compartment);
                assert_eq!(a.vessel_to_compartment.si(), b.vessel_to_compartment.si());
                assert_eq!(a.compartment_to_vessel.si(), b.compartment_to_vessel.si());
            }
            _ => panic!("boundary changed"),
        }
    }
    assert_eq!(
        base.boundaries
            .circuit()
            .unwrap()
            .initial_volumes
            .iter()
            .map(|v| v.value)
            .collect::<Vec<_>>(),
        original_volumes
    );
}

#[test]
fn circuit_factors_reject_wrong_models_invalid_values_and_missing_targets() {
    let open = common::twin().configuration().clone();
    for field in [
        "circuit_initial_volume_factor",
        "circuit_resistance_factor",
        "circuit_compliance_factor",
        "circuit_elastance_factor",
    ] {
        let mut value = json!({"name":"bad"});
        value[field] = json!(1.1);
        let spec: ScenarioSpec = serde_json::from_value(value).unwrap();
        assert!(build_scenarios(vec![spec], &open).is_err());
    }
    let base = closed();
    let mut invalid: ScenarioSpec =
        serde_json::from_value(json!({"name":"bad", "circuit_initial_volume_factor":0.01}))
            .unwrap();
    assert!(build_scenarios(vec![invalid.clone()], &base).is_err());
    invalid.circuit_initial_volume_factor = f64::NAN;
    assert!(build_scenarios(vec![invalid], &base).is_err());
    let mut modified = base.clone();
    let mut circuit = base.boundaries.circuit().unwrap().clone();
    let mut compartments = circuit.model.compartments().to_vec();
    compartments[1].pressure_law = compartments[0].pressure_law;
    circuit.model =
        hemo_solver_0d::circuit::ClosedLoop::new_components(compartments, vec![]).unwrap();
    let ports = base
        .boundaries
        .entries()
        .iter()
        .map(|(&p, c)| match c {
            TerminalCondition::Circuit(v) => (p, *v),
            _ => unreachable!(),
        })
        .collect();
    modified.boundaries = BoundaryConditions::closed_circulation(circuit, ports).unwrap();
    for field in ["circuit_resistance_factor", "circuit_compliance_factor"] {
        let mut value = json!({"name":"missing"});
        value[field] = json!(1.1);
        let spec: ScenarioSpec = serde_json::from_value(value).unwrap();
        assert!(build_scenarios(vec![spec], &modified).is_err());
    }
    let mut circuit = base.boundaries.circuit().unwrap().clone();
    let mut compartments = circuit.model.compartments().to_vec();
    compartments[0].pressure_law = compartments[1].pressure_law;
    circuit.model = hemo_solver_0d::circuit::ClosedLoop::new_components(
        compartments,
        circuit.model.connections().to_vec(),
    )
    .unwrap();
    let ports = base
        .boundaries
        .entries()
        .iter()
        .map(|(&p, c)| match c {
            TerminalCondition::Circuit(v) => (p, *v),
            _ => unreachable!(),
        })
        .collect();
    modified.boundaries = BoundaryConditions::closed_circulation(circuit, ports).unwrap();
    let missing: ScenarioSpec =
        serde_json::from_value(json!({"name":"missing", "circuit_elastance_factor":1.1})).unwrap();
    assert!(build_scenarios(vec![missing], &modified).is_err());
}

#[test]
fn closed_assumptions_preserve_sealed_ports_and_reject_invalid_initial_state() {
    use hemo_solver_1d::coupling::VesselEnd;
    use hemo_twin_state::assembly::BranchPort;
    let mut base = closed();
    let sealed = BranchPort {
        branch_id: u32::MAX,
        end: VesselEnd::End,
    };
    base.boundaries = base.boundaries.with_closed_ports(vec![sealed]).unwrap();
    let spec = || {
        serde_json::from_value::<ScenarioSpec>(
            json!({"name":"changed", "circuit_initial_volume_factor":1.1}),
        )
        .unwrap()
    };
    let result = build_scenarios(vec![spec()], &base).unwrap().remove(0);
    assert!(matches!(
        result.configuration.boundaries.entries()[&sealed],
        TerminalCondition::Closed
    ));
    let mut circuit = base.boundaries.circuit().unwrap().clone();
    circuit.initial_volumes.pop();
    let ports = base
        .boundaries
        .entries()
        .iter()
        .filter_map(|(&p, c)| match c {
            TerminalCondition::Circuit(v) => Some((p, *v)),
            _ => None,
        })
        .collect();
    base.boundaries = BoundaryConditions::closed_circulation(circuit, ports)
        .unwrap()
        .with_closed_ports(vec![sealed])
        .unwrap();
    assert!(build_scenarios(vec![spec()], &base).is_err());
}
