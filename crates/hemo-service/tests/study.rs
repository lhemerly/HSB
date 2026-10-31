#[allow(dead_code)]
#[path = "../../hemo-lifecycle/tests/common/mod.rs"]
mod common;
use hemo_service::study::{ScenarioSpec, build_scenarios};
use hemo_twin_state::assembly::TerminalCondition;
use serde_json::json;

#[test]
fn study_specs_apply_explicit_factors_without_mutating_source() {
    let twin = common::twin();
    let base = twin.configuration();
    let spec: ScenarioSpec = serde_json::from_value(json!({"name":"changed", "flow_factor":1.5, "rcr_resistance_factor":2.0, "rcr_compliance_factor":0.5, "venous_pressure_offset_pa":50.0, "capacitor_pressure_offset_pa":100.0, "reference_pressure_offset_pa":200.0, "density_factor":1.1, "viscosity_factor":0.8})).unwrap();
    let changed = build_scenarios(vec![spec], base)
        .unwrap()
        .remove(0)
        .configuration;
    assert_eq!(
        changed.assembly.reference_pressure.value,
        base.assembly.reference_pressure.value + 200.0
    );
    assert_eq!(
        changed.assembly.density.value,
        base.assembly.density.value * 1.1
    );
    assert_eq!(
        changed.assembly.viscosity.value,
        base.assembly.viscosity.value * 0.8
    );
    for (port, original) in base.boundaries.entries() {
        match (original, &changed.boundaries.entries()[port]) {
            (TerminalCondition::Flow(a), TerminalCondition::Flow(b)) => {
                assert_eq!(a.times_seconds(), b.times_seconds());
                assert_eq!(a.is_periodic(), b.is_periodic());
                for (x, y) in a.values_si().iter().zip(b.values_si()) {
                    assert_eq!(x * 1.5, *y);
                }
            }
            (
                TerminalCondition::Rcr {
                    parameters: a,
                    initial_capacitor_pressure: ap,
                },
                TerminalCondition::Rcr {
                    parameters: b,
                    initial_capacitor_pressure: bp,
                },
            ) => {
                assert_eq!(a.proximal.si() * 2.0, b.proximal.si());
                assert_eq!(a.distal.si() * 2.0, b.distal.si());
                assert_eq!(a.compliance.si() * 0.5, b.compliance.si());
                assert_eq!(a.venous_pressure.value + 50.0, b.venous_pressure.value);
                assert_eq!(ap.value + 100.0, bp.value);
            }
            _ => panic!("boundary kind changed"),
        }
    }
    assert_eq!(
        twin.configuration().assembly.reference_pressure.value,
        base.assembly.reference_pressure.value
    );
}

#[test]
fn study_specs_reject_invalid_names_factors_and_unapplied_changes() {
    let twin = common::twin();
    let base = twin.configuration();
    let spec = |v| serde_json::from_value::<ScenarioSpec>(v).unwrap();
    assert!(build_scenarios(vec![], base).is_err());
    assert!(
        build_scenarios(
            vec![spec(json!({"name":"same"})), spec(json!({"name":"same"}))],
            base
        )
        .is_err()
    );
    assert!(build_scenarios(vec![spec(json!({"name":"has space"}))], base).is_err());
    assert!(build_scenarios(vec![spec(json!({"name":"bad", "flow_factor":0.0}))], base).is_err());
    assert!(
        build_scenarios(
            vec![spec(
                json!({"name":"bad", "reference_pressure_offset_pa":100001.0})
            )],
            base
        )
        .is_err()
    );
    let mut nan = spec(json!({"name":"bad"}));
    nan.viscosity_factor = f64::NAN;
    assert!(build_scenarios(vec![nan], base).is_err());
    let mut no_rcr = base.clone();
    no_rcr.boundaries = hemo_twin_state::assembly::BoundaryConditions::new(
        base.boundaries
            .entries()
            .iter()
            .map(|(&p, c)| {
                (
                    p,
                    if matches!(c, TerminalCondition::Rcr { .. }) {
                        TerminalCondition::Closed
                    } else {
                        c.clone()
                    },
                )
            })
            .collect(),
    )
    .unwrap();
    assert!(
        build_scenarios(
            vec![spec(json!({"name":"bad", "rcr_resistance_factor":2.0}))],
            &no_rcr
        )
        .is_err()
    );
    assert!(serde_json::from_value::<ScenarioSpec>(json!({"name":"bad", "unknown":1})).is_err());
}
