use hemo_intervene::revision::Intervention;
use hemo_service::inputs::{BypassInput, InterventionBatch};
use serde_json::{Value, json};

fn fixture() -> Value {
    serde_json::from_str(include_str!("fixtures/bypass-parameters.json")).unwrap()
}

#[test]
fn bypass_parameters_use_explicit_millimetres_and_effective_wall() {
    let mut input = fixture();
    input["control_points_mm"][0][1] = json!(-4.0);
    let batch: InterventionBatch = serde_json::from_value(
        json!({"interventions":[{"kind":"bypass_graft","parameters":input}]}),
    )
    .unwrap();
    let Intervention::BypassGraft {
        plan,
        effective_wall,
    } = batch
        .interventions
        .into_iter()
        .next()
        .unwrap()
        .convert()
        .unwrap()
    else {
        panic!("wrong intervention")
    };
    assert_eq!(plan.proximal.branch_id, 0);
    assert_eq!(plan.proximal.normalized_s, 0.25);
    assert_eq!(plan.distal.normalized_s, 0.75);
    assert_eq!(
        plan.control_points_m[0],
        hemo_geom::Point3::new(0.012, -0.004, 0.01)
    );
    assert_eq!(
        plan.control_points_m[1],
        hemo_geom::Point3::new(0.012, 0.0, 0.03)
    );
    assert_eq!(plan.lumen_radius.value, 0.0005);
    assert_eq!(effective_wall.young_modulus().value, 600000.0);
    assert_eq!(effective_wall.thickness().value, 0.0002);
    assert_eq!(effective_wall.poisson_ratio(), 0.5);
}

#[test]
fn bypass_rejects_missing_unknown_malformed_and_invalid_parameters() {
    for field in fixture().as_object().unwrap().keys() {
        let mut input = fixture();
        input.as_object_mut().unwrap().remove(field);
        assert!(serde_json::from_value::<BypassInput>(input).is_err());
    }
    for path in ["", "/proximal", "/distal", "/effective_wall"] {
        let mut input = fixture();
        input.pointer_mut(path).unwrap()["patient_name"] = json!("SECRET-SENTINEL");
        assert!(serde_json::from_value::<BypassInput>(input).is_err());
    }
    for controls in [
        json!([[1, 2, 3]]),
        json!([[1, 2], [3, 4]]),
        json!([[1, 2, 3], [4, 5, 6], [7, 8, 9]]),
    ] {
        let mut input = fixture();
        input["control_points_mm"] = controls;
        assert!(serde_json::from_value::<BypassInput>(input).is_err());
    }
    for (path, value) in [
        ("/lumen_radius_mm", 0.0),
        ("/lumen_radius_mm", -1.0),
        ("/proximal/normalized_s", -0.01),
        ("/distal/normalized_s", 1.01),
        ("/control_points_mm/0/0", 1e10),
        ("/effective_wall/thickness_mm", -1.0),
        ("/effective_wall/young_modulus_pa", 0.0),
        ("/effective_wall/poisson_ratio", 0.6),
    ] {
        let mut input = fixture();
        *input.pointer_mut(path).unwrap() = json!(value);
        assert!(
            serde_json::from_value::<BypassInput>(input)
                .unwrap()
                .convert()
                .is_err(),
            "{path}"
        );
    }
    for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
        let mut input: BypassInput = serde_json::from_value(fixture()).unwrap();
        input.control_points_mm[0][0] = value;
        assert!(input.convert().is_err());
    }
}
