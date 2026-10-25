use hemo_geom::{Point3, Vector3};
use hemo_intervene::revision::Intervention;
use hemo_service::inputs::{InterventionBatch, ResectionInput};
use serde_json::{Value, json};

fn fixture() -> Value {
    serde_json::from_str(include_str!("fixtures/resection-parameters.json")).unwrap()
}
#[test]
fn resection_uses_absolute_millimetres_and_preserves_halfspace_orientation() {
    let mut parameters = fixture();
    parameters["planes"][0]["point_mm"] = json!([-12.5, 2.0, 25.13]);
    parameters["planes"][0]["normal"] = json!([0.0, 0.0, 10.0]);
    parameters["planes"]
        .as_array_mut()
        .unwrap()
        .push(json!({"point_mm":[0,0,15.13],"normal":[0,0,-2]}));
    let batch: InterventionBatch = serde_json::from_value(
        json!({"interventions":[{"kind":"resection","parameters":parameters}]}),
    )
    .unwrap();
    let Intervention::Resection { planes } = batch
        .interventions
        .into_iter()
        .next()
        .unwrap()
        .convert()
        .unwrap()
    else {
        panic!("wrong action")
    };
    assert_eq!(planes.len(), 2);
    assert_eq!(planes[0].point_m(), Point3::new(-0.0125, 0.002, 0.02513));
    assert_eq!(planes[0].normal(), Vector3::z());
    assert_eq!(planes[1].normal(), -Vector3::z());
    assert!(
        planes
            .iter()
            .all(|p| p.signed_distance_m(Point3::new(0.0, 0.0, 0.02)) < 0.0)
    );
    assert!(planes[0].signed_distance_m(Point3::new(0.0, 0.0, 0.03)) > 0.0);
    assert!(planes[1].signed_distance_m(Point3::origin()) > 0.0);
    let p = fixture()["planes"][0].clone();
    let maximum: ResectionInput = serde_json::from_value(json!({"planes":vec![p;64]})).unwrap();
    assert!(maximum.convert().is_ok()); // Shape limit only; repeated-plane geometry is checked later.
}
#[test]
fn resection_rejects_unknown_fields_malformed_vectors_and_invalid_planes() {
    for value in [
        json!({}),
        json!({"planes":[{}]}),
        json!({"planes":[{"point_mm":[0,0,1]}]}),
        json!({"planes":[{"normal":[0,0,1]}]}),
    ] {
        assert!(serde_json::from_value::<ResectionInput>(value).is_err());
    }
    for path in ["", "/planes/0"] {
        let mut input = fixture();
        input.pointer_mut(path).unwrap()["patient_name"] = json!("SECRET-SENTINEL");
        assert!(serde_json::from_value::<ResectionInput>(input).is_err());
    }
    for field in ["point_mm", "normal"] {
        for vector in [json!([0, 1]), json!([0, 1, 2, 3]), json!([0, 1, "x"])] {
            let mut input = fixture();
            input["planes"][0][field] = vector;
            assert!(serde_json::from_value::<ResectionInput>(input).is_err());
        }
        for value in [f64::NAN, f64::INFINITY, f64::NEG_INFINITY] {
            let mut input: ResectionInput = serde_json::from_value(fixture()).unwrap();
            if field == "point_mm" {
                input.planes[0].point_mm[0] = value;
            } else {
                input.planes[0].normal[0] = value;
            }
            assert!(input.convert().is_err());
        }
    }
    for (field, vector) in [
        ("point_mm", json!([1e10, 0, 0])),
        ("normal", json!([0, 0, 0])),
        ("normal", json!([0, 0, 1e-31])),
        ("normal", json!([0, 0, 1e7])),
    ] {
        let mut input = fixture();
        input["planes"][0][field] = vector;
        assert!(
            serde_json::from_value::<ResectionInput>(input)
                .unwrap()
                .convert()
                .is_err()
        );
    }
    for count in [0, 65] {
        let p = fixture()["planes"][0].clone();
        assert!(
            serde_json::from_value::<ResectionInput>(json!({"planes":vec![p;count]}))
                .unwrap()
                .convert()
                .is_err()
        );
    }
}
