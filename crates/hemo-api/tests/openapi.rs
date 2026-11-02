mod contract;
use hemo_api::inputs::{CreateOptions, InterventionBatch, RunInput};
use hemo_dataset::policy;
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::collections::HashSet;

#[test]
fn generated_contract_validates_against_pinned_openapi_and_json_schema_standards() {
    assert_eq!(
        format!(
            "{:x}",
            Sha256::digest(include_bytes!("fixtures/openapi-3.1-schema.json"))
        ),
        "d0a3955182364c7b5fdebfd0583ecad259a870b4a2fe86a1b0fe8785f8224fed"
    );
    let schema: Value =
        serde_json::from_str(include_str!("fixtures/openapi-3.1-schema.json")).unwrap();
    let validator = jsonschema::draft202012::new(&schema).unwrap();
    let doc = contract::document();
    let errors = validator
        .iter_errors(doc)
        .map(|e| e.to_string())
        .collect::<Vec<_>>();
    assert!(errors.is_empty(), "{}", errors.join("\n"));
    for (name, schema) in doc["components"]["schemas"].as_object().unwrap() {
        assert!(
            jsonschema::draft202012::meta::is_valid(schema),
            "invalid schema {name}"
        );
        contract::validator(schema);
    }
    fn refs(value: &Value, document: &Value) {
        match value {
            Value::Object(object) => {
                if let Some(reference) = object.get("$ref").and_then(Value::as_str) {
                    assert!(reference.starts_with('#'), "external reference {reference}");
                    assert!(
                        document.pointer(&reference[1..]).is_some(),
                        "dangling reference {reference}"
                    );
                }
                for child in object.values() {
                    refs(child, document);
                }
            }
            Value::Array(array) => {
                for child in array {
                    refs(child, document);
                }
            }
            _ => {}
        }
    }
    refs(doc, doc);
    let mut invalid = doc.clone();
    invalid["openapi"] = json!("3.0.0");
    assert!(!validator.is_valid(&invalid));
    let mut ids = HashSet::new();
    for item in doc["paths"].as_object().unwrap().values() {
        for operation in item.as_object().unwrap().values() {
            assert!(ids.insert(operation["operationId"].as_str().unwrap()));
        }
    }
    assert_eq!(ids.len(), 47);
    assert_eq!(doc["x-hemo-data-policy"], json!(policy::current_policy()));
    assert_eq!(
        doc["paths"]["/v1/twins"]["post"]["parameters"][0]["schema"]["const"],
        policy::POLICY_VERSION
    );
    // Mutations cannot use a browser stream ticket; public data stays anonymous.
    for (path, item) in doc["paths"].as_object().unwrap() {
        for (method, operation) in item.as_object().unwrap() {
            let security = &operation["security"];
            if path.starts_with("/v1/twins")
                || path.starts_with("/v1/research/")
                || path.starts_with("/v1/exams")
            {
                assert_ne!(*security, json!([]));
                assert_eq!(
                    security.as_array().unwrap().len(),
                    if path.ends_with("/stream") { 2 } else { 1 }
                );
                if method != "get" {
                    assert_eq!(*security, json!([{"BearerAuth":[]}]));
                }
            } else {
                assert_eq!(*security, json!([]));
            }
        }
    }
}
#[test]
fn checked_in_contract_matches_generator() {
    let frozen: Value = serde_json::from_str(include_str!("../../../docs/openapi.json")).unwrap();
    assert_eq!(
        frozen,
        *contract::document(),
        "Regenerate with cargo run -p hemo-api --example export_openapi --locked > docs/openapi.json"
    );
}

#[test]
fn study_request_schema_covers_bounds_and_strict_fields() {
    let schema = &contract::document()["components"]["schemas"]["StudyInput"];
    let validator = contract::validator(schema);
    let valid = json!({"interventions":[],"scenarios":[{"name":"base"},{"name":"higher","flow_factor":1.2,"venous_pressure_offset_pa":50.0}],"duration_seconds":0.01,"sample_interval_seconds":0.002});
    assert!(validator.is_valid(&valid));
    for scenarios in [
        json!([]),
        json!([{"name":"bad name"}]),
        json!([{"name":"x","flow_factor":0.0}]),
        json!([{"name":"x","unexpected":1}]),
        json!(
            (0..9)
                .map(|i| json!({"name":format!("s{i}")}))
                .collect::<Vec<_>>()
        ),
    ] {
        let mut value = valid.clone();
        value["scenarios"] = scenarios;
        assert!(!validator.is_valid(&value));
    }
}

#[test]
fn synthetic_sensitivity_example_matches_request_contract() {
    let request: Value = serde_json::from_str(include_str!(
        "../../../examples/synthetic-circuit-sensitivity-request.json"
    ))
    .unwrap();
    let schema = &contract::document()["components"]["schemas"]["ServiceSensitivityRequest"];
    contract::assert_valid(schema, &request);
    let _: hemo_research::ServiceSensitivityRequest = serde_json::from_value(request).unwrap();
}

#[test]
fn version_two_action_examples_match_request_contracts() {
    let manifest: Value = serde_json::from_str(include_str!(
        "../../../examples/synthetic-circuit-actions-manifest.json"
    ))
    .unwrap();
    let request: Value = serde_json::from_str(include_str!(
        "../../../examples/synthetic-circuit-actions-sensitivity.json"
    ))
    .unwrap();
    contract::assert_valid(
        &contract::document()["components"]["schemas"]["ActionManifest"],
        &manifest,
    );
    contract::assert_valid(
        &contract::document()["components"]["schemas"]["ServiceActionSensitivityRequest"],
        &request,
    );
    let _: hemo_research::ActionManifest = serde_json::from_value(manifest).unwrap();
    let _: hemo_research::ServiceActionSensitivityRequest =
        serde_json::from_value(request).unwrap();
    let vascular: Value = serde_json::from_str(include_str!(
        "../../../examples/synthetic-circuit-vascular-actions.json"
    ))
    .unwrap();
    contract::assert_valid(
        &contract::document()["components"]["schemas"]["ServiceActionSensitivityRequest"],
        &vascular,
    );
    let _: hemo_research::ServiceActionSensitivityRequest =
        serde_json::from_value(vascular).unwrap();
}
#[test]
fn request_schemas_match_strict_parser_variants_and_reject_invalid_shapes() {
    let check = |name: &str, value: &Value| {
        contract::assert_valid(
            &json!({"$ref":format!("#/components/schemas/{name}")}),
            value,
        )
    };
    let clinical = json!({"systolic_bp_mmhg":120,"diastolic_bp_mmhg":80,"heart_rate_bpm":70,"cardiac_output_l_min":0.5,"cardiac_output_origin":"estimated"});
    check("ClinicalInput", &clinical);
    hemo_io::clinical::parse_clinical_json(
        &serde_json::to_vec(&clinical).unwrap(),
        Default::default(),
    )
    .unwrap();
    let mut invalid_clinical = clinical.clone();
    invalid_clinical["patient_id"] = json!("forbidden");
    assert!(
        !contract::validator(&json!({"$ref":"#/components/schemas/ClinicalInput"}))
            .is_valid(&invalid_clinical)
    );
    assert!(
        hemo_io::clinical::parse_clinical_json(
            &serde_json::to_vec(&invalid_clinical).unwrap(),
            Default::default()
        )
        .is_err()
    );
    let wall = json!({"young_modulus_pa":300000,"thickness_mm":0.2,"poisson_ratio":0.5});
    for mesh in ["stl", "ply", "vtp", "gltf", "glb"] {
        for units in ["metres", "millimetres"] {
            for inflow in [
                json!({"kind":"constant_cardiac_output"}),
                json!({"kind":"flow_csv","periodic":true}),
                json!({"kind":"doppler_csv","periodic":false,"mean_to_measured_ratio":0.5}),
            ] {
                let value = json!({"mesh_format":mesh,"geometry_units":units,"inlet_boundary":0,"data_origin":"synthetic_fixture","wall":wall,"inflow":inflow,"venous_pressure_mmhg":5,"proximal_resistance_fraction":0.1});
                check("CreateOptions", &value);
                serde_json::from_value::<CreateOptions>(value).unwrap();
            }
        }
    }
    let bypass: Value = serde_json::from_str(include_str!(
        "../../hemo-service/tests/fixtures/bypass-parameters.json"
    ))
    .unwrap();
    for action in [
        json!({"kind":"stent","branch_id":0,"start_s":0.2,"end_s":0.8,"target_radius_mm":2,"blend_mm":0.1,"effective_wall":wall}),
        json!({"kind":"angioplasty","branch_id":0,"center_s":0.5,"balloon_length_mm":10,"nominal_radius_mm":2,"blend_mm":0.1,"retained_fraction":0.5}),
        json!({"kind":"occlude","branch_id":0,"restriction":{"kind":"closed"}}),
        json!({"kind":"occlude","branch_id":0,"restriction":{"kind":"resistance_multiplier","multiplier":4}}),
        json!({"kind":"bypass_graft","parameters":bypass}),
        json!({"kind":"resection","parameters":{"planes":[{"point_mm":[0,0,25.13],"normal":[0,0,1]}]}}),
    ] {
        let value = json!({"interventions":[action]});
        check("InterventionBatch", &value);
        serde_json::from_value::<InterventionBatch>(value).unwrap();
    }
    let missing_plan = json!({"interventions":[{"kind":"bypass_graft"}]});
    assert!(
        !contract::validator(&json!({"$ref":"#/components/schemas/InterventionBatch"}))
            .is_valid(&missing_plan)
    );
    assert!(serde_json::from_value::<InterventionBatch>(missing_plan).is_err());
    let plane = json!({"point_mm":[0,0,25.13],"normal":[0,0,1]});
    for count in [0, 65] {
        let invalid = json!({"interventions":[{"kind":"resection","parameters":{"planes":vec![plane.clone();count]}}]});
        assert!(
            !contract::validator(&json!({"$ref":"#/components/schemas/InterventionBatch"}))
                .is_valid(&invalid)
        );
        assert!(
            serde_json::from_value::<InterventionBatch>(invalid)
                .unwrap()
                .interventions
                .into_iter()
                .next()
                .unwrap()
                .convert()
                .is_err()
        );
    }
    let validator = contract::validator(&json!({"$ref":"#/components/schemas/RunInput"}));
    for solver in ["wave1d", "coupled0d1d", "neural3d"] {
        let value =
            json!({"solver":solver,"duration_seconds":0.01,"sample_interval_seconds":0.002});
        assert!(validator.is_valid(&value));
        serde_json::from_value::<RunInput>(value).unwrap();
    }
    for value in [
        json!({}),
        json!({"solver":"unknown","duration_seconds":1,"sample_interval_seconds":0.1}),
        json!({"solver":"wave1d","duration_seconds":1,"sample_interval_seconds":0.1,"patient_name":"forbidden"}),
    ] {
        assert!(!validator.is_valid(&value));
        assert!(serde_json::from_value::<RunInput>(value).is_err());
    }
    assert!(
        !validator.is_valid(
            &json!({"solver":"wave1d","duration_seconds":0,"sample_interval_seconds":0.1})
        )
    );
    // Mutation checks prove the response validator is checking required fields/types.
    let error = contract::validator(&json!({"$ref":"#/components/schemas/ErrorBody"}));
    assert!(!error.is_valid(&json!({"error":{"code":7,"message":"bad"}})));
    assert!(!error.is_valid(&json!({"error":{"message":"bad"}})));
}
