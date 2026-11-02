#![allow(dead_code)]
use axum::http::HeaderMap;
use jsonschema::Validator;
use serde_json::{Value, json};
use std::{collections::HashMap, sync::OnceLock};

pub fn document() -> &'static Value {
    static DOCUMENT: OnceLock<Value> = OnceLock::new();
    DOCUMENT.get_or_init(|| hemo_api::openapi::document(Default::default()))
}
pub fn validator(schema: &Value) -> Validator {
    let mut root = schema.clone();
    if !root.is_object() {
        root = json!({"allOf":[root]});
    }
    root["components"] = document()["components"].clone();
    jsonschema::draft202012::options()
        .should_validate_formats(true)
        .build(&root)
        .unwrap()
}
pub fn assert_valid(schema: &Value, value: &Value) {
    let validator = validator(schema);
    let errors = validator
        .iter_errors(value)
        .map(|e| e.to_string())
        .collect::<Vec<_>>();
    assert!(errors.is_empty(), "{}", errors.join("\n"));
}
pub fn response(method: &str, path: &str, status: u16, headers: &HeaderMap, body: &Value) {
    static VALIDATORS: OnceLock<HashMap<String, Validator>> = OnceLock::new();
    let validators = VALIDATORS.get_or_init(|| {
        let mut validators = HashMap::new();
        for (path, item) in document()["paths"].as_object().unwrap() {
            for (method, operation) in item.as_object().unwrap() {
                for (status, response) in operation["responses"].as_object().unwrap() {
                    if let Some(schema) = response.pointer("/content/application~1json/schema") {
                        validators.insert(format!("{method} {path} {status}"), validator(schema));
                    }
                }
            }
        }
        validators
    });
    let template = path
        .split('/')
        .enumerate()
        .map(|(index, segment)| {
            if uuid::Uuid::parse_str(segment).is_ok() {
                if path.starts_with("/v1/exams/") && index == 5 {
                    if path.contains("/solid-models/") {
                        "{model_id}"
                    } else if path.contains("/reconstructions/") {
                        "{reconstruction_id}"
                    } else if path.contains("/meshes/") {
                        "{mesh_id}"
                    } else {
                        "{anatomy_id}"
                    }
                } else if path.starts_with("/v1/exams/") && path.contains("/runs/") && index == 7 {
                    "{run_id}"
                } else {
                    "{id}"
                }
            } else {
                segment
            }
        })
        .collect::<Vec<_>>()
        .join("/");
    let template = if let Some((prefix, _)) = template.split_once("/artifacts/") {
        format!("{prefix}/artifacts/{{artifact}}")
    } else {
        template
    };
    let key = format!("{} {template} {status}", method.to_ascii_lowercase());
    let validator = validators
        .get(&key)
        .unwrap_or_else(|| panic!("Undocumented JSON response {key}"));
    let errors = validator
        .iter_errors(body)
        .map(|e| e.to_string())
        .collect::<Vec<_>>();
    assert!(errors.is_empty(), "{key}: {}", errors.join("\n"));
    let specification = &document()["paths"][&template][method.to_ascii_lowercase()]["responses"]
        [status.to_string()];
    for (name, header) in specification["headers"].as_object().unwrap() {
        if let Some(value) = headers.get(name) {
            assert_valid(&header["schema"], &json!(value.to_str().unwrap()));
        }
    }
}
