#[allow(dead_code)]
#[path = "../../hemo-lifecycle/tests/common/mod.rs"]
mod common;
mod contract;
use axum::{
    Router,
    body::{Body, Bytes, to_bytes},
    http::{Request, StatusCode},
};
use hemo_api::{Api, ApiOptions, auth::StaticTokens};
use hemo_dataset::{DatasetRepository, FileDataset, FileOutbox, policy::POLICY_VERSION};
use hemo_io::export::*;
use hemo_lifecycle::OwnerId;
use serde_json::{Value, json};
use std::{
    sync::{
        Arc,
        atomic::{AtomicUsize, Ordering},
    },
    time::Duration,
};
use tower::ServiceExt;
use uuid::Uuid;

const TOKEN_A: &str = "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa";
const TOKEN_B: &str = "bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb";
struct Harness {
    _directory: tempfile::TempDir,
    api: Api,
    repository: Arc<FileDataset>,
    clock: Arc<common::ManualClock>,
    owner: OwnerId,
}
impl Harness {
    fn new(options: ApiOptions) -> Self {
        let directory = tempfile::tempdir().unwrap();
        let repository = Arc::new(FileDataset::open(directory.path().join("dataset")).unwrap());
        let outbox = Arc::new(FileOutbox::open(directory.path().join("outbox")).unwrap());
        let owner = OwnerId::default();
        let auth = StaticTokens::new(vec![
            (TOKEN_A.to_owned().into(), owner),
            (TOKEN_B.to_owned().into(), OwnerId::default()),
        ])
        .unwrap();
        let clock = Arc::new(common::ManualClock::default());
        let api = Api::new(
            repository.clone(),
            outbox,
            Arc::new(
                hemo_dataset::FileCheckpoints::open(directory.path().join("checkpoints")).unwrap(),
            ),
            Arc::new(auth),
            clock.clone(),
            options,
        )
        .unwrap();
        Self {
            _directory: directory,
            api,
            repository,
            clock,
            owner,
        }
    }
    fn insert(&self) -> Uuid {
        self.api
            .registry()
            .insert(self.owner, common::twin(), common::context())
            .unwrap()
    }
    fn app(&self) -> Router {
        self.api.router()
    }
}
fn req(method: &str, path: &str, token: Option<&str>, body: Body) -> Request<Body> {
    let mut builder = Request::builder().method(method).uri(path);
    if let Some(token) = token {
        builder = builder.header("authorization", format!("Bearer {token}"));
    }
    builder.body(body).unwrap()
}
fn json_req(method: &str, path: &str, body: Value) -> Request<Body> {
    let mut r = req(method, path, Some(TOKEN_A), Body::from(body.to_string()));
    r.headers_mut()
        .insert("content-type", "application/json".parse().unwrap());
    r
}
async fn decoded(app: Router, request: Request<Body>, expected: StatusCode) -> Value {
    let method = request.method().to_string();
    let path = request.uri().path().to_owned();
    let response = app.oneshot(request).await.unwrap();
    assert_eq!(response.headers()["x-hemo-data-policy"], POLICY_VERSION);
    assert_eq!(response.headers()["cache-control"], "no-store");
    let status = response.status();
    let headers = response.headers().clone();
    let bytes = to_bytes(response.into_body(), 20_000_000).await.unwrap();
    assert_eq!(status, expected, "{}", String::from_utf8_lossy(&bytes));
    let body = serde_json::from_slice(&bytes).unwrap();
    contract::response(&method, &path, status.as_u16(), &headers, &body);
    body
}
fn multipart(fields: &[(&str, &[u8])]) -> Vec<u8> {
    let mut body = Vec::new();
    for (name, value) in fields {
        body.extend_from_slice(format!("--hemo-boundary\r\nContent-Disposition: form-data; name=\"{name}\"; filename=\"PATIENT-SENTINEL\"\r\n\r\n").as_bytes());
        body.extend_from_slice(value);
        body.extend_from_slice(b"\r\n");
    }
    body.extend_from_slice(b"--hemo-boundary--\r\n");
    body
}
fn upload_request(body: Body, ack: Option<&str>) -> Request<Body> {
    let mut request = req("POST", "/v1/twins", Some(TOKEN_A), body);
    request.headers_mut().insert(
        "content-type",
        "multipart/form-data; boundary=hemo-boundary"
            .parse()
            .unwrap(),
    );
    if let Some(ack) = ack {
        request
            .headers_mut()
            .insert("x-hemo-data-policy-ack", ack.parse().unwrap());
    }
    request
}
fn counted_pending(polls: Arc<AtomicUsize>) -> Body {
    Body::from_stream(futures_util::stream::poll_fn(move |_| {
        polls.fetch_add(1, Ordering::SeqCst);
        std::task::Poll::<Option<Result<Bytes, std::io::Error>>>::Pending
    }))
}

fn synthetic_manifest() -> Value {
    let mut value: Value = serde_json::from_str(include_str!(
        "../../../examples/synthetic-circuit-manifest.json"
    ))
    .unwrap();
    value["plan"]["integrator"]["maximum_attempts"] = json!(250_000);
    value
}

#[tokio::test]
async fn synthetic_sensitivity_is_authenticated_bounded_and_stateless() {
    let h = Harness::new(Default::default());
    let path = "/v1/research/circuit-sensitivity";
    let polls = Arc::new(AtomicUsize::new(0));
    let mut unauth = req("POST", path, None, counted_pending(polls.clone()));
    unauth
        .headers_mut()
        .insert("content-type", "application/json".parse().unwrap());
    decoded(h.app(), unauth, StatusCode::UNAUTHORIZED).await;
    assert_eq!(polls.load(Ordering::SeqCst), 0);

    let mut manifest = synthetic_manifest();
    manifest["scenarios"].as_array_mut().unwrap().truncate(1);
    manifest["candidates"].as_array_mut().unwrap().truncate(1);
    manifest["plan"]["cycles"] = json!(3);
    manifest["plan"]["samples_per_cycle"] = json!(4);
    let selection = json!({"schema_version":1,"metrics":[{
        "id":"shunt","kind":"mean_connection_flow","index":8,"change_tolerance":0.0
    }]});
    let input = json!({"manifest":manifest,"selection":selection});
    let request: hemo_research::ServiceSensitivityRequest =
        serde_json::from_value(input.clone()).unwrap();
    let expected = hemo_research::execute_service_sensitivity(&request).unwrap();
    let response = decoded(
        h.app(),
        json_req("POST", path, input.clone()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(response, expected);
    assert_eq!(response["sensitivity"]["clinical_validation"], false);
    assert!(response["sensitivity"]["candidates"][0]["metrics"][0]["change_summary"].is_object());
    assert!(h.repository.list(None, 100).unwrap().is_empty());

    let mut invalid = input.clone();
    invalid["selection"]["metrics"][0]["index"] = json!(999);
    decoded(
        h.app(),
        json_req("POST", path, invalid),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    let mut over_budget = input.clone();
    over_budget["manifest"]["plan"]["integrator"]["maximum_attempts"] = json!(2_400_001);
    decoded(
        h.app(),
        json_req("POST", path, over_budget),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    let mut exhausted = input.clone();
    exhausted["manifest"]["plan"]["integrator"]["maximum_attempts"] = json!(1);
    let partial = decoded(h.app(), json_req("POST", path, exhausted), StatusCode::OK).await;
    let metric = &partial["sensitivity"]["candidates"][0]["metrics"][0];
    assert_eq!(metric["complete"], false);
    assert!(metric["change_summary"]["classification"].is_null());
    assert!(metric["scenario_pairs"][0]["change_class"].is_null());
    let small = Harness::new(ApiOptions {
        export_bytes: 64,
        ..Default::default()
    });
    decoded(
        small.app(),
        json_req("POST", path, input.clone()),
        StatusCode::PAYLOAD_TOO_LARGE,
    )
    .await;
    let mut unknown = input;
    unknown["patient_name"] = json!("SECRET-SENTINEL");
    let error = decoded(
        h.app(),
        json_req("POST", path, unknown),
        StatusCode::BAD_REQUEST,
    )
    .await;
    assert!(!error.to_string().contains("SECRET-SENTINEL"));
}

#[tokio::test]
async fn synthetic_sensitivity_classifies_a_numerically_passing_pair() {
    let h = Harness::new(Default::default());
    let mut manifest = synthetic_manifest();
    manifest["scenarios"].as_array_mut().unwrap().truncate(1);
    manifest["candidates"].as_array_mut().unwrap().truncate(1);
    let input = json!({"manifest":manifest,"selection":{"schema_version":1,"metrics":[{
        "id":"ratio","kind":"mean_connection_flow_ratio","index":5,
        "denominator_index":1,"minimum_denominator_flow_m3_s":1e-8,"change_tolerance":0.01
    }, {"id":"lv_mean","kind":"sampled_mean_pressure","index":0}]}});
    let output = decoded(
        h.app(),
        json_req("POST", "/v1/research/circuit-sensitivity", input),
        StatusCode::OK,
    )
    .await;
    let metric = &output["sensitivity"]["candidates"][0]["metrics"][0];
    let pair = &metric["scenario_pairs"][0];
    assert_eq!(metric["complete"], true);
    assert_eq!(
        metric["change_summary"]["classification"],
        "below_tolerance"
    );
    assert_eq!(pair["change_class"], "below_tolerance");
    assert!((pair["baseline"].as_f64().unwrap() - 1.3999425813540054).abs() < 1e-5);
    assert!((pair["candidate"].as_f64().unwrap() - 1.1099670060488387).abs() < 1e-5);
    let mean = &output["sensitivity"]["candidates"][0]["metrics"][1];
    assert_eq!(mean["complete"], true);
    assert_eq!(mean["unit"], "Pa");
    assert_eq!(mean["scenario_pairs"][0]["sample_count"], 201);
    assert!(
        (mean["scenario_pairs"][0]["baseline"].as_f64().unwrap() - 4187.6767803766115).abs() < 1e-5
    );
}

#[tokio::test]
async fn version_two_actions_are_authenticated_bounded_and_isolate_failures() {
    let h = Harness::new(Default::default());
    let mut input: Value = serde_json::from_str(include_str!(
        "../../../examples/synthetic-circuit-actions-sensitivity.json"
    ))
    .unwrap();
    input["manifest"]["scenarios"]
        .as_array_mut()
        .unwrap()
        .truncate(1);
    input["manifest"]["plan"]["cycles"] = json!(3);
    input["manifest"]["plan"]["samples_per_cycle"] = json!(4);
    input["manifest"]["candidates"].as_array_mut().unwrap().push(json!({
        "id":"invalid","action":{"kind":"scale_chamber_elastance","compartment_index":999,"minimum_multiplier":1.0,"maximum_multiplier":1.0}
    }));
    let path = "/v1/research/circuit-action-sensitivity";
    let polls = Arc::new(AtomicUsize::new(0));
    let mut unauth = req("POST", path, None, counted_pending(polls.clone()));
    unauth
        .headers_mut()
        .insert("content-type", "application/json".parse().unwrap());
    decoded(h.app(), unauth, StatusCode::UNAUTHORIZED).await;
    assert_eq!(polls.load(Ordering::SeqCst), 0);
    let parsed: hemo_research::ServiceActionSensitivityRequest =
        serde_json::from_value(input.clone()).unwrap();
    let expected = hemo_research::execute_action_service_sensitivity(&parsed).unwrap();
    let response = decoded(
        h.app(),
        json_req("POST", path, input.clone()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(response, expected);
    assert_eq!(
        response["comparison"]["report"]["scenarios"][0]["candidates"][2]["outcome"]["status"],
        "failed"
    );
    assert!(
        response["sensitivity"]["candidates"][2]["metrics"][0]["change_summary"]["classification"]
            .is_null()
    );
    let comparison = decoded(
        h.app(),
        json_req(
            "POST",
            "/v1/research/circuit-action-comparisons",
            input["manifest"].clone(),
        ),
        StatusCode::OK,
    )
    .await;
    assert_eq!(comparison, response["comparison"]);
    assert!(h.repository.list(None, 100).unwrap().is_empty());
    let mut invalid_selection = input.clone();
    invalid_selection["selection"]["metrics"][0]["index"] = json!(999);
    decoded(
        h.app(),
        json_req("POST", path, invalid_selection),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    let mut version = input.clone();
    version["manifest"]["schema_version"] = json!(1);
    decoded(
        h.app(),
        json_req("POST", path, version),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    let mut over_budget = input.clone();
    over_budget["manifest"]["plan"]["integrator"]["maximum_attempts"] = json!(2_400_001);
    decoded(
        h.app(),
        json_req("POST", path, over_budget),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    let small = Harness::new(ApiOptions {
        export_bytes: 64,
        ..Default::default()
    });
    decoded(
        small.app(),
        json_req("POST", path, input.clone()),
        StatusCode::PAYLOAD_TOO_LARGE,
    )
    .await;
    let mut unknown = input;
    unknown["manifest"]["patient_name"] = json!("SECRET-SENTINEL");
    let error = decoded(
        h.app(),
        json_req("POST", path, unknown),
        StatusCode::BAD_REQUEST,
    )
    .await;
    assert!(!error.to_string().contains("SECRET-SENTINEL"));
}

#[tokio::test]
async fn version_two_chamber_work_uses_candidate_pressure_law() {
    let h = Harness::new(Default::default());
    let mut input: Value = serde_json::from_str(include_str!(
        "../../../examples/synthetic-circuit-actions-sensitivity.json"
    ))
    .unwrap();
    input["manifest"]["scenarios"]
        .as_array_mut()
        .unwrap()
        .truncate(1);
    input["manifest"]["candidates"]
        .as_array_mut()
        .unwrap()
        .remove(0);
    let response = decoded(
        h.app(),
        json_req("POST", "/v1/research/circuit-action-sensitivity", input),
        StatusCode::OK,
    )
    .await;
    let metric = &response["sensitivity"]["candidates"][0]["metrics"][1];
    let pair = &metric["scenario_pairs"][0];
    assert_eq!(metric["complete"], true);
    assert!((pair["baseline"].as_f64().unwrap() - 1.4198100535350693).abs() < 1e-6);
    assert!((pair["candidate"].as_f64().unwrap() - 1.3955488612615357).abs() < 1e-6);
    assert_eq!(pair["change_class"], "below_tolerance");
}

#[tokio::test]
async fn version_two_vascular_action_isolated_and_contract_checked() {
    let h = Harness::new(Default::default());
    let mut input: Value = serde_json::from_str(include_str!(
        "../../../examples/synthetic-circuit-vascular-actions.json"
    ))
    .unwrap();
    input["manifest"]["scenarios"]
        .as_array_mut()
        .unwrap()
        .truncate(1);
    input["manifest"]["plan"]["cycles"] = json!(3);
    input["manifest"]["plan"]["samples_per_cycle"] = json!(4);
    input["manifest"]["candidates"].as_array_mut().unwrap().push(json!({
        "id":"wrong-kind","action":{"kind":"scale_vascular_compliance","compartment_index":0,"multiplier":2.0}
    }));
    let parsed: hemo_research::ServiceActionSensitivityRequest =
        serde_json::from_value(input.clone()).unwrap();
    let expected = hemo_research::execute_action_service_sensitivity(&parsed).unwrap();
    let response = decoded(
        h.app(),
        json_req("POST", "/v1/research/circuit-action-sensitivity", input),
        StatusCode::OK,
    )
    .await;
    assert_eq!(response, expected);
    assert_eq!(
        response["comparison"]["report"]["scenarios"][0]["candidates"][2]["outcome"]["status"],
        "failed"
    );
    assert!(response["sensitivity"]["candidates"][2]["metrics"][1]["candidate"].is_null());
    assert!(h.repository.list(None, 100).unwrap().is_empty());
}

#[tokio::test]
async fn version_two_vascular_pressure_uses_scaled_compliance() {
    let h = Harness::new(Default::default());
    let mut input: Value = serde_json::from_str(include_str!(
        "../../../examples/synthetic-circuit-vascular-actions.json"
    ))
    .unwrap();
    input["manifest"]["scenarios"]
        .as_array_mut()
        .unwrap()
        .truncate(1);
    input["manifest"]["candidates"]
        .as_array_mut()
        .unwrap()
        .remove(0);
    let compartment = input["manifest"]["scenarios"][0]["compartments"][1].clone();
    let compliance = compartment["pressure_law"]["compliance_m3_per_pa"]
        .as_f64()
        .unwrap()
        * 2.;
    let reference = compartment["pressure_law"]["reference_pressure_pa"]
        .as_f64()
        .unwrap();
    let unstressed = compartment["unstressed_volume_m3"].as_f64().unwrap();
    let response = decoded(
        h.app(),
        json_req("POST", "/v1/research/circuit-action-sensitivity", input),
        StatusCode::OK,
    )
    .await;
    let run = &response["comparison"]["report"]["scenarios"][0]["candidates"][0]["outcome"];
    assert_eq!(run["status"], "passed_numerical_checks");
    let volumes = run["data"]["trajectory"]["volumes_m3"].as_array().unwrap();
    let samples = &volumes[volumes.len() - 201..];
    let peak = samples
        .iter()
        .map(|v| reference + (v[1].as_f64().unwrap() - unstressed) / compliance)
        .fold(f64::NEG_INFINITY, f64::max);
    let observed = run["data"]["summary"]["sampled_pressure_range_pa"][1][1]
        .as_f64()
        .unwrap();
    assert!((observed - peak).abs() < 1e-8);
    assert_eq!(
        response["sensitivity"]["candidates"][0]["metrics"][1]["complete"],
        true
    );
}

#[tokio::test]
async fn directional_circuit_comparison_matches_service_and_preserves_default() {
    let h = Harness::new(Default::default());
    let mut input = synthetic_manifest();
    input["scenarios"].as_array_mut().unwrap().truncate(1);
    input["candidates"].as_array_mut().unwrap().truncate(2);
    input["plan"]["cycles"] = json!(3);
    input["plan"]["samples_per_cycle"] = json!(4);
    let old: hemo_research::Manifest = serde_json::from_value(input.clone()).unwrap();
    let old_serialized = serde_json::to_value(&old).unwrap();
    let mut explicit_false = input.clone();
    explicit_false["include_directional_transfers"] = json!(false);
    let parsed_false: hemo_research::Manifest = serde_json::from_value(explicit_false).unwrap();
    assert_eq!(serde_json::to_value(&parsed_false).unwrap(), old_serialized);
    input["include_directional_transfers"] = json!(true);
    let parsed: hemo_research::Manifest = serde_json::from_value(input.clone()).unwrap();
    let expected = hemo_research::execute_service(&parsed).unwrap();
    let response = decoded(
        h.app(),
        json_req("POST", "/v1/research/circuit-comparisons", input),
        StatusCode::OK,
    )
    .await;
    assert_eq!(response, expected);
    let data = &response["report"]["scenarios"][0]["baseline"]["data"];
    assert!(data["trajectory"]["directional"]["cumulative_forward_m3"].is_array());
    assert!(data["summary"]["directional"]["reverse_m3_s"].is_array());
    assert!(data["checks"]["directional_tolerance_fraction"].is_number());
    assert!(h.repository.list(None, 100).unwrap().is_empty());
}

#[tokio::test]
async fn synthetic_comparison_is_authenticated_stateless_and_contract_checked() {
    let h = Harness::new(Default::default());
    let path = "/v1/research/circuit-comparisons";
    let polls = Arc::new(AtomicUsize::new(0));
    let mut unauth = req("POST", path, None, counted_pending(polls.clone()));
    unauth
        .headers_mut()
        .insert("content-type", "application/json".parse().unwrap());
    decoded(h.app(), unauth, StatusCode::UNAUTHORIZED).await;
    assert_eq!(polls.load(Ordering::SeqCst), 0);
    let input = synthetic_manifest();
    let parsed: hemo_research::Manifest = serde_json::from_value(input.clone()).unwrap();
    let normalized = serde_json::to_vec(&parsed).unwrap();
    let response = decoded(
        h.app(),
        json_req("POST", path, input.clone()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(response["manifest"], input);
    assert_eq!(
        response["normalized_manifest_sha256"],
        hemo_research::sha256(&normalized)
    );
    assert_eq!(response["report"]["clinical_validation"], false);
    for scenario in response["report"]["scenarios"].as_array().unwrap() {
        assert_eq!(scenario["baseline"]["status"], "passed_numerical_checks");
        let candidates = scenario["candidates"].as_array().unwrap();
        assert_eq!(
            candidates[0]["outcome"]["status"],
            "passed_numerical_checks"
        );
        assert!(candidates[0]["difference"].is_object());
        assert_eq!(
            candidates[1]["outcome"]["status"],
            "passed_numerical_checks"
        );
        assert_eq!(
            candidates[1]["outcome"]["data"]["summary"]["mean_connection_flow_m3_s"][8],
            0.
        );
    }
    let mut invalid = synthetic_manifest();
    invalid["scenarios"].as_array_mut().unwrap().truncate(1);
    invalid["candidates"]
        .as_array_mut()
        .unwrap()
        .push(json!({"id":"invalid","connection_index":999,"restriction":{"kind":"closed"}}));
    let isolated = decoded(h.app(), json_req("POST", path, invalid), StatusCode::OK).await;
    assert_eq!(
        isolated["report"]["scenarios"][0]["candidates"][2]["outcome"]["status"],
        "failed"
    );
    assert!(isolated["report"]["scenarios"][0]["candidates"][2]["difference"].is_null());
    assert!(h.repository.list(None, 100).unwrap().is_empty());
    assert!(h.api.shutdown().await.unwrap().is_empty());
    decoded(
        h.app(),
        json_req("POST", path, synthetic_manifest()),
        StatusCode::SERVICE_UNAVAILABLE,
    )
    .await;
}

#[tokio::test]
async fn synthetic_comparison_rejects_invalid_and_over_budget_inputs() {
    let h = Harness::new(Default::default());
    let path = "/v1/research/circuit-comparisons";
    let mut directional_full = synthetic_manifest();
    directional_full["include_directional_transfers"] = json!(true);
    decoded(
        h.app(),
        json_req("POST", path, directional_full),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    let mut patient = synthetic_manifest();
    patient["case_kind"] = json!("patient");
    decoded(
        h.app(),
        json_req("POST", path, patient),
        StatusCode::BAD_REQUEST,
    )
    .await;
    let mut unknown = synthetic_manifest();
    unknown["plan"]["unexpected"] = json!(1);
    decoded(
        h.app(),
        json_req("POST", path, unknown),
        StatusCode::BAD_REQUEST,
    )
    .await;
    let mut version = synthetic_manifest();
    version["schema_version"] = json!(2);
    decoded(
        h.app(),
        json_req("POST", path, version),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    let mut attempts = synthetic_manifest();
    attempts["plan"]["integrator"]["maximum_attempts"] = json!(300_000);
    decoded(
        h.app(),
        json_req("POST", path, attempts),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    let mut traces = synthetic_manifest();
    traces["plan"]["samples_per_cycle"] = json!(4096);
    traces["plan"]["integrator"]["maximum_attempts"] = json!(1);
    decoded(
        h.app(),
        json_req("POST", path, traces),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    let mut runs = synthetic_manifest();
    runs["scenarios"].as_array_mut().unwrap().truncate(1);
    let candidate = runs["candidates"][0].clone();
    for _ in 0..11 {
        runs["candidates"]
            .as_array_mut()
            .unwrap()
            .push(candidate.clone());
    }
    runs["plan"]["integrator"]["maximum_attempts"] = json!(1);
    decoded(
        h.app(),
        json_req("POST", path, runs),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    let mut graph = synthetic_manifest();
    graph["scenarios"].as_array_mut().unwrap().truncate(1);
    let cell = graph["scenarios"][0]["compartments"][0].clone();
    for _ in 0..25 {
        graph["scenarios"][0]["compartments"]
            .as_array_mut()
            .unwrap()
            .push(cell.clone());
    }
    graph["plan"]["integrator"]["maximum_attempts"] = json!(1);
    decoded(
        h.app(),
        json_req("POST", path, graph),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    let mut product = synthetic_manifest();
    product["scenarios"].as_array_mut().unwrap().truncate(1);
    product["candidates"].as_array_mut().unwrap().truncate(1);
    let edge = product["scenarios"][0]["connections"][0].clone();
    for _ in 0..55 {
        product["scenarios"][0]["connections"]
            .as_array_mut()
            .unwrap()
            .push(edge.clone());
    }
    product["plan"]["integrator"]["maximum_attempts"] = json!(600_000);
    decoded(
        h.app(),
        json_req("POST", path, product),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    let mut exhausted = synthetic_manifest();
    exhausted["scenarios"].as_array_mut().unwrap().truncate(1);
    exhausted["candidates"].as_array_mut().unwrap().truncate(1);
    exhausted["plan"]["integrator"]["maximum_attempts"] = json!(1);
    let result = decoded(h.app(), json_req("POST", path, exhausted), StatusCode::OK).await;
    assert_eq!(
        result["report"]["scenarios"][0]["baseline"]["status"],
        "failed"
    );
    assert!(result["report"]["scenarios"][0]["candidates"][0]["difference"].is_null());
    let mut rejected = synthetic_manifest();
    rejected["scenarios"].as_array_mut().unwrap().truncate(1);
    rejected["candidates"].as_array_mut().unwrap().truncate(1);
    rejected["plan"]["cycles"] = json!(3);
    rejected["plan"]["samples_per_cycle"] = json!(4);
    rejected["plan"]["limits"]["maximum_periodic_volume_difference"] = json!(0.);
    let result = decoded(h.app(), json_req("POST", path, rejected), StatusCode::OK).await;
    assert_eq!(
        result["report"]["scenarios"][0]["baseline"]["status"],
        "rejected_numerically"
    );
    assert!(result["report"]["scenarios"][0]["candidates"][0]["difference"].is_null());
    assert!(h.repository.list(None, 100).unwrap().is_empty());
}

#[tokio::test]
async fn synthetic_comparison_enforces_body_response_and_worker_limits() {
    let path = "/v1/research/circuit-comparisons";
    let h = Harness::new(ApiOptions {
        json_bytes: 100,
        ..Default::default()
    });
    decoded(
        h.app(),
        json_req("POST", path, synthetic_manifest()),
        StatusCode::PAYLOAD_TOO_LARGE,
    )
    .await;
    let h = Harness::new(ApiOptions {
        upload_timeout: Duration::from_millis(10),
        ..Default::default()
    });
    let polls = Arc::new(AtomicUsize::new(0));
    let mut pending = req("POST", path, Some(TOKEN_A), counted_pending(polls.clone()));
    pending
        .headers_mut()
        .insert("content-type", "application/json".parse().unwrap());
    decoded(h.app(), pending, StatusCode::REQUEST_TIMEOUT).await;
    assert!(polls.load(Ordering::SeqCst) > 0);
    let h = Harness::new(ApiOptions {
        export_bytes: 64,
        ..Default::default()
    });
    let mut small = synthetic_manifest();
    small["scenarios"].as_array_mut().unwrap().truncate(1);
    small["candidates"].as_array_mut().unwrap().truncate(1);
    small["plan"]["cycles"] = json!(3);
    small["plan"]["samples_per_cycle"] = json!(4);
    decoded(
        h.app(),
        json_req("POST", path, small),
        StatusCode::PAYLOAD_TOO_LARGE,
    )
    .await;
    let h = Harness::new(ApiOptions {
        work_parallelism: 1,
        request_parallelism: 2,
        ..Default::default()
    });
    let polls = Arc::new(AtomicUsize::new(0));
    let mut pending = req("POST", path, Some(TOKEN_A), counted_pending(polls.clone()));
    pending
        .headers_mut()
        .insert("content-type", "application/json".parse().unwrap());
    let app = h.app();
    let task = tokio::spawn(async move { app.oneshot(pending).await });
    tokio::time::timeout(Duration::from_secs(2), async {
        while polls.load(Ordering::SeqCst) == 0 {
            tokio::task::yield_now().await;
        }
    })
    .await
    .unwrap();
    decoded(
        h.app(),
        json_req("POST", path, synthetic_manifest()),
        StatusCode::SERVICE_UNAVAILABLE,
    )
    .await;
    task.abort();
    let _ = task.await;
}
#[tokio::test]
async fn credentials_and_policy_are_checked_before_polling_upload() {
    let h = Harness::new(Default::default());
    for (token, ack, expected) in [
        (None, None, StatusCode::UNAUTHORIZED),
        (
            Some("invalid"),
            Some(POLICY_VERSION),
            StatusCode::UNAUTHORIZED,
        ),
        (Some(TOKEN_A), None, StatusCode::PRECONDITION_REQUIRED),
        (
            Some(TOKEN_A),
            Some("old-policy"),
            StatusCode::PRECONDITION_REQUIRED,
        ),
    ] {
        let polls = Arc::new(AtomicUsize::new(0));
        let mut request = upload_request(counted_pending(polls.clone()), ack);
        request.headers_mut().remove("authorization");
        if let Some(token) = token {
            request
                .headers_mut()
                .insert("authorization", format!("Bearer {token}").parse().unwrap());
        }
        decoded(h.app(), request, expected).await;
        assert_eq!(polls.load(Ordering::SeqCst), 0);
    }
    let mut request = upload_request(Body::empty(), Some(POLICY_VERSION));
    request
        .headers_mut()
        .append("x-hemo-data-policy-ack", POLICY_VERSION.parse().unwrap());
    decoded(h.app(), request, StatusCode::PRECONDITION_REQUIRED).await;
    let policy = decoded(
        h.app(),
        req("GET", "/v1/data-policy", None, Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(policy["publication_unit"], "individual_deidentified_case");
    assert!(
        policy["disclosure"]
            .as_str()
            .unwrap()
            .contains("does not delete")
    );
    assert!(
        policy["raw_input_handling"]
            .as_str()
            .unwrap()
            .contains("outlive")
    );
}
#[tokio::test]
async fn transport_limits_apply_to_chunked_bodies_duplicates_and_upload_deadlines() {
    let h = Harness::new(ApiOptions {
        upload_bytes: 1024,
        upload_timeout: Duration::from_millis(20),
        ..Default::default()
    });
    let body = multipart(&[("mesh", &vec![0u8; 2000])]);
    let chunks = body
        .chunks(113)
        .map(|c| Ok::<_, std::io::Error>(Bytes::copy_from_slice(c)))
        .collect::<Vec<_>>();
    decoded(
        h.app(),
        upload_request(
            Body::from_stream(futures_util::stream::iter(chunks)),
            Some(POLICY_VERSION),
        ),
        StatusCode::PAYLOAD_TOO_LARGE,
    )
    .await;
    decoded(
        h.app(),
        upload_request(
            Body::from(multipart(&[("options", b"{}"), ("options", b"{}")])),
            Some(POLICY_VERSION),
        ),
        StatusCode::BAD_REQUEST,
    )
    .await;
    let polls = Arc::new(AtomicUsize::new(0));
    decoded(
        h.app(),
        upload_request(counted_pending(polls.clone()), Some(POLICY_VERSION)),
        StatusCode::REQUEST_TIMEOUT,
    )
    .await;
    assert!(polls.load(Ordering::SeqCst) > 0);
    assert!(h.repository.list(None, 100).unwrap().is_empty());
}
#[tokio::test]
async fn foreign_sessions_are_hidden_and_delete_retains_one_public_case() {
    let h = Harness::new(Default::default());
    let twin = h.insert();
    for method in ["GET", "DELETE"] {
        let foreign = decoded(
            h.app(),
            req(
                method,
                &format!("/v1/twins/{twin}"),
                Some(TOKEN_B),
                Body::empty(),
            ),
            StatusCode::NOT_FOUND,
        )
        .await;
        let missing = decoded(
            h.app(),
            req(
                method,
                &format!("/v1/twins/{}", Uuid::new_v4()),
                Some(TOKEN_B),
                Body::empty(),
            ),
            StatusCode::NOT_FOUND,
        )
        .await;
        assert_eq!(foreign, missing);
    }
    let close = decoded(
        h.app(),
        req(
            "DELETE",
            &format!("/v1/twins/{twin}"),
            Some(TOKEN_A),
            Body::empty(),
        ),
        StatusCode::OK,
    )
    .await;
    let retry = decoded(
        h.app(),
        req(
            "DELETE",
            &format!("/v1/twins/{twin}"),
            Some(TOKEN_A),
            Body::empty(),
        ),
        StatusCode::OK,
    )
    .await;
    assert_eq!(close["state"], retry["state"]);
    assert_eq!(close["state"]["kind"], "published");
    let case = close["state"]["receipt"]["case_id"].as_str().unwrap();
    assert_ne!(case, twin.to_string());
    let public = decoded(
        h.app(),
        req(
            "GET",
            &format!("/v1/dataset/cases/{case}"),
            None,
            Body::empty(),
        ),
        StatusCode::OK,
    )
    .await;
    let public_text = public.to_string();
    assert!(!public_text.contains(&twin.to_string()));
    assert!(!public_text.contains(&h.owner.as_uuid().to_string()));
    let list = decoded(
        h.app(),
        req("GET", "/v1/dataset/cases?limit=1", None, Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(list["cases"], json!([case]));
    decoded(
        h.app(),
        req("GET", "/v1/dataset/cases?limit=1001", None, Body::empty()),
        StatusCode::BAD_REQUEST,
    )
    .await;
    h.clock.set_ms(300_001);
    h.api.registry().sweep().unwrap();
    decoded(
        h.app(),
        req(
            "GET",
            &format!("/v1/twins/{twin}"),
            Some(TOKEN_A),
            Body::empty(),
        ),
        StatusCode::NOT_FOUND,
    )
    .await;
    decoded(
        h.app(),
        req(
            "GET",
            &format!("/v1/dataset/cases/{case}"),
            None,
            Body::empty(),
        ),
        StatusCode::OK,
    )
    .await;
}
#[tokio::test]
async fn actual_http_mesh_creation_simulation_export_and_publication() {
    let h = Harness::new(Default::default());
    let base = common::twin();
    let surface = base.active_revision().surface();
    let payload = BufferVisualizationExporter
        .export(
            surface.mesh(),
            &VertexFields::default(),
            ExportOptions {
                format: ExportFormat::Glb,
                compression: Compression::None,
                maximum_bytes: 1_000_000,
            },
        )
        .unwrap();
    let options = json!({"mesh_format":"glb","geometry_units":"metres","inlet_boundary":0,"data_origin":"synthetic_fixture","wall":{"young_modulus_pa":300000.0,"thickness_mm":0.2,"poisson_ratio":0.5},"inflow":{"kind":"constant_cardiac_output"},"venous_pressure_mmhg":5.0,"proximal_resistance_fraction":0.1}).to_string();
    let clinical = br#"{"systolic_bp_mmhg":120,"diastolic_bp_mmhg":80,"heart_rate_bpm":70,"cardiac_output_l_min":0.5,"cardiac_output_origin":"estimated"}"#;
    let create = decoded(
        h.app(),
        upload_request(
            Body::from(multipart(&[
                ("mesh", &payload.bytes),
                ("clinical", clinical),
                ("options", options.as_bytes()),
            ])),
            Some(POLICY_VERSION),
        ),
        StatusCode::CREATED,
    )
    .await;
    let twin = create["twin_id"].as_str().unwrap();
    let run = decoded(
        h.app(),
        json_req(
            "POST",
            &format!("/v1/twins/{twin}/simulate"),
            json!({"solver":"wave1d","duration_seconds":0.002,"sample_interval_seconds":0.001}),
        ),
        StatusCode::OK,
    )
    .await;
    assert_eq!(run["solver"], "wave1d");
    assert_eq!(run["frame_count"], 3);
    let page = decoded(
        h.app(),
        req(
            "GET",
            &format!("/v1/twins/{twin}/result?limit=1"),
            Some(TOKEN_A),
            Body::empty(),
        ),
        StatusCode::OK,
    )
    .await;
    assert_eq!(page["next_offset"], 1);
    assert_eq!(page["frames"].as_array().unwrap().len(), 1);
    decoded(
        h.app(),
        req(
            "GET",
            &format!("/v1/twins/{twin}/result?offset=1"),
            Some(TOKEN_A),
            Body::empty(),
        ),
        StatusCode::BAD_REQUEST,
    )
    .await;
    decoded(
        h.app(),
        req(
            "GET",
            &format!("/v1/twins/{twin}/result?offset=1&run_id={}", Uuid::new_v4()),
            Some(TOKEN_A),
            Body::empty(),
        ),
        StatusCode::CONFLICT,
    )
    .await;
    let response = h
        .app()
        .oneshot(req(
            "GET",
            &format!("/v1/twins/{twin}/geometry"),
            Some(TOKEN_A),
            Body::empty(),
        ))
        .await
        .unwrap();
    assert_eq!(response.status(), StatusCode::OK);
    assert_eq!(response.headers()["content-type"], "model/gltf-binary");
    assert_eq!(response.headers()["x-hemo-fields"], "none");
    assert_eq!(
        &to_bytes(response.into_body(), 1_000_000).await.unwrap()[..4],
        b"glTF"
    );
    let close = decoded(
        h.app(),
        req(
            "DELETE",
            &format!("/v1/twins/{twin}"),
            Some(TOKEN_A),
            Body::empty(),
        ),
        StatusCode::OK,
    )
    .await;
    let case_id = close["state"]["receipt"]["case_id"].as_str().unwrap();
    let case = decoded(
        h.app(),
        req(
            "GET",
            &format!("/v1/dataset/cases/{case_id}"),
            None,
            Body::empty(),
        ),
        StatusCode::OK,
    )
    .await;
    assert!(!case.to_string().contains("PATIENT-SENTINEL"));
    assert_eq!(case["origin"], "synthetic_fixture");
    assert_eq!(case["simulations"][0]["solver"], "wave1d");
}
#[tokio::test]
async fn intervention_atomicity_strict_fields_and_unsupported_features() {
    let h = Harness::new(Default::default());
    let twin = h.insert();
    let initial = h
        .api
        .registry()
        .read(twin, h.owner, |t| t.active_revision().id())
        .unwrap();
    let action = json!({"kind":"occlude","branch_id":0,"restriction":{"kind":"resistance_multiplier","multiplier":2.0}});
    decoded(h.app(), json_req("POST", &format!("/v1/twins/{twin}/intervene"), json!({"interventions":[action.clone(),{"kind":"occlude","branch_id":999,"restriction":{"kind":"closed"}}]})), StatusCode::UNPROCESSABLE_ENTITY).await;
    assert_eq!(
        initial,
        h.api
            .registry()
            .read(twin, h.owner, |t| t.active_revision().id())
            .unwrap()
    );
    decoded(
        h.app(),
        json_req(
            "POST",
            &format!("/v1/twins/{twin}/intervene"),
            json!({"interventions":[action]}),
        ),
        StatusCode::OK,
    )
    .await;
    assert_ne!(
        initial,
        h.api
            .registry()
            .read(twin, h.owner, |t| t.active_revision().id())
            .unwrap()
    );
    decoded(
        h.app(),
        json_req(
            "POST",
            &format!("/v1/twins/{twin}/simulate"),
            json!({"solver":"neural3d","duration_seconds":1,"sample_interval_seconds":0.01}),
        ),
        StatusCode::NOT_IMPLEMENTED,
    )
    .await;
    let error = decoded(h.app(), json_req("POST", &format!("/v1/twins/{twin}/simulate"), json!({"solver":"wave1d","duration_seconds":1,"sample_interval_seconds":0.01,"patient_name":"SECRET-SENTINEL"})), StatusCode::BAD_REQUEST).await;
    assert!(!error.to_string().contains("SECRET-SENTINEL"));
    decoded(
        h.app(),
        json_req(
            "POST",
            &format!("/v1/twins/{twin}/intervene"),
            json!({"interventions":[{"kind":"bypass_graft"}]}),
        ),
        StatusCode::BAD_REQUEST,
    )
    .await;
}
#[tokio::test]
async fn bypass_contract_batch_rollback_simulation_and_retention() {
    let h = Harness::new(Default::default());
    let id = h.insert();
    let prefix = format!("/v1/twins/{id}");
    let status = || req("GET", &prefix, Some(TOKEN_A), Body::empty());
    let original = decoded(h.app(), status(), StatusCode::OK).await;
    let parameters: Value = serde_json::from_str(include_str!(
        "../../hemo-service/tests/fixtures/bypass-parameters.json"
    ))
    .unwrap();
    let action = json!({"kind":"bypass_graft","parameters":parameters});
    let batch = json!({"interventions":[action.clone()]});
    let schema = &contract::document()["paths"]["/v1/twins/{id}/intervene"]["post"]["requestBody"]
        ["content"]["application/json"]["schema"];
    contract::assert_valid(schema, &batch);
    for path in [
        "/interventions/0/parameters",
        "/interventions/0/parameters/proximal",
        "/interventions/0/parameters/effective_wall",
    ] {
        let mut bad = batch.clone();
        bad.pointer_mut(path).unwrap()["patient_name"] = json!("SECRET-SENTINEL");
        assert!(!contract::validator(schema).is_valid(&bad));
        let error = decoded(
            h.app(),
            json_req("POST", &format!("{prefix}/intervene"), bad),
            StatusCode::BAD_REQUEST,
        )
        .await;
        assert!(!error.to_string().contains("SECRET-SENTINEL"));
    }
    decoded(h.app(), json_req("POST", &format!("{prefix}/intervene"), json!({"interventions":[action,{"kind":"occlude","branch_id":999,"restriction":{"kind":"closed"}}]})), StatusCode::UNPROCESSABLE_ENTITY).await;
    assert_eq!(decoded(h.app(), status(), StatusCode::OK).await, original);
    let revised = decoded(
        h.app(),
        json_req("POST", &format!("{prefix}/intervene"), batch),
        StatusCode::OK,
    )
    .await;
    assert_ne!(revised["revision_id"], original["twin"]["revision_id"]);
    let current = decoded(h.app(), status(), StatusCode::OK).await;
    assert_eq!(current["twin"]["branches"].as_array().unwrap().len(), 4);
    let expanded = decoded(h.app(), json_req("POST", &format!("{prefix}/intervene"), json!({"interventions":[{"kind":"angioplasty","branch_id":3,"center_s":0.5,"balloon_length_mm":10,"nominal_radius_mm":0.8,"blend_mm":0,"retained_fraction":0.5}]})), StatusCode::OK).await;
    assert_ne!(expanded["revision_id"], revised["revision_id"]);
    assert_eq!(
        decoded(h.app(), status(), StatusCode::OK).await["twin"]["branches"]
            .as_array()
            .unwrap()
            .len(),
        4
    );
    let run = decoded(
        h.app(),
        json_req(
            "POST",
            &format!("{prefix}/simulate"),
            json!({"solver":"wave1d","duration_seconds":0.01,"sample_interval_seconds":0.002}),
        ),
        StatusCode::OK,
    )
    .await;
    assert_eq!(run["revision_id"], expanded["revision_id"]);
    let frames = decoded(
        h.app(),
        req(
            "GET",
            &format!("{prefix}/result"),
            Some(TOKEN_A),
            Body::empty(),
        ),
        StatusCode::OK,
    )
    .await;
    assert!(
        frames["frames"]
            .as_array()
            .unwrap()
            .iter()
            .all(|f| f["branches"].as_array().unwrap().len() == 4)
    );
    let export = h
        .app()
        .oneshot(req(
            "GET",
            &format!("{prefix}/geometry"),
            Some(TOKEN_A),
            Body::empty(),
        ))
        .await
        .unwrap();
    assert_eq!(export.status(), StatusCode::OK);
    assert_eq!(
        &to_bytes(export.into_body(), 2_000_000).await.unwrap()[..4],
        b"glTF"
    );
    let closed = decoded(
        h.app(),
        req("DELETE", &prefix, Some(TOKEN_A), Body::empty()),
        StatusCode::OK,
    )
    .await;
    let case_id = closed["state"]["receipt"]["case_id"].as_str().unwrap();
    let retained = decoded(
        h.app(),
        req(
            "GET",
            &format!("/v1/dataset/cases/{case_id}"),
            None,
            Body::empty(),
        ),
        StatusCode::OK,
    )
    .await;
    assert_eq!(retained["vessels"].as_array().unwrap().len(), 4);
    assert_eq!(retained["interventions"].as_array().unwrap().len(), 2);
    assert_eq!(retained["interventions"][0]["kind"], "bypass_graft");
    assert_eq!(
        retained["simulations"][0]["branch_results"]
            .as_array()
            .unwrap()
            .len(),
        4
    );
    for private in [
        id.to_string(),
        revised["revision_id"].as_str().unwrap().to_owned(),
        "control_points_mm".into(),
    ] {
        assert!(!retained.to_string().contains(&private));
    }
}
#[tokio::test]
async fn resection_contract_rollback_sealed_status_repeat_cut_and_retention() {
    let h = Harness::new(Default::default());
    let id = h.insert();
    let prefix = format!("/v1/twins/{id}");
    let status = || req("GET", &prefix, Some(TOKEN_A), Body::empty());
    let original = decoded(h.app(), status(), StatusCode::OK).await;
    assert_eq!(
        original["twin"]["terminals"],
        json!([
            {"branch_id":0,"at_end":false,"sealed_by_resection":false,"condition":"flow"},
            {"branch_id":0,"at_end":true,"sealed_by_resection":false,"condition":"rcr"}
        ])
    );
    let parameters: Value = serde_json::from_str(include_str!(
        "../../hemo-service/tests/fixtures/resection-parameters.json"
    ))
    .unwrap();
    let action = json!({"kind":"resection","parameters":parameters});
    let batch = json!({"interventions":[action.clone()]});
    let schema = &contract::document()["paths"]["/v1/twins/{id}/intervene"]["post"]["requestBody"]
        ["content"]["application/json"]["schema"];
    contract::assert_valid(schema, &batch);
    for path in [
        "/interventions/0/parameters",
        "/interventions/0/parameters/planes/0",
    ] {
        let mut bad = batch.clone();
        bad.pointer_mut(path).unwrap()["patient_name"] = json!("SECRET-SENTINEL");
        assert!(!contract::validator(schema).is_valid(&bad));
        let error = decoded(
            h.app(),
            json_req("POST", &format!("{prefix}/intervene"), bad),
            StatusCode::BAD_REQUEST,
        )
        .await;
        assert!(!error.to_string().contains("SECRET-SENTINEL"));
    }
    for planes in [
        json!([]),
        json!(vec![parameters["planes"][0].clone(); 65]),
        json!([{"point_mm":[0,0,25.13],"normal":[0,0,0]}]),
        json!([{"point_mm":[0,0,-1],"normal":[0,0,1]}]),
    ] {
        decoded(
            h.app(),
            json_req(
                "POST",
                &format!("{prefix}/intervene"),
                json!({"interventions":[{"kind":"resection","parameters":{"planes":planes}}]}),
            ),
            StatusCode::UNPROCESSABLE_ENTITY,
        )
        .await;
    }
    decoded(h.app(),json_req("POST",&format!("{prefix}/intervene"),json!({"interventions":[action,{"kind":"occlude","branch_id":999,"restriction":{"kind":"closed"}}]})),StatusCode::UNPROCESSABLE_ENTITY).await;
    assert_eq!(decoded(h.app(), status(), StatusCode::OK).await, original);
    let revised = decoded(
        h.app(),
        json_req("POST", &format!("{prefix}/intervene"), batch),
        StatusCode::OK,
    )
    .await;
    let current = decoded(h.app(), status(), StatusCode::OK).await;
    assert_eq!(current["twin"]["revision_id"], revised["revision_id"]);
    assert_eq!(
        current["twin"]["terminals"][1],
        json!({"branch_id":0,"at_end":true,"sealed_by_resection":true,"condition":"closed"})
    );
    assert_eq!(
        current["twin"]["terminals"][0],
        original["twin"]["terminals"][0]
    );
    assert_eq!(
        current["twin"]["model"]["outlets"],
        "sealed_cuts_and_retained_original_conditions"
    );
    let second = json!({"interventions":[{"kind":"resection","parameters":{"planes":[{"point_mm":[0,0,14.87],"normal":[0,0,-1]}]}}]});
    let revised = decoded(
        h.app(),
        json_req("POST", &format!("{prefix}/intervene"), second),
        StatusCode::OK,
    )
    .await;
    let current = decoded(h.app(), status(), StatusCode::OK).await;
    assert!(
        current["twin"]["terminals"]
            .as_array()
            .unwrap()
            .iter()
            .all(|t| t["sealed_by_resection"] == true && t["condition"] == "closed")
    );
    let expanded = decoded(h.app(),json_req("POST",&format!("{prefix}/intervene"),json!({"interventions":[{"kind":"stent","branch_id":0,"start_s":0.2,"end_s":0.8,"target_radius_mm":1.8,"blend_mm":0,"effective_wall":{"young_modulus_pa":600000,"thickness_mm":0.2,"poisson_ratio":0.5}}]})),StatusCode::OK).await;
    assert_ne!(expanded["revision_id"], revised["revision_id"]);
    assert_eq!(
        decoded(h.app(), status(), StatusCode::OK).await["twin"]["terminals"],
        current["twin"]["terminals"]
    );
    let run = decoded(
        h.app(),
        json_req(
            "POST",
            &format!("{prefix}/simulate"),
            json!({"solver":"wave1d","duration_seconds":0.01,"sample_interval_seconds":0.002}),
        ),
        StatusCode::OK,
    )
    .await;
    assert_eq!(run["revision_id"], expanded["revision_id"]);
    assert_eq!(run["external_volume_in_m3"], 0.0);
    assert_eq!(run["distal_volume_out_m3"], 0.0);
    assert!(run["volume_balance_error_m3"].as_f64().unwrap().abs() < 1e-18);
    let before_failure = decoded(h.app(), status(), StatusCode::OK).await;
    let mut invalid_graft: Value = serde_json::from_str(include_str!(
        "../../hemo-service/tests/fixtures/bypass-parameters.json"
    ))
    .unwrap();
    invalid_graft["proximal"]["branch_id"] = json!(999);
    decoded(
        h.app(),
        json_req(
            "POST",
            &format!("{prefix}/intervene"),
            json!({"interventions":[{"kind":"bypass_graft","parameters":invalid_graft}]}),
        ),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    assert_eq!(
        decoded(h.app(), status(), StatusCode::OK).await,
        before_failure
    );
    let exported = h
        .app()
        .oneshot(req(
            "GET",
            &format!("{prefix}/geometry"),
            Some(TOKEN_A),
            Body::empty(),
        ))
        .await
        .unwrap();
    assert_eq!(exported.status(), StatusCode::OK);
    assert_eq!(
        &to_bytes(exported.into_body(), 2_000_000).await.unwrap()[..4],
        b"glTF"
    );
    let closed = decoded(
        h.app(),
        req("DELETE", &prefix, Some(TOKEN_A), Body::empty()),
        StatusCode::OK,
    )
    .await;
    let case_id = closed["state"]["receipt"]["case_id"].as_str().unwrap();
    let case = decoded(
        h.app(),
        req(
            "GET",
            &format!("/v1/dataset/cases/{case_id}"),
            None,
            Body::empty(),
        ),
        StatusCode::OK,
    )
    .await;
    assert_eq!(case["interventions"].as_array().unwrap().len(), 3);
    assert!(
        case["interventions"]
            .as_array()
            .unwrap()
            .iter()
            .all(|i| i["kind"] == "resection" || i["kind"] == "stent")
    );
    assert_eq!(case["simulations"].as_array().unwrap().len(), 1);
    for private in [
        id.to_string(),
        revised["revision_id"].as_str().unwrap().to_owned(),
        "point_mm".into(),
        "normal".into(),
        "planes".into(),
    ] {
        assert!(!case.to_string().contains(&private));
    }
    let capabilities = decoded(
        h.app(),
        req("GET", "/v1/capabilities", None, Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert!(
        capabilities["solvers"]
            .as_array()
            .unwrap()
            .contains(&json!("coupled0d1d"))
    );
    for kind in ["bypass_graft", "resection"] {
        assert!(
            capabilities["interventions"]
                .as_array()
                .unwrap()
                .contains(&json!(kind))
        );
    }
}
#[tokio::test]
async fn saturated_compute_leaves_cancellation_and_status_capacity() {
    let h = Harness::new(ApiOptions {
        work_parallelism: 1,
        request_parallelism: 1,
        ..Default::default()
    });
    let twin = h.insert();
    let job = h.api.registry().prepare_simulation(twin, h.owner).unwrap();
    let polls = Arc::new(AtomicUsize::new(0));
    let app = h.app();
    let body = counted_pending(polls.clone());
    let task = tokio::spawn(async move {
        app.oneshot(upload_request(body, Some(POLICY_VERSION)))
            .await
    });
    tokio::time::timeout(Duration::from_secs(2), async {
        while polls.load(Ordering::SeqCst) == 0 {
            tokio::task::yield_now().await;
        }
    })
    .await
    .unwrap();
    decoded(
        h.app(),
        upload_request(Body::empty(), Some(POLICY_VERSION)),
        StatusCode::SERVICE_UNAVAILABLE,
    )
    .await;
    decoded(
        h.app(),
        req(
            "GET",
            &format!("/v1/twins/{twin}"),
            Some(TOKEN_A),
            Body::empty(),
        ),
        StatusCode::OK,
    )
    .await;
    let cancel = decoded(
        h.app(),
        req(
            "DELETE",
            &format!("/v1/twins/{twin}/simulation"),
            Some(TOKEN_A),
            Body::empty(),
        ),
        StatusCode::OK,
    )
    .await;
    assert_eq!(cancel["cancel_requested"], true);
    assert!(job.is_cancelled());
    task.abort();
    let _ = task.await;
    decoded(
        h.app(),
        upload_request(Body::empty(), Some(POLICY_VERSION)),
        StatusCode::BAD_REQUEST,
    )
    .await;
}
#[tokio::test]
async fn shutdown_finalizes_and_rejects_new_admission() {
    let h = Harness::new(Default::default());
    let twin = h.insert();
    let statuses = h.api.shutdown().await.unwrap();
    assert_eq!(statuses.len(), 1);
    assert_eq!(h.repository.list(None, 100).unwrap().len(), 1);
    decoded(
        h.app(),
        req(
            "GET",
            &format!("/v1/twins/{twin}"),
            Some(TOKEN_A),
            Body::empty(),
        ),
        StatusCode::SERVICE_UNAVAILABLE,
    )
    .await;
    decoded(
        h.app(),
        upload_request(Body::empty(), Some(POLICY_VERSION)),
        StatusCode::SERVICE_UNAVAILABLE,
    )
    .await;
}

#[tokio::test]
async fn exact_expiry_finalizes_before_geometry_can_be_read() {
    let h = Harness::new(Default::default());
    let twin = h.insert();
    h.clock.set_ms(900_000);
    decoded(
        h.app(),
        req(
            "GET",
            &format!("/v1/twins/{twin}/geometry"),
            Some(TOKEN_A),
            Body::empty(),
        ),
        StatusCode::GONE,
    )
    .await;
    let status = decoded(
        h.app(),
        req(
            "GET",
            &format!("/v1/twins/{twin}"),
            Some(TOKEN_A),
            Body::empty(),
        ),
        StatusCode::OK,
    )
    .await;
    assert_eq!(status["state"]["kind"], "published");
    assert_eq!(status["state"]["reason"], "expired");
    assert_eq!(h.repository.list(None, 100).unwrap().len(), 1);
}

#[tokio::test]
async fn response_buffers_keep_admission_capacity_until_released() {
    let h = Harness::new(ApiOptions {
        request_parallelism: 1,
        ..Default::default()
    });
    let response = h
        .app()
        .oneshot(req("GET", "/v1/data-policy", None, Body::empty()))
        .await
        .unwrap();
    assert_eq!(response.status(), StatusCode::OK);
    decoded(
        h.app(),
        req("GET", "/v1/data-policy", None, Body::empty()),
        StatusCode::SERVICE_UNAVAILABLE,
    )
    .await;
    drop(response);
    decoded(
        h.app(),
        req("GET", "/v1/data-policy", None, Body::empty()),
        StatusCode::OK,
    )
    .await;
}

#[tokio::test]
async fn after_effect_publication_error_returns_pending_then_same_receipt() {
    struct AfterEffect {
        file: FileDataset,
        calls: AtomicUsize,
    }
    impl DatasetRepository for AfterEffect {
        fn put(
            &self,
            case: &hemo_dataset::DeidentifiedCase,
        ) -> Result<hemo_dataset::Receipt, hemo_dataset::StoreError> {
            let receipt = self.file.put(case)?;
            if self.calls.fetch_add(1, Ordering::SeqCst) == 0 {
                return Err(std::io::Error::other("PRIVATE-STORAGE-PATH").into());
            }
            Ok(receipt)
        }
        fn get_json(&self, id: Uuid) -> Result<Vec<u8>, hemo_dataset::StoreError> {
            self.file.get_json(id)
        }
        fn list(
            &self,
            after: Option<Uuid>,
            limit: usize,
        ) -> Result<Vec<Uuid>, hemo_dataset::StoreError> {
            self.file.list(after, limit)
        }
    }
    let dir = tempfile::tempdir().unwrap();
    let repository = Arc::new(AfterEffect {
        file: FileDataset::open(dir.path().join("public")).unwrap(),
        calls: AtomicUsize::new(0),
    });
    let owner = OwnerId::default();
    let auth = StaticTokens::new(vec![(TOKEN_A.to_owned().into(), owner)]).unwrap();
    let api = Api::new(
        repository.clone(),
        Arc::new(FileOutbox::open(dir.path().join("outbox")).unwrap()),
        Arc::new(hemo_dataset::FileCheckpoints::open(dir.path().join("checkpoints")).unwrap()),
        Arc::new(auth),
        Arc::new(common::ManualClock::default()),
        Default::default(),
    )
    .unwrap();
    let twin = api
        .registry()
        .insert(owner, common::twin(), common::context())
        .unwrap();
    let pending = decoded(
        api.router(),
        req(
            "DELETE",
            &format!("/v1/twins/{twin}"),
            Some(TOKEN_A),
            Body::empty(),
        ),
        StatusCode::ACCEPTED,
    )
    .await;
    assert_eq!(pending["state"]["kind"], "closing");
    assert_eq!(pending["state"]["durably_staged"], true);
    assert!(!pending.to_string().contains("PRIVATE-STORAGE-PATH"));
    let published = decoded(
        api.router(),
        req(
            "DELETE",
            &format!("/v1/twins/{twin}"),
            Some(TOKEN_A),
            Body::empty(),
        ),
        StatusCode::OK,
    )
    .await;
    assert_eq!(
        published["state"]["receipt"]["case_id"],
        pending["state"]["case_id"]
    );
    assert_eq!(repository.list(None, 100).unwrap().len(), 1);
}

#[tokio::test]
async fn stream_observation_is_nonblocking_and_never_refreshes_expiry_or_runs_storage() {
    let h = Harness::new(Default::default());
    let twin = h.insert();
    let registry = h.api.registry().clone();
    let owner = h.owner;
    let (started, receive_started) = tokio::sync::oneshot::channel();
    let (release, receive_release) = std::sync::mpsc::channel();
    let worker = std::thread::spawn(move || {
        registry
            .read(twin, owner, |_| {
                started.send(()).unwrap();
                receive_release.recv().unwrap();
            })
            .unwrap()
    });
    receive_started.await.unwrap();
    assert!(h.api.registry().observe(twin, h.owner).unwrap().is_none());
    release.send(()).unwrap();
    worker.join().unwrap();
    assert!(h.api.registry().observe(twin, h.owner).unwrap().is_some());
    assert!(matches!(
        h.api.registry().observe(twin, OwnerId::default()),
        Err(hemo_lifecycle::SessionError::NotFound)
    ));
    h.clock.set_ms(899_999);
    assert!(h.api.registry().observe(twin, h.owner).unwrap().is_some());
    h.clock.set_ms(900_000);
    assert!(matches!(
        h.api.registry().observe(twin, h.owner),
        Err(hemo_lifecycle::SessionError::Expired)
    ));
    assert!(h.repository.list(None, 100).unwrap().is_empty());
    h.api.registry().sweep().unwrap();
    assert_eq!(h.repository.list(None, 100).unwrap().len(), 1);
}

#[tokio::test]
async fn served_contract_uses_host_limits_and_public_policy_and_documents_ticket() {
    let options = ApiOptions {
        json_bytes: 1024,
        upload_bytes: 50000,
        ..Default::default()
    };
    let h = Harness::new(options);
    let doc = decoded(
        h.app(),
        req("GET", "/v1/openapi.json", None, Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(doc, hemo_api::openapi::document(options));
    assert_eq!(doc["x-hemo-limits"]["json_bytes"], 1024);
    assert_eq!(
        doc["x-hemo-data-policy"],
        json!(hemo_dataset::policy::current_policy())
    );
    decoded(
        h.app(),
        req("GET", "/v1/capabilities", None, Body::empty()),
        StatusCode::OK,
    )
    .await;
    let schema = decoded(
        h.app(),
        req("GET", "/v1/dataset/schema", None, Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(schema, json!(hemo_dataset::json_schema()));
    let id = h.insert();
    let path = format!("/v1/twins/{id}/stream-ticket");
    let ticket = decoded(
        h.app(),
        req("POST", &path, Some(TOKEN_A), Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(ticket["single_use"], true);
    decoded(
        h.app(),
        req("POST", &path, Some(TOKEN_A), Body::from("{}")),
        StatusCode::BAD_REQUEST,
    )
    .await;
    h.api.shutdown().await.unwrap();
}

#[tokio::test]
async fn checkpoint_failure_is_reported_with_the_live_revision_and_last_durable_receipt() {
    use hemo_dataset::{
        Checkpoint, CheckpointReceipt, CheckpointStore, FileCheckpoints, StoreError,
    };
    use std::sync::atomic::AtomicBool;
    struct Fault {
        inner: FileCheckpoints,
        fail: AtomicBool,
    }
    impl CheckpointStore for Fault {
        fn claim_registry(&self) -> Result<hemo_dataset::CheckpointLease, StoreError> {
            self.inner.claim_registry()
        }
        fn save(
            &self,
            c: &Checkpoint,
            p: Option<&CheckpointReceipt>,
        ) -> Result<CheckpointReceipt, StoreError> {
            if self.fail.load(Ordering::SeqCst) {
                return Err(std::io::Error::from(std::io::ErrorKind::Interrupted).into());
            }
            self.inner.save(c, p)
        }
        fn load(&self, id: Uuid) -> Result<Checkpoint, StoreError> {
            self.inner.load(id)
        }
        fn list(&self, a: Option<Uuid>, n: usize) -> Result<Vec<Uuid>, StoreError> {
            self.inner.list(a, n)
        }
        fn complete(&self, id: Uuid) -> Result<(), StoreError> {
            self.inner.complete(id)
        }
    }
    let dir = tempfile::tempdir().unwrap();
    let owner = OwnerId::default();
    let store = Arc::new(Fault {
        inner: FileCheckpoints::open(dir.path().join("checkpoints")).unwrap(),
        fail: AtomicBool::new(false),
    });
    let api = Api::new(
        Arc::new(FileDataset::open(dir.path().join("dataset")).unwrap()),
        Arc::new(FileOutbox::open(dir.path().join("outbox")).unwrap()),
        store.clone(),
        Arc::new(StaticTokens::new(vec![(TOKEN_A.to_owned().into(), owner)]).unwrap()),
        Arc::new(common::ManualClock::default()),
        Default::default(),
    )
    .unwrap();
    let id = api
        .registry()
        .insert(owner, common::twin(), common::context())
        .unwrap();
    let path = format!("/v1/twins/{id}");
    let before = decoded(
        api.router(),
        req("GET", &path, Some(TOKEN_A), Body::empty()),
        StatusCode::OK,
    )
    .await;
    store.fail.store(true, Ordering::SeqCst);
    let mutation = json!({"interventions":[{"kind":"occlude","branch_id":0,"restriction":{"kind":"resistance_multiplier","multiplier":2.0}}]});
    let response = decoded(
        api.router(),
        json_req("POST", &(path.clone() + "/intervene"), mutation),
        StatusCode::SERVICE_UNAVAILABLE,
    )
    .await;
    assert_eq!(response["error"]["code"], "retention_pending");
    let pending = decoded(
        api.router(),
        req("GET", &path, Some(TOKEN_A), Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(pending["checkpoint"]["pending"], true);
    assert_eq!(
        pending["checkpoint"]["last_durable"],
        before["checkpoint"]["last_durable"]
    );
    assert_ne!(
        pending["twin"]["revision_id"],
        before["twin"]["revision_id"]
    );
    store.fail.store(false, Ordering::SeqCst);
    api.registry().retry_checkpoint(id, owner).unwrap();
    let ready = decoded(
        api.router(),
        req("GET", &path, Some(TOKEN_A), Body::empty()),
        StatusCode::OK,
    )
    .await;
    assert_eq!(ready["checkpoint"]["pending"], false);
    assert_eq!(ready["checkpoint"]["last_durable"]["sequence"], 1);
    assert_eq!(ready["twin"]["revision_id"], pending["twin"]["revision_id"]);
}

#[tokio::test]
async fn closed_circulation_http_outputs_and_retained_provenance() {
    let h = Harness::new(Default::default());
    let circuit: Value = serde_json::from_str(include_str!(
        "../../hemo-service/tests/fixtures/closed-circuit.json"
    ))
    .unwrap();
    let options = json!({"mesh_format":"stl","geometry_units":"metres","inlet_boundary":0,"data_origin":"synthetic_fixture","wall":{"young_modulus_pa":300000,"thickness_mm":0.2,"poisson_ratio":0.5},"inflow":{"kind":"closed_circulation","circuit":circuit}}).to_string();
    let clinical = br#"{"systolic_bp_mmhg":120,"diastolic_bp_mmhg":80,"heart_rate_bpm":75,"cardiac_output_l_min":0.5,"cardiac_output_origin":"estimated"}"#;
    let created = decoded(
        h.app(),
        upload_request(
            Body::from(multipart(&[
                (
                    "mesh",
                    include_bytes!("../../hemo-mcp/tests/fixtures/stenosed-tube.stl"),
                ),
                ("clinical", clinical),
                ("options", options.as_bytes()),
            ])),
            Some(POLICY_VERSION),
        ),
        StatusCode::CREATED,
    )
    .await;
    assert_eq!(created["model"]["solver"], "coupled0d1d");
    let twin = created["twin_id"].as_str().unwrap();
    decoded(
        h.app(),
        json_req(
            "POST",
            &format!("/v1/twins/{twin}/simulate"),
            json!({"solver":"wave1d","duration_seconds":0.02,"sample_interval_seconds":0.01}),
        ),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    let run = decoded(
        h.app(),
        json_req(
            "POST",
            &format!("/v1/twins/{twin}/simulate"),
            json!({"solver":"coupled0d1d","duration_seconds":0.02,"sample_interval_seconds":0.01}),
        ),
        StatusCode::OK,
    )
    .await;
    assert_eq!(run["solver"], "coupled0d1d");
    assert!(
        run["total_circulation_volume_change_m3"]
            .as_f64()
            .unwrap()
            .abs()
            < 1e-15
    );
    let page = decoded(
        h.app(),
        req(
            "GET",
            &format!("/v1/twins/{twin}/result"),
            Some(TOKEN_A),
            Body::empty(),
        ),
        StatusCode::OK,
    )
    .await;
    assert_eq!(
        page["frames"][0]["circuit"]["volumes_m3"]
            .as_array()
            .unwrap()
            .len(),
        2
    );
    assert_ne!(page["frames"][0]["circuit"], page["frames"][2]["circuit"]);
    let close = decoded(
        h.app(),
        req(
            "DELETE",
            &format!("/v1/twins/{twin}"),
            Some(TOKEN_A),
            Body::empty(),
        ),
        StatusCode::OK,
    )
    .await;
    let case_id = close["state"]["receipt"]["case_id"].as_str().unwrap();
    let case = decoded(
        h.app(),
        req(
            "GET",
            &format!("/v1/dataset/cases/{case_id}"),
            None,
            Body::empty(),
        ),
        StatusCode::OK,
    )
    .await;
    assert_eq!(case["simulations"][0]["solver"], "coupled0d1d");
    assert!(case.get("compartments").is_none());
    assert!(!case.to_string().contains("maximum_elastance"));
}

#[tokio::test]
async fn dataset_download_rejects_invalid_custom_repository_bytes_without_leaking_them() {
    use hemo_dataset::{DeidentifiedCase, Receipt, StoreError};
    use std::sync::Mutex;

    struct UntrustedRepository {
        bytes: Mutex<Vec<u8>>,
    }
    impl DatasetRepository for UntrustedRepository {
        fn put(&self, _: &DeidentifiedCase) -> Result<Receipt, StoreError> {
            Err(StoreError::Conflict)
        }
        fn get_json(&self, _: Uuid) -> Result<Vec<u8>, StoreError> {
            Ok(self.bytes.lock().unwrap().clone())
        }
        fn list(&self, _: Option<Uuid>, _: usize) -> Result<Vec<Uuid>, StoreError> {
            Ok(Vec::new())
        }
    }
    let source = Harness::new(ApiOptions::default());
    let twin = source.insert();
    let close = decoded(
        source.app(),
        req(
            "DELETE",
            &format!("/v1/twins/{twin}"),
            Some(TOKEN_A),
            Body::empty(),
        ),
        StatusCode::OK,
    )
    .await;
    let case_id = Uuid::parse_str(close["state"]["receipt"]["case_id"].as_str().unwrap()).unwrap();
    let original = source.repository.get_json(case_id).unwrap();
    let path_on_disk = source
        ._directory
        .path()
        .join("dataset")
        .join(format!("{case_id}.json"));
    let mut corrupted: Value = serde_json::from_slice(&original).unwrap();
    corrupted["patient_name"] = "PRIVATE-SENTINEL".into();
    std::fs::write(&path_on_disk, serde_json::to_vec(&corrupted).unwrap()).unwrap();
    let case_path = format!("/v1/dataset/cases/{case_id}");
    let response = source
        .app()
        .oneshot(req("GET", &case_path, None, Body::empty()))
        .await
        .unwrap();
    assert_eq!(response.status(), StatusCode::SERVICE_UNAVAILABLE);
    let body = to_bytes(response.into_body(), 20_000_000).await.unwrap();
    assert!(!String::from_utf8_lossy(&body).contains("PRIVATE-SENTINEL"));
    std::fs::write(&path_on_disk, &original).unwrap();
    assert_eq!(source.repository.get_json(case_id).unwrap(), original);
    let repository = Arc::new(UntrustedRepository {
        bytes: Mutex::new(original.clone()),
    });
    let dir = tempfile::tempdir().unwrap();
    let auth = StaticTokens::new(vec![(TOKEN_A.to_owned().into(), OwnerId::default())]).unwrap();
    let api = Api::new(
        repository.clone(),
        Arc::new(FileOutbox::open(dir.path().join("outbox")).unwrap()),
        Arc::new(hemo_dataset::FileCheckpoints::open(dir.path().join("checkpoints")).unwrap()),
        Arc::new(auth),
        Arc::new(common::ManualClock::default()),
        ApiOptions::default(),
    )
    .unwrap();
    let path = format!("/v1/dataset/cases/{case_id}");
    let response = api
        .router()
        .oneshot(req("GET", &path, None, Body::empty()))
        .await
        .unwrap();
    assert_eq!(response.status(), StatusCode::OK);
    assert_eq!(
        to_bytes(response.into_body(), 20_000_000)
            .await
            .unwrap()
            .as_ref(),
        original
    );
    let valid: Value = serde_json::from_slice(&original).unwrap();
    let mut extra = valid.clone();
    extra["patient_name"] = "PRIVATE-SENTINEL".into();
    let mut wrong_id = valid.clone();
    wrong_id["case_id"] = Uuid::new_v4().to_string().into();
    let mut unrounded = valid.clone();
    unrounded["inputs"]["cardiac_output_l_min"] = 5.123.into();
    let mut wrong_schema = valid.clone();
    wrong_schema["schema_version"] = 1.into();
    let duplicate = String::from_utf8(original).unwrap().replace(
        "\"engine_version\":",
        "\"engine_version\":\"9.9.9\",\"engine_version\":",
    );
    let mut invalid = vec![b"PRIVATE-SENTINEL".to_vec(), duplicate.into_bytes()];
    invalid.extend(
        [extra, wrong_id, unrounded, wrong_schema]
            .iter()
            .map(|v| serde_json::to_vec(v).unwrap()),
    );
    invalid.push(vec![b' '; 16 * 1024 * 1024 + 1]);
    for bytes in invalid {
        *repository.bytes.lock().unwrap() = bytes;
        let response = api
            .router()
            .oneshot(req("GET", &path, None, Body::empty()))
            .await
            .unwrap();
        assert_eq!(response.status(), StatusCode::SERVICE_UNAVAILABLE);
        let body = to_bytes(response.into_body(), 20_000_000).await.unwrap();
        assert!(!String::from_utf8_lossy(&body).contains("PRIVATE-SENTINEL"));
    }
}
