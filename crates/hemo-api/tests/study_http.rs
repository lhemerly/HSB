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
use hemo_dataset::{
    DatasetRepository, DeidentifiedCase, FileCheckpoints, FileDataset, FileOutbox, Receipt,
    StoreError,
    comparison::FilePairJournal,
    policy::{STUDY_DISCLOSURE, STUDY_POLICY_VERSION},
    study::FileStudyJournal,
};
use hemo_lifecycle::{
    OwnerId, comparison_recovery::ComparisonPublisher, study_recovery::StudyPublisher,
};
use serde_json::{Value, json};
use std::sync::{
    Arc,
    atomic::{AtomicBool, AtomicUsize, Ordering},
};
use tower::ServiceExt;
use uuid::Uuid;

const A: &str = "aaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaaa";
const B: &str = "bbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbbb";
struct FaultRepository {
    inner: FileDataset,
    fail: AtomicBool,
    calls: AtomicUsize,
}
impl DatasetRepository for FaultRepository {
    fn put(&self, case: &DeidentifiedCase) -> std::result::Result<Receipt, StoreError> {
        let n = self.calls.fetch_add(1, Ordering::AcqRel);
        if n == 1 && self.fail.swap(false, Ordering::AcqRel) {
            return Err(std::io::Error::from(std::io::ErrorKind::Interrupted).into());
        }
        self.inner.put(case)
    }
    fn get_json(&self, id: Uuid) -> std::result::Result<Vec<u8>, StoreError> {
        self.inner.get_json(id)
    }
    fn list(
        &self,
        after: Option<Uuid>,
        limit: usize,
    ) -> std::result::Result<Vec<Uuid>, StoreError> {
        self.inner.list(after, limit)
    }
}
struct Harness {
    _dir: tempfile::TempDir,
    api: Api,
    repo: Arc<FaultRepository>,
    owner: OwnerId,
}
impl Harness {
    fn new(enabled: bool, fail: bool) -> Self {
        Self::with_options(enabled, fail, ApiOptions::default())
    }
    fn with_options(enabled: bool, fail: bool, options: ApiOptions) -> Self {
        let dir = tempfile::tempdir().unwrap();
        let repo = Arc::new(FaultRepository {
            inner: FileDataset::open(dir.path().join("dataset")).unwrap(),
            fail: AtomicBool::new(fail),
            calls: AtomicUsize::new(0),
        });
        let repository: Arc<dyn DatasetRepository> = repo.clone();
        let owner = OwnerId::default();
        let auth = Arc::new(
            StaticTokens::new(vec![
                (A.to_owned().into(), owner),
                (B.to_owned().into(), OwnerId::default()),
            ])
            .unwrap(),
        );
        let outbox = Arc::new(FileOutbox::open(dir.path().join("outbox")).unwrap());
        let checkpoints = Arc::new(FileCheckpoints::open(dir.path().join("checkpoints")).unwrap());
        let clock = Arc::new(common::ManualClock::default());
        let api = if enabled {
            let pairs = Arc::new(
                ComparisonPublisher::new(
                    Arc::new(FilePairJournal::open(dir.path().join("pairs")).unwrap()),
                    repository.clone(),
                )
                .unwrap(),
            );
            let studies = Arc::new(
                StudyPublisher::new(
                    Arc::new(FileStudyJournal::open(dir.path().join("studies")).unwrap()),
                    pairs.clone(),
                )
                .unwrap(),
            );
            Api::new_with_studies(
                repository,
                outbox,
                checkpoints,
                auth,
                clock,
                options,
                (pairs, studies),
            )
            .unwrap()
        } else {
            Api::new(repository, outbox, checkpoints, auth, clock, options).unwrap()
        };
        Self {
            _dir: dir,
            api,
            repo,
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

#[tokio::test]
async fn study_pages_enforce_the_export_byte_limit() {
    let h = Harness::with_options(
        true,
        false,
        ApiOptions {
            export_bytes: 1,
            ..Default::default()
        },
    );
    let id = h.insert();
    let uri = format!("/v1/twins/{id}/study");
    let published = call(h.app(), start(&uri, input()), StatusCode::OK).await;
    let study = published["study_id"].as_str().unwrap();
    call(
        h.app(),
        request(
            "GET",
            &format!("{uri}/result?study_id={study}"),
            Some(A),
            None,
        ),
        StatusCode::PAYLOAD_TOO_LARGE,
    )
    .await;
    call(
        h.app(),
        request(
            "GET",
            &format!("{uri}/scenario?study_id={study}&scenario_index=0"),
            Some(A),
            None,
        ),
        StatusCode::PAYLOAD_TOO_LARGE,
    )
    .await;
    call(h.app(), request("GET", &format!("{uri}/frames?study_id={study}&scenario_index=0&scenario=baseline&frame_index=0&section=branches"), Some(A), None), StatusCode::PAYLOAD_TOO_LARGE).await;
    assert_eq!(h.repo.list(None, 10).unwrap().len(), 4);
}
fn request(method: &str, uri: &str, token: Option<&str>, value: Option<Value>) -> Request<Body> {
    let mut b = Request::builder().method(method).uri(uri);
    if let Some(token) = token {
        b = b.header("authorization", format!("Bearer {token}"));
    }
    if value.is_some() {
        b = b.header("content-type", "application/json");
    }
    b.body(value.map_or_else(Body::empty, |v| Body::from(v.to_string())))
        .unwrap()
}
fn start(uri: &str, value: Value) -> Request<Body> {
    let mut r = request("POST", uri, Some(A), Some(value));
    r.headers_mut().insert(
        "x-hemo-study-policy-ack",
        STUDY_POLICY_VERSION.parse().unwrap(),
    );
    r
}
async fn call(app: Router, request: Request<Body>, expected: StatusCode) -> Value {
    let method = request.method().to_string();
    let path = request.uri().path().to_owned();
    let response = app.oneshot(request).await.unwrap();
    let status = response.status();
    let headers = response.headers().clone();
    let bytes = to_bytes(response.into_body(), 1_000_000).await.unwrap();
    assert_eq!(status, expected, "{}", String::from_utf8_lossy(&bytes));
    let body: Value = serde_json::from_slice(&bytes).unwrap();
    contract::response(&method, &path, status.as_u16(), &headers, &body);
    body
}
fn input() -> Value {
    json!({"interventions":[{"kind":"occlude","branch_id":0,"restriction":{"kind":"resistance_multiplier","multiplier":10.0}}],"scenarios":[{"name":"baseline"},{"name":"stress","flow_factor":1.05,"rcr_resistance_factor":1.1,"rcr_compliance_factor":0.9,"venous_pressure_offset_pa":20.0,"capacitor_pressure_offset_pa":10.0,"density_factor":1.1,"viscosity_factor":1.2}],"duration_seconds":0.01,"sample_interval_seconds":0.002})
}

#[tokio::test]
async fn study_disclosure_gate_precedes_body_polling() {
    let h = Harness::new(false, false);
    let id = h.insert();
    let uri = format!("/v1/twins/{id}/study");
    let policy = call(
        h.app(),
        request("GET", "/v1/study-policy", None, None),
        StatusCode::OK,
    )
    .await;
    assert_eq!(policy["version"], STUDY_POLICY_VERSION);
    assert_eq!(policy["disclosure"], STUDY_DISCLOSURE);
    assert_eq!(policy["enabled"], false);
    let polls = Arc::new(AtomicUsize::new(0));
    let counter = polls.clone();
    let body = Body::from_stream(futures_util::stream::poll_fn(move |_| {
        counter.fetch_add(1, Ordering::SeqCst);
        std::task::Poll::<Option<std::result::Result<Bytes, std::io::Error>>>::Pending
    }));
    let r = Request::builder()
        .method("POST")
        .uri(&uri)
        .header("authorization", format!("Bearer {A}"))
        .header("content-type", "application/json")
        .body(body)
        .unwrap();
    call(h.app(), r, StatusCode::PRECONDITION_REQUIRED).await;
    assert_eq!(polls.load(Ordering::SeqCst), 0);
    call(
        h.app(),
        start(&uri, input()),
        StatusCode::SERVICE_UNAVAILABLE,
    )
    .await;
    call(
        h.app(),
        request("GET", &uri, Some(B), None),
        StatusCode::NOT_FOUND,
    )
    .await;
    assert!(h.repo.list(None, 10).unwrap().is_empty());
}

#[tokio::test]
async fn study_retention_results_and_frames_are_owner_scoped_and_repeatable() {
    let h = Harness::new(true, true);
    let id = h.insert();
    let uri = format!("/v1/twins/{id}/study");
    let original = h
        .api
        .registry()
        .read(id, h.owner, |t| {
            (t.active_revision().id().as_uuid(), t.generation())
        })
        .unwrap();
    assert_eq!(
        call(
            h.app(),
            request("GET", "/v1/study-policy", None, None),
            StatusCode::OK
        )
        .await["enabled"],
        true
    );
    let pending = call(h.app(), start(&uri, input()), StatusCode::ACCEPTED).await;
    let study = pending["study_id"].as_str().unwrap();
    assert_eq!(
        call(h.app(), request("GET", &uri, Some(A), None), StatusCode::OK).await["study_id"],
        study
    );
    call(
        h.app(),
        request("GET", &uri, Some(B), None),
        StatusCode::NOT_FOUND,
    )
    .await;
    let result_uri = format!("{uri}/result?study_id={study}&limit=1");
    let pending_uncertainty = json!({"study_id":study,"probabilities":[{"name":"baseline","probability":0.5},{"name":"stress","probability":0.5}]});
    call(
        h.app(),
        request(
            "POST",
            &format!("{uri}/uncertainty"),
            Some(A),
            Some(pending_uncertainty),
        ),
        StatusCode::SERVICE_UNAVAILABLE,
    )
    .await;
    let calls = h.repo.calls.load(Ordering::SeqCst);
    call(
        h.app(),
        request("GET", &result_uri, Some(A), None),
        StatusCode::SERVICE_UNAVAILABLE,
    )
    .await;
    assert_eq!(h.repo.calls.load(Ordering::SeqCst), calls);
    call(
        h.app(),
        request(
            "POST",
            &format!("{uri}/retry"),
            Some(A),
            Some(json!({"study_id":Uuid::new_v4()})),
        ),
        StatusCode::NOT_FOUND,
    )
    .await;
    assert_eq!(h.repo.calls.load(Ordering::SeqCst), calls);
    call(
        h.app(),
        request(
            "POST",
            &format!("{uri}/release"),
            Some(A),
            Some(json!({"study_id":study})),
        ),
        StatusCode::SERVICE_UNAVAILABLE,
    )
    .await;
    let published = call(
        h.app(),
        request(
            "POST",
            &format!("{uri}/retry"),
            Some(A),
            Some(json!({"study_id":study})),
        ),
        StatusCode::OK,
    )
    .await;
    assert_eq!(published, json!({"state":"published","study_id":study}));
    assert_eq!(h.repo.list(None, 10).unwrap().len(), 4);
    let page = call(
        h.app(),
        request("GET", &result_uri, Some(A), None),
        StatusCode::OK,
    )
    .await;
    assert_eq!(
        page,
        call(
            h.app(),
            request("GET", &result_uri, Some(A), None),
            StatusCode::OK
        )
        .await
    );
    assert_eq!(page["source_revision_id"], original.0.to_string());
    assert_eq!(page["source_generation"], original.1);
    assert_eq!(page["scenarios"].as_array().unwrap().len(), 2);
    assert_eq!(page["scenarios"][0]["name"], "baseline");
    assert_eq!(page["scenarios"][1]["name"], "stress");
    let uncertainty_uri = format!("{uri}/uncertainty");
    let probabilities = json!({"study_id":study,"probabilities":[{"name":"stress","probability":0.75},{"name":"baseline","probability":0.25}],"limit":1});
    call(
        h.app(),
        request(
            "POST",
            &uncertainty_uri,
            Some(B),
            Some(probabilities.clone()),
        ),
        StatusCode::NOT_FOUND,
    )
    .await;
    let uncertainty = call(
        h.app(),
        request(
            "POST",
            &uncertainty_uri,
            Some(A),
            Some(probabilities.clone()),
        ),
        StatusCode::OK,
    )
    .await;
    assert_eq!(uncertainty["study_id"], study);
    assert_eq!(uncertainty["probabilities"][0]["name"], "baseline");
    assert_eq!(uncertainty["probabilities"][0]["probability"], 0.25);
    assert_eq!(uncertainty["terminals"].as_array().unwrap().len(), 1);
    assert_eq!(uncertainty["total_terminals"], page["total_terminals"]);
    let next_uncertainty = uncertainty["next_offset"].as_u64().unwrap();
    let mut next_input = probabilities.clone();
    next_input["offset"] = json!(next_uncertainty);
    let next_page = call(
        h.app(),
        request("POST", &uncertainty_uri, Some(A), Some(next_input)),
        StatusCode::OK,
    )
    .await;
    assert_eq!(next_page["offset"], next_uncertainty);
    let bad = json!({"study_id":study,"probabilities":[{"name":"baseline","probability":0.3},{"name":"stress","probability":0.3}]});
    call(
        h.app(),
        request("POST", &uncertainty_uri, Some(A), Some(bad)),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    let next = page["next_offset"].as_u64().unwrap();
    let last = call(
        h.app(),
        request(
            "GET",
            &format!("{uri}/result?study_id={study}&offset={next}&limit=1"),
            Some(A),
            None,
        ),
        StatusCode::OK,
    )
    .await;
    assert_eq!(last["offset"], next);
    assert!(last["next_offset"].is_null());
    let total = page["total_terminals"].as_u64().unwrap();
    let empty = call(
        h.app(),
        request(
            "GET",
            &format!("{uri}/result?study_id={study}&offset={total}&limit=1"),
            Some(A),
            None,
        ),
        StatusCode::OK,
    )
    .await;
    assert!(empty["terminals"].as_array().unwrap().is_empty());
    call(
        h.app(),
        request(
            "GET",
            &format!("{uri}/result?study_id={study}&offset={}&limit=1", total + 1),
            Some(A),
            None,
        ),
        StatusCode::BAD_REQUEST,
    )
    .await;
    call(
        h.app(),
        request(
            "GET",
            &format!("{uri}/scenario?study_id={study}&scenario_index=0&limit=0"),
            Some(A),
            None,
        ),
        StatusCode::BAD_REQUEST,
    )
    .await;
    assert_ne!(
        page["scenarios"][0]["pair_id"],
        page["scenarios"][1]["pair_id"]
    );
    assert!((page["scenarios"][1]["viscosity_pa_s"].as_f64().unwrap() - 0.0048).abs() < 1e-14);
    let a = call(
        h.app(),
        request(
            "GET",
            &format!("{uri}/scenario?study_id={study}&scenario_index=0&limit=100"),
            Some(A),
            None,
        ),
        StatusCode::OK,
    )
    .await;
    let b = call(
        h.app(),
        request(
            "GET",
            &format!("{uri}/scenario?study_id={study}&scenario_index=1&limit=100"),
            Some(A),
            None,
        ),
        StatusCode::OK,
    )
    .await;
    assert_eq!(a["comparison"]["pair_id"], page["scenarios"][0]["pair_id"]);
    assert_eq!(
        b["comparison"]["candidate_revision_id"],
        page["candidate_revision_id"]
    );
    let terminal = &page["terminals"][0]["terminal_id"];
    let value = |v: &Value| {
        v["comparison"]["terminals"]
            .as_array()
            .unwrap()
            .iter()
            .find(|t| &t["terminal_id"] == terminal)
            .unwrap()["pressure_change_pa"]
            .as_f64()
            .unwrap()
    };
    let x = value(&a);
    let y = value(&b);
    assert_eq!(uncertainty["terminals"][0]["terminal_id"], *terminal);
    let weighted = uncertainty["terminals"][0]["pressure_change_pa"]["mean"]
        .as_f64()
        .unwrap();
    assert!((weighted - (0.25 * x + 0.75 * y)).abs() < 1e-10 * weighted.abs().max(1.0));
    assert_eq!(
        page["terminals"][0]["minimum_pressure_change_pa"]
            .as_f64()
            .unwrap(),
        x.min(y)
    );
    assert_eq!(
        page["terminals"][0]["maximum_pressure_change_pa"]
            .as_f64()
            .unwrap(),
        x.max(y)
    );
    let frame = call(h.app(), request("GET", &format!("{uri}/frames?study_id={study}&scenario_index=1&scenario=baseline&frame_index=0&section=branches&limit=1"), Some(A), None), StatusCode::OK).await;
    assert_eq!(frame["study_id"], study);
    assert_eq!(frame["scenario_index"], 1);
    assert_eq!(frame["frame"]["branches"].as_array().unwrap().len(), 1);
    call(
        h.app(),
        request(
            "GET",
            &format!("{uri}/scenario?study_id={study}&scenario_index=2"),
            Some(A),
            None,
        ),
        StatusCode::BAD_REQUEST,
    )
    .await;
    call(h.app(), request("GET", &format!("{uri}/frames?study_id={study}&scenario_index=0&scenario=baseline&frame_index=999&section=branches"), Some(A), None), StatusCode::BAD_REQUEST).await;
    call(
        h.app(),
        request("GET", &result_uri, Some(B), None),
        StatusCode::NOT_FOUND,
    )
    .await;
    assert_eq!(
        h.api
            .registry()
            .read(id, h.owner, |t| (
                t.active_revision().id().as_uuid(),
                t.generation()
            ))
            .unwrap(),
        original
    );
    call(
        h.app(),
        request(
            "POST",
            &format!("{uri}/release"),
            Some(A),
            Some(json!({"study_id":study})),
        ),
        StatusCode::OK,
    )
    .await;
    call(
        h.app(),
        request("GET", &result_uri, Some(A), None),
        StatusCode::NOT_FOUND,
    )
    .await;
    assert_eq!(h.repo.list(None, 10).unwrap().len(), 4);
}

#[tokio::test]
async fn study_rejects_invalid_scenarios_without_retaining_results() {
    let h = Harness::new(true, false);
    let id = h.insert();
    let uri = format!("/v1/twins/{id}/study");
    for scenarios in [
        json!([]),
        json!([{"name":"a","flow_factor":0}]),
        json!([{"name":"same"},{"name":"same"}]),
        json!([{"name":"bad name"}]),
        json!([{"name":"bad","unrecognized":2}]),
    ] {
        let mut body = input();
        body["scenarios"] = scenarios;
        let expected = if body["scenarios"].as_array().unwrap().is_empty()
            || body["scenarios"][0].get("unrecognized").is_some()
        {
            StatusCode::BAD_REQUEST
        } else {
            StatusCode::UNPROCESSABLE_ENTITY
        };
        call(h.app(), start(&uri, body), expected).await;
    }
    let mut invalid_duration = input();
    invalid_duration["duration_seconds"] = json!(0.0);
    call(
        h.app(),
        start(&uri, invalid_duration),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    assert_eq!(
        call(h.app(), request("GET", &uri, Some(A), None), StatusCode::OK).await["state"],
        "idle"
    );
    assert!(h.repo.list(None, 10).unwrap().is_empty());
}

#[tokio::test]
async fn running_study_cancellation_is_owner_and_job_scoped() {
    use hemo_geom::extraction::VoronoiCenterlines;
    use hemo_intervene::{
        CpuDeformer,
        revision::{InterventionEngine, RevisionOptions},
    };
    let h = Harness::new(true, false);
    let id = h.insert();
    let uri = format!("/v1/twins/{id}/study");
    let engine = InterventionEngine::new(
        &CpuDeformer,
        &VoronoiCenterlines,
        RevisionOptions::default(),
    )
    .unwrap();
    let job = h
        .api
        .registry()
        .prepare_study_mapped(
            id,
            h.owner,
            &engine,
            &[],
            |t| {
                Ok(hemo_service::study::build_scenarios(
                    vec![serde_json::from_value(json!({"name":"control"})).unwrap()],
                    t.configuration(),
                )?)
            },
            STUDY_POLICY_VERSION,
        )
        .unwrap();
    let cancellation = job.cancellation_handle();
    let state = call(h.app(), request("GET", &uri, Some(A), None), StatusCode::OK).await;
    let job_id = Uuid::parse_str(state["job_id"].as_str().unwrap()).unwrap();
    let cancel = format!("{uri}?job_id={job_id}");
    call(
        h.app(),
        request("DELETE", &cancel, Some(B), None),
        StatusCode::NOT_FOUND,
    )
    .await;
    assert!(!cancellation.is_cancelled());
    assert_eq!(
        call(
            h.app(),
            request("DELETE", &cancel, Some(A), None),
            StatusCode::OK
        )
        .await,
        json!({"cancel_requested":true})
    );
    assert!(cancellation.is_cancelled());
    drop(job);
    let replacement = h
        .api
        .registry()
        .prepare_study_mapped(
            id,
            h.owner,
            &engine,
            &[],
            |t| {
                Ok(hemo_service::study::build_scenarios(
                    vec![serde_json::from_value(json!({"name":"control"})).unwrap()],
                    t.configuration(),
                )?)
            },
            STUDY_POLICY_VERSION,
        )
        .unwrap();
    let new_handle = replacement.cancellation_handle();
    call(
        h.app(),
        request("DELETE", &cancel, Some(A), None),
        StatusCode::NOT_FOUND,
    )
    .await;
    assert!(!new_handle.is_cancelled());
    drop(replacement);
    let mut duplicate = start(&uri, input());
    duplicate.headers_mut().append(
        "x-hemo-study-policy-ack",
        STUDY_POLICY_VERSION.parse().unwrap(),
    );
    call(h.app(), duplicate, StatusCode::PRECONDITION_REQUIRED).await;
    let mut too_many = input();
    too_many["scenarios"] = json!(
        (0..9)
            .map(|i| json!({"name":format!("s{i}")}))
            .collect::<Vec<_>>()
    );
    call(h.app(), start(&uri, too_many), StatusCode::BAD_REQUEST).await;
    assert!(h.repo.list(None, 10).unwrap().is_empty());
}

#[tokio::test]
async fn closed_circuit_study_rejects_prescribed_changes_and_pages_compartments() {
    let h = Harness::new(true, false);
    let circuit: Value = serde_json::from_str(include_str!(
        "../../hemo-service/tests/fixtures/closed-circuit.json"
    ))
    .unwrap();
    let options = serde_json::from_value(json!({"mesh_format":"stl","geometry_units":"metres","inlet_boundary":0,"data_origin":"synthetic_fixture","wall":{"young_modulus_pa":300000,"thickness_mm":0.2,"poisson_ratio":0.5},"inflow":{"kind":"closed_circulation","circuit":circuit}})).unwrap();
    let clinical = json!({"systolic_bp_mmhg":120,"diastolic_bp_mmhg":80,"heart_rate_bpm":75,"cardiac_output_l_min":0.5,"cardiac_output_origin":"estimated"}).to_string();
    let (twin, context) = hemo_service::inputs::create(
        options,
        include_bytes!("../../hemo-mcp/tests/fixtures/stenosed-tube.stl"),
        clinical.as_bytes(),
        None,
        Default::default(),
        Default::default(),
        Default::default(),
    )
    .unwrap();
    let id = h.api.registry().insert(h.owner, twin, context).unwrap();
    let uri = format!("/v1/twins/{id}/study");
    let mut bad = input();
    bad["interventions"] = json!([]);
    bad["scenarios"] = json!([{"name":"bad","flow_factor":1.1}]);
    call(h.app(), start(&uri, bad), StatusCode::NOT_IMPLEMENTED).await;
    assert!(h.repo.list(None, 10).unwrap().is_empty());
    let mut valid = input();
    valid["interventions"] = json!([]);
    valid["scenarios"] = json!([{"name":"base"},{"name":"changed","circuit_initial_volume_factor":1.01,"circuit_resistance_factor":1.05,"circuit_compliance_factor":1.05,"circuit_elastance_factor":1.05}]);
    let published = call(h.app(), start(&uri, valid), StatusCode::OK).await;
    let study = published["study_id"].as_str().unwrap();
    let configuration_uri = format!("{uri}/configuration?study_id={study}&scenario_index=1");
    let configuration = call(
        h.app(),
        request("GET", &configuration_uri, Some(A), None),
        StatusCode::OK,
    )
    .await;
    assert_eq!(configuration["name"], "changed");
    assert!(
        (configuration["configuration"]["circuit"]["initial_volumes_m3"][0]
            .as_f64()
            .unwrap()
            - 0.000101)
            .abs()
            < 1e-14
    );
    call(
        h.app(),
        request("GET", &configuration_uri, Some(B), None),
        StatusCode::NOT_FOUND,
    )
    .await;
    let frame = call(h.app(), request("GET", &format!("{uri}/frames?study_id={study}&scenario_index=1&scenario=candidate&frame_index=0&section=compartments&limit=1"), Some(A), None), StatusCode::OK).await;
    let baseline = call(h.app(), request("GET", &format!("{uri}/frames?study_id={study}&scenario_index=0&scenario=candidate&frame_index=0&section=compartments&limit=1"), Some(A), None), StatusCode::OK).await;
    let volume = frame["frame"]["compartments"][0]["volume_m3"]
        .as_f64()
        .unwrap();
    let base_volume = baseline["frame"]["compartments"][0]["volume_m3"]
        .as_f64()
        .unwrap();
    assert!((volume - 1.01 * base_volume).abs() < 1e-14);
    assert!(frame["frame"]["compartment_count"].as_u64().unwrap() > 0);
    assert_eq!(frame["frame"]["compartments"].as_array().unwrap().len(), 1);
    assert_eq!(h.repo.list(None, 10).unwrap().len(), 4);
    let target = format!("/v1/twins/{id}/configuration");
    let generation = h
        .api
        .registry()
        .read(id, h.owner, |t| t.generation())
        .unwrap();
    call(
        h.app(),
        request(
            "PUT",
            &target,
            Some(B),
            Some(json!({"configuration":configuration["configuration"],"expected_anatomy_sha256":configuration["anatomy_sha256_v1"]})),
        ),
        StatusCode::NOT_FOUND,
    )
    .await;
    let mut excessive = configuration["configuration"].clone();
    call(h.app(), request("PUT", &target, Some(A), Some(json!({"configuration":configuration["configuration"],"expected_anatomy_sha256":"0000000000000000000000000000000000000000000000000000000000000000"}))), StatusCode::UNPROCESSABLE_ENTITY).await;
    excessive["assembly"]["network"]["maximum_cells"] = json!(5_000_000);
    call(
        h.app(),
        request(
            "PUT",
            &target,
            Some(A),
            Some(json!({"configuration":excessive})),
        ),
        StatusCode::UNPROCESSABLE_ENTITY,
    )
    .await;
    assert_eq!(
        h.api
            .registry()
            .read(id, h.owner, |t| t.generation())
            .unwrap(),
        generation
    );
    let applied = call(
        h.app(),
        request(
            "PUT",
            &target,
            Some(A),
            Some(json!({"configuration":configuration["configuration"],"expected_anatomy_sha256":configuration["anatomy_sha256_v1"]})),
        ),
        StatusCode::OK,
    )
    .await;
    assert_eq!(applied["generation"], generation + 1);
    let now = h
        .api
        .registry()
        .read(id, h.owner, |t| {
            hemo_service::configuration::describe(t.configuration()).unwrap()
        })
        .unwrap();
    assert_eq!(now, configuration["configuration"]);
}
