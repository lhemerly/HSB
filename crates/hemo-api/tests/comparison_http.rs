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
    policy::{COMPARISON_DISCLOSURE, COMPARISON_POLICY_VERSION},
};
use hemo_lifecycle::{OwnerId, comparison_recovery::ComparisonPublisher};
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
    fail_candidate: AtomicBool,
    calls: AtomicUsize,
}
impl DatasetRepository for FaultRepository {
    fn put(&self, case: &DeidentifiedCase) -> std::result::Result<Receipt, StoreError> {
        let n = self.calls.fetch_add(1, Ordering::SeqCst);
        if n == 1 && self.fail_candidate.swap(false, Ordering::SeqCst) {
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
    clock: Arc<common::ManualClock>,
}
impl Harness {
    fn new(enabled: bool, fail: bool, options: ApiOptions) -> Self {
        let dir = tempfile::tempdir().unwrap();
        let repo = Arc::new(FaultRepository {
            inner: FileDataset::open(dir.path().join("dataset")).unwrap(),
            fail_candidate: AtomicBool::new(fail),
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
            let publisher = Arc::new(
                ComparisonPublisher::new(
                    Arc::new(FilePairJournal::open(dir.path().join("pairs")).unwrap()),
                    repository.clone(),
                )
                .unwrap(),
            );
            Api::new_with_comparisons(
                repository,
                outbox,
                checkpoints,
                auth,
                clock.clone(),
                options,
                publisher,
            )
            .unwrap()
        } else {
            Api::new(
                repository,
                outbox,
                checkpoints,
                auth,
                clock.clone(),
                options,
            )
            .unwrap()
        };
        Self {
            _dir: dir,
            api,
            repo,
            owner,
            clock,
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
async fn expired_pending_pair_can_be_retried_with_a_result_grace_period() {
    let h = Harness::new(true, true, ApiOptions::default());
    let id = h.insert();
    let uri = format!("/v1/twins/{id}/comparison");
    let pending = call(h.app(), start(&uri), StatusCode::ACCEPTED).await;
    let pair = pending["pair_id"].as_str().unwrap();
    h.clock.set_ms(900_001);
    let published = call(
        h.app(),
        request(
            "POST",
            &format!("{uri}/retry"),
            Some(A),
            Some(json!({"pair_id":pair})),
        ),
        StatusCode::OK,
    )
    .await;
    assert_eq!(published["pair_id"], pair);
    let result_uri = format!("{uri}/result?pair_id={pair}");
    call(
        h.app(),
        request("GET", &result_uri, Some(A), None),
        StatusCode::OK,
    )
    .await;
    h.clock.set_ms(1_800_001);
    call(
        h.app(),
        request("GET", &result_uri, Some(A), None),
        StatusCode::GONE,
    )
    .await;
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
fn start(uri: &str) -> Request<Body> {
    let mut r = request(
        "POST",
        uri,
        Some(A),
        Some(json!({"interventions":[],"duration_seconds":0.01,"sample_interval_seconds":0.002})),
    );
    r.headers_mut().insert(
        "x-hemo-comparison-policy-ack",
        COMPARISON_POLICY_VERSION.parse().unwrap(),
    );
    r
}
async fn call(app: Router, r: Request<Body>, expected: StatusCode) -> Value {
    let method = r.method().to_string();
    let path = r.uri().path().to_owned();
    let response = app.oneshot(r).await.unwrap();
    let status = response.status();
    let headers = response.headers().clone();
    let bytes = to_bytes(response.into_body(), 1_000_000).await.unwrap();
    assert_eq!(status, expected, "{}", String::from_utf8_lossy(&bytes));
    let body: Value = serde_json::from_slice(&bytes).unwrap();
    contract::response(&method, &path, status.as_u16(), &headers, &body);
    body
}

#[tokio::test]
async fn policy_and_acknowledgment_gate_precede_body_consumption() {
    let h = Harness::new(false, false, ApiOptions::default());
    let policy = call(
        h.app(),
        request("GET", "/v1/comparison-policy", None, None),
        StatusCode::OK,
    )
    .await;
    assert_eq!(policy["version"], COMPARISON_POLICY_VERSION);
    assert_eq!(policy["disclosure"], COMPARISON_DISCLOSURE);
    assert_eq!(policy["enabled"], false);
    let id = h.insert();
    let uri = format!("/v1/twins/{id}/comparison");
    let polls = Arc::new(AtomicUsize::new(0));
    let p = polls.clone();
    let body = Body::from_stream(futures_util::stream::poll_fn(move |_| {
        p.fetch_add(1, Ordering::SeqCst);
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
    call(h.app(), start(&uri), StatusCode::SERVICE_UNAVAILABLE).await;
    call(
        h.app(),
        request("GET", &uri, Some(A), None),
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
async fn pending_pair_is_retried_by_identity_and_results_are_paginated_without_consumption() {
    let h = Harness::new(true, true, ApiOptions::default());
    let id = h.insert();
    let uri = format!("/v1/twins/{id}/comparison");
    let policy = call(
        h.app(),
        request("GET", "/v1/comparison-policy", None, None),
        StatusCode::OK,
    )
    .await;
    assert_eq!(policy["enabled"], true);
    let pending = call(h.app(), start(&uri), StatusCode::ACCEPTED).await;
    assert_eq!(pending["state"], "pending");
    let pair = Uuid::parse_str(pending["pair_id"].as_str().unwrap()).unwrap();
    let result_uri = format!("{uri}/result?pair_id={pair}&limit=1");
    let calls = h.repo.calls.load(Ordering::SeqCst);
    call(
        h.app(),
        request("GET", &result_uri, Some(A), None),
        StatusCode::SERVICE_UNAVAILABLE,
    )
    .await;
    assert_eq!(
        h.repo.calls.load(Ordering::SeqCst),
        calls,
        "GET must not retry retention"
    );
    call(
        h.app(),
        request("GET", &uri, Some(B), None),
        StatusCode::NOT_FOUND,
    )
    .await;
    call(
        h.app(),
        request(
            "POST",
            &format!("{uri}/retry"),
            Some(A),
            Some(json!({"pair_id":Uuid::new_v4()})),
        ),
        StatusCode::NOT_FOUND,
    )
    .await;
    assert_eq!(
        h.repo.calls.load(Ordering::SeqCst),
        calls,
        "stale retry must not write"
    );
    call(
        h.app(),
        request(
            "POST",
            &format!("{uri}/release"),
            Some(A),
            Some(json!({"pair_id":pair})),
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
            Some(json!({"pair_id":pair})),
        ),
        StatusCode::OK,
    )
    .await;
    assert_eq!(published, json!({"state":"published","pair_id":pair}));
    assert_eq!(h.repo.list(None, 10).unwrap().len(), 2);
    let first = call(
        h.app(),
        request("GET", &result_uri, Some(A), None),
        StatusCode::OK,
    )
    .await;
    let again = call(
        h.app(),
        request("GET", &result_uri, Some(A), None),
        StatusCode::OK,
    )
    .await;
    assert_eq!(first, again);
    assert_eq!(first["source_twin_id"], id.to_string());
    assert_eq!(first["pair_id"], pair.to_string());
    assert_eq!(first["terminals"].as_array().unwrap().len(), 1);
    assert_eq!(first["terminals"][0]["pressure_change_pa"], 0.0);
    let next = first["next_offset"].as_u64().unwrap();
    let next_page = call(
        h.app(),
        request(
            "GET",
            &format!("{uri}/result?pair_id={pair}&offset={next}&limit=1"),
            Some(A),
            None,
        ),
        StatusCode::OK,
    )
    .await;
    assert_eq!(next_page["offset"], next);
    call(
        h.app(),
        request("GET", &result_uri, Some(B), None),
        StatusCode::NOT_FOUND,
    )
    .await;
    call(
        h.app(),
        request(
            "GET",
            &format!("{uri}/result?pair_id={pair}&limit=101"),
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
            &format!("{uri}/result?pair_id={pair}&unexpected=1"),
            Some(A),
            None,
        ),
        StatusCode::BAD_REQUEST,
    )
    .await;
    call(
        h.app(),
        request(
            "POST",
            &format!("{uri}/release"),
            Some(A),
            Some(json!({"pair_id":pair})),
        ),
        StatusCode::OK,
    )
    .await;
    let second = call(h.app(), start(&uri), StatusCode::OK).await;
    let new_pair = Uuid::parse_str(second["pair_id"].as_str().unwrap()).unwrap();
    assert_ne!(new_pair, pair);
    call(
        h.app(),
        request(
            "POST",
            &format!("{uri}/release"),
            Some(A),
            Some(json!({"pair_id":pair})),
        ),
        StatusCode::NOT_FOUND,
    )
    .await;
    call(
        h.app(),
        request(
            "POST",
            &format!("{uri}/retry"),
            Some(A),
            Some(json!({"pair_id":pair})),
        ),
        StatusCode::NOT_FOUND,
    )
    .await;
    let state = call(h.app(), request("GET", &uri, Some(A), None), StatusCode::OK).await;
    assert_eq!(state, json!({"state":"published","pair_id":new_pair}));
}

#[tokio::test]
async fn result_limit_failure_preserves_the_published_pair() {
    let options = ApiOptions {
        export_bytes: 50,
        ..Default::default()
    };
    let h = Harness::new(true, false, options);
    let id = h.insert();
    let uri = format!("/v1/twins/{id}/comparison");
    let published = call(h.app(), start(&uri), StatusCode::OK).await;
    let pair = published["pair_id"].as_str().unwrap();
    call(
        h.app(),
        request(
            "GET",
            &format!("{uri}/result?pair_id={pair}&limit=1"),
            Some(A),
            None,
        ),
        StatusCode::PAYLOAD_TOO_LARGE,
    )
    .await;
    assert_eq!(
        call(h.app(), request("GET", &uri, Some(A), None), StatusCode::OK).await,
        published
    );
}

#[tokio::test]
async fn running_comparison_can_be_cancelled_and_inputs_are_strictly_bounded() {
    use hemo_geom::extraction::VoronoiCenterlines;
    use hemo_intervene::{
        CpuDeformer,
        revision::{InterventionEngine, RevisionOptions},
    };
    let h = Harness::new(true, false, ApiOptions::default());
    let id = h.insert();
    let uri = format!("/v1/twins/{id}/comparison");
    let engine = InterventionEngine::new(
        &CpuDeformer,
        &VoronoiCenterlines,
        RevisionOptions::default(),
    )
    .unwrap();
    let job = h
        .api
        .registry()
        .prepare_comparison(id, h.owner, &engine, &[], COMPARISON_POLICY_VERSION)
        .unwrap();
    let cancellation = job.cancellation_handle();
    let state = call(h.app(), request("GET", &uri, Some(A), None), StatusCode::OK).await;
    assert_eq!(state["state"], "running");
    let job_id = Uuid::parse_str(state["job_id"].as_str().unwrap()).unwrap();
    let cancel_uri = format!("{uri}?job_id={job_id}");
    call(
        h.app(),
        request("DELETE", &cancel_uri, Some(B), None),
        StatusCode::NOT_FOUND,
    )
    .await;
    assert!(!cancellation.is_cancelled());
    assert_eq!(
        call(
            h.app(),
            request("DELETE", &cancel_uri, Some(A), None),
            StatusCode::OK
        )
        .await,
        json!({"cancel_requested":true})
    );
    assert!(cancellation.is_cancelled());
    assert_eq!(
        call(h.app(), request("GET", &uri, Some(A), None), StatusCode::OK).await,
        json!({"state":"idle"})
    );
    drop(job);
    let replacement = h
        .api
        .registry()
        .prepare_comparison(id, h.owner, &engine, &[], COMPARISON_POLICY_VERSION)
        .unwrap();
    let replacement_cancel = replacement.cancellation_handle();
    let replacement_state =
        call(h.app(), request("GET", &uri, Some(A), None), StatusCode::OK).await;
    assert_ne!(replacement_state["job_id"], job_id.to_string());
    call(
        h.app(),
        request("DELETE", &cancel_uri, Some(A), None),
        StatusCode::NOT_FOUND,
    )
    .await;
    assert!(!replacement_cancel.is_cancelled());
    let replacement_uri = format!(
        "{uri}?job_id={}",
        replacement_state["job_id"].as_str().unwrap()
    );
    call(
        h.app(),
        request("DELETE", &replacement_uri, Some(A), None),
        StatusCode::OK,
    )
    .await;
    assert!(replacement_cancel.is_cancelled());
    drop(replacement);
    let mut too_many = start(&uri);
    *too_many.body_mut() = Body::from(json!({"interventions":vec![json!({"kind":"occlude","branch_id":0,"restriction":{"kind":"closed"}});65],"duration_seconds":0.01,"sample_interval_seconds":0.002}).to_string());
    call(h.app(), too_many, StatusCode::BAD_REQUEST).await;
    let mut unknown = start(&uri);
    *unknown.body_mut() = Body::from(json!({"interventions":[],"duration_seconds":0.01,"sample_interval_seconds":0.002,"unexpected":true}).to_string());
    call(h.app(), unknown, StatusCode::BAD_REQUEST).await;
    let mut duplicate = start(&uri);
    duplicate.headers_mut().append(
        "x-hemo-comparison-policy-ack",
        COMPARISON_POLICY_VERSION.parse().unwrap(),
    );
    call(h.app(), duplicate, StatusCode::PRECONDITION_REQUIRED).await;
    assert!(h.repo.list(None, 10).unwrap().is_empty());
}

#[tokio::test]
async fn intervention_changes_only_the_candidate_and_preserves_source_provenance() {
    let h = Harness::new(true, false, ApiOptions::default());
    let id = h.insert();
    let original = h
        .api
        .registry()
        .read(id, h.owner, |t| {
            (t.active_revision().id().as_uuid(), t.generation())
        })
        .unwrap();
    let uri = format!("/v1/twins/{id}/comparison");
    let mut r = start(&uri);
    *r.body_mut() = Body::from(json!({"interventions":[{"kind":"occlude","branch_id":0,"restriction":{"kind":"resistance_multiplier","multiplier":10.0}}],"duration_seconds":0.01,"sample_interval_seconds":0.002}).to_string());
    let published = call(h.app(), r, StatusCode::OK).await;
    let pair = published["pair_id"].as_str().unwrap();
    let page = call(
        h.app(),
        request(
            "GET",
            &format!("{uri}/result?pair_id={pair}"),
            Some(A),
            None,
        ),
        StatusCode::OK,
    )
    .await;
    assert_eq!(page["source_revision_id"], original.0.to_string());
    assert_eq!(page["source_generation"], original.1);
    assert_ne!(page["candidate_revision_id"], original.0.to_string());
    assert_ne!(page["baseline_run_id"], page["candidate_run_id"]);
    let pair_id = Uuid::parse_str(pair).unwrap();
    let (native, _) = h
        .api
        .registry()
        .read_comparison(id, h.owner, pair_id)
        .unwrap();
    assert_eq!(
        page["baseline_diagnostics"]["frame_count"],
        native.baseline.frames.len()
    );
    assert_eq!(
        page["candidate_diagnostics"]["attempted_steps"],
        native.candidate.attempted_steps
    );
    assert_eq!(
        page["candidate_diagnostics"]["summed_volume_balance_error_m3"],
        native.candidate.summed_volume_balance_error_m3
    );
    assert!(
        page["terminals"]
            .as_array()
            .unwrap()
            .iter()
            .any(|t| t["pressure_change_pa"].as_f64().unwrap().abs() > 1e-6)
    );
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
}
