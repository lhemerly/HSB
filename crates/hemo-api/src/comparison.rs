//! Owner-scoped managed repair comparisons over HTTP.
use crate::{
    Api, blocking,
    error::{ApiError, Result},
    inputs::InterventionInput,
    outputs::CancelInfo,
    transport::{id, json_body, single_header},
};
use axum::{
    Json,
    extract::{Extension, Path, Query, Request, State},
    http::{StatusCode, header},
    response::{IntoResponse, Response},
};
use hemo_core::{Time, uom::si::time::second};
use hemo_dataset::policy::{COMPARISON_DISCLOSURE, COMPARISON_POLICY_VERSION};
use hemo_geom::extraction::VoronoiCenterlines;
use hemo_intervene::{
    CpuDeformer,
    revision::{InterventionEngine, RevisionOptions},
};
use hemo_lifecycle::{ManagedComparisonOutcome, OwnerId, SessionError};
use hemo_service::comparison::{
    ComparisonFramePage, ComparisonPage, ComparisonScenario, ComparisonState, FramePageError,
    FrameSection,
};
use hemo_twin_state::SimulationRequest;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use uuid::Uuid;

#[derive(Serialize, JsonSchema)]
pub(crate) struct ComparisonPolicy {
    version: &'static str,
    disclosure: &'static str,
    acknowledgment_required: bool,
    enabled: bool,
}
pub(crate) async fn policy(State(api): State<Api>) -> Json<ComparisonPolicy> {
    Json(ComparisonPolicy {
        version: COMPARISON_POLICY_VERSION,
        disclosure: COMPARISON_DISCLOSURE,
        acknowledgment_required: true,
        enabled: api.0.comparisons_enabled,
    })
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub(crate) struct ComparisonInput {
    #[schemars(length(max = 64))]
    interventions: Vec<InterventionInput>,
    #[schemars(extend("exclusiveMinimum" = 0.0))]
    duration_seconds: f64,
    #[schemars(extend("exclusiveMinimum" = 0.0))]
    sample_interval_seconds: f64,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub(crate) struct PairInput {
    pair_id: Uuid,
}

fn outcome_response(outcome: ManagedComparisonOutcome) -> Response {
    let (status, body) = match outcome {
        ManagedComparisonOutcome::Pending { pair_id } => {
            (StatusCode::ACCEPTED, ComparisonState::Pending { pair_id })
        }
        ManagedComparisonOutcome::Published { receipt, .. } => (
            StatusCode::OK,
            ComparisonState::Published {
                pair_id: receipt.pair.pair_id,
            },
        ),
    };
    (status, Json(body)).into_response()
}
fn enabled(api: &Api) -> Result<()> {
    if api.0.comparisons_enabled {
        Ok(())
    } else {
        Err(SessionError::ComparisonsUnavailable.into())
    }
}
pub(crate) async fn start(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
    request: Request,
) -> Result<Response> {
    let id = id(&value)?;
    if single_header(request.headers(), "x-hemo-comparison-policy-ack")
        != Some(COMPARISON_POLICY_VERSION)
    {
        return Err(ApiError(
            StatusCode::PRECONDITION_REQUIRED,
            "comparison_policy_ack_required",
            "acknowledge the current comparison retention policy before starting",
        ));
    }
    enabled(&api)?;
    let input: ComparisonInput = json_body(
        request,
        api.0.options.json_bytes,
        api.0.options.upload_timeout,
    )
    .await?;
    if input.interventions.len() > 64 {
        return Err(ApiError::bad("at most 64 interventions"));
    }
    let actions = input
        .interventions
        .into_iter()
        .map(InterventionInput::convert)
        .collect::<hemo_core::Result<Vec<_>>>()?;
    blocking(api.permit()?, move || {
        let engine = InterventionEngine::new(
            &CpuDeformer,
            &VoronoiCenterlines,
            RevisionOptions {
                centerlines: api.0.options.centerlines,
                ..Default::default()
            },
        )?;
        let job = api.0.registry.prepare_comparison(
            id,
            owner,
            &engine,
            &actions,
            COMPARISON_POLICY_VERSION,
        )?;
        let completion = job.execute(SimulationRequest {
            duration: Time::new::<second>(input.duration_seconds),
            sample_interval: Time::new::<second>(input.sample_interval_seconds),
        });
        Ok(outcome_response(
            api.0.registry.commit_comparison(completion)?,
        ))
    })
    .await
}
pub(crate) async fn status(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
) -> Result<Json<ComparisonState>> {
    let id = id(&value)?;
    blocking(api.control_permit()?, move || {
        let state = api.0.registry.comparison_status(id, owner)?;
        enabled(&api)?;
        Ok(Json(state.into()))
    })
    .await
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct CancelQuery {
    job_id: Uuid,
}
pub(crate) async fn cancel(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
    query: std::result::Result<Query<CancelQuery>, axum::extract::rejection::QueryRejection>,
) -> Result<Json<CancelInfo>> {
    let id = id(&value)?;
    let Query(query) = query.map_err(|_| ApiError::bad("invalid comparison cancellation"))?;
    blocking(api.control_permit()?, move || {
        api.0.registry.comparison_status(id, owner)?;
        enabled(&api)?;
        Ok(Json(CancelInfo {
            cancel_requested: api
                .0
                .registry
                .cancel_comparison_for_job(id, owner, query.job_id)?,
        }))
    })
    .await
}
pub(crate) async fn retry(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
    request: Request,
) -> Result<Response> {
    let id = id(&value)?;
    let input: PairInput = json_body(
        request,
        api.0.options.json_bytes,
        api.0.options.upload_timeout,
    )
    .await?;
    blocking(api.permit()?, move || {
        Ok(outcome_response(api.0.registry.retry_comparison_for_pair(
            id,
            owner,
            input.pair_id,
        )?))
    })
    .await
}
pub(crate) async fn release(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
    request: Request,
) -> Result<Json<ComparisonState>> {
    let id = id(&value)?;
    let input: PairInput = json_body(
        request,
        api.0.options.json_bytes,
        api.0.options.upload_timeout,
    )
    .await?;
    blocking(api.control_permit()?, move || {
        api.0
            .registry
            .release_comparison(id, owner, input.pair_id)?;
        Ok(Json(ComparisonState::Idle))
    })
    .await
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct ResultQuery {
    pair_id: Uuid,
    #[serde(default)]
    offset: usize,
    #[serde(default = "default_limit")]
    limit: usize,
}
fn default_limit() -> usize {
    50
}

pub(crate) async fn result(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
    query: std::result::Result<Query<ResultQuery>, axum::extract::rejection::QueryRejection>,
) -> Result<Response> {
    let id = id(&value)?;
    let Query(q) = query.map_err(|_| ApiError::bad("invalid comparison pagination"))?;
    if !(1..=100).contains(&q.limit) {
        return Err(ApiError::bad("limit must be 1 to 100"));
    }
    blocking(api.control_permit()?, move || {
        let (result, receipt) = api.0.registry.read_comparison(id, owner, q.pair_id)?;
        let page = ComparisonPage::new(&result, &receipt, q.offset, q.limit)
            .ok_or_else(|| ApiError::bad("offset exceeds terminal count"))?;
        let bytes = serde_json::to_vec(&page).map_err(|_| ApiError::internal())?;
        if bytes.len() > api.0.options.export_bytes {
            return Err(ApiError(
                StatusCode::PAYLOAD_TOO_LARGE,
                "result_too_large",
                "comparison page exceeds byte limit",
            ));
        }
        Ok(([(header::CONTENT_TYPE, "application/json")], bytes).into_response())
    })
    .await
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct FrameQuery {
    pair_id: Uuid,
    scenario: ComparisonScenario,
    frame_index: usize,
    section: FrameSection,
    #[serde(default)]
    offset: usize,
    #[serde(default = "default_limit")]
    limit: usize,
}
pub(crate) async fn frames(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
    query: std::result::Result<Query<FrameQuery>, axum::extract::rejection::QueryRejection>,
) -> Result<Response> {
    let id = id(&value)?;
    let Query(q) = query.map_err(|_| ApiError::bad("invalid comparison frame pagination"))?;
    if !(1..=100).contains(&q.limit) {
        return Err(ApiError::bad("limit must be 1 to 100"));
    }
    blocking(api.control_permit()?, move || {
        let (result, receipt) = api.0.registry.read_comparison(id, owner, q.pair_id)?;
        let page = ComparisonFramePage::new(
            &result,
            &receipt,
            q.scenario,
            q.frame_index,
            q.section,
            q.offset,
            q.limit,
        )
        .map_err(|error| match error {
            FramePageError::FrameIndex => ApiError::bad("frame index out of range"),
            FramePageError::Offset => ApiError::bad("offset exceeds section count"),
            FramePageError::Limit => ApiError::bad("limit must be 1 to 100"),
            FramePageError::CircuitShape => ApiError::internal(),
        })?;
        let bytes = serde_json::to_vec(&page).map_err(|_| ApiError::internal())?;
        if bytes.len() > api.0.options.export_bytes {
            return Err(ApiError(
                StatusCode::PAYLOAD_TOO_LARGE,
                "result_too_large",
                "comparison frame page exceeds byte limit",
            ));
        }
        Ok(([(header::CONTENT_TYPE, "application/json")], bytes).into_response())
    })
    .await
}
