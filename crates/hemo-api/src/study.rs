//! Owner-scoped bounded sensitivity studies over HTTP.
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
use hemo_dataset::policy::{STUDY_DISCLOSURE, STUDY_POLICY_VERSION};
use hemo_geom::extraction::VoronoiCenterlines;
use hemo_intervene::{
    CpuDeformer,
    revision::{InterventionEngine, RevisionOptions},
};
use hemo_lifecycle::{ManagedStudyOutcome, OwnerId, SessionError};
use hemo_service::{
    comparison::{ComparisonScenario, FramePageError, FrameSection},
    study::{
        ScenarioSpec, StudyConfiguration, StudyFramePage, StudyPage, StudyPageError,
        StudyProbability, StudyScenarioPage, StudyState, StudyUncertaintyPage, build_scenarios,
    },
};
use hemo_twin_state::SimulationRequest;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use uuid::Uuid;

#[derive(Serialize, JsonSchema)]
pub(crate) struct StudyPolicy {
    version: &'static str,
    disclosure: &'static str,
    acknowledgment_required: bool,
    enabled: bool,
}
pub(crate) async fn policy(State(api): State<Api>) -> Json<StudyPolicy> {
    Json(StudyPolicy {
        version: STUDY_POLICY_VERSION,
        disclosure: STUDY_DISCLOSURE,
        acknowledgment_required: true,
        enabled: api.0.registry.studies_enabled(),
    })
}

pub(crate) async fn configure(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
    request: Request,
) -> Result<Json<hemo_service::configuration::ConfigurationApplied>> {
    let id = id(&value)?;
    let input: hemo_service::configuration::ConfigurationInput = json_body(
        request,
        api.0.options.json_bytes,
        api.0.options.upload_timeout,
    )
    .await?;
    let bytes = serde_json::to_vec(&input.configuration)
        .map_err(|_| ApiError::bad("invalid configuration"))?;
    let config = hemo_service::configuration::parse(&bytes)?;
    let generation = blocking(api.permit()?, move || {
        api.0
            .registry
            .reconfigure_with(id, owner, |twin| {
                hemo_service::configuration::check_limits(twin.configuration(), &config)?;
                hemo_service::configuration::check_anatomy(
                    twin.active_revision(),
                    input.expected_anatomy_sha256.as_deref(),
                )?;
                Ok(config)
            })
            .map_err(Into::into)
    })
    .await?;
    Ok(Json(hemo_service::configuration::ConfigurationApplied {
        generation,
    }))
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub(crate) struct StudyInput {
    #[schemars(length(max = 64))]
    interventions: Vec<InterventionInput>,
    #[schemars(length(min = 1, max = 8))]
    scenarios: Vec<ScenarioSpec>,
    #[schemars(extend("exclusiveMinimum" = 0.0))]
    duration_seconds: f64,
    #[schemars(extend("exclusiveMinimum" = 0.0))]
    sample_interval_seconds: f64,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub(crate) struct StudyIdInput {
    study_id: Uuid,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub(crate) struct StudyUncertaintyInput {
    study_id: Uuid,
    #[schemars(length(min = 1, max = 8))]
    probabilities: Vec<StudyProbability>,
    #[serde(default)]
    offset: usize,
    #[serde(default = "default_limit")]
    #[schemars(range(min = 1, max = 100))]
    limit: usize,
}

fn outcome_response(outcome: ManagedStudyOutcome) -> Response {
    let (status, state) = match outcome {
        ManagedStudyOutcome::Pending { study_id } => {
            (StatusCode::ACCEPTED, StudyState::Pending { study_id })
        }
        ManagedStudyOutcome::Published { receipt, .. } => (
            StatusCode::OK,
            StudyState::Published {
                study_id: receipt.study.study_id,
            },
        ),
    };
    (status, Json(state)).into_response()
}
fn enabled(api: &Api) -> Result<()> {
    if api.0.registry.studies_enabled() {
        Ok(())
    } else {
        Err(SessionError::StudiesUnavailable.into())
    }
}

pub(crate) async fn start(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
    request: Request,
) -> Result<Response> {
    let id = id(&value)?;
    if single_header(request.headers(), "x-hemo-study-policy-ack") != Some(STUDY_POLICY_VERSION) {
        return Err(ApiError(
            StatusCode::PRECONDITION_REQUIRED,
            "study_policy_ack_required",
            "acknowledge the current study retention policy before starting",
        ));
    }
    enabled(&api)?;
    let input: StudyInput = json_body(
        request,
        api.0.options.json_bytes,
        api.0.options.upload_timeout,
    )
    .await?;
    if input.interventions.len() > 64 {
        return Err(ApiError::bad("at most 64 interventions"));
    }
    if !(1..=8).contains(&input.scenarios.len()) {
        return Err(ApiError::bad("study requires 1 to 8 scenarios"));
    }
    hemo_core::error::positive(
        input.duration_seconds,
        "simulation duration must be positive",
    )?;
    hemo_core::error::positive(
        input.sample_interval_seconds,
        "simulation sampling interval must be positive",
    )?;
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
        let job = api.0.registry.prepare_study_mapped(
            id,
            owner,
            &engine,
            &actions,
            |twin| Ok(build_scenarios(input.scenarios, twin.configuration())?),
            STUDY_POLICY_VERSION,
        )?;
        let completion = job.execute(SimulationRequest {
            duration: Time::new::<second>(input.duration_seconds),
            sample_interval: Time::new::<second>(input.sample_interval_seconds),
        });
        Ok(outcome_response(api.0.registry.commit_study(completion)?))
    })
    .await
}

pub(crate) async fn status(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
) -> Result<Json<StudyState>> {
    let id = id(&value)?;
    blocking(api.control_permit()?, move || {
        let state = api.0.registry.study_status(id, owner)?;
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
    let Query(q) = query.map_err(|_| ApiError::bad("invalid study cancellation"))?;
    blocking(api.control_permit()?, move || {
        api.0.registry.study_status(id, owner)?;
        enabled(&api)?;
        Ok(Json(CancelInfo {
            cancel_requested: api.0.registry.cancel_study_for_job(id, owner, q.job_id)?,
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
    let input: StudyIdInput = json_body(
        request,
        api.0.options.json_bytes,
        api.0.options.upload_timeout,
    )
    .await?;
    blocking(api.permit()?, move || {
        Ok(outcome_response(api.0.registry.retry_study_for(
            id,
            owner,
            input.study_id,
        )?))
    })
    .await
}
pub(crate) async fn release(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
    request: Request,
) -> Result<Json<StudyState>> {
    let id = id(&value)?;
    let input: StudyIdInput = json_body(
        request,
        api.0.options.json_bytes,
        api.0.options.upload_timeout,
    )
    .await?;
    blocking(api.control_permit()?, move || {
        api.0.registry.release_study(id, owner, input.study_id)?;
        Ok(Json(StudyState::Idle))
    })
    .await
}

fn default_limit() -> usize {
    50
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct ResultQuery {
    study_id: Uuid,
    #[serde(default)]
    offset: usize,
    #[serde(default = "default_limit")]
    limit: usize,
}
fn response<T: Serialize>(api: &Api, value: &T) -> Result<Response> {
    let bytes = serde_json::to_vec(value).map_err(|_| ApiError::internal())?;
    if bytes.len() > api.0.options.export_bytes {
        return Err(ApiError(
            StatusCode::PAYLOAD_TOO_LARGE,
            "result_too_large",
            "study page exceeds byte limit",
        ));
    }
    Ok(([(header::CONTENT_TYPE, "application/json")], bytes).into_response())
}
pub(crate) async fn result(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
    query: std::result::Result<Query<ResultQuery>, axum::extract::rejection::QueryRejection>,
) -> Result<Response> {
    let id = id(&value)?;
    let Query(q) = query.map_err(|_| ApiError::bad("invalid study pagination"))?;
    if !(1..=100).contains(&q.limit) {
        return Err(ApiError::bad("limit must be 1 to 100"));
    }
    blocking(api.control_permit()?, move || {
        let (result, receipt) = api.0.registry.read_study(id, owner, q.study_id)?;
        if q.offset > result.terminal_ranges.len() {
            return Err(ApiError::bad("offset exceeds terminal count"));
        }
        let page =
            StudyPage::new(&result, &receipt, q.offset, q.limit).ok_or_else(ApiError::internal)?;
        response(&api, &page)
    })
    .await
}

pub(crate) async fn uncertainty(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
    request: Request,
) -> Result<Response> {
    let id = id(&value)?;
    let input: StudyUncertaintyInput = json_body(
        request,
        api.0.options.json_bytes,
        api.0.options.upload_timeout,
    )
    .await?;
    if !(1..=8).contains(&input.probabilities.len()) || !(1..=100).contains(&input.limit) {
        return Err(ApiError::bad(
            "invalid uncertainty page or probability count",
        ));
    }
    blocking(api.permit()?, move || {
        let (result, receipt) = api.0.registry.read_study(id, owner, input.study_id)?;
        let page = StudyUncertaintyPage::new(
            &result,
            &receipt,
            &input.probabilities,
            input.offset,
            input.limit,
        )?;
        response(&api, &page)
    })
    .await
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct ScenarioQuery {
    study_id: Uuid,
    scenario_index: usize,
    #[serde(default)]
    offset: usize,
    #[serde(default = "default_limit")]
    limit: usize,
}
fn page_error(error: StudyPageError) -> ApiError {
    match error {
        StudyPageError::ScenarioIndex => ApiError::bad("scenario index out of range"),
        StudyPageError::Offset => ApiError::bad("offset exceeds terminal count"),
        StudyPageError::Limit | StudyPageError::Frame(FramePageError::Limit) => {
            ApiError::bad("limit must be 1 to 100")
        }
        StudyPageError::Frame(FramePageError::FrameIndex) => {
            ApiError::bad("frame index out of range")
        }
        StudyPageError::Frame(FramePageError::Offset) => {
            ApiError::bad("offset exceeds section count")
        }
        StudyPageError::Frame(FramePageError::CircuitShape) | StudyPageError::Receipt => {
            ApiError::internal()
        }
    }
}
pub(crate) async fn scenario(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
    query: std::result::Result<Query<ScenarioQuery>, axum::extract::rejection::QueryRejection>,
) -> Result<Response> {
    let id = id(&value)?;
    let Query(q) = query.map_err(|_| ApiError::bad("invalid scenario pagination"))?;
    if !(1..=100).contains(&q.limit) {
        return Err(ApiError::bad("limit must be 1 to 100"));
    }
    blocking(api.control_permit()?, move || {
        let (result, receipt) = api.0.registry.read_study(id, owner, q.study_id)?;
        let page = StudyScenarioPage::new(&result, &receipt, q.scenario_index, q.offset, q.limit)
            .map_err(page_error)?;
        response(&api, &page)
    })
    .await
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct ConfigurationQuery {
    study_id: Uuid,
    scenario_index: usize,
}
pub(crate) async fn configuration(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
    query: std::result::Result<Query<ConfigurationQuery>, axum::extract::rejection::QueryRejection>,
) -> Result<Response> {
    let id = id(&value)?;
    let Query(q) = query.map_err(|_| ApiError::bad("invalid configuration query"))?;
    blocking(api.permit()?, move || {
        let (result, receipt) = api.0.registry.read_study(id, owner, q.study_id)?;
        let record = StudyConfiguration::new(&result, &receipt, q.scenario_index)?;
        response(&api, &record)
    })
    .await
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct FrameQuery {
    study_id: Uuid,
    scenario_index: usize,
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
    let Query(q) = query.map_err(|_| ApiError::bad("invalid study frame pagination"))?;
    if !(1..=100).contains(&q.limit) {
        return Err(ApiError::bad("limit must be 1 to 100"));
    }
    blocking(api.control_permit()?, move || {
        let (result, receipt) = api.0.registry.read_study(id, owner, q.study_id)?;
        let page = StudyFramePage::new(
            &result,
            &receipt,
            q.scenario_index,
            q.scenario,
            q.frame_index,
            q.section,
            q.offset,
            q.limit,
        )
        .map_err(page_error)?;
        response(&api, &page)
    })
    .await
}
