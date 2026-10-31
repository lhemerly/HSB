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
    revision::{InterventionEngine, RevisionOptions, TerminalId},
};
use hemo_lifecycle::{ManagedComparisonOutcome, ManagedComparisonStatus, OwnerId, SessionError};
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

#[derive(Serialize, JsonSchema)]
#[serde(tag = "state", rename_all = "snake_case")]
pub(crate) enum ComparisonState {
    Idle,
    Running { job_id: Uuid },
    Pending { pair_id: Uuid },
    Published { pair_id: Uuid },
}
impl From<ManagedComparisonStatus> for ComparisonState {
    fn from(s: ManagedComparisonStatus) -> Self {
        match s {
            ManagedComparisonStatus::Idle => Self::Idle,
            ManagedComparisonStatus::Running { job_id } => Self::Running { job_id },
            ManagedComparisonStatus::Pending { pair_id } => Self::Pending { pair_id },
            ManagedComparisonStatus::Published { pair_id } => Self::Published { pair_id },
        }
    }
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

#[derive(Serialize, JsonSchema)]
pub(crate) struct TerminalResult {
    #[schemars(with = "Uuid")]
    terminal_id: TerminalId,
    baseline_branch: u32,
    baseline_at_end: bool,
    candidate_branch: u32,
    candidate_at_end: bool,
    baseline_mean_pressure_pa: f64,
    candidate_mean_pressure_pa: f64,
    pressure_change_pa: f64,
    baseline_mean_outward_flow_m3_s: f64,
    candidate_mean_outward_flow_m3_s: f64,
    outward_flow_change_m3_s: f64,
}
#[derive(Serialize, JsonSchema)]
pub(crate) struct ComparisonPage {
    pair_id: Uuid,
    source_twin_id: Uuid,
    source_revision_id: Uuid,
    source_generation: u64,
    baseline_run_id: Uuid,
    candidate_run_id: Uuid,
    candidate_revision_id: Uuid,
    baseline_case_id: Uuid,
    candidate_case_id: Uuid,
    model: &'static str,
    window_start_seconds: f64,
    window_end_seconds: f64,
    baseline_diagnostics: ScenarioDiagnostics,
    candidate_diagnostics: ScenarioDiagnostics,
    total_terminals: usize,
    offset: usize,
    next_offset: Option<usize>,
    terminals: Vec<TerminalResult>,
}
#[derive(Serialize, JsonSchema)]
pub(crate) struct ScenarioDiagnostics {
    frame_count: usize,
    accepted_steps: usize,
    attempted_steps: usize,
    external_volume_in_m3: f64,
    distal_volume_out_m3: f64,
    summed_volume_balance_error_m3: f64,
    total_circulation_volume_change_m3: Option<f64>,
}
impl From<&hemo_twin_state::twin::SimulationResult> for ScenarioDiagnostics {
    fn from(run: &hemo_twin_state::twin::SimulationResult) -> Self {
        Self {
            frame_count: run.frames.len(),
            accepted_steps: run.accepted_steps,
            attempted_steps: run.attempted_steps,
            external_volume_in_m3: run.external_volume_in_m3,
            distal_volume_out_m3: run.distal_volume_out_m3,
            summed_volume_balance_error_m3: run.summed_volume_balance_error_m3,
            total_circulation_volume_change_m3: run.total_circulation_volume_change_m3,
        }
    }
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
        let total = result.terminals.len();
        if q.offset > total {
            return Err(ApiError::bad("offset exceeds terminal count"));
        }
        let end = q.offset.saturating_add(q.limit).min(total);
        let terminals = result.terminals[q.offset..end]
            .iter()
            .map(|t| TerminalResult {
                terminal_id: t.terminal,
                baseline_branch: t.baseline_branch,
                baseline_at_end: t.baseline_at_end,
                candidate_branch: t.candidate_branch,
                candidate_at_end: t.candidate_at_end,
                baseline_mean_pressure_pa: t.baseline_mean_pressure_pa,
                candidate_mean_pressure_pa: t.candidate_mean_pressure_pa,
                pressure_change_pa: t.pressure_change_pa,
                baseline_mean_outward_flow_m3_s: t.baseline_mean_outward_flow_m3_s,
                candidate_mean_outward_flow_m3_s: t.candidate_mean_outward_flow_m3_s,
                outward_flow_change_m3_s: t.outward_flow_change_m3_s,
            })
            .collect();
        let page = ComparisonPage {
            pair_id: q.pair_id,
            source_twin_id: result.source_twin.as_uuid(),
            source_revision_id: result.source_revision.as_uuid(),
            source_generation: result.source_generation,
            baseline_run_id: result.baseline.run_id,
            candidate_run_id: result.candidate.run_id,
            candidate_revision_id: result.candidate_revision.id().as_uuid(),
            baseline_case_id: receipt.baseline.case_id,
            candidate_case_id: receipt.candidate.case_id,
            model: result.baseline.model_kind.as_str(),
            window_start_seconds: result.window_start_s,
            window_end_seconds: result.window_end_s,
            baseline_diagnostics: result.baseline.as_ref().into(),
            candidate_diagnostics: result.candidate.as_ref().into(),
            total_terminals: total,
            offset: q.offset,
            next_offset: (end < total).then_some(end),
            terminals,
        };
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
