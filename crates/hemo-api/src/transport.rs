use crate::{
    Api, CloseReason, blocking,
    error::{ApiError, Result},
    inputs::*,
    outputs::*,
    routes::Endpoint,
};
use axum::{
    Json, Router,
    body::{Body, to_bytes},
    extract::{DefaultBodyLimit, Extension, FromRequest, Multipart, Path, Query, Request, State},
    http::{HeaderMap, Method, StatusCode, header},
    middleware::{self, Next},
    response::{IntoResponse, Response},
    routing::on,
};
use hemo_core::{Error, Time, uom::si::time::second};
use hemo_dataset::policy::{self, POLICY_VERSION};
use hemo_geom::extraction::VoronoiCenterlines;
use hemo_intervene::{
    CpuDeformer,
    revision::{InterventionEngine, RevisionOptions},
};
use hemo_io::{BoundedBuffer, Limits, export::*};
use hemo_lifecycle::{OwnerId, SessionState};
use hemo_twin_state::SimulationRequest;
use http_body_util::Limited;
use serde::{Deserialize, de::DeserializeOwned};
use serde_json::{Value, json};
use std::sync::atomic::Ordering;
use uuid::Uuid;

pub(crate) fn router(api: Api) -> Router {
    let mut protected = Router::new();
    let mut public = Router::new();
    for &endpoint in Endpoint::ALL {
        let method = endpoint.filter();
        let handler = match endpoint {
            Endpoint::ExamCreate => on(method, crate::exams::create),
            Endpoint::ExamList => on(method, crate::exams::list),
            Endpoint::Workbench => on(method, crate::workbench::page),
            Endpoint::WorkbenchApp => on(method, crate::workbench::app),
            Endpoint::WorkbenchClient => on(method, crate::workbench::client),
            Endpoint::WorkbenchStyle => on(method, crate::workbench::style),
            Endpoint::ExamStatus => on(method, crate::exams::status),
            Endpoint::ExamDelete => on(method, crate::exams::delete),
            Endpoint::ExamPreview => on(method, crate::exams::preview),
            Endpoint::ExamCancel => on(method, crate::exams::cancel),
            Endpoint::ExamArtifact => on(method, crate::exams::artifact),
            Endpoint::ExamPolicy => on(method, crate::exams::policy),
            Endpoint::AnatomyUpload => on(method, crate::exams::anatomy::upload),
            Endpoint::ReconstructionCreate => on(method, crate::exams::reconstruction::create),
            Endpoint::ReconstructionStatus => on(method, crate::exams::reconstruction::status),
            Endpoint::ReconstructionCancel => on(method, crate::exams::reconstruction::cancel),
            Endpoint::ReconstructionDelete => on(method, crate::exams::reconstruction::delete),
            Endpoint::ReconstructionCorrect => on(method, crate::exams::reconstruction::correct),
            Endpoint::ReconstructionAnatomy => on(method, crate::exams::reconstruction::anatomy),
            Endpoint::ReconstructionArtifact => on(method, crate::exams::reconstruction::artifact),
            Endpoint::AnatomyCancel => on(method, crate::exams::anatomy::cancel),
            Endpoint::AnatomyReview => on(method, crate::exams::anatomy::review),
            Endpoint::AnatomyArtifact => on(method, crate::exams::anatomy::artifact),
            Endpoint::MeshCreate => on(method, crate::exams::meshing::create),
            Endpoint::MeshStatus => on(method, crate::exams::meshing::status),
            Endpoint::MeshCancel => on(method, crate::exams::meshing::cancel),
            Endpoint::MeshDelete => on(method, crate::exams::meshing::delete),
            Endpoint::MeshArtifact => on(method, crate::exams::meshing::artifact),
            Endpoint::SolidUpload => on(method, crate::exams::solid::upload),
            Endpoint::SolidStatus => on(method, crate::exams::solid::status),
            Endpoint::SolidDelete => on(method, crate::exams::solid::delete),
            Endpoint::SolidCancel => on(method, crate::exams::solid::cancel_model),
            Endpoint::SolidArtifact => on(method, crate::exams::solid::model_artifact),
            Endpoint::SolidRun => on(method, crate::exams::solid::run),
            Endpoint::SolidRunStatus => on(method, crate::exams::solid::run_status),
            Endpoint::SolidRunCancel => on(method, crate::exams::solid::cancel_run),
            Endpoint::SolidRunArtifact => on(method, crate::exams::solid::run_artifact),
            Endpoint::Create => on(method, create_twin),
            Endpoint::Status => on(method, status),
            Endpoint::Configure => on(method, crate::study::configure),
            Endpoint::Close => on(method, close),
            Endpoint::Intervene => on(method, intervene),
            Endpoint::Simulate => on(method, simulate),
            Endpoint::ComparisonStart => on(method, crate::comparison::start),
            Endpoint::ComparisonStatus => on(method, crate::comparison::status),
            Endpoint::ComparisonCancel => on(method, crate::comparison::cancel),
            Endpoint::ComparisonResult => on(method, crate::comparison::result),
            Endpoint::ComparisonFrames => on(method, crate::comparison::frames),
            Endpoint::ComparisonRetry => on(method, crate::comparison::retry),
            Endpoint::ComparisonRelease => on(method, crate::comparison::release),
            Endpoint::StudyStart => on(method, crate::study::start),
            Endpoint::StudyStatus => on(method, crate::study::status),
            Endpoint::StudyCancel => on(method, crate::study::cancel),
            Endpoint::StudyResult => on(method, crate::study::result),
            Endpoint::StudyUncertainty => on(method, crate::study::uncertainty),
            Endpoint::StudyScenario => on(method, crate::study::scenario),
            Endpoint::StudyConfiguration => on(method, crate::study::configuration),
            Endpoint::StudyFrames => on(method, crate::study::frames),
            Endpoint::StudyRetry => on(method, crate::study::retry),
            Endpoint::StudyRelease => on(method, crate::study::release),
            Endpoint::Cancel => on(method, cancel),
            Endpoint::Result => on(method, result),
            Endpoint::Geometry => on(method, geometry),
            Endpoint::Stream => on(method, crate::stream::upgrade),
            Endpoint::Ticket => on(method, crate::stream::mint_ticket),
            Endpoint::ResearchComparison => on(method, research_comparison),
            Endpoint::ResearchSensitivity => on(method, research_sensitivity),
            Endpoint::ResearchActionComparison => on(method, research_action_comparison),
            Endpoint::ResearchActionSensitivity => on(method, research_action_sensitivity),
            Endpoint::Policy => on(method, || async { Json(policy::current_policy()) }),
            Endpoint::ComparisonPolicy => on(method, crate::comparison::policy),
            Endpoint::StudyPolicy => on(method, crate::study::policy),
            Endpoint::DatasetSchema => on(method, || async { Json(hemo_dataset::json_schema()) }),
            Endpoint::Cases => on(method, list_cases),
            Endpoint::Case => on(method, case),
            Endpoint::Capabilities => on(method, |State(api): State<Api>| async move {
                Json(crate::routes::capabilities_with_reconstruction(
                    api.0.exams.is_some(),
                    api.0.exams.as_ref().is_some_and(|s| s.native_enabled()),
                    api.0.exams.as_ref().is_some_and(|s| s.meshing_enabled()),
                    api.0
                        .exams
                        .as_ref()
                        .is_some_and(|s| s.reconstruction_for_modality("CT")),
                    api.0
                        .exams
                        .as_ref()
                        .is_some_and(|s| s.reconstruction_for_modality("MR")),
                ))
            }),
            Endpoint::OpenApi => on(method, |State(api): State<Api>| async move {
                (
                    [(header::CONTENT_TYPE, "application/json")],
                    api.0.openapi.clone(),
                )
            }),
        };
        if endpoint.protected() {
            protected = protected.route(endpoint.path(), handler);
        } else {
            public = public.route(endpoint.path(), handler);
        }
    }
    public
        .merge(protected.route_layer(middleware::from_fn_with_state(api.clone(), authenticate)))
        .fallback(|| async { ApiError(StatusCode::NOT_FOUND, "not_found", "route not found") })
        .method_not_allowed_fallback(|| async {
            ApiError(
                StatusCode::METHOD_NOT_ALLOWED,
                "method_not_allowed",
                "method not allowed",
            )
        })
        .layer(DefaultBodyLimit::max(api.0.options.upload_bytes))
        .layer(middleware::from_fn_with_state(api.clone(), common))
        .with_state(api)
}
async fn common(State(api): State<Api>, mut request: Request, next: Next) -> Response {
    let exam_request = request.uri().path() == "/v1/exam-policy"
        || request.uri().path() == "/v1/exams"
        || request.uri().path().starts_with("/v1/exams/");
    // Slow POST bodies cannot occupy the admission slots reserved for reads
    // and cancellation/close. Work itself has separate bounded pools too.
    let admissions = if request.method() == Method::POST {
        &api.0.requests
    } else {
        &api.0.control_requests
    };
    let (response, permit) = match admissions.clone().try_acquire_owned() {
        Err(_) => (ApiError::busy().into_response(), None),
        Ok(permit) => {
            let limit = if request.method() == Method::POST
                && (matches!(request.uri().path(), "/v1/twins" | "/v1/exams")
                    || (request.uri().path().starts_with("/v1/exams/")
                        && (request.uri().path().ends_with("/anatomy")
                            || request.uri().path().ends_with("/solid-models")
                            || request.uri().path().ends_with("/corrections"))))
            {
                api.0.options.upload_bytes
            } else {
                api.0.options.json_bytes
            };
            let body = std::mem::replace(request.body_mut(), Body::empty());
            *request.body_mut() = Body::new(Limited::new(body, limit));
            (next.run(request).await, Some(permit))
        }
    };
    let mut response = response;
    response.headers_mut().insert(
        "x-hemo-data-policy",
        POLICY_VERSION.parse().expect("static policy"),
    );
    response.headers_mut().insert(
        header::LINK,
        "</v1/data-policy>; rel=\"privacy-policy\""
            .parse()
            .expect("static header"),
    );
    response.headers_mut().insert(
        header::CACHE_CONTROL,
        "no-store".parse().expect("static header"),
    );
    if exam_request {
        response.headers_mut().insert(
            "x-hemo-exam-policy",
            hemo_exams::POLICY_VERSION.parse().expect("static policy"),
        );
        response.headers_mut().insert(
            header::LINK,
            "</v1/exam-policy>; rel=\"privacy-policy\""
                .parse()
                .expect("static header"),
        );
    }
    response.headers_mut().insert(
        "x-content-type-options",
        "nosniff".parse().expect("static header"),
    );
    if let Some(permit) = permit {
        let body = std::mem::replace(response.body_mut(), Body::empty());
        *response.body_mut() = Body::new(ResponseLease {
            body,
            _permit: permit,
        });
    }
    response
}
/// Keep large exported buffers inside the admission budget until the consumer
/// releases the response, including slow readers and disconnected clients.
struct ResponseLease {
    body: Body,
    _permit: tokio::sync::OwnedSemaphorePermit,
}
impl http_body::Body for ResponseLease {
    type Data = axum::body::Bytes;
    type Error = axum::Error;
    fn poll_frame(
        self: std::pin::Pin<&mut Self>,
        cx: &mut std::task::Context<'_>,
    ) -> std::task::Poll<Option<std::result::Result<http_body::Frame<Self::Data>, Self::Error>>>
    {
        std::pin::Pin::new(&mut self.get_mut().body).poll_frame(cx)
    }
    fn is_end_stream(&self) -> bool {
        self.body.is_end_stream()
    }
    fn size_hint(&self) -> http_body::SizeHint {
        self.body.size_hint()
    }
}
pub(crate) fn single_header<'a>(headers: &'a HeaderMap, name: &str) -> Option<&'a str> {
    let mut values = headers.get_all(name).iter();
    let value = values.next()?.to_str().ok()?;
    if values.next().is_some() {
        return None;
    }
    Some(value)
}
async fn authenticate(State(api): State<Api>, mut request: Request, next: Next) -> Response {
    let owner = single_header(request.headers(), "authorization")
        .and_then(|s| {
            let (scheme, token) = s.split_once(' ')?;
            if !scheme.eq_ignore_ascii_case("bearer") {
                return None;
            }
            api.0.authenticator.authenticate(token)
        })
        .or_else(|| {
            if request.headers().contains_key("authorization") {
                None
            } else {
                crate::stream::ticket_owner(&api, &request)
            }
        });
    let Some(owner) = owner else {
        return ApiError(
            StatusCode::UNAUTHORIZED,
            "unauthorized",
            "valid authentication required",
        )
        .into_response();
    };
    if request.method() == Method::POST
        && request.uri().path() == "/v1/twins"
        && single_header(request.headers(), "x-hemo-data-policy-ack") != Some(POLICY_VERSION)
    {
        return ApiError(
            StatusCode::PRECONDITION_REQUIRED,
            "policy_ack_required",
            "acknowledge the current individual-case retention policy before upload",
        )
        .into_response();
    }
    if api.0.closing.load(Ordering::Acquire) {
        return ApiError::busy().into_response();
    }
    if request.method() == Method::POST
        && (request.uri().path() == "/v1/exams"
            || (request.uri().path().starts_with("/v1/exams/")
                && (request.uri().path().ends_with("/anatomy")
                    || request.uri().path().ends_with("/solid-models")
                    || request.uri().path().ends_with("/meshes")
                    || request.uri().path().ends_with("/reconstructions")
                    || request.uri().path().ends_with("/corrections"))))
        && single_header(request.headers(), "x-hemo-exam-policy-ack")
            != Some(hemo_exams::POLICY_VERSION)
    {
        return ApiError(
            StatusCode::PRECONDITION_REQUIRED,
            "exam_policy_ack_required",
            "acknowledge the current private exam policy before upload",
        )
        .into_response();
    }
    request.extensions_mut().insert(owner);
    next.run(request).await
}
pub(crate) fn id(value: &str) -> Result<Uuid> {
    Uuid::parse_str(value).map_err(|_| ApiError::bad("invalid UUID"))
}
pub(crate) async fn json_body<T: DeserializeOwned>(
    request: Request,
    limit: usize,
    timeout: std::time::Duration,
) -> Result<T> {
    if single_header(request.headers(), "content-type")
        .and_then(|s| s.split(';').next())
        .map(str::trim)
        != Some("application/json")
    {
        return Err(ApiError(
            StatusCode::UNSUPPORTED_MEDIA_TYPE,
            "content_type",
            "application/json required",
        ));
    }
    let bytes = tokio::time::timeout(timeout, to_bytes(request.into_body(), limit))
        .await
        .map_err(|_| {
            ApiError(
                StatusCode::REQUEST_TIMEOUT,
                "upload_timeout",
                "upload deadline exceeded",
            )
        })?
        .map_err(|e| {
            if is_length_error(&e) {
                ApiError::large()
            } else {
                ApiError::bad("invalid request body")
            }
        })?;
    serde_json::from_slice(&bytes)
        .map_err(|_| ApiError::bad("invalid JSON request or unknown fields"))
}
struct Upload {
    options: CreateOptions,
    mesh: BoundedBuffer,
    clinical: BoundedBuffer,
    signal: Option<BoundedBuffer>,
}
async fn upload(request: Request, api: &Api) -> Result<Upload> {
    let mut multipart = Multipart::from_request(request, api)
        .await
        .map_err(|_| ApiError::bad("multipart/form-data with boundary required"))?;
    let (mut options, mut mesh, mut clinical, mut signal) = (None, None, None, None);
    while let Some(mut field) = multipart.next_field().await.map_err(multipart_error)? {
        let name = field
            .name()
            .ok_or_else(|| ApiError::bad("multipart field name required"))?
            .to_owned();
        let (slot, limit) = match name.as_str() {
            "options" => (&mut options, api.0.options.json_bytes),
            "mesh" => (&mut mesh, api.0.options.upload_bytes),
            "clinical" => (&mut clinical, api.0.options.json_bytes),
            "inflow" => (&mut signal, api.0.options.signal_bytes),
            _ => return Err(ApiError::bad("unknown multipart field")),
        };
        if slot.is_some() {
            return Err(ApiError::bad("duplicate multipart field"));
        }
        let mut buffer = BoundedBuffer::new(limit);
        while let Some(chunk) = field.chunk().await.map_err(multipart_error)? {
            buffer.push(&chunk).map_err(|_| ApiError::large())?;
        }
        *slot = Some(buffer);
    }
    Ok(Upload {
        options: serde_json::from_slice(
            options
                .ok_or_else(|| ApiError::bad("options field required"))?
                .as_bytes(),
        )
        .map_err(|_| ApiError::bad("invalid creation options or unknown fields"))?,
        mesh: mesh.ok_or_else(|| ApiError::bad("mesh field required"))?,
        clinical: clinical.ok_or_else(|| ApiError::bad("clinical field required"))?,
        signal,
    })
}
pub(crate) fn multipart_error(error: axum::extract::multipart::MultipartError) -> ApiError {
    if error.status() == StatusCode::PAYLOAD_TOO_LARGE || is_length_error(&error) {
        ApiError::large()
    } else {
        ApiError::bad("invalid multipart body")
    }
}
fn is_length_error(error: &(dyn std::error::Error + 'static)) -> bool {
    let mut current = Some(error);
    while let Some(error) = current {
        if error.is::<http_body_util::LengthLimitError>() {
            return true;
        }
        current = error.source();
    }
    false
}
async fn create_twin(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    request: Request,
) -> Result<Response> {
    let permit = api.permit()?; // Reserve before reading up to 500 MB, no wait queue.
    let upload = tokio::time::timeout(api.0.options.upload_timeout, upload(request, &api))
        .await
        .map_err(|_| {
            ApiError(
                StatusCode::REQUEST_TIMEOUT,
                "upload_timeout",
                "upload deadline exceeded",
            )
        })??;
    let options = api.0.options;
    blocking(permit, move || {
        let (twin, context) = crate::inputs::create(
            upload.options,
            upload.mesh.as_bytes(),
            upload.clinical.as_bytes(),
            upload.signal.as_ref().map(BoundedBuffer::as_bytes),
            Limits {
                input_bytes: options.upload_bytes,
                ..Default::default()
            },
            options.centerlines,
            options.twins,
        )?;
        let info = twin_info(&twin);
        let id = api.0.registry.insert(owner, twin, context)?;
        let info = CreatedTwin {
            twin: info,
            policy: policy::current_policy(),
            lease_seconds: options.sessions.idle_ttl.as_secs_f64(),
        };
        Ok((
            StatusCode::CREATED,
            [(header::LOCATION, format!("/v1/twins/{id}"))],
            Json(info),
        )
            .into_response())
    })
    .await
}

struct LimitedJson {
    bytes: Vec<u8>,
    limit: usize,
    exceeded: bool,
}
impl std::io::Write for LimitedJson {
    fn write(&mut self, chunk: &[u8]) -> std::io::Result<usize> {
        if chunk.len() > self.limit.saturating_sub(self.bytes.len()) {
            self.exceeded = true;
            return Err(std::io::Error::other("comparison response limit"));
        }
        self.bytes.extend_from_slice(chunk);
        Ok(chunk.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}

async fn research_comparison(State(api): State<Api>, request: Request) -> Result<Response> {
    let permit = api.permit()?;
    let manifest: hemo_research::Manifest = json_body(
        request,
        api.0.options.json_bytes,
        api.0.options.upload_timeout,
    )
    .await?;
    let limit = api
        .0
        .options
        .export_bytes
        .min(hemo_research::SERVICE_MAX_RESPONSE_BYTES);
    blocking(permit, move || {
        let response = hemo_research::execute_service(&manifest)?;
        let mut output = LimitedJson {
            bytes: Vec::new(),
            limit,
            exceeded: false,
        };
        if serde_json::to_writer(&mut output, &response).is_err() {
            if output.exceeded {
                return Err(ApiError(
                    StatusCode::PAYLOAD_TOO_LARGE,
                    "result_too_large",
                    "comparison response exceeds byte limit",
                ));
            }
            return Err(ApiError::internal());
        }
        Ok(([(header::CONTENT_TYPE, "application/json")], output.bytes).into_response())
    })
    .await
}
async fn research_sensitivity(State(api): State<Api>, request: Request) -> Result<Response> {
    let permit = api.permit()?;
    let input: hemo_research::ServiceSensitivityRequest = json_body(
        request,
        api.0.options.json_bytes,
        api.0.options.upload_timeout,
    )
    .await?;
    let limit = api
        .0
        .options
        .export_bytes
        .min(hemo_research::SERVICE_MAX_RESPONSE_BYTES);
    blocking(permit, move || {
        let response = hemo_research::execute_service_sensitivity(&input)?;
        let mut output = LimitedJson {
            bytes: Vec::new(),
            limit,
            exceeded: false,
        };
        if serde_json::to_writer(&mut output, &response).is_err() {
            if output.exceeded {
                return Err(ApiError(
                    StatusCode::PAYLOAD_TOO_LARGE,
                    "result_too_large",
                    "sensitivity response exceeds byte limit",
                ));
            }
            return Err(ApiError::internal());
        }
        Ok(([(header::CONTENT_TYPE, "application/json")], output.bytes).into_response())
    })
    .await
}
async fn research_action_comparison(State(api): State<Api>, request: Request) -> Result<Response> {
    let permit = api.permit()?;
    let manifest: hemo_research::ActionManifest = json_body(
        request,
        api.0.options.json_bytes,
        api.0.options.upload_timeout,
    )
    .await?;
    let limit = api
        .0
        .options
        .export_bytes
        .min(hemo_research::SERVICE_MAX_RESPONSE_BYTES);
    blocking(permit, move || {
        let response = hemo_research::execute_action_service(&manifest)?;
        limited_research_response(&response, limit)
    })
    .await
}
async fn research_action_sensitivity(State(api): State<Api>, request: Request) -> Result<Response> {
    let permit = api.permit()?;
    let input: hemo_research::ServiceActionSensitivityRequest = json_body(
        request,
        api.0.options.json_bytes,
        api.0.options.upload_timeout,
    )
    .await?;
    let limit = api
        .0
        .options
        .export_bytes
        .min(hemo_research::SERVICE_MAX_RESPONSE_BYTES);
    blocking(permit, move || {
        let response = hemo_research::execute_action_service_sensitivity(&input)?;
        limited_research_response(&response, limit)
    })
    .await
}
fn limited_research_response(response: &Value, limit: usize) -> Result<Response> {
    let mut output = LimitedJson {
        bytes: Vec::new(),
        limit,
        exceeded: false,
    };
    if serde_json::to_writer(&mut output, response).is_err() {
        if output.exceeded {
            return Err(ApiError(
                StatusCode::PAYLOAD_TOO_LARGE,
                "result_too_large",
                "research response exceeds byte limit",
            ));
        }
        return Err(ApiError::internal());
    }
    Ok(([(header::CONTENT_TYPE, "application/json")], output.bytes).into_response())
}
async fn status(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
) -> Result<Json<Value>> {
    let id = id(&value)?;
    blocking(api.control_permit()?, move || {
        let (status, info) = api.0.registry.read_status(id, owner, twin_info)?;
        Ok(Json(json!(StatusInfo {
            session: session_info(status, api.0.clock.now()),
            twin: info
        })))
    })
    .await
}
async fn close(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
) -> Result<Response> {
    let id = id(&value)?;
    blocking(api.control_permit()?, move || {
        let status = api.0.registry.close(id, owner, CloseReason::Explicit)?;
        let code = if matches!(status.state, SessionState::Published { .. }) {
            StatusCode::OK
        } else {
            StatusCode::ACCEPTED
        };
        Ok((code, Json(session_info(status, api.0.clock.now()))).into_response())
    })
    .await
}
async fn intervene(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
    request: Request,
) -> Result<Json<Value>> {
    let id = id(&value)?;
    let batch: InterventionBatch = json_body(
        request,
        api.0.options.json_bytes,
        api.0.options.upload_timeout,
    )
    .await?;
    if batch.interventions.is_empty() || batch.interventions.len() > 64 {
        return Err(ApiError::bad("batch requires 1 to 64 interventions"));
    }
    let actions = batch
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
        let revision = api.0.registry.intervene(id, owner, &engine, &actions)?;
        Ok(Json(json!(RevisionInfo {
            twin_id: id,
            revision_id: revision.as_uuid()
        })))
    })
    .await
}
async fn simulate(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
    request: Request,
) -> Result<Json<Value>> {
    let id = id(&value)?;
    let input: RunInput = json_body(
        request,
        api.0.options.json_bytes,
        api.0.options.upload_timeout,
    )
    .await?;
    if matches!(input.solver, SolverInput::Neural3d) {
        return Err(Error::Unsupported("trained neural 3D inference is not available").into());
    }
    blocking(api.permit()?, move || {
        let job = api.0.registry.prepare_simulation(id, owner)?;
        if !input.solver.matches_model(job.model_kind()) {
            job.cancellation_handle().cancel();
            return Err(Error::InvalidInput(
                "requested solver does not match the configured model",
            )
            .into());
        }
        let lease = crate::stream::RunLease::new(api.0.hub.clone(), owner, job.identity());
        let completion = job.execute_observed(
            SimulationRequest {
                duration: Time::new::<second>(input.duration_seconds),
                sample_interval: Time::new::<second>(input.sample_interval_seconds),
            },
            |progress| api.0.hub.progress(owner, progress),
        );
        let result = match api.0.registry.commit_simulation(completion) {
            Ok(result) => result,
            Err(error) => {
                let error = ApiError::from(error);
                lease.failed(error.1);
                return Err(error);
            }
        };
        lease.committed(&result);
        Ok(Json(json!(run_info(&result))))
    })
    .await
}
async fn cancel(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
) -> Result<Json<Value>> {
    let id = id(&value)?;
    blocking(api.control_permit()?, move || {
        Ok(Json(json!(CancelInfo {
            cancel_requested: api.0.registry.cancel_simulation(id, owner)?
        })))
    })
    .await
}
pub(crate) fn frame_json(frame: &hemo_twin_state::assembly::NetworkFrame) -> Value {
    json!(frame_info(frame))
}
#[derive(Deserialize)]
#[serde(default, deny_unknown_fields)]
struct Page {
    after: Option<Uuid>,
    limit: usize,
}
impl Default for Page {
    fn default() -> Self {
        Self {
            after: None,
            limit: 100,
        }
    }
}
async fn list_cases(
    State(api): State<Api>,
    query: std::result::Result<Query<Page>, axum::extract::rejection::QueryRejection>,
) -> Result<Json<Value>> {
    let Query(page) = query.map_err(|_| ApiError::bad("invalid dataset pagination"))?;
    if !(1..=1000).contains(&page.limit) {
        return Err(ApiError::bad("limit must be 1 to 1000"));
    }
    blocking(api.control_permit()?, move || {
        let cases = api.0.repository.list(page.after, page.limit)?;
        Ok(Json(json!(CasePage {
            next_after: if cases.len() == page.limit {
                cases.last().copied()
            } else {
                None
            },
            cases
        })))
    })
    .await
}
async fn case(State(api): State<Api>, Path(value): Path<String>) -> Result<Response> {
    let id = id(&value)?;
    blocking(api.control_permit()?, move || {
        let bytes = api.0.repository.get_json(id)?;
        hemo_dataset::validate_public_json(id, &bytes)?;
        Ok(([(header::CONTENT_TYPE, "application/json")], bytes).into_response())
    })
    .await
}
#[derive(Deserialize)]
#[serde(default, deny_unknown_fields)]
struct ResultPage {
    run_id: Option<Uuid>,
    offset: usize,
    limit: usize,
}
impl Default for ResultPage {
    fn default() -> Self {
        Self {
            run_id: None,
            offset: 0,
            limit: 64,
        }
    }
}
async fn result(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
    query: std::result::Result<Query<ResultPage>, axum::extract::rejection::QueryRejection>,
) -> Result<Json<Value>> {
    let id = id(&value)?;
    let Query(page) = query.map_err(|_| ApiError::bad("invalid result pagination"))?;
    if !(1..=256).contains(&page.limit) || (page.offset > 0 && page.run_id.is_none()) {
        return Err(ApiError::bad(
            "limit must be 1 to 256; continuation requires run_id",
        ));
    }
    blocking(api.control_permit()?, move || {
        let result = api
            .0
            .registry
            .read(id, owner, |t| t.latest_result().cloned())?
            .ok_or(ApiError(
                StatusCode::NOT_FOUND,
                "no_result",
                "no completed simulation",
            ))?;
        if page.run_id.is_some_and(|id| id != result.run_id) {
            return Err(ApiError(
                StatusCode::CONFLICT,
                "run_changed",
                "simulation result changed",
            ));
        }
        if page.offset > result.frames.len() {
            return Err(ApiError::bad("frame offset out of range"));
        }
        let end = (page.offset + page.limit).min(result.frames.len());
        let frames = result.frames[page.offset..end]
            .iter()
            .map(frame_info)
            .collect::<Vec<_>>();
        Ok(Json(json!(ResultInfo {
            run: run_info(&result),
            offset: page.offset,
            next_offset: if end < result.frames.len() {
                Some(end)
            } else {
                None
            },
            frames
        })))
    })
    .await
}
#[derive(Deserialize)]
#[serde(default, deny_unknown_fields)]
struct GeometryQuery {
    format: ExportFormat,
    gzip: bool,
}
impl Default for GeometryQuery {
    fn default() -> Self {
        Self {
            format: ExportFormat::Glb,
            gzip: false,
        }
    }
}
async fn geometry(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
    query: std::result::Result<Query<GeometryQuery>, axum::extract::rejection::QueryRejection>,
) -> Result<Response> {
    let id = id(&value)?;
    let Query(query) = query.map_err(|_| ApiError::bad("invalid geometry export options"))?;
    blocking(api.permit()?, move || {
        let anatomy = api
            .0
            .registry
            .read(id, owner, |t| t.active_revision().clone())?;
        let payload = BufferVisualizationExporter.export(
            anatomy.surface().mesh(),
            &VertexFields::default(),
            ExportOptions {
                format: query.format,
                compression: if query.gzip {
                    Compression::Gzip
                } else {
                    Compression::None
                },
                maximum_bytes: api.0.options.export_bytes,
            },
        )?;
        let mut response =
            ([(header::CONTENT_TYPE, payload.media_type)], payload.bytes).into_response();
        if let Some(encoding) = payload.content_encoding {
            response.headers_mut().insert(
                header::CONTENT_ENCODING,
                encoding.parse().expect("static encoding"),
            );
        }
        response.headers_mut().insert(
            "x-hemo-revision",
            anatomy
                .id()
                .as_uuid()
                .to_string()
                .parse()
                .expect("UUID header"),
        );
        response
            .headers_mut()
            .insert("x-hemo-fields", "none".parse().expect("static header"));
        Ok(response)
    })
    .await
}
