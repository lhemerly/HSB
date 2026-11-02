//! Owned raw imaging stays outside the scientific publication repository.
pub(crate) mod anatomy;
pub(crate) mod meshing;
pub(crate) mod reconstruction;
pub(crate) mod solid;
use crate::{
    Api, blocking,
    error::{ApiError, Result},
    transport::{id, json_body, multipart_error},
};
use axum::{
    Json,
    body::{Body, Bytes},
    extract::{Extension, FromRequest, Multipart, Path, Request, State},
    http::{StatusCode, header},
    response::{IntoResponse, Response},
};
use hemo_exams::{Artifact, CineGrouping, Exam, ExamStore, Source, SourceKind};
use hemo_io::BoundedBuffer;
use hemo_lifecycle::OwnerId;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::sync::Arc;
use zeroize::Zeroizing;

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub(crate) struct ExamSourceInput {
    pub kind: SourceKind,
    pub reference: Option<String>,
    pub license: Option<String>,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub(crate) struct ExamUploadInput {
    pub kind: SourceKind,
    pub reference: Option<String>,
    pub license: Option<String>,
    #[serde(default)]
    pub cine_grouping: CineGrouping,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub(crate) struct ExamPreviewInput {
    pub series_id: String,
}
#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub(crate) struct ExamPolicy {
    pub version: &'static str,
    pub disclosure: &'static str,
}
#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub(crate) struct ExamDeleted {
    pub deleted: bool,
}
pub(crate) async fn policy() -> Json<ExamPolicy> {
    Json(ExamPolicy {
        version: hemo_exams::POLICY_VERSION,
        disclosure: hemo_exams::POLICY,
    })
}
fn store(api: &Api) -> Result<Arc<ExamStore>> {
    api.0.exams.clone().ok_or(ApiError(
        StatusCode::SERVICE_UNAVAILABLE,
        "exam_unavailable",
        "private exam storage is not configured",
    ))
}
fn error(error: hemo_exams::Error) -> ApiError {
    match error {
        hemo_exams::Error::NotFound => ApiError(
            StatusCode::NOT_FOUND,
            "not_found",
            "exam or artifact not found",
        ),
        hemo_exams::Error::Capacity => ApiError::busy(),
        hemo_exams::Error::ReconstructionUnavailable => ApiError(
            StatusCode::SERVICE_UNAVAILABLE,
            "exam_reconstruction_unavailable",
            "exam reconstruction is not configured on this host",
        ),
        hemo_exams::Error::MeshingUnavailable => ApiError(
            StatusCode::SERVICE_UNAVAILABLE,
            "exam_meshing_unavailable",
            "exam meshing is not configured on this host",
        ),
        hemo_exams::Error::NativeUnavailable => ApiError(
            StatusCode::SERVICE_UNAVAILABLE,
            "native_exam_unavailable",
            "native exam simulation is not configured on this host",
        ),
        hemo_exams::Error::Busy => ApiError(
            StatusCode::CONFLICT,
            "exam_busy",
            "cancel processing and wait for completion before deletion or another exam job",
        ),
        hemo_exams::Error::Invalid(message) => {
            ApiError(StatusCode::UNPROCESSABLE_ENTITY, "invalid_exam", message)
        }
        hemo_exams::Error::Model(e) => e.into(),
        _ => ApiError::internal(),
    }
}

pub(crate) async fn create(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    request: Request,
) -> Result<Response> {
    let store = store(&api)?;
    // The worker budget covers upload buffers, inspection and durable writes.
    let permit = api.permit()?;
    let limits = store.options();
    let input_limit = limits.input_bytes.min(api.0.options.upload_bytes);
    let upload = async {
        let mut multipart = Multipart::from_request(request, &api)
            .await
            .map_err(|_| ApiError::bad("multipart/form-data with boundary required"))?;
        let mut source = None;
        let mut instances = Vec::new();
        let mut total = 0usize;
        while let Some(mut field) = multipart.next_field().await.map_err(multipart_error)? {
            let name = field
                .name()
                .ok_or_else(|| ApiError::bad("multipart field name required"))?
                .to_owned();
            let limit = match name.as_str() {
                "options" if source.is_none() => api.0.options.json_bytes,
                "dicom" if instances.len() < limits.maximum_files => {
                    input_limit.saturating_sub(total)
                }
                _ => {
                    return Err(ApiError::bad(
                        "unknown, duplicate or excessive multipart field",
                    ));
                }
            };
            let mut bytes = BoundedBuffer::new(limit);
            while let Some(chunk) = field.chunk().await.map_err(multipart_error)? {
                bytes.push(&chunk).map_err(|_| ApiError::large())?;
            }
            if name == "options" {
                source = Some(
                    serde_json::from_slice::<ExamUploadInput>(bytes.as_bytes())
                        .map_err(|_| ApiError::bad("invalid exam options or unknown fields"))?,
                );
            } else {
                total = total
                    .checked_add(bytes.as_bytes().len())
                    .ok_or_else(ApiError::large)?;
                instances.push(bytes);
            }
        }
        Ok::<_, ApiError>((
            source.ok_or_else(|| ApiError::bad("exam options required"))?,
            instances,
        ))
    };
    let (source, instances) = tokio::time::timeout(api.0.options.upload_timeout, upload)
        .await
        .map_err(|_| {
            ApiError(
                StatusCode::REQUEST_TIMEOUT,
                "upload_timeout",
                "upload deadline exceeded",
            )
        })??;
    let exam = blocking(permit, move || {
        let refs: Vec<_> = instances.iter().map(|b| b.as_bytes()).collect();
        store
            .create_with_grouping(
                owner.as_uuid(),
                Source {
                    kind: source.kind,
                    reference: source.reference,
                    license: source.license,
                },
                &refs,
                source.cine_grouping,
            )
            .map_err(error)
    })
    .await?;
    Ok((
        StatusCode::CREATED,
        [(header::LOCATION, format!("/v1/exams/{}", exam.exam_id))],
        Json(exam),
    )
        .into_response())
}
pub(crate) async fn status(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
) -> Result<Json<Exam>> {
    let id = id(&value)?;
    let store = store(&api)?;
    blocking(api.control_permit()?, move || {
        store.get(id, owner.as_uuid()).map(Json).map_err(error)
    })
    .await
}
pub(crate) async fn list(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
) -> Result<Json<Vec<hemo_exams::ExamListItem>>> {
    let store = store(&api)?;
    blocking(api.control_permit()?, move || {
        store.list(owner.as_uuid()).map(Json).map_err(error)
    })
    .await
}
pub(crate) async fn delete(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
) -> Result<Json<ExamDeleted>> {
    let id = id(&value)?;
    let store = store(&api)?;
    blocking(api.control_permit()?, move || {
        store.delete(id, owner.as_uuid()).map_err(error)?;
        Ok(Json(ExamDeleted { deleted: true }))
    })
    .await
}
pub(crate) async fn cancel(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
) -> Result<Json<Exam>> {
    let id = id(&value)?;
    let store = store(&api)?;
    blocking(api.control_permit()?, move || {
        store.cancel(id, owner.as_uuid()).map(Json).map_err(error)
    })
    .await
}
pub(crate) async fn preview(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
    request: Request,
) -> Result<Response> {
    let id = id(&value)?;
    let store = store(&api)?;
    let permit = api.permit()?;
    let input: ExamPreviewInput = json_body(
        request,
        api.0.options.json_bytes,
        api.0.options.upload_timeout,
    )
    .await?;
    // Metadata writes are blocking too; hand the same work permit to the job.
    let (exam, job, permit) = tokio::task::spawn_blocking(move || {
        let (exam, job) = store
            .start_preview(id, owner.as_uuid(), &input.series_id)
            .map_err(error)?;
        Ok::<_, ApiError>((exam, job, permit))
    })
    .await
    .map_err(|_| ApiError::internal())??;
    tokio::task::spawn_blocking(move || {
        let _permit = permit;
        job.run();
    });
    Ok((StatusCode::ACCEPTED, Json(exam)).into_response())
}
struct PrivateBytes(Zeroizing<Vec<u8>>);
impl AsRef<[u8]> for PrivateBytes {
    fn as_ref(&self) -> &[u8] {
        self.0.as_slice()
    }
}
pub(crate) async fn artifact(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path((value, name)): Path<(String, String)>,
) -> Result<Response> {
    let id = id(&value)?;
    let store = store(&api)?;
    let kind = match name.as_str() {
        "preview.html" => Artifact::Preview,
        "volume.nrrd" => Artifact::Volume,
        _ => {
            return Err(ApiError(
                StatusCode::NOT_FOUND,
                "not_found",
                "exam or artifact not found",
            ));
        }
    };
    let limit = api.0.options.export_bytes;
    let bytes = blocking(api.control_permit()?, move || {
        let (bytes, info) = store.artifact(id, owner.as_uuid(), kind).map_err(error)?;
        if info.bytes > limit {
            return Err(ApiError::large());
        }
        Ok(bytes)
    })
    .await?;
    Ok((
        [
            (header::CONTENT_TYPE, kind.media_type()),
            (
                header::CONTENT_DISPOSITION,
                match kind {
                    Artifact::Preview => "inline; filename=\"preview.html\"",
                    Artifact::Volume => "attachment; filename=\"volume.nrrd\"",
                },
            ),
        ],
        Body::from(Bytes::from_owner(PrivateBytes(bytes))),
    )
        .into_response())
}
