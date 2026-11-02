//! Backend-only prediction, correction and geometry selection; no visualization UI.
use super::*;
use hemo_exams::reconstruction::{
    AnatomyInput, CorrectionInput as StoreCorrectionInput, Input, Reconstruction,
};

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "ExamReconstructionCorrectionInput")]
pub(crate) struct CorrectionInput {
    pub parent_labels_sha256: String,
    pub source: ExamSourceInput,
}

async fn admit(api: &Api, owner: OwnerId, exam: uuid::Uuid) -> Result<Arc<ExamStore>> {
    let store = store(api)?;
    let checked = store.clone();
    blocking(api.control_permit()?, move || {
        checked.get(exam, owner.as_uuid()).map_err(error)
    })
    .await?;
    Ok(store)
}
fn accepted(exam: uuid::Uuid, r: Reconstruction) -> Response {
    (
        StatusCode::ACCEPTED,
        [(
            header::LOCATION,
            format!("/v1/exams/{exam}/reconstructions/{}", r.reconstruction_id),
        )],
        Json(r),
    )
        .into_response()
}
pub(crate) async fn create(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(exam): Path<String>,
    request: Request,
) -> Result<Response> {
    let exam = id(&exam)?;
    let store = admit(&api, owner, exam).await?;
    if !store.reconstruction_enabled() {
        return Err(error(hemo_exams::Error::ReconstructionUnavailable));
    }
    let permit = api.permit()?;
    let input: Input = json_body(
        request,
        api.0.options.json_bytes,
        api.0.options.upload_timeout,
    )
    .await?;
    let (r, job, permit) = tokio::task::spawn_blocking(move || {
        let (r, j) = store
            .start_reconstruction(exam, owner.as_uuid(), input)
            .map_err(error)?;
        Ok::<_, ApiError>((r, j, permit))
    })
    .await
    .map_err(|_| ApiError::internal())??;
    tokio::task::spawn_blocking(move || {
        let _permit = permit;
        job.run();
    });
    Ok(accepted(exam, r))
}
pub(crate) async fn status(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path((exam, reconstruction)): Path<(String, String)>,
) -> Result<Json<Reconstruction>> {
    let (exam, reconstruction) = (id(&exam)?, id(&reconstruction)?);
    let store = store(&api)?;
    blocking(api.control_permit()?, move || {
        store
            .reconstruction(exam, owner.as_uuid(), reconstruction)
            .map(Json)
            .map_err(error)
    })
    .await
}
pub(crate) async fn cancel(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path((exam, reconstruction)): Path<(String, String)>,
) -> Result<Json<Reconstruction>> {
    let (exam, reconstruction) = (id(&exam)?, id(&reconstruction)?);
    let store = store(&api)?;
    blocking(api.control_permit()?, move || {
        store
            .cancel_reconstruction(exam, owner.as_uuid(), reconstruction)
            .map(Json)
            .map_err(error)
    })
    .await
}
pub(crate) async fn delete(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path((exam, reconstruction)): Path<(String, String)>,
) -> Result<Json<ExamDeleted>> {
    let (exam, reconstruction) = (id(&exam)?, id(&reconstruction)?);
    let store = store(&api)?;
    blocking(api.control_permit()?, move || {
        store
            .delete_reconstruction(exam, owner.as_uuid(), reconstruction)
            .map_err(error)?;
        Ok(Json(ExamDeleted { deleted: true }))
    })
    .await
}
pub(crate) async fn correct(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path((exam, parent)): Path<(String, String)>,
    request: Request,
) -> Result<Response> {
    let (exam, parent) = (id(&exam)?, id(&parent)?);
    let store = admit(&api, owner, exam).await?;
    let checked = store.clone();
    blocking(api.control_permit()?, move || {
        checked
            .reconstruction(exam, owner.as_uuid(), parent)
            .map_err(error)
    })
    .await?;
    let permit = api.permit()?;
    let input_limit = store.options().input_bytes.min(api.0.options.upload_bytes);
    let upload = async {
        let mut multipart = Multipart::from_request(request, &api)
            .await
            .map_err(|_| ApiError::bad("multipart/form-data with boundary required"))?;
        let (mut options, mut labels) = (None, None);
        while let Some(mut field) = multipart.next_field().await.map_err(multipart_error)? {
            let name = field
                .name()
                .ok_or_else(|| ApiError::bad("multipart field name required"))?
                .to_owned();
            let (slot, limit) = match name.as_str() {
                "options" => (&mut options, api.0.options.json_bytes),
                "labelmap" => (&mut labels, input_limit),
                _ => return Err(ApiError::bad("unknown correction multipart field")),
            };
            if slot.is_some() {
                return Err(ApiError::bad("duplicate correction multipart field"));
            }
            let mut bytes = BoundedBuffer::new(limit);
            while let Some(chunk) = field.chunk().await.map_err(multipart_error)? {
                bytes.push(&chunk).map_err(|_| ApiError::large())?;
            }
            *slot = Some(bytes);
        }
        let options = options.ok_or_else(|| ApiError::bad("correction options required"))?;
        let options: CorrectionInput = serde_json::from_slice(options.as_bytes())
            .map_err(|_| ApiError::bad("invalid correction options or unknown fields"))?;
        Ok::<_, ApiError>((
            options,
            labels.ok_or_else(|| ApiError::bad("corrected labelmap required"))?,
        ))
    };
    let (input, labels) = tokio::time::timeout(api.0.options.upload_timeout, upload)
        .await
        .map_err(|_| {
            ApiError(
                StatusCode::REQUEST_TIMEOUT,
                "upload_timeout",
                "upload deadline exceeded",
            )
        })??;
    let (r, job, permit) = tokio::task::spawn_blocking(move || {
        let input = StoreCorrectionInput {
            parent_labels_sha256: input.parent_labels_sha256,
            source: Source {
                kind: input.source.kind,
                reference: input.source.reference,
                license: input.source.license,
            },
        };
        let (r, j) = store
            .start_reconstruction_correction(
                exam,
                owner.as_uuid(),
                parent,
                input,
                labels.into_zeroizing(),
            )
            .map_err(error)?;
        Ok::<_, ApiError>((r, j, permit))
    })
    .await
    .map_err(|_| ApiError::internal())??;
    tokio::task::spawn_blocking(move || {
        let _permit = permit;
        job.run();
    });
    Ok(accepted(exam, r))
}
pub(crate) async fn anatomy(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path((exam, reconstruction)): Path<(String, String)>,
    request: Request,
) -> Result<Response> {
    let (exam, reconstruction) = (id(&exam)?, id(&reconstruction)?);
    let store = admit(&api, owner, exam).await?;
    let permit = api.permit()?;
    let input: AnatomyInput = json_body(
        request,
        api.0.options.json_bytes,
        api.0.options.upload_timeout,
    )
    .await?;
    let (e, job, permit) = tokio::task::spawn_blocking(move || {
        let (e, j) = store
            .start_anatomy_from_reconstruction(exam, owner.as_uuid(), reconstruction, input.label)
            .map_err(error)?;
        Ok::<_, ApiError>((e, j, permit))
    })
    .await
    .map_err(|_| ApiError::internal())??;
    tokio::task::spawn_blocking(move || {
        let _permit = permit;
        job.run();
    });
    Ok((StatusCode::ACCEPTED, Json(e)).into_response())
}
pub(crate) async fn artifact(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path((exam, reconstruction, name)): Path<(String, String, String)>,
) -> Result<Response> {
    let (exam, reconstruction) = (id(&exam)?, id(&reconstruction)?);
    let store = store(&api)?;
    let limit = api.0.options.export_bytes;
    let artifact = name.clone();
    let bytes = blocking(api.control_permit()?, move || {
        let (bytes, _) = store
            .reconstruction_artifact(exam, owner.as_uuid(), reconstruction, &artifact)
            .map_err(error)?;
        if bytes.len() > limit {
            return Err(ApiError::large());
        }
        Ok(bytes)
    })
    .await?;
    let mime = if name.ends_with(".json") {
        "application/json"
    } else if name.ends_with(".log") {
        "text/plain; charset=utf-8"
    } else {
        "application/octet-stream"
    };
    let disposition = header::HeaderValue::from_str(&format!("attachment; filename=\"{name}\""))
        .map_err(|_| ApiError::internal())?;
    Ok((
        [
            (header::CONTENT_TYPE, header::HeaderValue::from_static(mime)),
            (header::CONTENT_DISPOSITION, disposition),
        ],
        Body::from(Bytes::from_owner(PrivateBytes(bytes))),
    )
        .into_response())
}
