use super::*;
use hemo_exams::anatomy::{AnatomyArtifact, Import, Structure};

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub(crate) struct AnatomyInput {
    pub series_id: String,
    pub label: u32,
    pub labelmap_scale_to_m: f64,
    pub structure: Structure,
    pub source: ExamSourceInput,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub(crate) struct AnatomyReviewInput {
    pub geometry_checked: bool,
    pub anatomical_label_checked: bool,
    pub limitations_acknowledged: bool,
}

pub(crate) async fn upload(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
    request: Request,
) -> Result<Response> {
    let id = id(&value)?;
    let store = store(&api)?;
    let checked = store.clone();
    blocking(api.control_permit()?, move || {
        checked.get(id, owner.as_uuid()).map_err(error)
    })
    .await?;
    let permit = api.permit()?;
    let input_limit = store.options().input_bytes.min(api.0.options.upload_bytes);
    let upload = async {
        let mut multipart = Multipart::from_request(request, &api)
            .await
            .map_err(|_| ApiError::bad("multipart/form-data with boundary required"))?;
        let (mut options, mut labelmap) = (None, None);
        while let Some(mut field) = multipart.next_field().await.map_err(multipart_error)? {
            let name = field
                .name()
                .ok_or_else(|| ApiError::bad("multipart field name required"))?
                .to_owned();
            let (slot, limit) = match name.as_str() {
                "options" => (&mut options, api.0.options.json_bytes),
                "labelmap" => (&mut labelmap, input_limit),
                _ => return Err(ApiError::bad("unknown anatomy multipart field")),
            };
            if slot.is_some() {
                return Err(ApiError::bad("duplicate anatomy multipart field"));
            }
            let mut bytes = BoundedBuffer::new(limit);
            while let Some(chunk) = field.chunk().await.map_err(multipart_error)? {
                bytes.push(&chunk).map_err(|_| ApiError::large())?;
            }
            *slot = Some(bytes);
        }
        let options = options.ok_or_else(|| ApiError::bad("anatomy options required"))?;
        let options: AnatomyInput = serde_json::from_slice(options.as_bytes())
            .map_err(|_| ApiError::bad("invalid anatomy options or unknown fields"))?;
        Ok::<_, ApiError>((
            options,
            labelmap.ok_or_else(|| ApiError::bad("labelmap required"))?,
        ))
    };
    let (options, labelmap) = tokio::time::timeout(api.0.options.upload_timeout, upload)
        .await
        .map_err(|_| {
            ApiError(
                StatusCode::REQUEST_TIMEOUT,
                "upload_timeout",
                "upload deadline exceeded",
            )
        })??;
    let (exam, job, permit) = tokio::task::spawn_blocking(move || {
        let source = Source {
            kind: options.source.kind,
            reference: options.source.reference,
            license: options.source.license,
        };
        let input = Import {
            series_id: options.series_id,
            label: options.label,
            scale_to_m: options.labelmap_scale_to_m,
            structure: options.structure,
            source,
        };
        let (exam, job) = store
            .start_anatomy(id, owner.as_uuid(), input, labelmap.into_zeroizing())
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
pub(crate) async fn cancel(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path((value, anatomy)): Path<(String, String)>,
) -> Result<Json<Exam>> {
    let id = id(&value)?;
    let expected = crate::transport::id(&anatomy)?;
    let store = store(&api)?;
    blocking(api.control_permit()?, move || {
        store
            .cancel_anatomy(id, owner.as_uuid(), expected)
            .map(Json)
            .map_err(error)
    })
    .await
}
pub(crate) async fn review(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path((value, anatomy)): Path<(String, String)>,
    request: Request,
) -> Result<Json<Exam>> {
    let id = id(&value)?;
    let expected = crate::transport::id(&anatomy)?;
    let store = store(&api)?;
    let permit = api.control_permit()?;
    let input: AnatomyReviewInput = json_body(
        request,
        api.0.options.json_bytes,
        api.0.options.upload_timeout,
    )
    .await?;
    blocking(permit, move || {
        store
            .review_anatomy(
                id,
                owner.as_uuid(),
                expected,
                input.geometry_checked,
                input.anatomical_label_checked,
                input.limitations_acknowledged,
            )
            .map(Json)
            .map_err(error)
    })
    .await
}
pub(crate) async fn artifact(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path((value, anatomy, name)): Path<(String, String, String)>,
) -> Result<Response> {
    let id = id(&value)?;
    let expected = crate::transport::id(&anatomy)?;
    let store = store(&api)?;
    let kind = match name.as_str() {
        "source-labelmap.nrrd" => AnatomyArtifact::Source,
        "mask.nrrd" => AnatomyArtifact::Mask,
        "surface.vtp" => AnatomyArtifact::Surface,
        "preview.html" => AnatomyArtifact::Preview,
        "anatomy.json" => AnatomyArtifact::Report,
        _ => {
            return Err(ApiError(
                StatusCode::NOT_FOUND,
                "not_found",
                "anatomy artifact not found",
            ));
        }
    };
    let limit = api.0.options.export_bytes;
    let bytes = blocking(api.control_permit()?, move || {
        let (bytes, info) = store
            .anatomy_artifact(id, owner.as_uuid(), expected, kind)
            .map_err(error)?;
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
                format!("attachment; filename=\"{}\"", kind.filename()).as_str(),
            ),
        ],
        Body::from(Bytes::from_owner(PrivateBytes(bytes))),
    )
        .into_response())
}
