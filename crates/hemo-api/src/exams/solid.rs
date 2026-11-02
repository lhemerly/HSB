//! Bounded data-only HTTP interface to the host's native solid runtime.
use super::*;
use hemo_exams::solid::{Model, Run, RunInput};
use uuid::Uuid;

fn native_store(api: &Api) -> Result<Arc<ExamStore>> {
    let store = store(api)?;
    if !store.native_enabled() {
        return Err(error(hemo_exams::Error::NativeUnavailable));
    }
    Ok(store)
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub(crate) struct SolidModelInput {
    pub anatomy_id: Uuid,
    #[serde(default)]
    pub mesh_id: Option<Uuid>,
}

pub(crate) async fn upload(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(value): Path<String>,
    request: Request,
) -> Result<Response> {
    let id = id(&value)?;
    let store = native_store(&api)?;
    let permit = api.permit()?;
    let input_limit = store
        .options()
        .artifact_bytes
        .min(api.0.options.upload_bytes);
    let options_limit = api.0.options.json_bytes;
    let upload = async {
        let mut multipart = Multipart::from_request(request, &api)
            .await
            .map_err(|_| ApiError::bad("multipart/form-data with boundary required"))?;
        let (mut options, mut mesh, mut setup) = (None, None, None);
        let mut total = 0usize;
        while let Some(mut field) = multipart.next_field().await.map_err(multipart_error)? {
            let name = field
                .name()
                .ok_or_else(|| ApiError::bad("multipart field name required"))?
                .to_owned();
            let limit = match name.as_str() {
                "options" if options.is_none() => options_limit,
                "mesh" if mesh.is_none() => 100_000_000,
                "setup" if setup.is_none() => 16_000_000,
                _ => return Err(ApiError::bad("unknown or duplicate solid model field")),
            }
            .min(input_limit.saturating_sub(total));
            let mut bytes = BoundedBuffer::new(limit);
            while let Some(chunk) = field.chunk().await.map_err(multipart_error)? {
                bytes.push(&chunk).map_err(|_| ApiError::large())?;
            }
            total = total
                .checked_add(bytes.as_bytes().len())
                .ok_or_else(ApiError::large)?;
            match name.as_str() {
                "options" => {
                    options = Some(
                        serde_json::from_slice::<SolidModelInput>(bytes.as_bytes())
                            .map_err(|_| ApiError::bad("invalid solid model options"))?,
                    )
                }
                "mesh" => mesh = Some(Zeroizing::new(bytes.as_bytes().to_vec())),
                "setup" => setup = Some(Zeroizing::new(bytes.as_bytes().to_vec())),
                _ => unreachable!(),
            }
        }
        Ok::<_, ApiError>((
            options.ok_or_else(|| ApiError::bad("solid model options required"))?,
            mesh,
            setup.ok_or_else(|| ApiError::bad("setup required"))?,
        ))
    };
    let (input, mesh, setup) = tokio::time::timeout(api.0.options.upload_timeout, upload)
        .await
        .map_err(|_| {
            ApiError(
                StatusCode::REQUEST_TIMEOUT,
                "upload_timeout",
                "upload deadline exceeded",
            )
        })??;
    let (model, job, permit) = tokio::task::spawn_blocking(move || {
        let (m, j) = match (mesh, input.mesh_id) {
            (Some(mesh), None) => {
                store.start_solid_model(id, owner.as_uuid(), input.anatomy_id, mesh, setup)
            }
            (None, Some(mesh_id)) => store.start_solid_model_from_mesh(
                id,
                owner.as_uuid(),
                input.anatomy_id,
                mesh_id,
                setup,
            ),
            _ => {
                return Err(ApiError::bad(
                    "supply either mesh bytes or one owned mesh_id",
                ));
            }
        }
        .map_err(error)?;
        Ok::<_, ApiError>((m, j, permit))
    })
    .await
    .map_err(|_| ApiError::internal())??;
    tokio::task::spawn_blocking(move || {
        let _permit = permit;
        job.run();
    });
    Ok((
        StatusCode::ACCEPTED,
        [(
            header::LOCATION,
            format!("/v1/exams/{id}/solid-models/{}", model.model_id),
        )],
        Json(model),
    )
        .into_response())
}
pub(crate) async fn status(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path((exam, model)): Path<(String, String)>,
) -> Result<Json<Model>> {
    let exam = id(&exam)?;
    let model = id(&model)?;
    let store = store(&api)?;
    blocking(api.control_permit()?, move || {
        store
            .solid_model(exam, owner.as_uuid(), model)
            .map(Json)
            .map_err(error)
    })
    .await
}
pub(crate) async fn cancel_model(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path((exam, model)): Path<(String, String)>,
) -> Result<Json<Model>> {
    let exam = id(&exam)?;
    let model = id(&model)?;
    let store = store(&api)?;
    blocking(api.control_permit()?, move || {
        store
            .cancel_solid(exam, owner.as_uuid(), model, None)
            .map(Json)
            .map_err(error)
    })
    .await
}
pub(crate) async fn delete(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path((exam, model)): Path<(String, String)>,
) -> Result<Json<ExamDeleted>> {
    let exam = id(&exam)?;
    let model = id(&model)?;
    let store = store(&api)?;
    blocking(api.control_permit()?, move || {
        store
            .delete_solid_model(exam, owner.as_uuid(), model)
            .map_err(error)?;
        Ok(Json(ExamDeleted { deleted: true }))
    })
    .await
}
pub(crate) async fn run(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path((exam, model)): Path<(String, String)>,
    request: Request,
) -> Result<Response> {
    let exam = id(&exam)?;
    let model = id(&model)?;
    let store = native_store(&api)?;
    let permit = api.permit()?;
    let input: RunInput = json_body(
        request,
        api.0.options.json_bytes,
        api.0.options.upload_timeout,
    )
    .await?;
    let (run, job, permit) = tokio::task::spawn_blocking(move || {
        let (r, j) = store
            .start_solid_run(exam, owner.as_uuid(), model, input)
            .map_err(error)?;
        Ok::<_, ApiError>((r, j, permit))
    })
    .await
    .map_err(|_| ApiError::internal())??;
    tokio::task::spawn_blocking(move || {
        let _permit = permit;
        job.run();
    });
    Ok((
        StatusCode::ACCEPTED,
        [(
            header::LOCATION,
            format!("/v1/exams/{exam}/solid-models/{model}/runs/{}", run.run_id),
        )],
        Json(run),
    )
        .into_response())
}
pub(crate) async fn run_status(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path((exam, model, run)): Path<(String, String, String)>,
) -> Result<Json<Run>> {
    let exam = id(&exam)?;
    let model = id(&model)?;
    let run = id(&run)?;
    let store = store(&api)?;
    blocking(api.control_permit()?, move || {
        store
            .solid_run(exam, owner.as_uuid(), model, run)
            .map(Json)
            .map_err(error)
    })
    .await
}
pub(crate) async fn cancel_run(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path((exam, model, run)): Path<(String, String, String)>,
) -> Result<Json<Run>> {
    let exam = id(&exam)?;
    let model = id(&model)?;
    let run = id(&run)?;
    let store = store(&api)?;
    blocking(api.control_permit()?, move || {
        store
            .cancel_solid(exam, owner.as_uuid(), model, Some(run))
            .map_err(error)?;
        store
            .solid_run(exam, owner.as_uuid(), model, run)
            .map(Json)
            .map_err(error)
    })
    .await
}
async fn artifact(
    api: Api,
    owner: OwnerId,
    exam: String,
    model: String,
    run: Option<String>,
    name: String,
) -> Result<Response> {
    let exam = id(&exam)?;
    let model = id(&model)?;
    let run = run.map(|r| id(&r)).transpose()?;
    let store = store(&api)?;
    let limit = api.0.options.export_bytes;
    let request_name = name.clone();
    let bytes = blocking(api.control_permit()?, move || {
        let (bytes, info) = store
            .solid_artifact(exam, owner.as_uuid(), model, run, &request_name)
            .map_err(error)?;
        if info.bytes > limit {
            return Err(ApiError::large());
        }
        Ok(bytes)
    })
    .await?;
    let content = if name.ends_with(".json") {
        "application/json"
    } else if name.ends_with(".html") {
        "text/html; charset=utf-8"
    } else if name.ends_with(".log") {
        "text/plain; charset=utf-8"
    } else {
        "application/octet-stream"
    };
    let basename = name.rsplit('/').next().ok_or_else(ApiError::internal)?;
    let disposition =
        header::HeaderValue::from_str(&format!("attachment; filename=\"{basename}\""))
            .map_err(|_| ApiError::internal())?;
    Ok((
        [
            (
                header::CONTENT_TYPE,
                header::HeaderValue::from_static(content),
            ),
            (header::CONTENT_DISPOSITION, disposition),
        ],
        Body::from(Bytes::from_owner(PrivateBytes(bytes))),
    )
        .into_response())
}
pub(crate) async fn model_artifact(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path((exam, model, name)): Path<(String, String, String)>,
) -> Result<Response> {
    artifact(api, owner, exam, model, None, name).await
}
pub(crate) async fn run_artifact(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path((exam, model, run, name)): Path<(String, String, String, String)>,
) -> Result<Response> {
    artifact(api, owner, exam, model, Some(run), name).await
}
