//! Data-only, owned meshing interface; native paths come from trusted host setup.
use super::*;
use hemo_exams::meshing::{Input, Mesh};

pub(crate) async fn create(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path(exam): Path<String>,
    request: Request,
) -> Result<Response> {
    let exam = id(&exam)?;
    let store = store(&api)?;
    if !store.meshing_enabled() {
        return Err(error(hemo_exams::Error::MeshingUnavailable));
    }
    let permit = api.permit()?;
    let input: Input = json_body(
        request,
        api.0.options.json_bytes,
        api.0.options.upload_timeout,
    )
    .await?;
    let (mesh, job, permit) = tokio::task::spawn_blocking(move || {
        let (m, j) = store
            .start_mesh(exam, owner.as_uuid(), input)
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
            format!("/v1/exams/{exam}/meshes/{}", mesh.mesh_id),
        )],
        Json(mesh),
    )
        .into_response())
}
pub(crate) async fn status(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path((exam, mesh)): Path<(String, String)>,
) -> Result<Json<Mesh>> {
    let (exam, mesh) = (id(&exam)?, id(&mesh)?);
    let store = store(&api)?;
    blocking(api.control_permit()?, move || {
        store
            .mesh(exam, owner.as_uuid(), mesh)
            .map(Json)
            .map_err(error)
    })
    .await
}
pub(crate) async fn cancel(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path((exam, mesh)): Path<(String, String)>,
) -> Result<Json<Mesh>> {
    let (exam, mesh) = (id(&exam)?, id(&mesh)?);
    let store = store(&api)?;
    blocking(api.control_permit()?, move || {
        store
            .cancel_mesh(exam, owner.as_uuid(), mesh)
            .map(Json)
            .map_err(error)
    })
    .await
}
pub(crate) async fn delete(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path((exam, mesh)): Path<(String, String)>,
) -> Result<Json<ExamDeleted>> {
    let (exam, mesh) = (id(&exam)?, id(&mesh)?);
    let store = store(&api)?;
    blocking(api.control_permit()?, move || {
        store
            .delete_mesh(exam, owner.as_uuid(), mesh)
            .map_err(error)?;
        Ok(Json(ExamDeleted { deleted: true }))
    })
    .await
}
pub(crate) async fn artifact(
    State(api): State<Api>,
    Extension(owner): Extension<OwnerId>,
    Path((exam, mesh, name)): Path<(String, String, String)>,
) -> Result<Response> {
    let (exam, mesh) = (id(&exam)?, id(&mesh)?);
    let store = store(&api)?;
    let limit = api.0.options.export_bytes;
    let artifact = name.clone();
    let bytes = blocking(api.control_permit()?, move || {
        let (bytes, _) = store
            .mesh_artifact(exam, owner.as_uuid(), mesh, &artifact)
            .map_err(error)?;
        if bytes.len() > limit {
            return Err(ApiError::large());
        }
        Ok(bytes)
    })
    .await?;
    let content = if name.ends_with(".json") {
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
