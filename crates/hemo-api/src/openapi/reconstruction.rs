use super::*;
pub(super) fn operation(endpoint: Endpoint, options: ApiOptions) -> Value {
    let (name, summary, code, schema) = match endpoint {
        Endpoint::ReconstructionCreate => (
            "createExamReconstruction",
            "Predict cardiac CT or short-axis cine MR labels and per-region surfaces",
            "202",
            reference("ExamReconstruction"),
        ),
        Endpoint::ReconstructionStatus => (
            "getExamReconstruction",
            "Read an immutable prediction or corrected revision",
            "200",
            reference("ExamReconstruction"),
        ),
        Endpoint::ReconstructionCancel => (
            "cancelExamReconstruction",
            "Cancel the exact reconstruction job",
            "200",
            reference("ExamReconstruction"),
        ),
        Endpoint::ReconstructionDelete => (
            "deleteExamReconstruction",
            "Delete a reconstruction after its child corrections",
            "200",
            reference("ExamDeleted"),
        ),
        Endpoint::ReconstructionCorrect => (
            "correctExamReconstruction",
            "Create a new revision from externally edited labels",
            "202",
            reference("ExamReconstruction"),
        ),
        Endpoint::ReconstructionAnatomy => (
            "selectReconstructionAnatomy",
            "Select a reconstruction label for pending-review anatomy",
            "202",
            reference("Exam"),
        ),
        Endpoint::ReconstructionArtifact => (
            "getExamReconstructionArtifact",
            "Download an allowlisted mask, surface or provenance artifact",
            "200",
            json!({"type":"string","format":"binary"}),
        ),
        _ => unreachable!("reconstruction endpoint required"),
    };
    let mut value = json!({"operationId":name,"summary":summary,"description":"Backend-only private research reconstruction. CT, short-axis cine MR and 3D whole-heart MR predictions use separately installed trusted workers. Select a profile from capabilities.reconstruction_profiles when several support the modality. Cine MR requires mr_short_axis_cine=true and predicts LV myocardium and LV/RV blood pools. Whole-heart MR requires explicit profile=mr_3d_whole_heart with a 3D whole-heart acquisition and mr_short_axis_cine=false; it adds atria, aorta and pulmonary artery. This template-based model does not independently verify heart presence or anatomical accuracy. Coverage is recorded in runtime.profile, and MR label44 denotes LV myocardium. Ready means artifacts are prepared, not anatomically or medically validated. Each region reports ready/absent/surface_rejected/not_predicted and boundary contact. Corrections retain their immutable parent and original prediction; branch revisions are permitted. Exact source-grid dimensions/affine are required and no correction resampling is performed. All reconstructed or corrected anatomy requires new caller review before meshing. At most eight reconstruction revisions per exam. Missing/foreign assets return404. Cancel and wait before deletion; delete child corrections before parents, or delete the entire exam. Reconcile the exam's reconstruction list after a lost POST response. Source images and artifacts never enter the public dataset automatically.","security":[{"BearerAuth":[]}],"responses":{code:response("Successful owned reconstruction response.",schema)}});
    for status in [400, 401, 404, 408, 409, 413, 415, 422, 428, 500, 503] {
        let mut r = response(
            "Rejected request, unavailable runtime or missing owned asset.",
            reference("ErrorBody"),
        );
        if status == 400 {
            r["content"]["text/plain"] = json!({"schema":{"type":"string"}});
        }
        if status == 401 {
            r["headers"]["WWW-Authenticate"] = json!({"schema":{"type":"string","const":"Bearer"}});
        }
        if status == 503 {
            r["headers"]["Retry-After"] = json!({"schema":{"type":"string","const":"1"}});
        }
        value["responses"][status.to_string()] = r;
    }
    for r in value["responses"].as_object_mut().unwrap().values_mut() {
        r["headers"]["Link"] =
            json!({"schema":{"type":"string","const":"</v1/exam-policy>; rel=\"privacy-policy\""}});
        r["headers"]["X-Hemo-Exam-Policy"] =
            json!({"schema":{"type":"string","const":hemo_exams::POLICY_VERSION}});
    }
    let mut params = vec![parameter("id", "path", true, uuid(), "Owned exam UUID.")];
    if endpoint.path().contains("{reconstruction_id}") {
        params.push(parameter(
            "reconstruction_id",
            "path",
            true,
            uuid(),
            "Exact immutable reconstruction revision UUID.",
        ));
    }
    if matches!(
        endpoint,
        Endpoint::ReconstructionCreate
            | Endpoint::ReconstructionCorrect
            | Endpoint::ReconstructionAnatomy
    ) {
        params.push(parameter(
            "X-Hemo-Exam-Policy-Ack",
            "header",
            true,
            json!({"type":"string","const":hemo_exams::POLICY_VERSION}),
            hemo_exams::POLICY,
        ));
    }
    match endpoint {
        Endpoint::ReconstructionCreate => {
            value["requestBody"] = body(reference("ExamReconstructionInput"))
        }
        Endpoint::ReconstructionAnatomy => {
            value["requestBody"] = body(reference("ExamReconstructionAnatomyInput"))
        }
        Endpoint::ReconstructionCorrect => {
            value["requestBody"] = json!({"required":true,"description":format!("Exactly one options JSON and labelmap binary. Encoded body <= {} bytes; options <= {} bytes. Authentication/ownership/policy precede body polling. The parent_labels_sha256 must match the selected immutable parent. Correction files use scalar, integer, source-grid NRRD with only background 0 or44..48 labels for the CT/cine profiles, or44..50 for the 3D whole-heart MR profile. Invalid grids/labels fail the asynchronous revision without changing its parent.",options.upload_bytes,options.json_bytes),"content":{"multipart/form-data":{"schema":{"type":"object","additionalProperties":false,"required":["options","labelmap"],"properties":{"options":reference("ExamReconstructionCorrectionInput"),"labelmap":{"type":"string","format":"binary"}}},"encoding":{"options":{"contentType":"application/json"},"labelmap":{"contentType":"application/octet-stream"}}}}})
        }
        Endpoint::ReconstructionArtifact => {
            let mut names = vec![
                "source.json".to_string(),
                "labels.nrrd".into(),
                "prediction.json".into(),
                "model.log".into(),
                "reconstruction.json".into(),
            ];
            for label in hemo_exams::reconstruction::LABELS {
                for suffix in ["mask.nrrd", "surface.vtp", "anatomy.json"] {
                    names.push(format!("label-{label}-{suffix}"));
                }
            }
            params.push(parameter("artifact","path",true,json!({"type":"string","enum":names}),"Exact retained artifact. Failed/cancelled jobs expose only available source/model diagnostics, never labelmaps or region surfaces."));
            value["responses"]["200"]["content"] = json!({"application/octet-stream":{"schema":{"type":"string","format":"binary"}},"application/json":{"schema":{"type":"object"}},"text/plain":{"schema":{"type":"string"}}});
        }
        _ => {}
    }
    if matches!(
        endpoint,
        Endpoint::ReconstructionCreate | Endpoint::ReconstructionCorrect
    ) {
        value["responses"]["202"]["headers"]["Location"] = json!({"schema":{"type":"string"}});
    }
    value["parameters"] = json!(params);
    value
}
