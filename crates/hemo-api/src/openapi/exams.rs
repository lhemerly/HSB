use super::*;

pub(super) fn operation(endpoint: Endpoint, options: ApiOptions) -> Value {
    let (name, summary, code, schema) = match endpoint {
        Endpoint::MeshCreate => (
            "createExamMesh",
            "Start private exact-boundary anatomy meshing",
            "202",
            reference("ExamMesh"),
        ),
        Endpoint::MeshStatus => (
            "getExamMesh",
            "Read an owned meshing job and retained artifacts",
            "200",
            reference("ExamMesh"),
        ),
        Endpoint::MeshCancel => (
            "cancelExamMeshing",
            "Cancel an exact owned meshing job",
            "200",
            reference("ExamMesh"),
        ),
        Endpoint::MeshDelete => (
            "deleteExamMesh",
            "Delete a generated mesh and its snapshots; existing model copies remain",
            "200",
            reference("ExamDeleted"),
        ),
        Endpoint::MeshArtifact => (
            "getExamMeshArtifact",
            "Retrieve an allowlisted private meshing artifact",
            "200",
            json!({"type":"string","format":"binary"}),
        ),
        Endpoint::SolidUpload => (
            "prepareExamSolidModel",
            "Prepare a private native solid model from exact owned reviewed anatomy",
            "202",
            reference("ExamSolidModel"),
        ),
        Endpoint::SolidStatus => (
            "getExamSolidModel",
            "Read the exact prepared model and retained native trials",
            "200",
            reference("ExamSolidModel"),
        ),
        Endpoint::SolidDelete => (
            "deleteExamSolidModel",
            "Delete a private model, its anatomy snapshot and all retained native trials",
            "200",
            reference("ExamDeleted"),
        ),
        Endpoint::SolidCancel => (
            "cancelExamSolidPreparation",
            "Cancel preparation of the exact model revision",
            "200",
            reference("ExamSolidModel"),
        ),
        Endpoint::SolidArtifact => (
            "getExamSolidModelArtifact",
            "Retrieve a private model input or preparation artifact",
            "200",
            json!({"type":"string","format":"binary"}),
        ),
        Endpoint::SolidRun => (
            "runExamSolidModel",
            "Start a bounded native static linear-solid trial",
            "202",
            reference("ExamSolidRun"),
        ),
        Endpoint::SolidRunStatus => (
            "getExamSolidRun",
            "Read exact native trial execution and validation status",
            "200",
            reference("ExamSolidRun"),
        ),
        Endpoint::SolidRunCancel => (
            "cancelExamSolidRun",
            "Stop the exact native trial and its computation",
            "200",
            reference("ExamSolidRun"),
        ),
        Endpoint::SolidRunArtifact => (
            "getExamSolidRunArtifact",
            "Retrieve a private native result, report or diagnostic",
            "200",
            json!({"type":"string","format":"binary"}),
        ),
        Endpoint::AnatomyUpload => (
            "importExamAnatomy",
            "Import one aligned NRRD label and prepare a private surface",
            "202",
            reference("Exam"),
        ),
        Endpoint::AnatomyCancel => (
            "cancelExamAnatomy",
            "Cancel the exact anatomy preparation job",
            "200",
            reference("Exam"),
        ),
        Endpoint::AnatomyReview => (
            "reviewExamAnatomy",
            "Record owner attestation for an exact anatomy version",
            "200",
            reference("Exam"),
        ),
        Endpoint::AnatomyArtifact => (
            "getExamAnatomyArtifact",
            "Retrieve a private versioned anatomy artifact",
            "200",
            json!({"type":"string","format":"binary"}),
        ),
        Endpoint::ExamList => (
            "listOwnedExams",
            "List private studies owned by the authenticated caller",
            "200",
            json!({"type":"array","items":reference("ExamListItem"),"maxItems":128}),
        ),
        Endpoint::ExamCreate => (
            "createExam",
            "Upload a private owned CT/MR DICOM exam",
            "201",
            reference("Exam"),
        ),
        Endpoint::ExamStatus => (
            "getExam",
            "Read owned exam, series and preview job status",
            "200",
            reference("Exam"),
        ),
        Endpoint::ExamDelete => (
            "deleteExam",
            "Delete owned source images, metadata and derived artifacts",
            "200",
            reference("ExamDeleted"),
        ),
        Endpoint::ExamPreview => (
            "previewExam",
            "Start a bounded preview job for one selected image group",
            "202",
            reference("Exam"),
        ),
        Endpoint::ExamCancel => (
            "cancelExamPreview",
            "Request cooperative preview cancellation",
            "200",
            reference("Exam"),
        ),
        Endpoint::ExamArtifact => (
            "getExamArtifact",
            "Read a private preview or physical volume export",
            "200",
            json!({"type":"string","format":"binary"}),
        ),
        Endpoint::ExamPolicy => (
            "getExamPolicy",
            "Read the private medical exam retention policy",
            "200",
            reference("ExamPolicy"),
        ),
        _ => unreachable!("exam endpoint required"),
    };
    let mut value = json!({"operationId":name,"summary":summary,"description":"Private research imaging only. A volume preview is not a segmented heart or reviewed simulation model. Raw exams never enter the scientific publication repository. Foreign and missing exams return the same 404. Uploads and derived artifacts may contain identifying information. The default host permits eight exams, 4096 input files per exam and 500 MB of raw and derived data per exam; custom host quotas may be lower. Cancel and wait for a terminal state before deletion. Reconcile status after a lost response. Preview cancellation is cooperative between bounded processing stages.","security":if endpoint.protected(){json!([{"BearerAuth":[]}])}else{json!([])},"responses":{code:response("Successful response.",schema)}});
    let errors: &[u16] = if endpoint == Endpoint::ExamPolicy {
        &[503]
    } else {
        &[400, 401, 404, 408, 409, 413, 415, 422, 428, 501, 503, 500]
    };
    for status in errors {
        let mut item = response(
            "Request rejected, missing owned asset, capacity unavailable or processing failed.",
            reference("ErrorBody"),
        );
        if *status == 400 {
            item["content"]["text/plain"] = json!({"schema":{"type":"string"}});
        }
        if *status == 401 {
            item["headers"]["WWW-Authenticate"] =
                json!({"schema":{"type":"string","const":"Bearer"}});
        }
        if *status == 503 {
            item["headers"]["Retry-After"] = json!({"schema":{"type":"string","const":"1"}});
        }
        value["responses"][status.to_string()] = item;
    }
    for item in value["responses"]
        .as_object_mut()
        .expect("responses")
        .values_mut()
    {
        item["headers"]["Link"] =
            json!({"schema":{"type":"string","const":"</v1/exam-policy>; rel=\"privacy-policy\""}});
        item["headers"]["X-Hemo-Exam-Policy"] =
            json!({"schema":{"type":"string","const":hemo_exams::POLICY_VERSION}});
    }
    let mut parameters = Vec::new();
    for key in ["model_id", "run_id", "mesh_id"] {
        if endpoint.path().contains(&format!("{{{key}}}")) {
            parameters.push(parameter(
                key,
                "path",
                true,
                uuid(),
                "Exact owned immutable asset UUID; missing and foreign assets return404.",
            ));
        }
    }
    if endpoint.path().contains("{anatomy_id}") {
        parameters.push(parameter(
            "anatomy_id",
            "path",
            true,
            uuid(),
            "Exact anatomy revision UUID; stale versions return404.",
        ));
    }
    if endpoint.path().contains("{id}") {
        parameters.push(parameter("id", "path", true, uuid(), "Owned exam UUID."));
    }
    match endpoint {
        Endpoint::MeshCreate => {
            parameters.push(parameter(
                "X-Hemo-Exam-Policy-Ack",
                "header",
                true,
                json!({"type":"string","const":hemo_exams::POLICY_VERSION}),
                hemo_exams::POLICY,
            ));
            value["requestBody"] = json!({"required":true,"description":"Exact caller-reviewed anatomy revision. Uses a host-configured runner and external TetGen under bounded execution. No executable or shell settings accepted from the caller.","content":{"application/json":{"schema":reference("ExamMeshInput")}}});
            value["responses"]["202"]["headers"]["Location"] = json!({"schema":{"type":"string"},"description":"Owned mesh status URL; also retained on the exam for lost-response reconciliation."});
        }
        Endpoint::MeshArtifact => {
            parameters.push(parameter("artifact","path",true,json!({"type":"string","enum":["anatomy.json","review.json","surface.vtp","mesh.vtu","meshing.json","mesher.log","driver.log"]}),"Allowlisted retained artifact; failed/cancelled jobs never expose mesh.vtu."));
            value["responses"]["200"]["content"] = json!({"application/octet-stream":{"schema":{"type":"string","format":"binary"}},"application/json":{"schema":{"type":"object"}},"text/plain":{"schema":{"type":"string"}}});
        }
        Endpoint::SolidUpload => {
            parameters.push(parameter(
                "X-Hemo-Exam-Policy-Ack",
                "header",
                true,
                json!({"type":"string","const":hemo_exams::POLICY_VERSION}),
                hemo_exams::POLICY,
            ));
            value["requestBody"] = json!({"required":true,"description":format!("Options JSON and setup JSON bytes (<=16 MB), plus either mesh binary (linear tetrahedral VTU, <=100 MB) or options.mesh_id naming a ready owned mesh from the exact anatomy; never both. Full encoded body <= {} bytes; options <= {} bytes. Setup uses heart-anatomy-solid-setup-v1 with explicit SI material, supports, loads and research assumptions. Exact ready caller-reviewed anatomy is required; surface/volume coordinates and exterior facets must match exactly. Authentication and current policy precede body polling. Trusted host native runtime must be configured.",options.upload_bytes,options.json_bytes),"content":{"multipart/form-data":{"schema":{"type":"object","additionalProperties":false,"required":["options","setup"],"properties":{"options":reference("SolidModelInput"),"mesh":{"type":"string","format":"binary"},"setup":{"type":"string","format":"binary"}}},"encoding":{"options":{"contentType":"application/json"},"mesh":{"contentType":"application/octet-stream"},"setup":{"contentType":"application/json"}}}}});
        }
        Endpoint::SolidRun => {
            value["requestBody"] = body(reference("ExamSolidRunInput"));
        }
        Endpoint::SolidArtifact | Endpoint::SolidRunArtifact => {
            let names = if endpoint == Endpoint::SolidArtifact {
                json!([
                    "anatomy.json",
                    "review.json",
                    "surface.vtp",
                    "mesh.vtu",
                    "setup.json",
                    "case.json",
                    "preparation.json",
                    "preparation.log"
                ])
            } else {
                json!([
                    "execution.json",
                    "case.json",
                    "source.vtu",
                    "solver.log",
                    "driver.log",
                    "index.html",
                    "displacement.json",
                    "native/1-procs/result_001.vtu",
                    "native/1-procs/result_002.vtu"
                ])
            };
            parameters.push(parameter("artifact","path",true,json!({"type":"string","enum":names}),"Allowlisted retained artifact; native/1-procs paths occupy the remaining URL path. Failed or cancelled trials do not expose result frames or deformation reports."));
            value["responses"]["200"]["content"] = json!({"text/html":{"schema":{"type":"string"}},"text/plain":{"schema":{"type":"string"}},"application/octet-stream":{"schema":{"type":"string","format":"binary"}},"application/json":{"schema":{"type":"object"}}});
        }
        Endpoint::AnatomyUpload => {
            parameters.push(parameter(
                "X-Hemo-Exam-Policy-Ack",
                "header",
                true,
                json!({"type":"string","const":hemo_exams::POLICY_VERSION}),
                hemo_exams::POLICY,
            ));
            value["requestBody"] = json!({"required":true,"description":format!("Exactly one options JSON and one labelmap binary field. Full encoded body <= {} bytes, options <= {} bytes. Authentication/policy precede body polling. Uploaded scalar 3D integer NRRD must match the selected DICOM grid; no registration/resampling. A successful job prepares a selected-label mask, closed VTP surface and mask preview. The bounded ROI may be at most2000000 voxels. It starts with pending caller review and does not produce a simulation mesh.",options.upload_bytes,options.json_bytes),"content":{"multipart/form-data":{"schema":{"type":"object","additionalProperties":false,"required":["options","labelmap"],"properties":{"options":reference("AnatomyInput"),"labelmap":{"type":"string","format":"binary"}}},"encoding":{"options":{"contentType":"application/json"},"labelmap":{"contentType":"application/octet-stream"}}}}});
        }
        Endpoint::AnatomyReview => {
            value["requestBody"] = body(reference("AnatomyReviewInput"));
            value["description"] = json!(
                "All three flags must be true. The authenticated owner attests that geometry and label meaning were checked and limitations acknowledged. This is not independent expert or clinical validation, and simulation_ready remains false. A replacement anatomy gets a new UUID and resets this review."
            );
        }
        Endpoint::AnatomyArtifact => {
            parameters.push(parameter("artifact","path",true,json!({"type":"string","enum":["source-labelmap.nrrd","mask.nrrd","surface.vtp","preview.html","anatomy.json"]}),"Allowlisted artifact from the exact ready anatomy version."));
            value["responses"]["200"]["content"] = json!({"text/html":{"schema":{"type":"string"}},"application/octet-stream":{"schema":{"type":"string","format":"binary"}},"application/json":{"schema":{"type":"object"}}});
        }
        Endpoint::ExamCreate => {
            parameters.push(parameter(
                "X-Hemo-Exam-Policy-Ack",
                "header",
                true,
                json!({"type":"string","const":hemo_exams::POLICY_VERSION}),
                hemo_exams::POLICY,
            ));
            value["requestBody"] = json!({"required":true,"description":format!("Repeated dicom fields and exactly one options JSON field. Filenames are ignored. The complete encoded body including envelope is limited to {} bytes; options to {} bytes. Deadline {} seconds. Authentication and policy acknowledgment precede body polling. ZIP archives and unrelated files are not accepted. Self-contained multiframe objects sharing a Series UID are offered as separate selectable groups.", options.upload_bytes, options.json_bytes,options.upload_timeout.as_secs_f64()),"content":{"multipart/form-data":{"schema":{"type":"object","additionalProperties":false,"required":["options","dicom"],"properties":{"options":reference("ExamUploadInput"),"dicom":{"type":"array","minItems":1,"maxItems":4096,"items":{"type":"string","format":"binary"}}}},"encoding":{"options":{"contentType":"application/json"},"dicom":{"contentType":"application/dicom"}}}}});
            value["responses"]["201"]["headers"]["Location"] = json!({"schema":{"type":"string"}});
        }
        Endpoint::ExamPreview => value["requestBody"] = body(reference("ExamPreviewInput")),
        Endpoint::ExamArtifact => {
            parameters.push(parameter("artifact","path",true,json!({"type":"string","enum":["preview.html","volume.nrrd"]}),"Allowlisted artifact name; NRRD is available only for supported patient-coordinate geometry."));
            value["responses"]["200"]["content"] = json!({"text/html":{"schema":{"type":"string"}},"application/octet-stream":{"schema":{"type":"string","format":"binary"}}});
        }
        _ => {}
    }
    if matches!(
        endpoint,
        Endpoint::SolidUpload
            | Endpoint::SolidStatus
            | Endpoint::SolidDelete
            | Endpoint::SolidCancel
            | Endpoint::SolidArtifact
            | Endpoint::SolidRun
            | Endpoint::SolidRunStatus
            | Endpoint::SolidRunCancel
            | Endpoint::SolidRunArtifact
    ) {
        value["description"] = json!(
            "Private research static isotropic small-strain elasticity only: no physical elapsed time, fibers, contraction, blood flow or clinical acceptance. Native executables/runtime are trusted host configuration, never request fields. Up to four immutable models per exam and four retained native trials per model. Each model retains its exact owned anatomy/review snapshot even after anatomy replacement. The host's artifact_bytes quota (default500 MB) is monitored over the entire model directory including all trials; each native file is additionally bounded at128 MiB. Wall/CPU/address-space limits and cancellation stop native computation. A restarted host marks unfinished jobs interrupted and never resumes them automatically. completed_unvalidated is execution/output integrity only; physical_validation remains not_evaluated, clinical_validation and GPU verification remain false. Missing and foreign assets return404. Reconcile GET model/run state after a lost response before retrying POST. Model/exam deletion removes retained private files after active work terminates; operator backups and in-flight responses are separate."
        );
        if matches!(endpoint, Endpoint::SolidUpload | Endpoint::SolidRun) {
            value["responses"]["202"]["headers"]["Location"] = json!({"schema":{"type":"string"}});
        }
    }
    value["parameters"] = json!(parameters);
    value
}
