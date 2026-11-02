use super::*;

pub(super) fn operation(endpoint: Endpoint, options: ApiOptions) -> Value {
    let (name, summary, code, schema) = match endpoint {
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
    if endpoint.path().contains("{id}") {
        parameters.push(parameter("id", "path", true, uuid(), "Owned exam UUID."));
    }
    match endpoint {
        Endpoint::ExamCreate => {
            parameters.push(parameter(
                "X-Hemo-Exam-Policy-Ack",
                "header",
                true,
                json!({"type":"string","const":hemo_exams::POLICY_VERSION}),
                hemo_exams::POLICY,
            ));
            value["requestBody"] = json!({"required":true,"description":format!("Repeated dicom fields and exactly one options JSON field. Filenames are ignored. The complete encoded body including envelope is limited to {} bytes; options to {} bytes. Deadline {} seconds. Authentication and policy acknowledgment precede body polling. ZIP archives and unrelated files are not accepted. Self-contained multiframe objects sharing a Series UID are offered as separate selectable groups.", options.upload_bytes, options.json_bytes,options.upload_timeout.as_secs_f64()),"content":{"multipart/form-data":{"schema":{"type":"object","additionalProperties":false,"required":["options","dicom"],"properties":{"options":reference("ExamSourceInput"),"dicom":{"type":"array","minItems":1,"maxItems":4096,"items":{"type":"string","format":"binary"}}}},"encoding":{"options":{"contentType":"application/json"},"dicom":{"contentType":"application/dicom"}}}}});
            value["responses"]["201"]["headers"]["Location"] = json!({"schema":{"type":"string"}});
        }
        Endpoint::ExamPreview => value["requestBody"] = body(reference("ExamPreviewInput")),
        Endpoint::ExamArtifact => {
            parameters.push(parameter("artifact","path",true,json!({"type":"string","enum":["preview.html","volume.nrrd"]}),"Allowlisted artifact name; NRRD is available only for supported patient-coordinate geometry."));
            value["responses"]["200"]["content"] = json!({"text/html":{"schema":{"type":"string"}},"application/octet-stream":{"schema":{"type":"string","format":"binary"}}});
        }
        _ => {}
    }
    value["parameters"] = json!(parameters);
    value
}
