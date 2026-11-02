//! OpenAPI 3.1 generated from the route inventory, request DTOs, response DTOs
//! and the configured limits. This module has no network or storage side effects.
use crate::comparison::{ComparisonInput, ComparisonPolicy, PairInput};
use crate::study::{StudyIdInput, StudyInput, StudyPolicy, StudyUncertaintyInput};
use crate::{ApiOptions, inputs::*, outputs::*, routes::Endpoint};
use hemo_dataset::policy::{self, POLICY_VERSION};
use hemo_service::comparison::{ComparisonFramePage, ComparisonPage, ComparisonState};
use hemo_service::study::{
    StudyConfiguration, StudyFramePage, StudyPage, StudyScenarioPage, StudyState,
    StudyUncertaintyPage,
};
use schemars::{JsonSchema, SchemaGenerator, generate::SchemaSettings};
use serde_json::{Map, Value, json};
mod exams;
mod reconstruction;

fn reference(name: &str) -> Value {
    json!({"$ref":format!("#/components/schemas/{name}")})
}
fn parameter(
    name: &str,
    location: &str,
    required: bool,
    schema: Value,
    description: &str,
) -> Value {
    json!({"name":name,"in":location,"required":required,"schema":schema,"description":description})
}
fn uuid() -> Value {
    json!({"type":"string","format":"uuid"})
}
fn headers() -> Value {
    json!({
        "X-Hemo-Data-Policy":{"description":"Retention policy version; applies to successes and adapter errors.","schema":{"type":"string","const":POLICY_VERSION}},
        "Link":{"description":"Full retention disclosure.","schema":{"type":"string","const":"</v1/data-policy>; rel=\"privacy-policy\""}},
        "Cache-Control":{"schema":{"type":"string","const":"no-store"}},
        "X-Content-Type-Options":{"schema":{"type":"string","const":"nosniff"}}
    })
}
fn response(description: &str, schema: Value) -> Value {
    json!({"description":description,"headers":headers(),"content":{"application/json":{"schema":schema}}})
}
fn body(schema: Value) -> Value {
    json!({"required":true,"content":{"application/json":{"schema":schema}}})
}
fn register<T: JsonSchema>(generator: &mut SchemaGenerator) {
    generator.subschema_for::<T>();
}
fn schemas() -> Map<String, Value> {
    let settings =
        SchemaSettings::draft2020_12().with(|s| s.definitions_path = "/components/schemas".into());
    let mut input = settings.clone().for_deserialize().into_generator();
    register::<CreateOptions>(&mut input);
    register::<crate::exams::ExamSourceInput>(&mut input);
    register::<crate::exams::ExamUploadInput>(&mut input);
    register::<crate::exams::ExamPreviewInput>(&mut input);
    register::<crate::exams::anatomy::AnatomyInput>(&mut input);
    register::<crate::exams::anatomy::AnatomyReviewInput>(&mut input);
    register::<crate::exams::solid::SolidModelInput>(&mut input);
    register::<hemo_exams::solid::RunInput>(&mut input);
    register::<hemo_exams::meshing::Input>(&mut input);
    register::<hemo_exams::reconstruction::Input>(&mut input);
    register::<crate::exams::reconstruction::CorrectionInput>(&mut input);
    register::<hemo_exams::reconstruction::AnatomyInput>(&mut input);
    register::<InterventionBatch>(&mut input);
    register::<RunInput>(&mut input);
    register::<ComparisonInput>(&mut input);
    register::<PairInput>(&mut input);
    register::<StudyInput>(&mut input);
    register::<StudyIdInput>(&mut input);
    register::<StudyUncertaintyInput>(&mut input);
    register::<hemo_service::configuration::ConfigurationInput>(&mut input);
    register::<hemo_research::Manifest>(&mut input);
    register::<hemo_research::ServiceSensitivityRequest>(&mut input);
    register::<hemo_research::ActionManifest>(&mut input);
    register::<hemo_research::ServiceActionSensitivityRequest>(&mut input);
    let mut output = settings.for_serialize().into_generator();
    register::<CreatedTwin>(&mut output);
    register::<hemo_exams::Exam>(&mut output);
    register::<hemo_exams::meshing::Mesh>(&mut output);
    register::<hemo_exams::ExamListItem>(&mut output);
    register::<crate::exams::ExamPolicy>(&mut output);
    register::<crate::exams::ExamDeleted>(&mut output);
    register::<StatusInfo>(&mut output);
    register::<SessionInfo>(&mut output);
    register::<RevisionInfo>(&mut output);
    register::<CancelInfo>(&mut output);
    register::<RunInfo>(&mut output);
    register::<ResultInfo>(&mut output);
    register::<CasePage>(&mut output);
    register::<StreamTicket>(&mut output);
    register::<ErrorBody>(&mut output);
    register::<ComparisonPolicy>(&mut output);
    register::<ComparisonState>(&mut output);
    register::<ComparisonPage>(&mut output);
    register::<ComparisonFramePage>(&mut output);
    register::<StudyPolicy>(&mut output);
    register::<StudyState>(&mut output);
    register::<StudyPage>(&mut output);
    register::<StudyUncertaintyPage>(&mut output);
    register::<StudyScenarioPage>(&mut output);
    register::<StudyConfiguration>(&mut output);
    register::<hemo_service::configuration::ConfigurationApplied>(&mut output);
    register::<StudyFramePage>(&mut output);
    register::<hemo_dataset::DeidentifiedCase>(&mut output);
    register::<hemo_research::wire::ServiceResponse>(&mut output);
    register::<hemo_research::wire::ServiceSensitivityResponse>(&mut output);
    register::<hemo_research::wire::ServiceActionResponse>(&mut output);
    register::<hemo_research::wire::ServiceActionSensitivityResponse>(&mut output);
    let mut schemas = input.take_definitions(false);
    for (name, schema) in output.take_definitions(false) {
        if let Some(previous) = schemas.insert(name.clone(), schema.clone()) {
            assert_eq!(previous, schema, "input/output schema collision for {name}");
        }
    }
    schemas.get_mut("DataPolicy").expect("registered policy")["const"] =
        json!(policy::current_policy());
    // The IO parser deliberately remains independent from HTTP/schema crates.
    // This profile requires CO/provenance; relational and model checks remain runtime checks.
    schemas.insert("ClinicalInput".into(), json!({
        "type":"object","additionalProperties":false,
        "description":"Cuff systolic must exceed diastolic; supplied CO and measured/estimated provenance are required. LVEF coupling is unavailable: a non-null lvef_percent returns 501. No patient identifiers, dates or free text.",
        "required":["systolic_bp_mmhg","diastolic_bp_mmhg","heart_rate_bpm","cardiac_output_l_min","cardiac_output_origin"],
        "properties":{
            "systolic_bp_mmhg":{"type":"number","exclusiveMinimum":0},
            "diastolic_bp_mmhg":{"type":"number","exclusiveMinimum":0},
            "heart_rate_bpm":{"type":"number","exclusiveMinimum":0},
            "cardiac_output_l_min":{"type":"number","exclusiveMinimum":0},
            "cardiac_output_origin":{"type":"string","enum":["measured","estimated"]},
            "lvef_percent":{"type":["number","null"],"minimum":0,"maximum":100,"description":"Non-null values are recognized but rejected with 501."}
        }
    }));
    schemas
}

/// Generate a contract for these trusted host options. The HTTP route passes
/// its actual options; the export example uses the standard defaults.
pub fn document(options: ApiOptions) -> Value {
    document_with_exams(options, false)
}
/// Include the trusted host's private imaging capability flag.
pub fn document_with_exams(options: ApiOptions, enabled: bool) -> Value {
    document_with_native(options, enabled, false)
}
/// Include the host-configured native exam job capability.
pub fn document_with_native(options: ApiOptions, enabled: bool, native: bool) -> Value {
    document_with_meshing(options, enabled, native, false)
}
/// Include independently configured anatomy meshing jobs.
pub fn document_with_meshing(
    options: ApiOptions,
    enabled: bool,
    native: bool,
    meshing: bool,
) -> Value {
    document_with_reconstruction(options, enabled, native, meshing, false)
}
/// Include the independently configured model worker and immutable correction API.
pub fn document_with_reconstruction(
    options: ApiOptions,
    enabled: bool,
    native: bool,
    meshing: bool,
    reconstruction: bool,
) -> Value {
    document_with_reconstruction_profiles(options, enabled, native, meshing, reconstruction, false)
}
pub fn document_with_reconstruction_profiles(
    options: ApiOptions,
    enabled: bool,
    native: bool,
    meshing: bool,
    reconstruction: bool,
    mr_reconstruction: bool,
) -> Value {
    use hemo_exams::reconstruction::Profile;
    let profiles = [
        (reconstruction, Profile::CtWholeHeart),
        (mr_reconstruction, Profile::MrCineVentricles),
    ]
    .into_iter()
    .filter_map(|(on, p)| on.then_some(p))
    .collect::<Vec<_>>();
    document_with_reconstruction_catalog(options, enabled, native, meshing, &profiles)
}
pub fn document_with_reconstruction_catalog(
    options: ApiOptions,
    enabled: bool,
    native: bool,
    meshing: bool,
    profiles: &[hemo_exams::reconstruction::Profile],
) -> Value {
    let mut paths = Map::<String, Value>::new();
    for &endpoint in Endpoint::ALL {
        let operation = operation(endpoint, options, enabled, native, meshing, profiles);
        paths
            .entry(endpoint.path().replace("{*artifact}", "{artifact}"))
            .or_insert(json!({}))[endpoint.method().to_ascii_lowercase()] = operation;
    }
    json!({
        "openapi":"3.1.1",
        "jsonSchemaDialect":"https://json-schema.org/draft/2020-12/schema",
        "info":{
            "title":"Cardiovascular digital twin research API","version":env!("CARGO_PKG_VERSION"),
            "description":format!("{}\n\nCurrent execution uses the configured CPU 1D wave/RCR or closed 0D/1D solver. Closed circulation requires explicit circuit parameters; cuff/CO inputs do not fit a heart model. Trained 3D simulation surrogates, clinical predictive accuracy and complete memory erasure are not established. POST mutations have no idempotency keys: after a lost response reconcile session/run state before retrying. Limits are host-configured. GET resources also support HTTP HEAD with no response body (except the WebSocket upgrade).",policy::DISCLOSURE)
        },
        "servers":[{"url":"/","description":"Same origin; this contract does not identify an external deployment."}],
        "x-hemo-data-policy":policy::current_policy(),
        "x-hemo-limits":{
            "upload_bytes":options.upload_bytes,"json_bytes":options.json_bytes,"signal_bytes":options.signal_bytes,
            "export_bytes":options.export_bytes,"upload_timeout_seconds":options.upload_timeout.as_secs_f64(),
            "synthetic_comparison_max_runs":hemo_research::SERVICE_MAX_RUNS,
            "synthetic_comparison_max_attempts":hemo_research::SERVICE_MAX_ATTEMPTS,
            "synthetic_comparison_max_attempt_graph_product":hemo_research::SERVICE_MAX_ATTEMPT_GRAPH_PRODUCT,
            "synthetic_comparison_max_trace_scalars":hemo_research::SERVICE_MAX_TRACE_SCALARS,
            "synthetic_comparison_max_response_bytes":options.export_bytes.min(hemo_research::SERVICE_MAX_RESPONSE_BYTES),
            "idle_ttl_seconds":options.sessions.idle_ttl.as_secs_f64(),
            "stream_connections":options.stream.maximum_connections,"stream_buffered_frames":options.stream.buffered_frames,
            "stream_frames_per_packet":options.stream.frames_per_packet,"stream_send_timeout_seconds":options.stream.send_timeout.as_secs_f64()
        },
        "paths":paths,
        "components":{
            "securitySchemes":{
                "BearerAuth":{"type":"http","scheme":"bearer","description":"Server-provisioned credential; cannot select another owner. Never place tokens in URLs."},
                "StreamTicket":{"type":"apiKey","in":"header","name":"Sec-WebSocket-Protocol","description":"Only for the stream handshake: send hemo.waveforms.v1 and the one-use hemo.ticket.<secret> protocol obtained via the authenticated ticket route. Omit Authorization when using this alternative. The server echoes only the public protocol. Expires after min(30 seconds, idle TTL). Not a REST credential."}
            },
            "schemas":schemas()
        }
    })
}
fn operation(
    endpoint: Endpoint,
    options: ApiOptions,
    exams_enabled: bool,
    native: bool,
    meshing: bool,
    profiles: &[hemo_exams::reconstruction::Profile],
) -> Value {
    let (operation_id, summary, description, success_code, success_schema) = match endpoint {
        Endpoint::ReconstructionCreate
        | Endpoint::ReconstructionStatus
        | Endpoint::ReconstructionCancel
        | Endpoint::ReconstructionDelete
        | Endpoint::ReconstructionCorrect
        | Endpoint::ReconstructionAnatomy
        | Endpoint::ReconstructionArtifact => return reconstruction::operation(endpoint, options),
        Endpoint::MeshCreate
        | Endpoint::MeshStatus
        | Endpoint::MeshCancel
        | Endpoint::MeshDelete
        | Endpoint::MeshArtifact
        | Endpoint::SolidUpload
        | Endpoint::SolidStatus
        | Endpoint::SolidDelete
        | Endpoint::SolidCancel
        | Endpoint::SolidArtifact
        | Endpoint::SolidRun
        | Endpoint::SolidRunStatus
        | Endpoint::SolidRunCancel
        | Endpoint::SolidRunArtifact
        | Endpoint::AnatomyUpload
        | Endpoint::AnatomyReview
        | Endpoint::AnatomyCancel
        | Endpoint::AnatomyArtifact
        | Endpoint::ExamList
        | Endpoint::ExamCreate
        | Endpoint::ExamStatus
        | Endpoint::ExamDelete
        | Endpoint::ExamPreview
        | Endpoint::ExamCancel
        | Endpoint::ExamArtifact
        | Endpoint::ExamPolicy => return exams::operation(endpoint, options),
        Endpoint::Workbench => (
            "getResearchWorkbench",
            "Open the same-origin research workbench",
            "Static client shell; no embedded credentials or medical data. Connect with a server-provisioned bearer token.",
            "200",
            json!({"type":"string"}),
        ),
        Endpoint::WorkbenchApp => (
            "getWorkbenchApp",
            "Load the workbench interface",
            "Static JavaScript module.",
            "200",
            json!({"type":"string"}),
        ),
        Endpoint::WorkbenchClient => (
            "getWorkbenchClient",
            "Load the workbench API client",
            "Static JavaScript module; tokens are held only in page memory.",
            "200",
            json!({"type":"string"}),
        ),
        Endpoint::WorkbenchStyle => (
            "getWorkbenchStyle",
            "Load the workbench styles",
            "Static CSS.",
            "200",
            json!({"type":"string"}),
        ),
        Endpoint::Create => (
            "createTwin",
            "Create an owned twin with retained scientific case disclosure",
            "Read the data policy before upload. Bearer authentication and the exact version acknowledgment are checked before body polling. Supply open-port mesh, clinical JSON and explicit modeling options. Unknown/duplicate multipart fields are rejected; filenames are ignored. glTF/GLB use metres. CSV is required for flow_csv/doppler_csv and forbidden for constant_cardiac_output. Numerical, geometry and relational checks may reject schema-valid input.",
            "201",
            reference("CreatedTwin"),
        ),
        Endpoint::Status => (
            "getTwin",
            "Read session status",
            "Successful active reads refresh the idle lease. Closed sessions retain a short receipt tombstone. Missing and foreign sessions both return 404.",
            "200",
            reference("StatusInfo"),
        ),
        Endpoint::Configure => (
            "configureTwin",
            "Apply a saved numerical configuration",
            "Validates a version-1 configuration against the owned live twin, rejects higher work limits or a circulation-mode change, resets numerical state, and cancels active work. Optionally require the exported exact-anatomy digest; terminal mapping and assembly are always checked. The digest does not verify solver build or physical validity; reconcile status after a lost response.",
            "200",
            reference("ConfigurationApplied"),
        ),
        Endpoint::Close => (
            "closeTwin",
            "Finalize one retained scientific case",
            "Deletion cancels work and retains a de-identified individual case. It does not erase a published case or its public copies. 200 means verified publication; 202 means finalization is pending. Retrying preserves the same prepared case and receipt. Complete memory erasure is not guaranteed.",
            "200",
            reference("SessionInfo"),
        ),
        Endpoint::Intervene => (
            "interveneTwin",
            "Apply an atomic intervention batch",
            "1 to 64 operations; failure preserves the prior revision. Stent uses explicit effective wall properties; arc coordinates must be consistent with the chosen branch. Tree expansion uses CPU deformation and full centerline refresh. bypass_graft.parameters requires two branch landing sites, two absolute control_points_mm in the uploaded mesh frame, lumen_radius_mm and effective_wall. Bypass preserves ports, adds a loop or joins disconnected cut remnants, and rebuilds flow state; read status for revised branch IDs. Stent/angioplasty after bypass rebuilds constrained Voronoi paths with fixed prior junction positions and preserved branch IDs; invalid or unrecoverable geometry fails without mutation. resection.parameters.planes contains 1 to 64 point_mm/normal halfspaces; retain their nonpositive intersection and seal all new cut terminals. All surviving components remain explicit in status and geometry. Status terminals report current boundary laws. Stent/angioplasty after resection preserves all artificial cap vertices and uses tagged-lumen Voronoi refresh, including disconnected remnants. Bypass after resection preserves all original and cut caps, adds a loop within one component or joins two disconnected remnants, and rebuilds flow state with the retained terminal conditions. Existing cut ends remain sealed; landing on a terminal or consuming a cap is rejected. Unresolved Boolean geometry fails without mutation.",
            "200",
            reference("RevisionInfo"),
        ),
        Endpoint::Simulate => (
            "simulateTwin",
            "Run and commit a bounded 1D simulation",
            "Returns only after execution and identity-checked commit. Duration and sampling are explicit, with additional host work budgets. neural3d is recognized but returns 501. No clinical accuracy or cardiac convergence is claimed.",
            "200",
            reference("RunInfo"),
        ),
        Endpoint::ComparisonStart => (
            "startRepairComparison",
            "Run a managed repair comparison",
            "Requires the separate comparison disclosure acknowledgment before body consumption. Runs both scenarios from the same configured initial conditions. A disconnected request may still finish; inspect comparison status before retrying. 200 means verified pair retention; 202 means retention is pending. A completed result remains available until release, expiry, closure or process restart. This research result is not clinically validated.",
            "200",
            reference("ComparisonState"),
        ),
        Endpoint::ComparisonStatus => (
            "getRepairComparisonStatus",
            "Read managed comparison status",
            "Owner-scoped state with running job ID or retained pair ID. A lost start response must be reconciled here rather than starting another comparison.",
            "200",
            reference("ComparisonState"),
        ),
        Endpoint::ComparisonCancel => (
            "cancelRepairComparison",
            "Cancel running comparison",
            "Requests cooperative cancellation of the exact running job ID from status. A stale ID cannot cancel a replacement; pending retention cannot be cancelled.",
            "200",
            reference("CancelInfo"),
        ),
        Endpoint::ComparisonResult => (
            "getRepairComparisonResult",
            "Page a retained comparison result",
            "Read-only access to terminal means and per-scenario volume diagnostics for the exact published pair; no storage retry occurs. offset may equal total_terminals. Each page is capped by the host export limit. Terminal means use the sampled time window, not necessarily a cardiac cycle.",
            "200",
            reference("ComparisonPage"),
        ),
        Endpoint::ComparisonFrames => (
            "getRepairComparisonFrames",
            "Page a comparison scenario frame",
            "Read the exact published pair's selected baseline or candidate frame. Page branch records or circuit compartments separately, at most 100 records per response. The pair ID pins every page; frame_index selects the original saved frame. Branch flow follows branch orientation, and compartment indices preserve circuit order. A missing circuit yields zero compartments and null total volume. No retention retry occurs.",
            "200",
            reference("ComparisonFramePage"),
        ),
        Endpoint::ComparisonRetry => (
            "retryRepairComparisonRetention",
            "Retry a specific pending pair",
            "Retries the exact pair ID and never creates another pair. A 202 response remains pending; 200 is verified. Recovery can also occur in the background.",
            "200",
            reference("ComparisonState"),
        ),
        Endpoint::ComparisonRelease => (
            "releaseRepairComparisonResult",
            "Release a specific in-memory result",
            "Releases only the matching completed in-memory result. Retained individual cases and their private association remain durable.",
            "200",
            reference("ComparisonState"),
        ),
        Endpoint::StudyStart => (
            "startStudy",
            "Run a managed sensitivity study",
            "Requires the separate study acknowledgment before consuming the body. One to eight named configurations are derived from the current source while locked. All pairs share a candidate revision. 200 means verified retention; 202 means pending. A disconnected request can continue; inspect status before retrying. Synthetic research only.",
            "200",
            reference("StudyState"),
        ),
        Endpoint::StudyStatus => (
            "getStudyStatus",
            "Read study status",
            "Owner-scoped state with the exact running job ID or retained study ID.",
            "200",
            reference("StudyState"),
        ),
        Endpoint::StudyCancel => (
            "cancelStudy",
            "Cancel a running study",
            "Requests cooperative cancellation of the exact job ID. Pending retention cannot be cancelled.",
            "200",
            reference("CancelInfo"),
        ),
        Endpoint::StudyResult => (
            "getStudyResult",
            "Page study terminal ranges",
            "Pages observed extrema over the selected scenarios, not probability or confidence bounds. Includes per-scenario pair IDs and limited assumption summaries.",
            "200",
            reference("StudyPage"),
        ),
        Endpoint::StudyUncertainty => (
            "analyzeStudyUncertainty",
            "Analyze explicit discrete study probabilities",
            "Owner-scoped, non-persistent analysis of the supplied finite scenario distribution. Results are not clinical confidence intervals.",
            "200",
            reference("StudyUncertaintyPage"),
        ),
        Endpoint::StudyScenario => (
            "getStudyScenario",
            "Page one study comparison",
            "Pages terminal means and diagnostics for a selected indexed pair in the exact published study.",
            "200",
            reference("StudyScenarioPage"),
        ),
        Endpoint::StudyConfiguration => (
            "getStudyConfiguration",
            "Export one study scenario's numerical configuration",
            "Returns sensitive resolved configuration and an exact-anatomy digest to the owner. It excludes geometry, interventions, build provenance and results; protect and retain it separately.",
            "200",
            reference("StudyConfiguration"),
        ),
        Endpoint::StudyFrames => (
            "getStudyFrames",
            "Page a study scenario frame",
            "Pages saved 0D/1D branch or circuit records of one indexed comparison; no 3D or clinical validation is implied.",
            "200",
            reference("StudyFramePage"),
        ),
        Endpoint::StudyRetry => (
            "retryStudy",
            "Retry study retention",
            "Retries the exact study ID without creating new identities. 202 remains pending; 200 is verified.",
            "200",
            reference("StudyState"),
        ),
        Endpoint::StudyRelease => (
            "releaseStudy",
            "Release a study result",
            "Releases the exact completed in-memory result; public cases and private associations remain durable.",
            "200",
            reference("StudyState"),
        ),
        Endpoint::Cancel => (
            "cancelSimulation",
            "Request cooperative simulation cancellation",
            "The boolean reports whether cancellation was requested, not whether a worker has already stopped. No request body is needed.",
            "200",
            reference("CancelInfo"),
        ),
        Endpoint::Result => (
            "getSimulationResult",
            "Page the latest committed result",
            "Every offset greater than zero requires run_id. A mismatched run returns 409. Offset may equal frame_count for an empty final page; larger offsets return 400. SI field names and simulation-relative seconds are explicit.",
            "200",
            reference("ResultInfo"),
        ),
        Endpoint::Geometry => (
            "exportGeometry",
            "Export current surface geometry",
            "Actual revised surface, without fabricated pressure or shear fields. Default is GLB; glTF and VTP are available. gzip=true adds Content-Encoding: gzip, retaining the underlying media type. Response includes revision and X-Hemo-Fields: none.",
            "200",
            json!({}),
        ),
        Endpoint::Stream => (
            "streamWaveforms",
            "Upgrade to live pressure/flow WebSocket",
            "Authenticate using Bearer or a scoped ticket. No URL/query credentials or application commands. Nominal 60 Hz transport with bounded history and explicit gaps; provisional worker frames only become canonical after commit. Stream reads and pings do not refresh the idle lease. Session closure is not proof of dataset publication; inspect REST status. OpenAPI describes the HTTP upgrade; x-hemo-websocket describes the separate frame protocol.",
            "101",
            json!({}),
        ),
        Endpoint::Ticket => (
            "createStreamTicket",
            "Mint a scoped browser stream ticket",
            "An empty-body authenticated request. One-use, bound to this owned active twin; expiry is min(30 seconds, idle TTL). A successful handshake attempt consumes the ticket even if a later upgrade or capacity check fails. Retry requires a new ticket.",
            "200",
            reference("StreamTicket"),
        ),
        Endpoint::ResearchComparison => (
            "compareSyntheticCircuits",
            "Run a stateless synthetic 0D circuit comparison",
            "Authenticated, bounded synthetic research input; synthetic is a caller declaration, not a de-identification test. No twin or scientific case is created. Results include each numerical outcome and trace, and do not establish clinical validity. The normalized manifest hash binds compact typed JSON, not the original request bytes. Disconnect does not interrupt an admitted CPU solve; the worker retains its capacity permit until completion. This endpoint does not provide durable manifests, 3D flow, clinical predictions or anatomical repair validation.",
            "200",
            reference("ServiceResponse"),
        ),
        Endpoint::ResearchSensitivity => (
            "analyzeSyntheticCircuitSensitivity",
            "Run a synthetic comparison with paired scenario analysis",
            "Authenticated and bounded synthetic research input. Runs the comparison and its selected paired analysis together; no twin or retained case is created. Tolerances are caller-selected and do not establish clinical significance. Failed or undefined pairs do not yield a complete classification. Disconnect cannot preempt an admitted solve.",
            "200",
            reference("ServiceSensitivityResponse"),
        ),
        Endpoint::ResearchActionComparison => (
            "compareSyntheticCircuitActions",
            "Compare version-2 synthetic circuit actions",
            "Authenticated and bounded synthetic research input. Explicit connection and chamber-elastance changes are model parameters, not clinically validated interventions. No twin or retained case is created. Disconnect cannot preempt an admitted solve.",
            "200",
            reference("ServiceActionResponse"),
        ),
        Endpoint::ResearchActionSensitivity => (
            "analyzeSyntheticCircuitActions",
            "Compare and analyze version-2 synthetic circuit actions",
            "Authenticated and bounded synthetic input. The analysis reconstructs candidate chamber pressure laws for pressure-volume work; invalid or incomplete pairs do not produce an overall classification. Tolerances are caller-selected, not clinical thresholds. No twin or retained case is created.",
            "200",
            reference("ServiceActionSensitivityResponse"),
        ),
        Endpoint::Policy => (
            "getDataPolicy",
            "Read the retention disclosure",
            "Public disclosure before any upload. Individual de-identified cases are retained indefinitely; raw uploads are not persisted by the application. Residual identification risk and memory cleanup limitations are disclosed.",
            "200",
            reference("DataPolicy"),
        ),
        Endpoint::ComparisonPolicy => (
            "getComparisonPolicy",
            "Read the comparison retention disclosure",
            "Public disclosure of the private pair association and current host availability. This is separate from the individual-case policy.",
            "200",
            reference("ComparisonPolicy"),
        ),
        Endpoint::StudyPolicy => (
            "getStudyPolicy",
            "Read the study retention disclosure",
            "Public disclosure for up to sixteen cases and private associations, separate from the pair and individual policies.",
            "200",
            reference("StudyPolicy"),
        ),
        Endpoint::DatasetSchema => (
            "getDatasetSchema",
            "Read the public case JSON Schema",
            "Exact JSON Schema 2020-12 generated by hemo-dataset. Describes the retained allowlist and generalization; does not grant a dataset license.",
            "200",
            json!({"type":"object","description":"JSON Schema 2020-12 document with local $defs."}),
        ),
        Endpoint::Cases => (
            "listDatasetCases",
            "List retained individual case IDs",
            "Public UUID-ordered pagination. Concurrent inserts before the cursor require a fresh scan to discover. No raw anatomy, session IDs or outbox records are returned.",
            "200",
            reference("CasePage"),
        ),
        Endpoint::Case => (
            "getDatasetCase",
            "Download an immutable scientific case",
            "Exact stored JSON bytes are returned only after strict generalized-case and requested-identity validation; invalid records return 503. License/attribution metadata and external hosting remain pending.",
            "200",
            reference("DeidentifiedCase"),
        ),
        Endpoint::Capabilities => (
            "getCapabilities",
            "Read currently available scientific capabilities",
            "Only supported capabilities are advertised. This service has not established clinical predictive accuracy.",
            "200",
            json!({"const":crate::routes::capabilities_with_reconstruction(exams_enabled, native, meshing, profiles)}),
        ),
        Endpoint::OpenApi => (
            "getOpenApi",
            "Read the generated OpenAPI 3.1 contract",
            "Generated from the same route inventory and DTOs used by the server, including this host's configured limits and the current retention policy.",
            "200",
            json!({"type":"object","required":["openapi","info","paths","components"],"properties":{"openapi":{"const":"3.1.1"}}}),
        ),
    };
    let mut parameters = Vec::new();
    if endpoint.path().contains("{id}") {
        parameters.push(parameter(
            "id",
            "path",
            true,
            uuid(),
            if endpoint == Endpoint::Case {
                "Independent scientific case ID."
            } else {
                "Owned session UUID."
            },
        ));
    }
    let security = if endpoint == Endpoint::Stream {
        json!([{"BearerAuth":[]},{"StreamTicket":[]}])
    } else if endpoint.protected() {
        json!([{"BearerAuth":[]}])
    } else {
        json!([])
    };
    let mut operation = json!({"operationId":operation_id,"summary":summary,"description":description,"security":security,"responses":{success_code:response("Successful response.",success_schema)}});
    let media = match endpoint {
        Endpoint::Workbench => Some("text/html"),
        Endpoint::WorkbenchApp | Endpoint::WorkbenchClient => Some("text/javascript"),
        Endpoint::WorkbenchStyle => Some("text/css"),
        _ => None,
    };
    if let Some(media) = media {
        operation["responses"][success_code]["content"] =
            json!({media:{"schema":{"type":"string"}}});
    }
    if endpoint == Endpoint::Workbench {
        operation["responses"]["200"]["headers"]["Content-Security-Policy"] = json!({"schema":{"type":"string"},"description":"Same-origin assets/API with a fresh per-response nonce for isolated embedded viewers."});
        operation["responses"]["200"]["headers"]["Referrer-Policy"] =
            json!({"schema":{"type":"string","const":"no-referrer"}});
    }
    // Explicit adapter statuses, with a plain-text alternative only for extractor-level rejection.
    let errors: &[u16] = match endpoint {
        Endpoint::ReconstructionCreate
        | Endpoint::ReconstructionStatus
        | Endpoint::ReconstructionCancel
        | Endpoint::ReconstructionDelete
        | Endpoint::ReconstructionCorrect
        | Endpoint::ReconstructionAnatomy
        | Endpoint::ReconstructionArtifact => {
            unreachable!("reconstruction contract returned above")
        }
        Endpoint::MeshCreate
        | Endpoint::MeshStatus
        | Endpoint::MeshCancel
        | Endpoint::MeshDelete
        | Endpoint::MeshArtifact
        | Endpoint::SolidUpload
        | Endpoint::SolidStatus
        | Endpoint::SolidDelete
        | Endpoint::SolidCancel
        | Endpoint::SolidArtifact
        | Endpoint::SolidRun
        | Endpoint::SolidRunStatus
        | Endpoint::SolidRunCancel
        | Endpoint::SolidRunArtifact
        | Endpoint::AnatomyUpload
        | Endpoint::AnatomyReview
        | Endpoint::AnatomyCancel
        | Endpoint::AnatomyArtifact
        | Endpoint::ExamList
        | Endpoint::ExamCreate
        | Endpoint::ExamStatus
        | Endpoint::ExamDelete
        | Endpoint::ExamPreview
        | Endpoint::ExamCancel
        | Endpoint::ExamArtifact
        | Endpoint::ExamPolicy => unreachable!("exam contract returned above"),
        Endpoint::Create => &[400, 401, 408, 413, 422, 428, 501, 503, 500],
        Endpoint::ResearchComparison
        | Endpoint::ResearchSensitivity
        | Endpoint::ResearchActionComparison
        | Endpoint::ResearchActionSensitivity => &[400, 401, 408, 413, 415, 422, 503, 500],
        Endpoint::Intervene | Endpoint::Simulate => {
            &[400, 401, 404, 408, 409, 410, 413, 415, 422, 501, 503, 500]
        }
        Endpoint::ComparisonStart => &[400, 401, 404, 408, 409, 410, 413, 415, 422, 428, 503, 500],
        Endpoint::Configure | Endpoint::StudyStart | Endpoint::StudyUncertainty => &[
            400, 401, 404, 408, 409, 410, 413, 415, 422, 428, 501, 503, 500,
        ],
        Endpoint::ComparisonRetry
        | Endpoint::ComparisonRelease
        | Endpoint::StudyRetry
        | Endpoint::StudyRelease => &[400, 401, 404, 408, 409, 410, 413, 415, 422, 503, 500],
        Endpoint::ComparisonStatus
        | Endpoint::ComparisonCancel
        | Endpoint::StudyStatus
        | Endpoint::StudyCancel => &[400, 401, 404, 409, 410, 422, 503, 500],
        Endpoint::ComparisonResult
        | Endpoint::ComparisonFrames
        | Endpoint::StudyResult
        | Endpoint::StudyScenario
        | Endpoint::StudyConfiguration
        | Endpoint::StudyFrames => &[400, 401, 404, 409, 410, 413, 422, 503, 500],
        Endpoint::Status
        | Endpoint::Close
        | Endpoint::Cancel
        | Endpoint::Result
        | Endpoint::Geometry
        | Endpoint::Stream
        | Endpoint::Ticket => &[400, 401, 404, 409, 410, 422, 503, 500],
        Endpoint::Cases | Endpoint::Case => &[400, 404, 503, 500],
        Endpoint::Workbench
        | Endpoint::WorkbenchApp
        | Endpoint::WorkbenchClient
        | Endpoint::WorkbenchStyle
        | Endpoint::Policy
        | Endpoint::ComparisonPolicy
        | Endpoint::StudyPolicy
        | Endpoint::DatasetSchema
        | Endpoint::Capabilities
        | Endpoint::OpenApi => &[503],
    };
    for code in errors {
        let mut error = response(
            match code {
                400 => "Malformed request or parameters.",
                401 => "Authentication required.",
                404 => "Resource missing or owned by another identity.",
                408 => "Upload deadline exceeded.",
                409 => "Run conflict, cancellation or stale result.",
                410 => "Session expired or closed.",
                413 => "Request or response exceeds the configured byte limit.",
                415 => "application/json required.",
                422 => "Invalid model input, numerical failure or work budget exceeded.",
                428 => "Current retention policy acknowledgment required.",
                501 => "Recognized but unavailable feature.",
                503 => "Capacity or storage unavailable; retry after reconciliation.",
                _ => "Internal operation failure.",
            },
            reference("ErrorBody"),
        );
        if *code == 401 {
            error["headers"]["WWW-Authenticate"] =
                json!({"schema":{"type":"string","const":"Bearer"}});
        }
        if *code == 503 {
            error["headers"]["Retry-After"] = json!({"schema":{"type":"string","const":"1"}});
        }
        if *code == 400 {
            error["content"]["text/plain"] =
                json!({"schema":{"type":"string"},"example":"Invalid URL parameter"});
        }
        operation["responses"][code.to_string()] = error;
    }
    match endpoint {
        Endpoint::Create => {
            parameters.push(parameter(
                "X-Hemo-Data-Policy-Ack",
                "header",
                true,
                json!({"type":"string","const":POLICY_VERSION}),
                policy::DISCLOSURE,
            ));
            operation["requestBody"] = json!({"required":true,"description":format!("Entire encoded multipart body <= {} bytes, including envelope. options/clinical <= {} bytes each; inflow <= {} bytes. Body deadline {} seconds.",options.upload_bytes,options.json_bytes,options.signal_bytes,options.upload_timeout.as_secs_f64()),"content":{"multipart/form-data":{
                "schema":{"type":"object","additionalProperties":false,"required":["mesh","clinical","options"],"properties":{
                    "mesh":{"description":"Raw mesh bytes, with format and units selected in options. External resource loading is disabled."},
                    "clinical":reference("ClinicalInput"),"options":reference("CreateOptions"),
                    "inflow":{"type":"string","description":"Relative-time CSV: time_s plus flow_m3_s/flow_ml_s or velocity_m_s. Required for the corresponding inflow option; constant inflow forbids it."}
                }},
                "encoding":{"mesh":{"contentType":"application/octet-stream"},"clinical":{"contentType":"application/json"},"options":{"contentType":"application/json"},"inflow":{"contentType":"text/csv"}}
            }}});
            operation["responses"]["201"]["headers"]["Location"] = json!({"schema":{"type":"string"},"description":"Path of the created owned session."});
        }
        Endpoint::Configure => operation["requestBody"] = body(reference("ConfigurationInput")),
        Endpoint::Intervene => operation["requestBody"] = body(reference("InterventionBatch")),
        Endpoint::Simulate => operation["requestBody"] = body(reference("RunInput")),
        Endpoint::ComparisonStart => {
            parameters.push(parameter(
                "X-Hemo-Comparison-Policy-Ack",
                "header",
                true,
                json!({"type":"string","const":policy::COMPARISON_POLICY_VERSION}),
                policy::COMPARISON_DISCLOSURE,
            ));
            operation["requestBody"] = body(reference("ComparisonInput"));
            operation["responses"]["202"] = response(
                "Pair retention pending; inspect status or retry the same pair.",
                reference("ComparisonState"),
            );
        }
        Endpoint::ComparisonRetry => {
            operation["requestBody"] = body(reference("PairInput"));
            operation["responses"]["202"] = response(
                "Pair retention remains pending.",
                reference("ComparisonState"),
            );
        }
        Endpoint::ComparisonRelease => operation["requestBody"] = body(reference("PairInput")),
        Endpoint::StudyStart => {
            parameters.push(parameter(
                "X-Hemo-Study-Policy-Ack",
                "header",
                true,
                json!({"type":"string","const":policy::STUDY_POLICY_VERSION}),
                policy::STUDY_DISCLOSURE,
            ));
            operation["requestBody"] = body(reference("StudyInput"));
            operation["responses"]["202"] = response(
                "Study retention pending; inspect status or retry the same study.",
                reference("StudyState"),
            );
        }
        Endpoint::StudyRetry => {
            operation["requestBody"] = body(reference("StudyIdInput"));
            operation["responses"]["202"] =
                response("Study retention remains pending.", reference("StudyState"));
        }
        Endpoint::StudyRelease => operation["requestBody"] = body(reference("StudyIdInput")),
        Endpoint::StudyUncertainty => {
            operation["requestBody"] = body(reference("StudyUncertaintyInput"))
        }
        Endpoint::StudyCancel => parameters.push(parameter(
            "job_id",
            "query",
            true,
            uuid(),
            "Exact running study job ID.",
        )),
        Endpoint::StudyResult
        | Endpoint::StudyScenario
        | Endpoint::StudyConfiguration
        | Endpoint::StudyFrames => {
            parameters.push(parameter(
                "study_id",
                "query",
                true,
                uuid(),
                "Exact published study ID.",
            ));
            if matches!(
                endpoint,
                Endpoint::StudyScenario | Endpoint::StudyConfiguration | Endpoint::StudyFrames
            ) {
                parameters.push(parameter(
                    "scenario_index",
                    "query",
                    true,
                    json!({"type":"integer","minimum":0}),
                    "Zero-based study scenario index.",
                ));
            }
            if matches!(endpoint, Endpoint::StudyFrames) {
                parameters.push(parameter(
                    "scenario",
                    "query",
                    true,
                    json!({"type":"string","enum":["baseline","candidate"]}),
                    "Select the paired run.",
                ));
                parameters.push(parameter(
                    "frame_index",
                    "query",
                    true,
                    json!({"type":"integer","minimum":0}),
                    "Zero-based saved frame index.",
                ));
                parameters.push(parameter(
                    "section",
                    "query",
                    true,
                    json!({"type":"string","enum":["branches","compartments"]}),
                    "Select the frame section.",
                ));
            }
            if !matches!(endpoint, Endpoint::StudyConfiguration) {
                parameters.push(parameter(
                    "offset",
                    "query",
                    false,
                    json!({"type":"integer","minimum":0,"default":0}),
                    "Zero-based record offset.",
                ));
                parameters.push(parameter(
                    "limit",
                    "query",
                    false,
                    json!({"type":"integer","minimum":1,"maximum":100,"default":50}),
                    "Maximum records returned.",
                ));
            }
        }
        Endpoint::ComparisonCancel => {
            parameters.push(parameter(
                "job_id",
                "query",
                true,
                uuid(),
                "Exact running job ID from comparison status.",
            ));
        }
        Endpoint::ComparisonResult => {
            parameters.push(parameter(
                "pair_id",
                "query",
                true,
                uuid(),
                "Exact published pair ID.",
            ));
            parameters.push(parameter(
                "offset",
                "query",
                false,
                json!({"type":"integer","minimum":0,"default":0}),
                "Zero-based terminal offset.",
            ));
            parameters.push(parameter(
                "limit",
                "query",
                false,
                json!({"type":"integer","minimum":1,"maximum":100,"default":50}),
                "Maximum terminal results.",
            ));
        }
        Endpoint::ComparisonFrames => {
            parameters.push(parameter(
                "pair_id",
                "query",
                true,
                uuid(),
                "Exact published pair ID.",
            ));
            parameters.push(parameter(
                "scenario",
                "query",
                true,
                json!({"type":"string","enum":["baseline","candidate"]}),
                "Select one scenario.",
            ));
            parameters.push(parameter(
                "frame_index",
                "query",
                true,
                json!({"type":"integer","minimum":0}),
                "Zero-based saved frame index.",
            ));
            parameters.push(parameter(
                "section",
                "query",
                true,
                json!({"type":"string","enum":["branches","compartments"]}),
                "Page branch records or circuit compartments.",
            ));
            parameters.push(parameter(
                "offset",
                "query",
                false,
                json!({"type":"integer","minimum":0,"default":0}),
                "Zero-based offset within the selected section.",
            ));
            parameters.push(parameter(
                "limit",
                "query",
                false,
                json!({"type":"integer","minimum":1,"maximum":100,"default":50}),
                "Maximum section records.",
            ));
        }
        Endpoint::ResearchComparison => {
            operation["requestBody"] = body(reference("SyntheticCircuitManifest"))
        }
        Endpoint::ResearchSensitivity => {
            operation["requestBody"] = body(reference("ServiceSensitivityRequest"))
        }
        Endpoint::ResearchActionComparison => {
            operation["requestBody"] = body(reference("ActionManifest"))
        }
        Endpoint::ResearchActionSensitivity => {
            operation["requestBody"] = body(reference("ServiceActionSensitivityRequest"))
        }
        Endpoint::Close => {
            operation["responses"]["202"] = response(
                "Scientific finalization pending; inspect status/retry close. The case is not yet verified as published.",
                reference("SessionInfo"),
            )
        }
        Endpoint::Cases => {
            parameters.push(parameter(
                "after",
                "query",
                false,
                uuid(),
                "Exclusive UUID cursor; omit for a fresh scan.",
            ));
            parameters.push(parameter(
                "limit",
                "query",
                false,
                json!({"type":"integer","minimum":1,"maximum":1000,"default":100}),
                "Maximum IDs returned.",
            ));
        }
        Endpoint::Result => {
            parameters.push(parameter(
                "run_id",
                "query",
                false,
                uuid(),
                "Required whenever offset > 0; pins every page to the same run.",
            ));
            parameters.push(parameter(
                "offset",
                "query",
                false,
                json!({"type":"integer","minimum":0,"default":0}),
                "Zero-based source frame offset.",
            ));
            parameters.push(parameter(
                "limit",
                "query",
                false,
                json!({"type":"integer","minimum":1,"maximum":256,"default":64}),
                "Maximum frames returned.",
            ));
        }
        Endpoint::Geometry => {
            parameters.push(parameter(
                "format",
                "query",
                false,
                json!({"type":"string","enum":["glb","gltf","vtp"],"default":"glb"}),
                "Output representation.",
            ));
            parameters.push(parameter(
                "gzip",
                "query",
                false,
                json!({"type":"boolean","default":false}),
                "Gzip-compress the representation.",
            ));
            operation["responses"]["200"]["content"] =
                json!({"model/gltf-binary":{},"model/gltf+json":{},"application/vnd.vtk.vtp":{}});
            operation["responses"]["200"]["headers"]["X-Hemo-Revision"] = json!({"schema":uuid()});
            operation["responses"]["200"]["headers"]["X-Hemo-Fields"] =
                json!({"schema":{"type":"string","const":"none"}});
            operation["responses"]["200"]["headers"]["Content-Encoding"] = json!({"schema":{"type":"string","const":"gzip"},"description":"Present only when gzip=true."});
        }
        Endpoint::Stream => {
            operation["responses"]["101"]
                .as_object_mut()
                .unwrap()
                .remove("content");
            operation["responses"]["101"]["description"] =
                json!("WebSocket upgraded; frames follow hemo.waveforms.v1.");
            parameters.push(parameter("Sec-WebSocket-Protocol","header",false,json!({"type":"string"}),"Public protocol hemo.waveforms.v1; browser authentication adds the one-use hemo.ticket.<secret> protocol. At most four comma-separated values; exactly one ticket when using tickets."));
            operation["x-hemo-websocket"] = json!({"protocol":"hemo.waveforms.v1","cadence_hz":60,"hard_realtime":false,"messages":["hello","state","waveforms","heartbeat","session_closed"],"sample_schema":reference("Frame"),"client_commands":false,"query_parameters":false,"documentation":"docs/streaming.md","provisional_until_commit":true,"explicit_source_frame_gaps":true});
        }
        _ => {}
    }
    operation["parameters"] = json!(parameters);
    operation
}
