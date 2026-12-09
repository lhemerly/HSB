use crate::{inputs, service::*};
use hemo_dataset::policy::{self, DataPolicy};
use hemo_geom::heart::{HeartValidationReport, MeshingReadinessReport};
use hemo_service::records::{CreatedTwin, RevisionInfo, SessionInfo};
use schemars::{JsonSchema, generate::SchemaSettings};
use serde::Serialize;
use serde_json::{Value, json};

pub const NAMES: [&str; 42] = [
    "create_twin_from_mesh",
    "apply_intervention",
    "run_simulation",
    "query_clinical_metrics",
    "export_visualization_payload",
    "destroy_twin",
    "compare_synthetic_circuits",
    "analyze_synthetic_circuit_sensitivity",
    "compare_synthetic_circuit_actions",
    "analyze_synthetic_circuit_actions",
    "start_repair_comparison",
    "get_repair_comparison_status",
    "cancel_repair_comparison",
    "retry_repair_comparison",
    "get_repair_comparison_result",
    "release_repair_comparison_result",
    "get_repair_comparison_frame",
    "start_sensitivity_study",
    "get_sensitivity_study_status",
    "cancel_sensitivity_study",
    "retry_sensitivity_study",
    "get_sensitivity_study_result",
    "get_sensitivity_study_scenario",
    "get_sensitivity_study_frame",
    "release_sensitivity_study_result",
    "get_sensitivity_study_configuration",
    "configure_twin",
    "analyze_sensitivity_study_uncertainty",
    "import_heart_model",
    "inspect_heart_model",
    "check_meshing_readiness",
    "export_heart_model",
    "mesh_heart_volume",
    "generate_cardiac_fibers",
    "run_mechanics_simulation",
    "export_simulation_frame_glb",
    "start_dicom_ingest",
    "start_dicom_reconstruction",
    "inspect_dicom_job",
    "cancel_dicom_job",
    "export_dicom_preview",
    "check_corrected_simulation_readiness",
];
#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Outcome<T> {
    pub policy: DataPolicy,
    pub data: Option<T>,
    pub error: Option<ToolError>,
}
fn input<T: JsonSchema>() -> Value {
    SchemaSettings::draft2020_12()
        .for_deserialize()
        .into_generator()
        .into_root_schema_for::<T>()
        .to_value()
}
fn output<T: JsonSchema>() -> Value {
    SchemaSettings::draft2020_12()
        .for_serialize()
        .into_generator()
        .into_root_schema_for::<Outcome<T>>()
        .to_value()
}
pub fn tools() -> Vec<Value> {
    let schemas = [
        (input::<inputs::Create>(), output::<CreatedTwin>()),
        (input::<inputs::Apply>(), output::<RevisionInfo>()),
        (input::<inputs::Run>(), output::<RunData>()),
        (input::<inputs::Metrics>(), output::<MetricsData>()),
        (input::<inputs::Export>(), output::<ExportData>()),
        (input::<inputs::Destroy>(), output::<SessionInfo>()),
        (
            input::<hemo_research::Manifest>(),
            output::<hemo_research::wire::ServiceResponse>(),
        ),
        (
            input::<hemo_research::ServiceSensitivityRequest>(),
            output::<hemo_research::wire::ServiceSensitivityResponse>(),
        ),
        (
            input::<hemo_research::ActionManifest>(),
            output::<hemo_research::wire::ServiceActionResponse>(),
        ),
        (
            input::<hemo_research::ServiceActionSensitivityRequest>(),
            output::<hemo_research::wire::ServiceActionSensitivityResponse>(),
        ),
        (
            input::<inputs::StartRepairComparison>(),
            output::<hemo_service::comparison::ComparisonState>(),
        ),
        (
            input::<inputs::ComparisonSession>(),
            output::<hemo_service::comparison::ComparisonState>(),
        ),
        (
            input::<inputs::ComparisonJob>(),
            output::<ComparisonCancelData>(),
        ),
        (
            input::<inputs::ComparisonPair>(),
            output::<hemo_service::comparison::ComparisonState>(),
        ),
        (
            input::<inputs::ComparisonPageQuery>(),
            output::<hemo_service::comparison::ComparisonPage>(),
        ),
        (
            input::<inputs::ComparisonPair>(),
            output::<hemo_service::comparison::ComparisonState>(),
        ),
        (
            input::<inputs::ComparisonFrameQuery>(),
            output::<hemo_service::comparison::ComparisonFramePage>(),
        ),
        (
            input::<inputs::StartSensitivityStudy>(),
            output::<hemo_service::study::StudyState>(),
        ),
        (
            input::<inputs::ComparisonSession>(),
            output::<hemo_service::study::StudyState>(),
        ),
        (
            input::<inputs::ComparisonJob>(),
            output::<ComparisonCancelData>(),
        ),
        (
            input::<inputs::StudyId>(),
            output::<hemo_service::study::StudyState>(),
        ),
        (
            input::<inputs::StudyPageQuery>(),
            output::<hemo_service::study::StudyPage>(),
        ),
        (
            input::<inputs::StudyScenarioQuery>(),
            output::<hemo_service::study::StudyScenarioPage>(),
        ),
        (
            input::<inputs::StudyFrameQuery>(),
            output::<hemo_service::study::StudyFramePage>(),
        ),
        (
            input::<inputs::StudyId>(),
            output::<hemo_service::study::StudyState>(),
        ),
        (
            input::<inputs::StudyConfigurationQuery>(),
            output::<hemo_service::study::StudyConfiguration>(),
        ),
        (
            input::<inputs::ConfigureTwin>(),
            output::<hemo_service::configuration::ConfigurationApplied>(),
        ),
        (
            input::<inputs::StudyUncertaintyQuery>(),
            output::<hemo_service::study::StudyUncertaintyPage>(),
        ),
        (
            input::<inputs::ImportHeartModel>(),
            output::<HeartValidationReport>(),
        ),
        (
            input::<inputs::HeartModelId>(),
            output::<HeartValidationReport>(),
        ),
        (
            input::<inputs::HeartModelId>(),
            output::<MeshingReadinessReport>(),
        ),
        (
            input::<inputs::ExportHeartModel>(),
            output::<ExportHeartModelResult>(),
        ),
        (
            input::<inputs::MeshHeartVolume>(),
            output::<MeshHeartVolumeResult>(),
        ),
        (
            input::<inputs::GenerateCardiacFibers>(),
            output::<GenerateCardiacFibersResult>(),
        ),
        (
            input::<inputs::RunMechanicsSimulation>(),
            output::<RunMechanicsSimulationResult>(),
        ),
        (
            input::<inputs::ExportSimulationFrameGlb>(),
            output::<ExportSimulationFrameGlbResult>(),
        ),
        (
            input::<crate::dicom::Ingest>(),
            output::<crate::dicom::Job>(),
        ),
        (
            input::<crate::dicom::Reconstruct>(),
            output::<crate::dicom::Job>(),
        ),
        (
            input::<crate::dicom::JobId>(),
            output::<crate::dicom::Job>(),
        ),
        (
            input::<crate::dicom::JobId>(),
            output::<crate::dicom::Job>(),
        ),
        (
            input::<crate::dicom::Export>(),
            output::<crate::dicom::Exported>(),
        ),
        (
            input::<crate::corrected::Input>(),
            output::<crate::corrected::Readiness>(),
        ),
    ];
    let descriptions = [
        "Create a twin from inline base64 mesh and explicit clinical/model inputs. Defaults only for the specified cuff/heart-rate readings; cardiac output/provenance, wall and inflow remain explicit. geometry_units must be metres for glTF/GLB. Read hemo://data-policy and pass policy_ack=individual-cases-v1 before ingestion. Raw payload is decoded only after acknowledgment. Successful creation includes a verified de-identified checkpoint. Individual cases are retained indefinitely on close, expiry or crash recovery; no clinical accuracy or complete memory erasure guarantee.",
        "Apply a stent, angioplasty, occlusion, bypass graft or resection atomically to the current revision. Stiffness multiplication requires a uniform material interval; explicit effective_wall handles other intervals. Tree expansion uses CPU deformation and full centerline refresh. Bypass requires explicit landing sites, absolute control points in millimetres, lumen radius and effective graft wall. It adds a loop or joins disconnected cut remnants, validates final-wall radii and rebuilds the network; use the status resource to discover revised branch IDs. Stent/angioplasty after bypass rebuilds constrained Voronoi paths with fixed prior junction positions and preserved branch IDs; invalid or unrecoverable geometry fails without mutation. Resection uses 1 to 64 point_mm/normal halfspaces, retains their nonpositive intersection and seals all new cut ends. Status terminals report their boundary laws; all surviving components remain explicit. Stent/angioplasty after resection preserves all artificial cap vertices and uses tagged-lumen Voronoi refresh, including disconnected remnants. Bypass after resection preserves all original and cut caps, adds a loop within one component or joins two disconnected remnants, and rebuilds flow state with the retained terminal conditions. Existing cut ends remain sealed; landing on a terminal or consuming a cap is rejected. Unresolved Boolean geometry fails without mutation. A retention_pending error means a checkpoint is not yet verified; the live mutation may already have taken effect. A disconnected/cancelled mutation can already have taken effect; inspect the session status resource before retrying.",
        "Run for cardiac_cycles times the supplied cuff heart-rate period. compute_3d_fields defaults to true per the system specification and currently returns an unsupported error. Explicit false uses the configured 1D/RCR or closed 0D/1D solver. Closed-loop chamber periods use the supplied heart rate. Initial transients can be included; cardiac convergence and clinical accuracy are not established. Sampling interval and work budgets bound the run.",
        "Query a committed run with provenance. pressure_drop is the trapezoidal time mean of inlet minus outlet pressure across each selected whole branch. Use branch:<numeric ID>, or omit targets for all branches. Anatomical label mapping, hyperemic FFR and 3D shear metrics are unavailable and never approximated by this tool. Optional run_id prevents querying a replaced run.",
        "Return the actual current surface as base64 glTF/GLB/VTP, gzip by default, with bytes/hash/media type and revision provenance. Scalar-field requests are unavailable; omit include_fields for geometry. Output is bounded and transient, not included in the public case dataset.",
        "Close the twin, cancel work and finalize one retained individual scientific case. A published state includes a verified receipt; closing means publication is pending and the same operation may be retried. This does not delete the scientific case or public copies. Complete memory erasure is not guaranteed.",
        "Run a stateless, bounded synthetic 0D circuit comparison from the version-1 manifest. Returns the normalized manifest hash, numerical outcome for each run, summaries and traces; no twin, checkpoint or retained case is created. Synthetic is a declaration, not a de-identification or consent test; do not submit patient data. An accepted tool response does not mean all runs passed or establish clinical validity. Cancellation can discard the response but cannot preempt an already running bounded solve. The complete MCP response limit includes the duplicated structured and text forms.",
        "Run a bounded synthetic circuit comparison and paired scenario sensitivity analysis in one stateless operation. The tolerance is caller-selected, incomplete comparisons do not yield an overall classification, and results do not establish clinical significance. Synthetic is a declaration, not a de-identification or consent test; do not submit patient data. Cancellation cannot preempt an already running solve.",
        "Run a bounded synthetic version-2 comparison of explicit connection and chamber-elastance actions. Numerical checks do not establish clinical validity; synthetic is a declaration, not a consent or de-identification test. No twin or retained case is created. Cancellation cannot preempt an already running solve.",
        "Run a bounded synthetic version-2 action comparison with paired sensitivity analysis. Chamber work uses the changed chamber law. Incomplete results suppress overall classification; tolerances are caller-selected, not clinical thresholds. No twin or retained case is created. Cancellation cannot preempt an already running solve.",
        "Run isolated baseline and intervention 0D/1D scenarios from the same configured initial conditions. Read hemo://comparison-policy and provide policy_ack=comparison-pairs-v1; two generalized cases and a private pair link are retained. Up to 64 interventions; each scenario has its own work budget. Returns published only after verified retention, otherwise pending with its pair ID. Cancellation can race with publication or suppress the reply; inspect comparison status before retrying. No clinical validation is claimed.",
        "Read the owner's comparison state, including the running job ID or pending/published pair ID. Use this to reconcile a missing response; the status read does not refresh the session lease.",
        "Request cooperative cancellation of the exact running comparison job ID returned by status. A stale ID cannot cancel a replacement job. Pending retention cannot be cancelled.",
        "Retry retention of the exact pending pair ID. No new pair is created. Publication may finish in the background or while a reply is lost; reconcile status.",
        "Read a bounded page of terminal mean outcomes and per-scenario diagnostics for the exact published pair. Does not retry retention or consume the result. Results are sampled-window research outputs, not clinical predictions.",
        "Release the exact completed in-memory result after receipt, permitting another comparison. The two retained cases and private pair association are not deleted.",
        "Read one baseline or candidate saved frame, paged by branches or circuit compartments. Each page pins the exact pair, scenario, run and frame. Branch flows use branch orientation; compartment indices preserve circuit order. At most 100 records per page; no retention retry occurs.",
        "Run one to eight named matched 0D/1D scenarios under explicit bounded assumptions. Read hemo://study-policy and supply policy_ack=comparison-studies-v1; two to sixteen generalized cases and private associations are retained. Each pair has two separate run budgets. Prescribed boundary and closed-circuit factors require matching targets. Cancellation can race with publication; reconcile study status before retrying. No clinical validity is claimed.",
        "Read the owner's study state, including the running job ID or pending/published study ID. The status read does not refresh the session lease.",
        "Request cooperative cancellation of the exact running study job ID. A stale ID cannot cancel a replacement; pending retention cannot be cancelled.",
        "Retry retention of the exact pending study ID without creating new identities. Recovery can occur in the background; reconcile status after a lost response.",
        "Read a bounded page of terminal change extrema across the chosen scenarios, plus scenario order and case IDs. The ranges are not confidence intervals and do not validate clinical predictions.",
        "Read a bounded page of terminal outcomes and diagnostics for one indexed scenario in the exact published study.",
        "Read one indexed study pair's saved baseline or candidate frame, paged by branch or circuit compartment. At most 100 records per page; no retention retry occurs.",
        "Release the exact completed in-memory study result. Public cases and private associations remain durable.",
        "Export one scenario's potentially sensitive resolved numerical configuration and exact-anatomy digest for the published study. It excludes geometry, intervention inputs, solver build and results; protect and retain it separately.",
        "Apply a saved version-1 numerical configuration to the owned live twin. It cannot raise the existing work limits or change circulation mode; terminal mapping and assembly are validated; an optional exported exact-anatomy digest can require the same representation. Resets numerical state and cancels running work. Reconcile status after a lost response.",
        "Analyze caller-supplied discrete probabilities over the owner's published study scenarios. Pages weighted terminal changes; probabilities are not retained and results are not clinical confidence intervals.",
        "Ingest a bounded local .glb, .gltf, or .obj cardiac surface mesh in SI metres, convert glTF Y-up into canonical Z-up metres, validate the Blender-compatible heart geometry contract v1, and persist an immutable content-hashed model revision under HEMO_DATA_DIRECTORY/models/ only when status is valid. Returns structured HeartValidationReport diagnostics (with persisted=false) when status is needs_repair or rejected. Research use only; not clinically validated.",
        "Read an immutable persisted heart model manifest by sha256 model_id, returning full topology, semantic surface tag inventory, anatomical metrics, and provenance metadata. Research use only; not clinically validated.",
        "Run strict pre-TetGen surface meshing readiness checks on a persisted heart model, reporting minimum/maximum triangle angles, maximum aspect ratio, edge-length range, self-intersecting pairs, and actionable Blender remediation hints. Research use only.",
        "Export a persisted heart model to a normalized, meter-scaled glTF 2.0 Y-up binary .glb file atomically at path with standardized material slots per semantic tag and research_only metadata.",
        "Tetrahedralize a meshing-ready persisted heart model using bounded TetGen via hemo-sim (configured via host HEMO_TETGEN_BIN), verify exact surface-to-volume boundary correspondence, transfer semantic surface tags, and persist an immutable volume under HEMO_DATA_DIRECTORY/volumes/. Research use only.",
        "Generate pure-Rust P1 Laplace-Dirichlet rule-based cardiac fiber, sheet, and sheet-normal fields on a persisted tetrahedral volume mesh using its tagged surfaces (epi, lv_endo, base, optional rv_endo), resolving vector-cancellation regions and writing FIB_DIR/SHEET_DIR/NORMAL_DIR to mesh_fibers.vtu. Research use only.",
        "Run bounded svMultiPhysics 3D cardiac solid mechanics (linear_elastic or neo_hookean_st91, optional transient dynamics and active fiber stress) on a persisted volume mesh via hemo-sim (configured via host HEMO_SVMULTIPHYSICS_BIN), validating output result frames and persisting the simulation under HEMO_DATA_DIRECTORY/simulations/. Research use only; not clinically validated.",
        "Export a deformed simulation .vtu frame (or the final step when step is omitted) back onto the stored reference tetrahedral mesh and boundary tags, transform canonical Z-up to glTF 2.0 Y-up metres, and atomically write a binary .glb with research_only, step, time_seconds, and maximum_displacement_m metadata.",
        "Inspect a bounded local public or synthetic DICOM series using directory and optional series UID. Returns a job ID. Inspect until ingest_ready, then start reconstruction. Raw input stays local.",
        "Reconstruct a reviewed or explicitly unvalidated registered label map as a local Blender GLB preview. Supply labelmap_path and manifest_path together, or omit both to request a host-configured offline worker. Missing workers produce an inspectable worker_unavailable state.",
        "Read private DICOM job progress, terminal diagnostics, source-grid and preview provenance by ID. A preview never certifies mechanics readiness.",
        "Request cooperative cancellation of an exact local job. Inspect until terminal status.",
        "Export an immutable hash-verified preview GLB to a local file in glTF Y-up metres, with direct voxel label names and research provenance.",
        "Verify correction provenance, tagged geometry, meshing checks and persisted volume evidence for a corrected research model.",
    ];
    NAMES.into_iter().zip(schemas).zip(descriptions).enumerate().map(|(i,((name,(mut input,output)),description))| {
        // MCP requires an object root even for a tagged union.
        input["type"]=json!("object");
        json!({"name":name,"description":description,"inputSchema":input,"outputSchema":output,
            "annotations":{"readOnlyHint":matches!(i,3|4|6|7|8|9|11|14|16|18|21|22|23|25|27|29|30|38|41),"destructiveHint":matches!(i,1|5|15|24|26),"idempotentHint":matches!(i,3..=9|11|13|14|16|18|20|21|22|23|25|27|28|29|30|31|33|35|38|39|40|41),"openWorldHint":false}})
    }).collect()
}
pub fn tool_result(result: Result<Value>) -> Value {
    let error = result.is_err();
    let outcome = match result {
        Ok(data) => Outcome {
            policy: policy::current_policy(),
            data: Some(data),
            error: None,
        },
        Err(error) => Outcome {
            policy: policy::current_policy(),
            data: None,
            error: Some(error),
        },
    };
    let structured = json!(outcome);
    json!({"content":[{"type":"text","text":structured.to_string()}],"structuredContent":structured,"isError":error})
}
pub fn resources() -> Vec<Value> {
    vec![
        json!({"uri":"hemo://data-policy","name":"Individual-case retention policy","mimeType":"application/json"}),
        json!({"uri":"hemo://comparison-policy","name":"Comparison-pair retention policy","mimeType":"application/json"}),
        json!({"uri":"hemo://study-policy","name":"Comparison-study retention policy","mimeType":"application/json"}),
        json!({"uri":"hemo://dataset/schema","name":"Public scientific case schema","mimeType":"application/schema+json"}),
        json!({"uri":"hemo://capabilities","name":"Implemented scientific capabilities","mimeType":"application/json"}),
    ]
}
pub fn capabilities() -> Value {
    json!({
        "solvers": hemo_service::capabilities::SOLVERS,
        "interventions": hemo_service::capabilities::INTERVENTIONS,
        "metrics": ["whole_branch_mean_pressure_drop"],
        "anatomical_labels": false,
        "three_dimensional_fields": false,
        "dicom_jobs": ["start_dicom_ingest","start_dicom_reconstruction","inspect_dicom_job","cancel_dicom_job","export_dicom_preview"],
        "corrected_readiness": "check_corrected_simulation_readiness",
        "heart_geometry_contract": "heart-geometry-contract-v1",
        "heart_tools": [
            "import_heart_model",
            "inspect_heart_model",
            "check_meshing_readiness",
            "export_heart_model",
            "mesh_heart_volume",
            "generate_cardiac_fibers",
            "run_mechanics_simulation",
            "export_simulation_frame_glb",
        ],
        "cardiac_fibers": "p1_laplace_dirichlet_rule_based",
        "volume_meshing": "tetgen_via_hemo_sim",
        "mechanics_3d": "svmultiphysics_via_hemo_sim",
        "research_only": true,
        "clinical_validation": false,
        "publication_unit": "individual_deidentified_case"
    })
}
