//! One inventory for HTTP registration and OpenAPI. Handlers are selected
//! exhaustively in transport; metadata is selected exhaustively in openapi.
use axum::routing::MethodFilter;

macro_rules! endpoints {
    ($($name:ident => ($method:ident, $path:literal, $protected:literal)),+ $(,)?) => {
        #[derive(Clone, Copy, Debug, PartialEq, Eq)]
        pub(crate) enum Endpoint { $($name),+ }
        impl Endpoint {
            pub const ALL: &'static [Self] = &[$(Self::$name),+];
            pub fn path(self) -> &'static str {
                match self { $(Self::$name => $path),+ }
            }
            pub fn method(self) -> &'static str {
                match self { $(Self::$name => stringify!($method)),+ }
            }
            pub fn filter(self) -> MethodFilter {
                match self { $(Self::$name => MethodFilter::$method),+ }
            }
            pub fn protected(self) -> bool {
                match self { $(Self::$name => $protected),+ }
            }
        }
    }
}
endpoints! {
    ExamCreate => (POST, "/v1/exams", true),
    ExamList => (GET, "/v1/exams", true),
    Workbench => (GET, "/workbench", false),
    WorkbenchApp => (GET, "/workbench/app.js", false),
    WorkbenchClient => (GET, "/workbench/client.mjs", false),
    WorkbenchStyle => (GET, "/workbench/style.css", false),
    ExamStatus => (GET, "/v1/exams/{id}", true),
    ExamDelete => (DELETE, "/v1/exams/{id}", true),
    ExamPreview => (POST, "/v1/exams/{id}/preview", true),
    ExamCancel => (DELETE, "/v1/exams/{id}/preview", true),
    ExamArtifact => (GET, "/v1/exams/{id}/artifacts/{artifact}", true),
    ExamPolicy => (GET, "/v1/exam-policy", false),
    AnatomyUpload => (POST, "/v1/exams/{id}/anatomy", true),
    ReconstructionCreate => (POST, "/v1/exams/{id}/reconstructions", true),
    ReconstructionStatus => (GET, "/v1/exams/{id}/reconstructions/{reconstruction_id}", true),
    ReconstructionCancel => (DELETE, "/v1/exams/{id}/reconstructions/{reconstruction_id}/job", true),
    ReconstructionDelete => (DELETE, "/v1/exams/{id}/reconstructions/{reconstruction_id}", true),
    ReconstructionCorrect => (POST, "/v1/exams/{id}/reconstructions/{reconstruction_id}/corrections", true),
    ReconstructionAnatomy => (POST, "/v1/exams/{id}/reconstructions/{reconstruction_id}/anatomy", true),
    ReconstructionArtifact => (GET, "/v1/exams/{id}/reconstructions/{reconstruction_id}/artifacts/{artifact}", true),
    AnatomyCancel => (DELETE, "/v1/exams/{id}/anatomy/{anatomy_id}/job", true),
    AnatomyReview => (PUT, "/v1/exams/{id}/anatomy/{anatomy_id}/review", true),
    AnatomyArtifact => (GET, "/v1/exams/{id}/anatomy/{anatomy_id}/artifacts/{artifact}", true),
    MeshCreate => (POST, "/v1/exams/{id}/meshes", true),
    MeshStatus => (GET, "/v1/exams/{id}/meshes/{mesh_id}", true),
    MeshCancel => (DELETE, "/v1/exams/{id}/meshes/{mesh_id}/job", true),
    MeshDelete => (DELETE, "/v1/exams/{id}/meshes/{mesh_id}", true),
    MeshArtifact => (GET, "/v1/exams/{id}/meshes/{mesh_id}/artifacts/{artifact}", true),
    SolidUpload => (POST, "/v1/exams/{id}/solid-models", true),
    SolidStatus => (GET, "/v1/exams/{id}/solid-models/{model_id}", true),
    SolidDelete => (DELETE, "/v1/exams/{id}/solid-models/{model_id}", true),
    SolidCancel => (DELETE, "/v1/exams/{id}/solid-models/{model_id}/preparation", true),
    SolidArtifact => (GET, "/v1/exams/{id}/solid-models/{model_id}/artifacts/{artifact}", true),
    SolidRun => (POST, "/v1/exams/{id}/solid-models/{model_id}/runs", true),
    SolidRunStatus => (GET, "/v1/exams/{id}/solid-models/{model_id}/runs/{run_id}", true),
    SolidRunCancel => (DELETE, "/v1/exams/{id}/solid-models/{model_id}/runs/{run_id}", true),
    SolidRunArtifact => (GET, "/v1/exams/{id}/solid-models/{model_id}/runs/{run_id}/artifacts/{*artifact}", true),
    Create => (POST, "/v1/twins", true),
    Status => (GET, "/v1/twins/{id}", true),
    Configure => (PUT, "/v1/twins/{id}/configuration", true),
    Close => (DELETE, "/v1/twins/{id}", true),
    Intervene => (POST, "/v1/twins/{id}/intervene", true),
    Simulate => (POST, "/v1/twins/{id}/simulate", true),
    ComparisonStart => (POST, "/v1/twins/{id}/comparison", true),
    ComparisonStatus => (GET, "/v1/twins/{id}/comparison", true),
    ComparisonCancel => (DELETE, "/v1/twins/{id}/comparison", true),
    ComparisonResult => (GET, "/v1/twins/{id}/comparison/result", true),
    ComparisonFrames => (GET, "/v1/twins/{id}/comparison/frames", true),
    ComparisonRetry => (POST, "/v1/twins/{id}/comparison/retry", true),
    ComparisonRelease => (POST, "/v1/twins/{id}/comparison/release", true),
    StudyStart => (POST, "/v1/twins/{id}/study", true),
    StudyStatus => (GET, "/v1/twins/{id}/study", true),
    StudyCancel => (DELETE, "/v1/twins/{id}/study", true),
    StudyResult => (GET, "/v1/twins/{id}/study/result", true),
    StudyUncertainty => (POST, "/v1/twins/{id}/study/uncertainty", true),
    StudyScenario => (GET, "/v1/twins/{id}/study/scenario", true),
    StudyConfiguration => (GET, "/v1/twins/{id}/study/configuration", true),
    StudyFrames => (GET, "/v1/twins/{id}/study/frames", true),
    StudyRetry => (POST, "/v1/twins/{id}/study/retry", true),
    StudyRelease => (POST, "/v1/twins/{id}/study/release", true),
    Cancel => (DELETE, "/v1/twins/{id}/simulation", true),
    Result => (GET, "/v1/twins/{id}/result", true),
    Geometry => (GET, "/v1/twins/{id}/geometry", true),
    Stream => (GET, "/v1/twins/{id}/stream", true),
    Ticket => (POST, "/v1/twins/{id}/stream-ticket", true),
    ResearchComparison => (POST, "/v1/research/circuit-comparisons", true),
    ResearchSensitivity => (POST, "/v1/research/circuit-sensitivity", true),
    ResearchActionComparison => (POST, "/v1/research/circuit-action-comparisons", true),
    ResearchActionSensitivity => (POST, "/v1/research/circuit-action-sensitivity", true),
    Policy => (GET, "/v1/data-policy", false),
    ComparisonPolicy => (GET, "/v1/comparison-policy", false),
    StudyPolicy => (GET, "/v1/study-policy", false),
    DatasetSchema => (GET, "/v1/dataset/schema", false),
    Cases => (GET, "/v1/dataset/cases", false),
    Case => (GET, "/v1/dataset/cases/{id}", false),
    Capabilities => (GET, "/v1/capabilities", false),
    OpenApi => (GET, "/v1/openapi.json", false),
}

pub(crate) fn capabilities_with_meshing(
    enabled: bool,
    native: bool,
    meshing: bool,
) -> serde_json::Value {
    serde_json::json!({
        "solvers":hemo_service::capabilities::SOLVERS, "interventions":hemo_service::capabilities::INTERVENTIONS,
        "geometry_fields":[], "mesh_formats":["stl","ply","vtp","gltf","glb"],
        "waveform_stream":{"protocol":"hemo.waveforms.v1","cadence_hz":60,"browser_tickets":true},
        "clinical_validation":false
        ,"exams":{"enabled":enabled,"formats":["dicom_ct","dicom_mr"],"preview":true,"labelmap_import":true,"caller_anatomy_review":true,"native_static_solid_jobs":native,"native_meshing_jobs":meshing,"patient_simulation":false}
    })
}
pub(crate) fn capabilities_with_reconstruction(
    enabled: bool,
    native: bool,
    meshing: bool,
    profiles: &[hemo_exams::reconstruction::Profile],
) -> serde_json::Value {
    use hemo_exams::reconstruction::Profile;
    let mut value = capabilities_with_meshing(enabled, native, meshing);
    value["exams"]["automatic_ct_reconstruction"] =
        serde_json::json!(profiles.contains(&Profile::CtWholeHeart));
    value["exams"]["automatic_mr_cine_reconstruction"] =
        serde_json::json!(profiles.contains(&Profile::MrCineVentricles));
    value["exams"]["automatic_mr_whole_heart_reconstruction"] =
        serde_json::json!(profiles.contains(&Profile::Mr3dWholeHeart));
    value["exams"]["reconstruction_profiles"] = serde_json::json!(profiles);
    value["exams"]["reconstruction_corrections"] = serde_json::json!(enabled);
    value["exams"]["reconstruction_anatomy_selection"] = serde_json::json!(enabled);
    value
}
