use hemo_dataset::record::{DataOrigin, ValueOrigin};
use hemo_geom::heart::CardiacSurfaceTag;
use hemo_io::{GeometryUnits, MeshFormat};
use hemo_service::inputs::{
    BypassInput, InflowInput, InterventionInput, ResectionInput, RestrictionInput, WallInput,
};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use uuid::Uuid;

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Create {
    /// Exact current retention policy version. Checked before decoding geometry.
    pub policy_ack: String,
    #[schemars(schema_with = "hemo_service::schema::mesh_format_schema")]
    pub mesh_format: MeshFormat,
    /// Standard padded base64; no URLs or filesystem paths are fetched.
    pub mesh_base64: String,
    #[schemars(schema_with = "hemo_service::schema::geometry_units_schema")]
    pub geometry_units: GeometryUnits,
    pub data_origin: DataOrigin,
    #[serde(default)]
    pub inlet_boundary: usize,
    pub wall: WallInput,
    pub inflow: InflowInput,
    pub inflow_csv: Option<String>,
    #[serde(default = "systolic")]
    pub systolic_bp_mmhg: f64,
    #[serde(default = "diastolic")]
    pub diastolic_bp_mmhg: f64,
    #[serde(default = "heart_rate")]
    pub heart_rate_bpm: f64,
    /// Required: cuff pressure and heart rate do not determine cardiac output.
    pub cardiac_output_l_min: f64,
    pub cardiac_output_origin: ValueOrigin,
    pub venous_pressure_mmhg: Option<f64>,
    pub proximal_resistance_fraction: Option<f64>,
}
fn systolic() -> f64 {
    120.0
}
fn diastolic() -> f64 {
    80.0
}
fn heart_rate() -> f64 {
    70.0
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Stent {
    pub centerline_branch_id: u32,
    pub start_s: f64,
    pub end_s: f64,
    pub target_radius_mm: f64,
    pub blend_mm: f64,
    /// Defaults to 3 only when effective_wall is absent. Requires uniform
    /// existing material over the interval; otherwise supply effective_wall.
    pub stiffness_multiplier: Option<f64>,
    pub effective_wall: Option<WallInput>,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Angioplasty {
    pub centerline_branch_id: u32,
    pub start_s: f64,
    pub end_s: f64,
    pub target_radius_mm: f64,
    pub blend_mm: f64,
    pub retained_fraction: f64,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Occlude {
    pub centerline_branch_id: u32,
    pub restriction: RestrictionInput,
}
#[derive(Deserialize, JsonSchema)]
#[serde(
    tag = "intervention_type",
    rename_all = "snake_case",
    deny_unknown_fields
)]
pub enum Apply {
    Resection {
        twin_id: Uuid,
        parameters: ResectionInput,
    },
    Stent {
        twin_id: Uuid,
        parameters: Stent,
    },
    Angioplasty {
        twin_id: Uuid,
        parameters: Angioplasty,
    },
    Occlude {
        twin_id: Uuid,
        parameters: Occlude,
    },
    BypassGraft {
        twin_id: Uuid,
        parameters: BypassInput,
    },
}
impl Apply {
    pub fn twin_id(&self) -> Uuid {
        match self {
            Self::Resection { twin_id, .. }
            | Self::Stent { twin_id, .. }
            | Self::Angioplasty { twin_id, .. }
            | Self::Occlude { twin_id, .. }
            | Self::BypassGraft { twin_id, .. } => *twin_id,
        }
    }
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Run {
    pub twin_id: Uuid,
    #[serde(default = "cycles")]
    #[schemars(range(min = 1, max = 100))]
    pub cardiac_cycles: u32,
    /// Defaults to true per the specification; currently returns unsupported.
    /// Explicit false runs the configured 1D/RCR or closed 0D/1D model.
    #[serde(default = "yes")]
    pub compute_3d_fields: bool,
    /// Explicit output sampling interval; must be positive and fit work budgets.
    pub sample_interval_seconds: f64,
}
fn cycles() -> u32 {
    3
}
fn yes() -> bool {
    true
}
#[derive(Deserialize, JsonSchema, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum Metric {
    Ffr,
    WssPeak,
    WssAverage,
    PressureDrop,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Metrics {
    pub twin_id: Uuid,
    #[schemars(length(min = 1, max = 4))]
    pub metric_types: Vec<Metric>,
    /// "branch:<numeric ID>" selects a whole branch. Omit for all branches.
    /// Anatomical labels are recognized as unsupported, never guessed.
    pub target_locations: Option<Vec<String>>,
    /// Optional canonical run guard; mismatch is a tool error.
    pub run_id: Option<Uuid>,
}
#[derive(Deserialize, JsonSchema)]
#[serde(rename_all = "lowercase")]
pub enum Format {
    Gltf,
    Glb,
    Vtp,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Export {
    pub twin_id: Uuid,
    pub output_format: Format,
    /// Empty or omitted exports actual geometry. Any requested 3D scalar field
    /// is unavailable and returns a tool error rather than fabricated values.
    #[serde(default)]
    pub include_fields: Vec<String>,
    #[serde(default = "yes")]
    pub gzip: bool,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Destroy {
    pub twin_id: Uuid,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct StartRepairComparison {
    pub twin_id: Uuid,
    /// Exact additional comparison-pair disclosure version.
    pub policy_ack: String,
    #[schemars(length(max = 64))]
    pub interventions: Vec<InterventionInput>,
    #[schemars(extend("exclusiveMinimum" = 0.0))]
    pub duration_seconds: f64,
    #[schemars(extend("exclusiveMinimum" = 0.0))]
    pub sample_interval_seconds: f64,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ComparisonSession {
    pub twin_id: Uuid,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ComparisonJob {
    pub twin_id: Uuid,
    pub job_id: Uuid,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ComparisonPair {
    pub twin_id: Uuid,
    pub pair_id: Uuid,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ComparisonPageQuery {
    pub twin_id: Uuid,
    pub pair_id: Uuid,
    #[serde(default)]
    pub offset: usize,
    #[serde(default = "comparison_page_limit")]
    #[schemars(range(min = 1, max = 100))]
    pub limit: usize,
}
fn comparison_page_limit() -> usize {
    50
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ComparisonFrameQuery {
    pub twin_id: Uuid,
    pub pair_id: Uuid,
    pub scenario: hemo_service::comparison::ComparisonScenario,
    pub frame_index: usize,
    pub section: hemo_service::comparison::FrameSection,
    #[serde(default)]
    pub offset: usize,
    #[serde(default = "comparison_page_limit")]
    #[schemars(range(min = 1, max = 100))]
    pub limit: usize,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct StartSensitivityStudy {
    pub twin_id: Uuid,
    pub policy_ack: String,
    #[schemars(length(max = 64))]
    pub interventions: Vec<InterventionInput>,
    #[schemars(length(min = 1, max = 8))]
    pub scenarios: Vec<hemo_service::study::ScenarioSpec>,
    #[schemars(extend("exclusiveMinimum" = 0.0))]
    pub duration_seconds: f64,
    #[schemars(extend("exclusiveMinimum" = 0.0))]
    pub sample_interval_seconds: f64,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct StudyId {
    pub twin_id: Uuid,
    pub study_id: Uuid,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct StudyPageQuery {
    pub twin_id: Uuid,
    pub study_id: Uuid,
    #[serde(default)]
    pub offset: usize,
    #[serde(default = "comparison_page_limit")]
    #[schemars(range(min = 1, max = 100))]
    pub limit: usize,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct StudyUncertaintyQuery {
    pub twin_id: Uuid,
    pub study_id: Uuid,
    #[schemars(length(min = 1, max = 8))]
    pub probabilities: Vec<hemo_service::study::StudyProbability>,
    #[serde(default)]
    pub offset: usize,
    #[serde(default = "comparison_page_limit")]
    #[schemars(range(min = 1, max = 100))]
    pub limit: usize,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct StudyScenarioQuery {
    pub twin_id: Uuid,
    pub study_id: Uuid,
    pub scenario_index: usize,
    #[serde(default)]
    pub offset: usize,
    #[serde(default = "comparison_page_limit")]
    #[schemars(range(min = 1, max = 100))]
    pub limit: usize,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct StudyConfigurationQuery {
    pub twin_id: Uuid,
    pub study_id: Uuid,
    pub scenario_index: usize,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ConfigureTwin {
    pub twin_id: Uuid,
    pub configuration: serde_json::Value,
    pub expected_anatomy_sha256: Option<String>,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct StudyFrameQuery {
    pub twin_id: Uuid,
    pub study_id: Uuid,
    pub scenario_index: usize,
    pub scenario: hemo_service::comparison::ComparisonScenario,
    pub frame_index: usize,
    pub section: hemo_service::comparison::FrameSection,
    #[serde(default)]
    pub offset: usize,
    #[serde(default = "comparison_page_limit")]
    #[schemars(range(min = 1, max = 100))]
    pub limit: usize,
}

#[derive(Deserialize, JsonSchema, Clone, Copy, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum HeartModelFormat {
    Glb,
    Gltf,
    Obj,
}

#[derive(Deserialize, JsonSchema, Clone, Copy, PartialEq, Eq, Default)]
#[serde(rename_all = "snake_case")]
pub enum HeartObjUpAxis {
    #[default]
    ZUp,
    YUp,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ImportHeartModel {
    pub path: String,
    pub format: Option<HeartModelFormat>,
    pub obj_up_axis: Option<HeartObjUpAxis>,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct HeartModelId {
    pub model_id: String,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ExportHeartModel {
    pub model_id: String,
    pub path: String,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct MeshHeartVolume {
    pub model_id: String,
    pub max_radius_edge_ratio: Option<f64>,
    pub min_dihedral_deg: Option<f64>,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct GenerateCardiacFibers {
    pub volume_id: String,
    pub alpha_endo_deg: Option<f64>,
    pub alpha_epi_deg: Option<f64>,
    pub beta_endo_deg: Option<f64>,
    pub beta_epi_deg: Option<f64>,
}

#[derive(Deserialize, Serialize, JsonSchema, Clone, Copy, PartialEq, Eq)]
#[serde(rename_all = "snake_case")]
pub enum HeartConstitutiveModelInput {
    LinearElastic,
    NeoHookeanSt91,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct HeartDynamicsInput {
    pub density_kg_m3: f64,
    pub time_step_seconds: f64,
    pub number_of_steps: u32,
    pub output_interval_steps: u32,
    pub pressure_ramp_seconds: f64,
    pub nonlinear_relative_tolerance: Option<f64>,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct HeartActiveFiberStressInput {
    pub peak_second_piola_stress_pa: f64,
    pub ramp_seconds: Option<f64>,
    pub cycle_period_seconds: Option<f64>,
}

#[derive(Deserialize, JsonSchema)]
#[serde(tag = "type", rename_all = "snake_case", deny_unknown_fields)]
pub enum HeartBoundaryConditionInput {
    ZeroDisplacement { directions: [bool; 3] },
    NormalTraction { outward_pa: f64 },
    FollowerPressure { pressure_pa: f64 },
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct HeartBoundaryGroupInput {
    pub tag: CardiacSurfaceTag,
    pub condition: HeartBoundaryConditionInput,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RunMechanicsSimulation {
    pub volume_id: String,
    pub young_modulus_pa: f64,
    pub poisson_ratio: f64,
    pub constitutive_model: Option<HeartConstitutiveModelInput>,
    pub dynamics: Option<HeartDynamicsInput>,
    pub lv_pressure_pa: Option<f64>,
    pub rv_pressure_pa: Option<f64>,
    pub active_fiber_stress: Option<HeartActiveFiberStressInput>,
    pub boundaries: Option<Vec<HeartBoundaryGroupInput>>,
}

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ExportSimulationFrameGlb {
    pub simulation_id: String,
    pub step: Option<u32>,
    pub path: String,
}
