//! Synchronous MCP application adapter. The protocol supplies a trusted owner;
//! arguments cannot impersonate another owner or choose local files/URLs.
use crate::heart_store::{
    HeartStore, parse_sha256_id, read_bounded_regular_file, sha256_prefixed,
    write_atomic_regular_file,
};
use crate::inputs::*;
use base64::{Engine, engine::general_purpose::STANDARD};
use hemo_core::{
    Error, Length, MassDensity, Pressure, Time,
    uom::si::{
        length::meter, mass_density::kilogram_per_cubic_meter, pressure::pascal, time::second,
    },
    wall::ElasticWall,
};
use hemo_dataset::policy;
use hemo_geom::extraction::{CenterlineOptions, VoronoiCenterlines};
use hemo_geom::fibers::{FiberConfig, TaggedBoundaryFace, TaggedBoundaryFaces, generate_fibers};
use hemo_geom::heart::{
    CardiacSurfaceTag, ValidationStatus, check_meshing_readiness, validate_heart_model,
};
use hemo_geom::volume::VolumeLimits;
use hemo_intervene::{
    CpuDeformer,
    revision::{BranchInterval, Intervention, InterventionEngine, RevisionOptions},
};
use hemo_io::{
    Limits,
    export::*,
    heart_gltf::{export_tagged_glb, import_tagged_glb},
    obj::{ObjUpAxis, parse_tagged_obj},
    vtu::{VtuLimits, read_tetrahedral},
    vtu_heart::{TaggedBoundaryMap, export_reference_vtu_frame_to_glb, write_vtu_with_fibers},
};
use hemo_lifecycle::{Clock, CloseReason, OwnerId, SessionError, SessionRegistry};
use hemo_service::{
    comparison::{ComparisonFramePage, ComparisonPage, ComparisonState, FramePageError},
    inputs::{CreateOptions, InterventionInput},
    records::*,
    study::{
        StudyFramePage, StudyPage, StudyPageError, StudyScenarioPage, StudyState,
        StudyUncertaintyPage, build_scenarios,
    },
};
use hemo_sim::heart_adapter::{
    HeartActiveFiberStress, HeartBoundaryCondition, HeartBoundaryGroup, HeartConstitutiveModel,
    HeartDynamics, HeartMechanicsRequest, HeartSimError, SvMultiPhysicsConfig, TetgenConfig,
    TetgenMeshingParams, mesh_heart_surface, run_heart_mechanics,
};
use hemo_twin_state::{
    DigitalTwin, SimulationRequest, TwinError, TwinLimits,
    comparison::{ComparisonCancellation, ComparisonStudyCancellation},
    twin::CancellationHandle,
};
use schemars::JsonSchema;
use serde::Serialize;
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::path::Path;
use std::sync::{
    Arc, Mutex,
    atomic::{AtomicBool, Ordering},
};
use uuid::Uuid;
use zeroize::Zeroizing;

#[derive(Clone, Copy)]
pub struct ServiceOptions {
    pub input_bytes: usize,
    pub signal_bytes: usize,
    pub export_bytes: usize,
    pub centerlines: CenterlineOptions,
    pub twins: TwinLimits,
}
impl Default for ServiceOptions {
    fn default() -> Self {
        Self {
            input_bytes: 500_000_000,
            signal_bytes: 8_000_000,
            export_bytes: 16_000_000,
            centerlines: Default::default(),
            twins: Default::default(),
        }
    }
}
#[derive(Debug, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ToolError {
    pub code: &'static str,
    pub message: &'static str,
}
pub type Result<T> = std::result::Result<T, ToolError>;
/// Applied after the generic transport has parsed the JSON-RPC frame.
pub const SYNTHETIC_MAX_INPUT_BYTES: usize = 1_000_000;

struct CountJson {
    used: usize,
    limit: usize,
}
impl std::io::Write for CountJson {
    fn write(&mut self, bytes: &[u8]) -> std::io::Result<usize> {
        if bytes.len() > self.limit.saturating_sub(self.used) {
            return Err(std::io::Error::other("JSON size limit"));
        }
        self.used += bytes.len();
        Ok(bytes.len())
    }
    fn flush(&mut self) -> std::io::Result<()> {
        Ok(())
    }
}
fn bounded_json(value: &Value, limit: usize, message: &'static str) -> Result<()> {
    let mut counter = CountJson { used: 0, limit };
    serde_json::to_writer(&mut counter, value)
        .map_err(|_| ToolError::from(Error::ResourceLimit(message)))
}
fn study_page_error(error: StudyPageError) -> ToolError {
    match error {
        StudyPageError::Receipt | StudyPageError::Frame(FramePageError::CircuitShape) => {
            ToolError::from(Error::Numerical("invalid study result"))
        }
        _ => ToolError::invalid(),
    }
}
impl ToolError {
    pub fn invalid() -> Self {
        Self {
            code: "invalid_arguments",
            message: "invalid tool arguments or unknown fields",
        }
    }
    pub fn unsupported(message: &'static str) -> Self {
        Self {
            code: "unsupported",
            message,
        }
    }
    pub fn capacity() -> Self {
        Self {
            code: "capacity",
            message: "work capacity reached; reconcile state before retrying",
        }
    }
}
impl From<Error> for ToolError {
    fn from(e: Error) -> Self {
        match e {
            Error::InvalidInput(message) => Self {
                code: "invalid_input",
                message,
            },
            Error::ResourceLimit(message) => Self {
                code: "model_limit",
                message,
            },
            Error::Numerical(message) => Self {
                code: "numerical_failure",
                message,
            },
            Error::Unsupported(message) => Self::unsupported(message),
            Error::Cancelled => Self {
                code: "cancelled",
                message: "request cancelled",
            },
        }
    }
}
impl From<TwinError> for ToolError {
    fn from(e: TwinError) -> Self {
        match e {
            TwinError::Model(e) => e.into(),
            TwinError::Busy => Self {
                code: "simulation_busy",
                message: "simulation already in progress",
            },
            TwinError::StaleSimulation => Self {
                code: "stale_simulation",
                message: "simulation state changed",
            },
            TwinError::UnknownRevision => Self {
                code: "not_found",
                message: "revision not found",
            },
        }
    }
}
impl From<SessionError> for ToolError {
    fn from(e: SessionError) -> Self {
        match e {
            SessionError::Model(e) => e.into(),
            SessionError::Twin(e) => e.into(),
            SessionError::NotFound => Self {
                code: "not_found",
                message: "session not found",
            },
            SessionError::Closed => Self {
                code: "closed",
                message: "session is closing or closed",
            },
            SessionError::Expired => Self {
                code: "expired",
                message: "session expired",
            },
            SessionError::Lock => Self {
                code: "internal",
                message: "operation failed",
            },
            SessionError::Storage(_) => Self {
                code: "retention_unavailable",
                message: "scientific storage unavailable",
            },
            SessionError::RecoveryRequired => Self {
                code: "recovery_required",
                message: "scientific recovery must finish before creating sessions",
            },
            SessionError::ComparisonsUnavailable => Self {
                code: "comparison_unavailable",
                message: "managed comparisons are not configured",
            },
            SessionError::ComparisonRecoveryRequired => Self {
                code: "comparison_recovery_required",
                message: "comparison journal recovery must finish before starting a comparison",
            },
            SessionError::ComparisonRetentionPending => Self {
                code: "comparison_retention_pending",
                message: "comparison retention is pending; retry the existing comparison",
            },
            SessionError::StudiesUnavailable => Self {
                code: "study_unavailable",
                message: "managed studies are not configured",
            },
            SessionError::StudyRecoveryRequired => Self {
                code: "study_recovery_required",
                message: "study journal recovery must finish before starting a study",
            },
            SessionError::StudyRetentionPending => Self {
                code: "study_retention_pending",
                message: "study retention is pending; retry the existing study",
            },
            SessionError::RetentionPending => Self {
                code: "retention_pending",
                message: "scientific checkpoint pending; operation may have taken effect; inspect session status before retrying",
            },
        }
    }
}
#[derive(Default)]
pub struct Cancellation {
    cancelled: AtomicBool,
    target: Mutex<Option<CancellationTarget>>,
}
enum CancellationTarget {
    Simulation(CancellationHandle),
    Comparison(ComparisonCancellation),
    Study(ComparisonStudyCancellation),
}
impl CancellationTarget {
    fn cancel(&self) {
        match self {
            Self::Simulation(h) => h.cancel(),
            Self::Comparison(h) => h.cancel(),
            Self::Study(h) => h.cancel(),
        }
    }
}
impl Cancellation {
    pub fn cancel(&self) {
        self.cancelled.store(true, Ordering::Release);
        if let Ok(handle) = self.target.lock()
            && let Some(handle) = &*handle
        {
            handle.cancel();
        }
    }
    pub fn is_cancelled(&self) -> bool {
        self.cancelled.load(Ordering::Acquire)
    }
    fn check(&self) -> Result<()> {
        if self.is_cancelled() {
            Err(Error::Cancelled.into())
        } else {
            Ok(())
        }
    }
    fn attach(&self, handle: CancellationHandle) -> Result<()> {
        self.attach_target(CancellationTarget::Simulation(handle))
    }
    fn attach_comparison(&self, handle: ComparisonCancellation) -> Result<()> {
        self.attach_target(CancellationTarget::Comparison(handle))
    }
    fn attach_study(&self, handle: ComparisonStudyCancellation) -> Result<()> {
        self.attach_target(CancellationTarget::Study(handle))
    }
    fn attach_target(&self, handle: CancellationTarget) -> Result<()> {
        let mut guard = self.target.lock().map_err(|_| ToolError {
            code: "internal",
            message: "operation failed",
        })?;
        if self.is_cancelled() {
            handle.cancel();
        }
        *guard = Some(handle);
        Ok(())
    }
}
#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RunData {
    pub run: RunInfo,
    pub cardiac_cycles: u32,
    pub cycle_period_seconds: f64,
    pub three_dimensional_fields: bool,
}
#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PressureDrop {
    pub branch_id: u32,
    pub mean_pressure_drop_pa: f64,
    pub mean_pressure_drop_mmhg: f64,
}
#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct MetricsData {
    pub run: RunInfo,
    pub start_time_seconds: f64,
    pub duration_seconds: f64,
    pub samples: usize,
    pub location_semantics: &'static str,
    pub pressure_drop: Vec<PressureDrop>,
    pub clinical_validation: bool,
}
#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ExportData {
    pub twin_id: Uuid,
    pub revision_id: Uuid,
    pub media_type: String,
    pub content_encoding: Option<String>,
    pub bytes: usize,
    pub sha256: String,
    pub payload_base64: String,
    pub included_fields: Vec<String>,
}
#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ComparisonCancelData {
    pub cancel_requested: bool,
}

#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ExportHeartModelResult {
    pub model_id: String,
    pub path: String,
    pub bytes: usize,
    pub sha256: String,
    pub material_slots: Vec<String>,
    pub coordinate_frame: &'static str,
    pub research_only: bool,
    pub clinical_validation: bool,
}

#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct MeshHeartVolumeResult {
    pub model_id: String,
    pub volume_id: String,
    pub node_count: usize,
    pub cell_count: usize,
    pub boundary_faces: usize,
    pub max_radius_edge_ratio: f64,
    pub min_dihedral_deg: f64,
    pub tetgen_sha256: String,
    pub research_only: bool,
    pub clinical_validation: bool,
}

#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct GenerateCardiacFibersResult {
    pub volume_id: String,
    pub cell_count: usize,
    pub fallback_cells: usize,
    pub max_unit_norm_error: f64,
    pub fibers_sha256: String,
    pub alpha_endo_deg: f64,
    pub alpha_epi_deg: f64,
    pub beta_endo_deg: f64,
    pub beta_epi_deg: f64,
    pub research_only: bool,
    pub clinical_validation: bool,
}

#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SimulationFrameSummary {
    pub step: u32,
    pub time_seconds: Option<f64>,
    pub vtu_rel_path: String,
    pub sha256: String,
    pub bytes: usize,
    pub maximum_displacement_m: f64,
}

#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RunMechanicsSimulationResult {
    pub simulation_id: String,
    pub volume_id: String,
    pub constitutive_model: HeartConstitutiveModelInput,
    pub frames: Vec<SimulationFrameSummary>,
    pub maximum_displacement_m: f64,
    pub research_only: bool,
    pub clinical_validation: bool,
}

#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ExportSimulationFrameGlbResult {
    pub simulation_id: String,
    pub step: u32,
    pub time_seconds: Option<f64>,
    pub maximum_displacement_m: f64,
    pub path: String,
    pub bytes: usize,
    pub sha256: String,
    pub coordinate_frame: String,
    pub vertex_count: usize,
    pub triangle_count: usize,
    pub research_only: bool,
    pub clinical_validation: bool,
}

impl From<HeartSimError> for ToolError {
    fn from(e: HeartSimError) -> Self {
        match e {
            HeartSimError::MesherUnavailable(_) => Self {
                code: "mesher_unavailable",
                message: "TetGen executable is not configured or unavailable",
            },
            HeartSimError::SolverUnavailable(_) => Self {
                code: "solver_unavailable",
                message: "svMultiPhysics executable or runtime is not configured or unavailable",
            },
            HeartSimError::InvalidInput(_) => Self {
                code: "invalid_input",
                message: "invalid heart meshing or simulation input",
            },
            HeartSimError::ExecutionFailed(_) => Self {
                code: "execution_failed",
                message: "external mesher or solver execution failed",
            },
        }
    }
}

pub struct Service {
    pub registry: Arc<SessionRegistry>,
    pub owner: OwnerId,
    pub clock: Arc<dyn Clock>,
    pub options: ServiceOptions,
    heart_store: HeartStore,
    dicom_jobs: crate::dicom::Jobs,
}
impl Service {
    pub fn new(
        registry: Arc<SessionRegistry>,
        owner: OwnerId,
        clock: Arc<dyn Clock>,
        options: ServiceOptions,
    ) -> Result<Self> {
        Self::build(registry, owner, clock, options, HeartStore::ephemeral())
    }
    pub fn new_with_storage_root(
        registry: Arc<SessionRegistry>,
        owner: OwnerId,
        clock: Arc<dyn Clock>,
        options: ServiceOptions,
        storage_root: impl AsRef<Path>,
    ) -> Result<Self> {
        let heart_store = HeartStore::open(storage_root).map_err(|_| ToolError {
            code: "retention_unavailable",
            message: "heart model storage unavailable",
        })?;
        Self::build(registry, owner, clock, options, heart_store)
    }
    fn build(
        registry: Arc<SessionRegistry>,
        owner: OwnerId,
        clock: Arc<dyn Clock>,
        options: ServiceOptions,
        heart_store: HeartStore,
    ) -> Result<Self> {
        if !(1..=500_000_000).contains(&options.input_bytes)
            || !(1..=16_000_000).contains(&options.signal_bytes)
            || !(1..=16_000_000).contains(&options.export_bytes)
        {
            return Err(ToolError::invalid());
        }
        Ok(Self {
            registry,
            owner,
            clock,
            options,
            heart_store,
            dicom_jobs: Default::default(),
        })
    }
    pub fn heart_store(&self) -> &HeartStore {
        &self.heart_store
    }
    pub fn execute(&self, name: &str, arguments: Value, cancel: &Cancellation) -> Result<Value> {
        cancel.check()?;
        fn parse<T: serde::de::DeserializeOwned>(arguments: Value) -> Result<T> {
            serde_json::from_value(arguments).map_err(|_| ToolError::invalid())
        }
        match name {
            "create_twin_from_mesh" => self.create(parse(arguments)?, cancel).map(|v| json!(v)),
            "apply_intervention" => self.apply(parse(arguments)?).map(|v| json!(v)),
            "configure_twin" => {
                bounded_json(
                    &arguments,
                    self.options.input_bytes.min(SYNTHETIC_MAX_INPUT_BYTES),
                    "configuration input bytes",
                )?;
                let input: ConfigureTwin = parse(arguments)?;
                let bytes =
                    serde_json::to_vec(&input.configuration).map_err(|_| ToolError::invalid())?;
                let config = hemo_service::configuration::parse(&bytes)?;
                let generation =
                    self.registry
                        .reconfigure_with(input.twin_id, self.owner, |twin| {
                            hemo_service::configuration::check_limits(
                                twin.configuration(),
                                &config,
                            )?;
                            hemo_service::configuration::check_anatomy(
                                twin.active_revision(),
                                input.expected_anatomy_sha256.as_deref(),
                            )?;
                            Ok(config)
                        })?;
                Ok(json!(hemo_service::configuration::ConfigurationApplied {
                    generation
                }))
            }
            "run_simulation" => self.run(parse(arguments)?, cancel).map(|v| json!(v)),
            "query_clinical_metrics" => self.metrics(parse(arguments)?).map(|v| json!(v)),
            "export_visualization_payload" => self.export(parse(arguments)?).map(|v| json!(v)),
            "compare_synthetic_circuits" => self.compare_synthetic(arguments, cancel),
            "analyze_synthetic_circuit_sensitivity" => {
                self.sensitivity_synthetic(arguments, cancel)
            }
            "compare_synthetic_circuit_actions" => self.action_synthetic(arguments, cancel, false),
            "analyze_synthetic_circuit_actions" => self.action_synthetic(arguments, cancel, true),
            "start_repair_comparison" => {
                if arguments.get("policy_ack").and_then(Value::as_str)
                    != Some(policy::COMPARISON_POLICY_VERSION)
                {
                    return Err(ToolError {
                        code: "comparison_policy_ack_required",
                        message: policy::COMPARISON_DISCLOSURE,
                    });
                }
                bounded_json(
                    &arguments,
                    self.options.input_bytes.min(SYNTHETIC_MAX_INPUT_BYTES),
                    "comparison input bytes",
                )?;
                self.start_comparison(parse(arguments)?, cancel)
                    .map(|v| json!(v))
            }
            "get_repair_comparison_status" => {
                let input: ComparisonSession = parse(arguments)?;
                let status = self.registry.comparison_status(input.twin_id, self.owner)?;
                if !self.registry.comparisons_enabled() {
                    return Err(SessionError::ComparisonsUnavailable.into());
                }
                Ok(json!(ComparisonState::from(status)))
            }
            "cancel_repair_comparison" => {
                let input: ComparisonJob = parse(arguments)?;
                Ok(json!(ComparisonCancelData {
                    cancel_requested: self.registry.cancel_comparison_for_job(
                        input.twin_id,
                        self.owner,
                        input.job_id
                    )?
                }))
            }
            "retry_repair_comparison" => {
                let input: ComparisonPair = parse(arguments)?;
                Ok(json!(ComparisonState::from(
                    self.registry.retry_comparison_for_pair(
                        input.twin_id,
                        self.owner,
                        input.pair_id
                    )?
                )))
            }
            "get_repair_comparison_result" => {
                let input: ComparisonPageQuery = parse(arguments)?;
                self.comparison_result(input)
            }
            "get_repair_comparison_frame" => {
                let input: ComparisonFrameQuery = parse(arguments)?;
                self.comparison_frame(input)
            }
            "release_repair_comparison_result" => {
                let input: ComparisonPair = parse(arguments)?;
                self.registry
                    .release_comparison(input.twin_id, self.owner, input.pair_id)?;
                Ok(json!(ComparisonState::Idle))
            }
            "start_sensitivity_study" => {
                if arguments.get("policy_ack").and_then(Value::as_str)
                    != Some(policy::STUDY_POLICY_VERSION)
                {
                    return Err(ToolError {
                        code: "study_policy_ack_required",
                        message: policy::STUDY_DISCLOSURE,
                    });
                }
                if !self.registry.studies_enabled() {
                    return Err(SessionError::StudiesUnavailable.into());
                }
                bounded_json(
                    &arguments,
                    self.options.input_bytes.min(SYNTHETIC_MAX_INPUT_BYTES),
                    "study input bytes",
                )?;
                self.start_study(parse(arguments)?, cancel)
                    .map(|v| json!(v))
            }
            "get_sensitivity_study_status" => {
                let input: ComparisonSession = parse(arguments)?;
                let status = self.registry.study_status(input.twin_id, self.owner)?;
                if !self.registry.studies_enabled() {
                    return Err(SessionError::StudiesUnavailable.into());
                }
                Ok(json!(StudyState::from(status)))
            }
            "cancel_sensitivity_study" => {
                let input: ComparisonJob = parse(arguments)?;
                Ok(json!(ComparisonCancelData {
                    cancel_requested: self.registry.cancel_study_for_job(
                        input.twin_id,
                        self.owner,
                        input.job_id
                    )?
                }))
            }
            "retry_sensitivity_study" => {
                let input: StudyId = parse(arguments)?;
                Ok(json!(StudyState::from(self.registry.retry_study_for(
                    input.twin_id,
                    self.owner,
                    input.study_id
                )?)))
            }
            "get_sensitivity_study_result" => {
                let input: StudyPageQuery = parse(arguments)?;
                self.study_result(input)
            }
            "analyze_sensitivity_study_uncertainty" => {
                bounded_json(
                    &arguments,
                    self.options.input_bytes.min(SYNTHETIC_MAX_INPUT_BYTES),
                    "study uncertainty input bytes",
                )?;
                let input: StudyUncertaintyQuery = parse(arguments)?;
                if !(1..=8).contains(&input.probabilities.len())
                    || !(1..=100).contains(&input.limit)
                {
                    return Err(ToolError::invalid());
                }
                let (result, receipt) =
                    self.registry
                        .read_study(input.twin_id, self.owner, input.study_id)?;
                let page = StudyUncertaintyPage::new(
                    &result,
                    &receipt,
                    &input.probabilities,
                    input.offset,
                    input.limit,
                )?;
                let value = serde_json::to_value(page).map_err(|_| ToolError {
                    code: "internal",
                    message: "operation failed",
                })?;
                bounded_json(
                    &value,
                    self.options.export_bytes,
                    "study uncertainty output bytes",
                )?;
                Ok(value)
            }
            "get_sensitivity_study_scenario" => {
                let input: StudyScenarioQuery = parse(arguments)?;
                self.study_scenario(input)
            }
            "get_sensitivity_study_configuration" => {
                let input: StudyConfigurationQuery = parse(arguments)?;
                let (result, receipt) =
                    self.registry
                        .read_study(input.twin_id, self.owner, input.study_id)?;
                if input.scenario_index >= result.scenarios.len() {
                    return Err(ToolError::invalid());
                }
                let record = hemo_service::study::StudyConfiguration::new(
                    &result,
                    &receipt,
                    input.scenario_index,
                )?;
                let value = serde_json::to_value(record).map_err(|_| ToolError {
                    code: "internal",
                    message: "operation failed",
                })?;
                bounded_json(
                    &value,
                    self.options.export_bytes,
                    "study configuration output bytes",
                )?;
                Ok(value)
            }
            "get_sensitivity_study_frame" => {
                let input: StudyFrameQuery = parse(arguments)?;
                self.study_frame(input)
            }
            "release_sensitivity_study_result" => {
                let input: StudyId = parse(arguments)?;
                self.registry
                    .release_study(input.twin_id, self.owner, input.study_id)?;
                Ok(json!(StudyState::Idle))
            }
            "destroy_twin" => {
                let input: Destroy = parse(arguments)?;
                let status =
                    self.registry
                        .close(input.twin_id, self.owner, CloseReason::Explicit)?;
                Ok(json!(session_info(status, self.clock.now())))
            }
            "check_corrected_simulation_readiness" => {
                crate::corrected::check(&self.heart_store, parse(arguments)?).map(|v| json!(v))
            }
            "start_dicom_ingest" => self
                .dicom_jobs
                .ingest(&self.heart_store, parse(arguments)?)
                .map(|v| json!(v)),
            "start_dicom_reconstruction" => self
                .dicom_jobs
                .reconstruct(&self.heart_store, parse(arguments)?)
                .map(|v| json!(v)),
            "inspect_dicom_job" => self
                .dicom_jobs
                .inspect(&self.heart_store, parse(arguments)?)
                .map(|v| json!(v)),
            "cancel_dicom_job" => self
                .dicom_jobs
                .cancel(&self.heart_store, parse(arguments)?)
                .map(|v| json!(v)),
            "export_dicom_preview" => self
                .dicom_jobs
                .export(&self.heart_store, parse(arguments)?)
                .map(|v| json!(v)),
            "import_heart_model" => self
                .import_heart_model(parse(arguments)?, cancel)
                .map(|v| json!(v)),
            "inspect_heart_model" => self
                .inspect_heart_model(parse(arguments)?)
                .map(|v| json!(v)),
            "check_meshing_readiness" => self
                .check_heart_meshing_readiness(parse(arguments)?)
                .map(|v| json!(v)),
            "export_heart_model" => self.export_heart_model(parse(arguments)?).map(|v| json!(v)),
            "mesh_heart_volume" => self
                .mesh_heart_volume(parse(arguments)?, cancel)
                .map(|v| json!(v)),
            "generate_cardiac_fibers" => self
                .generate_cardiac_fibers(parse(arguments)?, cancel)
                .map(|v| json!(v)),
            "run_mechanics_simulation" => self
                .run_mechanics_simulation(parse(arguments)?, cancel)
                .map(|v| json!(v)),
            "export_simulation_frame_glb" => self
                .export_simulation_frame_glb(parse(arguments)?)
                .map(|v| json!(v)),
            _ => Err(ToolError {
                code: "unknown_tool",
                message: "unknown tool",
            }),
        }
    }
    fn start_comparison(
        &self,
        input: StartRepairComparison,
        cancel: &Cancellation,
    ) -> Result<ComparisonState> {
        if input.interventions.len() > 64 {
            return Err(ToolError::invalid());
        }
        let actions = input
            .interventions
            .into_iter()
            .map(InterventionInput::convert)
            .collect::<hemo_core::Result<Vec<_>>>()?;
        let engine = InterventionEngine::new(
            &CpuDeformer,
            &VoronoiCenterlines,
            RevisionOptions {
                centerlines: self.options.centerlines,
                ..Default::default()
            },
        )?;
        cancel.check()?;
        let job = self.registry.prepare_comparison(
            input.twin_id,
            self.owner,
            &engine,
            &actions,
            &input.policy_ack,
        )?;
        cancel.attach_comparison(job.cancellation_handle())?;
        let completion = job.execute(SimulationRequest {
            duration: Time::new::<second>(input.duration_seconds),
            sample_interval: Time::new::<second>(input.sample_interval_seconds),
        });
        Ok(self.registry.commit_comparison(completion)?.into())
    }
    fn start_study(
        &self,
        input: StartSensitivityStudy,
        cancel: &Cancellation,
    ) -> Result<StudyState> {
        if input.interventions.len() > 64 || !(1..=8).contains(&input.scenarios.len()) {
            return Err(ToolError::invalid());
        }
        hemo_core::error::positive(
            input.duration_seconds,
            "simulation duration must be positive",
        )?;
        hemo_core::error::positive(
            input.sample_interval_seconds,
            "simulation sampling interval must be positive",
        )?;
        let actions = input
            .interventions
            .into_iter()
            .map(InterventionInput::convert)
            .collect::<hemo_core::Result<Vec<_>>>()?;
        let engine = InterventionEngine::new(
            &CpuDeformer,
            &VoronoiCenterlines,
            RevisionOptions {
                centerlines: self.options.centerlines,
                ..Default::default()
            },
        )?;
        cancel.check()?;
        let job = self.registry.prepare_study_mapped(
            input.twin_id,
            self.owner,
            &engine,
            &actions,
            |twin| Ok(build_scenarios(input.scenarios, twin.configuration())?),
            &input.policy_ack,
        )?;
        cancel.attach_study(job.cancellation_handle())?;
        let completion = job.execute(SimulationRequest {
            duration: Time::new::<second>(input.duration_seconds),
            sample_interval: Time::new::<second>(input.sample_interval_seconds),
        });
        Ok(self.registry.commit_study(completion)?.into())
    }
    fn study_result(&self, input: StudyPageQuery) -> Result<Value> {
        if !(1..=100).contains(&input.limit) {
            return Err(ToolError::invalid());
        }
        let (result, receipt) =
            self.registry
                .read_study(input.twin_id, self.owner, input.study_id)?;
        if input.offset > result.terminal_ranges.len() {
            return Err(ToolError::invalid());
        }
        let page = StudyPage::new(&result, &receipt, input.offset, input.limit)
            .ok_or_else(|| ToolError::from(Error::Numerical("invalid study receipt")))?;
        let value = serde_json::to_value(page).map_err(|_| ToolError {
            code: "internal",
            message: "operation failed",
        })?;
        bounded_json(&value, self.options.export_bytes, "study output bytes")?;
        Ok(value)
    }
    fn study_scenario(&self, input: StudyScenarioQuery) -> Result<Value> {
        if !(1..=100).contains(&input.limit) {
            return Err(ToolError::invalid());
        }
        let (result, receipt) =
            self.registry
                .read_study(input.twin_id, self.owner, input.study_id)?;
        let page = StudyScenarioPage::new(
            &result,
            &receipt,
            input.scenario_index,
            input.offset,
            input.limit,
        )
        .map_err(study_page_error)?;
        let value = serde_json::to_value(page).map_err(|_| ToolError {
            code: "internal",
            message: "operation failed",
        })?;
        bounded_json(
            &value,
            self.options.export_bytes,
            "study scenario output bytes",
        )?;
        Ok(value)
    }
    fn study_frame(&self, input: StudyFrameQuery) -> Result<Value> {
        if !(1..=100).contains(&input.limit) {
            return Err(ToolError::invalid());
        }
        let (result, receipt) =
            self.registry
                .read_study(input.twin_id, self.owner, input.study_id)?;
        let page = StudyFramePage::new(
            &result,
            &receipt,
            input.scenario_index,
            input.scenario,
            input.frame_index,
            input.section,
            input.offset,
            input.limit,
        )
        .map_err(study_page_error)?;
        let value = serde_json::to_value(page).map_err(|_| ToolError {
            code: "internal",
            message: "operation failed",
        })?;
        bounded_json(
            &value,
            self.options.export_bytes,
            "study frame output bytes",
        )?;
        Ok(value)
    }
    fn comparison_result(&self, input: ComparisonPageQuery) -> Result<Value> {
        if !(1..=100).contains(&input.limit) {
            return Err(ToolError::invalid());
        }
        let (result, receipt) =
            self.registry
                .read_comparison(input.twin_id, self.owner, input.pair_id)?;
        let page = ComparisonPage::new(&result, &receipt, input.offset, input.limit)
            .ok_or_else(ToolError::invalid)?;
        let value = serde_json::to_value(page).map_err(|_| ToolError {
            code: "internal",
            message: "operation failed",
        })?;
        bounded_json(&value, self.options.export_bytes, "comparison output bytes")?;
        Ok(value)
    }
    fn comparison_frame(&self, input: ComparisonFrameQuery) -> Result<Value> {
        if !(1..=100).contains(&input.limit) {
            return Err(ToolError::invalid());
        }
        let (result, receipt) =
            self.registry
                .read_comparison(input.twin_id, self.owner, input.pair_id)?;
        let page = ComparisonFramePage::new(
            &result,
            &receipt,
            input.scenario,
            input.frame_index,
            input.section,
            input.offset,
            input.limit,
        )
        .map_err(|error| match error {
            FramePageError::CircuitShape => {
                ToolError::from(Error::Numerical("invalid circuit frame shape"))
            }
            _ => ToolError::invalid(),
        })?;
        let value = serde_json::to_value(page).map_err(|_| ToolError {
            code: "internal",
            message: "operation failed",
        })?;
        bounded_json(
            &value,
            self.options.export_bytes,
            "comparison frame output bytes",
        )?;
        Ok(value)
    }
    fn compare_synthetic(&self, arguments: Value, cancel: &Cancellation) -> Result<Value> {
        bounded_json(
            &arguments,
            self.options.input_bytes.min(SYNTHETIC_MAX_INPUT_BYTES),
            "synthetic comparison input bytes",
        )?;
        let manifest: hemo_research::Manifest =
            serde_json::from_value(arguments).map_err(|_| ToolError::invalid())?;
        let data = hemo_research::execute_service(&manifest)?;
        cancel.check()?;
        bounded_json(
            &data,
            self.options
                .export_bytes
                .min(hemo_research::SERVICE_MAX_RESPONSE_BYTES),
            "synthetic comparison output bytes",
        )?;
        Ok(data)
    }
    fn sensitivity_synthetic(&self, arguments: Value, cancel: &Cancellation) -> Result<Value> {
        bounded_json(
            &arguments,
            self.options.input_bytes.min(SYNTHETIC_MAX_INPUT_BYTES),
            "synthetic sensitivity input bytes",
        )?;
        let request: hemo_research::ServiceSensitivityRequest =
            serde_json::from_value(arguments).map_err(|_| ToolError::invalid())?;
        let data = hemo_research::execute_service_sensitivity(&request)?;
        cancel.check()?;
        bounded_json(
            &data,
            self.options
                .export_bytes
                .min(hemo_research::SERVICE_MAX_RESPONSE_BYTES),
            "synthetic sensitivity output bytes",
        )?;
        Ok(data)
    }
    fn action_synthetic(
        &self,
        arguments: Value,
        cancel: &Cancellation,
        analyze: bool,
    ) -> Result<Value> {
        bounded_json(
            &arguments,
            self.options.input_bytes.min(SYNTHETIC_MAX_INPUT_BYTES),
            "synthetic action input bytes",
        )?;
        let data = if analyze {
            let request: hemo_research::ServiceActionSensitivityRequest =
                serde_json::from_value(arguments).map_err(|_| ToolError::invalid())?;
            hemo_research::execute_action_service_sensitivity(&request)?
        } else {
            let manifest: hemo_research::ActionManifest =
                serde_json::from_value(arguments).map_err(|_| ToolError::invalid())?;
            hemo_research::execute_action_service(&manifest)?
        };
        cancel.check()?;
        bounded_json(
            &data,
            self.options
                .export_bytes
                .min(hemo_research::SERVICE_MAX_RESPONSE_BYTES),
            "synthetic action output bytes",
        )?;
        Ok(data)
    }
    fn create(&self, mut input: Create, cancel: &Cancellation) -> Result<CreatedTwin> {
        let encoded = Zeroizing::new(std::mem::take(&mut input.mesh_base64));
        if input.policy_ack != policy::POLICY_VERSION {
            return Err(ToolError {
                code: "policy_ack_required",
                message: policy::DISCLOSURE,
            });
        }
        if encoded.len() > self.options.input_bytes
            || input
                .inflow_csv
                .as_ref()
                .is_some_and(|s| s.len() > self.options.signal_bytes)
        {
            return Err(Error::ResourceLimit("MCP input bytes").into());
        }
        let mesh = Zeroizing::new(
            STANDARD
                .decode(encoded.as_bytes())
                .map_err(|_| ToolError::invalid())?,
        );
        let clinical=Zeroizing::new(serde_json::to_vec(&json!({"systolic_bp_mmhg":input.systolic_bp_mmhg,"diastolic_bp_mmhg":input.diastolic_bp_mmhg,"heart_rate_bpm":input.heart_rate_bpm,"cardiac_output_l_min":input.cardiac_output_l_min,"cardiac_output_origin":input.cardiac_output_origin})).map_err(|_|ToolError::invalid())?);
        let signal = input.inflow_csv.map(Zeroizing::new);
        let options = CreateOptions {
            mesh_format: input.mesh_format,
            geometry_units: input.geometry_units,
            inlet_boundary: input.inlet_boundary,
            data_origin: input.data_origin,
            wall: input.wall,
            inflow: input.inflow,
            venous_pressure_mmhg: input.venous_pressure_mmhg,
            proximal_resistance_fraction: input.proximal_resistance_fraction,
        };
        let (twin, context) = hemo_service::inputs::create(
            options,
            &mesh,
            &clinical,
            signal.as_ref().map(|s| s.as_bytes()),
            Limits {
                input_bytes: self.options.input_bytes,
                ..Default::default()
            },
            self.options.centerlines,
            self.options.twins,
        )?;
        cancel.check()?;
        let info = twin_info(&twin);
        self.registry.insert(self.owner, twin, context)?;
        Ok(CreatedTwin {
            twin: info,
            policy: policy::current_policy(),
            lease_seconds: self.registry.idle_ttl().as_secs_f64(),
        })
    }
    fn apply(&self, input: Apply) -> Result<RevisionInfo> {
        let id = input.twin_id();
        let engine = InterventionEngine::new(
            &CpuDeformer,
            &VoronoiCenterlines,
            RevisionOptions {
                centerlines: self.options.centerlines,
                ..Default::default()
            },
        )?;
        let revision = self
            .registry
            .intervene_with(id, self.owner, &engine, |twin| {
                Ok(vec![intervention(input, twin)?])
            })?;
        Ok(RevisionInfo {
            twin_id: id,
            revision_id: revision.as_uuid(),
        })
    }
    fn run(&self, input: Run, cancel: &Cancellation) -> Result<RunData> {
        if input.compute_3d_fields {
            return Err(ToolError::unsupported(
                "trained 3D inference is unavailable; explicitly request compute_3d_fields=false for the configured 1D/RCR or closed 0D/1D model",
            ));
        }
        if !(1..=100).contains(&input.cardiac_cycles) {
            return Err(ToolError::invalid());
        }
        let period = self
            .registry
            .read_with_context(input.twin_id, self.owner, |_, context| {
                context.cuff.period().value
            })?;
        let job = self
            .registry
            .prepare_simulation(input.twin_id, self.owner)?;
        cancel.attach(job.cancellation_handle())?;
        let completed = job.execute(SimulationRequest {
            duration: Time::new::<second>(period * input.cardiac_cycles as f64),
            sample_interval: Time::new::<second>(input.sample_interval_seconds),
        });
        let result = self.registry.commit_simulation(completed)?;
        Ok(RunData {
            run: run_info(&result),
            cardiac_cycles: input.cardiac_cycles,
            cycle_period_seconds: period,
            three_dimensional_fields: false,
        })
    }
    fn metrics(&self, input: Metrics) -> Result<MetricsData> {
        if input.metric_types.is_empty() || input.metric_types.len() > 4 {
            return Err(ToolError::invalid());
        }
        if input
            .metric_types
            .iter()
            .any(|m| *m != Metric::PressureDrop)
        {
            return Err(ToolError::unsupported(
                "FFR/hyperemia and 3D WSS metrics are unavailable; only whole-branch mean pressure_drop is implemented",
            ));
        }
        if input.metric_types.len() != 1 {
            return Err(ToolError::invalid());
        }
        let targets = input
            .target_locations
            .map(|locations| {
                if locations.is_empty() || locations.len() > 256 {
                    return Err(ToolError::invalid());
                }
                let mut ids = std::collections::BTreeSet::new();
                for location in locations {
                    let Some(value) = location.strip_prefix("branch:") else {
                        return Err(ToolError::unsupported(
                            "anatomical labels are not mapped; use branch:<numeric ID>",
                        ));
                    };
                    let id = value.parse::<u32>().map_err(|_| ToolError::invalid())?;
                    if !ids.insert(id) {
                        return Err(ToolError::invalid());
                    }
                }
                Ok(ids)
            })
            .transpose()?;
        let result = self
            .registry
            .read(input.twin_id, self.owner, |t| t.latest_result().cloned())?
            .ok_or(ToolError {
                code: "no_result",
                message: "no committed simulation",
            })?;
        if input.run_id.is_some_and(|id| id != result.run_id) {
            return Err(ToolError {
                code: "run_changed",
                message: "committed run changed",
            });
        }
        let first = result.frames.first().ok_or(ToolError::invalid())?;
        let duration = result
            .frames
            .last()
            .ok_or(ToolError::invalid())?
            .time_seconds
            - first.time_seconds;
        if !duration.is_finite() || duration <= 0.0 {
            return Err(ToolError::invalid());
        }
        let mut sums = std::collections::BTreeMap::new();
        for branch in &first.branches {
            if targets
                .as_ref()
                .is_none_or(|t| t.contains(&branch.branch_id))
            {
                sums.insert(branch.branch_id, 0.0);
            }
        }
        if targets.as_ref().is_some_and(|t| t.len() != sums.len()) {
            return Err(ToolError {
                code: "not_found",
                message: "branch not found in committed run",
            });
        }
        for frames in result.frames.windows(2) {
            let dt = frames[1].time_seconds - frames[0].time_seconds;
            if !dt.is_finite()
                || dt <= 0.0
                || frames
                    .iter()
                    .any(|f| f.branches.len() != first.branches.len())
            {
                return Err(Error::Numerical("invalid committed frame spacing/shape").into());
            }
            for (a, b) in frames[0].branches.iter().zip(&frames[1].branches) {
                if a.branch_id != b.branch_id {
                    return Err(Error::Numerical("invalid committed branch order").into());
                }
                if let Some(sum) = sums.get_mut(&a.branch_id) {
                    *sum += 0.5
                        * dt
                        * (a.inlet_pressure.value - a.outlet_pressure.value
                            + b.inlet_pressure.value
                            - b.outlet_pressure.value);
                }
            }
        }
        if sums.values().any(|sum| !(sum / duration).is_finite()) {
            return Err(Error::Numerical("pressure integration overflow").into());
        }
        let drops = sums
            .into_iter()
            .map(|(id, sum)| {
                let pressure = sum / duration;
                PressureDrop {
                    branch_id: id,
                    mean_pressure_drop_pa: pressure,
                    mean_pressure_drop_mmhg: pressure / hemo_core::PA_PER_MMHG,
                }
            })
            .collect();
        Ok(MetricsData {
            run: run_info(&result),
            start_time_seconds: first.time_seconds,
            duration_seconds: duration,
            samples: result.frames.len(),
            location_semantics: "whole branch inlet minus outlet; trapezoidal time mean over the committed run",
            pressure_drop: drops,
            clinical_validation: false,
        })
    }
    fn export(&self, input: Export) -> Result<ExportData> {
        if !input.include_fields.is_empty() {
            return Err(ToolError::unsupported(
                "simulated 3D scalar fields are unavailable; omit include_fields for actual geometry",
            ));
        }
        let anatomy = self
            .registry
            .read(input.twin_id, self.owner, |t| t.active_revision().clone())?;
        let payload = BufferVisualizationExporter.export(
            anatomy.surface().mesh(),
            &VertexFields::default(),
            ExportOptions {
                format: match input.output_format {
                    Format::Gltf => ExportFormat::Gltf,
                    Format::Glb => ExportFormat::Glb,
                    Format::Vtp => ExportFormat::Vtp,
                },
                compression: if input.gzip {
                    Compression::Gzip
                } else {
                    Compression::None
                },
                maximum_bytes: self.options.export_bytes,
            },
        )?;
        Ok(ExportData {
            twin_id: input.twin_id,
            revision_id: anatomy.id().as_uuid(),
            media_type: payload.media_type.into(),
            content_encoding: payload.content_encoding.map(str::to_owned),
            bytes: payload.bytes.len(),
            sha256: format!("{:x}", Sha256::digest(&payload.bytes)),
            payload_base64: STANDARD.encode(&payload.bytes),
            included_fields: vec![],
        })
    }
    pub fn status(&self, id: Uuid) -> Result<StatusInfo> {
        let (status, twin) = self.registry.read_status(id, self.owner, twin_info)?;
        Ok(StatusInfo {
            session: session_info(status, self.clock.now()),
            twin,
        })
    }
    fn import_heart_model(
        &self,
        input: ImportHeartModel,
        cancel: &Cancellation,
    ) -> Result<hemo_geom::heart::HeartValidationReport> {
        cancel.check()?;
        if input.path.is_empty() {
            return Err(ToolError::invalid());
        }
        let path = Path::new(&input.path);
        let format = match input.format {
            Some(fmt) => fmt,
            None => match path
                .extension()
                .and_then(|e| e.to_str())
                .map(str::to_ascii_lowercase)
                .as_deref()
            {
                Some("glb") => HeartModelFormat::Glb,
                Some("gltf") => HeartModelFormat::Gltf,
                Some("obj") => HeartModelFormat::Obj,
                _ => return Err(ToolError::invalid()),
            },
        };
        let limits = Limits {
            input_bytes: Limits::default().input_bytes.min(self.options.input_bytes),
            ..Limits::default()
        };
        let bytes = read_bounded_regular_file(path, limits.input_bytes)?;
        cancel.check()?;
        let mesh = match format {
            HeartModelFormat::Glb | HeartModelFormat::Gltf => import_tagged_glb(&bytes, &limits)?,
            HeartModelFormat::Obj => {
                let up_axis = match input.obj_up_axis.unwrap_or_default() {
                    HeartObjUpAxis::ZUp => ObjUpAxis::ZUp,
                    HeartObjUpAxis::YUp => ObjUpAxis::YUp,
                };
                parse_tagged_obj(&bytes, &limits, up_axis)?
            }
        };
        cancel.check()?;
        let report = validate_heart_model(&mesh);
        if report.status == ValidationStatus::Valid {
            let glb_bytes = export_tagged_glb(&mesh, Some(&report.model_id), None)?;
            self.heart_store.persist_model(&mesh, &report, &glb_bytes)
        } else {
            Ok(report)
        }
    }
    fn inspect_heart_model(
        &self,
        input: HeartModelId,
    ) -> Result<hemo_geom::heart::HeartValidationReport> {
        let _ = parse_sha256_id(&input.model_id)?;
        self.heart_store.load_model_manifest(&input.model_id)
    }
    fn check_heart_meshing_readiness(
        &self,
        input: HeartModelId,
    ) -> Result<hemo_geom::heart::MeshingReadinessReport> {
        let _ = parse_sha256_id(&input.model_id)?;
        let mesh = self.heart_store.load_model_mesh(&input.model_id)?;
        Ok(check_meshing_readiness(&mesh))
    }
    fn export_heart_model(&self, input: ExportHeartModel) -> Result<ExportHeartModelResult> {
        let _ = parse_sha256_id(&input.model_id)?;
        if input.path.is_empty() {
            return Err(ToolError::invalid());
        }
        let mesh = self.heart_store.load_model_mesh(&input.model_id)?;
        let glb_bytes = export_tagged_glb(&mesh, Some(&input.model_id), None)?;
        let sha256 = sha256_prefixed(&glb_bytes);
        let mut material_slots: Vec<String> = CardiacSurfaceTag::ALL_TAGS
            .iter()
            .filter(|tag| mesh.face_tags().contains(&Some(**tag)))
            .map(|tag| tag.as_str().to_string())
            .collect();
        if mesh.face_tags().iter().any(Option::is_none) {
            material_slots.push("untagged".to_string());
        }
        write_atomic_regular_file(Path::new(&input.path), &glb_bytes)?;
        Ok(ExportHeartModelResult {
            model_id: input.model_id,
            path: input.path,
            bytes: glb_bytes.len(),
            sha256,
            material_slots,
            coordinate_frame: "glTF 2.0 Y-up metres",
            research_only: true,
            clinical_validation: false,
        })
    }
    fn mesh_heart_volume(
        &self,
        input: MeshHeartVolume,
        cancel: &Cancellation,
    ) -> Result<MeshHeartVolumeResult> {
        let _ = parse_sha256_id(&input.model_id)?;
        let max_radius_edge_ratio = input.max_radius_edge_ratio.unwrap_or(1.4);
        let min_dihedral_deg = input.min_dihedral_deg.unwrap_or(5.0);
        if !max_radius_edge_ratio.is_finite()
            || !(1.0..=10.0).contains(&max_radius_edge_ratio)
            || !min_dihedral_deg.is_finite()
            || !(0.1..=45.0).contains(&min_dihedral_deg)
        {
            return Err(ToolError::invalid());
        }
        let mesh = self.heart_store.load_model_mesh(&input.model_id)?;
        let readiness = check_meshing_readiness(&mesh);
        if !readiness.ready {
            return Err(ToolError {
                code: "not_ready_for_meshing",
                message: "heart model failed pre-TetGen meshing readiness checks",
            });
        }
        let config = TetgenConfig::from_env()?;
        cancel.check()?;
        let staging = self.heart_store.create_volume_staging_dir()?;
        let output = match mesh_heart_surface(
            &mesh,
            TetgenMeshingParams {
                max_radius_edge_ratio,
                min_dihedral_deg,
            },
            &staging,
            &config,
        ) {
            Ok(out) => out,
            Err(err) => {
                let _ = std::fs::remove_dir_all(&staging);
                return Err(err.into());
            }
        };
        let node_count = output.node_count;
        let cell_count = output.cell_count;
        let boundary_faces = output.boundary_tags.len();
        let tetgen_sha256 = output.tetgen_sha256.clone();
        let volume_id = self.heart_store.persist_meshed_volume(staging, &output)?;
        Ok(MeshHeartVolumeResult {
            model_id: input.model_id,
            volume_id,
            node_count,
            cell_count,
            boundary_faces,
            max_radius_edge_ratio,
            min_dihedral_deg,
            tetgen_sha256,
            research_only: true,
            clinical_validation: false,
        })
    }
    fn generate_cardiac_fibers(
        &self,
        input: GenerateCardiacFibers,
        cancel: &Cancellation,
    ) -> Result<GenerateCardiacFibersResult> {
        let _ = parse_sha256_id(&input.volume_id)?;
        let mut config = FiberConfig::default();
        if let Some(v) = input.alpha_endo_deg {
            config.alpha_endo_deg = v;
        }
        if let Some(v) = input.alpha_epi_deg {
            config.alpha_epi_deg = v;
        }
        if let Some(v) = input.beta_endo_deg {
            config.beta_endo_deg = v;
        }
        if let Some(v) = input.beta_epi_deg {
            config.beta_epi_deg = v;
        }
        config.validate()?;

        let vol = self.heart_store.load_volume(&input.volume_id)?;
        let vtu_limits = VtuLimits {
            input_bytes: Limits::default().input_bytes.min(self.options.input_bytes),
            ..VtuLimits::default()
        };
        let decoded = read_tetrahedral(&vol.mesh_vtu_bytes, &[], vtu_limits, || {
            cancel.is_cancelled()
        })?;
        let imported = decoded.into_si(1.0, VolumeLimits::default(), || cancel.is_cancelled())?;
        let mesh = imported.mesh;
        let boundary = TaggedBoundaryFaces::new(
            vol.boundary_tags
                .into_iter()
                .map(|bt| TaggedBoundaryFace {
                    vertices: bt.vertices,
                    tag: bt.tag,
                })
                .collect(),
        );
        let fibers = generate_fibers(&mesh, &boundary, &config)?;
        cancel.check()?;
        let vtu_bytes = write_vtu_with_fibers(&mesh, &fibers)?;
        let fibers_sha256 = sha256_prefixed(&vtu_bytes);
        let cell_count = mesh.cells().len();
        let receipt = json!({
            "schema": "heart-cardiac-fibers-v1",
            "volume_id": input.volume_id,
            "cell_count": cell_count,
            "fallback_cells": fibers.fallback_cells,
            "max_unit_norm_error": fibers.max_unit_norm_error,
            "fibers_sha256": fibers_sha256,
            "alpha_endo_deg": config.alpha_endo_deg,
            "alpha_epi_deg": config.alpha_epi_deg,
            "beta_endo_deg": config.beta_endo_deg,
            "beta_epi_deg": config.beta_epi_deg,
            "research_only": true,
            "clinical_validation": false,
        });
        self.heart_store
            .persist_fibers(&input.volume_id, &vtu_bytes, &receipt)?;
        Ok(GenerateCardiacFibersResult {
            volume_id: input.volume_id,
            cell_count,
            fallback_cells: fibers.fallback_cells,
            max_unit_norm_error: fibers.max_unit_norm_error,
            fibers_sha256,
            alpha_endo_deg: config.alpha_endo_deg,
            alpha_epi_deg: config.alpha_epi_deg,
            beta_endo_deg: config.beta_endo_deg,
            beta_epi_deg: config.beta_epi_deg,
            research_only: true,
            clinical_validation: false,
        })
    }
    fn run_mechanics_simulation(
        &self,
        input: RunMechanicsSimulation,
        cancel: &Cancellation,
    ) -> Result<RunMechanicsSimulationResult> {
        let _ = parse_sha256_id(&input.volume_id)?;
        if !input.young_modulus_pa.is_finite()
            || !(1.0..=1e12).contains(&input.young_modulus_pa)
            || !input.poisson_ratio.is_finite()
            || !(-0.9..=0.49).contains(&input.poisson_ratio)
        {
            return Err(ToolError::invalid());
        }
        if input.lv_pressure_pa.is_some_and(|p| !p.is_finite())
            || input.rv_pressure_pa.is_some_and(|p| !p.is_finite())
        {
            return Err(ToolError::invalid());
        }

        let vol = self.heart_store.load_volume(&input.volume_id)?;
        let constitutive_model = input.constitutive_model.map(|m| match m {
            HeartConstitutiveModelInput::LinearElastic => HeartConstitutiveModel::LinearElastic,
            HeartConstitutiveModelInput::NeoHookeanSt91 => HeartConstitutiveModel::NeoHookeanSt91,
        });
        let effective_model = constitutive_model.unwrap_or_else(|| {
            if input.lv_pressure_pa.is_some()
                || input.rv_pressure_pa.is_some()
                || input.dynamics.is_some()
                || input.active_fiber_stress.is_some()
            {
                HeartConstitutiveModel::NeoHookeanSt91
            } else {
                HeartConstitutiveModel::LinearElastic
            }
        });

        let dynamics = match input.dynamics {
            Some(d) => {
                if effective_model != HeartConstitutiveModel::NeoHookeanSt91 {
                    return Err(ToolError {
                        code: "invalid_input",
                        message: "transient dynamics requires neo_hookean_st91 constitutive_model",
                    });
                }
                if !d.density_kg_m3.is_finite()
                    || d.density_kg_m3 <= 0.0
                    || !d.time_step_seconds.is_finite()
                    || d.time_step_seconds <= 0.0
                    || d.number_of_steps == 0
                    || d.output_interval_steps == 0
                    || !d.number_of_steps.is_multiple_of(d.output_interval_steps)
                    || !(2..=1024).contains(&(d.number_of_steps / d.output_interval_steps))
                    || !d.pressure_ramp_seconds.is_finite()
                    || d.pressure_ramp_seconds < 0.0
                    || d.nonlinear_relative_tolerance
                        .is_some_and(|t| !t.is_finite() || t <= 0.0)
                {
                    return Err(ToolError::invalid());
                }
                Some(HeartDynamics {
                    density: MassDensity::new::<kilogram_per_cubic_meter>(d.density_kg_m3),
                    time_step: Time::new::<second>(d.time_step_seconds),
                    number_of_steps: d.number_of_steps,
                    output_interval_steps: d.output_interval_steps,
                    pressure_ramp_duration: Time::new::<second>(d.pressure_ramp_seconds),
                    nonlinear_relative_tolerance: d.nonlinear_relative_tolerance,
                })
            }
            None => None,
        };

        let active_fiber_stress = match input.active_fiber_stress {
            Some(a) => {
                if dynamics.is_none() || effective_model != HeartConstitutiveModel::NeoHookeanSt91 {
                    return Err(ToolError {
                        code: "invalid_input",
                        message: "active_fiber_stress requires dynamics and neo_hookean_st91",
                    });
                }
                if !a.peak_second_piola_stress_pa.is_finite()
                    || a.peak_second_piola_stress_pa <= 0.0
                    || a.ramp_seconds.is_some() == a.cycle_period_seconds.is_some()
                    || a.ramp_seconds.is_some_and(|v| !v.is_finite() || v <= 0.0)
                    || a.cycle_period_seconds
                        .is_some_and(|v| !v.is_finite() || v <= 0.0)
                {
                    return Err(ToolError::invalid());
                }
                if vol.mesh_fibers_vtu_bytes.is_none() {
                    return Err(ToolError {
                        code: "invalid_input",
                        message: "active_fiber_stress requires generated cardiac fibers (run generate_cardiac_fibers first)",
                    });
                }
                Some(HeartActiveFiberStress {
                    peak_second_piola_stress: Pressure::new::<pascal>(
                        a.peak_second_piola_stress_pa,
                    ),
                    ramp_duration: a.ramp_seconds.map(Time::new::<second>),
                    cycle_period: a.cycle_period_seconds.map(Time::new::<second>),
                    fiber_array_name: Some("FIB_DIR".to_string()),
                })
            }
            None => None,
        };

        let boundaries = match input.boundaries {
            Some(groups) => {
                if input.lv_pressure_pa.is_some() || input.rv_pressure_pa.is_some() {
                    return Err(ToolError::invalid());
                }
                if groups.is_empty() || groups.len() > 64 {
                    return Err(ToolError::invalid());
                }
                let mut converted = Vec::with_capacity(groups.len());
                for g in groups {
                    let cond = match g.condition {
                        HeartBoundaryConditionInput::ZeroDisplacement { directions } => {
                            HeartBoundaryCondition::ZeroDisplacement { directions }
                        }
                        HeartBoundaryConditionInput::NormalTraction { outward_pa } => {
                            if !outward_pa.is_finite()
                                || effective_model != HeartConstitutiveModel::LinearElastic
                            {
                                return Err(ToolError::invalid());
                            }
                            HeartBoundaryCondition::NormalTraction { outward_pa }
                        }
                        HeartBoundaryConditionInput::FollowerPressure { pressure_pa } => {
                            if !pressure_pa.is_finite()
                                || effective_model != HeartConstitutiveModel::NeoHookeanSt91
                            {
                                return Err(ToolError::invalid());
                            }
                            HeartBoundaryCondition::FollowerPressure { pressure_pa }
                        }
                    };
                    converted.push(HeartBoundaryGroup {
                        tag: g.tag,
                        condition: cond,
                    });
                }
                Some(converted)
            }
            None => None,
        };

        let mesh_vtu_bytes = vol.mesh_fibers_vtu_bytes.unwrap_or(vol.mesh_vtu_bytes);
        let request = HeartMechanicsRequest {
            mesh_vtu_bytes,
            boundary_tags: vol.boundary_tags.clone(),
            young_modulus: Pressure::new::<pascal>(input.young_modulus_pa),
            poisson_ratio: input.poisson_ratio,
            constitutive_model,
            dynamics,
            lv_pressure: input.lv_pressure_pa.map(Pressure::new::<pascal>),
            rv_pressure: input.rv_pressure_pa.map(Pressure::new::<pascal>),
            active_fiber_stress,
            boundaries,
        };

        let config = SvMultiPhysicsConfig::from_env()?;
        cancel.check()?;
        let staging = self.heart_store.create_simulation_staging_dir()?;
        let output = match run_heart_mechanics(&request, &staging, &config) {
            Ok(out) => out,
            Err(err) => {
                let _ = std::fs::remove_dir_all(&staging);
                return Err(err.into());
            }
        };
        let simulation_id = self.heart_store.persist_simulation(
            staging,
            &input.volume_id,
            &vol.boundary_tags,
            &output,
        )?;
        let out_model = match output.constitutive_model {
            HeartConstitutiveModel::LinearElastic => HeartConstitutiveModelInput::LinearElastic,
            HeartConstitutiveModel::NeoHookeanSt91 => HeartConstitutiveModelInput::NeoHookeanSt91,
        };
        Ok(RunMechanicsSimulationResult {
            simulation_id,
            volume_id: input.volume_id,
            constitutive_model: out_model,
            frames: output
                .frames
                .into_iter()
                .map(|f| SimulationFrameSummary {
                    step: f.step,
                    time_seconds: f.time_seconds,
                    vtu_rel_path: f.vtu_rel_path,
                    sha256: f.sha256,
                    bytes: f.bytes,
                    maximum_displacement_m: f.maximum_displacement_m,
                })
                .collect(),
            maximum_displacement_m: output.maximum_displacement_m,
            research_only: true,
            clinical_validation: false,
        })
    }
    fn export_simulation_frame_glb(
        &self,
        input: ExportSimulationFrameGlb,
    ) -> Result<ExportSimulationFrameGlbResult> {
        let _ = parse_sha256_id(&input.simulation_id)?;
        if input.path.is_empty() {
            return Err(ToolError::invalid());
        }
        let loaded = self
            .heart_store
            .load_simulation_frame(&input.simulation_id, input.step)?;
        let limits = Limits {
            input_bytes: Limits::default().input_bytes.min(self.options.input_bytes),
            ..Limits::default()
        };
        let vtu_limits = VtuLimits {
            input_bytes: limits.input_bytes,
            ..VtuLimits::default()
        };
        let decoded = read_tetrahedral(&loaded.ref_mesh_vtu_bytes, &[], vtu_limits, || false)?;
        let ref_mesh = decoded
            .into_si(1.0, VolumeLimits::default(), || false)?
            .mesh;
        let boundary = TaggedBoundaryMap::new(
            loaded
                .boundary_tags
                .into_iter()
                .map(|bt| TaggedBoundaryFace {
                    vertices: bt.vertices,
                    tag: bt.tag,
                })
                .collect(),
        )?;
        let exported = export_reference_vtu_frame_to_glb(
            &ref_mesh,
            &boundary,
            &loaded.result_vtu_bytes,
            &limits,
        )?;
        write_atomic_regular_file(Path::new(&input.path), &exported.glb_bytes)?;
        Ok(ExportSimulationFrameGlbResult {
            simulation_id: input.simulation_id,
            step: loaded.step,
            time_seconds: exported.time_value_s,
            maximum_displacement_m: exported.maximum_displacement_m,
            path: input.path,
            bytes: exported.glb_bytes.len(),
            sha256: exported.sha256,
            coordinate_frame: exported.coordinate_frame,
            vertex_count: exported.vertex_count,
            triangle_count: exported.triangle_count,
            research_only: true,
            clinical_validation: false,
        })
    }
}
fn intervention(input: Apply, twin: &DigitalTwin) -> std::result::Result<Intervention, TwinError> {
    let mm = |value| Length::new::<meter>(value * 0.001);
    Ok(match input {
        Apply::Stent { parameters: p, .. } => {
            let interval = BranchInterval::new(p.centerline_branch_id, p.start_s, p.end_s)?;
            let wall = if let Some(wall) = p.effective_wall {
                if p.stiffness_multiplier.is_some() {
                    return Err(Error::InvalidInput(
                        "choose effective_wall or stiffness_multiplier",
                    )
                    .into());
                }
                wall.convert()?
            } else {
                let anatomy = twin.active_revision();
                let mut points = vec![p.start_s, p.end_s];
                for patch in anatomy.wall_patches() {
                    let i = patch.interval();
                    if i.branch_id() == p.centerline_branch_id {
                        for s in [i.start_s(), i.end_s()] {
                            if s > p.start_s && s < p.end_s {
                                points.push(s);
                            }
                        }
                    }
                }
                points.sort_by(f64::total_cmp);
                let baseline = anatomy.section(p.centerline_branch_id, p.start_s)?.wall;
                for s in points
                    .iter()
                    .copied()
                    .chain(points.windows(2).map(|w| 0.5 * (w[0] + w[1])))
                {
                    if anatomy.section(p.centerline_branch_id, s)?.wall != baseline {
                        return Err(Error::Unsupported(
                            "heterogeneous wall interval requires explicit effective_wall",
                        )
                        .into());
                    }
                }
                let multiplier = p.stiffness_multiplier.unwrap_or(3.0);
                if !multiplier.is_finite() || multiplier <= 0.0 {
                    return Err(Error::InvalidInput("stiffness multiplier must be positive").into());
                }
                ElasticWall::new(
                    Pressure::new::<pascal>(baseline.young_modulus().value * multiplier),
                    baseline.thickness(),
                    baseline.poisson_ratio(),
                )?
            };
            Intervention::Stent {
                interval,
                target_radius: mm(p.target_radius_mm),
                blend: mm(p.blend_mm),
                effective_wall: wall,
            }
        }
        Apply::Angioplasty { parameters: p, .. } => {
            BranchInterval::new(p.centerline_branch_id, p.start_s, p.end_s)?;
            Intervention::Angioplasty {
                branch_id: p.centerline_branch_id,
                center_s: 0.5 * (p.start_s + p.end_s),
                balloon_length: Length::new::<meter>(
                    twin.active_revision()
                        .centerlines()
                        .branch_length_m(p.centerline_branch_id)?
                        * (p.end_s - p.start_s),
                ),
                nominal_radius: mm(p.target_radius_mm),
                blend: mm(p.blend_mm),
                retained_fraction: p.retained_fraction,
            }
        }
        Apply::Occlude { parameters: p, .. } => InterventionInput::Occlude {
            branch_id: p.centerline_branch_id,
            restriction: p.restriction,
        }
        .convert()?,
        Apply::BypassGraft { parameters, .. } => parameters.convert()?,
        Apply::Resection { parameters, .. } => parameters.convert()?,
    })
}

#[cfg(test)]
mod tests {
    use super::*;
    use hemo_dataset::{FileCheckpoints, FileDataset, FileOutbox};
    use hemo_geom::Point3;
    use hemo_geom::heart::TaggedTriangleMesh;
    use hemo_geom::volume::TetrahedralMesh;
    use hemo_lifecycle::{MonotonicClock, SessionOptions};
    use std::fs;

    fn test_service(root: &Path) -> Service {
        let repository = Arc::new(FileDataset::open(root.join("dataset")).unwrap());
        let outbox = Arc::new(FileOutbox::open(root.join("outbox")).unwrap());
        let checkpoints = Arc::new(FileCheckpoints::open(root.join("checkpoints")).unwrap());
        let clock = Arc::new(MonotonicClock::default());
        let registry = Arc::new(
            SessionRegistry::new(
                repository,
                outbox,
                checkpoints,
                clock.clone(),
                SessionOptions::default(),
            )
            .unwrap(),
        );
        Service::new_with_storage_root(
            registry,
            OwnerId::default(),
            clock,
            ServiceOptions::default(),
            root,
        )
        .unwrap()
    }

    fn make_lv_shell(scale: f64) -> TaggedTriangleMesh {
        let outer_rx = 0.036 * scale;
        let outer_rz = 0.070 * scale;
        let inner_rx = 0.024 * scale;
        let inner_rz = 0.056 * scale;
        let n_theta = 16usize;
        let n_phi = 8usize;
        let phi_max: f64 = 1.95;
        let z_base = -outer_rz * phi_max.cos();
        let inner_phi_max = (-z_base / inner_rz).clamp(-0.99, 0.99).acos();

        let mut vertices = Vec::new();
        let mut triangles = Vec::new();
        let mut face_tags = Vec::new();

        let epi_apex = 0u32;
        vertices.push(Point3::new(0.0, 0.0, -outer_rz));
        let mut epi_rings = Vec::with_capacity(n_phi);
        for p in 1..=n_phi {
            let phi = phi_max * (p as f64) / (n_phi as f64);
            let r = outer_rx * phi.sin();
            let z = -outer_rz * phi.cos();
            let start = vertices.len() as u32;
            for t in 0..n_theta {
                let theta = 2.0 * std::f64::consts::PI * (t as f64) / (n_theta as f64);
                vertices.push(Point3::new(r * theta.cos(), r * theta.sin(), z));
            }
            epi_rings.push(start);
        }
        let ring0 = epi_rings[0];
        for t in 0..n_theta {
            let tn = (t + 1) % n_theta;
            triangles.push([epi_apex, ring0 + tn as u32, ring0 + t as u32]);
            face_tags.push(Some(CardiacSurfaceTag::Epi));
        }
        for p in 0..n_phi - 1 {
            let r0 = epi_rings[p];
            let r1 = epi_rings[p + 1];
            for t in 0..n_theta {
                let tn = (t + 1) % n_theta;
                let a = r0 + t as u32;
                let b = r0 + tn as u32;
                let c = r1 + tn as u32;
                let d = r1 + t as u32;
                triangles.push([a, b, c]);
                face_tags.push(Some(CardiacSurfaceTag::Epi));
                triangles.push([a, c, d]);
                face_tags.push(Some(CardiacSurfaceTag::Epi));
            }
        }

        let lv_apex = vertices.len() as u32;
        vertices.push(Point3::new(0.0, 0.0, -inner_rz));
        let mut lv_rings = Vec::with_capacity(n_phi);
        for p in 1..=n_phi {
            let phi = inner_phi_max * (p as f64) / (n_phi as f64);
            let r = inner_rx * phi.sin();
            let z = if p == n_phi {
                z_base
            } else {
                -inner_rz * phi.cos()
            };
            let start = vertices.len() as u32;
            for t in 0..n_theta {
                let theta = 2.0 * std::f64::consts::PI * (t as f64) / (n_theta as f64);
                vertices.push(Point3::new(r * theta.cos(), r * theta.sin(), z));
            }
            lv_rings.push(start);
        }
        let lring0 = lv_rings[0];
        for t in 0..n_theta {
            let tn = (t + 1) % n_theta;
            triangles.push([lv_apex, lring0 + t as u32, lring0 + tn as u32]);
            face_tags.push(Some(CardiacSurfaceTag::LvEndo));
        }
        for p in 0..n_phi - 1 {
            let r0 = lv_rings[p];
            let r1 = lv_rings[p + 1];
            for t in 0..n_theta {
                let tn = (t + 1) % n_theta;
                let a = r0 + t as u32;
                let b = r0 + tn as u32;
                let c = r1 + tn as u32;
                let d = r1 + t as u32;
                triangles.push([a, c, b]);
                face_tags.push(Some(CardiacSurfaceTag::LvEndo));
                triangles.push([a, d, c]);
                face_tags.push(Some(CardiacSurfaceTag::LvEndo));
            }
        }

        let epi_top = epi_rings[n_phi - 1];
        let lv_top = lv_rings[n_phi - 1];
        for t in 0..n_theta {
            let tn = (t + 1) % n_theta;
            let eo = epi_top + t as u32;
            let e1 = epi_top + tn as u32;
            let li = lv_top + t as u32;
            let l1 = lv_top + tn as u32;
            triangles.push([eo, e1, l1]);
            face_tags.push(Some(CardiacSurfaceTag::Base));
            triangles.push([eo, l1, li]);
            face_tags.push(Some(CardiacSurfaceTag::Base));
        }

        TaggedTriangleMesh::from_raw_parts(vertices, triangles, face_tags).unwrap()
    }

    fn call_checked(service: &Service, name: &str, args: Value) -> Value {
        let tool = crate::catalog::tools()
            .into_iter()
            .find(|v| v["name"] == name)
            .unwrap();
        assert!(
            jsonschema::is_valid(&tool["inputSchema"], &args),
            "invalid input args for {name}: {args}"
        );
        let res =
            crate::catalog::tool_result(service.execute(name, args, &Cancellation::default()));
        let validator = jsonschema::validator_for(&tool["outputSchema"]).unwrap();
        let errors: Vec<_> = validator
            .iter_errors(&res["structuredContent"])
            .map(|e| e.to_string())
            .collect();
        assert!(errors.is_empty(), "{name}: {}", errors.join("\n"));
        res
    }

    #[test]
    fn catalog_contains_valid_tool_schemas() {
        let tools = crate::catalog::tools();
        assert_eq!(tools.len(), crate::catalog::NAMES.len());
        for tool in tools {
            assert_eq!(tool["inputSchema"]["type"], "object");
            assert!(jsonschema::meta::is_valid(&tool["inputSchema"]));
            assert!(jsonschema::meta::is_valid(&tool["outputSchema"]));
            jsonschema::validator_for(&tool["inputSchema"]).unwrap();
            jsonschema::validator_for(&tool["outputSchema"]).unwrap();
        }
        assert_eq!(
            crate::catalog::capabilities()["heart_geometry_contract"],
            "heart-geometry-contract-v1"
        );
    }

    #[test]
    fn heart_phase1b_and_phase2_tools_round_trip_and_handle_errors() {
        let dir = tempfile::tempdir().unwrap();
        let service = test_service(dir.path());

        let valid_mesh = make_lv_shell(1.0);
        let glb_bytes = export_tagged_glb(&valid_mesh, None, None).unwrap();
        let glb_path = dir.path().join("valid_heart.glb");
        fs::write(&glb_path, &glb_bytes).unwrap();

        let imported = call_checked(
            &service,
            "import_heart_model",
            json!({"path": glb_path.to_str().unwrap()}),
        );
        assert_eq!(imported["isError"], false, "{imported}");
        assert_eq!(imported["structuredContent"]["data"]["status"], "valid");
        assert_eq!(imported["structuredContent"]["data"]["persisted"], true);
        let model_id = imported["structuredContent"]["data"]["model_id"]
            .as_str()
            .unwrap()
            .to_string();

        let inspected = call_checked(
            &service,
            "inspect_heart_model",
            json!({"model_id": model_id}),
        );
        assert_eq!(inspected["isError"], false);
        assert_eq!(
            inspected["structuredContent"]["data"]["research_only"],
            true
        );

        let readiness = call_checked(
            &service,
            "check_meshing_readiness",
            json!({"model_id": model_id}),
        );
        assert_eq!(readiness["isError"], false);
        assert_eq!(readiness["structuredContent"]["data"]["ready"], true);

        let exported_path = dir.path().join("roundtrip.glb");
        let exported = call_checked(
            &service,
            "export_heart_model",
            json!({"model_id": model_id, "path": exported_path.to_str().unwrap()}),
        );
        assert_eq!(exported["isError"], false, "{exported}");
        assert!(exported_path.is_file());

        // Millimetre-scale mesh should return Ok(HeartValidationReport) with status="rejected", persisted=false
        let mm_mesh = make_lv_shell(1000.0);
        let mm_glb = export_tagged_glb(&mm_mesh, None, None).unwrap();
        let mm_path = dir.path().join("mm_heart.glb");
        fs::write(&mm_path, &mm_glb).unwrap();
        let rejected = call_checked(
            &service,
            "import_heart_model",
            json!({"path": mm_path.to_str().unwrap()}),
        );
        assert_eq!(rejected["isError"], false, "{rejected}");
        assert_eq!(rejected["structuredContent"]["data"]["status"], "rejected");
        assert_eq!(rejected["structuredContent"]["data"]["persisted"], false);

        // Stage a tetrahedral volume mesh via HeartStore::store_volume_mesh and generate fibers
        let tet_mesh = TetrahedralMesh::new(
            vec![
                Point3::new(0.0, 0.0, 0.0),
                Point3::new(0.02, 0.0, 0.0),
                Point3::new(0.0, 0.02, 0.0),
                Point3::new(0.0, 0.0, 0.02),
            ],
            vec![[0, 1, 2, 3]],
            VolumeLimits::unbounded(),
            || false,
        )
        .unwrap();
        let boundary = TaggedBoundaryMap::from_boundary_tags(
            &tet_mesh,
            &[
                CardiacSurfaceTag::Base,
                CardiacSurfaceTag::LvEndo,
                CardiacSurfaceTag::Epi,
                CardiacSurfaceTag::Epi,
            ],
        )
        .unwrap();
        let volume_id = service
            .heart_store()
            .store_volume_mesh(&tet_mesh, &boundary)
            .unwrap();

        let fibers = call_checked(
            &service,
            "generate_cardiac_fibers",
            json!({"volume_id": volume_id}),
        );
        assert_eq!(fibers["isError"], false, "{fibers}");
        assert_eq!(fibers["structuredContent"]["data"]["cell_count"], 1);
        assert_eq!(fibers["structuredContent"]["data"]["research_only"], true);

        // Missing simulation step export returns structured not_found error
        let missing_sim = format!("sha256:{}", "0".repeat(64));
        let sim_export = call_checked(
            &service,
            "export_simulation_frame_glb",
            json!({
                "simulation_id": missing_sim,
                "path": dir.path().join("frame.glb").to_str().unwrap()
            }),
        );
        assert_eq!(sim_export["isError"], true);
        assert_eq!(
            sim_export["structuredContent"]["error"]["code"],
            "not_found"
        );
    }
}
