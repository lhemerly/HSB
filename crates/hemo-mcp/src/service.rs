//! Synchronous MCP application adapter. The protocol supplies a trusted owner;
//! arguments cannot impersonate another owner or choose local files/URLs.
use crate::inputs::*;
use base64::{Engine, engine::general_purpose::STANDARD};
use hemo_core::{
    Error, Length, Pressure, Time,
    uom::si::{length::meter, pressure::pascal, time::second},
    wall::ElasticWall,
};
use hemo_dataset::policy;
use hemo_geom::extraction::{CenterlineOptions, VoronoiCenterlines};
use hemo_intervene::{
    CpuDeformer,
    revision::{BranchInterval, Intervention, InterventionEngine, RevisionOptions},
};
use hemo_io::{Limits, export::*};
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
use hemo_twin_state::{
    DigitalTwin, SimulationRequest, TwinError, TwinLimits,
    comparison::{ComparisonCancellation, ComparisonStudyCancellation},
    twin::CancellationHandle,
};
use schemars::JsonSchema;
use serde::Serialize;
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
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

pub struct Service {
    pub registry: Arc<SessionRegistry>,
    pub owner: OwnerId,
    pub clock: Arc<dyn Clock>,
    pub options: ServiceOptions,
}
impl Service {
    pub fn new(
        registry: Arc<SessionRegistry>,
        owner: OwnerId,
        clock: Arc<dyn Clock>,
        options: ServiceOptions,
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
        })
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
