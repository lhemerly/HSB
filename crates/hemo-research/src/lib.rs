//! Local, synthetic-only 0D experiment manifests and reproducibility bundles.
//!
//! Checksums provide integrity checks, not authenticity or clinical validation.
use hemo_core::{
    Pressure, Time, Volume,
    boundary::{Compliance, FlowRestriction, Resistance},
    uom::si::{pressure::pascal, time::second, volume::cubic_meter},
};
use hemo_solver_0d::{
    IntegratorOptions,
    circuit::{ClosedLoop, Compartment, Connection, Elastance, PressureLaw},
    comparison::{
        ActionCandidate, ActionComparisonRequest, Candidate, CandidateAction, ComparisonPlan,
        ComparisonReport, ComparisonRequest, NumericalLimits, RunData, RunOutcome, Scenario,
        ScenarioReport, compare, compare_actions, compare_actions_with_directional_transfers,
        compare_with_directional_transfers,
    },
};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    error::Error,
    fs::{self, File},
    io::{Read, Write},
    path::Path,
    time::Instant,
};

type AnyResult<T> = std::result::Result<T, Box<dyn Error>>;
const MAX_INPUT: u64 = 1024 * 1024;
const MAX_REPORT: u64 = 256 * 1024 * 1024;
const MAX_RECORD: u64 = 1024 * 1024;

pub mod sensitivity;
pub mod wire;

/// Additional admission limits for stateless service requests.
pub const SERVICE_MAX_RUNS: usize = 12;
pub const SERVICE_MAX_ATTEMPTS: usize = 2_400_000;
pub const SERVICE_MAX_ATTEMPT_GRAPH_PRODUCT: usize = 60_000_000;
pub const SERVICE_MAX_TRACE_SCALARS: usize = 100_000;
pub const SERVICE_MAX_RESPONSE_BYTES: usize = 16 * 1024 * 1024;

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "SyntheticCircuitManifest")]
pub struct Manifest {
    #[schemars(range(min = 1, max = 1))]
    pub schema_version: u32,
    pub case_kind: CaseKind,
    pub case_id: String,
    pub source_description: String,
    pub source_revision: String,
    /// Opt in to separate gross forward and reverse connection transfers.
    #[serde(default, skip_serializing_if = "is_false")]
    pub include_directional_transfers: bool,
    pub scenarios: Vec<ScenarioInput>,
    pub candidates: Vec<CandidateInput>,
    pub plan: PlanInput,
}

/// Stateless comparison and analysis from the same bounded solver run.
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ServiceSensitivityRequest {
    pub manifest: Manifest,
    pub selection: sensitivity::Selection,
}

/// Version-2 synthetic comparison with explicitly typed candidate actions.
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ActionManifest {
    #[schemars(range(min = 2, max = 2))]
    pub schema_version: u32,
    pub case_kind: CaseKind,
    pub case_id: String,
    pub source_description: String,
    pub source_revision: String,
    #[serde(default, skip_serializing_if = "is_false")]
    pub include_directional_transfers: bool,
    pub scenarios: Vec<ScenarioInput>,
    pub candidates: Vec<ActionCandidateInput>,
    pub plan: PlanInput,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ActionCandidateInput {
    pub id: String,
    pub action: ActionInput,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum ActionInput {
    RestrictConnection {
        connection_index: usize,
        restriction: RestrictionInput,
    },
    ScaleChamberElastance {
        compartment_index: usize,
        minimum_multiplier: f64,
        maximum_multiplier: f64,
    },
    ScaleVascularCompliance {
        compartment_index: usize,
        multiplier: f64,
    },
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ServiceActionSensitivityRequest {
    pub manifest: ActionManifest,
    pub selection: sensitivity::Selection,
}
fn is_false(value: &bool) -> bool {
    !value
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
#[schemars(rename = "SyntheticCircuitCaseKind")]
pub enum CaseKind {
    Synthetic,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "SyntheticCircuitScenarioInput")]
pub struct ScenarioInput {
    pub id: String,
    pub compartments: Vec<CompartmentInput>,
    pub connections: Vec<ConnectionInput>,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "SyntheticCircuitCompartmentInput")]
pub struct CompartmentInput {
    pub initial_volume_m3: f64,
    pub unstressed_volume_m3: f64,
    pub pressure_law: PressureLawInput,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
#[schemars(rename = "SyntheticCircuitPressureLawInput")]
pub enum PressureLawInput {
    Vascular {
        compliance_m3_per_pa: f64,
        reference_pressure_pa: f64,
    },
    Chamber {
        minimum_elastance_pa_per_m3: f64,
        maximum_elastance_pa_per_m3: f64,
        period_s: f64,
        active_fraction: f64,
        phase: f64,
    },
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "SyntheticCircuitConnectionInput")]
pub struct ConnectionInput {
    pub from: usize,
    pub to: usize,
    pub forward_resistance_pa_s_per_m3: f64,
    pub reverse_resistance_pa_s_per_m3: f64,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "SyntheticCircuitCandidateInput")]
pub struct CandidateInput {
    pub id: String,
    pub connection_index: usize,
    pub restriction: RestrictionInput,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
#[schemars(rename = "SyntheticCircuitRestrictionInput")]
pub enum RestrictionInput {
    Closed,
    ResistanceMultiplier { multiplier: f64 },
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "SyntheticCircuitPlanInput")]
pub struct PlanInput {
    pub period_s: f64,
    pub cycles: usize,
    pub samples_per_cycle: usize,
    pub integrator: IntegratorInput,
    pub limits: LimitsInput,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "SyntheticCircuitIntegratorInput")]
pub struct IntegratorInput {
    pub relative_tolerance: f64,
    pub absolute_tolerance_m3: f64,
    pub initial_step_s: f64,
    pub minimum_step_s: f64,
    pub maximum_step_s: f64,
    pub maximum_attempts: usize,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
#[schemars(rename = "SyntheticCircuitLimitsInput")]
pub struct LimitsInput {
    pub maximum_relative_volume_drift: f64,
    pub maximum_periodic_volume_difference: f64,
    pub periodic_volume_floor_m3: f64,
    pub node_balance_absolute_m3: f64,
    pub node_balance_relative: f64,
}

impl Manifest {
    pub fn parse(bytes: &[u8]) -> AnyResult<Self> {
        if bytes.len() as u64 > MAX_INPUT {
            return Err("manifest exceeds input limit".into());
        }
        let manifest: Self = serde_json::from_slice(bytes)?;
        manifest.validate()?;
        Ok(manifest)
    }
    pub fn validate(&self) -> AnyResult<()> {
        if self.schema_version != 1 {
            return Err("unsupported manifest schema".into());
        }
        for (s, max) in [
            (&self.case_id, 64),
            (&self.source_description, 1024),
            (&self.source_revision, 256),
        ] {
            if s.trim().is_empty() || s.len() > max {
                return Err("invalid manifest provenance".into());
            }
        }
        Ok(())
    }
    pub fn request(&self) -> AnyResult<ComparisonRequest> {
        self.validate()?;
        let mut scenarios = Vec::with_capacity(self.scenarios.len());
        for s in &self.scenarios {
            let mut compartments = Vec::with_capacity(s.compartments.len());
            let mut initial = Vec::with_capacity(s.compartments.len());
            for c in &s.compartments {
                initial.push(Volume::new::<cubic_meter>(c.initial_volume_m3));
                let law = match c.pressure_law {
                    PressureLawInput::Vascular {
                        compliance_m3_per_pa,
                        reference_pressure_pa,
                    } => PressureLaw::Vascular {
                        compliance: Compliance::from_si(compliance_m3_per_pa)?,
                        reference_pressure: Pressure::new::<pascal>(reference_pressure_pa),
                    },
                    PressureLawInput::Chamber {
                        minimum_elastance_pa_per_m3,
                        maximum_elastance_pa_per_m3,
                        period_s,
                        active_fraction,
                        phase,
                    } => PressureLaw::Chamber {
                        elastance: Elastance {
                            minimum_pa_per_m3: minimum_elastance_pa_per_m3,
                            maximum_pa_per_m3: maximum_elastance_pa_per_m3,
                            period: Time::new::<second>(period_s),
                            active_fraction,
                            phase,
                        },
                    },
                };
                compartments.push(Compartment {
                    unstressed_volume: Volume::new::<cubic_meter>(c.unstressed_volume_m3),
                    pressure_law: law,
                });
            }
            let links = s
                .connections
                .iter()
                .map(|c| {
                    Ok(Connection {
                        from: c.from,
                        to: c.to,
                        forward_resistance: Resistance::from_si(c.forward_resistance_pa_s_per_m3)?,
                        reverse_resistance: Resistance::from_si(c.reverse_resistance_pa_s_per_m3)?,
                    })
                })
                .collect::<hemo_core::Result<Vec<_>>>()?;
            scenarios.push(Scenario {
                id: s.id.clone(),
                baseline: ClosedLoop::new(compartments, links)?,
                initial_volumes: initial,
            });
        }
        let candidates = self
            .candidates
            .iter()
            .map(|c| Candidate {
                id: c.id.clone(),
                connection_index: c.connection_index,
                restriction: match c.restriction {
                    RestrictionInput::Closed => FlowRestriction::Closed,
                    RestrictionInput::ResistanceMultiplier { multiplier } => {
                        FlowRestriction::ResistanceMultiplier(multiplier)
                    }
                },
            })
            .collect();
        let p = &self.plan;
        let i = &p.integrator;
        let l = &p.limits;
        Ok(ComparisonRequest {
            scenarios,
            candidates,
            plan: ComparisonPlan {
                period_s: p.period_s,
                cycles: p.cycles,
                samples_per_cycle: p.samples_per_cycle,
                integrator: IntegratorOptions {
                    relative_tolerance: i.relative_tolerance,
                    absolute_tolerance: i.absolute_tolerance_m3,
                    initial_step_seconds: i.initial_step_s,
                    minimum_step_seconds: i.minimum_step_s,
                    maximum_step_seconds: i.maximum_step_s,
                    maximum_attempts: i.maximum_attempts,
                },
                limits: NumericalLimits {
                    maximum_relative_volume_drift: l.maximum_relative_volume_drift,
                    maximum_periodic_volume_difference: l.maximum_periodic_volume_difference,
                    periodic_volume_floor_m3: l.periodic_volume_floor_m3,
                    node_balance_absolute_m3: l.node_balance_absolute_m3,
                    node_balance_relative: l.node_balance_relative,
                },
            },
        })
    }
}

impl ActionManifest {
    pub fn parse(bytes: &[u8]) -> AnyResult<Self> {
        if bytes.len() as u64 > MAX_INPUT {
            return Err("manifest exceeds input limit".into());
        }
        let manifest: Self = serde_json::from_slice(bytes)?;
        manifest.validate()?;
        Ok(manifest)
    }

    pub fn validate(&self) -> AnyResult<()> {
        if self.schema_version != 2 {
            return Err("unsupported action manifest schema".into());
        }
        self.analysis_projection().validate()
    }

    // Reuse the version-1 scenario/plan conversion and analysis identity
    // checks. Placeholder restrictions are never used for action execution.
    pub(crate) fn analysis_projection(&self) -> Manifest {
        Manifest {
            schema_version: 1,
            case_kind: self.case_kind.clone(),
            case_id: self.case_id.clone(),
            source_description: self.source_description.clone(),
            source_revision: self.source_revision.clone(),
            include_directional_transfers: self.include_directional_transfers,
            scenarios: self.scenarios.clone(),
            candidates: self
                .candidates
                .iter()
                .map(|candidate| CandidateInput {
                    id: candidate.id.clone(),
                    connection_index: 0,
                    restriction: RestrictionInput::ResistanceMultiplier { multiplier: 1. },
                })
                .collect(),
            plan: self.plan.clone(),
        }
    }

    pub fn request(&self) -> AnyResult<ActionComparisonRequest> {
        self.validate()?;
        let base = self.analysis_projection().request()?;
        let candidates = self
            .candidates
            .iter()
            .map(|candidate| ActionCandidate {
                id: candidate.id.clone(),
                action: match &candidate.action {
                    ActionInput::RestrictConnection {
                        connection_index,
                        restriction,
                    } => CandidateAction::RestrictConnection {
                        connection_index: *connection_index,
                        restriction: match restriction {
                            RestrictionInput::Closed => FlowRestriction::Closed,
                            RestrictionInput::ResistanceMultiplier { multiplier } => {
                                FlowRestriction::ResistanceMultiplier(*multiplier)
                            }
                        },
                    },
                    ActionInput::ScaleChamberElastance {
                        compartment_index,
                        minimum_multiplier,
                        maximum_multiplier,
                    } => CandidateAction::ScaleChamberElastance {
                        compartment_index: *compartment_index,
                        minimum_multiplier: *minimum_multiplier,
                        maximum_multiplier: *maximum_multiplier,
                    },
                    ActionInput::ScaleVascularCompliance {
                        compartment_index,
                        multiplier,
                    } => CandidateAction::ScaleVascularCompliance {
                        compartment_index: *compartment_index,
                        multiplier: *multiplier,
                    },
                },
            })
            .collect();
        Ok(ActionComparisonRequest {
            scenarios: base.scenarios,
            candidates,
            plan: base.plan,
        })
    }
}

fn run_data(d: &RunData) -> Value {
    let mut value = json!({"checks":{"passed":d.checks.passed,"relative_volume_drift":d.checks.relative_volume_drift,
        "periodic_volume_difference":d.checks.periodic_volume_difference,"node_balance_tolerance_fraction":d.checks.node_balance_tolerance_fraction},
        "summary":{"cycle_start_s":d.summary.cycle_start_s,"cycle_end_s":d.summary.cycle_end_s,"mean_connection_flow_m3_s":d.summary.mean_connection_flow_m3_s,
        "sampled_pressure_range_pa":d.summary.sampled_pressure_range_pa,"final_volume_m3":d.summary.final_volume_m3},
        "trajectory":{"times_seconds":d.trajectory.times_seconds,"volumes_m3":d.trajectory.volumes_m3,"cumulative_transfer_m3":d.trajectory.cumulative_transfer_m3,
        "accepted_steps":d.trajectory.accepted_steps,"rejected_steps":d.trajectory.rejected_steps}});
    if let (Some(t), Some(means), Some(fraction)) = (
        &d.directional_trajectory,
        &d.summary.directional,
        d.checks.directional_tolerance_fraction,
    ) {
        value["checks"]["directional_tolerance_fraction"] = json!(fraction);
        value["summary"]["directional"] =
            json!({"forward_m3_s":means.forward_m3_s,"reverse_m3_s":means.reverse_m3_s});
        value["trajectory"]["directional"] = json!({"cumulative_forward_m3":t.cumulative_forward_m3,"cumulative_reverse_m3":t.cumulative_reverse_m3});
    }
    value
}
fn outcome(o: &RunOutcome) -> Value {
    match o {
        RunOutcome::PassedNumericalChecks(d) => {
            json!({"status":"passed_numerical_checks","data":run_data(d)})
        }
        RunOutcome::RejectedNumerically(d) => {
            json!({"status":"rejected_numerically","data":run_data(d)})
        }
        RunOutcome::Failed(e) => json!({"status":"failed","error":e.to_string()}),
    }
}
fn report_value(case_id: &str, report: &ComparisonReport) -> Value {
    report_scenarios(case_id, &report.scenarios)
}
fn report_scenarios(case_id: &str, rows: &[ScenarioReport]) -> Value {
    let scenarios:Vec<_>=rows.iter().map(|s| {
        let candidates:Vec<_>=s.candidates.iter().map(|c| {
            let difference=c.difference.as_ref().map(|d| {
                let mut value=json!({"mean_connection_flow_m3_s":d.mean_connection_flow_m3_s,
                    "sampled_pressure_range_pa":d.sampled_pressure_range_pa,"final_volume_m3":d.final_volume_m3});
                if let Some(direction)=&d.directional { value["directional"]=json!({"forward_m3_s":direction.forward_m3_s,"reverse_m3_s":direction.reverse_m3_s}); }
                value
            });
            json!({"candidate_id":c.candidate_id,"outcome":outcome(&c.outcome),"difference":difference})
        }).collect();
        json!({"scenario_id":s.scenario_id,"baseline":outcome(&s.baseline),"candidates":candidates})
    }).collect();
    json!({"schema_version":1,"case_id":case_id,"status":"completed","clinical_validation":false,"scenarios":scenarios})
}

/// Execute a stateless, bounded synthetic comparison. The returned hash binds
/// the compact typed reserialization, not the exact incoming JSON bytes.
pub fn execute_service(manifest: &Manifest) -> hemo_core::Result<Value> {
    manifest
        .validate()
        .map_err(|_| hemo_core::Error::InvalidInput("invalid synthetic manifest metadata"))?;
    enforce_service_budget(
        &manifest.scenarios,
        manifest.candidates.len(),
        &manifest.plan,
        manifest.include_directional_transfers,
    )?;
    let request = manifest
        .request()
        .map_err(|_| hemo_core::Error::InvalidInput("invalid synthetic circuit manifest"))?;
    let report = if manifest.include_directional_transfers {
        compare_with_directional_transfers(&request)?
    } else {
        compare(&request)?
    };
    let normalized = serde_json::to_vec(manifest)
        .map_err(|_| hemo_core::Error::Numerical("manifest serialization"))?;
    Ok(
        json!({"manifest":manifest,"normalized_manifest_sha256":sha256(&normalized),
        "solver_version":hemo_solver_0d::SOLVER_VERSION,"report":report_value(&manifest.case_id,&report)}),
    )
}

fn enforce_service_budget(
    scenarios: &[ScenarioInput],
    candidates: usize,
    plan: &PlanInput,
    directional: bool,
) -> hemo_core::Result<()> {
    let runs = scenarios.len().saturating_mul(candidates.saturating_add(1));
    let attempts = runs.saturating_mul(plan.integrator.maximum_attempts);
    let graph_work = scenarios
        .iter()
        .map(|s| {
            s.compartments.len().saturating_add(
                s.connections
                    .len()
                    .saturating_mul(if directional { 2 } else { 1 }),
            )
        })
        .max()
        .unwrap_or(0);
    let graph_trace = scenarios
        .iter()
        .map(|s| {
            s.compartments.len().saturating_add(
                s.connections
                    .len()
                    .saturating_mul(if directional { 3 } else { 1 }),
            )
        })
        .max()
        .unwrap_or(0);
    let samples = plan.samples_per_cycle.saturating_mul(2).saturating_add(2);
    if runs > SERVICE_MAX_RUNS
        || attempts > SERVICE_MAX_ATTEMPTS
        || attempts.saturating_mul(graph_work) > SERVICE_MAX_ATTEMPT_GRAPH_PRODUCT
        || runs.saturating_mul(samples).saturating_mul(graph_trace) > SERVICE_MAX_TRACE_SCALARS
        || scenarios
            .iter()
            .any(|s| s.compartments.len() > 32 || s.connections.len() > 64)
    {
        return Err(hemo_core::Error::ResourceLimit(
            "synthetic comparison service budget",
        ));
    }
    Ok(())
}

/// Run one bounded comparison, then analyze its actual numerical outcomes.
pub fn execute_service_sensitivity(
    request: &ServiceSensitivityRequest,
) -> hemo_core::Result<Value> {
    sensitivity::validate_selection(&request.manifest, &request.selection)
        .map_err(|_| hemo_core::Error::InvalidInput("invalid sensitivity selection"))?;
    let comparison = execute_service(&request.manifest)?;
    let analysis =
        sensitivity::analyze(&request.manifest, &comparison["report"], &request.selection)
            .map_err(|_| hemo_core::Error::Numerical("comparison sensitivity analysis failed"))?;
    Ok(json!({"comparison": comparison, "sensitivity": analysis}))
}

/// Execute version-2 candidate actions with the same stateless work limits.
pub fn execute_action_service(manifest: &ActionManifest) -> hemo_core::Result<Value> {
    manifest
        .validate()
        .map_err(|_| hemo_core::Error::InvalidInput("invalid action manifest metadata"))?;
    enforce_service_budget(
        &manifest.scenarios,
        manifest.candidates.len(),
        &manifest.plan,
        manifest.include_directional_transfers,
    )?;
    let request = manifest
        .request()
        .map_err(|_| hemo_core::Error::InvalidInput("invalid action manifest"))?;
    let report = if manifest.include_directional_transfers {
        compare_actions_with_directional_transfers(&request)?
    } else {
        compare_actions(&request)?
    };
    let normalized = serde_json::to_vec(manifest)
        .map_err(|_| hemo_core::Error::Numerical("manifest serialization"))?;
    Ok(
        json!({"manifest":manifest,"normalized_manifest_sha256":sha256(&normalized),
        "solver_version":hemo_solver_0d::SOLVER_VERSION,
        "report":report_scenarios(&manifest.case_id, &report.scenarios)}),
    )
}

/// Run version-2 actions and analyze the same outcomes and pressure laws.
pub fn execute_action_service_sensitivity(
    request: &ServiceActionSensitivityRequest,
) -> hemo_core::Result<Value> {
    request
        .manifest
        .validate()
        .map_err(|_| hemo_core::Error::InvalidInput("invalid action manifest metadata"))?;
    sensitivity::validate_selection(&request.manifest.analysis_projection(), &request.selection)
        .map_err(|_| hemo_core::Error::InvalidInput("invalid sensitivity selection"))?;
    let comparison = execute_action_service(&request.manifest)?;
    let analysis =
        sensitivity::analyze_actions(&request.manifest, &comparison["report"], &request.selection)
            .map_err(|_| hemo_core::Error::Numerical("action sensitivity analysis failed"))?;
    Ok(json!({"comparison":comparison,"sensitivity":analysis}))
}

pub fn sha256(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}
pub fn file_sha256(path: &Path) -> AnyResult<String> {
    let mut f = File::open(path)?;
    let mut h = Sha256::new();
    let mut buf = [0u8; 65536];
    loop {
        let n = f.read(&mut buf)?;
        if n == 0 {
            break;
        }
        h.update(&buf[..n]);
    }
    Ok(format!("{:x}", h.finalize()))
}
pub fn read_bounded(path: &Path, max: u64) -> AnyResult<Vec<u8>> {
    if !fs::symlink_metadata(path)?.file_type().is_file() {
        return Err("expected a regular file".into());
    }
    let mut data = Vec::new();
    File::open(path)?.take(max + 1).read_to_end(&mut data)?;
    if data.len() as u64 > max {
        return Err("file exceeds size limit".into());
    }
    Ok(data)
}
fn write_new(path: &Path, bytes: &[u8]) -> AnyResult<()> {
    let mut f = File::options().write(true).create_new(true).open(path)?;
    f.write_all(bytes)?;
    f.flush()?;
    Ok(())
}

#[derive(Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct RunRecord {
    pub schema_version: u32,
    pub case_id: String,
    pub status: String,
    pub executable_sha256: String,
    pub package_version: String,
    pub solver_version: String,
    pub os: String,
    pub architecture: String,
    pub cpu_model: Option<String>,
    pub wall_seconds: f64,
    pub manifest_sha256: String,
    pub report_sha256: String,
    pub replay_of_report_sha256: Option<String>,
    pub report_bitwise_matches: Option<bool>,
}
#[derive(Debug, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct Checksums {
    schema_version: u32,
    manifest_sha256: String,
    report_sha256: String,
    run_sha256: String,
}
pub struct BundleResult {
    pub request_failed: bool,
    pub replay_matches: Option<bool>,
}

pub(crate) enum BundleManifest {
    Legacy(Manifest),
    Actions(ActionManifest),
}
impl BundleManifest {
    pub(crate) fn parse(bytes: &[u8]) -> AnyResult<Self> {
        if bytes.len() as u64 > MAX_INPUT {
            return Err("manifest exceeds input limit".into());
        }
        let version = serde_json::from_slice::<Value>(bytes)?
            .get("schema_version")
            .and_then(Value::as_u64)
            .ok_or("missing manifest version")?;
        match version {
            1 => Ok(Self::Legacy(Manifest::parse(bytes)?)),
            2 => Ok(Self::Actions(ActionManifest::parse(bytes)?)),
            _ => Err("unsupported manifest schema".into()),
        }
    }
    fn case_id(&self) -> &str {
        match self {
            Self::Legacy(m) => &m.case_id,
            Self::Actions(m) => &m.case_id,
        }
    }
    fn validate_request(&self) -> AnyResult<()> {
        match self {
            Self::Legacy(m) => {
                m.request()?;
            }
            Self::Actions(m) => {
                m.request()?;
            }
        }
        Ok(())
    }
}

/// Run and write a new synthetic bundle. A rejected numerical request is
/// recorded in the report and returned as a failure to the caller.
pub fn run_bundle(
    manifest_bytes: &[u8],
    output: &Path,
    executable_sha256: &str,
    replay_expected: Option<&str>,
) -> AnyResult<BundleResult> {
    let manifest = BundleManifest::parse(manifest_bytes)?;
    manifest.validate_request()?;
    if !valid_sha(executable_sha256) || replay_expected.is_some_and(|v| !valid_sha(v)) {
        return Err("invalid digest".into());
    }
    fs::create_dir(output)?;
    let started = Instant::now();
    let result = match &manifest {
        BundleManifest::Legacy(m) => {
            let request = m.request()?;
            if m.include_directional_transfers {
                compare_with_directional_transfers(&request)
            } else {
                compare(&request)
            }
            .map(|r| report_value(&m.case_id, &r))
        }
        BundleManifest::Actions(m) => {
            let request = m.request()?;
            if m.include_directional_transfers {
                compare_actions_with_directional_transfers(&request)
            } else {
                compare_actions(&request)
            }
            .map(|r| report_scenarios(&m.case_id, &r.scenarios))
        }
    };
    let failed = result.is_err();
    let report = match result {
        Ok(r) => r,
        Err(e) => {
            json!({"schema_version":1,"case_id":manifest.case_id(),"status":"request_failed","clinical_validation":false,"error":e.to_string()})
        }
    };
    let mut report_bytes = serde_json::to_vec(&report)?;
    report_bytes.push(b'\n');
    if report_bytes.len() as u64 > MAX_REPORT {
        return Err("report exceeds output limit".into());
    }
    let input_sha = sha256(manifest_bytes);
    let report_sha = sha256(&report_bytes);
    let replay_matches = replay_expected.map(|expected| expected == report_sha);
    let record = RunRecord {
        schema_version: 1,
        case_id: manifest.case_id().to_owned(),
        status: if failed {
            "request_failed"
        } else {
            "completed"
        }
        .into(),
        executable_sha256: executable_sha256.into(),
        package_version: env!("CARGO_PKG_VERSION").into(),
        solver_version: hemo_solver_0d::SOLVER_VERSION.into(),
        os: std::env::consts::OS.into(),
        architecture: std::env::consts::ARCH.into(),
        cpu_model: cpu_model(),
        wall_seconds: started.elapsed().as_secs_f64(),
        manifest_sha256: input_sha.clone(),
        report_sha256: report_sha.clone(),
        replay_of_report_sha256: replay_expected.map(str::to_owned),
        report_bitwise_matches: replay_matches,
    };
    let mut record_bytes = serde_json::to_vec_pretty(&record)?;
    record_bytes.push(b'\n');
    let checksums = Checksums {
        schema_version: 1,
        manifest_sha256: input_sha,
        report_sha256: report_sha,
        run_sha256: sha256(&record_bytes),
    };
    let mut checks_bytes = serde_json::to_vec_pretty(&checksums)?;
    checks_bytes.push(b'\n');
    write_new(&output.join("manifest.json"), manifest_bytes)?;
    write_new(&output.join("report.json"), &report_bytes)?;
    write_new(&output.join("run.json"), &record_bytes)?;
    write_new(&output.join("checksums.json"), &checks_bytes)?;
    Ok(BundleResult {
        request_failed: failed,
        replay_matches,
    })
}
fn valid_sha(v: &str) -> bool {
    v.len() == 64
        && v.bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
}

fn cpu_model() -> Option<String> {
    let bytes = read_bounded(Path::new("/proc/cpuinfo"), MAX_RECORD).ok()?;
    let text = std::str::from_utf8(&bytes).ok()?;
    text.lines()
        .filter_map(|line| line.split_once(':'))
        .find_map(|(key, value)| {
            if key.trim() == "model name" && !value.trim().is_empty() {
                Some(value.trim().chars().take(256).collect())
            } else {
                None
            }
        })
}

/// Check fixed-file hashes and basic schema consistency. This does not verify
/// authenticity, external provenance or the scientific validity of the data.
pub fn verify_bundle(path: &Path) -> AnyResult<RunRecord> {
    let checks: Checksums =
        serde_json::from_slice(&read_bounded(&path.join("checksums.json"), MAX_RECORD)?)?;
    let manifest_bytes = read_bounded(&path.join("manifest.json"), MAX_INPUT)?;
    let report_bytes = read_bounded(&path.join("report.json"), MAX_REPORT)?;
    let record_bytes = read_bounded(&path.join("run.json"), MAX_RECORD)?;
    if checks.schema_version != 1
        || sha256(&manifest_bytes) != checks.manifest_sha256
        || sha256(&report_bytes) != checks.report_sha256
        || sha256(&record_bytes) != checks.run_sha256
    {
        return Err("bundle checksum mismatch".into());
    }
    let manifest = BundleManifest::parse(&manifest_bytes)?;
    manifest.validate_request()?;
    let record: RunRecord = serde_json::from_slice(&record_bytes)?;
    let report: Value = serde_json::from_slice(&report_bytes)?;
    if record.schema_version != 1
        || record.case_id != manifest.case_id()
        || record.manifest_sha256 != checks.manifest_sha256
        || record.report_sha256 != checks.report_sha256
        || !valid_sha(&record.executable_sha256)
        || !record.wall_seconds.is_finite()
        || record.wall_seconds < 0.0
        || !matches!(record.status.as_str(), "completed" | "request_failed")
        || report.get("schema_version").and_then(Value::as_u64) != Some(1)
        || report.get("case_id").and_then(Value::as_str) != Some(manifest.case_id())
        || report.get("status").and_then(Value::as_str) != Some(record.status.as_str())
        || record.replay_of_report_sha256.is_some() != record.report_bitwise_matches.is_some()
        || record
            .replay_of_report_sha256
            .as_deref()
            .is_some_and(|v| !valid_sha(v))
        || record
            .replay_of_report_sha256
            .as_ref()
            .zip(record.report_bitwise_matches)
            .is_some_and(|(expected, matched)| (expected == &record.report_sha256) != matched)
        || report.get("clinical_validation").and_then(Value::as_bool) != Some(false)
    {
        return Err("bundle schema mismatch".into());
    }
    Ok(record)
}
pub fn read_manifest(path: &Path) -> AnyResult<Vec<u8>> {
    read_bounded(path, MAX_INPUT)
}
