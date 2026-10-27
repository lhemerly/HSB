//! Schemas for the stateless service response. Numerical values are SI.
use super::sensitivity::Metric;
use super::{ActionManifest, Manifest};
use schemars::JsonSchema;

#[allow(dead_code)]
#[derive(JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ServiceResponse {
    manifest: Manifest,
    normalized_manifest_sha256: String,
    solver_version: String,
    report: Report,
}

#[allow(dead_code)]
#[derive(JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ServiceSensitivityResponse {
    comparison: ServiceResponse,
    sensitivity: SensitivityReport,
}
#[allow(dead_code)]
#[derive(JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ServiceActionResponse {
    manifest: ActionManifest,
    normalized_manifest_sha256: String,
    solver_version: String,
    report: Report,
}
#[allow(dead_code)]
#[derive(JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ServiceActionSensitivityResponse {
    comparison: ServiceActionResponse,
    sensitivity: SensitivityReport,
}
#[allow(dead_code)]
#[derive(JsonSchema)]
#[serde(deny_unknown_fields)]
struct SensitivityReport {
    schema_version: u32,
    case_id: String,
    clinical_validation: bool,
    interpretation: String,
    scenario_ids: Vec<String>,
    candidates: Vec<SensitivityCandidate>,
}
#[allow(dead_code)]
#[derive(JsonSchema)]
#[serde(deny_unknown_fields)]
struct SensitivityCandidate {
    candidate_id: String,
    metrics: Vec<SensitivityMetric>,
}
#[allow(dead_code)]
#[derive(JsonSchema)]
#[serde(deny_unknown_fields)]
struct SensitivityMetric {
    metric: Metric,
    unit: String,
    scenario_pairs: Vec<SensitivityPair>,
    complete: bool,
    paired_difference_envelope: Option<SensitivityEnvelope>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    change_summary: Option<ChangeSummary>,
}
#[allow(dead_code)]
#[derive(JsonSchema)]
#[serde(deny_unknown_fields)]
struct SensitivityPair {
    scenario_id: String,
    baseline_status: String,
    candidate_status: String,
    baseline: Option<f64>,
    candidate: Option<f64>,
    difference: Option<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    baseline_metric_status: Option<String>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    candidate_metric_status: Option<String>,
    // Outer Option indicates the field is omitted; inner Option represents null.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    change_class: Option<Option<String>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    baseline_volume_change_m3: Option<Option<f64>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    candidate_volume_change_m3: Option<Option<f64>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    sample_count: Option<usize>,
}
#[allow(dead_code)]
#[derive(JsonSchema)]
#[serde(deny_unknown_fields)]
struct SensitivityEnvelope {
    minimum: f64,
    minimum_scenario_id: String,
    maximum: f64,
    maximum_scenario_id: String,
}
#[allow(dead_code)]
#[derive(JsonSchema)]
#[serde(deny_unknown_fields)]
struct ChangeSummary {
    tolerance: f64,
    unit: String,
    above_tolerance: usize,
    below_tolerance: usize,
    within_tolerance: usize,
    unavailable: usize,
    classification: Option<String>,
}
#[allow(dead_code)]
#[derive(JsonSchema)]
#[serde(deny_unknown_fields)]
struct Report {
    schema_version: u32,
    case_id: String,
    status: String,
    clinical_validation: bool,
    scenarios: Vec<Scenario>,
}
#[allow(dead_code)]
#[derive(JsonSchema)]
#[serde(deny_unknown_fields)]
struct Scenario {
    scenario_id: String,
    baseline: Outcome,
    candidates: Vec<Candidate>,
}
#[allow(dead_code)]
#[derive(JsonSchema)]
#[serde(deny_unknown_fields)]
struct Candidate {
    candidate_id: String,
    outcome: Outcome,
    difference: Option<Difference>,
}
#[allow(dead_code)]
#[derive(JsonSchema)]
#[serde(tag = "status", rename_all = "snake_case", deny_unknown_fields)]
enum Outcome {
    PassedNumericalChecks { data: RunData },
    RejectedNumerically { data: RunData },
    Failed { error: String },
}
#[allow(dead_code)]
#[derive(JsonSchema)]
#[serde(deny_unknown_fields)]
struct RunData {
    checks: Checks,
    summary: Summary,
    trajectory: Trajectory,
}
#[allow(dead_code)]
#[derive(JsonSchema)]
#[serde(deny_unknown_fields)]
struct Checks {
    passed: bool,
    relative_volume_drift: f64,
    periodic_volume_difference: f64,
    node_balance_tolerance_fraction: f64,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    directional_tolerance_fraction: Option<f64>,
}
#[allow(dead_code)]
#[derive(JsonSchema)]
#[serde(deny_unknown_fields)]
struct DirectionalMeans {
    forward_m3_s: Vec<f64>,
    reverse_m3_s: Vec<f64>,
}
#[allow(dead_code)]
#[derive(JsonSchema)]
#[serde(deny_unknown_fields)]
struct DirectionalTrace {
    cumulative_forward_m3: Vec<Vec<f64>>,
    cumulative_reverse_m3: Vec<Vec<f64>>,
}
#[allow(dead_code)]
#[derive(JsonSchema)]
#[serde(deny_unknown_fields)]
struct Summary {
    cycle_start_s: f64,
    cycle_end_s: f64,
    mean_connection_flow_m3_s: Vec<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    directional: Option<DirectionalMeans>,
    sampled_pressure_range_pa: Vec<[f64; 2]>,
    final_volume_m3: Vec<f64>,
}
#[allow(dead_code)]
#[derive(JsonSchema)]
#[serde(deny_unknown_fields)]
struct Difference {
    mean_connection_flow_m3_s: Vec<f64>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    directional: Option<DirectionalMeans>,
    sampled_pressure_range_pa: Vec<[f64; 2]>,
    final_volume_m3: Vec<f64>,
}
#[allow(dead_code)]
#[derive(JsonSchema)]
#[serde(deny_unknown_fields)]
struct Trajectory {
    times_seconds: Vec<f64>,
    volumes_m3: Vec<Vec<f64>>,
    cumulative_transfer_m3: Vec<Vec<f64>>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    directional: Option<DirectionalTrace>,
    accepted_steps: usize,
    rejected_steps: usize,
}
