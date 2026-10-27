//! Schemas for the stateless service response. Numerical values are SI.
use super::Manifest;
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
