//! Shared bounded repair-comparison records for application adapters.
use hemo_dataset::comparison::PublishedPairReceipt;
use hemo_intervene::revision::TerminalId;
use hemo_lifecycle::{ManagedComparisonOutcome, ManagedComparisonStatus};
use hemo_twin_state::{comparison::ComparisonResult, twin::SimulationResult};
use schemars::JsonSchema;
use serde::Serialize;
use uuid::Uuid;

#[derive(Serialize, JsonSchema)]
#[serde(tag = "state", rename_all = "snake_case")]
pub enum ComparisonState {
    Idle,
    Running { job_id: Uuid },
    Pending { pair_id: Uuid },
    Published { pair_id: Uuid },
}
impl From<ManagedComparisonStatus> for ComparisonState {
    fn from(s: ManagedComparisonStatus) -> Self {
        match s {
            ManagedComparisonStatus::Idle => Self::Idle,
            ManagedComparisonStatus::Running { job_id } => Self::Running { job_id },
            ManagedComparisonStatus::Pending { pair_id } => Self::Pending { pair_id },
            ManagedComparisonStatus::Published { pair_id } => Self::Published { pair_id },
        }
    }
}
impl From<ManagedComparisonOutcome> for ComparisonState {
    fn from(outcome: ManagedComparisonOutcome) -> Self {
        match outcome {
            ManagedComparisonOutcome::Pending { pair_id } => Self::Pending { pair_id },
            ManagedComparisonOutcome::Published { receipt, .. } => Self::Published {
                pair_id: receipt.pair.pair_id,
            },
        }
    }
}

#[derive(Serialize, JsonSchema)]
pub struct TerminalResult {
    #[schemars(with = "Uuid")]
    terminal_id: TerminalId,
    baseline_branch: u32,
    baseline_at_end: bool,
    candidate_branch: u32,
    candidate_at_end: bool,
    baseline_mean_pressure_pa: f64,
    candidate_mean_pressure_pa: f64,
    pressure_change_pa: f64,
    baseline_mean_outward_flow_m3_s: f64,
    candidate_mean_outward_flow_m3_s: f64,
    outward_flow_change_m3_s: f64,
}
#[derive(Serialize, JsonSchema)]
pub struct ScenarioDiagnostics {
    frame_count: usize,
    accepted_steps: usize,
    attempted_steps: usize,
    external_volume_in_m3: f64,
    distal_volume_out_m3: f64,
    summed_volume_balance_error_m3: f64,
    total_circulation_volume_change_m3: Option<f64>,
}
impl From<&SimulationResult> for ScenarioDiagnostics {
    fn from(run: &SimulationResult) -> Self {
        Self {
            frame_count: run.frames.len(),
            accepted_steps: run.accepted_steps,
            attempted_steps: run.attempted_steps,
            external_volume_in_m3: run.external_volume_in_m3,
            distal_volume_out_m3: run.distal_volume_out_m3,
            summed_volume_balance_error_m3: run.summed_volume_balance_error_m3,
            total_circulation_volume_change_m3: run.total_circulation_volume_change_m3,
        }
    }
}
#[derive(Serialize, JsonSchema)]
pub struct ComparisonPage {
    pair_id: Uuid,
    source_twin_id: Uuid,
    source_revision_id: Uuid,
    source_generation: u64,
    baseline_run_id: Uuid,
    candidate_run_id: Uuid,
    candidate_revision_id: Uuid,
    baseline_case_id: Uuid,
    candidate_case_id: Uuid,
    model: &'static str,
    window_start_seconds: f64,
    window_end_seconds: f64,
    baseline_diagnostics: ScenarioDiagnostics,
    candidate_diagnostics: ScenarioDiagnostics,
    total_terminals: usize,
    offset: usize,
    next_offset: Option<usize>,
    terminals: Vec<TerminalResult>,
}
impl ComparisonPage {
    /// Construct at most 100 terminal records from an already verified pair.
    pub fn new(
        result: &ComparisonResult,
        receipt: &PublishedPairReceipt,
        offset: usize,
        limit: usize,
    ) -> Option<Self> {
        let total = result.terminals.len();
        if !(1..=100).contains(&limit) || offset > total {
            return None;
        }
        let end = offset.saturating_add(limit).min(total);
        let terminals = result.terminals[offset..end]
            .iter()
            .map(|t| TerminalResult {
                terminal_id: t.terminal,
                baseline_branch: t.baseline_branch,
                baseline_at_end: t.baseline_at_end,
                candidate_branch: t.candidate_branch,
                candidate_at_end: t.candidate_at_end,
                baseline_mean_pressure_pa: t.baseline_mean_pressure_pa,
                candidate_mean_pressure_pa: t.candidate_mean_pressure_pa,
                pressure_change_pa: t.pressure_change_pa,
                baseline_mean_outward_flow_m3_s: t.baseline_mean_outward_flow_m3_s,
                candidate_mean_outward_flow_m3_s: t.candidate_mean_outward_flow_m3_s,
                outward_flow_change_m3_s: t.outward_flow_change_m3_s,
            })
            .collect();
        Some(Self {
            pair_id: receipt.pair.pair_id,
            source_twin_id: result.source_twin.as_uuid(),
            source_revision_id: result.source_revision.as_uuid(),
            source_generation: result.source_generation,
            baseline_run_id: result.baseline.run_id,
            candidate_run_id: result.candidate.run_id,
            candidate_revision_id: result.candidate_revision.id().as_uuid(),
            baseline_case_id: receipt.baseline.case_id,
            candidate_case_id: receipt.candidate.case_id,
            model: result.baseline.model_kind.as_str(),
            window_start_seconds: result.window_start_s,
            window_end_seconds: result.window_end_s,
            baseline_diagnostics: result.baseline.as_ref().into(),
            candidate_diagnostics: result.candidate.as_ref().into(),
            total_terminals: total,
            offset,
            next_offset: (end < total).then_some(end),
            terminals,
        })
    }
}
