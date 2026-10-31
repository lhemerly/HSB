//! Isolated baseline and intervention runs under the same external configuration.
//!
//! These comparisons reset both scenarios to their configured initial states.
//! They do not validate the model, compare interior branch locations, rank
//! interventions, or establish clinical benefit.
use crate::assembly::{NetworkConfiguration, NetworkFrame};
use crate::twin::{
    CancellationHandle, DigitalTwin, Result, SimulationJob, SimulationRequest, SimulationResult,
    TwinId,
};
use hemo_core::Error;
use hemo_intervene::revision::{
    AnatomyRevision, Intervention, InterventionEngine, RevisionId, TerminalId,
};
use std::{collections::BTreeMap, sync::Arc};

#[derive(Debug, Clone, Copy)]
struct TerminalPair {
    id: TerminalId,
    baseline_branch: u32,
    baseline_end: bool,
    candidate_branch: u32,
    candidate_end: bool,
}

/// A prepared comparison owns two independent twins and their reserved jobs.
/// It cannot mutate the source twin. Dropping it cancels its reserved jobs.
pub struct ComparisonJob {
    source_twin: TwinId,
    source_revision: RevisionId,
    source_generation: u64,
    configuration: NetworkConfiguration,
    baseline_revision: AnatomyRevision,
    candidate_revision: AnatomyRevision,
    baseline: DigitalTwin,
    candidate: DigitalTwin,
    baseline_job: SimulationJob,
    candidate_job: SimulationJob,
    terminals: Vec<TerminalPair>,
}

/// A cancellation request applies to both scenario jobs, including the one
/// that has not yet started. Cancellation remains cooperative.
#[derive(Clone)]
pub struct ComparisonCancellation {
    baseline: CancellationHandle,
    candidate: CancellationHandle,
}
impl ComparisonCancellation {
    pub fn cancel(&self) {
        self.baseline.cancel();
        self.candidate.cancel();
    }
    pub fn is_cancelled(&self) -> bool {
        self.baseline.is_cancelled() || self.candidate.is_cancelled()
    }
}

/// Time-weighted terminal means over the complete output window. Flow is
/// positive outward from the network at either end, in cubic metres per second.
#[derive(Debug, Clone, Copy)]
pub struct TerminalComparison {
    pub terminal: TerminalId,
    pub baseline_branch: u32,
    pub baseline_at_end: bool,
    pub candidate_branch: u32,
    pub candidate_at_end: bool,
    pub baseline_mean_pressure_pa: f64,
    pub candidate_mean_pressure_pa: f64,
    pub pressure_change_pa: f64,
    pub baseline_mean_outward_flow_m3_s: f64,
    pub candidate_mean_outward_flow_m3_s: f64,
    pub outward_flow_change_m3_s: f64,
}

/// Both runs are committed only to private scenario twins. Their original
/// frames and numerical diagnostics remain available for review.
pub struct ComparisonResult {
    pub source_twin: TwinId,
    pub source_revision: RevisionId,
    pub source_generation: u64,
    /// The baseline-geometry configuration used for both scenarios before
    /// terminal conditions are remapped to the candidate revision.
    pub configuration: NetworkConfiguration,
    pub baseline_revision: AnatomyRevision,
    pub candidate_revision: AnatomyRevision,
    pub baseline: Arc<SimulationResult>,
    pub candidate: Arc<SimulationResult>,
    pub window_start_s: f64,
    pub window_end_s: f64,
    pub terminals: Vec<TerminalComparison>,
}

impl DigitalTwin {
    /// Prepare independent baseline and candidate scenarios from the current
    /// anatomy, configuration and configured initial conditions. Actions are
    /// applied only to the candidate. Every external terminal must retain its
    /// identity and sealed status, so the same terminal conditions can be
    /// carried across without inventing boundary correspondence. An empty
    /// action list is a reproducibility control.
    pub fn prepare_comparison(
        &self,
        engine: &InterventionEngine<'_>,
        actions: &[Intervention],
    ) -> Result<ComparisonJob> {
        self.prepare_comparison_validated(engine, actions, |_, _| Ok(()))
    }

    /// Validate both private scenario revisions before reserving or running
    /// either simulation. The callback has no implicit persistence side effects.
    pub fn prepare_comparison_validated(
        &self,
        engine: &InterventionEngine<'_>,
        actions: &[Intervention],
        validate: impl FnOnce(&AnatomyRevision, &AnatomyRevision) -> hemo_core::Result<()>,
    ) -> Result<ComparisonJob> {
        self.prepare_comparison_inner(engine, actions, None, validate)
    }

    /// Prepare a pair using an explicit configuration on both scenarios.
    /// The source twin and its current configuration are not changed. The
    /// configuration is interpreted against the source's active anatomy.
    pub fn prepare_comparison_with_configuration(
        &self,
        engine: &InterventionEngine<'_>,
        actions: &[Intervention],
        configuration: NetworkConfiguration,
    ) -> Result<ComparisonJob> {
        self.prepare_comparison_inner(engine, actions, Some(configuration), |_, _| Ok(()))
    }

    fn prepare_comparison_inner(
        &self,
        engine: &InterventionEngine<'_>,
        actions: &[Intervention],
        configuration: Option<NetworkConfiguration>,
        validate: impl FnOnce(&AnatomyRevision, &AnatomyRevision) -> hemo_core::Result<()>,
    ) -> Result<ComparisonJob> {
        let source_twin = self.id();
        let source_revision = self.active_revision().id();
        let source_generation = self.generation();
        let mut baseline = self.comparison_snapshot()?;
        let mut candidate = self.comparison_snapshot()?;
        if let Some(configuration) = configuration {
            baseline.reconfigure(configuration.clone())?;
            candidate.reconfigure(configuration)?;
        }
        let configuration = baseline.configuration().clone();
        if !actions.is_empty() {
            candidate.apply_interventions(engine, actions)?;
        }
        let baseline_revision = baseline.active_revision().clone();
        let candidate_revision = candidate.active_revision().clone();
        let terminals = match_terminals(&baseline_revision, &candidate_revision)?;
        validate(&baseline_revision, &candidate_revision)?;
        let baseline_job = baseline.prepare_simulation()?;
        let candidate_job = candidate.prepare_simulation()?;
        Ok(ComparisonJob {
            source_twin,
            source_revision,
            source_generation,
            configuration,
            baseline_revision,
            candidate_revision,
            baseline,
            candidate,
            baseline_job,
            candidate_job,
            terminals,
        })
    }
}

fn match_terminals(
    baseline: &AnatomyRevision,
    candidate: &AnatomyRevision,
) -> Result<Vec<TerminalPair>> {
    let targets: BTreeMap<_, _> = candidate.terminals().map(|t| (t.id, t)).collect();
    if targets.len() != candidate.terminals().len() || targets.len() != baseline.terminals().len() {
        return Err(Error::InvalidInput("comparison terminal identities changed").into());
    }
    baseline
        .terminals()
        .map(|terminal| {
            let target = targets.get(&terminal.id).ok_or(Error::InvalidInput(
                "comparison terminal identities changed",
            ))?;
            if terminal.sealed != target.sealed {
                return Err(Error::InvalidInput("comparison terminal sealing changed").into());
            }
            Ok(TerminalPair {
                id: terminal.id,
                baseline_branch: terminal.branch_id,
                baseline_end: terminal.at_end,
                candidate_branch: target.branch_id,
                candidate_end: target.at_end,
            })
        })
        .collect()
}

impl ComparisonJob {
    pub fn cancellation_handle(&self) -> ComparisonCancellation {
        ComparisonCancellation {
            baseline: self.baseline_job.cancellation_handle(),
            candidate: self.candidate_job.cancellation_handle(),
        }
    }

    /// Execute both jobs using the same duration, output cadence and resource
    /// limits. No partial comparison is returned if either scenario fails.
    pub fn execute(mut self, request: SimulationRequest) -> Result<ComparisonResult> {
        let cancellation = self.cancellation_handle();
        let baseline = self
            .baseline
            .commit_simulation(self.baseline_job.execute(request))?;
        let candidate = self
            .candidate
            .commit_simulation(self.candidate_job.execute(request))?;
        if baseline.model_kind != candidate.model_kind {
            return Err(Error::InvalidInput("comparison model kind changed").into());
        }
        if cancellation.baseline.is_cancelled() {
            return Err(Error::Cancelled.into());
        }
        let (start, end) = matching_window(&baseline.frames, &candidate.frames)?;
        let baseline_means = means(&baseline.frames, &self.terminals, false, &cancellation)?;
        let candidate_means = means(&candidate.frames, &self.terminals, true, &cancellation)?;
        let mut terminals = Vec::with_capacity(self.terminals.len());
        for (i, pair) in self.terminals.iter().enumerate() {
            if i % 4096 == 0 && cancellation.baseline.is_cancelled() {
                return Err(Error::Cancelled.into());
            }
            let (bp, bq) = baseline_means[i];
            let (cp, cq) = candidate_means[i];
            let dp = cp - bp;
            let dq = cq - bq;
            if !dp.is_finite() || !dq.is_finite() {
                return Err(Error::Numerical("comparison difference overflow").into());
            }
            terminals.push(TerminalComparison {
                terminal: pair.id,
                baseline_branch: pair.baseline_branch,
                baseline_at_end: pair.baseline_end,
                candidate_branch: pair.candidate_branch,
                candidate_at_end: pair.candidate_end,
                baseline_mean_pressure_pa: bp,
                candidate_mean_pressure_pa: cp,
                pressure_change_pa: dp,
                baseline_mean_outward_flow_m3_s: bq,
                candidate_mean_outward_flow_m3_s: cq,
                outward_flow_change_m3_s: dq,
            });
        }
        if cancellation.baseline.is_cancelled() {
            return Err(Error::Cancelled.into());
        }
        Ok(ComparisonResult {
            source_twin: self.source_twin,
            source_revision: self.source_revision,
            source_generation: self.source_generation,
            configuration: self.configuration,
            baseline_revision: self.baseline_revision,
            candidate_revision: self.candidate_revision,
            baseline,
            candidate,
            window_start_s: start,
            window_end_s: end,
            terminals,
        })
    }
}

fn matching_window(a: &[NetworkFrame], b: &[NetworkFrame]) -> Result<(f64, f64)> {
    if a.len() < 2 || a.len() != b.len() {
        return Err(Error::InvalidInput("comparison frame counts differ").into());
    }
    for (left, right) in a.iter().zip(b) {
        let (x, y) = (left.time_seconds, right.time_seconds);
        if !x.is_finite() || !y.is_finite() || (x - y).abs() > 1e-12 * x.abs().max(y.abs()).max(1.)
        {
            return Err(Error::InvalidInput("comparison sample times differ").into());
        }
    }
    let start = a[0].time_seconds;
    let end = a.last().expect("nonempty").time_seconds;
    if end <= start {
        return Err(Error::InvalidInput("comparison empty window").into());
    }
    Ok((start, end))
}

// Build a terminal index once, then visit each saved branch record once per
// frame. This bounds analysis work by the already-admitted frame records and
// avoids a terminal-by-branch nested scan on large networks.
fn means(
    frames: &[NetworkFrame],
    pairs: &[TerminalPair],
    candidate: bool,
    cancellation: &ComparisonCancellation,
) -> Result<Vec<(f64, f64)>> {
    let mut indices = BTreeMap::new();
    for (i, pair) in pairs.iter().enumerate() {
        let key = if candidate {
            (pair.candidate_branch, pair.candidate_end)
        } else {
            (pair.baseline_branch, pair.baseline_end)
        };
        if indices.insert(key, i).is_some() {
            return Err(Error::InvalidInput("comparison duplicate terminal").into());
        }
    }
    let mut prior = vec![(0., 0.); pairs.len()];
    let mut sums = vec![(0., 0.); pairs.len()];
    let mut seen = vec![false; pairs.len()];
    let mut visited = 0usize;
    for (frame_index, frame) in frames.iter().enumerate() {
        seen.fill(false);
        let dt = if frame_index == 0 {
            0.
        } else {
            let dt = frame.time_seconds - frames[frame_index - 1].time_seconds;
            if !dt.is_finite() || dt <= 0. {
                return Err(Error::InvalidInput("comparison time order").into());
            }
            dt
        };
        for branch in &frame.branches {
            visited = visited.wrapping_add(1);
            if visited % 4096 == 0 && cancellation.baseline.is_cancelled() {
                return Err(Error::Cancelled.into());
            }
            for end in [false, true] {
                if let Some(&i) = indices.get(&(branch.branch_id, end)) {
                    if seen[i] {
                        return Err(Error::InvalidInput("comparison duplicate branch").into());
                    }
                    seen[i] = true;
                    let (p, q) = if end {
                        (branch.outlet_pressure.value, branch.outlet_flow.value)
                    } else {
                        (branch.inlet_pressure.value, -branch.inlet_flow.value)
                    };
                    if !p.is_finite() || !q.is_finite() {
                        return Err(Error::Numerical("comparison terminal value").into());
                    }
                    if frame_index > 0 {
                        sums[i].0 += dt * (0.5 * prior[i].0 + 0.5 * p);
                        sums[i].1 += dt * (0.5 * prior[i].1 + 0.5 * q);
                    }
                    prior[i] = (p, q);
                }
            }
        }
        if seen.iter().any(|v| !v) {
            return Err(Error::InvalidInput("comparison terminal branch missing").into());
        }
    }
    let duration = frames.last().expect("validated frames").time_seconds - frames[0].time_seconds;
    for (p, q) in &mut sums {
        *p /= duration;
        *q /= duration;
        if !p.is_finite() || !q.is_finite() {
            return Err(Error::Numerical("comparison mean overflow").into());
        }
    }
    Ok(sums)
}
