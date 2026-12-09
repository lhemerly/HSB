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
use std::{
    collections::{BTreeMap, BTreeSet},
    sync::Arc,
};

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

/// A caller-selected configuration, not a probability distribution.
pub struct AssumptionScenario {
    pub name: String,
    pub configuration: NetworkConfiguration,
}

/// At most this many pairs (twice as many simulation runs) can be prepared.
pub const MAX_ASSUMPTION_SCENARIOS: usize = 8;

/// A study owns all pairs and returns no partial result on error or cancellation.
pub struct ComparisonStudyJob {
    scenarios: Vec<(String, ComparisonJob)>,
}

#[derive(Clone)]
pub struct ComparisonStudyCancellation {
    pairs: Vec<ComparisonCancellation>,
}

impl ComparisonStudyCancellation {
    pub fn cancel(&self) {
        for pair in &self.pairs {
            pair.cancel();
        }
    }

    pub fn is_cancelled(&self) -> bool {
        self.pairs.iter().any(ComparisonCancellation::is_cancelled)
    }
}

pub struct AssumptionScenarioResult {
    pub name: String,
    pub comparison: ComparisonResult,
}

/// Extrema over the caller's finite set, not confidence or prediction bounds.
#[derive(Debug, Clone, Copy)]
pub struct TerminalChangeRange {
    pub terminal: TerminalId,
    pub minimum_pressure_change_pa: f64,
    pub maximum_pressure_change_pa: f64,
    pub minimum_outward_flow_change_m3_s: f64,
    pub maximum_outward_flow_change_m3_s: f64,
}

pub struct ComparisonStudyResult {
    pub scenarios: Vec<AssumptionScenarioResult>,
    pub terminal_ranges: Vec<TerminalChangeRange>,
}

impl DigitalTwin {
    /// Prepare 1 to 8 named assumption scenarios against one intervention
    /// revision. Each pair shares a configuration internally; all pairs share
    /// the same source and candidate anatomy snapshots. Runs are sequential,
    /// subject to each job's existing limits, and results are kept in memory.
    pub fn prepare_comparison_study(
        &self,
        engine: &InterventionEngine<'_>,
        actions: &[Intervention],
        scenarios: Vec<AssumptionScenario>,
    ) -> Result<ComparisonStudyJob> {
        self.prepare_comparison_study_validated(engine, actions, scenarios, |_, _| Ok(()))
    }

    /// Validate the shared baseline and candidate revisions once before any
    /// scenario simulation is reserved. Validation has no persistence effect.
    pub fn prepare_comparison_study_validated(
        &self,
        engine: &InterventionEngine<'_>,
        actions: &[Intervention],
        scenarios: Vec<AssumptionScenario>,
        validate: impl FnOnce(&AnatomyRevision, &AnatomyRevision) -> hemo_core::Result<()>,
    ) -> Result<ComparisonStudyJob> {
        if scenarios.is_empty() || scenarios.len() > MAX_ASSUMPTION_SCENARIOS {
            return Err(Error::InvalidInput("comparison study scenario count").into());
        }
        let mut names = BTreeSet::new();
        for scenario in &scenarios {
            if scenario.name.is_empty()
                || scenario.name.len() > 48
                || !scenario
                    .name
                    .bytes()
                    .all(|b| b.is_ascii_alphanumeric() || b == b'_' || b == b'-')
                || !names.insert(&scenario.name)
            {
                return Err(Error::InvalidInput("comparison study scenario name").into());
            }
        }
        let mut scenarios = scenarios.into_iter();
        let first = scenarios
            .next()
            .ok_or(Error::InvalidInput("comparison study scenario count"))?;
        let template =
            self.prepare_comparison_inner(engine, actions, Some(first.configuration), validate)?;
        let mut prepared = Vec::with_capacity(scenarios.len() + 1);
        for scenario in scenarios {
            prepared.push((
                scenario.name,
                template.with_configuration(scenario.configuration)?,
            ));
        }
        prepared.insert(0, (first.name, template));
        Ok(ComparisonStudyJob {
            scenarios: prepared,
        })
    }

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
    fn with_configuration(&self, configuration: NetworkConfiguration) -> Result<Self> {
        let mut baseline = self.baseline.comparison_snapshot()?;
        baseline.reconfigure(configuration)?;
        let configuration = baseline.configuration().clone();
        let candidate_configuration =
            configuration.for_revision(&self.baseline_revision, &self.candidate_revision)?;
        let mut candidate = self.candidate.comparison_snapshot()?;
        candidate.reconfigure(candidate_configuration)?;
        let baseline_job = baseline.prepare_simulation()?;
        let candidate_job = candidate.prepare_simulation()?;
        Ok(Self {
            source_twin: self.source_twin,
            source_revision: self.source_revision,
            source_generation: self.source_generation,
            configuration,
            baseline_revision: self.baseline_revision.clone(),
            candidate_revision: self.candidate_revision.clone(),
            baseline,
            candidate,
            baseline_job,
            candidate_job,
            terminals: self.terminals.clone(),
        })
    }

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

impl ComparisonStudyJob {
    pub fn cancellation_handle(&self) -> ComparisonStudyCancellation {
        ComparisonStudyCancellation {
            pairs: self
                .scenarios
                .iter()
                .map(|(_, job)| job.cancellation_handle())
                .collect(),
        }
    }

    /// Execute all pairs in input order; no results are returned on failure.
    pub fn execute(self, request: SimulationRequest) -> Result<ComparisonStudyResult> {
        let cancellation = self.cancellation_handle();
        let mut scenarios = Vec::with_capacity(self.scenarios.len());
        for (name, job) in self.scenarios {
            if cancellation.is_cancelled() {
                return Err(Error::Cancelled.into());
            }
            scenarios.push(AssumptionScenarioResult {
                name,
                comparison: job.execute(request)?,
            });
        }
        if cancellation.is_cancelled() {
            return Err(Error::Cancelled.into());
        }
        let first = &scenarios[0].comparison;
        let mut ranges = BTreeMap::new();
        for (i, t) in first.terminals.iter().enumerate() {
            if i % 4096 == 0 && cancellation.is_cancelled() {
                return Err(Error::Cancelled.into());
            }
            if ranges
                .insert(
                    t.terminal,
                    TerminalChangeRange {
                        terminal: t.terminal,
                        minimum_pressure_change_pa: t.pressure_change_pa,
                        maximum_pressure_change_pa: t.pressure_change_pa,
                        minimum_outward_flow_change_m3_s: t.outward_flow_change_m3_s,
                        maximum_outward_flow_change_m3_s: t.outward_flow_change_m3_s,
                    },
                )
                .is_some()
            {
                return Err(Error::InvalidInput("comparison study duplicate terminal").into());
            }
        }
        for scenario in scenarios.iter().skip(1) {
            if cancellation.is_cancelled() {
                return Err(Error::Cancelled.into());
            }
            let result = &scenario.comparison;
            if result.source_twin != first.source_twin
                || result.source_revision != first.source_revision
                || result.source_generation != first.source_generation
                || result.candidate_revision.id() != first.candidate_revision.id()
                || result.terminals.len() != ranges.len()
            {
                return Err(Error::InvalidInput("comparison study scenario mismatch").into());
            }
            matching_window(&first.baseline.frames, &result.baseline.frames)?;
            let mut seen = BTreeSet::new();
            for (i, t) in result.terminals.iter().enumerate() {
                if i % 4096 == 0 && cancellation.is_cancelled() {
                    return Err(Error::Cancelled.into());
                }
                if !seen.insert(t.terminal) {
                    return Err(Error::InvalidInput("comparison study duplicate terminal").into());
                }
                let range = ranges
                    .get_mut(&t.terminal)
                    .ok_or(Error::InvalidInput("comparison study terminal mismatch"))?;
                range.minimum_pressure_change_pa =
                    range.minimum_pressure_change_pa.min(t.pressure_change_pa);
                range.maximum_pressure_change_pa =
                    range.maximum_pressure_change_pa.max(t.pressure_change_pa);
                range.minimum_outward_flow_change_m3_s = range
                    .minimum_outward_flow_change_m3_s
                    .min(t.outward_flow_change_m3_s);
                range.maximum_outward_flow_change_m3_s = range
                    .maximum_outward_flow_change_m3_s
                    .max(t.outward_flow_change_m3_s);
            }
        }
        if cancellation.is_cancelled() {
            return Err(Error::Cancelled.into());
        }
        Ok(ComparisonStudyResult {
            scenarios,
            terminal_ranges: ranges.into_values().collect(),
        })
    }
}

pub(crate) fn matching_window(a: &[NetworkFrame], b: &[NetworkFrame]) -> Result<(f64, f64)> {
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
            if visited.is_multiple_of(4096) && cancellation.baseline.is_cancelled() {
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
