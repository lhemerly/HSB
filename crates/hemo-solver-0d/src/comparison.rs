//! Bounded, reproducible comparisons of explicitly specified 0D circuits.
//!
//! A numerical pass is not physiological, anatomical or clinical validation.
use crate::{
    IntegratorOptions,
    circuit::{ClosedLoop, PressureLaw, TransferTrajectory},
};
use hemo_core::{Error, Result, Volume, boundary::FlowRestriction, error::positive};
use std::collections::HashSet;

#[derive(Debug, Clone)]
pub struct Scenario {
    pub id: String,
    pub baseline: ClosedLoop,
    pub initial_volumes: Vec<Volume>,
}
#[derive(Debug, Clone)]
pub struct Candidate {
    pub id: String,
    /// Index in each scenario's original connection list.
    pub connection_index: usize,
    pub restriction: FlowRestriction,
}
#[derive(Debug, Clone, Copy)]
pub struct NumericalLimits {
    pub maximum_relative_volume_drift: f64,
    pub maximum_periodic_volume_difference: f64,
    pub periodic_volume_floor_m3: f64,
    pub node_balance_absolute_m3: f64,
    pub node_balance_relative: f64,
}
#[derive(Debug, Clone, Copy)]
pub struct ComparisonPlan {
    pub period_s: f64,
    pub cycles: usize,
    pub samples_per_cycle: usize,
    pub integrator: IntegratorOptions,
    pub limits: NumericalLimits,
}
#[derive(Debug, Clone)]
pub struct ComparisonRequest {
    pub scenarios: Vec<Scenario>,
    pub candidates: Vec<Candidate>,
    pub plan: ComparisonPlan,
}

/// Explicit candidate transformations supported by the extended native API.
#[derive(Debug, Clone, Copy)]
pub enum CandidateAction {
    RestrictConnection {
        connection_index: usize,
        restriction: FlowRestriction,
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
impl CandidateAction {
    /// Apply the declared action to an independent copy of a scenario model.
    pub fn apply(self, baseline: &ClosedLoop) -> Result<ClosedLoop> {
        match self {
            Self::RestrictConnection {
                connection_index,
                restriction,
            } => baseline.with_restricted_connection(connection_index, restriction),
            Self::ScaleChamberElastance {
                compartment_index,
                minimum_multiplier,
                maximum_multiplier,
            } => baseline.with_scaled_chamber_elastance(
                compartment_index,
                minimum_multiplier,
                maximum_multiplier,
            ),
            Self::ScaleVascularCompliance {
                compartment_index,
                multiplier,
            } => baseline.with_scaled_vascular_compliance(compartment_index, multiplier),
        }
    }
    fn closed_connection(self) -> Option<usize> {
        match self {
            Self::RestrictConnection {
                connection_index,
                restriction: FlowRestriction::Closed,
            } => Some(connection_index),
            _ => None,
        }
    }
}
#[derive(Debug, Clone)]
pub struct ActionCandidate {
    pub id: String,
    pub action: CandidateAction,
}
#[derive(Debug, Clone)]
pub struct ActionComparisonRequest {
    pub scenarios: Vec<Scenario>,
    pub candidates: Vec<ActionCandidate>,
    pub plan: ComparisonPlan,
}
#[derive(Debug, Clone)]
pub struct ActionComparisonReport {
    /// Exact scenarios, actions and plan used to compute these results.
    pub request: ActionComparisonRequest,
    pub scenarios: Vec<ScenarioReport>,
}
#[derive(Debug, Clone)]
pub struct Checks {
    pub relative_volume_drift: f64,
    pub periodic_volume_difference: f64,
    /// Maximum residual divided by its interval-specific allowed residual.
    pub node_balance_tolerance_fraction: f64,
    /// Worst negative directional interval transfer divided by its tolerance.
    pub directional_tolerance_fraction: Option<f64>,
    pub passed: bool,
}
#[derive(Debug, Clone)]
pub struct Summary {
    pub cycle_start_s: f64,
    pub cycle_end_s: f64,
    /// Net signed mean; connection index is that of the baseline graph.
    pub mean_connection_flow_m3_s: Vec<f64>,
    /// Gross final-cycle means, in original connection order, when requested.
    pub directional: Option<DirectionalMeans>,
    /// Min and max over the recorded cycle samples, not continuous extrema.
    pub sampled_pressure_range_pa: Vec<[f64; 2]>,
    pub final_volume_m3: Vec<f64>,
}
#[derive(Debug, Clone)]
pub struct DirectionalMeans {
    pub forward_m3_s: Vec<f64>,
    pub reverse_m3_s: Vec<f64>,
}
#[derive(Debug, Clone)]
pub struct DirectionalTrace {
    pub cumulative_forward_m3: Vec<Vec<f64>>,
    pub cumulative_reverse_m3: Vec<Vec<f64>>,
}
#[derive(Debug, Clone)]
pub struct RunData {
    pub checks: Checks,
    pub summary: Summary,
    /// Connection indices are the candidate graph's indices after closure.
    pub trajectory: TransferTrajectory,
    /// Gross cumulative traces in the candidate graph's connection order.
    pub directional_trajectory: Option<DirectionalTrace>,
}
#[derive(Debug, Clone)]
pub enum RunOutcome {
    PassedNumericalChecks(RunData),
    RejectedNumerically(RunData),
    Failed(Error),
}
#[derive(Debug, Clone)]
pub struct Difference {
    /// Candidate minus baseline in the original connection order.
    pub mean_connection_flow_m3_s: Vec<f64>,
    pub directional: Option<DirectionalMeans>,
    pub sampled_pressure_range_pa: Vec<[f64; 2]>,
    pub final_volume_m3: Vec<f64>,
}
#[derive(Debug, Clone)]
pub struct CandidateReport {
    pub candidate_id: String,
    pub outcome: RunOutcome,
    /// Absent unless both runs pass every numerical gate.
    pub difference: Option<Difference>,
}
#[derive(Debug, Clone)]
pub struct ScenarioReport {
    pub scenario_id: String,
    pub baseline: RunOutcome,
    pub candidates: Vec<CandidateReport>,
}
#[derive(Debug, Clone)]
pub struct ComparisonReport {
    /// Exact in-memory request, including all scenario models and parameters.
    pub request: ComparisonRequest,
    pub scenarios: Vec<ScenarioReport>,
}

fn validate_ids<'a>(ids: impl Iterator<Item = &'a str>) -> Result<()> {
    let mut seen = HashSet::new();
    for id in ids {
        if id.is_empty() || id.len() > 64 || !seen.insert(id) {
            return Err(Error::InvalidInput("comparison identifiers"));
        }
    }
    Ok(())
}

fn output_times(
    scenarios: &[Scenario],
    candidate_ids: &[&str],
    plan: ComparisonPlan,
    directional: bool,
) -> Result<Vec<f64>> {
    positive(plan.period_s, "comparison period")?;
    plan.integrator.validate()?;
    let limits = plan.limits;
    positive(
        limits.periodic_volume_floor_m3,
        "comparison periodic volume floor",
    )?;
    positive(
        limits.node_balance_absolute_m3,
        "comparison node balance tolerance",
    )?;
    for v in [
        limits.maximum_relative_volume_drift,
        limits.maximum_periodic_volume_difference,
        limits.node_balance_relative,
    ] {
        if !v.is_finite() || !(0.0..=0.1).contains(&v) {
            return Err(Error::InvalidInput("comparison numerical threshold"));
        }
    }
    if !(3..=10_000).contains(&plan.cycles)
        || !(4..=4096).contains(&plan.samples_per_cycle)
        || scenarios.is_empty()
        || candidate_ids.is_empty()
    {
        return Err(Error::InvalidInput("comparison size or schedule"));
    }
    validate_ids(scenarios.iter().map(|v| v.id.as_str()))?;
    validate_ids(candidate_ids.iter().copied())?;
    let runs = scenarios
        .len()
        .checked_mul(candidate_ids.len().saturating_add(1))
        .ok_or(Error::ResourceLimit("comparison run count"))?;
    if runs > 64 || runs.saturating_mul(plan.integrator.maximum_attempts) > 50_000_000 {
        return Err(Error::ResourceLimit("comparison work budget"));
    }
    let first = &scenarios[0].baseline;
    let shape: Vec<_> = first.connections().iter().map(|c| (c.from, c.to)).collect();
    for s in scenarios {
        if s.initial_volumes.len() != first.compartments().len()
            || s.baseline.compartments().len() != first.compartments().len()
            || s.baseline.connections().len() != shape.len()
            || s.baseline
                .connections()
                .iter()
                .zip(&shape)
                .any(|(c, p)| (c.from, c.to) != *p)
        {
            return Err(Error::InvalidInput("comparison scenario topology"));
        }
        for v in &s.initial_volumes {
            positive(v.value, "comparison initial volume")?;
        }
        for c in s.baseline.compartments() {
            let period = match c.pressure_law {
                PressureLaw::Chamber { elastance } => Some(elastance.period.value),
                PressureLaw::AsymmetricChamber { elastance } => Some(elastance.period.value),
                _ => None,
            };
            if period.is_some_and(|p| (p - plan.period_s).abs() > 1e-12 * plan.period_s) {
                return Err(Error::InvalidInput("comparison chamber period"));
            }
        }
    }
    let sample_count = 2 * plan.samples_per_cycle + 2;
    if runs.saturating_mul(sample_count).saturating_mul(
        first
            .compartments()
            .len()
            .saturating_add(shape.len().saturating_mul(if directional { 3 } else { 1 })),
    ) > 5_000_000
    {
        return Err(Error::ResourceLimit("comparison retained trace size"));
    }
    let start = (plan.cycles - 2) as f64 * plan.period_s;
    let mut times = Vec::with_capacity(sample_count);
    times.push(0.);
    times.extend(
        (0..=2 * plan.samples_per_cycle)
            .map(|i| start + i as f64 * plan.period_s / plan.samples_per_cycle as f64),
    );
    if times.iter().any(|x| !x.is_finite()) || times.windows(2).any(|w| w[0] >= w[1]) {
        return Err(Error::InvalidInput("comparison output times"));
    }
    Ok(times)
}

fn evaluate(
    model: &ClosedLoop,
    scenario: &Scenario,
    times: &[f64],
    plan: ComparisonPlan,
    original_edges: usize,
    closed: Option<usize>,
    directional: bool,
) -> Result<RunData> {
    let (trajectory, directional_trajectory) = if directional {
        let d = model.simulate_with_directional_transfers(
            &scenario.initial_volumes,
            times,
            plan.integrator,
        )?;
        let cumulative_transfer_m3 = d
            .cumulative_forward_m3
            .iter()
            .zip(&d.cumulative_reverse_m3)
            .map(|(forward, reverse)| forward.iter().zip(reverse).map(|(a, b)| a - b).collect())
            .collect();
        (
            TransferTrajectory {
                times_seconds: d.times_seconds,
                volumes_m3: d.volumes_m3,
                cumulative_transfer_m3,
                accepted_steps: d.accepted_steps,
                rejected_steps: d.rejected_steps,
            },
            Some(DirectionalTrace {
                cumulative_forward_m3: d.cumulative_forward_m3,
                cumulative_reverse_m3: d.cumulative_reverse_m3,
            }),
        )
    } else {
        (
            model.simulate_with_transfers(&scenario.initial_volumes, times, plan.integrator)?,
            None,
        )
    };
    let n = model.compartments().len();
    let initial_mass: f64 = trajectory.volumes_m3[0].iter().sum();
    if !initial_mass.is_finite() || initial_mass <= 0. {
        return Err(Error::Numerical("comparison total volume"));
    }
    let mut drift: f64 = 0.;
    for volumes in &trajectory.volumes_m3 {
        let mass: f64 = volumes.iter().sum();
        drift = drift.max((mass / initial_mass - 1.).abs());
    }
    let samples = plan.samples_per_cycle;
    let mut periodic: f64 = 0.;
    for k in 0..=samples {
        for j in 0..n {
            let a = trajectory.volumes_m3[1 + k][j];
            let b = trajectory.volumes_m3[1 + samples + k][j];
            periodic = periodic.max(
                (a - b).abs()
                    / a.abs()
                        .max(b.abs())
                        .max(plan.limits.periodic_volume_floor_m3),
            );
        }
    }
    let mut balance: f64 = 0.;
    let mut directional_fraction: f64 = 0.;
    for k in 1..trajectory.times_seconds.len() {
        let before = &trajectory.cumulative_transfer_m3[k - 1];
        let after = &trajectory.cumulative_transfer_m3[k];
        let mut net = vec![0.; n];
        let mut magnitude = 0.;
        for (i, c) in model.connections().iter().enumerate() {
            let q = after[i] - before[i];
            net[c.from] -= q;
            net[c.to] += q;
            magnitude += q.abs();
        }
        let tolerance =
            plan.limits.node_balance_absolute_m3 + plan.limits.node_balance_relative * magnitude;
        if !magnitude.is_finite()
            || !tolerance.is_finite()
            || tolerance <= 0.
            || net.iter().any(|v| !v.is_finite())
        {
            return Err(Error::Numerical("comparison node balance overflow"));
        }
        for (j, net_j) in net.iter().enumerate() {
            let change = trajectory.volumes_m3[k][j] - trajectory.volumes_m3[k - 1][j];
            let residual = (change - net_j).abs() / tolerance;
            if !residual.is_finite() {
                return Err(Error::Numerical("comparison node balance overflow"));
            }
            balance = balance.max(residual);
        }
        if let Some(d) = &directional_trajectory {
            for (before, after) in [
                (&d.cumulative_forward_m3[k - 1], &d.cumulative_forward_m3[k]),
                (&d.cumulative_reverse_m3[k - 1], &d.cumulative_reverse_m3[k]),
            ] {
                for (&a, &b) in before.iter().zip(after) {
                    let fraction = (a - b).max(0.) / tolerance;
                    if !fraction.is_finite() {
                        return Err(Error::Numerical("comparison directional transfer overflow"));
                    }
                    directional_fraction = directional_fraction.max(fraction);
                }
            }
        }
    }
    let start_index = 1 + samples;
    let end_index = trajectory.times_seconds.len() - 1;
    let cycle_start = trajectory.times_seconds[start_index];
    let cycle_end = trajectory.times_seconds[end_index];
    let duration = cycle_end - cycle_start;
    let mut means = Vec::with_capacity(original_edges);
    let mut directional_means = directional.then(|| DirectionalMeans {
        forward_m3_s: Vec::with_capacity(original_edges),
        reverse_m3_s: Vec::with_capacity(original_edges),
    });
    for i in 0..original_edges {
        if closed == Some(i) {
            means.push(0.);
            if let Some(d) = &mut directional_means {
                d.forward_m3_s.push(0.);
                d.reverse_m3_s.push(0.);
            }
            continue;
        }
        let j = if closed.is_some_and(|c| i > c) {
            i - 1
        } else {
            i
        };
        means.push(
            (trajectory.cumulative_transfer_m3[end_index][j]
                - trajectory.cumulative_transfer_m3[start_index][j])
                / duration,
        );
        if let (Some(d), Some(summary)) = (&directional_trajectory, &mut directional_means) {
            summary.forward_m3_s.push(
                (d.cumulative_forward_m3[end_index][j] - d.cumulative_forward_m3[start_index][j])
                    / duration,
            );
            summary.reverse_m3_s.push(
                (d.cumulative_reverse_m3[end_index][j] - d.cumulative_reverse_m3[start_index][j])
                    / duration,
            );
        }
    }
    let mut ranges = vec![[f64::INFINITY, f64::NEG_INFINITY]; n];
    for i in start_index..=end_index {
        let pressure =
            model.pressures_pa(trajectory.times_seconds[i], &trajectory.volumes_m3[i])?;
        for (r, p) in ranges.iter_mut().zip(pressure) {
            r[0] = r[0].min(p);
            r[1] = r[1].max(p);
        }
    }
    if !drift.is_finite()
        || !periodic.is_finite()
        || !balance.is_finite()
        || means.iter().any(|x| !x.is_finite())
        || directional_means.as_ref().is_some_and(|d| {
            d.forward_m3_s
                .iter()
                .chain(&d.reverse_m3_s)
                .any(|x| !x.is_finite())
        })
        || ranges.iter().flatten().any(|x| !x.is_finite())
    {
        return Err(Error::Numerical("comparison nonfinite summary"));
    }
    let checks = Checks {
        relative_volume_drift: drift,
        periodic_volume_difference: periodic,
        node_balance_tolerance_fraction: balance,
        directional_tolerance_fraction: directional.then_some(directional_fraction),
        passed: drift <= plan.limits.maximum_relative_volume_drift
            && periodic <= plan.limits.maximum_periodic_volume_difference
            && balance <= 1.
            && (!directional || directional_fraction <= 1.),
    };
    let summary = Summary {
        cycle_start_s: cycle_start,
        cycle_end_s: cycle_end,
        mean_connection_flow_m3_s: means,
        directional: directional_means,
        sampled_pressure_range_pa: ranges,
        final_volume_m3: trajectory.volumes_m3[end_index].clone(),
    };
    Ok(RunData {
        checks,
        summary,
        trajectory,
        directional_trajectory,
    })
}
fn outcome(result: Result<RunData>) -> RunOutcome {
    match result {
        Ok(v) if v.checks.passed => RunOutcome::PassedNumericalChecks(v),
        Ok(v) => RunOutcome::RejectedNumerically(v),
        Err(e) => RunOutcome::Failed(e),
    }
}
fn difference(a: &Summary, b: &Summary) -> Result<Difference> {
    let d = Difference {
        mean_connection_flow_m3_s: b
            .mean_connection_flow_m3_s
            .iter()
            .zip(&a.mean_connection_flow_m3_s)
            .map(|(b, a)| b - a)
            .collect(),
        directional: match (&a.directional, &b.directional) {
            (Some(a), Some(b)) => Some(DirectionalMeans {
                forward_m3_s: b
                    .forward_m3_s
                    .iter()
                    .zip(&a.forward_m3_s)
                    .map(|(b, a)| b - a)
                    .collect(),
                reverse_m3_s: b
                    .reverse_m3_s
                    .iter()
                    .zip(&a.reverse_m3_s)
                    .map(|(b, a)| b - a)
                    .collect(),
            }),
            (None, None) => None,
            _ => return Err(Error::Numerical("comparison directional mismatch")),
        },
        sampled_pressure_range_pa: b
            .sampled_pressure_range_pa
            .iter()
            .zip(&a.sampled_pressure_range_pa)
            .map(|(b, a)| [b[0] - a[0], b[1] - a[1]])
            .collect(),
        final_volume_m3: b
            .final_volume_m3
            .iter()
            .zip(&a.final_volume_m3)
            .map(|(b, a)| b - a)
            .collect(),
    };
    if d.mean_connection_flow_m3_s
        .iter()
        .chain(&d.final_volume_m3)
        .chain(d.sampled_pressure_range_pa.iter().flatten())
        .any(|x| !x.is_finite())
        || d.directional.as_ref().is_some_and(|v| {
            v.forward_m3_s
                .iter()
                .chain(&v.reverse_m3_s)
                .any(|x| !x.is_finite())
        })
    {
        return Err(Error::Numerical("comparison difference overflow"));
    }
    Ok(d)
}

/// Run prescribed candidates under each scenario's unchanged baseline inputs.
/// Reported passing checks are numerical only, not validated conclusions.
pub fn compare(request: &ComparisonRequest) -> Result<ComparisonReport> {
    compare_inner(request, false)
}

/// Compare the same prescribed cases while retaining gross directional flows.
pub fn compare_with_directional_transfers(request: &ComparisonRequest) -> Result<ComparisonReport> {
    compare_inner(request, true)
}

fn compare_inner(request: &ComparisonRequest, directional: bool) -> Result<ComparisonReport> {
    let candidates: Vec<_> = request
        .candidates
        .iter()
        .map(|candidate| ActionCandidate {
            id: candidate.id.clone(),
            action: CandidateAction::RestrictConnection {
                connection_index: candidate.connection_index,
                restriction: candidate.restriction,
            },
        })
        .collect();
    let scenarios = compare_scenarios(&request.scenarios, &candidates, request.plan, directional)?;
    Ok(ComparisonReport {
        request: request.clone(),
        scenarios,
    })
}

/// Compare explicitly specified connection and chamber-parameter actions.
/// Passing numerical checks does not establish physiological validity.
pub fn compare_actions(request: &ActionComparisonRequest) -> Result<ActionComparisonReport> {
    compare_actions_inner(request, false)
}

/// The same actions, retaining separate gross forward and reverse transfers.
pub fn compare_actions_with_directional_transfers(
    request: &ActionComparisonRequest,
) -> Result<ActionComparisonReport> {
    compare_actions_inner(request, true)
}

fn compare_actions_inner(
    request: &ActionComparisonRequest,
    directional: bool,
) -> Result<ActionComparisonReport> {
    let scenarios = compare_scenarios(
        &request.scenarios,
        &request.candidates,
        request.plan,
        directional,
    )?;
    Ok(ActionComparisonReport {
        request: request.clone(),
        scenarios,
    })
}

fn compare_scenarios(
    scenarios: &[Scenario],
    candidates: &[ActionCandidate],
    plan: ComparisonPlan,
    directional: bool,
) -> Result<Vec<ScenarioReport>> {
    let ids: Vec<_> = candidates.iter().map(|c| c.id.as_str()).collect();
    let times = output_times(scenarios, &ids, plan, directional)?;
    let mut reports = Vec::with_capacity(scenarios.len());
    for scenario in scenarios {
        let edges = scenario.baseline.connections().len();
        let baseline = outcome(evaluate(
            &scenario.baseline,
            scenario,
            &times,
            plan,
            edges,
            None,
            directional,
        ));
        let mut candidate_reports = Vec::with_capacity(candidates.len());
        for candidate in candidates {
            let model = candidate.action.apply(&scenario.baseline);
            let closed = candidate.action.closed_connection();
            let result = model.and_then(|model| {
                evaluate(&model, scenario, &times, plan, edges, closed, directional)
            });
            let candidate_outcome = outcome(result);
            let delta = if let (
                RunOutcome::PassedNumericalChecks(a),
                RunOutcome::PassedNumericalChecks(b),
            ) = (&baseline, &candidate_outcome)
            {
                Some(difference(&a.summary, &b.summary)?)
            } else {
                None
            };
            candidate_reports.push(CandidateReport {
                candidate_id: candidate.id.clone(),
                outcome: candidate_outcome,
                difference: delta,
            });
        }
        reports.push(ScenarioReport {
            scenario_id: scenario.id.clone(),
            baseline,
            candidates: candidate_reports,
        });
    }
    Ok(reports)
}
