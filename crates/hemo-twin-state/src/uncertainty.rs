//! Discrete, caller-specified uncertainty over completed matched studies.
//!
//! This is a distribution over the supplied scenarios only. It cannot infer
//! plausible assumptions, model error, or clinical uncertainty.
use crate::{
    comparison::{ComparisonStudyResult, MAX_ASSUMPTION_SCENARIOS, matching_window},
    twin::Result,
};
use hemo_core::Error;
use hemo_intervene::revision::TerminalId;
use std::collections::{BTreeMap, BTreeSet};

/// A probability assigned to the scenario with this exact name.
#[derive(Debug, Clone)]
pub struct ScenarioProbability {
    pub name: String,
    pub probability: f64,
}

/// Population moments and inverse-CDF quantiles of a finite distribution.
#[derive(Debug, Clone, Copy)]
pub struct DiscreteSummary {
    pub mean: f64,
    pub standard_deviation: f64,
    pub quantile_05: f64,
    pub median: f64,
    pub quantile_95: f64,
    /// Probability of a strictly positive change; zero is not positive.
    pub probability_positive: f64,
}

#[derive(Debug, Clone, Copy)]
pub struct TerminalUncertainty {
    pub terminal: TerminalId,
    pub pressure_change_pa: DiscreteSummary,
    pub outward_flow_change_m3_s: DiscreteSummary,
}

/// Caller weights are normalized only within the accepted sum tolerance.
pub struct DiscreteStudyUncertainty {
    pub probabilities: Vec<ScenarioProbability>,
    pub terminals: Vec<TerminalUncertainty>,
}

fn summarize(mut values: Vec<(f64, f64)>) -> Result<DiscreteSummary> {
    let scale = values.iter().map(|(v, _)| v.abs()).fold(0.0, f64::max);
    let scaled_mean = if scale == 0.0 {
        0.0
    } else {
        values.iter().map(|(v, p)| (v / scale) * p).sum::<f64>()
    };
    let variance = if scale == 0.0 {
        0.0
    } else {
        values
            .iter()
            .map(|(v, p)| p * (v / scale - scaled_mean).powi(2))
            .sum::<f64>()
    };
    let mean = scaled_mean * scale;
    let standard_deviation = variance.sqrt() * scale;
    if !mean.is_finite() || !standard_deviation.is_finite() {
        return Err(Error::Numerical("discrete uncertainty overflow").into());
    }
    let probability_positive = values
        .iter()
        .filter(|(v, _)| *v > 0.0)
        .map(|(_, p)| p)
        .sum();
    values.sort_by(|a, b| a.0.total_cmp(&b.0));
    let quantile = |q: f64| {
        let mut cumulative = 0.0;
        for &(v, p) in &values {
            cumulative += p;
            if p > 0.0 && cumulative >= q {
                return v;
            }
        }
        values.iter().rev().find(|(_, p)| *p > 0.0).unwrap().0
    };
    Ok(DiscreteSummary {
        mean,
        standard_deviation,
        quantile_05: quantile(0.05),
        median: quantile(0.5),
        quantile_95: quantile(0.95),
        probability_positive,
    })
}

/// Analyze a completed study without running or modifying any simulation.
///
/// Probabilities must name every scenario exactly once, be finite and
/// nonnegative, and sum to one within 1e-12. This verifies structural
/// compatibility, not authentication of a caller-modified study.
pub fn analyze_discrete_study(
    study: &ComparisonStudyResult,
    probabilities: &[ScenarioProbability],
) -> Result<DiscreteStudyUncertainty> {
    let n = study.scenarios.len();
    if n == 0 || n > MAX_ASSUMPTION_SCENARIOS || probabilities.len() != n {
        return Err(Error::InvalidInput("discrete uncertainty scenario count").into());
    }
    let mut weights = BTreeMap::new();
    let mut sum = 0.0;
    for item in probabilities {
        if !item.probability.is_finite()
            || !(0.0..=1.0).contains(&item.probability)
            || weights
                .insert(item.name.as_str(), item.probability)
                .is_some()
        {
            return Err(Error::InvalidInput("discrete uncertainty probabilities").into());
        }
        sum += item.probability;
    }
    if !sum.is_finite() || (sum - 1.0).abs() > 1e-12 {
        return Err(Error::InvalidInput("discrete uncertainty probability sum").into());
    }
    let first = &study.scenarios[0].comparison;
    let mut names = BTreeSet::new();
    let mut all: BTreeMap<TerminalId, Vec<(f64, f64, f64)>> = BTreeMap::new();
    let mut normalized = Vec::with_capacity(n);
    for (index, scenario) in study.scenarios.iter().enumerate() {
        let result = &scenario.comparison;
        let probability = *weights
            .get(scenario.name.as_str())
            .ok_or(Error::InvalidInput("discrete uncertainty scenario name"))?
            / sum;
        if !names.insert(scenario.name.as_str())
            || result.source_twin != first.source_twin
            || result.source_revision != first.source_revision
            || result.source_generation != first.source_generation
            || result.baseline_revision.id() != first.baseline_revision.id()
            || result.candidate_revision.id() != first.candidate_revision.id()
            || result.terminals.len() != first.terminals.len()
        {
            return Err(Error::InvalidInput("discrete uncertainty study mismatch").into());
        }
        matching_window(&first.baseline.frames, &result.baseline.frames)?;
        let window = matching_window(&result.baseline.frames, &result.candidate.frames)?;
        if result.window_start_s != window.0 || result.window_end_s != window.1 {
            return Err(Error::InvalidInput("discrete uncertainty window mismatch").into());
        }
        let mut seen = BTreeSet::new();
        for terminal in &result.terminals {
            if !seen.insert(terminal.terminal)
                || !terminal.pressure_change_pa.is_finite()
                || !terminal.outward_flow_change_m3_s.is_finite()
            {
                return Err(Error::InvalidInput("discrete uncertainty terminal data").into());
            }
            if index == 0 {
                all.insert(terminal.terminal, Vec::with_capacity(n));
            }
            all.get_mut(&terminal.terminal)
                .ok_or(Error::InvalidInput(
                    "discrete uncertainty terminal mismatch",
                ))?
                .push((
                    terminal.pressure_change_pa,
                    terminal.outward_flow_change_m3_s,
                    probability,
                ));
        }
        normalized.push(ScenarioProbability {
            name: scenario.name.clone(),
            probability,
        });
    }
    let terminals = all
        .into_iter()
        .map(|(terminal, samples)| {
            Ok(TerminalUncertainty {
                terminal,
                pressure_change_pa: summarize(samples.iter().map(|&(p, _, w)| (p, w)).collect())?,
                outward_flow_change_m3_s: summarize(
                    samples.iter().map(|&(_, f, w)| (f, w)).collect(),
                )?,
            })
        })
        .collect::<Result<Vec<_>>>()?;
    Ok(DiscreteStudyUncertainty {
        probabilities: normalized,
        terminals,
    })
}
