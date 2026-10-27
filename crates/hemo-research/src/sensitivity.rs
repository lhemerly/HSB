//! Scenario envelopes for explicitly selected paired numerical observables.
//! These ranges cover only supplied scenarios and do not establish clinical benefit.
use crate::{
    ActionManifest, BundleManifest, Manifest, file_sha256, read_bounded, sha256, verify_bundle,
};
use hemo_solver_0d::circuit::{
    Compartment,
    pressure_volume::{PressureVolumeWork, sampled_pressure_volume_work},
};
use hemo_solver_0d::comparison::ActionCandidate;
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};
use std::{collections::HashSet, error::Error, fs::File, io::Write, path::Path};

type AnyResult<T> = std::result::Result<T, Box<dyn Error>>;
type PressureTrajectory = (Vec<f64>, Vec<f64>, Vec<f64>);
const SELECTION_LIMIT: u64 = 64 * 1024;
const REPORT_LIMIT: u64 = 256 * 1024 * 1024;

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Selection {
    pub schema_version: u32,
    pub metrics: Vec<Metric>,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Metric {
    pub id: String,
    pub kind: MetricKind,
    pub index: usize,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub denominator_index: Option<usize>,
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub minimum_denominator_flow_m3_s: Option<f64>,
    /// Pressure datum used only by the sampled pressure-volume path integral.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub pressure_reference_pa: Option<f64>,
    /// Caller-selected nonnegative tolerance in this metric's output unit.
    #[serde(default, skip_serializing_if = "Option::is_none")]
    pub change_tolerance: Option<f64>,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum MetricKind {
    MeanConnectionFlow,
    MeanConnectionFlowRatio,
    ForwardConnectionFlow,
    ReverseConnectionFlow,
    SampledPressureMinimum,
    SampledPressureMaximum,
    SampledMeanPressure,
    FinalVolume,
    SampledPressureVolumeWork,
}
impl MetricKind {
    fn unit(self) -> &'static str {
        match self {
            Self::MeanConnectionFlow
            | Self::ForwardConnectionFlow
            | Self::ReverseConnectionFlow => "m3/s",
            Self::MeanConnectionFlowRatio => "1",
            Self::SampledPressureMinimum
            | Self::SampledPressureMaximum
            | Self::SampledMeanPressure => "Pa",
            Self::FinalVolume => "m3",
            Self::SampledPressureVolumeWork => "J",
        }
    }
}

fn get_array<'a>(v: &'a Value, key: &str) -> AnyResult<&'a Vec<Value>> {
    v.get(key)
        .and_then(Value::as_array)
        .ok_or_else(|| format!("missing array {key}").into())
}
fn status(v: &Value) -> AnyResult<&str> {
    let s = v
        .get("status")
        .and_then(Value::as_str)
        .ok_or("missing run status")?;
    match s {
        "passed_numerical_checks"
            if v.pointer("/data/checks/passed").and_then(Value::as_bool) == Some(true) =>
        {
            Ok(s)
        }
        "rejected_numerically"
            if v.pointer("/data/checks/passed").and_then(Value::as_bool) == Some(false) =>
        {
            Ok(s)
        }
        "failed" if v.get("error").and_then(Value::as_str).is_some() => Ok(s),
        _ => Err("inconsistent run status".into()),
    }
}
fn summary(run: &Value, ncomp: usize, nedge: usize) -> AnyResult<Option<&Value>> {
    if status(run)? != "passed_numerical_checks" {
        return Ok(None);
    }
    let s = run
        .pointer("/data/summary")
        .and_then(Value::as_object)
        .ok_or("missing summary")?;
    let flows = s
        .get("mean_connection_flow_m3_s")
        .and_then(Value::as_array)
        .ok_or("missing flows")?;
    let volumes = s
        .get("final_volume_m3")
        .and_then(Value::as_array)
        .ok_or("missing volumes")?;
    let ranges = s
        .get("sampled_pressure_range_pa")
        .and_then(Value::as_array)
        .ok_or("missing pressure ranges")?;
    if flows.len() != nedge || volumes.len() != ncomp || ranges.len() != ncomp {
        return Err("summary dimensions".into());
    }
    for value in flows.iter().chain(volumes) {
        if !value.as_f64().is_some_and(f64::is_finite) {
            return Err("invalid summary value".into());
        }
    }
    if volumes.iter().any(|v| v.as_f64().is_none_or(|x| x <= 0.)) {
        return Err("invalid final volume".into());
    }
    let start = s
        .get("cycle_start_s")
        .and_then(Value::as_f64)
        .filter(|v| v.is_finite())
        .ok_or("invalid cycle start")?;
    let end = s
        .get("cycle_end_s")
        .and_then(Value::as_f64)
        .filter(|v| v.is_finite())
        .ok_or("invalid cycle end")?;
    if start < 0. || end <= start {
        return Err("invalid cycle interval".into());
    }
    for range in ranges {
        let pair = range.as_array().ok_or("pressure range shape")?;
        if pair.len() != 2 {
            return Err("pressure range shape".into());
        }
        let lo = pair[0]
            .as_f64()
            .filter(|x| x.is_finite())
            .ok_or("invalid pressure")?;
        let hi = pair[1]
            .as_f64()
            .filter(|x| x.is_finite())
            .ok_or("invalid pressure")?;
        if lo > hi {
            return Err("reversed pressure range".into());
        }
    }
    Ok(Some(run.pointer("/data/summary").ok_or("missing summary")?))
}
fn value(summary: &Value, metric: &Metric) -> AnyResult<f64> {
    let (key, sub) = match metric.kind {
        MetricKind::MeanConnectionFlow => ("mean_connection_flow_m3_s", None),
        MetricKind::MeanConnectionFlowRatio => {
            return Err("ratio requires guarded evaluation".into());
        }
        MetricKind::ForwardConnectionFlow | MetricKind::ReverseConnectionFlow => {
            let directional = summary
                .get("directional")
                .ok_or("missing directional summary")?;
            let key = if metric.kind == MetricKind::ForwardConnectionFlow {
                "forward_m3_s"
            } else {
                "reverse_m3_s"
            };
            return get_array(directional, key)?
                .get(metric.index)
                .and_then(Value::as_f64)
                .filter(|v| v.is_finite())
                .ok_or_else(|| "invalid directional metric".into());
        }
        MetricKind::SampledPressureMinimum => ("sampled_pressure_range_pa", Some(0)),
        MetricKind::SampledPressureMaximum => ("sampled_pressure_range_pa", Some(1)),
        MetricKind::SampledMeanPressure => return Err("mean pressure requires trajectory".into()),
        MetricKind::FinalVolume => ("final_volume_m3", None),
        MetricKind::SampledPressureVolumeWork => {
            return Err("pressure-volume work requires trajectory".into());
        }
    };
    let val = get_array(summary, key)?
        .get(metric.index)
        .ok_or("metric index")?;
    let val = match sub {
        Some(i) => val.get(i).ok_or("pressure metric shape")?,
        None => val,
    };
    val.as_f64()
        .filter(|x| x.is_finite())
        .ok_or_else(|| "nonfinite metric".into())
}

fn pressure_trajectory(
    run: &Value,
    summary: Option<&Value>,
    metric: &Metric,
    compartment: &Compartment,
    manifest: &Manifest,
) -> AnyResult<Option<PressureTrajectory>> {
    if summary.is_none() {
        return Ok(None);
    }
    let tr = run
        .pointer("/data/trajectory")
        .ok_or("missing trajectory")?;
    let times = get_array(tr, "times_seconds")?;
    let volumes = get_array(tr, "volumes_m3")?;
    let samples = manifest.plan.samples_per_cycle;
    let expected_len = 2 * samples + 2;
    if times.len() != expected_len || volumes.len() != expected_len {
        return Err("pressure-volume trajectory length".into());
    }
    let start = (manifest.plan.cycles - 1) as f64 * manifest.plan.period_s;
    let tolerance = 16. * f64::EPSILON * (start + manifest.plan.period_s).abs().max(1.);
    let mut t = Vec::with_capacity(samples + 1);
    let mut v = Vec::with_capacity(samples + 1);
    let mut p = Vec::with_capacity(samples + 1);
    for i in 0..=samples {
        let at = times[samples + 1 + i]
            .as_f64()
            .filter(|x| x.is_finite())
            .ok_or("invalid trajectory time")?;
        let expected = start + i as f64 * manifest.plan.period_s / samples as f64;
        if (at - expected).abs() > tolerance {
            return Err("pressure-volume trajectory time grid".into());
        }
        let row = volumes[samples + 1 + i]
            .as_array()
            .ok_or("invalid trajectory volume row")?;
        if row.len() != manifest.scenarios[0].compartments.len() {
            return Err("pressure-volume trajectory dimensions".into());
        }
        let volume = row[metric.index]
            .as_f64()
            .filter(|x| x.is_finite() && *x > 0.)
            .ok_or("invalid trajectory volume")?;
        t.push(at);
        v.push(volume);
        p.push(compartment.pressure_pa(at, volume));
    }
    Ok(Some((t, p, v)))
}

fn pressure_volume_work(
    run: &Value,
    summary: Option<&Value>,
    metric: &Metric,
    compartment: &Compartment,
    manifest: &Manifest,
) -> AnyResult<Option<PressureVolumeWork>> {
    let Some((t, p, v)) = pressure_trajectory(run, summary, metric, compartment, manifest)? else {
        return Ok(None);
    };
    Ok(Some(sampled_pressure_volume_work(
        &t,
        &p,
        &v,
        metric
            .pressure_reference_pa
            .ok_or("missing pressure reference")?,
    )?))
}

fn sampled_mean_pressure(
    run: &Value,
    summary: Option<&Value>,
    metric: &Metric,
    compartment: &Compartment,
    manifest: &Manifest,
) -> AnyResult<Option<f64>> {
    let Some((t, p, _)) = pressure_trajectory(run, summary, metric, compartment, manifest)? else {
        return Ok(None);
    };
    let duration = t[t.len() - 1] - t[0];
    if !duration.is_finite() || duration <= 0. || p.iter().any(|x| !x.is_finite()) {
        return Err("invalid sampled pressure or interval".into());
    }
    let mut sum = 0.;
    let mut correction = 0.;
    for i in 0..p.len() - 1 {
        let dt = t[i + 1] - t[i];
        if !dt.is_finite() || dt <= 0. {
            return Err("nonincreasing pressure sample times".into());
        }
        let term = (0.5 * p[i] + 0.5 * p[i + 1]) * (dt / duration);
        let adjusted = term - correction;
        let next = sum + adjusted;
        correction = (next - sum) - adjusted;
        sum = next;
    }
    if !sum.is_finite() {
        return Err("sampled mean pressure overflow".into());
    }
    Ok(Some(sum))
}

// Return unavailable rather than treating an undefined ratio as a failed run.
fn evaluated(summary: Option<&Value>, metric: &Metric) -> AnyResult<(Option<f64>, &'static str)> {
    let Some(summary) = summary else {
        return Ok((None, "run_not_passed"));
    };
    if metric.kind != MetricKind::MeanConnectionFlowRatio {
        return Ok((Some(value(summary, metric)?), "available"));
    }
    let flows = get_array(summary, "mean_connection_flow_m3_s")?;
    let numerator = flows[metric.index].as_f64().ok_or("invalid numerator")?;
    let denominator = flows[metric
        .denominator_index
        .ok_or("missing denominator index")?]
    .as_f64()
    .ok_or("invalid denominator")?;
    let floor = metric
        .minimum_denominator_flow_m3_s
        .ok_or("missing denominator floor")?;
    if denominator <= floor {
        return Ok((None, "denominator_below_threshold"));
    }
    if numerator < 0. {
        return Ok((None, "negative_numerator"));
    }
    let ratio = numerator / denominator;
    if !ratio.is_finite() {
        return Ok((None, "ratio_nonfinite"));
    }
    if numerator > 0. && ratio == 0. {
        return Ok((None, "ratio_underflow"));
    }
    Ok((Some(ratio), "available"))
}

fn check_directional(summary: Option<&Value>, nedge: usize) -> AnyResult<()> {
    if let Some(summary) = summary {
        let directional = summary
            .get("directional")
            .ok_or("missing directional summary")?;
        for name in ["forward_m3_s", "reverse_m3_s"] {
            let values = get_array(directional, name)?;
            if values.len() != nedge
                || values
                    .iter()
                    .any(|v| !v.as_f64().is_some_and(f64::is_finite))
            {
                return Err("invalid directional summary".into());
            }
        }
    }
    Ok(())
}

fn check_interval(summary: Option<&Value>, manifest: &Manifest) -> AnyResult<()> {
    if let Some(summary) = summary {
        let start = summary["cycle_start_s"].as_f64().ok_or("cycle start")?;
        let end = summary["cycle_end_s"].as_f64().ok_or("cycle end")?;
        let expected_start = (manifest.plan.cycles - 1) as f64 * manifest.plan.period_s;
        let expected_end = manifest.plan.cycles as f64 * manifest.plan.period_s;
        let tolerance = 1e-10 * expected_end.max(1.);
        if (start - expected_start).abs() > tolerance || (end - expected_end).abs() > tolerance {
            return Err("summary cycle does not match manifest".into());
        }
    }
    Ok(())
}

/// Validate the caller's metric selection before starting a service solve.
pub fn validate_selection(manifest: &Manifest, selection: &Selection) -> AnyResult<()> {
    if selection.schema_version != 1 || selection.metrics.is_empty() || selection.metrics.len() > 32
    {
        return Err("invalid metric selection size or schema".into());
    }
    let first = manifest.scenarios.first().ok_or("no scenarios")?;
    let ncomp = first.compartments.len();
    let nedge = first.connections.len();
    let mut seen = HashSet::new();
    for metric in &selection.metrics {
        if metric.id.trim().is_empty() || metric.id.len() > 64 || !seen.insert(&metric.id) {
            return Err("invalid metric identity".into());
        }
        let limit = if matches!(
            metric.kind,
            MetricKind::MeanConnectionFlow
                | MetricKind::MeanConnectionFlowRatio
                | MetricKind::ForwardConnectionFlow
                | MetricKind::ReverseConnectionFlow
        ) {
            nedge
        } else {
            ncomp
        };
        if metric.index >= limit {
            return Err("metric index out of range".into());
        }
        if metric
            .change_tolerance
            .is_some_and(|v| !v.is_finite() || v < 0.)
        {
            return Err("invalid change tolerance".into());
        }
        if metric.kind == MetricKind::MeanConnectionFlowRatio {
            if metric.denominator_index.is_none_or(|i| i >= nedge)
                || metric
                    .minimum_denominator_flow_m3_s
                    .is_none_or(|v| !v.is_finite() || v <= 0.)
            {
                return Err("invalid flow ratio denominator or threshold".into());
            }
        } else if metric.denominator_index.is_some()
            || metric.minimum_denominator_flow_m3_s.is_some()
        {
            return Err("ratio parameters on another metric".into());
        }
        if metric.kind == MetricKind::SampledPressureVolumeWork {
            if metric.pressure_reference_pa.is_none_or(|x| !x.is_finite()) {
                return Err("pressure-volume metric requires finite pressure reference".into());
            }
        } else if metric.pressure_reference_pa.is_some() {
            return Err("pressure reference on another metric".into());
        }
    }
    let directional_requested = selection.metrics.iter().any(|m| {
        matches!(
            m.kind,
            MetricKind::ForwardConnectionFlow | MetricKind::ReverseConnectionFlow
        )
    });
    if directional_requested && !manifest.include_directional_transfers {
        return Err("directional metrics require directional integration".into());
    }
    Ok(())
}

/// Compute finite paired scenario ranges from a verified comparison report.
/// Results must not be interpreted as uncertainty probabilities or rankings.
pub fn analyze(manifest: &Manifest, report: &Value, selection: &Selection) -> AnyResult<Value> {
    analyze_inner(manifest, report, selection, None)
}

/// Analyze version-2 actions, reconstructing each changed chamber law.
pub fn analyze_actions(
    manifest: &ActionManifest,
    report: &Value,
    selection: &Selection,
) -> AnyResult<Value> {
    manifest.validate()?;
    let request = manifest.request()?;
    analyze_inner(
        &manifest.analysis_projection(),
        report,
        selection,
        Some(&request.candidates),
    )
}

fn analyze_inner(
    manifest: &Manifest,
    report: &Value,
    selection: &Selection,
    actions: Option<&[ActionCandidate]>,
) -> AnyResult<Value> {
    manifest.validate()?;
    let first = manifest.scenarios.first().ok_or("no scenarios")?;
    let ncomp = first.compartments.len();
    let nedge = first.connections.len();
    if !(3..=10_000).contains(&manifest.plan.cycles)
        || !manifest.plan.period_s.is_finite()
        || manifest.plan.period_s <= 0.
        || !(manifest.plan.period_s * manifest.plan.cycles as f64).is_finite()
        || !(2..=128).contains(&ncomp)
        || !(1..=1024).contains(&nedge)
        || manifest.scenarios.len() > 64
        || manifest.candidates.is_empty()
        || manifest.candidates.len() > 64
        || manifest
            .scenarios
            .len()
            .saturating_mul(manifest.candidates.len() + 1)
            > 64
    {
        return Err("invalid manifest dimensions".into());
    }
    let request = manifest.request()?;
    let shape: Vec<_> = first.connections.iter().map(|x| (x.from, x.to)).collect();
    let mut seen = HashSet::new();
    for scenario in &manifest.scenarios {
        if scenario.id.is_empty()
            || !seen.insert(&scenario.id)
            || scenario.compartments.len() != ncomp
            || scenario
                .connections
                .iter()
                .map(|x| (x.from, x.to))
                .collect::<Vec<_>>()
                != shape
        {
            return Err("invalid scenario identity or topology".into());
        }
    }
    seen.clear();
    if manifest
        .candidates
        .iter()
        .any(|c| c.id.is_empty() || !seen.insert(&c.id))
    {
        return Err("invalid candidate identity".into());
    }
    validate_selection(manifest, selection)?;
    let directional_requested = selection.metrics.iter().any(|m| {
        matches!(
            m.kind,
            MetricKind::ForwardConnectionFlow | MetricKind::ReverseConnectionFlow
        )
    });
    if report.get("schema_version").and_then(Value::as_u64) != Some(1)
        || report.get("case_id").and_then(Value::as_str) != Some(manifest.case_id.as_str())
        || report.get("status").and_then(Value::as_str) != Some("completed")
        || report.get("clinical_validation").and_then(Value::as_bool) != Some(false)
    {
        return Err("report identity".into());
    }
    let scenarios = get_array(report, "scenarios")?;
    if scenarios.len() != manifest.scenarios.len() {
        return Err("scenario count".into());
    }
    for (s, expected) in scenarios.iter().zip(&manifest.scenarios) {
        if s.get("scenario_id").and_then(Value::as_str) != Some(expected.id.as_str()) {
            return Err("scenario order or identity".into());
        }
        let baseline = s.get("baseline").ok_or("missing baseline")?;
        let base_summary = summary(baseline, ncomp, nedge)?;
        check_interval(base_summary, manifest)?;
        if directional_requested {
            check_directional(base_summary, nedge)?;
        }
        let candidates = get_array(s, "candidates")?;
        if candidates.len() != manifest.candidates.len() {
            return Err("candidate count".into());
        }
        for (candidate, expected_candidate) in candidates.iter().zip(&manifest.candidates) {
            if candidate.get("candidate_id").and_then(Value::as_str)
                != Some(expected_candidate.id.as_str())
            {
                return Err("candidate order or identity".into());
            }
            let run = candidate
                .get("outcome")
                .ok_or("missing candidate outcome")?;
            let candidate_summary = summary(run, ncomp, nedge)?;
            check_interval(candidate_summary, manifest)?;
            if directional_requested {
                check_directional(candidate_summary, nedge)?;
            }
            let both = status(baseline)? == "passed_numerical_checks"
                && status(run)? == "passed_numerical_checks";
            if candidate.get("difference").is_none_or(|x| x.is_null()) == both {
                return Err("inconsistent candidate difference status".into());
            }
        }
    }
    let mut candidates_out = Vec::new();
    for (ci, candidate) in manifest.candidates.iter().enumerate() {
        let mut metrics_out = Vec::new();
        for metric in &selection.metrics {
            let mut pairs = Vec::new();
            let mut extreme: Option<(f64, &str, f64, &str)> = None;
            let mut counts = [0usize; 3];
            for (si, (scenario, expected)) in scenarios.iter().zip(&manifest.scenarios).enumerate()
            {
                let baseline = &scenario["baseline"];
                let run = &scenario["candidates"][ci]["outcome"];
                let base_summary = summary(baseline, ncomp, nedge)?;
                let candidate_summary = summary(run, ncomp, nedge)?;
                let (b_pv, c_pv, b_mean, c_mean) = if matches!(
                    metric.kind,
                    MetricKind::SampledPressureVolumeWork | MetricKind::SampledMeanPressure
                ) {
                    let model = &request.scenarios[si].baseline;
                    let compartment = &model.compartments()[metric.index];
                    let candidate_model = if candidate_summary.is_some() {
                        match actions.and_then(|items| items.get(ci)).map(|item| item.action) {
                            Some(action @ (hemo_solver_0d::comparison::CandidateAction::ScaleChamberElastance { .. }
                            | hemo_solver_0d::comparison::CandidateAction::ScaleVascularCompliance { .. })) => Some(action.apply(model)?),
                            _ => None,
                        }
                    } else {
                        None
                    };
                    let candidate_compartment = candidate_model
                        .as_ref()
                        .map_or(compartment, |m| &m.compartments()[metric.index]);
                    if metric.kind == MetricKind::SampledPressureVolumeWork {
                        (
                            pressure_volume_work(
                                baseline,
                                base_summary,
                                metric,
                                compartment,
                                manifest,
                            )?,
                            pressure_volume_work(
                                run,
                                candidate_summary,
                                metric,
                                candidate_compartment,
                                manifest,
                            )?,
                            None,
                            None,
                        )
                    } else {
                        (
                            None,
                            None,
                            sampled_mean_pressure(
                                baseline,
                                base_summary,
                                metric,
                                compartment,
                                manifest,
                            )?,
                            sampled_mean_pressure(
                                run,
                                candidate_summary,
                                metric,
                                candidate_compartment,
                                manifest,
                            )?,
                        )
                    }
                } else {
                    (None, None, None, None)
                };
                let (b, b_status, c, c_status) =
                    if metric.kind == MetricKind::SampledPressureVolumeWork {
                        (
                            b_pv.map(|x| x.work_j),
                            if b_pv.is_some() {
                                "available"
                            } else {
                                "run_not_passed"
                            },
                            c_pv.map(|x| x.work_j),
                            if c_pv.is_some() {
                                "available"
                            } else {
                                "run_not_passed"
                            },
                        )
                    } else if metric.kind == MetricKind::SampledMeanPressure {
                        (
                            b_mean,
                            if b_mean.is_some() {
                                "available"
                            } else {
                                "run_not_passed"
                            },
                            c_mean,
                            if c_mean.is_some() {
                                "available"
                            } else {
                                "run_not_passed"
                            },
                        )
                    } else {
                        let (b, bs) = evaluated(base_summary, metric)?;
                        let (c, cs) = evaluated(candidate_summary, metric)?;
                        (b, bs, c, cs)
                    };
                let delta = match (b, c) {
                    (Some(b), Some(c)) => Some(c - b),
                    _ => None,
                };
                if delta.is_some_and(|d| !d.is_finite()) {
                    return Err("difference overflow".into());
                }
                if let Some(d) = delta {
                    extreme = Some(match extreme {
                        None => (d, &expected.id, d, &expected.id),
                        Some((lo, lid, hi, hid)) => (
                            if d < lo { d } else { lo },
                            if d < lo { &expected.id } else { lid },
                            if d > hi { d } else { hi },
                            if d > hi { &expected.id } else { hid },
                        ),
                    });
                }
                let mut pair = json!({"scenario_id":expected.id,"baseline_status":status(baseline)?,"candidate_status":status(run)?,
                    "baseline":b,"candidate":c,"difference":delta});
                if let Some(tolerance) = metric.change_tolerance {
                    let class = delta.map(|d| {
                        let index = if d > tolerance {
                            0
                        } else if d < -tolerance {
                            1
                        } else {
                            2
                        };
                        counts[index] += 1;
                        ["above_tolerance", "below_tolerance", "within_tolerance"][index]
                    });
                    pair["change_class"] = json!(class);
                }
                if metric.kind == MetricKind::MeanConnectionFlowRatio {
                    pair["baseline_metric_status"] = json!(b_status);
                    pair["candidate_metric_status"] = json!(c_status);
                }
                if metric.kind == MetricKind::SampledPressureVolumeWork {
                    pair["baseline_volume_change_m3"] = json!(b_pv.map(|x| x.volume_change_m3));
                    pair["candidate_volume_change_m3"] = json!(c_pv.map(|x| x.volume_change_m3));
                    pair["sample_count"] = json!(manifest.plan.samples_per_cycle + 1);
                }
                if metric.kind == MetricKind::SampledMeanPressure {
                    pair["sample_count"] = json!(manifest.plan.samples_per_cycle + 1);
                }
                pairs.push(pair);
            }
            let complete = pairs.iter().all(|p| !p["difference"].is_null());
            let envelope = if complete {
                extreme.map(|(min, min_id, max, max_id)| {
                    json!({"minimum":min,"minimum_scenario_id":min_id,
                "maximum":max,"maximum_scenario_id":max_id})
                })
            } else {
                None
            };
            let mut result = json!({"metric":metric,"unit":metric.kind.unit(),"scenario_pairs":pairs,
                "complete":complete,"paired_difference_envelope":envelope});
            if let Some(tolerance) = metric.change_tolerance {
                let classification = if complete {
                    let kinds = counts.iter().filter(|&&count| count > 0).count();
                    Some(if kinds == 1 {
                        ["above_tolerance", "below_tolerance", "within_tolerance"][counts
                            .iter()
                            .position(|&count| count > 0)
                            .ok_or("empty scenarios")?]
                    } else {
                        "mixed"
                    })
                } else {
                    None
                };
                result["change_summary"] = json!({
                    "tolerance": tolerance,
                    "unit": metric.kind.unit(),
                    "above_tolerance": counts[0],
                    "below_tolerance": counts[1],
                    "within_tolerance": counts[2],
                    "unavailable": pairs.len() - counts.iter().sum::<usize>(),
                    "classification": classification,
                });
            }
            metrics_out.push(result);
        }
        candidates_out.push(json!({"candidate_id":candidate.id,"metrics":metrics_out}));
    }
    Ok(
        json!({"schema_version":1,"case_id":manifest.case_id,"clinical_validation":false,
       "interpretation":"paired differences across only the declared scenarios; not a confidence interval or ranking",
       "scenario_ids":manifest.scenarios.iter().map(|s|&s.id).collect::<Vec<_>>(),"candidates":candidates_out}),
    )
}

/// Verify and analyze an immutable bundle, writing only to a new file.
pub fn analyze_bundle(
    bundle: &Path,
    selection_path: &Path,
    output: &Path,
    executable: &Path,
) -> AnyResult<()> {
    let output_parent = output
        .parent()
        .filter(|p| !p.as_os_str().is_empty())
        .unwrap_or(Path::new("."));
    if output_parent
        .canonicalize()?
        .starts_with(bundle.canonicalize()?)
    {
        return Err("output must be outside the source bundle".into());
    }
    let record = verify_bundle(bundle)?;
    let manifest_bytes = read_bounded(&bundle.join("manifest.json"), 1024 * 1024)?;
    let report_bytes = read_bounded(&bundle.join("report.json"), REPORT_LIMIT)?;
    if sha256(&manifest_bytes) != record.manifest_sha256
        || sha256(&report_bytes) != record.report_sha256
    {
        return Err("bundle changed after verification".into());
    }
    let manifest = BundleManifest::parse(&manifest_bytes)?;
    let report: Value = serde_json::from_slice(&report_bytes)?;
    let selection_bytes = read_bounded(selection_path, SELECTION_LIMIT)?;
    let selection: Selection = serde_json::from_slice(&selection_bytes)?;
    let mut result = match &manifest {
        BundleManifest::Legacy(m) => analyze(m, &report, &selection)?,
        BundleManifest::Actions(m) => analyze_actions(m, &report, &selection)?,
    };
    result["provenance"] = json!({"manifest_sha256":record.manifest_sha256,"report_sha256":record.report_sha256,
      "selection_sha256":sha256(&selection_bytes),"executable_sha256":file_sha256(executable)?});
    let data = serde_json::to_vec_pretty(&result)?;
    let mut f = File::options().write(true).create_new(true).open(output)?;
    f.write_all(&data)?;
    f.write_all(b"\n")?;
    f.flush()?;
    Ok(())
}
