//! Compare two local runs; numerical differences are not clinical predictions.
use super::*;
use std::ffi::OsString;

const TEMPLATE: &str = include_str!("comparison.html");

pub(crate) struct Run {
    pub(crate) receipt: Value,
    pub(crate) receipt_hash: String,
    pub(crate) plot: PlotData,
}

fn get_text<'a>(v: &'a Value, key: &str) -> Result<&'a str> {
    v.get(key)
        .and_then(Value::as_str)
        .ok_or_else(|| format!("missing or invalid {key}").into())
}
fn valid_sha256(value: &str) -> bool {
    value.len() == 64
        && value
            .bytes()
            .all(|b| b.is_ascii_hexdigit() && !b.is_ascii_uppercase())
}
pub(crate) fn read_run(directory: &Path) -> Result<Run> {
    let bytes = bounded_file(&directory.join("execution.json"), MAX_INPUT)?;
    let receipt = serde_json::from_slice::<Unique>(&bytes)?.0;
    if receipt["schema"] != "heart-svzerod-cli-v1"
        || receipt["status"] != "passed"
        || receipt["units"] != "unverified"
    {
        return Err("comparison requires completed unverified-unit hemo-sim runs".into());
    }
    if !valid_sha256(get_text(&receipt, "solver_sha256")?)
        || (!receipt["sidecar_sha256"].is_null()
            && !receipt["sidecar_sha256"].as_str().is_some_and(valid_sha256))
    {
        return Err("invalid solver identity in run receipt".into());
    }
    let source = bounded_file(&directory.join("source.json"), MAX_INPUT)?;
    let case = bounded_file(&directory.join("case.json"), MAX_INPUT)?;
    if digest(&source) != get_text(&receipt, "source_sha256")?
        || digest(&case) != get_text(&receipt, "case_sha256")?
    {
        return Err("case hash does not match run receipt".into());
    }
    let mut specifications = Vec::new();
    for change in receipt["changes"]
        .as_array()
        .ok_or("missing recorded changes")?
    {
        let pointer = get_text(change, "pointer")?;
        let replacement = change
            .get("replacement")
            .filter(|n| n.is_number())
            .ok_or("invalid recorded change")?;
        specifications.push(format!("{pointer}={replacement}"));
    }
    let (replayed, changes) = edit_case(&source, &specifications)?;
    if serde_json::to_value(changes)? != receipt["changes"]
        || serde_json::from_slice::<Unique>(&replayed)?.0
            != serde_json::from_slice::<Unique>(&case)?.0
    {
        return Err("effective case does not match recorded changes".into());
    }
    let samples = validate_case(&case)? as usize;
    if receipt["expected_samples"].as_u64() != Some(samples as u64) {
        return Err("sample count differs from receipt".into());
    }
    let csv = bounded_file(&directory.join("output.csv"), MAX_OUTPUT)?;
    if digest(&csv) != get_text(&receipt["result"], "csv_sha256")? {
        return Err("CSV hash does not match run receipt".into());
    }
    let output = validate_output_bytes(&csv, samples)?;
    Ok(Run {
        receipt,
        receipt_hash: digest(&bytes),
        plot: output.plot,
    })
}

#[derive(Serialize)]
struct ComparisonField {
    name: String,
    baseline: Vec<f64>,
    candidate: Vec<f64>,
}
#[derive(Serialize)]
struct ComparisonPlot {
    times: Vec<f64>,
    fields: Vec<ComparisonField>,
}

fn compare_runs(baseline: Run, candidate: Run) -> Result<(Value, ComparisonPlot)> {
    for key in [
        "source_sha256",
        "solver_sha256",
        "sidecar_sha256",
        "units",
        "expected_samples",
    ] {
        let a = baseline
            .receipt
            .get(key)
            .ok_or("missing comparison identity")?;
        let b = candidate
            .receipt
            .get(key)
            .ok_or("missing comparison identity")?;
        if a != b {
            return Err(format!("runs differ in {key}").into());
        }
    }
    if baseline.plot.times != candidate.plot.times {
        return Err("runs have different time grids".into());
    }
    if baseline.plot.fields.len() != candidate.plot.fields.len() {
        return Err("runs have different field counts".into());
    }
    let mut metrics = Vec::new();
    let mut fields = Vec::new();
    for (a, b) in baseline.plot.fields.into_iter().zip(candidate.plot.fields) {
        if a.name != b.name || a.values.len() != b.values.len() || a.values.is_empty() {
            return Err("runs have different field names or sizes".into());
        }
        let mut max_abs = 0.0_f64;
        for (&x, &y) in a.values.iter().zip(&b.values) {
            let difference = y - x;
            if !difference.is_finite() {
                return Err("difference overflow".into());
            }
            max_abs = max_abs.max(difference.abs());
        }
        let (mut sum, mut squares) = (0.0_f64, 0.0_f64);
        if max_abs > 0.0 {
            for (&x, &y) in a.values.iter().zip(&b.values) {
                let v = (y - x) / max_abs;
                sum += v;
                squares += v * v;
            }
        }
        let n = a.values.len() as f64;
        let mean = (sum / n) * max_abs;
        let rms = (squares / n).sqrt() * max_abs;
        let final_difference = b.values[b.values.len() - 1] - a.values[a.values.len() - 1];
        if !mean.is_finite() || !rms.is_finite() || !final_difference.is_finite() {
            return Err("comparison metric overflow".into());
        }
        metrics.push(json!({"name":a.name,"max_absolute_difference":max_abs,"mean_difference":mean,"rms_difference":rms,"final_difference":final_difference}));
        fields.push(ComparisonField {
            name: a.name,
            baseline: a.values,
            candidate: b.values,
        });
    }
    let result = json!({"schema":"heart-0d-comparison-v1","scope":"research only; no clinical or physiological validation","units":"unverified", "difference_convention":"candidate minus baseline", "source_sha256":baseline.receipt["source_sha256"],"solver_sha256":baseline.receipt["solver_sha256"],"sidecar_sha256":baseline.receipt["sidecar_sha256"], "baseline_receipt_sha256":baseline.receipt_hash,"candidate_receipt_sha256":candidate.receipt_hash,"baseline_case_sha256":baseline.receipt["case_sha256"],"candidate_case_sha256":candidate.receipt["case_sha256"],"baseline_csv_sha256":baseline.receipt["result"]["csv_sha256"],"candidate_csv_sha256":candidate.receipt["result"]["csv_sha256"],"baseline_changes":baseline.receipt["changes"],"candidate_changes":candidate.receipt["changes"],"samples_per_field":baseline.plot.times.len(),"fields":metrics});
    Ok((
        result,
        ComparisonPlot {
            times: baseline.plot.times,
            fields,
        },
    ))
}

pub fn run(args: &[OsString]) -> Result<()> {
    let mut pairs = args.iter();
    let mut options = HashMap::new();
    while let Some(k) = pairs.next() {
        let key = k.to_str().ok_or("invalid compare option")?;
        let value = pairs.next().ok_or("missing compare option value")?;
        if options.insert(key, value).is_some() {
            return Err("duplicate compare option".into());
        }
    }
    if options.len() != 3
        || !["--baseline", "--candidate", "--output"]
            .iter()
            .all(|k| options.contains_key(k))
    {
        return Err(
            "usage: hemo-sim compare --baseline RUN_DIR --candidate RUN_DIR --output NEW_DIRECTORY"
                .into(),
        );
    }
    let baseline = read_run(Path::new(options["--baseline"]))?;
    let candidate = read_run(Path::new(options["--candidate"]))?;
    let (mut result, plot) = compare_runs(baseline, candidate)?;
    let encoded = serde_json::to_string(&plot)?.replace('<', "\\u003c");
    if encoded.len() as u64 > MAX_OUTPUT {
        return Err("comparison plot size limit".into());
    }
    let html = TEMPLATE.replace("__HEART_COMPARISON_DATA__", &encoded);
    result["plot_sha256"] = json!(digest(html.as_bytes()));
    let directory = Path::new(options["--output"]);
    private_dir(directory)?;
    private_file(&directory.join("comparison.html"))?.write_all(html.as_bytes())?;
    write_json(&directory.join("comparison.json"), &result)?;
    println!(
        "Comparison complete: {} (research use only)",
        directory.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    fn run(source: &str, times: Vec<f64>, name: &str, values: Vec<f64>) -> Run {
        Run {
            receipt: json!({"source_sha256":source,"solver_sha256":"solver","sidecar_sha256":null,"units":"unverified","expected_samples":2,"case_sha256":"case","changes":[],"result":{"csv_sha256":"csv"}}),
            receipt_hash: "receipt".into(),
            plot: PlotData {
                times,
                fields: vec![PlotField {
                    name: name.into(),
                    values,
                }],
            },
        }
    }
    #[test]
    fn rejects_incompatible_identity_time_fields_and_overflow() {
        let a = || run("same", vec![0.0, 1.0], "p", vec![1.0, 2.0]);
        assert!(compare_runs(a(), run("other", vec![0.0, 1.0], "p", vec![1.0, 2.0])).is_err());
        assert!(compare_runs(a(), run("same", vec![0.0, 2.0], "p", vec![1.0, 2.0])).is_err());
        assert!(compare_runs(a(), run("same", vec![0.0, 1.0], "q", vec![1.0, 2.0])).is_err());
        assert!(
            compare_runs(
                run("same", vec![0.0, 1.0], "p", vec![-f64::MAX, 0.0]),
                run("same", vec![0.0, 1.0], "p", vec![f64::MAX, 0.0])
            )
            .is_err()
        );
    }
}
