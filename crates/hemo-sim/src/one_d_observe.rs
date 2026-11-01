//! Compare measurements with one 1D solver node using an asserted inferred time grid.
use super::*;
use std::ffi::OsString;

const HELP: &str = "Usage: hemo-sim compare-1d-data --run RUN_DIR --data OBSERVATIONS.csv --segment NAME --node INDEX --field pressure|flow|area --output NEW_DIR --time-axis input-grid --time-scale NUMBER --time-offset NUMBER --value-scale NUMBER --value-offset NUMBER --time-unit LABEL --value-unit LABEL --role calibration|validation|unspecified --provenance LABEL\nCSV: time,value or time,value,stddev. Time is inferred from the input, not read from solver output. Research use only.";

fn validate_log(data: &[u8], step: f64, count: usize) -> Result<()> {
    let text = std::str::from_utf8(data)?;
    let mut steps = 0usize;
    let mut previous = 0.0;
    let mut completed = false;
    for line in text.lines() {
        let line = line.trim();
        let lower = line.to_ascii_lowercase();
        if lower.starts_with("error:")
            || lower.starts_with("warning:")
            || lower.contains("not converg")
        {
            return Err("solver log reports an error or convergence warning".into());
        }
        if line == "Completed!" {
            completed = true;
        }
        if let Some(tail) = line.strip_prefix("Time =") {
            let time: f64 = tail
                .split(',')
                .next()
                .ok_or("invalid log time")?
                .trim()
                .parse()?;
            steps += 1;
            let expected = step * steps as f64;
            if steps > count
                || !time.is_finite()
                || !expected.is_finite()
                || time <= previous
                || (time - expected).abs() > (expected.abs() * 5.1e-6).max(1e-12)
            {
                return Err("solver log time sequence disagrees with input grid".into());
            }
            previous = time;
        }
    }
    if steps != count || !completed {
        return Err("solver log lacks complete time steps or completion marker".into());
    }
    Ok(())
}

fn selected_values(
    data: &[u8],
    segment: &str,
    node: usize,
    samples: usize,
    field: &str,
) -> Result<Vec<f64>> {
    let mut lines = std::str::from_utf8(data)?.lines();
    if lines.next() != Some("segment,node_index,saved_index,pressure,flow,area") {
        return Err("invalid 1D CSV header".into());
    }
    let index = match field {
        "pressure" => 3,
        "flow" => 4,
        "area" => 5,
        _ => return Err("field must be pressure, flow or area".into()),
    };
    let mut values = vec![None; samples];
    for line in lines {
        if line.len() > 4096 {
            return Err("1D CSV line limit".into());
        }
        let columns: Vec<_> = line.split(',').collect();
        if columns.len() != 6 {
            return Err("invalid 1D CSV row".into());
        }
        if columns[0] != segment {
            continue;
        }
        let row_node: usize = columns[1].parse()?;
        if row_node != node {
            continue;
        }
        let sample: usize = columns[2].parse()?;
        let value: f64 = columns[index].parse()?;
        if sample >= samples
            || !value.is_finite()
            || (field == "area" && value <= 0.0)
            || values[sample].replace(value).is_some()
        {
            return Err("invalid or duplicate selected sample".into());
        }
    }
    values
        .into_iter()
        .map(|v| v.ok_or_else(|| "missing selected sample".into()))
        .collect()
}

pub(super) fn run(args: &[OsString]) -> Result<()> {
    if args.len() == 1 && (args[0] == "--help" || args[0] == "-h") {
        println!("{HELP}");
        return Ok(());
    }
    let mut options = HashMap::new();
    let mut iter = args.iter();
    while let Some(key) = iter.next() {
        let key = key.to_str().ok_or("invalid option")?;
        let value = iter.next().ok_or("missing option value")?;
        if options.insert(key, value).is_some() {
            return Err("duplicate option".into());
        }
    }
    let keys = [
        "--run",
        "--data",
        "--segment",
        "--node",
        "--field",
        "--output",
        "--time-axis",
        "--time-scale",
        "--time-offset",
        "--value-scale",
        "--value-offset",
        "--time-unit",
        "--value-unit",
        "--role",
        "--provenance",
    ];
    if options.len() != keys.len() || !keys.iter().all(|k| options.contains_key(k)) {
        return Err(HELP.into());
    }
    let text = |key: &str| -> Result<&str> {
        let value = options[key].to_str().ok_or("invalid text option")?;
        if value.trim().is_empty() || value.len() > 256 || value.chars().any(char::is_control) {
            return Err("invalid text option".into());
        }
        Ok(value)
    };
    let number = |key: &str| -> Result<f64> {
        let n: f64 = text(key)?.parse()?;
        if !n.is_finite() {
            return Err("nonfinite transform".into());
        }
        Ok(n)
    };
    if text("--time-axis")? != "input-grid" {
        return Err("explicit --time-axis input-grid is required".into());
    }
    let role = text("--role")?;
    if !["calibration", "validation", "unspecified"].contains(&role) {
        return Err("invalid data role".into());
    }
    let transform = observe::Transform {
        time_scale: number("--time-scale")?,
        time_offset: number("--time-offset")?,
        value_scale: number("--value-scale")?,
        value_offset: number("--value-offset")?,
    };
    if transform.time_scale <= 0.0 || transform.value_scale == 0.0 {
        return Err("time scale must be positive and value scale nonzero".into());
    }
    let segment = text("--segment")?;
    let field = text("--field")?;
    let node: usize = text("--node")?.parse()?;
    let run = Path::new(options["--run"]);
    let receipt_bytes = bounded_file(&run.join("execution.json"), MAX_INPUT)?;
    let receipt = serde_json::from_slice::<Unique>(&receipt_bytes)?.0;
    if receipt["schema"] != "heart-svoned-cli-v1"
        || receipt["status"] != "passed"
        || receipt["units"] != "unverified"
    {
        return Err("requires a passed unverified-unit 1D run".into());
    }
    let solver_hash = receipt["solver_sha256"]
        .as_str()
        .ok_or("missing solver hash")?;
    if solver_hash.len() != 64
        || !solver_hash
            .bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
    {
        return Err("invalid solver hash".into());
    }
    let source = bounded_file(&run.join("source.in"), MAX_INPUT)?;
    if receipt["source_sha256"] != digest(&source) {
        return Err("source hash does not match receipt".into());
    }
    let (step, stride, samples, nodes) = one_d::sampling(&source, segment)?;
    if node >= nodes
        || receipt["input_step_size"].as_f64() != Some(step)
        || receipt["input_save_stride"].as_u64() != Some(stride as u64)
    {
        return Err("node or input timing differs from receipt".into());
    }
    let log = bounded_file(&run.join("solver.log"), MAX_OUTPUT)?;
    if receipt["solver_log_sha256"] != digest(&log) {
        return Err(
            "solver log hash missing or differs from receipt; rerun with current runner".into(),
        );
    }
    validate_log(&log, step, (samples - 1) * stride)?;
    let csv = bounded_file(&run.join("results.csv"), MAX_OUTPUT)?;
    if receipt["result"]["csv_sha256"] != digest(&csv) {
        return Err("output CSV hash does not match receipt".into());
    }
    let values = selected_values(&csv, segment, node, samples, field)?;
    let times: Vec<_> = (0..samples)
        .map(|i| i as f64 * stride as f64 * step)
        .collect();
    let plot = PlotData {
        times,
        fields: vec![PlotField {
            name: field.to_owned(),
            values,
        }],
    };
    let data = bounded_file(Path::new(options["--data"]), MAX_INPUT)?;
    let observations = observe::parse_data(&data)?;
    let stats = observe::calculate(&plot, field, &observations, transform)?;
    let report = json!({"schema":"heart-1d-observation-comparison-v1", "scope":"research only; no clinical or physiological validation", "role_asserted":role, "observation_provenance_asserted":text("--provenance")?, "observation_sha256":digest(&data), "run_receipt_sha256":digest(&receipt_bytes), "run_source_sha256":digest(&source), "run_output_sha256":digest(&csv), "run_log_sha256":digest(&log), "solver_sha256":solver_hash, "segment":segment, "node_index":node, "field":field, "solver_units":"unverified", "time_unit_asserted":text("--time-unit")?, "value_unit_asserted":text("--value-unit")?, "time_axis_assumption":"saved_index * input_step_size * input_save_stride; inferred, not present in solver output", "input_step_size":step, "input_save_stride":stride, "log_checked_steps":(samples-1)*stride, "transform_solver_to_observation":{"time_scale":transform.time_scale,"time_offset":transform.time_offset,"value_scale":transform.value_scale,"value_offset":transform.value_offset}, "interpolation":"piecewise linear; no extrapolation", "residual_convention":"prediction minus observation", "result":stats});
    let output = Path::new(options["--output"]);
    private_dir(output)?;
    private_file(&output.join("observations.csv"))?.write_all(&data)?;
    write_json(&output.join("comparison.json"), &report)?;
    println!(
        "1D observation comparison complete: {} (research use only)",
        output.display()
    );
    Ok(())
}
