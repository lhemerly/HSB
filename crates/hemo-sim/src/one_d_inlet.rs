//! Prepare an explicitly transformed periodic inlet waveform for a trusted 1D case.
use super::*;
use std::{ffi::OsString, fmt::Write as _};

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct Config {
    schema: String,
    periodicity: String,
    time_case_units_per_data_unit: f64,
    time_offset_case_units: f64,
    flow_case_units_per_data_unit: f64,
    flow_offset_case_units: f64,
    endpoint_tolerance_case_units: f64,
    data_time_unit: String,
    data_flow_unit: String,
    case_time_unit: String,
    case_flow_unit: String,
    provenance: String,
}

fn parse_waveform(raw: &[u8], cfg: &Config) -> Result<Vec<(f64, f64)>> {
    let mut lines = std::str::from_utf8(raw)?.lines();
    if lines.next().map(|s| s.trim_end_matches('\r')) != Some("time,value") {
        return Err("waveform CSV header must be time,value".into());
    }
    let mut values: Vec<(f64, f64)> = Vec::new();
    for line in lines {
        if line.len() > 4096 || values.len() >= MAX_SAMPLES as usize {
            return Err("waveform row limit".into());
        }
        let mut parts = line.trim_end_matches('\r').split(',');
        let t: f64 = parts.next().ok_or("missing time")?.parse()?;
        let q: f64 = parts.next().ok_or("missing flow")?.parse()?;
        if parts.next().is_some() || !t.is_finite() || !q.is_finite() {
            return Err("invalid waveform row".into());
        }
        let t = t * cfg.time_case_units_per_data_unit + cfg.time_offset_case_units;
        let q = q * cfg.flow_case_units_per_data_unit + cfg.flow_offset_case_units;
        if !t.is_finite() || !q.is_finite() || values.last().is_some_and(|p| t <= p.0) {
            return Err("invalid or non-increasing transformed waveform".into());
        }
        values.push((t, q));
    }
    if values.len() < 2 || values[0].0 != 0.0 || values[values.len() - 1].0 <= 0.0 {
        return Err(
            "waveform requires at least two points starting at zero and a positive period".into(),
        );
    }
    let gap = (values[0].1 - values[values.len() - 1].1).abs();
    if !gap.is_finite() || gap > cfg.endpoint_tolerance_case_units {
        return Err("periodic endpoint mismatch exceeds supplied tolerance".into());
    }
    Ok(values)
}

fn replace(source: &[u8], waveform: &[(f64, f64)]) -> Result<(Vec<u8>, String)> {
    one_d::validate_case(source)?;
    let text = std::str::from_utf8(source)?;
    let mut selected = None;
    let mut names = HashSet::new();
    for line in text.lines() {
        let words: Vec<_> = line
            .split('#')
            .next()
            .unwrap_or("")
            .split_whitespace()
            .collect();
        if words.is_empty() {
            continue;
        }
        if words[0] == "SOLVEROPTIONS" {
            if words.len() != 10 || words[6] != "FLOW" || selected.is_some() {
                return Err("case must have one prescribed FLOW inlet".into());
            }
            selected = Some(words[5].to_owned());
        }
        if words[0] == "DATATABLE"
            && (words.len() != 3 || !names.insert(words[1].to_ascii_lowercase()))
        {
            return Err("duplicate or invalid table name".into());
        }
    }
    let name = selected.ok_or("missing prescribed FLOW inlet")?;
    if !names.contains(&name.to_ascii_lowercase()) {
        return Err("inlet table missing".into());
    }
    for line in text.lines() {
        let words: Vec<_> = line
            .split('#')
            .next()
            .unwrap_or("")
            .split_whitespace()
            .collect();
        if words.first() == Some(&"SEGMENT")
            && words.len() == 17
            && words[16].eq_ignore_ascii_case(&name)
        {
            return Err("inlet table is shared with a segment boundary".into());
        }
    }
    let mut output = String::from("# Inlet waveform replaced; see inlet-preparation.json.\n");
    let mut in_target = false;
    let mut found = false;
    for line in text.lines() {
        let body = line.split('#').next().unwrap_or("");
        let words: Vec<_> = body.split_whitespace().collect();
        if in_target {
            if words == ["ENDDATATABLE"] {
                output.push_str("ENDDATATABLE\n");
                in_target = false;
            }
            continue;
        }
        if words.first() == Some(&"DATATABLE") && words.len() == 3 && words[1] == name {
            if found || words[2] != "LIST" {
                return Err("inlet table must be one inline LIST".into());
            }
            found = true;
            writeln!(output, "DATATABLE {name} LIST")?;
            for (t, q) in waveform {
                writeln!(output, "{t:.17e} {q:.17e}")?;
            }
            in_target = true;
        } else {
            output.push_str(body);
            output.push('\n');
        }
    }
    if !found || in_target || output.len() as u64 > MAX_INPUT {
        return Err("missing or oversized inlet table".into());
    }
    one_d::validate_case(output.as_bytes())?;
    Ok((output.into_bytes(), name))
}

pub(super) fn run(args: &[OsString]) -> Result<()> {
    const HELP: &str = "Usage: hemo-sim prepare-1d-inlet --case CASE.in --data WAVEFORM.csv --config CONFIG.json --output NEW_DIRECTORY\nReplaces one prescribed FLOW inlet with an explicitly converted periodic waveform. Research only.";
    if args.len() == 1 && (args[0] == "--help" || args[0] == "-h") {
        println!("{HELP}");
        return Ok(());
    }
    let mut options = HashMap::new();
    let mut pairs = args.iter();
    while let Some(key) = pairs.next() {
        let key = key.to_str().ok_or("invalid option")?;
        let value = pairs.next().ok_or("missing option value")?;
        if options.insert(key, value).is_some() {
            return Err("duplicate option".into());
        }
    }
    if options.len() != 4
        || !["--case", "--data", "--config", "--output"]
            .iter()
            .all(|k| options.contains_key(k))
    {
        return Err(HELP.into());
    }
    let source = bounded_file(Path::new(options["--case"]), MAX_INPUT)?;
    let data = bounded_file(Path::new(options["--data"]), MAX_INPUT)?;
    let config = bounded_file(Path::new(options["--config"]), MAX_INPUT)?;
    let cfg: Config = serde_json::from_value(serde_json::from_slice::<Unique>(&config)?.0)?;
    if cfg.schema != "heart-1d-inlet-setup-v1" || cfg.periodicity != "repeat" {
        return Err("explicit repeat periodicity and supported schema required".into());
    }
    let numeric = [
        cfg.time_case_units_per_data_unit,
        cfg.time_offset_case_units,
        cfg.flow_case_units_per_data_unit,
        cfg.flow_offset_case_units,
        cfg.endpoint_tolerance_case_units,
    ];
    if numeric.iter().any(|n| !n.is_finite())
        || cfg.time_case_units_per_data_unit <= 0.0
        || cfg.flow_case_units_per_data_unit == 0.0
        || cfg.endpoint_tolerance_case_units < 0.0
    {
        return Err("invalid transform or endpoint tolerance".into());
    }
    for text in [
        &cfg.data_time_unit,
        &cfg.data_flow_unit,
        &cfg.case_time_unit,
        &cfg.case_flow_unit,
        &cfg.provenance,
    ] {
        if text.trim().is_empty() || text.len() > 256 || text.chars().any(char::is_control) {
            return Err("invalid unit or provenance assertion".into());
        }
    }
    let waveform = parse_waveform(&data, &cfg)?;
    let period = waveform[waveform.len() - 1].0;
    let (step, steps) = one_d::timing(&source)?;
    let simulated_time = step * steps as f64;
    if !simulated_time.is_finite()
        || simulated_time <= 0.0
        || !((simulated_time / period).is_finite())
        || simulated_time / period > 1_000_000.0
    {
        return Err("simulation duration or cycle count out of bounds".into());
    }
    let (case, name) = replace(&source, &waveform)?;
    let output = Path::new(options["--output"]);
    private_dir(output)?;
    private_file(&output.join("source.in"))?.write_all(&source)?;
    private_file(&output.join("waveform.csv"))?.write_all(&data)?;
    private_file(&output.join("config.json"))?.write_all(&config)?;
    private_file(&output.join("case.in"))?.write_all(&case)?;
    write_json(
        &output.join("inlet-preparation.json"),
        &json!({"schema":"heart-1d-inlet-preparation-v1", "scope":"caller-supplied periodic inlet; research only, not patient or clinical validation", "source_sha256":digest(&source),"waveform_sha256":digest(&data),"config_sha256":digest(&config),"case_sha256":digest(&case),"table":name,"sample_count":waveform.len(),"period_case_units":period,"endpoint_difference_case_units":(waveform[0].1-waveform[waveform.len()-1].1).abs(),"endpoint_tolerance_case_units":cfg.endpoint_tolerance_case_units,"simulated_time_case_units":simulated_time,"transform":{"time_scale":cfg.time_case_units_per_data_unit,"time_offset":cfg.time_offset_case_units,"flow_scale":cfg.flow_case_units_per_data_unit,"flow_offset":cfg.flow_offset_case_units},"units_asserted":{"data_time":cfg.data_time_unit,"data_flow":cfg.data_flow_unit,"case_time":cfg.case_time_unit,"case_flow":cfg.case_flow_unit},"provenance_asserted":cfg.provenance,"periodicity":"repeat, piecewise linear between supplied points; no smoothing or extrapolation","initial_state":"case initial values are unchanged and may differ from the inlet waveform at time zero","uncertainty":"not propagated"}),
    )?;
    println!(
        "1D inlet prepared: {} (research use only)",
        output.display()
    );
    Ok(())
}
