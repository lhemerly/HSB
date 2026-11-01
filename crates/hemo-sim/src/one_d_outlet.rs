//! Prepare one explicit RCR outlet without modifying shared source tables.
use super::*;
use std::{ffi::OsString, fmt::Write as _};

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct Config {
    schema: String,
    segment: String,
    proximal_resistance: f64,
    compliance: f64,
    distal_resistance: f64,
    distal_pressure: f64,
    resistance_case_units_per_input_unit: f64,
    compliance_case_units_per_input_unit: f64,
    pressure_case_units_per_input_unit: f64,
    pressure_offset_case_units: f64,
    input_resistance_unit: String,
    input_compliance_unit: String,
    input_pressure_unit: String,
    case_resistance_unit: String,
    case_compliance_unit: String,
    case_pressure_unit: String,
    pressure_reference: String,
    provenance: String,
}

fn positive(v: f64) -> Result<f64> {
    if v.is_finite() && v > 0.0 {
        Ok(v)
    } else {
        Err("expected finite positive parameter or scale".into())
    }
}

fn prepare(source: &[u8], cfg: &Config, values: [f64; 4]) -> Result<(Vec<u8>, Value)> {
    one_d::validate_case(source)?;
    let text = std::str::from_utf8(source)?;
    let mut tables: HashMap<String, (String, Vec<f64>)> = HashMap::new();
    let mut current: Option<(String, Vec<f64>)> = None;
    let mut selected: Option<Vec<String>> = None;
    let mut segments: Vec<Vec<String>> = Vec::new();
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
        if let Some((name, data)) = current.as_mut() {
            if words == ["ENDDATATABLE"] {
                let key = name.to_ascii_lowercase();
                if tables
                    .insert(key, (name.clone(), std::mem::take(data)))
                    .is_some()
                {
                    return Err("duplicate table name".into());
                }
                current = None;
            } else {
                if words.len() != 2 {
                    return Err("invalid table row".into());
                }
                let value: f64 = words[1].parse()?;
                if !value.is_finite() {
                    return Err("nonfinite table value".into());
                }
                data.push(value);
            }
            continue;
        }
        if words[0] == "DATATABLE" {
            if words.len() != 3 || words[2] != "LIST" {
                return Err("only inline LIST tables are supported".into());
            }
            current = Some((words[1].to_owned(), Vec::new()));
        }
        if words[0] == "SEGMENT" {
            if words.len() != 17 {
                return Err("invalid segment card".into());
            }
            let segment: Vec<String> = words.iter().map(|x| (*x).to_owned()).collect();
            if words[1] == cfg.segment {
                if selected.is_some() {
                    return Err("duplicate target segment".into());
                }
                selected = Some(segment.clone());
            }
            segments.push(segment);
        }
    }
    if current.is_some() {
        return Err("unterminated table".into());
    }
    let selected = selected.ok_or("target segment not found")?;
    if selected[15] != "RCR" {
        return Err("target must already be an RCR outlet".into());
    }
    let outlet_node: u64 = selected[6].parse()?;
    for segment in &segments {
        if segment[1] != selected[1] && segment[5].parse::<u64>()? == outlet_node {
            return Err("target outlet node is also another segment inlet".into());
        }
    }
    let (old_name, old_values) = tables
        .get(&selected[16].to_ascii_lowercase())
        .ok_or("outlet table not found")?;
    if *old_name != selected[16] || !(3..=4).contains(&old_values.len()) {
        return Err("RCR outlet table must contain three or four values".into());
    }
    let new_name = (0..10_000)
        .map(|i| format!("HEART_RCR_{i}"))
        .find(|n| !tables.contains_key(&n.to_ascii_lowercase()))
        .ok_or("no available table name")?;
    let mut output = String::from("# RCR outlet prepared; see outlet-preparation.json.\n");
    for line in text.lines() {
        let body = line.split('#').next().unwrap_or("");
        let mut words: Vec<String> = body.split_whitespace().map(str::to_owned).collect();
        if words.first().is_some_and(|w| w == "SEGMENT") && words.get(1) == Some(&cfg.segment) {
            words[16] = new_name.clone();
            output.push_str(&words.join(" "));
        } else {
            output.push_str(body);
        }
        output.push('\n');
    }
    writeln!(output, "DATATABLE {new_name} LIST")?;
    for value in values {
        writeln!(output, "0.0 {value:.17e}")?;
    }
    output.push_str("ENDDATATABLE\n");
    if output.len() as u64 > MAX_INPUT {
        return Err("prepared case size limit".into());
    }
    one_d::validate_case(output.as_bytes())?;
    let old = json!({"table":old_name,"proximal_resistance":old_values[0],"compliance":old_values[1],"distal_resistance":old_values[2],"distal_pressure":if old_values.len()==4 {old_values[3]} else {0.0},"distal_pressure_implicit_zero":old_values.len()==3});
    Ok((
        output.into_bytes(),
        json!({"original":old,"new_table":new_name}),
    ))
}

pub(super) fn run(args: &[OsString]) -> Result<()> {
    const HELP: &str = "Usage: hemo-sim prepare-1d-outlet --case CASE.in --config CONFIG.json --output NEW_DIRECTORY\nReplaces one selected RCR outlet using explicitly supplied parameters and unit factors. Research only.";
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
    if options.len() != 3
        || !["--case", "--config", "--output"]
            .iter()
            .all(|k| options.contains_key(k))
    {
        return Err(HELP.into());
    }
    let source = bounded_file(Path::new(options["--case"]), MAX_INPUT)?;
    let config = bounded_file(Path::new(options["--config"]), MAX_INPUT)?;
    let cfg: Config = serde_json::from_value(serde_json::from_slice::<Unique>(&config)?.0)?;
    if cfg.schema != "heart-1d-rcr-outlet-setup-v1" {
        return Err("unsupported RCR configuration schema".into());
    }
    for text in [
        &cfg.segment,
        &cfg.input_resistance_unit,
        &cfg.input_compliance_unit,
        &cfg.input_pressure_unit,
        &cfg.case_resistance_unit,
        &cfg.case_compliance_unit,
        &cfg.case_pressure_unit,
        &cfg.pressure_reference,
        &cfg.provenance,
    ] {
        if text.trim().is_empty() || text.len() > 256 || text.chars().any(char::is_control) {
            return Err("invalid segment, unit or provenance assertion".into());
        }
    }
    let rs = positive(cfg.resistance_case_units_per_input_unit)?;
    let cs = positive(cfg.compliance_case_units_per_input_unit)?;
    let ps = positive(cfg.pressure_case_units_per_input_unit)?;
    if !cfg.distal_pressure.is_finite() || !cfg.pressure_offset_case_units.is_finite() {
        return Err("invalid distal pressure or offset".into());
    }
    let rp = positive(positive(cfg.proximal_resistance)? * rs)?;
    let c = positive(positive(cfg.compliance)? * cs)?;
    let rd = positive(positive(cfg.distal_resistance)? * rs)?;
    let pd = cfg.distal_pressure * ps + cfg.pressure_offset_case_units;
    if !pd.is_finite() {
        return Err("distal pressure conversion overflow".into());
    }
    // Check the arithmetic order used by the pinned solver's alpha calculation.
    let denominator = positive(positive(rp * rd)? * c)?;
    positive((rp + rd) / denominator)?;
    let (case, change) = prepare(&source, &cfg, [rp, c, rd, pd])?;
    let output = Path::new(options["--output"]);
    private_dir(output)?;
    private_file(&output.join("source.in"))?.write_all(&source)?;
    private_file(&output.join("config.json"))?.write_all(&config)?;
    private_file(&output.join("case.in"))?.write_all(&case)?;
    write_json(
        &output.join("outlet-preparation.json"),
        &json!({"schema":"heart-1d-rcr-outlet-preparation-v1","scope":"caller-supplied RCR outlet; research only, not patient or clinical validation","source_sha256":digest(&source),"config_sha256":digest(&config),"case_sha256":digest(&case),"segment":cfg.segment,"change":change,"case_values":{"proximal_resistance":rp,"compliance":c,"distal_resistance":rd,"distal_pressure":pd},"input_values":{"proximal_resistance":cfg.proximal_resistance,"compliance":cfg.compliance,"distal_resistance":cfg.distal_resistance,"distal_pressure":cfg.distal_pressure},"conversion":{"resistance_scale":rs,"compliance_scale":cs,"pressure_scale":ps,"pressure_offset":cfg.pressure_offset_case_units},"units_asserted":{"input_resistance":cfg.input_resistance_unit,"input_compliance":cfg.input_compliance_unit,"input_pressure":cfg.input_pressure_unit,"case_resistance":cfg.case_resistance_unit,"case_compliance":cfg.case_compliance_unit,"case_pressure":cfg.case_pressure_unit},"pressure_reference_asserted":cfg.pressure_reference,"provenance_asserted":cfg.provenance,"other_outlets":"unchanged; new table isolated even if original was shared","uncertainty":"not propagated"}),
    )?;
    println!(
        "1D RCR outlet prepared: {} (research use only)",
        output.display()
    );
    Ok(())
}
