//! Explicit periodic FLOW waveform preparation for the external 0D solver.
use super::*;
use std::ffi::OsString;

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct Config {
    schema: String,
    boundary_name: String,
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
    #[serde(default)]
    solver_rho_infty: Option<f64>,
}
fn valid_label(s: &str) -> bool {
    !s.trim().is_empty() && s.len() <= 256 && !s.chars().any(char::is_control)
}
fn count_value(value: &Value, needle: &str) -> usize {
    match value {
        Value::String(s) => usize::from(s == needle),
        Value::Array(a) => a.iter().map(|v| count_value(v, needle)).sum(),
        Value::Object(o) => o.values().map(|v| count_value(v, needle)).sum(),
        _ => 0,
    }
}
fn make_case(source: &[u8], raw: &[u8], config: &[u8]) -> Result<(Vec<u8>, Value, usize)> {
    let cfg: Config = serde_json::from_value(serde_json::from_slice::<Unique>(config)?.0)?;
    if !["heart-0d-inlet-setup-v1", "heart-0d-inlet-setup-v2"].contains(&cfg.schema.as_str())
        || cfg.periodicity != "repeat"
        || ![
            &cfg.boundary_name,
            &cfg.data_time_unit,
            &cfg.data_flow_unit,
            &cfg.case_time_unit,
            &cfg.case_flow_unit,
            &cfg.provenance,
        ]
        .iter()
        .all(|s| valid_label(s))
        || !cfg.time_case_units_per_data_unit.is_finite()
        || cfg.time_case_units_per_data_unit <= 0.0
        || !cfg.time_offset_case_units.is_finite()
        || !cfg.flow_case_units_per_data_unit.is_finite()
        || cfg.flow_case_units_per_data_unit == 0.0
        || !cfg.flow_offset_case_units.is_finite()
        || !cfg.endpoint_tolerance_case_units.is_finite()
        || cfg.endpoint_tolerance_case_units < 0.0
    {
        return Err("invalid 0D inlet configuration".into());
    }
    match (cfg.schema.as_str(), cfg.solver_rho_infty) {
        ("heart-0d-inlet-setup-v1", None) => {}
        ("heart-0d-inlet-setup-v2", Some(rho)) if rho.is_finite() && (0.0..=1.0).contains(&rho) => {
        }
        _ => {
            return Err(
                "v2 requires an explicit solver rho_infty in [0,1]; v1 cannot override it".into(),
            );
        }
    }
    validate_case(source)?;
    let mut case = serde_json::from_slice::<Unique>(source)?.0;
    let bcs = case["boundary_conditions"]
        .as_array()
        .ok_or("missing boundary conditions")?;
    let matching: Vec<usize> = bcs
        .iter()
        .enumerate()
        .filter_map(|(i, bc)| (bc["bc_name"].as_str() == Some(&cfg.boundary_name)).then_some(i))
        .collect();
    if matching.len() != 1 || bcs[matching[0]]["bc_type"] != "FLOW" {
        return Err("boundary must identify exactly one FLOW condition".into());
    }
    let index = matching[0];
    let bc_values = bcs[index]["bc_values"]
        .as_object()
        .ok_or("invalid FLOW values")?;
    if bc_values.len() != 2 || !bc_values.contains_key("t") || !bc_values.contains_key("Q") {
        return Err("FLOW boundary must contain only t and Q arrays".into());
    }
    let old_t = bc_values["t"]
        .as_array()
        .ok_or("invalid source time array")?;
    let old_q = bc_values["Q"]
        .as_array()
        .ok_or("invalid source flow array")?;
    if old_t.len() < 2 || old_t.len() != old_q.len() {
        return Err("invalid source waveform length".into());
    }
    let old_times: Vec<f64> = old_t
        .iter()
        .map(|v| {
            v.as_f64()
                .filter(|x| x.is_finite())
                .ok_or("invalid source time")
        })
        .collect::<std::result::Result<_, _>>()?;
    if old_times[0] != 0.0
        || old_times.windows(2).any(|w| w[0] >= w[1])
        || old_q
            .iter()
            .any(|v| v.as_f64().is_none_or(|x| !x.is_finite()))
    {
        return Err("invalid source waveform".into());
    }
    let vessels = case["vessels"].as_array().ok_or("missing vessels")?;
    let inlets = vessels
        .iter()
        .filter(|v| v["boundary_conditions"]["inlet"].as_str() == Some(&cfg.boundary_name))
        .count();
    if inlets != 1 || count_value(&case, &cfg.boundary_name) != 2 {
        return Err("FLOW boundary must be used by exactly one vessel inlet and not shared".into());
    }
    let mut lines = std::str::from_utf8(raw)?.lines();
    if lines.next().map(|s| s.trim_end_matches('\r')) != Some("time,value") {
        return Err("waveform CSV header must be time,value".into());
    }
    let mut times: Vec<f64> = Vec::new();
    let mut values: Vec<f64> = Vec::new();
    for line in lines {
        if line.len() > 4096 || times.len() >= MAX_SAMPLES as usize {
            return Err("waveform row limit".into());
        }
        let mut fields = line.trim_end_matches('\r').split(',');
        let t: f64 = fields.next().ok_or("missing time")?.parse()?;
        let q: f64 = fields.next().ok_or("missing flow")?.parse()?;
        if fields.next().is_some() || !t.is_finite() || !q.is_finite() {
            return Err("invalid waveform row".into());
        }
        let t = t * cfg.time_case_units_per_data_unit + cfg.time_offset_case_units;
        let q = q * cfg.flow_case_units_per_data_unit + cfg.flow_offset_case_units;
        if !t.is_finite() || !q.is_finite() || times.last().is_some_and(|prev| t <= *prev) {
            return Err("invalid or non-increasing converted waveform".into());
        }
        times.push(t);
        values.push(q);
    }
    if times.len() < 2
        || times[0] != 0.0
        || *times.last().ok_or("missing time")? != *old_times.last().ok_or("missing source time")?
    {
        return Err(
            "converted waveform must start at zero and preserve the existing period exactly".into(),
        );
    }
    let gap = (values[0] - values[values.len() - 1]).abs();
    if !gap.is_finite() || gap > cfg.endpoint_tolerance_case_units {
        return Err("periodic endpoint mismatch exceeds supplied tolerance".into());
    }
    let scale = values.iter().fold(0.0_f64, |a, v| a.max(v.abs()));
    let sample_mean = if scale == 0.0 {
        0.0
    } else {
        scale * (values.iter().map(|v| v / scale).sum::<f64>() / values.len() as f64)
    };
    if !sample_mean.is_finite() {
        return Err("flow sample mean overflow".into());
    }
    case["boundary_conditions"][index]["bc_values"]["t"] = json!(times);
    case["boundary_conditions"][index]["bc_values"]["Q"] = json!(values);
    let previous_rho = case["simulation_parameters"].get("rho_infty").cloned();
    if let Some(rho) = cfg.solver_rho_infty {
        case["simulation_parameters"]["rho_infty"] = json!(rho);
    }
    let edited = serde_json::to_vec(&case)?;
    if edited.len() as u64 > MAX_INPUT {
        return Err("edited case size limit".into());
    }
    validate_case(&edited)?;
    let mut record = json!({"schema":"heart-0d-inlet-preparation-v1","scope":"caller-supplied periodic FLOW boundary; research only, not patient or clinical validation","source_sha256":digest(source),"waveform_sha256":digest(raw),"config_sha256":digest(config),"case_sha256":digest(&edited),"boundary_name":cfg.boundary_name,"boundary_index":index,"sample_count":times.len(),"period_case_units":times[times.len()-1],"first_flow_case_units":values[0],"arithmetic_sample_mean_flow_case_units":sample_mean,"endpoint_difference_case_units":gap,"endpoint_tolerance_case_units":cfg.endpoint_tolerance_case_units,"transform":{"time_scale":cfg.time_case_units_per_data_unit,"time_offset":cfg.time_offset_case_units,"flow_scale":cfg.flow_case_units_per_data_unit,"flow_offset":cfg.flow_offset_case_units},"units_asserted":{"data_time":cfg.data_time_unit,"data_flow":cfg.data_flow_unit,"case_time":cfg.case_time_unit,"case_flow":cfg.case_flow_unit},"provenance_asserted":cfg.provenance,"periodicity":"repeat; solver linearly interpolates between supplied points","limitations":"period preserved; boundary location, units, sign, measurement provenance and uncertainty are caller assertions; initialization may differ from the first flow sample; no clinical validation"});
    if let Some(rho) = cfg.solver_rho_infty {
        record["schema"] = json!("heart-0d-inlet-preparation-v2");
        record["integrator_override"] = json!({"parameter":"rho_infty","previous_present":previous_rho.is_some(),"previous":previous_rho,"selected":rho,"note":"explicit caller selection; changes generalized-alpha time integration"});
    }
    Ok((edited, record, index))
}

pub(super) fn run(args: &[OsString]) -> Result<()> {
    const HELP: &str = "Usage: hemo-sim prepare-0d-inlet --case CASE.json --data WAVEFORM.csv --config CONFIG.json --output NEW_DIRECTORY\nReplaces one unshared periodic FLOW inlet with explicitly converted observations; research only.";
    if args.len() == 1 && (args[0] == "--help" || args[0] == "-h") {
        println!("{HELP}");
        return Ok(());
    }
    let mut opts = HashMap::new();
    let mut iter = args.iter();
    while let Some(key) = iter.next() {
        let key = key.to_str().ok_or("invalid option")?;
        if opts
            .insert(key, iter.next().ok_or("missing option value")?)
            .is_some()
        {
            return Err("duplicate option".into());
        }
    }
    if opts.len() != 4
        || !["--case", "--data", "--config", "--output"]
            .iter()
            .all(|k| opts.contains_key(k))
    {
        return Err(HELP.into());
    }
    let source = bounded_file(Path::new(opts["--case"]), MAX_INPUT)?;
    let data = bounded_file(Path::new(opts["--data"]), MAX_INPUT)?;
    let cfg = bounded_file(Path::new(opts["--config"]), MAX_INPUT)?;
    let (case, record, _) = make_case(&source, &data, &cfg)?;
    let output = Path::new(opts["--output"]);
    private_dir(output)?;
    for (name, bytes) in [
        ("source-case.json", &source),
        ("waveform.csv", &data),
        ("config.json", &cfg),
        ("case.json", &case),
    ] {
        private_file(&output.join(name))?.write_all(bytes)?;
    }
    write_json(&output.join("inlet-preparation.json.partial"), &record)?;
    fs::rename(
        output.join("inlet-preparation.json.partial"),
        output.join("inlet-preparation.json"),
    )?;
    println!("0D inlet prepared: {} (research only)", output.display());
    Ok(())
}

pub(super) struct InletInput {
    pub case: Vec<u8>,
    source: Vec<u8>,
    data: Vec<u8>,
    config: Vec<u8>,
    record: Vec<u8>,
    index: usize,
}
impl InletInput {
    pub(super) fn load(dir: &Path, expected: &[u8]) -> Result<Self> {
        let source = bounded_file(&dir.join("source-case.json"), MAX_INPUT)?;
        let data = bounded_file(&dir.join("waveform.csv"), MAX_INPUT)?;
        let config = bounded_file(&dir.join("config.json"), MAX_INPUT)?;
        let case = bounded_file(&dir.join("case.json"), MAX_INPUT)?;
        let record = bounded_file(&dir.join("inlet-preparation.json"), MAX_INPUT)?;
        let saved = serde_json::from_slice::<Unique>(&record)?.0;
        let (replayed, expected_record, index) = make_case(&source, &data, &config)?;
        if digest(&source) != digest(expected) || saved != expected_record || case != replayed {
            return Err("inlet preparation does not match the supplied source and waveform".into());
        }
        Ok(Self {
            case,
            source,
            data,
            config,
            record,
            index,
        })
    }
    pub(super) fn persist(
        &self,
        output: &Path,
        pointers: &[&str],
        observations: &[Vec<u8>],
    ) -> Result<Value> {
        let dir = output.join("inlet-provenance");
        private_dir(&dir)?;
        for (name, bytes) in [
            ("source-case.json", &self.source),
            ("waveform.csv", &self.data),
            ("config.json", &self.config),
            ("inlet-preparation.json", &self.record),
        ] {
            private_file(&dir.join(name))?.write_all(bytes)?;
        }
        let prefix = format!("/boundary_conditions/{}/bc_values/", self.index);
        Ok(
            json!({"schema":"heart-fit-inlet-input-v1","inlet_preparation_sha256":digest(&self.record),"inlet_source_case_sha256":digest(&self.source),"waveform_sha256":digest(&self.data),"inlet_config_sha256":digest(&self.config),"inlet_case_sha256":digest(&self.case),"fit_varies_inlet_values":pointers.iter().any(|p|p.starts_with(&prefix)),"fit_observation_matches_waveform":observations.iter().map(|v|digest(v)==digest(&self.data)).collect::<Vec<_>>(),"limitations":"hashes and case transformation checked; measurement identity, units, sign, periodicity and clinical meaning remain caller assertions"}),
        )
    }
}
