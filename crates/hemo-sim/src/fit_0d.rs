//! Deterministic finite-grid fitting with an external svZeroDSolver; research only.
use super::*;
use std::ffi::OsString;

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct Config {
    schema: String,
    pointer: String,
    candidates: Vec<f64>,
    field: String,
    objective: String,
    time_scale: f64,
    time_offset: f64,
    value_scale: f64,
    value_offset: f64,
    time_unit: String,
    value_unit: String,
    provenance: String,
}

fn valid_label(s: &str) -> bool {
    !s.trim().is_empty() && s.len() <= 256 && !s.chars().any(char::is_control)
}

pub(super) fn run(args: &[OsString]) -> Result<()> {
    const HELP: &str = "Usage: hemo-sim fit-0d --solver SVZERODSOLVER --case CASE.json --data OBSERVATIONS.csv --config FIT.json --output NEW_DIRECTORY\nExhaustive single-parameter candidate search against supplied observations; research only.";
    if args.len() == 1 && (args[0] == "--help" || args[0] == "-h") {
        println!("{HELP}");
        return Ok(());
    }
    if !cfg!(target_os = "linux") {
        return Err("the bounded external solver runner requires Linux".into());
    }
    let mut opts = HashMap::new();
    let mut it = args.iter();
    while let Some(key) = it.next() {
        let key = key.to_str().ok_or("invalid option")?;
        if opts
            .insert(key, it.next().ok_or("missing option value")?)
            .is_some()
        {
            return Err("duplicate option".into());
        }
    }
    if opts.len() != 5
        || !["--solver", "--case", "--data", "--config", "--output"]
            .iter()
            .all(|k| opts.contains_key(k))
    {
        return Err(HELP.into());
    }
    let source = bounded_file(Path::new(opts["--case"]), MAX_INPUT)?;
    let data = bounded_file(Path::new(opts["--data"]), MAX_INPUT)?;
    let config = bounded_file(Path::new(opts["--config"]), MAX_INPUT)?;
    let cfg: Config = serde_json::from_value(serde_json::from_slice::<Unique>(&config)?.0)?;
    if cfg.schema != "heart-svzerod-grid-fit-v1"
        || !(2..=12).contains(&cfg.candidates.len())
        || cfg.candidates.iter().any(|v| !v.is_finite())
        || cfg.candidates.windows(2).any(|v| v[0] >= v[1])
        || cfg.pointer.contains('=')
        || !valid_label(&cfg.field)
        || !valid_label(&cfg.time_unit)
        || !valid_label(&cfg.value_unit)
        || !valid_label(&cfg.provenance)
        || !["rmse", "standardized_rmse"].contains(&cfg.objective.as_str())
        || !cfg.time_scale.is_finite()
        || cfg.time_scale <= 0.0
        || !cfg.time_offset.is_finite()
        || !cfg.value_scale.is_finite()
        || cfg.value_scale == 0.0
        || !cfg.value_offset.is_finite()
    {
        return Err("invalid fit configuration".into());
    }
    let observations = observe::parse_data(&data)?;
    if cfg.objective == "standardized_rmse"
        && std::str::from_utf8(&data)?
            .lines()
            .next()
            .map(|s| s.trim_end_matches('\r'))
            != Some("time,value,stddev")
    {
        return Err("standardized objective requires observation standard deviations".into());
    }
    for &value in &cfg.candidates {
        edit_case(&source, &[format!("{}={value}", cfg.pointer)])?;
    }
    let solver = Path::new(opts["--solver"]).canonicalize()?;
    let solver_hash = digest(&bounded_file(&solver, MAX_ARTIFACT)?);
    let sidecar = solver
        .parent()
        .ok_or("invalid solver path")?
        .join("libsvzero_interface.so");
    let sidecar_hash = if sidecar.exists() {
        Some(digest(&bounded_file(&sidecar, MAX_ARTIFACT)?))
    } else {
        None
    };
    let output = Path::new(opts["--output"]);
    private_dir(output)?;
    let output = output.canonicalize()?;
    private_file(&output.join("source.json"))?.write_all(&source)?;
    private_file(&output.join("observations.csv"))?.write_all(&data)?;
    private_file(&output.join("config.json"))?.write_all(&config)?;
    let transform = observe::Transform {
        time_scale: cfg.time_scale,
        time_offset: cfg.time_offset,
        value_scale: cfg.value_scale,
        value_offset: cfg.value_offset,
    };
    let score_key = if cfg.objective == "rmse" {
        "root_mean_square_error"
    } else {
        "standardized_rmse"
    };
    let mut results = Vec::new();
    for (i, &value) in cfg.candidates.iter().enumerate() {
        let name = format!("candidate-{i:03}");
        let candidate_dir = output.join(&name);
        let arguments: Vec<OsString> = vec![
            "--solver".into(),
            solver.as_os_str().to_owned(),
            "--case".into(),
            output.join("source.json").into_os_string(),
            "--output".into(),
            candidate_dir.as_os_str().to_owned(),
            "--units".into(),
            "unverified".into(),
            "--provenance".into(),
            cfg.provenance.clone().into(),
            "--set".into(),
            format!("{}={value}", cfg.pointer).into(),
        ];
        run_arguments(arguments).map_err(|e| format!("candidate {i} failed: {e}"))?;
        let run = compare::read_run(&candidate_dir)?;
        if run.receipt["solver_sha256"] != solver_hash
            || run.receipt["sidecar_sha256"] != json!(sidecar_hash)
            || run.receipt["source_sha256"] != digest(&source)
        {
            return Err("candidate solver or source identity changed during fit".into());
        }
        let stats = observe::calculate(&run.plot, &cfg.field, &observations, transform)?;
        let score = stats[score_key]
            .as_f64()
            .filter(|x| x.is_finite())
            .ok_or("objective requires observation standard deviations")?;
        let metrics = json!({"schema":"heart-svzerod-grid-fit-candidate-v1","candidate_index":i,"parameter_value":value,"objective":cfg.objective,"score":score,"run_receipt_sha256":run.receipt_hash,"comparison":stats});
        write_json(&candidate_dir.join("fit-comparison.json"), &metrics)?;
        results.push(json!({"candidate_index":i,"directory":name,"parameter_value":value,"score":score,"comparison_sha256":digest(&bounded_file(&candidate_dir.join("fit-comparison.json"),MAX_OUTPUT)?),"run_receipt_sha256":run.receipt_hash}));
    }
    let best = results
        .iter()
        .enumerate()
        .min_by(|(_, a), (_, b)| {
            a["score"]
                .as_f64()
                .unwrap()
                .total_cmp(&b["score"].as_f64().unwrap())
        })
        .ok_or("no candidates")?
        .0;
    let minimum = results[best]["score"].as_f64().ok_or("invalid score")?;
    let ties = results
        .iter()
        .filter(|v| v["score"].as_f64() == Some(minimum))
        .count();
    let summary = json!({"schema":"heart-svzerod-grid-fit-result-v1","status":"completed","scope":"single-parameter finite candidate search; research only, not clinical validation","source_sha256":digest(&source),"observations_sha256":digest(&data),"config_sha256":digest(&config),"solver_sha256":solver_hash,"sidecar_sha256":sidecar_hash,"parameter_pointer":cfg.pointer,"field":cfg.field,"objective":cfg.objective,"best_index":best,"best_value":cfg.candidates[best],"best_score":minimum,"exact_ties":ties,"candidate_results":results,"observation_role":"calibration","limits":{"maximum_candidates":12,"per_run_wall_seconds":WALL_SECS},"limitations":"finite grid, one field and one parameter; no identifiability, uncertainty interval, independent validation or clinical inference"});
    write_json(&output.join("fit.json.partial"), &summary)?;
    fs::rename(output.join("fit.json.partial"), output.join("fit.json"))?;
    println!("Grid fit complete: {} (research only)", output.display());
    Ok(())
}
