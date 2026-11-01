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
    #[serde(default)]
    second_parameter: Option<ParameterGrid>,
    #[serde(default)]
    near_best_score_delta: Option<f64>,
    #[serde(default)]
    additional_channels: Vec<Channel>,
}

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct Channel {
    field: String,
    time_scale: f64,
    time_offset: f64,
    value_scale: f64,
    value_offset: f64,
    time_unit: String,
    value_unit: String,
    provenance: String,
}

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct ParameterGrid {
    pointer: String,
    candidates: Vec<f64>,
}

fn valid_label(s: &str) -> bool {
    !s.trim().is_empty() && s.len() <= 256 && !s.chars().any(char::is_control)
}

fn combined_standardized_rmse(stats: &[Value]) -> Result<f64> {
    let mut channels = Vec::with_capacity(stats.len());
    for item in stats {
        let score = item["standardized_rmse"]
            .as_f64()
            .filter(|v| v.is_finite() && *v >= 0.0)
            .ok_or("invalid channel score")?;
        let count = item["sample_count"]
            .as_u64()
            .filter(|v| *v > 0)
            .ok_or("invalid channel sample count")?;
        channels.push((score, count as f64));
    }
    let scale = channels.iter().fold(0.0_f64, |m, (score, _)| m.max(*score));
    if scale == 0.0 {
        return Ok(0.0);
    }
    let count: f64 = channels.iter().map(|(_, n)| n).sum();
    let sum: f64 = channels.iter().map(|(v, n)| n * (v / scale).powi(2)).sum();
    let result = scale * (sum / count).sqrt();
    if !result.is_finite() {
        return Err("combined objective overflow".into());
    }
    Ok(result)
}

pub(super) fn run(args: &[OsString]) -> Result<()> {
    const HELP: &str = "Usage: hemo-sim fit-0d --solver SVZERODSOLVER (--case CASE.json | --prepared PREPARED_DIR --segmentation SEGMENTED_DIR [--labelmap ORIGINAL.nrrd] [--centerline ORIGINAL.vtp]) [--inlet INLET_DIR] --data OBSERVATIONS.csv [--data ADDITIONAL.csv ...] --config FIT.json --output NEW_DIRECTORY [--validation-config JSON --validation-data CSV ...]\nExhaustive one- or two-parameter candidate search and optional holdout comparisons; research only.";
    if args.len() == 1 && (args[0] == "--help" || args[0] == "-h") {
        println!("{HELP}");
        return Ok(());
    }
    if !cfg!(target_os = "linux") {
        return Err("the bounded external solver runner requires Linux".into());
    }
    let mut opts = HashMap::new();
    let mut data_paths = Vec::new();
    let mut validation_paths = Vec::new();
    let mut it = args.iter();
    while let Some(key) = it.next() {
        let key = key.to_str().ok_or("invalid option")?;
        let value = it.next().ok_or("missing option value")?;
        if key == "--data" {
            data_paths.push(value);
            continue;
        }
        if key == "--validation-data" {
            validation_paths.push(value);
            continue;
        }
        if opts.insert(key, value).is_some() {
            return Err("duplicate option".into());
        }
    }
    let inlet_count = usize::from(opts.contains_key("--inlet"));
    let labelmap_count = usize::from(opts.contains_key("--labelmap"));
    let centerline_count = usize::from(opts.contains_key("--centerline"));
    let validation_count = usize::from(opts.contains_key("--validation-config"));
    let direct = opts.len() == 4 + inlet_count + validation_count && opts.contains_key("--case");
    let prepared = opts.len()
        == 5 + inlet_count + labelmap_count + centerline_count + validation_count
        && opts.contains_key("--prepared")
        && opts.contains_key("--segmentation");
    if !(direct || prepared)
        || data_paths.is_empty()
        || data_paths.len() > 4
        || (validation_count == 1) != !validation_paths.is_empty()
        || !["--solver", "--config", "--output"]
            .iter()
            .all(|k| opts.contains_key(k))
    {
        return Err(HELP.into());
    }
    let prepared_input = if prepared {
        Some(prepared_fit::load(
            Path::new(opts["--prepared"]),
            Path::new(opts["--segmentation"]),
            opts.get("--labelmap").map(Path::new),
            opts.get("--centerline").map(Path::new),
        )?)
    } else {
        None
    };
    let base_source = match &prepared_input {
        Some(input) => input.case.clone(),
        None => bounded_file(Path::new(opts["--case"]), MAX_INPUT)?,
    };
    let inlet_input = opts
        .get("--inlet")
        .map(|dir| inlet_0d::InletInput::load(Path::new(dir), &base_source))
        .transpose()?;
    let inlet_waveform = opts
        .get("--inlet")
        .map(|dir| Path::new(dir).join("waveform.csv").into_os_string());
    let holdout = opts
        .get("--validation-config")
        .map(|path| {
            image_fit_validation::Plan::preflight(
                Path::new(path),
                &validation_paths,
                &data_paths,
                inlet_waveform.as_ref(),
            )
        })
        .transpose()?;
    let source = inlet_input
        .as_ref()
        .map_or_else(|| base_source.clone(), |input| input.case.clone());
    let data_files: Vec<Vec<u8>> = data_paths
        .iter()
        .map(|path| bounded_file(Path::new(path), MAX_INPUT))
        .collect::<Result<_>>()?;
    let data = &data_files[0];
    let config = bounded_file(Path::new(opts["--config"]), MAX_INPUT)?;
    let cfg: Config = serde_json::from_value(serde_json::from_slice::<Unique>(&config)?.0)?;
    if ![
        "heart-svzerod-grid-fit-v1",
        "heart-svzerod-grid-fit-v2",
        "heart-svzerod-grid-fit-v3",
    ]
    .contains(&cfg.schema.as_str())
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
    let multi = cfg.schema == "heart-svzerod-grid-fit-v3";
    let joint = cfg.schema != "heart-svzerod-grid-fit-v1";
    if multi {
        if !(1..=3).contains(&cfg.additional_channels.len())
            || data_files.len() != cfg.additional_channels.len() + 1
            || cfg.objective != "standardized_rmse"
        {
            return Err(
                "v3 requires 2-4 matching data files and the standardized objective".into(),
            );
        }
        for channel in &cfg.additional_channels {
            if !valid_label(&channel.field)
                || !valid_label(&channel.time_unit)
                || !valid_label(&channel.value_unit)
                || !valid_label(&channel.provenance)
                || !channel.time_scale.is_finite()
                || channel.time_scale <= 0.0
                || !channel.time_offset.is_finite()
                || !channel.value_scale.is_finite()
                || channel.value_scale == 0.0
                || !channel.value_offset.is_finite()
            {
                return Err("invalid additional channel".into());
            }
        }
    } else if !cfg.additional_channels.is_empty() || data_files.len() != 1 {
        return Err("v1 and v2 require exactly one data file".into());
    }
    if !joint && (cfg.second_parameter.is_some() || cfg.near_best_score_delta.is_some()) {
        return Err("v1 fit does not support joint parameters or a score band".into());
    }
    if joint {
        let second = cfg
            .second_parameter
            .as_ref()
            .ok_or("joint fit requires a second parameter")?;
        let delta = cfg
            .near_best_score_delta
            .ok_or("joint fit requires a score band")?;
        if !(2..=12).contains(&second.candidates.len())
            || second.pointer == cfg.pointer
            || second.pointer.contains('=')
            || second.candidates.iter().any(|v| !v.is_finite())
            || second.candidates.windows(2).any(|v| v[0] >= v[1])
            || cfg.candidates.len().saturating_mul(second.candidates.len()) > 25
            || !delta.is_finite()
            || delta < 0.0
        {
            return Err("invalid joint fit grid or score band".into());
        }
    }
    let observations: Vec<_> = data_files
        .iter()
        .map(|v| observe::parse_data(v))
        .collect::<Result<_>>()?;
    for data in &data_files {
        if cfg.objective == "standardized_rmse"
            && std::str::from_utf8(data)?
                .lines()
                .next()
                .map(|s| s.trim_end_matches('\r'))
                != Some("time,value,stddev")
        {
            return Err("standardized objective requires observation standard deviations".into());
        }
    }
    let mut combinations = Vec::new();
    for &value in &cfg.candidates {
        if let Some(second) = &cfg.second_parameter {
            for &second_value in &second.candidates {
                let changes = vec![
                    format!("{}={value}", cfg.pointer),
                    format!("{}={second_value}", second.pointer),
                ];
                edit_case(&source, &changes)?;
                combinations.push((value, Some(second_value), changes));
            }
        } else {
            let changes = vec![format!("{}={value}", cfg.pointer)];
            edit_case(&source, &changes)?;
            combinations.push((value, None, changes));
        }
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
    let prepared_provenance = if let Some(input) = &prepared_input {
        let varied = cfg.pointer == input.pointer
            || cfg
                .second_parameter
                .as_ref()
                .is_some_and(|p| p.pointer == input.pointer);
        Some(input.persist(&output, varied)?)
    } else {
        None
    };
    let inlet_provenance = if let Some(input) = &inlet_input {
        let mut pointers = vec![cfg.pointer.as_str()];
        if let Some(second) = &cfg.second_parameter {
            pointers.push(second.pointer.as_str());
        }
        Some(input.persist(&output, &pointers, &data_files)?)
    } else {
        None
    };
    private_file(&output.join("observations.csv"))?.write_all(data)?;
    for (i, extra) in data_files.iter().enumerate().skip(1) {
        private_file(&output.join(format!("observations-{i:03}.csv")))?.write_all(extra)?;
    }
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
    for (i, (value, second_value, changes)) in combinations.iter().enumerate() {
        let name = format!("candidate-{i:03}");
        let candidate_dir = output.join(&name);
        let mut arguments: Vec<OsString> = vec![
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
        ];
        for change in changes {
            arguments.push("--set".into());
            arguments.push(change.into());
        }
        run_arguments(arguments).map_err(|e| format!("candidate {i} failed: {e}"))?;
        let run = compare::read_run(&candidate_dir)?;
        if run.receipt["solver_sha256"] != solver_hash
            || run.receipt["sidecar_sha256"] != json!(sidecar_hash)
            || run.receipt["source_sha256"] != digest(&source)
        {
            return Err("candidate solver or source identity changed during fit".into());
        }
        let stats = observe::calculate(&run.plot, &cfg.field, &observations[0], transform)?;
        let mut all_stats = vec![stats.clone()];
        let mut extra_reports = Vec::new();
        for (j, channel) in cfg.additional_channels.iter().enumerate() {
            let extra_transform = observe::Transform {
                time_scale: channel.time_scale,
                time_offset: channel.time_offset,
                value_scale: channel.value_scale,
                value_offset: channel.value_offset,
            };
            let extra = observe::calculate(
                &run.plot,
                &channel.field,
                &observations[j + 1],
                extra_transform,
            )?;
            extra_reports.push(json!({"field":channel.field,"observations_sha256":digest(&data_files[j+1]),"comparison":extra}));
            all_stats.push(extra);
        }
        let single_score = stats[score_key]
            .as_f64()
            .filter(|x| x.is_finite())
            .ok_or("objective requires observation standard deviations")?;
        let score = if multi {
            combined_standardized_rmse(&all_stats)?
        } else {
            single_score
        };
        let mut metrics = json!({"schema":"heart-svzerod-grid-fit-candidate-v1","candidate_index":i,"parameter_value":value,"objective":cfg.objective,"score":score,"run_receipt_sha256":run.receipt_hash,"comparison":stats});
        if joint {
            metrics["schema"] = json!("heart-svzerod-grid-fit-candidate-v2");
            metrics["second_parameter_value"] = json!(second_value);
        }
        if multi {
            metrics["schema"] = json!("heart-svzerod-grid-fit-candidate-v3");
            metrics["additional_comparisons"] = json!(extra_reports);
        }
        write_json(&candidate_dir.join("fit-comparison.json"), &metrics)?;
        let mut row = json!({"candidate_index":i,"directory":name,"parameter_value":value,"score":score,"comparison_sha256":digest(&bounded_file(&candidate_dir.join("fit-comparison.json"),MAX_OUTPUT)?),"run_receipt_sha256":run.receipt_hash});
        if joint {
            row["second_parameter_value"] = json!(second_value);
        }
        results.push(row);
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
    let mut summary = json!({"schema":"heart-svzerod-grid-fit-result-v1","status":"completed","scope":"single-parameter finite candidate search; research only, not clinical validation","source_sha256":digest(&source),"observations_sha256":digest(data),"config_sha256":digest(&config),"solver_sha256":solver_hash,"sidecar_sha256":sidecar_hash,"parameter_pointer":cfg.pointer,"field":cfg.field,"objective":cfg.objective,"best_index":best,"best_value":combinations[best].0,"best_score":minimum,"exact_ties":ties,"candidate_results":results,"observation_role":"calibration","limits":{"maximum_candidates":if joint {25} else {12},"per_run_wall_seconds":WALL_SECS},"limitations":"finite grid, one field and one parameter; no identifiability, uncertainty interval, independent validation or clinical inference"});
    if let Some(second) = &cfg.second_parameter {
        let delta = cfg.near_best_score_delta.ok_or("missing score band")?;
        let selected: Vec<usize> = results
            .iter()
            .enumerate()
            .filter_map(|(i, row)| {
                let score = row["score"].as_f64()?;
                (score - minimum <= delta).then_some(i)
            })
            .collect();
        if selected.is_empty() {
            return Err("empty near-best set".into());
        }
        let first_range = selected
            .iter()
            .map(|&i| combinations[i].0)
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| {
                (lo.min(v), hi.max(v))
            });
        let second_range = selected
            .iter()
            .map(|&i| combinations[i].1.expect("joint value"))
            .fold((f64::INFINITY, f64::NEG_INFINITY), |(lo, hi), v| {
                (lo.min(v), hi.max(v))
            });
        summary["schema"] = json!("heart-svzerod-grid-fit-result-v2");
        summary["scope"] = json!(
            "two-parameter finite candidate search and caller-selected score band; research only, not clinical validation"
        );
        summary["second_parameter_pointer"] = json!(second.pointer);
        summary["best_second_value"] = json!(combinations[best].1);
        summary["near_best"] = json!({"score_delta":delta,"candidate_indices":selected,"parameter_ranges":[{"pointer":cfg.pointer,"minimum":first_range.0,"maximum":first_range.1},{"pointer":second.pointer,"minimum":second_range.0,"maximum":second_range.1}]});
        summary["limitations"] = json!(
            "finite grid, one field, caller-selected score band; not a confidence interval, posterior, proof of identifiability, independent validation or clinical inference"
        );
    }
    if multi {
        summary["schema"] = json!("heart-svzerod-grid-fit-result-v3");
        summary["scope"] = json!(
            "two-parameter finite grid fit to multiple fields; research only, not clinical validation"
        );
        summary["objective_definition"] = json!(
            "root mean square of all standardized residuals across all channels; observations weighted equally after standardization"
        );
        summary["additional_observation_files"] = json!(cfg.additional_channels.iter().enumerate().map(|(i, channel)| json!({"field":channel.field,"file":format!("observations-{:03}.csv",i+1),"sha256":digest(&data_files[i+1]),"time_unit_asserted":channel.time_unit,"value_unit_asserted":channel.value_unit,"provenance_asserted":channel.provenance})).collect::<Vec<_>>());
        summary["limitations"] = json!(
            "finite grid, caller-selected score band and measurement uncertainties; no confidence interval, posterior, model discrepancy, independent validation or clinical inference"
        );
    }
    if let Some(provenance) = prepared_provenance {
        summary["prepared_input_provenance"] = provenance;
    }
    if let Some(provenance) = inlet_provenance {
        summary["inlet_input_provenance"] = provenance;
    }
    write_json(&output.join("fit.json.partial"), &summary)?;
    fs::rename(output.join("fit.json.partial"), output.join("fit.json"))?;
    if let Some(plan) = holdout {
        let candidate = output.join(format!("candidate-{best:03}"));
        let fit_hash = digest(&bounded_file(&output.join("fit.json"), MAX_INPUT)?);
        let receipt_hash = results[best]["run_receipt_sha256"]
            .as_str()
            .ok_or("missing best candidate receipt hash")?;
        let validation = plan.run(&output, &candidate, receipt_hash, &fit_hash);
        match validation {
            Ok(record) => {
                let receipt = json!({"schema":"heart-svzerod-fit-validation-result-v1", "status":"completed", "fit_sha256":fit_hash, "best_candidate":format!("candidate-{best:03}"), "best_run_receipt_sha256":receipt_hash, "validation":record, "scope":"research comparison; no clinical validation"});
                write_json(&output.join("validation.json.partial"), &receipt)?;
                fs::rename(
                    output.join("validation.json.partial"),
                    output.join("validation.json"),
                )?;
            }
            Err(error) => {
                let failure = json!({"schema":"heart-svzerod-fit-validation-failure-v1", "status":"failed", "fit_sha256":fit_hash, "best_candidate":format!("candidate-{best:03}"), "limitations":"fit completed but holdout comparison failed; partial validation outputs retained"});
                write_json(&output.join("validation-failure.json"), &failure)?;
                return Err(format!("fit-0d holdout comparison failed: {error}").into());
            }
        }
    }
    println!("Grid fit complete: {} (research only)", output.display());
    Ok(())
}
