//! Compose existing image-to-0D research stages without hiding failures.
use super::*;
use std::ffi::{OsStr, OsString};

const HELP: &str = "Usage: hemo-sim image-fit --segmentation DIR --vessel-config JSON --case JSON --solver SVZERODSOLVER --fit-config JSON --data CSV [--data CSV ...] --output NEW_DIRECTORY [--centerline VTP] [--labelmap NRRD] [--inlet-data CSV --inlet-config JSON] [--validation-config JSON --validation-data CSV ...]\nRuns vessel preparation, optional inlet, a bounded 0D fit and optional holdout comparisons. Research only.";

fn argument(args: &mut Vec<OsString>, name: &str, value: &OsStr) {
    args.push(name.into());
    args.push(value.to_owned());
}
fn failure(output: &Path, stage: &str, error: Box<dyn std::error::Error>) -> Result<()> {
    let record = json!({"schema":"heart-image-fit-workflow-failure-v1", "status":"failed", "stage":stage, "scope":"research workflow; no clinical validation", "limitations":"partial outputs retained; inspect the reported stage and do not treat this as a completed workflow"});
    if let Err(write_error) = write_json(&output.join("workflow-failure.json"), &record) {
        return Err(format!(
            "image-fit {stage} failed: {error}; failure record could not be written: {write_error}"
        )
        .into());
    }
    Err(format!("image-fit {stage} failed: {error}").into())
}
fn read_record(path: &Path) -> Result<(Vec<u8>, Value)> {
    let bytes = bounded_file(path, MAX_INPUT)?;
    let value = serde_json::from_slice::<Unique>(&bytes)?.0;
    Ok((bytes, value))
}

pub(super) fn run(args: &[OsString]) -> Result<()> {
    if args.len() == 1 && (args[0] == "--help" || args[0] == "-h") {
        println!("{HELP}");
        return Ok(());
    }
    if !cfg!(target_os = "linux") {
        return Err("the bounded external solver runner requires Linux".into());
    }
    let mut opts = HashMap::new();
    let mut observations = Vec::new();
    let mut validation_data = Vec::new();
    let mut items = args.iter();
    while let Some(key) = items.next() {
        let key = key.to_str().ok_or("invalid option")?;
        let value = items.next().ok_or("missing option value")?;
        if key == "--data" {
            observations.push(value);
        } else if key == "--validation-data" {
            validation_data.push(value);
        } else if opts.insert(key, value).is_some() {
            return Err("duplicate option".into());
        }
    }
    let required = [
        "--segmentation",
        "--vessel-config",
        "--case",
        "--solver",
        "--fit-config",
        "--output",
    ];
    let allowed = [
        "--segmentation",
        "--vessel-config",
        "--case",
        "--solver",
        "--fit-config",
        "--output",
        "--centerline",
        "--labelmap",
        "--inlet-data",
        "--inlet-config",
        "--validation-config",
    ];
    if !required.iter().all(|key| opts.contains_key(key))
        || opts.keys().any(|key| !allowed.contains(key))
        || observations.is_empty()
        || observations.len() > 4
        || (opts.contains_key("--inlet-data") != opts.contains_key("--inlet-config"))
        || (opts.contains_key("--validation-config") != !validation_data.is_empty())
    {
        return Err(HELP.into());
    }
    let holdout = opts
        .get("--validation-config")
        .map(|path| {
            image_fit_validation::Plan::preflight(
                Path::new(path),
                &validation_data,
                &observations,
                opts.get("--inlet-data").copied(),
            )
        })
        .transpose()?;
    let output = Path::new(opts["--output"]);
    private_dir(output)?;
    let vessel_dir = output.join("vessel");
    let surface = Path::new(opts["--segmentation"]).join("surface.vtp");
    let mut vessel_args = Vec::new();
    argument(&mut vessel_args, "--surface", surface.as_os_str());
    argument(&mut vessel_args, "--config", opts["--vessel-config"]);
    argument(&mut vessel_args, "--case", opts["--case"]);
    argument(&mut vessel_args, "--output", vessel_dir.as_os_str());
    if let Some(line) = opts.get("--centerline") {
        argument(&mut vessel_args, "--centerline", line);
    }
    if let Err(error) = vessel::run(&vessel_args) {
        return failure(output, "vessel", error);
    }

    let inlet_dir = output.join("inlet");
    if let (Some(data), Some(config)) = (opts.get("--inlet-data"), opts.get("--inlet-config")) {
        let mut inlet_args = Vec::new();
        argument(
            &mut inlet_args,
            "--case",
            vessel_dir.join("case.json").as_os_str(),
        );
        argument(&mut inlet_args, "--data", data);
        argument(&mut inlet_args, "--config", config);
        argument(&mut inlet_args, "--output", inlet_dir.as_os_str());
        if let Err(error) = inlet_0d::run(&inlet_args) {
            return failure(output, "inlet", error);
        }
    }

    let fit_dir = output.join("fit");
    let mut fit_args = Vec::new();
    argument(&mut fit_args, "--solver", opts["--solver"]);
    argument(&mut fit_args, "--prepared", vessel_dir.as_os_str());
    argument(&mut fit_args, "--segmentation", opts["--segmentation"]);
    argument(&mut fit_args, "--config", opts["--fit-config"]);
    argument(&mut fit_args, "--output", fit_dir.as_os_str());
    for data in observations {
        argument(&mut fit_args, "--data", data);
    }
    for name in ["--centerline", "--labelmap"] {
        if let Some(value) = opts.get(name) {
            argument(&mut fit_args, name, value);
        }
    }
    if opts.contains_key("--inlet-data") {
        argument(&mut fit_args, "--inlet", inlet_dir.as_os_str());
    }
    if let Err(error) = fit_0d::run(&fit_args) {
        return failure(output, "fit", error);
    }
    let verification = || -> Result<Value> {
        let (geometry_bytes, geometry) = read_record(&vessel_dir.join("geometry.json"))?;
        let vessel_case = bounded_file(&vessel_dir.join("case.json"), MAX_INPUT)?;
        let (fit_bytes, fit) = read_record(&fit_dir.join("fit.json"))?;
        if fit["status"] != "completed"
            || geometry["prepared_case_sha256"] != digest(&vessel_case)
            || fit["prepared_input_provenance"]["vessel_preparation_record_sha256"]
                != digest(&geometry_bytes)
            || fit["prepared_input_provenance"]["prepared_case_sha256"] != digest(&vessel_case)
        {
            return Err("workflow stage identity mismatch".into());
        }
        let inlet_summary = if opts.contains_key("--inlet-data") {
            let (receipt_bytes, receipt) = read_record(&inlet_dir.join("inlet-preparation.json"))?;
            let case = bounded_file(&inlet_dir.join("case.json"), MAX_INPUT)?;
            if receipt["source_sha256"] != digest(&vessel_case)
                || receipt["case_sha256"] != digest(&case)
                || fit["source_sha256"] != digest(&case)
                || fit["inlet_input_provenance"]["inlet_preparation_sha256"]
                    != digest(&receipt_bytes)
            {
                return Err("workflow inlet identity mismatch".into());
            }
            json!({"preparation_sha256":digest(&receipt_bytes),"case_sha256":digest(&case)})
        } else {
            if fit["source_sha256"] != digest(&vessel_case)
                || !fit["inlet_input_provenance"].is_null()
            {
                return Err("workflow case identity mismatch".into());
            }
            Value::Null
        };
        let candidates = fit["candidate_results"]
            .as_array()
            .filter(|v| !v.is_empty() && v.len() <= 25)
            .ok_or("invalid fit candidates")?;
        let best = fit["best_index"]
            .as_u64()
            .filter(|n| (*n as usize) < candidates.len())
            .ok_or("invalid best candidate")? as usize;
        let candidate = &candidates[best];
        let candidate_dir = format!("candidate-{best:03}");
        if candidate["candidate_index"].as_u64() != Some(best as u64)
            || candidate["directory"] != candidate_dir
            || candidate["score"].as_f64().filter(|x| x.is_finite()) != fit["best_score"].as_f64()
        {
            return Err("invalid best candidate record".into());
        }
        let candidate_path = fit_dir.join(&candidate_dir);
        let run_receipt = bounded_file(&candidate_path.join("execution.json"), MAX_INPUT)?;
        let comparison = bounded_file(&candidate_path.join("fit-comparison.json"), MAX_INPUT)?;
        if candidate["run_receipt_sha256"] != digest(&run_receipt)
            || candidate["comparison_sha256"] != digest(&comparison)
        {
            return Err("best candidate identity mismatch".into());
        }
        Ok(
            json!({"schema":"heart-image-fit-workflow-v1", "status":"completed", "scope":"bounded image-derived vessel and 0D grid fitting; research only, not clinical validation", "geometry_sha256":digest(&geometry_bytes), "prepared_case_sha256":digest(&vessel_case), "inlet":inlet_summary, "fit_sha256":digest(&fit_bytes), "solver_sha256":fit["solver_sha256"], "candidate_count":candidates.len(), "best_candidate":candidate_dir, "best_score":fit["best_score"], "fit_parameter_pointer":fit["parameter_pointer"], "best_value":fit["best_value"], "second_parameter_pointer":fit["second_parameter_pointer"], "best_second_value":fit["best_second_value"], "best_run_receipt_sha256":digest(&run_receipt), "best_comparison_sha256":digest(&comparison), "prepared_input_provenance":fit["prepared_input_provenance"], "limitations":"finite caller-selected grid and measurements; source units and anatomical registration are asserted; no confidence interval, independent clinical validation or approval for identifiable patient data"}),
        )
    };
    let result = match verification() {
        Ok(v) => v,
        Err(e) => return failure(output, "verification", e),
    };
    let mut result = result;
    if let Some(plan) = holdout {
        let name = result["best_candidate"]
            .as_str()
            .ok_or("invalid best candidate")?;
        let candidate_hash = result["best_run_receipt_sha256"]
            .as_str()
            .ok_or("missing best receipt hash")?;
        let fit_hash = result["fit_sha256"].as_str().ok_or("missing fit hash")?;
        match plan.run(output, &fit_dir.join(name), candidate_hash, fit_hash) {
            Ok(record) => result["validation"] = record,
            Err(error) => return failure(output, "validation", error),
        }
    } else {
        result["validation"] = Value::Null;
    }
    if let Err(e) = write_json(&output.join("workflow.json.partial"), &result) {
        return failure(output, "receipt", e);
    }
    if let Err(e) = fs::rename(
        output.join("workflow.json.partial"),
        output.join("workflow.json"),
    ) {
        return failure(output, "receipt", e.into());
    }
    println!(
        "Image fitting workflow complete: {} (research only)",
        output.display()
    );
    Ok(())
}
