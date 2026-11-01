//! One reproducible synthetic circulation workbench, using the existing runners.
use super::*;
use std::ffi::OsString;

const FOUR_CHAMBER: &[u8] = include_bytes!("../../../examples/svzerod/four-chamber.json");
const BIFURCATION: &[u8] = include_bytes!("../../../examples/svoned/bifurcation_RCR.in");

fn options(pairs: &[(&str, OsString)]) -> Vec<OsString> {
    pairs
        .iter()
        .flat_map(|(key, value)| [(*key).into(), value.clone()])
        .collect()
}

fn checkpoint(output: &Path, report: &Value) -> Result<()> {
    // Each replacement is atomic on the supported Linux filesystem. An interrupted
    // stage remains "running"; it is never inferred to have completed.
    write_json(&output.join("suite.next.json"), report)?;
    fs::rename(output.join("suite.next.json"), output.join("suite.json"))?;
    let data = serde_json::to_string(report)?.replace('<', "\\u003c");
    let html = include_str!("suite.html").replace("__HEART_SUITE_DATA__", &data);
    private_file(&output.join("index.next.html"))?.write_all(html.as_bytes())?;
    fs::rename(output.join("index.next.html"), output.join("index.html"))?;
    Ok(())
}

fn artifacts(root: &Path, relative: &Path, output: &mut Vec<Value>) -> Result<()> {
    for entry in fs::read_dir(root.join(relative))? {
        let entry = entry?;
        let path = relative.join(entry.file_name());
        let kind = entry.file_type()?;
        if kind.is_dir() {
            // Only one nested level is produced by the suite's fixed stages.
            if path.components().count() > 2 {
                return Err("unexpected artifact directory".into());
            }
            artifacts(root, &path, output)?;
        } else if kind.is_file() {
            if output.len() >= 512 {
                return Err("suite artifact count limit".into());
            }
            let bytes = bounded_file(&root.join(&path), MAX_OUTPUT)?;
            output.push(json!({"path":path,"bytes":bytes.len(),"sha256":digest(&bytes)}));
        } else {
            return Err("unexpected non-regular suite artifact".into());
        }
    }
    Ok(())
}

pub(super) fn run(args: &[OsString]) -> Result<()> {
    if args.len() == 1 && (args[0] == "--help" || args[0] == "-h") {
        println!(
            "Usage: hemo-sim demo-suite --solver-0d SVZERODSOLVER --solver-1d ONEDSOLVER --output NEW_DIRECTORY\nRuns bundled synthetic four-chamber baseline, resistance variation, comparison, cycle and balance reports, and a separate 1D bifurcation. Open index.html. Linux; trusted native solvers required. Research only; units unverified; no patient or clinical validation."
        );
        return Ok(());
    }
    if !cfg!(target_os = "linux") {
        return Err("demo-suite requires Linux".into());
    }
    let mut flags = HashMap::new();
    let mut iter = args.iter();
    while let Some(key) = iter.next() {
        let key = key.to_str().ok_or("invalid option")?;
        let value = iter.next().ok_or("missing option value")?;
        if flags.insert(key, value).is_some() {
            return Err("duplicate option".into());
        }
    }
    if flags.len() != 3
        || !["--solver-0d", "--solver-1d", "--output"]
            .iter()
            .all(|k| flags.contains_key(k))
    {
        return Err("see hemo-sim demo-suite --help".into());
    }
    let solver0 = Path::new(flags["--solver-0d"]).canonicalize()?;
    let solver1 = Path::new(flags["--solver-1d"]).canonicalize()?;
    let hash0 = digest(&bounded_file(&solver0, MAX_ARTIFACT)?);
    let hash1 = digest(&bounded_file(&solver1, MAX_ARTIFACT)?);
    let output = Path::new(flags["--output"]);
    private_dir(output)?;
    let output = output.canonicalize()?;
    let sources = output.join("sources");
    private_dir(&sources)?;
    for (name, bytes) in [
        ("four-chamber.json", FOUR_CHAMBER),
        ("bifurcation.in", BIFURCATION),
        (
            "LICENSE-svZeroDSolver.txt",
            include_bytes!("../../../examples/svzerod/LICENSE-svZeroDSolver.txt").as_slice(),
        ),
        (
            "LICENSE-svOneDSolver.txt",
            include_bytes!("../../../examples/svoned/LICENSE-svOneDSolver.txt").as_slice(),
        ),
    ] {
        private_file(&sources.join(name))?.write_all(bytes)?;
    }
    let path = |name: &str| output.join(name).into_os_string();
    let provenance = OsString::from("Bundled synthetic circulation demo; source units unverified");
    let base = options(&[
        ("--solver", solver0.as_os_str().into()),
        ("--case", sources.join("four-chamber.json").into_os_string()),
        ("--output", path("baseline")),
        ("--units", "unverified".into()),
        ("--provenance", provenance.clone()),
    ]);
    let mut candidate = base.clone();
    candidate[5] = path("candidate");
    candidate.extend([
        "--set".into(),
        "/vessels/5/zero_d_element_values/R_poiseuille=656.502".into(),
    ]);
    let comparison = options(&[
        ("--baseline", path("baseline")),
        ("--candidate", path("candidate")),
        ("--output", path("comparison")),
    ]);
    let cycle = options(&[
        ("--run", path("baseline")),
        ("--chamber", "left_ventricle".into()),
        ("--volume-field", "Vc:left_ventricle".into()),
        ("--pressure-field", "pressure:left_ventricle:aortic".into()),
        ("--flow-field", "flow:left_ventricle:aortic".into()),
        ("--start", "19.98114985837".into()),
        ("--time-unit", "unverified_time".into()),
        ("--volume-unit", "unverified_volume".into()),
        ("--pressure-unit", "unverified_pressure".into()),
        ("--flow-unit", "unverified_flow".into()),
        ("--provenance", provenance.clone()),
        ("--output", path("cycle")),
    ]);
    let balance = options(&[
        ("--run", path("baseline")),
        ("--cycle", path("cycle")),
        ("--inflow-field", "flow:mitral:left_ventricle".into()),
        ("--inflow-sign", "1".into()),
        ("--outflow-sign", "1".into()),
        ("--flow-time-to-volume", "1".into()),
        ("--provenance", provenance.clone()),
        ("--output", path("balance")),
    ]);
    let oned = options(&[
        ("--solver", solver1.as_os_str().into()),
        ("--case", sources.join("bifurcation.in").into_os_string()),
        ("--output", path("bifurcation")),
        ("--units", "unverified".into()),
        ("--provenance", provenance),
    ]);
    let stages = [
        (
            "baseline",
            "Four-chamber baseline",
            "",
            base,
            "baseline/plot.html",
        ),
        (
            "candidate",
            "10% systemic artery resistance increase",
            "",
            candidate,
            "candidate/plot.html",
        ),
        (
            "comparison",
            "Baseline versus resistance variation",
            "compare",
            comparison,
            "comparison/comparison.html",
        ),
        (
            "cycle",
            "Left-ventricle final-cycle report",
            "cardiac-cycle",
            cycle,
            "cycle/cardiac-cycle.json",
        ),
        (
            "balance",
            "Sampled ventricular volume balance",
            "cardiac-balance",
            balance,
            "balance/cardiac-balance.json",
        ),
        (
            "bifurcation",
            "Separate 1D vascular bifurcation",
            "run-1d",
            oned,
            "bifurcation/plot.html",
        ),
    ];
    let mut report = json!({"schema":"heart-circulation-demo-suite-v1", "status":"running", "scope":"synthetic research examples; units unverified; no patient or clinical validation", "coupling":"0D and 1D cases run separately; no exchange between them", "solver_0d_sha256":hash0, "solver_1d_sha256":hash1, "stages":stages.iter().map(|(id,label,_,_,link)| json!({"id":id,"label":label,"status":"not_run","link":link})).collect::<Vec<_>>()});
    checkpoint(&output, &report)?;
    for (index, (id, _, command, args, _)) in stages.iter().enumerate() {
        report["stages"][index]["status"] = json!("running");
        checkpoint(&output, &report)?;
        println!("Circulation demo: {id}");
        let mut invocation = Vec::new();
        if !command.is_empty() {
            invocation.push(OsString::from(command));
        }
        invocation.extend(args.clone());
        if let Err(error) = run_arguments(invocation) {
            report["status"] = json!("failed");
            report["stages"][index]["status"] = json!("failed");
            report["stages"][index]["error"] = json!(error.to_string());
            checkpoint(&output, &report)?;
            return Err(format!(
                "suite stopped at {id}; inspect {}/index.html and suite.json",
                output.display()
            )
            .into());
        }
        report["stages"][index]["status"] = json!("completed");
        checkpoint(&output, &report)?;
    }
    let finalize = (|| -> Result<()> {
        let mut manifest = Vec::new();
        for dir in [
            "sources",
            "baseline",
            "candidate",
            "comparison",
            "cycle",
            "balance",
            "bifurcation",
        ] {
            artifacts(&output, Path::new(dir), &mut manifest)?;
        }
        manifest.sort_by(|a, b| a["path"].as_str().cmp(&b["path"].as_str()));
        report["artifacts"] = json!(manifest);
        for (name, relative) in [
            ("cycle_summary", "cycle/cardiac-cycle.json"),
            ("balance_summary", "balance/cardiac-balance.json"),
        ] {
            let bytes = bounded_file(&output.join(relative), MAX_INPUT)?;
            let value: Value = serde_json::from_slice(&bytes)?;
            report[name] = value["result"].clone();
        }
        Ok(())
    })();
    if let Err(error) = finalize {
        report["status"] = json!("failed");
        report["error"] = json!(error.to_string());
        checkpoint(&output, &report)?;
        return Err(error);
    }
    report["status"] = json!("completed");
    checkpoint(&output, &report)?;
    println!(
        "Open {}/index.html (synthetic research only)",
        output.display()
    );
    Ok(())
}
