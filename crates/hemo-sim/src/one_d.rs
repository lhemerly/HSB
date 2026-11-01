//! Bounded execution of a trusted svOneDSolver legacy text case.
use super::*;
use std::ffi::OsString;

struct Segment {
    name: String,
    nodes: usize,
}
struct Case {
    model: String,
    segments: Vec<Segment>,
    samples: usize,
    step: f64,
    stride: usize,
}

fn identifier(s: &str) -> bool {
    !s.is_empty()
        && s.len() <= 64
        && s.bytes()
            .all(|c| c.is_ascii_alphanumeric() || c == b'_' || c == b'-')
}
#[allow(clippy::manual_is_multiple_of)] // Keep compatibility with the workspace MSRV.
fn case(raw: &[u8]) -> Result<Case> {
    let mut model = None;
    let mut segments = Vec::new();
    let mut names = HashSet::new();
    let mut options = None;
    let mut output = false;
    let mut table = false;
    for line in std::str::from_utf8(raw)?.lines() {
        if line.len() > 4096 {
            return Err("input line too long".into());
        }
        let words: Vec<_> = line
            .split('#')
            .next()
            .unwrap_or("")
            .split_whitespace()
            .collect();
        if words.is_empty() {
            continue;
        }
        if table {
            if words == ["ENDDATATABLE"] {
                table = false;
                continue;
            }
            if words.len() != 2
                || words
                    .iter()
                    .any(|x| x.parse::<f64>().map_or(true, |v| !v.is_finite()))
            {
                return Err("invalid inline table row".into());
            }
            continue;
        }
        match words[0] {
            "MODEL" if words.len() == 2 && identifier(words[1]) && model.is_none() => {
                model = Some(words[1].to_owned())
            }
            "SEGMENT"
                if words.len() == 17
                    && identifier(words[1])
                    && names.insert(words[1].to_owned()) =>
            {
                let elements: usize = words[4].parse()?;
                if !(1..=2000).contains(&elements) || segments.len() >= 64 {
                    return Err("segment limit".into());
                }
                segments.push(Segment {
                    name: words[1].to_owned(),
                    nodes: elements + 1,
                });
            }
            "DATATABLE" if words.len() == 3 && identifier(words[1]) && words[2] == "LIST" => {
                table = true
            }
            "SOLVEROPTIONS" if words.len() == 10 && options.is_none() => {
                let step: f64 = words[1].parse()?;
                let stride: usize = words[2].parse()?;
                let steps: usize = words[3].parse()?;
                if !step.is_finite()
                    || step <= 0.0
                    || stride == 0
                    || steps == 0
                    || steps > 100_000
                    || steps % stride != 0
                    || steps / stride + 1 > 5000
                {
                    return Err("unsupported solver output interval".into());
                }
                options = Some((step, stride, steps / stride + 1));
            }
            "OUTPUT" if words == ["OUTPUT", "TEXT"] && !output => output = true,
            "NODE" | "JOINT" | "JOINTINLET" | "JOINTOUTLET" | "MATERIAL" => (),
            _ => return Err(format!("unsupported or malformed input card: {}", words[0]).into()),
        }
    }
    let (step, stride, samples) = options.ok_or("missing solver options")?;
    if table || !output || segments.is_empty() {
        return Err("incomplete input case".into());
    }
    let rows: usize = segments.iter().map(|s| s.nodes * samples).sum();
    if rows > MAX_ROWS {
        return Err("output row limit".into());
    }
    Ok(Case {
        model: model.ok_or("missing model")?,
        segments,
        samples,
        step,
        stride,
    })
}
fn field(
    path: &Path,
    nodes: usize,
    samples: usize,
    positive: bool,
) -> Result<(Vec<Vec<f64>>, String)> {
    let bytes = bounded_file(path, MAX_OUTPUT)?;
    let hash = digest(&bytes);
    let mut rows = Vec::new();
    for line in std::str::from_utf8(&bytes)?.lines() {
        let values: Vec<f64> = line
            .split_whitespace()
            .map(str::parse)
            .collect::<std::result::Result<_, _>>()?;
        if values.len() != samples
            || values
                .iter()
                .any(|v| !v.is_finite() || (positive && *v <= 0.0))
        {
            return Err(format!("invalid solver field: {}", path.display()).into());
        }
        rows.push(values);
        if rows.len() > nodes {
            return Err("too many field rows".into());
        }
    }
    if rows.len() != nodes {
        return Err(format!("incorrect field row count: {}", path.display()).into());
    }
    Ok((rows, hash))
}
pub(super) fn timing(raw: &[u8]) -> Result<(f64, usize)> {
    let case = case(raw)?;
    Ok((case.step, (case.samples - 1) * case.stride))
}
pub(super) fn sampling(raw: &[u8], segment: &str) -> Result<(f64, usize, usize, usize)> {
    let case = case(raw)?;
    let selected = case
        .segments
        .iter()
        .find(|s| s.name == segment)
        .ok_or("segment not in source case")?;
    Ok((case.step, case.stride, case.samples, selected.nodes))
}
pub(super) fn validate_case(raw: &[u8]) -> Result<()> {
    case(raw).map(|_| ())
}
pub(super) fn run(args: &[OsString]) -> Result<()> {
    if args.len() == 1 && (args[0] == "--help" || args[0] == "-h") {
        println!(
            "Usage: hemo-sim run-1d --solver ONEDSOLVER --case INPUT.in --output NEW_DIRECTORY --units unverified --provenance LABEL\nRuns a trusted svOneDSolver legacy text case. Research only; no patient or clinical validation."
        );
        return Ok(());
    }
    if !cfg!(target_os = "linux") {
        return Err("the solver runner requires Linux".into());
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
    if options.len() != 5
        || !["--solver", "--case", "--output", "--units", "--provenance"]
            .iter()
            .all(|k| options.contains_key(k))
    {
        return Err("see hemo-sim run-1d --help".into());
    }
    if options["--units"] != "unverified" {
        return Err("only unverified units are supported".into());
    }
    let provenance = options["--provenance"]
        .to_str()
        .ok_or("invalid provenance")?
        .trim();
    if provenance.is_empty() || provenance.len() > 256 || provenance.chars().any(char::is_control) {
        return Err("invalid provenance".into());
    }
    let source = bounded_file(Path::new(options["--case"]), MAX_INPUT)?;
    let case = case(&source)?;
    let solver = PathBuf::from(options["--solver"]).canonicalize()?;
    let solver_hash = digest(&bounded_file(&solver, MAX_ARTIFACT)?);
    let output = PathBuf::from(options["--output"]);
    private_dir(&output)?;
    let output = output.canonicalize()?;
    private_file(&output.join("source.in"))?.write_all(&source)?;
    let log = private_file(&output.join("solver.log"))?;
    let errlog = log.try_clone()?;
    let mut receipt = json!({"schema":"heart-svoned-cli-v1","status":"failed","scope":"research only; no patient or clinical validation","source_sha256":digest(&source),"solver_sha256":solver_hash,"units":"unverified","provenance":provenance,"time_semantics":"saved column indices only; solver output has no timestamps","input_step_size":case.step,"input_save_stride":case.stride,"limits":{"wall_seconds":WALL_SECS,"cpu_seconds":90,"address_space_bytes":3221225472u64,"file_bytes":MAX_OUTPUT}});
    let result = (|| -> Result<Value> {
        let mut child = Command::new("prlimit")
            .args([
                "--cpu=90",
                "--as=3221225472",
                "--fsize=134217728",
                "--nofile=64",
                "--core=0",
                "--",
            ])
            .arg(&solver)
            .arg(output.join("source.in"))
            .current_dir(&output)
            .env_clear()
            .env("PATH", "/usr/bin:/bin")
            .env("LC_ALL", "C")
            .env("OMP_NUM_THREADS", "1")
            .stdin(Stdio::null())
            .stdout(Stdio::from(log))
            .stderr(Stdio::from(errlog))
            .spawn()?;
        let start = Instant::now();
        let status = loop {
            if let Some(status) = child.try_wait()? {
                break status;
            }
            if start.elapsed() >= Duration::from_secs(WALL_SECS) {
                let _ = child.kill();
                let _ = child.wait();
                return Err("solver exceeded wall-time limit".into());
            }
            thread::sleep(Duration::from_millis(50));
        };
        receipt["exit_code"] = json!(status.code());
        if !status.success() {
            return Err("solver failed; inspect solver.log".into());
        }
        // svOneDSolver can log numerical errors and still exit successfully.
        let mut log_bytes = Vec::new();
        File::open(output.join("solver.log"))?
            .take(MAX_OUTPUT + 1)
            .read_to_end(&mut log_bytes)?;
        if log_bytes.len() as u64 > MAX_OUTPUT {
            return Err("solver log size limit".into());
        }
        receipt["solver_log_sha256"] = json!(digest(&log_bytes));
        let log_text = String::from_utf8_lossy(&log_bytes);
        if log_text.lines().any(|line| {
            line.trim_start()
                .get(..6)
                .is_some_and(|prefix| prefix.eq_ignore_ascii_case("error:"))
        }) {
            return Err("solver reported an error; inspect solver.log".into());
        }
        let mut csv = Vec::new();
        writeln!(csv, "segment,node_index,saved_index,pressure,flow,area")?;
        let mut summaries = Vec::new();
        let mut endpoint_fields = Vec::new();
        for segment in &case.segments {
            let path = |suffix: &str| {
                output.join(format!("{}{}_{}.dat", case.model, segment.name, suffix))
            };
            let (pressure, pressure_hash) =
                field(&path("pressure"), segment.nodes, case.samples, false)?;
            let (flow, flow_hash) = field(&path("flow"), segment.nodes, case.samples, false)?;
            let (area, area_hash) = field(&path("area"), segment.nodes, case.samples, true)?;
            for node in [0, segment.nodes - 1] {
                for (name, values) in [("pressure", &pressure), ("flow", &flow), ("area", &area)] {
                    endpoint_fields.push(PlotField {
                        name: format!("{} node {} {}", segment.name, node, name),
                        values: values[node].clone(),
                    });
                }
            }
            for node in 0..segment.nodes {
                for sample in 0..case.samples {
                    writeln!(
                        csv,
                        "{},{},{},{:.17e},{:.17e},{:.17e}",
                        segment.name,
                        node,
                        sample,
                        pressure[node][sample],
                        flow[node][sample],
                        area[node][sample]
                    )?;
                    if csv.len() as u64 > MAX_OUTPUT {
                        return Err("normalized output size limit".into());
                    }
                }
            }
            summaries.push(json!({"segment":segment.name,"nodes":segment.nodes,"saved_columns":case.samples,"pressure_sha256":pressure_hash,"flow_sha256":flow_hash,"area_sha256":area_hash}));
        }
        let csv_hash = digest(&csv);
        private_file(&output.join("results.csv"))?.write_all(&csv)?;
        let plot_hash = write_axis_plot(
            &output.join("plot.html"),
            &PlotData {
                times: (0..case.samples).map(|i| i as f64).collect(),
                fields: endpoint_fields,
            },
            true,
        )?;
        let summary = json!({"segments":summaries,"csv_sha256":csv_hash,"plot_sha256":plot_hash,"plot_scope":"segment endpoints only; all admitted nodes are in results.csv","units":"unverified","time_semantics":"saved column indices only; no timestamps supplied","validation":"shape, finite values and positive area only; no convergence or physiological validation"});
        write_json(&output.join("summary.json"), &summary)?;
        Ok(summary)
    })();
    match result {
        Ok(summary) => {
            receipt["status"] = json!("passed");
            receipt["result"] = summary;
        }
        Err(error) => receipt["error"] = json!(error.to_string()),
    }
    write_json(&output.join("execution.json"), &receipt)?;
    if receipt["status"] != "passed" {
        return Err("simulation failed; inspect execution.json and solver.log".into());
    }
    println!(
        "1D simulation complete: {} (research use only)",
        output.display()
    );
    Ok(())
}
