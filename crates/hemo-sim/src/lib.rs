//! Local, bounded execution of a trusted svZeroDSolver executable and
//! library adapters for TetGen / svMultiPhysics cardiac simulations. Research only.
mod anatomy_boundary;
mod anatomy_conditioning;
mod anatomy_meshing;
mod anatomy_solid;
mod cardiac_balance;
mod cardiac_cycle;
mod compare;
mod electrical;
mod electrical_dynamics;
mod electrical_mechanics;
mod fit_0d;
pub mod heart_adapter;
mod image_case_report;
mod image_fit;
mod image_fit_validation;
mod inlet_0d;
mod lv_cavity;
mod lv_contraction;
mod lv_coupling;
mod lv_inflation;
mod observe;
mod one_d;
mod one_d_inlet;
mod one_d_observe;
mod one_d_outlet;
mod prepare_one_d;
mod prepared_fit;
mod pressure_sensitivity;
mod suite;
mod svmp_activation;
mod svmp_lv_view;
mod svmp_pipe;
mod svmp_solid;
mod svmp_solid_active;
mod svmp_solid_cylinder;
mod svmp_solid_transient;
mod vessel;
use serde::Serialize;
use serde::de::{self, Deserialize, Deserializer, MapAccess, SeqAccess, Visitor};
use serde_json::{Map, Value, json};
use sha2::{Digest, Sha256};
use std::{
    collections::{HashMap, HashSet},
    env, fmt,
    fs::{self, File, OpenOptions},
    io::{self, BufRead, BufReader, Cursor, Read, Write},
    path::{Path, PathBuf},
    process::{Command, Stdio},
    thread,
    time::{Duration, Instant},
};

const MAX_INPUT: u64 = 1_000_000;
const MAX_OUTPUT: u64 = 128 * 1024 * 1024;
const MAX_ARTIFACT: u64 = 64 * 1024 * 1024;
const MAX_SAMPLES: u64 = 30_000;
const MAX_ROWS: usize = 1_500_000;
const MAX_FIELDS: usize = 512;
const MAX_CHANGES: usize = 32;
const WALL_SECS: u64 = 120;
const PLOT_TEMPLATE: &str = include_str!("plot.html");
type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;

/// CLI entrypoint invoked by the `hemo-sim` binary.
pub fn cli_main() -> std::result::Result<(), Box<dyn std::error::Error>> {
    run()
}

// Reject duplicate keys instead of silently selecting one when handing JSON to a different parser.
struct Unique(Value);
impl<'de> Deserialize<'de> for Unique {
    fn deserialize<D: Deserializer<'de>>(d: D) -> std::result::Result<Self, D::Error> {
        struct V;
        impl<'de> Visitor<'de> for V {
            type Value = Value;
            fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                f.write_str("a JSON value with unique keys")
            }
            fn visit_bool<E: de::Error>(self, x: bool) -> std::result::Result<Value, E> {
                Ok(json!(x))
            }
            fn visit_i64<E: de::Error>(self, x: i64) -> std::result::Result<Value, E> {
                Ok(json!(x))
            }
            fn visit_u64<E: de::Error>(self, x: u64) -> std::result::Result<Value, E> {
                Ok(json!(x))
            }
            fn visit_f64<E: de::Error>(self, x: f64) -> std::result::Result<Value, E> {
                serde_json::Number::from_f64(x)
                    .map(Value::Number)
                    .ok_or_else(|| E::custom("nonfinite number"))
            }
            fn visit_str<E: de::Error>(self, x: &str) -> std::result::Result<Value, E> {
                Ok(Value::String(x.to_owned()))
            }
            fn visit_string<E: de::Error>(self, x: String) -> std::result::Result<Value, E> {
                Ok(Value::String(x))
            }
            fn visit_unit<E: de::Error>(self) -> std::result::Result<Value, E> {
                Ok(Value::Null)
            }
            fn visit_none<E: de::Error>(self) -> std::result::Result<Value, E> {
                Ok(Value::Null)
            }
            fn visit_seq<A: SeqAccess<'de>>(
                self,
                mut a: A,
            ) -> std::result::Result<Value, A::Error> {
                let mut values = Vec::new();
                while let Some(v) = a.next_element::<Unique>()? {
                    values.push(v.0);
                }
                Ok(Value::Array(values))
            }
            fn visit_map<A: MapAccess<'de>>(
                self,
                mut a: A,
            ) -> std::result::Result<Value, A::Error> {
                let mut values = Map::new();
                while let Some((key, value)) = a.next_entry::<String, Unique>()? {
                    if values.insert(key, value.0).is_some() {
                        return Err(de::Error::custom("duplicate JSON key"));
                    }
                }
                Ok(Value::Object(values))
            }
        }
        d.deserialize_any(V).map(Unique)
    }
}

fn bounded_file(path: &Path, max: u64) -> Result<Vec<u8>> {
    let mut file = File::open(path)?;
    if !file.metadata()?.is_file() {
        return Err("input must be a regular file".into());
    }
    let mut data = Vec::new();
    Read::by_ref(&mut file)
        .take(max.saturating_add(1))
        .read_to_end(&mut data)?;
    if data.is_empty() || data.len() as u64 > max {
        return Err("input size limit".into());
    }
    Ok(data)
}
fn digest(data: &[u8]) -> String {
    format!("{:x}", Sha256::digest(data))
}
fn validate_case(raw: &[u8]) -> Result<u64> {
    let value = serde_json::from_slice::<Unique>(raw)?.0;
    let settings = value
        .get("simulation_parameters")
        .and_then(Value::as_object)
        .ok_or("missing simulation parameters")?;
    let cycles = settings
        .get("number_of_cardiac_cycles")
        .and_then(Value::as_u64)
        .ok_or("invalid cycle count")?;
    let points = settings
        .get("number_of_time_pts_per_cardiac_cycle")
        .and_then(Value::as_u64)
        .ok_or("invalid time point count")?;
    if !(1..=30).contains(&cycles) || !(2..=10_001).contains(&points) {
        return Err("cycle or time point limit".into());
    }
    let samples = cycles
        .checked_mul(points - 1)
        .and_then(|n| n.checked_add(1))
        .ok_or("sample overflow")?;
    if samples > MAX_SAMPLES {
        return Err("sample limit exceeded".into());
    }
    for key in ["output_variable_based", "output_all_cycles"] {
        if settings.get(key) != Some(&Value::Bool(true)) {
            return Err(format!("{key} must be true").into());
        }
    }
    for key in [
        "use_cycle_to_cycle_error",
        "coupled_simulation",
        "output_derivative",
        "output_mean_only",
    ] {
        if settings.get(key).is_some_and(|v| v != &Value::Bool(false)) {
            return Err(format!("{key} must be false or omitted").into());
        }
    }
    if settings
        .get("output_interval")
        .is_some_and(|v| v.as_u64() != Some(1))
    {
        return Err("output_interval must be 1".into());
    }
    Ok(samples)
}

#[derive(Serialize)]
struct ParameterChange {
    pointer: String,
    original: Value,
    replacement: Value,
}

fn edit_case(source: &[u8], specifications: &[String]) -> Result<(Vec<u8>, Vec<ParameterChange>)> {
    if specifications.len() > MAX_CHANGES {
        return Err("too many parameter changes".into());
    }
    let mut case = serde_json::from_slice::<Unique>(source)?.0;
    let mut seen = HashSet::new();
    let mut changes = Vec::new();
    for spec in specifications {
        let (pointer, text) = spec
            .split_once('=')
            .ok_or("expected --set /json/pointer=NUMBER")?;
        if !pointer.starts_with('/') || pointer.len() > 512 || pointer.chars().any(char::is_control)
        {
            return Err("invalid parameter JSON pointer".into());
        }
        let bytes = pointer.as_bytes();
        for (i, &byte) in bytes.iter().enumerate() {
            if byte == b'~' && !matches!(bytes.get(i + 1), Some(b'0' | b'1')) {
                return Err("invalid JSON pointer escape".into());
            }
        }
        if !seen.insert(pointer.to_owned()) {
            return Err("duplicate parameter pointer".into());
        }
        let replacement: Value = serde_json::from_str(text)?;
        if !replacement.is_number() || replacement.as_f64().is_none_or(|n| !n.is_finite()) {
            return Err("parameter value must be a finite JSON number".into());
        }
        let target = case
            .pointer_mut(pointer)
            .ok_or("parameter pointer does not exist")?;
        if !target.is_number() {
            return Err("parameter pointer must refer to an existing number".into());
        }
        let original = std::mem::replace(target, replacement.clone());
        changes.push(ParameterChange {
            pointer: pointer.to_owned(),
            original,
            replacement,
        });
    }
    let edited = if changes.is_empty() {
        source.to_vec()
    } else {
        serde_json::to_vec(&case)?
    };
    if edited.len() as u64 > MAX_INPUT {
        return Err("edited case exceeds input size limit".into());
    }
    validate_case(&edited)?;
    Ok((edited, changes))
}

#[derive(Serialize)]
struct PlotField {
    name: String,
    values: Vec<f64>,
}
#[derive(Serialize)]
struct PlotData {
    times: Vec<f64>,
    fields: Vec<PlotField>,
}
struct ValidatedOutput {
    summary: Value,
    plot: PlotData,
}

fn validate_output(path: &Path, samples: usize) -> Result<ValidatedOutput> {
    let data = bounded_file(path, MAX_OUTPUT)?;
    validate_output_bytes(&data, samples)
}

fn validate_output_bytes(data: &[u8], samples: usize) -> Result<ValidatedOutput> {
    let mut reader = BufReader::new(Cursor::new(data));
    let mut line = String::new();
    reader.read_line(&mut line)?;
    if line.trim_end_matches(['\r', '\n']) != "name,time,y" {
        return Err("unexpected CSV header".into());
    }
    let mut names = HashSet::new();
    let mut fields = Vec::new();
    let mut plot_fields = Vec::new();
    let mut values = Vec::new();
    let mut times = Vec::new();
    let mut current = String::new();
    let mut count = 0usize;
    let mut rows = 0usize;
    let (mut minimum, mut maximum, mut last) = (f64::INFINITY, f64::NEG_INFINITY, 0.0);
    loop {
        line.clear();
        if reader.read_line(&mut line)? == 0 {
            break;
        }
        rows += 1;
        if rows > MAX_ROWS || line.len() > 4096 {
            return Err("output row limit".into());
        }
        let mut parts = line.trim_end_matches(['\r', '\n']).split(',');
        let name = parts.next().ok_or("missing name")?;
        let t: f64 = parts.next().ok_or("missing time")?.parse()?;
        let v: f64 = parts.next().ok_or("missing value")?.parse()?;
        if parts.next().is_some()
            || name.is_empty()
            || name.len() > 256
            || name.chars().any(char::is_control)
            || name.contains('"')
            || !t.is_finite()
            || !v.is_finite()
        {
            return Err("invalid output row".into());
        }
        if name != current {
            if !current.is_empty() {
                if count != samples {
                    return Err("incomplete output field".into());
                }
                fields
                    .push(json!({"name":current,"minimum":minimum,"maximum":maximum,"final":last}));
                plot_fields.push(PlotField {
                    name: current.clone(),
                    values: std::mem::take(&mut values),
                });
            }
            if names.len() >= MAX_FIELDS || !names.insert(name.to_owned()) {
                return Err("duplicate or excessive output fields".into());
            }
            current = name.to_owned();
            count = 0;
            minimum = f64::INFINITY;
            maximum = f64::NEG_INFINITY;
        }
        if count >= samples {
            return Err("too many output samples".into());
        }
        if names.len() == 1 {
            if (count == 0 && t != 0.0) || (count > 0 && t <= times[count - 1]) {
                return Err("invalid output time grid".into());
            }
            times.push(t);
        } else if times.get(count).copied() != Some(t) {
            return Err("output time grids differ".into());
        }
        minimum = minimum.min(v);
        maximum = maximum.max(v);
        last = v;
        values.push(v);
        count += 1;
    }
    if current.is_empty() || count != samples || times.len() != samples {
        return Err("missing or incomplete output".into());
    }
    fields.push(json!({"name":current,"minimum":minimum,"maximum":maximum,"final":last}));
    plot_fields.push(PlotField {
        name: current,
        values,
    });
    let summary = json!({"field_count":fields.len(),"samples_per_field":samples,"rows":rows,"first_time":times[0],"last_time":times[samples-1],"fields":fields});
    Ok(ValidatedOutput {
        summary,
        plot: PlotData {
            times,
            fields: plot_fields,
        },
    })
}

fn write_plot(path: &Path, data: &PlotData) -> Result<String> {
    write_axis_plot(path, data, false)
}

fn write_axis_plot(path: &Path, data: &PlotData, saved_index: bool) -> Result<String> {
    // A field name can contain HTML syntax. Escaping '<' prevents an embedded
    // JSON string from terminating its script element.
    let encoded = serde_json::to_string(data)?.replace('<', "\\u003c");
    if encoded.len() as u64 > MAX_OUTPUT {
        return Err("plot data size limit".into());
    }
    let html = PLOT_TEMPLATE
        .replace("__HEART_AXIS__", if saved_index { "Saved index" } else { "Time" })
        .replace("__HEART_CSV__", if saved_index { "results.csv" } else { "output.csv" })
        .replace("__HEART_AXIS_NOTICE__", if saved_index {
            "The horizontal axis is the saved column index, not elapsed time. Only segment endpoints are plotted; results.csv contains every admitted node. Field values retain unverified solver units."
        } else {
            "Both axes use the original solver numerical units. Time and field values have not been converted or validated."
        })
        .replace("__HEART_TRACE_DATA__", &encoded);
    let hash = digest(html.as_bytes());
    private_file(path)?.write_all(html.as_bytes())?;
    Ok(hash)
}

fn private_file(path: &Path) -> io::Result<File> {
    let mut options = OpenOptions::new();
    options.write(true).create_new(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        options.mode(0o600);
    }
    options.open(path)
}
fn private_dir(path: &Path) -> io::Result<()> {
    let mut builder = fs::DirBuilder::new();
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt;
        builder.mode(0o700);
    }
    builder.create(path)
}
fn write_json(path: &Path, value: &Value) -> Result<()> {
    let mut f = private_file(path)?;
    serde_json::to_writer_pretty(&mut f, value)?;
    f.write_all(b"\n")?;
    Ok(())
}
fn run() -> Result<()> {
    let arguments: Vec<_> = env::args_os().skip(1).collect();
    run_arguments(arguments)
}
fn run_arguments(arguments: Vec<std::ffi::OsString>) -> Result<()> {
    if arguments.first().is_some_and(|arg| arg == "contract-lv") {
        return svmp_pipe::contract_lv(&arguments[1..]);
    }
    if arguments
        .first()
        .is_some_and(|arg| arg == "activation-slab")
    {
        return svmp_pipe::activation(&arguments[1..]);
    }
    if arguments.first().is_some_and(|arg| arg == "fill-lv") {
        return svmp_pipe::fill_lv(&arguments[1..]);
    }
    if arguments.first().is_some_and(|arg| arg == "couple-lv") {
        return svmp_pipe::couple_lv(&arguments[1..]);
    }
    if arguments.first().is_some_and(|arg| arg == "inflate-lv") {
        return svmp_pipe::inflate_lv(&arguments[1..]);
    }
    if arguments.first().is_some_and(|arg| arg == "run-3d-lv") {
        return svmp_pipe::run_lv(&arguments[1..]);
    }
    if arguments.first().is_some_and(|arg| arg == "mesh-anatomy") {
        return anatomy_meshing::run(&arguments[1..]);
    }
    if arguments.first().is_some_and(|arg| arg == "solid-3d") {
        return svmp_solid::run(&arguments[1..]);
    }
    if arguments
        .first()
        .is_some_and(|arg| arg == "prepare-anatomy-solid")
    {
        return anatomy_solid::run(&arguments[1..]);
    }
    if arguments
        .first()
        .is_some_and(|arg| arg == "prepare-solid-demo")
    {
        return svmp_solid::demo(&arguments[1..]);
    }
    if arguments.first().is_some_and(|arg| arg == "run-3d-pipe") {
        return svmp_pipe::run(&arguments[1..]);
    }
    if arguments.first().is_some_and(|arg| arg == "demo-suite") {
        return suite::run(&arguments[1..]);
    }
    if arguments.first().is_some_and(|arg| arg == "image-fit") {
        return image_fit::run(&arguments[1..]);
    }
    if arguments
        .first()
        .is_some_and(|arg| arg == "image-case-report")
    {
        return image_case_report::run(&arguments[1..]);
    }
    if arguments.len() == 1 && (arguments[0] == "--help" || arguments[0] == "-h") {
        println!(
            "Usage:\n  hemo-sim --solver SVZERODSOLVER --case CASE.json --output NEW_DIRECTORY --units unverified --provenance LABEL [--set /json/pointer=NUMBER ...]\n  hemo-sim demo-suite --help\n  hemo-sim run-3d-pipe --help\n  hemo-sim run-3d-lv --help\n  hemo-sim inflate-lv --help\n  hemo-sim couple-lv --help\n  hemo-sim fill-lv --help\n  hemo-sim contract-lv --help\n  hemo-sim activation-slab --help\n  hemo-sim prepare-solid-demo --help\n  hemo-sim solid-3d --help\n  hemo-sim mesh-anatomy --help\n  hemo-sim prepare-anatomy-solid --help\n  hemo-sim fit-0d --help\n  hemo-sim prepare-0d-inlet --help\n  hemo-sim run-1d --help\n  hemo-sim compare-1d-data --help\n  hemo-sim prepare-1d --help\n  hemo-sim prepare-1d-inlet --help\n  hemo-sim prepare-1d-outlet --help\n  hemo-sim cardiac-cycle --help\n  hemo-sim cardiac-balance --help\n  hemo-sim electrical --help\n  hemo-sim electrical-mechanics --help\n  hemo-sim electrical-dynamics --help\n  hemo-sim pressure-sensitivity --help\n  hemo-sim image-case-report --help\n  hemo-sim image-fit --help\n  hemo-sim compare --baseline RUN_DIR --candidate RUN_DIR --output NEW_DIRECTORY\n  hemo-sim compare-data --help\n  hemo-sim list-centerlines FILE.vtp\n  hemo-sim prepare-vessel --help\nRuns and compares local circuits. Research use only."
        );
        return Ok(());
    }
    if arguments.len() == 1 && arguments[0] == "--version" {
        println!("hemo-sim {}", env!("CARGO_PKG_VERSION"));
        return Ok(());
    }
    if arguments
        .first()
        .is_some_and(|arg| arg == "electrical-dynamics")
    {
        return electrical_dynamics::run(&arguments[1..]);
    }
    if arguments
        .first()
        .is_some_and(|arg| arg == "pressure-sensitivity")
    {
        return pressure_sensitivity::run(&arguments[1..]);
    }
    if arguments.first().is_some_and(|arg| arg == "fit-0d") {
        return fit_0d::run(&arguments[1..]);
    }
    if arguments
        .first()
        .is_some_and(|arg| arg == "prepare-0d-inlet")
    {
        return inlet_0d::run(&arguments[1..]);
    }
    if arguments
        .first()
        .is_some_and(|arg| arg == "electrical-mechanics")
    {
        return electrical_mechanics::run(&arguments[1..]);
    }
    if arguments.first().is_some_and(|arg| arg == "electrical") {
        return electrical::run(&arguments[1..]);
    }
    if arguments
        .first()
        .is_some_and(|arg| arg == "cardiac-balance")
    {
        return cardiac_balance::run(&arguments[1..]);
    }
    if arguments.first().is_some_and(|arg| arg == "cardiac-cycle") {
        return cardiac_cycle::run(&arguments[1..]);
    }
    if arguments.first().is_some_and(|arg| arg == "compare") {
        return compare::run(&arguments[1..]);
    }
    if arguments
        .first()
        .is_some_and(|arg| arg == "prepare-1d-outlet")
    {
        return one_d_outlet::run(&arguments[1..]);
    }
    if arguments
        .first()
        .is_some_and(|arg| arg == "prepare-1d-inlet")
    {
        return one_d_inlet::run(&arguments[1..]);
    }
    if arguments.first().is_some_and(|arg| arg == "prepare-1d") {
        return prepare_one_d::run(&arguments[1..]);
    }
    if arguments
        .first()
        .is_some_and(|arg| arg == "compare-1d-data")
    {
        return one_d_observe::run(&arguments[1..]);
    }
    if arguments.first().is_some_and(|arg| arg == "run-1d") {
        return one_d::run(&arguments[1..]);
    }
    if arguments.first().is_some_and(|arg| arg == "compare-data") {
        return observe::run(&arguments[1..]);
    }
    if arguments.first().is_some_and(|arg| arg == "prepare-vessel") {
        return vessel::run(&arguments[1..]);
    }
    if arguments
        .first()
        .is_some_and(|arg| arg == "list-centerlines")
    {
        return vessel::list_centerlines(&arguments[1..]);
    }
    if !cfg!(target_os = "linux") {
        return Err("the bounded external solver runner requires Linux".into());
    }
    let mut args = arguments.into_iter();
    let mut options = HashMap::new();
    let mut specifications = Vec::new();
    while let Some(k) = args.next() {
        let key = k.into_string().map_err(|_| "invalid option")?;
        let value = args.next().ok_or("missing option value")?;
        if key == "--set" {
            if specifications.len() >= MAX_CHANGES {
                return Err("too many parameter changes".into());
            }
            specifications.push(
                value
                    .into_string()
                    .map_err(|_| "invalid parameter change")?,
            );
            continue;
        }
        if options.insert(key, value).is_some() {
            return Err("duplicate option".into());
        }
    }
    if options.len() != 5
        || !["--solver", "--case", "--output", "--units", "--provenance"]
            .iter()
            .all(|k| options.contains_key(*k))
    {
        return Err("usage: hemo-sim --solver SVZERODSOLVER --case CASE.json --output NEW_DIRECTORY --units unverified --provenance LABEL".into());
    }
    let units = options["--units"].to_str().ok_or("invalid units")?;
    if units != "unverified" {
        return Err(
            "only unverified units are supported; no conversion or calibration is performed".into(),
        );
    }
    let provenance = options["--provenance"]
        .to_str()
        .ok_or("invalid provenance")?
        .trim();
    if provenance.is_empty() || provenance.len() > 256 || provenance.chars().any(char::is_control) {
        return Err("provenance must be 1 to 256 non-control characters".into());
    }
    let source = bounded_file(Path::new(&options["--case"]), MAX_INPUT)?;
    let (case, changes) = edit_case(&source, &specifications)?;
    let samples = validate_case(&case)? as usize;
    let solver = PathBuf::from(&options["--solver"]).canonicalize()?;
    let solver_hash = digest(&bounded_file(&solver, MAX_ARTIFACT)?);
    let sidecar = solver
        .parent()
        .ok_or("invalid solver path")?
        .join("libsvzero_interface.so");
    let library_hash = if sidecar.exists() {
        Some(digest(&bounded_file(&sidecar, MAX_ARTIFACT)?))
    } else {
        None
    };
    let output = PathBuf::from(&options["--output"]);
    private_dir(&output)?;
    let output = output.canonicalize()?;
    private_file(&output.join("source.json"))?.write_all(&source)?;
    private_file(&output.join("case.json"))?.write_all(&case)?;
    let log = private_file(&output.join("solver.log"))?;
    let errlog = log.try_clone()?;
    let mut receipt = json!({"schema":"heart-svzerod-cli-v1","status":"failed","scope":"local research only; not patient or clinical validation","source_sha256":digest(&source),"case_sha256":digest(&case),"changes":changes,"solver_sha256":solver_hash,"sidecar_sha256":library_hash,"units":"unverified","provenance":provenance,"expected_samples":samples,"limits":{"wall_seconds":WALL_SECS,"cpu_seconds":90,"address_space_bytes":3221225472u64,"file_bytes":MAX_OUTPUT}});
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
            .arg(output.join("case.json"))
            .arg(output.join("output.csv"))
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
        let csv = output.join("output.csv");
        let output_data = validate_output(&csv, samples)?;
        let hash = digest(&bounded_file(&csv, MAX_OUTPUT)?);
        write_json(&output.join("summary.json"), &output_data.summary)?;
        let plot_hash = write_plot(&output.join("plot.html"), &output_data.plot)?;
        Ok(json!({"csv_sha256":hash,"plot_sha256":plot_hash,"summary":output_data.summary}))
    })();
    match result {
        Ok(details) => {
            receipt["status"] = json!("passed");
            receipt["result"] = details;
        }
        Err(error) => {
            receipt["error"] = json!(error.to_string());
        }
    }
    write_json(&output.join("execution.json"), &receipt)?;
    if receipt["status"] != "passed" {
        return Err("simulation failed; inspect execution.json and solver.log".into());
    }
    println!(
        "Simulation complete: {} (research use only)",
        output.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn case_admission_rejects_duplicate_keys_and_unbounded_output() {
        let valid = br#"{"simulation_parameters":{"number_of_cardiac_cycles":1,"number_of_time_pts_per_cardiac_cycle":3,"output_variable_based":true,"output_all_cycles":true}}"#;
        assert_eq!(validate_case(valid).unwrap(), 3);
        let duplicate = br#"{"simulation_parameters":{"number_of_cardiac_cycles":1,"number_of_cardiac_cycles":2,"number_of_time_pts_per_cardiac_cycle":3,"output_variable_based":true,"output_all_cycles":true}}"#;
        assert!(validate_case(duplicate).is_err());
        let too_many = br#"{"simulation_parameters":{"number_of_cardiac_cycles":30,"number_of_time_pts_per_cardiac_cycle":10001,"output_variable_based":true,"output_all_cycles":true}}"#;
        assert!(validate_case(too_many).is_err());
        let mean_only = br#"{"simulation_parameters":{"number_of_cardiac_cycles":1,"number_of_time_pts_per_cardiac_cycle":3,"output_variable_based":true,"output_all_cycles":true,"output_mean_only":true}}"#;
        assert!(validate_case(mean_only).is_err());
    }

    #[test]
    fn case_changes_are_explicit_bounded_and_preserve_source() {
        let source = br#"{"simulation_parameters":{"number_of_cardiac_cycles":1,"number_of_time_pts_per_cardiac_cycle":3,"output_variable_based":true,"output_all_cycles":true},"vessels":[{"R/a":10.0}]}"#;
        let (edited, changes) = edit_case(source, &["/vessels/0/R~1a=12.5".into()]).unwrap();
        let result: Value = serde_json::from_slice(&edited).unwrap();
        assert_eq!(result.pointer("/vessels/0/R~1a"), Some(&json!(12.5)));
        assert_eq!(changes[0].original, json!(10.0));
        assert_eq!(changes[0].replacement, json!(12.5));
        assert_ne!(source.as_slice(), edited);
        assert_eq!(edit_case(source, &[]).unwrap().0, source);
        for bad in [
            vec!["/vessels/0/R~1a=3".into(), "/vessels/0/R~1a=4".into()],
            vec!["/vessels/0/nope=3".into()],
            vec!["/vessels/0/R~2a=3".into()],
            vec!["/vessels/0/R~1a=NaN".into()],
            vec!["/vessels/0/R~1a=true".into()],
            vec!["/simulation_parameters/output_all_cycles=2".into()],
            vec!["/simulation_parameters/number_of_cardiac_cycles=31".into()],
        ] {
            assert!(edit_case(source, &bad).is_err());
        }
    }
    #[test]
    fn output_admission_requires_complete_matching_time_series() {
        let temp = tempfile::tempdir().unwrap();
        let path = temp.path().join("output.csv");
        fs::write(&path, "name,time,y\na,0,1\na,1,2\nb,0,-1\nb,1,4\n").unwrap();
        let output = validate_output(&path, 2).unwrap();
        assert_eq!(output.summary["field_count"], 2);
        assert_eq!(output.summary["fields"][1]["minimum"], -1.0);
        assert_eq!(output.plot.times, [0.0, 1.0]);
        assert_eq!(output.plot.fields[1].values, [-1.0, 4.0]);
        for malformed in [
            "name,time,y\na,0,1\na,1,2\nb,0,3\nb,2,4\n",
            "name,time,y\na,0,1\na,1,NaN\n",
            "name,time,y\na,0,1\nb,1,2\n",
        ] {
            fs::write(&path, malformed).unwrap();
            assert!(validate_output(&path, 2).is_err());
        }
    }

    #[test]
    fn plot_contains_all_samples_and_escapes_html_in_field_names() {
        let dir = tempfile::tempdir().unwrap();
        let path = dir.path().join("plot.html");
        let name = "pressure:</script><script>alert(1)</script>";
        let data = PlotData {
            times: vec![0.0, 0.5, 1.0],
            fields: vec![PlotField {
                name: name.to_owned(),
                values: vec![1.0, -2.0, 3.0],
            }],
        };
        let hash = write_plot(&path, &data).unwrap();
        let html = fs::read_to_string(path).unwrap();
        assert_eq!(hash, digest(html.as_bytes()));
        assert!(!html.contains(name));
        let marker = "<script type=\"application/json\" id=\"trace-data\">";
        let start = html.find(marker).unwrap() + marker.len();
        let end = start + html[start..].find("</script>").unwrap();
        let result: Value = serde_json::from_str(&html[start..end]).unwrap();
        assert_eq!(result["times"], json!([0.0, 0.5, 1.0]));
        assert_eq!(result["fields"][0]["name"], name);
        assert_eq!(result["fields"][0]["values"], json!([1.0, -2.0, 3.0]));
    }
}
