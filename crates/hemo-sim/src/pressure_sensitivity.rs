//! Compare three prescribed pressure scenarios; not probabilistic uncertainty.
use super::*;
use std::ffi::OsString;

const HELP: &str = "Usage: hemo-sim pressure-sensitivity --lower RUN_DIR --nominal RUN_DIR --upper RUN_DIR --pressure-data CSV --output NEW_DIRECTORY\nCompares coherent pressure-standard-deviation scenarios; research only, not a confidence interval.";
const HEADER: &str =
    "step,time_s,node_id,ux_m,uy_m,uz_m,vx_m_s,vy_m_s,vz_m_s,ax_m_s2,ay_m_s2,az_m_s2";

struct Row {
    step: usize,
    time: f64,
    node: usize,
    displacement: [f64; 3],
}
struct Scenario {
    config: Value,
    receipt: Value,
    receipt_hash: String,
    coefficient: f64,
    rows: Vec<Row>,
}

fn load(dir: &Path, source_hash: &str) -> Result<Scenario> {
    let config_bytes = bounded_file(&dir.join("config.json"), MAX_INPUT)?;
    let mut config = serde_json::from_slice::<Unique>(&config_bytes)?.0;
    let receipt_bytes = bounded_file(&dir.join("run.json"), MAX_INPUT)?;
    let receipt = serde_json::from_slice::<Unique>(&receipt_bytes)?.0;
    if receipt["schema"] != "heart-electrical-dynamics-result-v1"
        || receipt["status"] != "completed"
        || receipt["config_sha256"] != digest(&config_bytes)
        || receipt["measurement_traction"]["source_csv_sha256"] != source_hash
        || receipt["measurement_traction"]["source_standard_deviation_present"] != true
    {
        return Err("incomplete or mismatched measurement mechanics run".into());
    }
    let measurement = config["measurement_traction"]
        .as_object_mut()
        .ok_or("missing measurement configuration")?;
    let coefficient = match measurement.remove("pressure_sigma_multiplier") {
        Some(v) => v.as_f64().ok_or("invalid pressure multiplier")?,
        None => 0.0,
    };
    if !coefficient.is_finite()
        || coefficient.abs() > 3.0
        || receipt["measurement_traction"]["pressure_sigma_multiplier"].as_f64()
            != Some(coefficient)
    {
        return Err("pressure multiplier differs from receipt".into());
    }
    let trace = bounded_file(&dir.join("trace.csv"), MAX_INPUT)?;
    let load = bounded_file(&dir.join("load_trace.csv"), MAX_INPUT)?;
    if receipt["trace_sha256"] != digest(&trace)
        || receipt["measurement_traction"]["load_trace_sha256"] != digest(&load)
    {
        return Err("scenario trace hash mismatch".into());
    }
    let steps = config["steps"]
        .as_u64()
        .filter(|&x| x > 0 && x <= 1000)
        .ok_or("invalid steps")? as usize;
    let cadence = config["save_every_steps"]
        .as_u64()
        .filter(|&x| x > 0 && x <= 1000)
        .ok_or("invalid cadence")? as usize;
    let dt = config["dt_s"]
        .as_f64()
        .filter(|x| x.is_finite() && *x > 0.0)
        .ok_or("invalid time step")?;
    let probes: Vec<usize> = config["probe_nodes"]
        .as_array()
        .ok_or("missing probes")?
        .iter()
        .map(|v| {
            v.as_u64()
                .and_then(|n| usize::try_from(n).ok())
                .ok_or("invalid probe")
        })
        .collect::<std::result::Result<_, _>>()?;
    if probes.is_empty()
        || probes.len() > 16
        || probes.iter().collect::<HashSet<_>>().len() != probes.len()
        || !steps.is_multiple_of(cadence)
        || steps / cadence + 1 > 101
    {
        return Err("invalid sample grid".into());
    }
    let text = std::str::from_utf8(&trace)?;
    let mut lines = text.lines();
    if lines.next().map(|s| s.trim_end_matches('\r')) != Some(HEADER) {
        return Err("unexpected dynamic trace header".into());
    }
    let mut rows = Vec::new();
    for line in lines {
        if line.len() > 4096 || rows.len() >= 101 * 16 {
            return Err("dynamic trace limit".into());
        }
        let parts: Vec<_> = line.trim_end_matches('\r').split(',').collect();
        if parts.len() != 12 {
            return Err("invalid dynamic trace row".into());
        }
        let step: usize = parts[0].parse()?;
        let time: f64 = parts[1].parse()?;
        let node: usize = parts[2].parse()?;
        let values: Vec<f64> = parts[3..]
            .iter()
            .map(|s| s.parse::<f64>())
            .collect::<std::result::Result<_, _>>()?;
        let index = rows.len();
        let expected_step = (index / probes.len()) * cadence;
        if step != expected_step
            || node != probes[index % probes.len()]
            || !time.is_finite()
            || (time - step as f64 * dt).abs() > 1e-12
            || values.iter().any(|v| !v.is_finite())
        {
            return Err("invalid dynamic trace grid or values".into());
        }
        rows.push(Row {
            step,
            time,
            node,
            displacement: [values[0], values[1], values[2]],
        });
    }
    if rows.len() != (steps / cadence + 1) * probes.len() {
        return Err("incomplete dynamic trace".into());
    }
    Ok(Scenario {
        config,
        receipt,
        receipt_hash: digest(&receipt_bytes),
        coefficient,
        rows,
    })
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
        if options
            .insert(key, iter.next().ok_or("missing option value")?)
            .is_some()
        {
            return Err("duplicate option".into());
        }
    }
    if options.len() != 5
        || ![
            "--lower",
            "--nominal",
            "--upper",
            "--pressure-data",
            "--output",
        ]
        .iter()
        .all(|k| options.contains_key(k))
    {
        return Err(HELP.into());
    }
    let data = bounded_file(Path::new(options["--pressure-data"]), MAX_INPUT)?;
    let observations = observe::parse_data(&data)?;
    if observations.len() < 2 || observations.iter().any(|x| x.stddev.is_none()) {
        return Err("source standard deviations required".into());
    }
    let source_hash = digest(&data);
    let scenarios: Vec<_> = ["--lower", "--nominal", "--upper"]
        .iter()
        .map(|key| load(Path::new(options[key]), &source_hash))
        .collect::<Result<_>>()?;
    if !(scenarios[0].coefficient < 0.0
        && scenarios[1].coefficient == 0.0
        && scenarios[2].coefficient > 0.0)
        || scenarios[0].config != scenarios[1].config
        || scenarios[1].config != scenarios[2].config
    {
        return Err("scenario settings or multiplier order mismatch".into());
    }
    for key in ["mesh_sha256", "electrical_run_sha256", "activation_sha256"] {
        if scenarios[0].receipt[key] != scenarios[1].receipt[key]
            || scenarios[1].receipt[key] != scenarios[2].receipt[key]
        {
            return Err("scenario input identity mismatch".into());
        }
    }
    if scenarios[0].rows.len() != scenarios[1].rows.len()
        || scenarios[1].rows.len() != scenarios[2].rows.len()
    {
        return Err("scenario trace lengths differ".into());
    }
    let mut csv = Vec::new();
    writeln!(
        csv,
        "step,time_s,node_id,lower_ux_m,lower_uy_m,lower_uz_m,nominal_ux_m,nominal_uy_m,nominal_uz_m,upper_ux_m,upper_uy_m,upper_uz_m,lower_difference_m,upper_difference_m"
    )?;
    let first = &scenarios[1].rows[0];
    let mut maxima = [(0.0_f64, first.step, first.time, first.node); 2];
    for i in 0..scenarios[1].rows.len() {
        let lo = &scenarios[0].rows[i];
        let mid = &scenarios[1].rows[i];
        let hi = &scenarios[2].rows[i];
        if lo.step != mid.step
            || hi.step != mid.step
            || lo.node != mid.node
            || hi.node != mid.node
            || lo.time != mid.time
            || hi.time != mid.time
        {
            return Err("scenario sample grids differ".into());
        }
        let distance = |row: &Row| {
            let d = std::array::from_fn::<_, 3, _>(|k| row.displacement[k] - mid.displacement[k]);
            d[0].hypot(d[1]).hypot(d[2])
        };
        let differences = [distance(lo), distance(hi)];
        if differences.iter().any(|x| !x.is_finite()) {
            return Err("scenario difference overflow".into());
        }
        for k in 0..2 {
            if differences[k] > maxima[k].0 {
                maxima[k] = (differences[k], mid.step, mid.time, mid.node);
            }
        }
        writeln!(
            csv,
            "{},{:.17e},{},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
            mid.step,
            mid.time,
            mid.node,
            lo.displacement[0],
            lo.displacement[1],
            lo.displacement[2],
            mid.displacement[0],
            mid.displacement[1],
            mid.displacement[2],
            hi.displacement[0],
            hi.displacement[1],
            hi.displacement[2],
            differences[0],
            differences[1]
        )?;
    }
    let result = json!({"schema":"heart-pressure-sensitivity-report-v1","status":"completed","scope":"specified coherent standard-deviation shifts, not confidence intervals or clinical predictions","source_csv_sha256":source_hash,"mesh_sha256":scenarios[1].receipt["mesh_sha256"],"electrical_run_sha256":scenarios[1].receipt["electrical_run_sha256"],"scenario_receipt_sha256":{"lower":scenarios[0].receipt_hash,"nominal":scenarios[1].receipt_hash,"upper":scenarios[2].receipt_hash},"sigma_multipliers":{"lower":scenarios[0].coefficient,"nominal":scenarios[1].coefficient,"upper":scenarios[2].coefficient},"samples":scenarios[1].rows.len(),"probe_scenarios_sha256":digest(&csv),"maximum_displacement_difference_m":{"lower":{"value":maxima[0].0,"step":maxima[0].1,"time_s":maxima[0].2,"node_id":maxima[0].3},"upper":{"value":maxima[1].0,"step":maxima[1].1,"time_s":maxima[1].2,"node_id":maxima[1].3}},"limitations":"Only caller-specified coherent pressure shifts; no probability, confidence bounds, other uncertainties, clinical or physiological validation"});
    let out = Path::new(options["--output"]);
    private_dir(out)?;
    private_file(&out.join("probe_scenarios.csv"))?.write_all(&csv)?;
    write_json(&out.join("sensitivity.json"), &result)?;
    println!(
        "Pressure sensitivity report complete: {} (research only)",
        out.display()
    );
    Ok(())
}
