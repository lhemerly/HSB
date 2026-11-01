//! Summarize one caller-selected 0D cardiac-period window, with explicit fields.
use super::*;
use std::ffi::OsString;

#[derive(Clone, Copy)]
pub(super) struct Point {
    pub(super) time: f64,
    pub(super) volume: f64,
    pub(super) pressure: f64,
    pub(super) flow: f64,
}

pub(super) fn interpolate(times: &[f64], values: &[f64], time: f64) -> Result<f64> {
    let upper = times.partition_point(|&t| t < time);
    if upper == 0 {
        return Ok(values[0]);
    }
    if upper >= times.len() {
        return Err("cycle window exceeds solver data".into());
    }
    if times[upper] == time {
        return Ok(values[upper]);
    }
    let a = (time - times[upper - 1]) / (times[upper] - times[upper - 1]);
    if !a.is_finite() || !(0.0..=1.0).contains(&a) {
        return Err("invalid cycle interpolation".into());
    }
    let value = (1.0 - a) * values[upper - 1] + a * values[upper];
    if !value.is_finite() {
        return Err("cycle interpolation overflow".into());
    }
    Ok(value)
}

pub(super) fn window(
    plot: &PlotData,
    vf: &str,
    pf: &str,
    ff: &str,
    start: f64,
    period: f64,
) -> Result<(Vec<Point>, f64)> {
    if !start.is_finite() || start < 0.0 || !period.is_finite() || period <= 0.0 {
        return Err("invalid cycle start or period".into());
    }
    if vf == pf || vf == ff || pf == ff {
        return Err("volume, pressure and flow fields must be distinct".into());
    }
    let get = |name: &str| -> Result<&[f64]> {
        Ok(&plot
            .fields
            .iter()
            .find(|f| f.name == name)
            .ok_or("selected field not found")?
            .values)
    };
    let v = get(vf)?;
    let p = get(pf)?;
    let f = get(ff)?;
    if plot.times.len() < 2
        || [v.len(), p.len(), f.len()]
            .iter()
            .any(|&n| n != plot.times.len())
    {
        return Err("invalid solver fields".into());
    }
    let end_requested = start + period;
    if !end_requested.is_finite() || end_requested <= start {
        return Err("cycle interval overflow or collapse".into());
    }
    let last = *plot.times.last().ok_or("missing time grid")?;
    let tolerance = 64.0 * f64::EPSILON * last.abs().max(end_requested.abs()).max(1.0);
    let end = if end_requested > last && end_requested - last <= tolerance {
        last
    } else {
        end_requested
    };
    if start < plot.times[0] || start >= last || end > last {
        return Err("cycle window exceeds solver data".into());
    }
    let point = |time: f64| -> Result<Point> {
        Ok(Point {
            time,
            volume: interpolate(&plot.times, v, time)?,
            pressure: interpolate(&plot.times, p, time)?,
            flow: interpolate(&plot.times, f, time)?,
        })
    };
    let mut out = Vec::new();
    out.push(point(start)?);
    for (i, &time) in plot.times.iter().enumerate() {
        if time > start && time < end {
            out.push(Point {
                time,
                volume: v[i],
                pressure: p[i],
                flow: f[i],
            });
        }
    }
    out.push(point(end)?);
    if out.iter().any(|x| {
        !x.volume.is_finite() || x.volume <= 0.0 || !x.pressure.is_finite() || !x.flow.is_finite()
    }) {
        return Err("cycle contains invalid or nonpositive volume or nonfinite values".into());
    }
    Ok((out, end_requested))
}

fn summarize(points: &[Point]) -> Result<Value> {
    let min = points
        .iter()
        .min_by(|a, b| a.volume.total_cmp(&b.volume))
        .ok_or("empty cycle")?;
    let max = points
        .iter()
        .max_by(|a, b| a.volume.total_cmp(&b.volume))
        .ok_or("empty cycle")?;
    let pmin = points
        .iter()
        .min_by(|a, b| a.pressure.total_cmp(&b.pressure))
        .ok_or("empty cycle")?;
    let pmax = points
        .iter()
        .max_by(|a, b| a.pressure.total_cmp(&b.pressure))
        .ok_or("empty cycle")?;
    let swing = max.volume - min.volume;
    let fraction = swing / max.volume * 100.0;
    let mut forward = 0.0;
    let mut reverse = 0.0;
    for pair in points.windows(2) {
        let (a, b) = (pair[0], pair[1]);
        let dt = b.time - a.time;
        if !dt.is_finite() || dt <= 0.0 {
            return Err("invalid cycle time interval".into());
        }
        if a.flow >= 0.0 && b.flow >= 0.0 {
            forward += dt * (a.flow / 2.0 + b.flow / 2.0);
        } else if a.flow <= 0.0 && b.flow <= 0.0 {
            reverse -= dt * (a.flow / 2.0 + b.flow / 2.0);
        } else {
            let denominator = a.flow.abs() + b.flow.abs();
            if !denominator.is_finite() || denominator <= 0.0 {
                return Err("flow integration overflow".into());
            }
            let first = dt * (a.flow.abs() / denominator);
            let second = dt - first;
            if a.flow > 0.0 {
                forward += first * (a.flow / 2.0);
                reverse += second * (-b.flow / 2.0);
            } else {
                reverse += first * (-a.flow / 2.0);
                forward += second * (b.flow / 2.0);
            }
        }
    }
    let net = forward - reverse;
    if [swing, fraction, forward, reverse, net]
        .iter()
        .any(|v| !v.is_finite())
    {
        return Err("cycle metric overflow".into());
    }
    Ok(
        json!({"samples_in_window":points.len(),"volume_minimum":{"value":min.volume,"time":min.time,"pressure_at_time":min.pressure},"volume_maximum":{"value":max.volume,"time":max.time,"pressure_at_time":max.pressure},"volume_swing":swing,"volume_swing_fraction_percent":fraction,"pressure_minimum":{"value":pmin.pressure,"time":pmin.time},"pressure_maximum":{"value":pmax.pressure,"time":pmax.time},"forward_flow_integral":forward,"reverse_flow_integral_magnitude":reverse,"net_flow_integral":net,"volume_start":points[0].volume,"volume_end":points[points.len()-1].volume}),
    )
}

pub(super) fn encode_cycle(points: &[Point]) -> Result<Vec<u8>> {
    let mut csv = Vec::new();
    writeln!(csv, "time,volume,pressure,flow")?;
    for p in points {
        writeln!(
            csv,
            "{:.17e},{:.17e},{:.17e},{:.17e}",
            p.time, p.volume, p.pressure, p.flow
        )?;
    }
    if csv.len() as u64 > MAX_OUTPUT {
        return Err("cycle output size limit".into());
    }
    Ok(csv)
}

pub(super) fn run(args: &[OsString]) -> Result<()> {
    const HELP: &str = "Usage: hemo-sim cardiac-cycle --run RUN_DIR --chamber LABEL --volume-field FIELD --pressure-field FIELD --flow-field FIELD --start TIME --time-unit LABEL --volume-unit LABEL --pressure-unit LABEL --flow-unit LABEL --provenance LABEL --output NEW_DIRECTORY\nSummarizes one input cardiac-period window. Fields and units are caller assertions; research only.";
    if args.len() == 1 && (args[0] == "--help" || args[0] == "-h") {
        println!("{HELP}");
        return Ok(());
    }
    let mut opts = HashMap::new();
    let mut it = args.iter();
    while let Some(k) = it.next() {
        let k = k.to_str().ok_or("invalid option")?;
        let v = it.next().ok_or("missing option value")?;
        if opts.insert(k, v).is_some() {
            return Err("duplicate option".into());
        }
    }
    let keys = [
        "--run",
        "--chamber",
        "--volume-field",
        "--pressure-field",
        "--flow-field",
        "--start",
        "--time-unit",
        "--volume-unit",
        "--pressure-unit",
        "--flow-unit",
        "--provenance",
        "--output",
    ];
    if opts.len() != keys.len() || !keys.iter().all(|k| opts.contains_key(k)) {
        return Err(HELP.into());
    }
    let text = |key: &str| -> Result<&str> {
        let v = opts[key].to_str().ok_or("invalid option text")?;
        if v.trim().is_empty() || v.len() > 256 || v.chars().any(char::is_control) {
            return Err("invalid label or field".into());
        }
        Ok(v)
    };
    let chamber = text("--chamber")?;
    let vf = text("--volume-field")?;
    let pf = text("--pressure-field")?;
    let ff = text("--flow-field")?;
    let start: f64 = text("--start")?.parse()?;
    let run_path = Path::new(opts["--run"]);
    let run = compare::read_run(run_path)?;
    let case = bounded_file(&run_path.join("case.json"), MAX_INPUT)?;
    let value = serde_json::from_slice::<Unique>(&case)?.0;
    let period = value["simulation_parameters"]["cardiac_period"]
        .as_f64()
        .ok_or("case must have a numeric cardiac_period")?;
    let (points, end_requested) = window(&run.plot, vf, pf, ff, start, period)?;
    let metrics = summarize(&points)?;
    let csv = encode_cycle(&points)?;
    let result = json!({"schema":"heart-cardiac-cycle-report-v1","scope":"sampled 0D model summary; research only; not clinical validation","chamber_asserted":chamber,"fields_asserted":{"volume":vf,"pressure":pf,"flow":ff},"units_asserted":{"time":text("--time-unit")?,"volume":text("--volume-unit")?,"pressure":text("--pressure-unit")?,"flow":text("--flow-unit")?},"provenance_asserted":text("--provenance")?,"run_receipt_sha256":run.receipt_hash,"case_sha256":run.receipt["case_sha256"],"solver_sha256":run.receipt["solver_sha256"],"output_sha256":run.receipt["result"]["csv_sha256"],"cycle_csv_sha256":digest(&csv),"cycle_start":start,"case_cardiac_period":period,"requested_cycle_end":end_requested,"actual_cycle_end":points[points.len()-1].time,"sampling":"linear interpolation at window boundaries; extrema are sampled values, not exact continuous extrema","flow_integrals":"piecewise-linear signed flow, split at zero; units are asserted flow multiplied by asserted time","volume_fraction_interpretation":"(maximum - minimum) / maximum; a model summary, not automatically clinical ejection fraction","result":metrics});
    let output = Path::new(opts["--output"]);
    private_dir(output)?;
    private_file(&output.join("cycle.csv"))?.write_all(&csv)?;
    write_json(&output.join("cardiac-cycle.json"), &result)?;
    println!(
        "Cardiac cycle report complete: {} (research use only)",
        output.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    fn plot() -> PlotData {
        PlotData {
            times: vec![0.0, 1.0, 2.0],
            fields: vec![
                PlotField {
                    name: "v".into(),
                    values: vec![100.0, 60.0, 100.0],
                },
                PlotField {
                    name: "p".into(),
                    values: vec![5.0, 10.0, 5.0],
                },
                PlotField {
                    name: "q".into(),
                    values: vec![1.0, -1.0, 1.0],
                },
            ],
        }
    }
    #[test]
    fn interpolates_window_and_integrates_sign_changes() {
        let (full, _) = window(&plot(), "v", "p", "q", 0.0, 2.0).unwrap();
        let r = summarize(&full).unwrap();
        assert_eq!(r["volume_swing"], 40.0);
        assert_eq!(r["volume_swing_fraction_percent"], 40.0);
        assert_eq!(r["forward_flow_integral"], 0.5);
        assert_eq!(r["reverse_flow_integral_magnitude"], 0.5);
        assert_eq!(r["net_flow_integral"], 0.0);
        let (clipped, _) = window(&plot(), "v", "p", "q", 0.5, 1.0).unwrap();
        let r = summarize(&clipped).unwrap();
        assert_eq!(r["volume_maximum"]["value"], 80.0);
        assert_eq!(r["volume_minimum"]["value"], 60.0);
        assert_eq!(r["forward_flow_integral"], 0.0);
        assert_eq!(r["reverse_flow_integral_magnitude"], 0.5);
        assert!(window(&plot(), "v", "p", "q", 1.5, 1.0).is_err());
        assert!(window(&plot(), "v", "p", "p", 0.0, 1.0).is_err());
        let mut invalid = plot();
        invalid.fields[0].values[1] = 0.0;
        assert!(window(&invalid, "v", "p", "q", 0.0, 2.0).is_err());
    }
}
