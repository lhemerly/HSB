//! Signed volume balance over the sampled interval of a cardiac-cycle report.
use super::*;
use std::ffi::OsString;

fn measure(
    points: &[cardiac_cycle::Point],
    inlet: &[f64],
    si: f64,
    so: f64,
    factor: f64,
) -> Result<(Vec<u8>, Value)> {
    if points.len() < 2
        || inlet.len() != points.len()
        || (si != 1.0 && si != -1.0)
        || (so != 1.0 && so != -1.0)
        || !factor.is_finite()
        || factor <= 0.0
    {
        return Err("invalid balance data, signs or conversion".into());
    }
    let mut csv = Vec::new();
    writeln!(
        csv,
        "time_start,time_end,volume_start,volume_end,inflow_start,inflow_end,outflow_start,outflow_end,inflow_volume,outflow_volume,volume_change,residual,cumulative_residual"
    )?;
    let (mut total_in, mut total_out, mut cumulative, mut max_abs, mut max_cumulative, mut sum_abs) =
        (0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64, 0.0_f64);
    let mut errors = Vec::with_capacity(points.len() - 1);
    let mut maximum_interval = 0usize;
    for (i, pair) in points.windows(2).enumerate() {
        let (a, b) = (pair[0], pair[1]);
        let dt = b.time - a.time;
        if !dt.is_finite() || dt <= 0.0 || !inlet[i].is_finite() || !inlet[i + 1].is_finite() {
            return Err("invalid balance interval".into());
        }
        let vin = (inlet[i] / 2.0 + inlet[i + 1] / 2.0) * dt * si * factor;
        let vout = (a.flow / 2.0 + b.flow / 2.0) * dt * so * factor;
        let dv = b.volume - a.volume;
        let residual = dv - (vin - vout);
        total_in += vin;
        total_out += vout;
        cumulative += residual;
        sum_abs += residual.abs();
        if residual.abs() > max_abs {
            max_abs = residual.abs();
            maximum_interval = i;
        }
        max_cumulative = max_cumulative.max(cumulative.abs());
        errors.push(residual);
        if [
            vin, vout, dv, residual, total_in, total_out, cumulative, sum_abs,
        ]
        .iter()
        .any(|v| !v.is_finite())
        {
            return Err("balance arithmetic overflow".into());
        }
        writeln!(
            csv,
            "{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e},{:.17e}",
            a.time,
            b.time,
            a.volume,
            b.volume,
            inlet[i],
            inlet[i + 1],
            a.flow,
            b.flow,
            vin,
            vout,
            dv,
            residual,
            cumulative
        )?;
        if csv.len() as u64 > MAX_OUTPUT {
            return Err("balance output size limit".into());
        }
    }
    let rms = if max_abs == 0.0 {
        0.0
    } else {
        (errors.iter().map(|v| (v / max_abs).powi(2)).sum::<f64>() / errors.len() as f64).sqrt()
            * max_abs
    };
    let delta = points[points.len() - 1].volume - points[0].volume;
    let endpoint = delta - (total_in - total_out);
    if !rms.is_finite() || !delta.is_finite() || !endpoint.is_finite() {
        return Err("balance summary overflow".into());
    }
    Ok((
        csv,
        json!({"interval_count":errors.len(),"integrated_inflow_volume":total_in,"integrated_outflow_volume":total_out,"volume_change":delta,"endpoint_residual":endpoint,"sum_interval_residuals":cumulative,"max_absolute_interval_residual":max_abs,"max_interval_start":points[maximum_interval].time,"max_interval_end":points[maximum_interval+1].time,"rms_interval_residual":rms,"sum_absolute_interval_residuals":sum_abs,"max_absolute_cumulative_residual":max_cumulative}),
    ))
}

pub(super) fn run(args: &[OsString]) -> Result<()> {
    const HELP: &str = "Usage: hemo-sim cardiac-balance --run RUN_DIR --cycle CYCLE_DIR --inflow-field FIELD --inflow-sign 1|-1 --outflow-sign 1|-1 --flow-time-to-volume NUMBER --provenance LABEL --output NEW_DIRECTORY\nChecks sampled chamber volume against one inflow and one outflow. Signs and unit conversion are caller assertions. Research only.";
    if args.len() == 1 && (args[0] == "--help" || args[0] == "-h") {
        println!("{HELP}");
        return Ok(());
    }
    let mut options = HashMap::new();
    let mut it = args.iter();
    while let Some(key) = it.next() {
        let key = key.to_str().ok_or("invalid option")?;
        let value = it.next().ok_or("missing option value")?;
        if options.insert(key, value).is_some() {
            return Err("duplicate option".into());
        }
    }
    let keys = [
        "--run",
        "--cycle",
        "--inflow-field",
        "--inflow-sign",
        "--outflow-sign",
        "--flow-time-to-volume",
        "--provenance",
        "--output",
    ];
    if options.len() != keys.len() || !keys.iter().all(|k| options.contains_key(k)) {
        return Err(HELP.into());
    }
    let text = |key: &str| -> Result<&str> {
        let v = options[key].to_str().ok_or("invalid text")?;
        if v.trim().is_empty() || v.len() > 256 || v.chars().any(char::is_control) {
            return Err("invalid field or provenance".into());
        }
        Ok(v)
    };
    let inflow = text("--inflow-field")?;
    let provenance = text("--provenance")?;
    let si: f64 = text("--inflow-sign")?.parse()?;
    let so: f64 = text("--outflow-sign")?.parse()?;
    let factor: f64 = text("--flow-time-to-volume")?.parse()?;
    if (si != 1.0 && si != -1.0)
        || (so != 1.0 && so != -1.0)
        || !factor.is_finite()
        || factor <= 0.0
    {
        return Err("signs must be 1 or -1 and conversion positive".into());
    }
    let run_path = Path::new(options["--run"]);
    let cycle_path = Path::new(options["--cycle"]);
    let run = compare::read_run(run_path)?;
    let report_bytes = bounded_file(&cycle_path.join("cardiac-cycle.json"), MAX_INPUT)?;
    let report = serde_json::from_slice::<Unique>(&report_bytes)?.0;
    if report["schema"] != "heart-cardiac-cycle-report-v1"
        || report["run_receipt_sha256"] != run.receipt_hash
        || report["case_sha256"] != run.receipt["case_sha256"]
        || report["solver_sha256"] != run.receipt["solver_sha256"]
        || report["output_sha256"] != run.receipt["result"]["csv_sha256"]
    {
        return Err("cycle report and run identity differ".into());
    }
    let field = |name: &str| -> Result<&str> {
        report["fields_asserted"][name]
            .as_str()
            .ok_or_else(|| "missing cycle field".into())
    };
    let volume = field("volume")?;
    let pressure = field("pressure")?;
    let outflow = field("flow")?;
    if [volume, pressure, outflow].contains(&inflow) {
        return Err("inflow must be a distinct selected field".into());
    }
    let case = bounded_file(&run_path.join("case.json"), MAX_INPUT)?;
    let value = serde_json::from_slice::<Unique>(&case)?.0;
    let period = value["simulation_parameters"]["cardiac_period"]
        .as_f64()
        .ok_or("case lacks cardiac period")?;
    if report["case_cardiac_period"].as_f64() != Some(period) {
        return Err("cycle period differs from case".into());
    }
    let start = report["cycle_start"]
        .as_f64()
        .ok_or("missing cycle start")?;
    let (points, _) = cardiac_cycle::window(&run.plot, volume, pressure, outflow, start, period)?;
    let cycle_csv = bounded_file(&cycle_path.join("cycle.csv"), MAX_OUTPUT)?;
    if report["cycle_csv_sha256"] != digest(&cycle_csv)
        || cycle_csv != cardiac_cycle::encode_cycle(&points)?
    {
        return Err("cycle CSV differs from recorded solver data".into());
    }
    let inlet = &run
        .plot
        .fields
        .iter()
        .find(|f| f.name == inflow)
        .ok_or("inflow field not found")?
        .values;
    if inlet.len() != run.plot.times.len() {
        return Err("inflow length mismatch".into());
    }
    let inlet: Vec<f64> = points
        .iter()
        .map(|p| cardiac_cycle::interpolate(&run.plot.times, inlet, p.time))
        .collect::<Result<_>>()?;
    let (csv, metrics) = measure(&points, &inlet, si, so, factor)?;
    let output = Path::new(options["--output"]);
    let result = json!({"schema":"heart-cardiac-balance-v1","scope":"sampled one-inflow one-outflow model consistency check; research only; not clinical validation","chamber_asserted":report["chamber_asserted"],"cycle_report_sha256":digest(&report_bytes),"cycle_csv_sha256":digest(&cycle_csv),"run_receipt_sha256":run.receipt_hash,"case_sha256":run.receipt["case_sha256"],"solver_sha256":run.receipt["solver_sha256"],"output_sha256":run.receipt["result"]["csv_sha256"],"balance_csv_sha256":digest(&csv),"fields_asserted":{"volume":volume,"inflow":inflow,"outflow":outflow},"units_asserted":report["units_asserted"],"inflow_sign":si,"outflow_sign":so,"flow_time_to_volume":factor,"provenance_asserted":provenance,"residual_convention":"observed volume change - (signed integrated inflow - signed integrated outflow)","integration":"trapezoidal on saved samples; interpolated cycle endpoints; no solver-stage reconstruction","interpretation":"no pass threshold or clinical inference; assumes exactly one selected inflow and one selected outflow","result":metrics});
    private_dir(output)?;
    private_file(&output.join("balance.csv"))?.write_all(&csv)?;
    write_json(&output.join("cardiac-balance.json"), &result)?;
    println!(
        "Cardiac balance report complete: {} (research use only)",
        output.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn total_cancellation_does_not_hide_interval_error() {
        let points = vec![
            cardiac_cycle::Point {
                time: 0.0,
                volume: 100.0,
                pressure: 1.0,
                flow: 1.0,
            },
            cardiac_cycle::Point {
                time: 1.0,
                volume: 101.0,
                pressure: 1.0,
                flow: 1.0,
            },
            cardiac_cycle::Point {
                time: 2.0,
                volume: 100.0,
                pressure: 1.0,
                flow: 1.0,
            },
        ];
        let (_, r) = measure(&points, &[1.0, 1.0, 1.0], 1.0, 1.0, 1.0).unwrap();
        assert_eq!(r["endpoint_residual"], 0.0);
        assert_eq!(r["sum_interval_residuals"], 0.0);
        assert_eq!(r["max_absolute_interval_residual"], 1.0);
        assert_eq!(r["sum_absolute_interval_residuals"], 2.0);
        assert_eq!(r["max_absolute_cumulative_residual"], 1.0);
        assert!(measure(&points, &[1.0, 1.0, 1.0], 0.0, 1.0, 1.0).is_err());
    }
}
