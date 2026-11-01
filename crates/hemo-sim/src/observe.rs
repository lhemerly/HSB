//! Compare a solver field with explicitly supplied observations; not a clinical claim.
use super::*;
use std::ffi::OsString;

const HELP: &str = "Usage: hemo-sim compare-data --run RUN_DIR --data OBSERVATIONS.csv --field FIELD --output NEW_DIRECTORY --time-scale NUMBER --time-offset NUMBER --value-scale NUMBER --value-offset NUMBER --time-unit LABEL --value-unit LABEL --role calibration|validation|unspecified --provenance LABEL [--endpoint-time-tolerance NUMBER]\nCSV header: time,value or time,value,stddev. Transform solver time/value into observation units with scale*x+offset. Optional tolerance snaps nearby outside observations to a solver endpoint; default zero. No extrapolation. Research use only.";

#[derive(Clone, Copy)]
pub(super) struct Observation {
    pub(super) time: f64,
    pub(super) value: f64,
    pub(super) stddev: Option<f64>,
}

pub(super) fn parse_data(data: &[u8]) -> Result<Vec<Observation>> {
    let text = std::str::from_utf8(data)?;
    let mut lines = text.lines();
    let sigma = match lines
        .next()
        .ok_or("missing observation header")?
        .trim_end_matches('\r')
    {
        "time,value" => false,
        "time,value,stddev" => true,
        _ => return Err("observation header must be time,value or time,value,stddev".into()),
    };
    let mut observations: Vec<Observation> = Vec::new();
    for line in lines {
        if line.len() > 4096 || observations.len() >= MAX_SAMPLES as usize {
            return Err("observation row limit".into());
        }
        let mut parts = line.trim_end_matches('\r').split(',');
        let time: f64 = parts.next().ok_or("missing observation time")?.parse()?;
        let value: f64 = parts.next().ok_or("missing observation value")?.parse()?;
        let stddev = if sigma {
            Some(
                parts
                    .next()
                    .ok_or("missing observation stddev")?
                    .parse::<f64>()?,
            )
        } else {
            None
        };
        if parts.next().is_some()
            || !time.is_finite()
            || !value.is_finite()
            || stddev.is_some_and(|x| !x.is_finite() || x <= 0.0)
            || observations.last().is_some_and(|prev| time <= prev.time)
        {
            return Err("invalid observation or non-increasing times".into());
        }
        observations.push(Observation {
            time,
            value,
            stddev,
        });
    }
    if observations.is_empty() {
        return Err("no observations".into());
    }
    Ok(observations)
}

#[derive(Clone, Copy)]
pub(super) struct Transform {
    pub(super) time_scale: f64,
    pub(super) time_offset: f64,
    pub(super) value_scale: f64,
    pub(super) value_offset: f64,
}

pub(super) fn calculate(
    plot: &PlotData,
    field: &str,
    observations: &[Observation],
    transform: Transform,
) -> Result<Value> {
    calculate_with_endpoint_tolerance(plot, field, observations, transform, 0.0)
}

fn calculate_with_endpoint_tolerance(
    plot: &PlotData,
    field: &str,
    observations: &[Observation],
    transform: Transform,
    tolerance: f64,
) -> Result<Value> {
    let values = &plot
        .fields
        .iter()
        .find(|f| f.name == field)
        .ok_or("solver field not found")?
        .values;
    if plot.times.len() != values.len() || plot.times.len() < 2 {
        return Err("invalid solver time series".into());
    }
    let times: Vec<f64> = plot
        .times
        .iter()
        .map(|x| x * transform.time_scale + transform.time_offset)
        .collect();
    if times.iter().any(|x| !x.is_finite()) || times.windows(2).any(|w| w[1] <= w[0]) {
        return Err("time transform overflows or collapses the solver grid".into());
    }
    let last = times.len() - 1;
    if !tolerance.is_finite()
        || tolerance < 0.0
        || tolerance > 0.5 * (times[1] - times[0]).min(times[last] - times[last - 1])
    {
        return Err("invalid endpoint time tolerance".into());
    }
    let mut pairs = Vec::with_capacity(observations.len());
    let mut max_abs = 0.0_f64;
    let mut errors = Vec::with_capacity(observations.len());
    let mut normalized = Vec::new();
    let mut snapped_count = 0;
    let mut max_snap = 0.0_f64;
    for obs in observations {
        let evaluation_time = obs.time.clamp(times[0], times[last]);
        let snap = (evaluation_time - obs.time).abs();
        if snap > tolerance {
            return Err("observation is outside the transformed solver time range".into());
        }
        if snap > 0.0 {
            snapped_count += 1;
            max_snap = max_snap.max(snap);
        }
        let upper = times.partition_point(|t| *t < evaluation_time);
        let raw = if upper == 0 || times[upper] == evaluation_time {
            values[upper]
        } else {
            let lower = upper - 1;
            let denominator = times[upper] - times[lower];
            let alpha = (evaluation_time - times[lower]) / denominator;
            if !denominator.is_finite() || !alpha.is_finite() || !(0.0..=1.0).contains(&alpha) {
                return Err("invalid interpolation interval".into());
            }
            (1.0 - alpha) * values[lower] + alpha * values[upper]
        };
        let prediction = raw * transform.value_scale + transform.value_offset;
        let residual = prediction - obs.value;
        if !prediction.is_finite() || !residual.is_finite() {
            return Err("prediction or residual overflow".into());
        }
        let z = obs.stddev.map(|s| residual / s);
        if z.is_some_and(|v| !v.is_finite()) {
            return Err("standardized residual overflow".into());
        }
        if let Some(v) = z {
            normalized.push(v);
        }
        max_abs = max_abs.max(residual.abs());
        errors.push(residual);
        pairs.push(json!({"time":obs.time,"evaluation_time":evaluation_time,"observed":obs.value,"prediction":prediction,"residual":residual,"stddev":obs.stddev,"standardized_residual":z}));
    }
    let (bias, mae, rmse) = scaled_metrics(&errors, max_abs)?;
    let normalized_rmse = if normalized.is_empty() {
        None
    } else {
        let scale = normalized.iter().fold(0.0_f64, |m, v| m.max(v.abs()));
        Some(scaled_metrics(&normalized, scale)?.2)
    };
    Ok(
        json!({"sample_count":pairs.len(),"endpoint_snap_count":snapped_count,"maximum_endpoint_snap":max_snap,"bias":bias,"mean_absolute_error":mae,"root_mean_square_error":rmse,"max_absolute_error":max_abs,"standardized_rmse":normalized_rmse,"pairs":pairs}),
    )
}

fn scaled_metrics(errors: &[f64], scale: f64) -> Result<(f64, f64, f64)> {
    if errors.is_empty() {
        return Err("no residuals".into());
    }
    if scale == 0.0 {
        return Ok((0.0, 0.0, 0.0));
    }
    let (mut signed, mut absolute, mut squared) = (0.0, 0.0, 0.0);
    for &error in errors {
        let e = error / scale;
        signed += e;
        absolute += e.abs();
        squared += e * e;
    }
    let n = errors.len() as f64;
    let result = (
        (signed / n) * scale,
        (absolute / n) * scale,
        (squared / n).sqrt() * scale,
    );
    if !result.0.is_finite() || !result.1.is_finite() || !result.2.is_finite() {
        return Err("metric overflow".into());
    }
    Ok(result)
}

pub fn run(args: &[OsString]) -> Result<()> {
    if args.len() == 1 && args[0] == "--help" {
        println!("{HELP}");
        return Ok(());
    }
    let mut pairs = args.iter();
    let mut options = HashMap::new();
    while let Some(key) = pairs.next() {
        let key = key.to_str().ok_or("invalid option")?;
        let value = pairs.next().ok_or("missing option value")?;
        if options.insert(key, value).is_some() {
            return Err("duplicate option".into());
        }
    }
    let keys = [
        "--run",
        "--data",
        "--field",
        "--output",
        "--time-scale",
        "--time-offset",
        "--value-scale",
        "--value-offset",
        "--time-unit",
        "--value-unit",
        "--role",
        "--provenance",
    ];
    if !keys.iter().all(|key| options.contains_key(key))
        || options
            .keys()
            .any(|key| !keys.contains(key) && *key != "--endpoint-time-tolerance")
    {
        return Err(HELP.into());
    }
    let text = |key: &str| -> Result<&str> {
        let value = options[key].to_str().ok_or("invalid text option")?;
        if value.trim().is_empty() || value.len() > 256 || value.chars().any(char::is_control) {
            return Err("invalid text option".into());
        }
        Ok(value)
    };
    let number = |key: &str| -> Result<f64> {
        let value: f64 = text(key)?.parse()?;
        if !value.is_finite() {
            return Err("nonfinite transform".into());
        }
        Ok(value)
    };
    let transform = Transform {
        time_scale: number("--time-scale")?,
        time_offset: number("--time-offset")?,
        value_scale: number("--value-scale")?,
        value_offset: number("--value-offset")?,
    };
    if transform.time_scale <= 0.0 || transform.value_scale == 0.0 {
        return Err("time scale must be positive and value scale nonzero".into());
    }
    let role = text("--role")?;
    if !["calibration", "validation", "unspecified"].contains(&role) {
        return Err("invalid data role".into());
    }
    let field = text("--field")?;
    let time_unit = text("--time-unit")?;
    let value_unit = text("--value-unit")?;
    let provenance = text("--provenance")?;
    let data = bounded_file(Path::new(options["--data"]), MAX_INPUT)?;
    let observations = parse_data(&data)?;
    let run = compare::read_run(Path::new(options["--run"]))?;
    let tolerance = if options.contains_key("--endpoint-time-tolerance") {
        number("--endpoint-time-tolerance")?
    } else {
        0.0
    };
    let stats =
        calculate_with_endpoint_tolerance(&run.plot, field, &observations, transform, tolerance)?;
    let report = json!({"schema":"heart-observation-comparison-v1","scope":"research only; no clinical or physiological validation","role_asserted":role,"observation_provenance_asserted":provenance,"observation_sha256":digest(&data),"run_receipt_sha256":run.receipt_hash,"run_case_sha256":run.receipt["case_sha256"],"run_output_sha256":run.receipt["result"]["csv_sha256"],"solver_sha256":run.receipt["solver_sha256"],"field":field,"solver_units":"unverified","time_unit_asserted":time_unit,"value_unit_asserted":value_unit,"transform_solver_to_observation":{"time_scale":transform.time_scale,"time_offset":transform.time_offset,"value_scale":transform.value_scale,"value_offset":transform.value_offset},"endpoint_time_tolerance":tolerance,"interpolation":"piecewise linear; no extrapolation; outside observations within the declared tolerance evaluate at the nearest endpoint","residual_convention":"prediction minus observation","result":stats});
    let directory = Path::new(options["--output"]);
    private_dir(directory)?;
    private_file(&directory.join("observations.csv"))?.write_all(&data)?;
    write_json(&directory.join("comparison.json"), &report)?;
    println!(
        "Observation comparison complete: {} (research use only)",
        directory.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn observations_reject_bad_or_ambiguous_input() {
        for input in [
            "time,value\n1,2\n1,3\n",
            "time,value\n1,NaN\n",
            "time,value,stddev\n1,2,0\n",
            "time,value,stddev\n1,2,-1\n",
            "time,value\n1,2,3\n",
            "time,value\n1,2\n\n",
            "time,value\n",
        ] {
            assert!(parse_data(input.as_bytes()).is_err(), "{input:?}");
        }
        assert!(parse_data(b"time,value\r\n1,2\r\n2,3\r\n").is_ok());
    }

    #[test]
    fn endpoint_snap_is_explicit_bounded_and_reported() {
        let plot = PlotData {
            times: vec![0.0, 1.0],
            fields: vec![PlotField {
                name: "p".into(),
                values: vec![2.0, 4.0],
            }],
        };
        let transform = Transform {
            time_scale: 1.0,
            time_offset: 0.0,
            value_scale: 1.0,
            value_offset: 0.0,
        };
        let outside = [
            Observation {
                time: -1e-13,
                value: 1.0,
                stddev: None,
            },
            Observation {
                time: 1.0 + 1e-13,
                value: 5.0,
                stddev: None,
            },
        ];
        assert!(calculate(&plot, "p", &outside, transform).is_err());
        let report =
            calculate_with_endpoint_tolerance(&plot, "p", &outside, transform, 1e-12).unwrap();
        assert_eq!(report["endpoint_snap_count"], 2);
        assert!(report["maximum_endpoint_snap"].as_f64().unwrap() <= 1e-12);
        assert_eq!(report["pairs"][0]["evaluation_time"], 0.0);
        assert_eq!(report["pairs"][1]["evaluation_time"], 1.0);
        assert_eq!(report["pairs"][0]["prediction"], 2.0);
        assert_eq!(report["pairs"][1]["prediction"], 4.0);
        assert!(calculate_with_endpoint_tolerance(&plot, "p", &outside, transform, 1e-14).is_err());
        assert!(calculate_with_endpoint_tolerance(&plot, "p", &outside, transform, -1.0).is_err());
        assert!(calculate_with_endpoint_tolerance(&plot, "p", &outside, transform, 0.51).is_err());
        assert!(
            calculate_with_endpoint_tolerance(&plot, "p", &outside, transform, f64::NAN).is_err()
        );
    }

    #[test]
    fn rejects_out_of_range_collapsed_time_and_overflow() {
        let plot = PlotData {
            times: vec![0.0, 1.0],
            fields: vec![PlotField {
                name: "p".into(),
                values: vec![1.0, 3.0],
            }],
        };
        let transform = Transform {
            time_scale: 1.0,
            time_offset: 0.0,
            value_scale: 1.0,
            value_offset: 0.0,
        };
        let inside = parse_data(b"time,value\n0.5,1\n").unwrap();
        assert_eq!(
            calculate(&plot, "p", &inside, transform).unwrap()["pairs"][0]["prediction"],
            2.0
        );
        assert!(calculate(&plot, "missing", &inside, transform).is_err());
        let outside = parse_data(b"time,value\n1.1,1\n").unwrap();
        assert!(calculate(&plot, "p", &outside, transform).is_err());
        assert!(
            calculate(
                &plot,
                "p",
                &inside,
                Transform {
                    time_offset: 1e30,
                    ..transform
                }
            )
            .is_err()
        );
        assert!(
            calculate(
                &plot,
                "p",
                &inside,
                Transform {
                    value_scale: f64::MAX,
                    ..transform
                }
            )
            .is_err()
        );
    }
}
