//! Fixed public native activation experiment, with explicit failed stopping states.
use super::*;
use hemo_io::vtu::{HexahedralSource, PointArrayRequest, VtuLimits, read_hexahedral};
use std::collections::BTreeMap;

const FIELDS: [(&str, usize, f64); 13] = [
    ("Membrane_potential", 1, 1e-10),
    ("Calcium", 1, 1e-10),
    ("Cauchy_stress", 6, 1e-4),
    ("Def_grad", 9, 1e-10),
    ("Displacement", 3, 1e-10),
    ("Jacobian", 1, 1e-10),
    ("Stress", 6, 1e-4),
    ("Strain", 6, 1e-10),
    ("Velocity", 3, 1e-7),
    ("VonMises_stress", 1, 1e-3),
    ("Active_tension_fibers", 1, 1e-10),
    ("Active_tension_sheets", 1, 1e-10),
    ("Active_tension_normal", 1, 1e-10),
];

#[derive(Serialize)]
pub(super) struct Parameters {
    pub model: String,
    pub duration_ms: usize,
    pub ionic_step_ms: f64,
}
impl Parameters {
    pub(super) fn parse(opts: &HashMap<&str, &std::ffi::OsString>) -> Result<Self> {
        let model = opts
            .get("--model")
            .map(|s| s.to_str().ok_or("invalid model"))
            .transpose()?
            .unwrap_or("Regazzoni");
        if !["Regazzoni", "NashPanfilov", "LandNiederer"].contains(&model) {
            return Err("unsupported active-stress model".into());
        }
        let duration_ms = opts
            .get("--duration-ms")
            .map(|s| s.to_str().ok_or("invalid duration"))
            .transpose()?
            .unwrap_or("20")
            .parse()?;
        if !(1..=20).contains(&duration_ms) {
            return Err("duration must be an integer from 1 to 20 ms".into());
        }
        let ionic_step_ms = opts
            .get("--ionic-step-ms")
            .map(|s| s.to_str().ok_or("invalid ionic step"))
            .transpose()?
            .unwrap_or("0.01")
            .parse()?;
        if ![1.0, 0.1, 0.01].contains(&ionic_step_ms) {
            return Err("ionic step must be 1, 0.1 or 0.01 ms".into());
        }
        Ok(Self {
            model: model.into(),
            duration_ms,
            ionic_step_ms,
        })
    }
    pub(super) fn effective_inputs(
        &self,
        inputs: &[(String, Vec<u8>)],
    ) -> Result<Vec<(String, Vec<u8>)>> {
        let mut changed = inputs.to_vec();
        let name = format!("electromechanics/slab/solver_{}.xml", self.model);
        let (_, cfg) = changed
            .iter_mut()
            .find(|(n, _)| *n == name)
            .ok_or("missing pinned activation configuration")?;
        let text = std::str::from_utf8(cfg)?;
        let old = "<Number_of_time_steps> 1 </Number_of_time_steps>";
        if text.matches(old).count() != 1 {
            return Err("unknown pinned activation time schedule".into());
        }
        let mut effective = text.replace(
            old,
            &format!(
                "<Number_of_time_steps> {} </Number_of_time_steps>",
                self.duration_ms
            ),
        );
        if self.ionic_step_ms != 1.0 {
            let old = "\n      <ODE_solver> RK4 </ODE_solver>";
            if effective.matches(old).count() != 2 {
                return Err("unknown pinned ionic domain configuration".into());
            }
            effective = effective.replace(
                old,
                &format!(
                    "{old}\n      <Time_step_for_integration> {} </Time_step_for_integration>",
                    self.ionic_step_ms
                ),
            );
        }
        *cfg = effective.into_bytes();
        Ok(changed)
    }
}

fn decode(bytes: &[u8]) -> Result<HexahedralSource> {
    let requested: Vec<_> = FIELDS
        .iter()
        .map(|(name, components, _)| PointArrayRequest {
            name,
            components: *components,
        })
        .collect();
    let source = read_hexahedral(
        bytes,
        &requested,
        VtuLimits {
            input_bytes: 2_000_000,
            decoded_bytes: 16_000_000,
            vertices: 4305,
            cells: 3360,
            selected_arrays: 13,
        },
        || false,
    )?;
    if source.positions_source_units().len() != 4305 || source.cells().len() != 3360 {
        return Err("changed fixed slab dimensions".into());
    }
    Ok(source)
}

fn field(source: &HexahedralSource, name: &str) -> Result<Vec<f64>> {
    Ok(source
        .point_arrays()
        .iter()
        .find(|a| a.name() == name)
        .ok_or("missing activation field")?
        .values()
        .to_vec())
}

fn structural_status(log: &str, steps: usize) -> Result<Value> {
    structural_status_config(log, steps, 6, 1e-12)
}

pub(super) fn structural_status_config(
    log: &str,
    steps: usize,
    maximum: usize,
    tolerance: f64,
) -> Result<Value> {
    structural_status_with_output(log, steps, maximum, tolerance, 1)
}

pub(super) fn structural_status_with_output(
    log: &str,
    steps: usize,
    maximum: usize,
    tolerance: f64,
    output_interval: usize,
) -> Result<Value> {
    let mut finals: BTreeMap<usize, Value> = BTreeMap::new();
    let mut warnings = Vec::new();
    for line in log.lines() {
        if line.contains("WARNING") {
            warnings.push(line.to_string());
        }
        let separated = line
            .split("WARNING")
            .next()
            .unwrap_or(line)
            .replace('[', " [ ")
            .replace(']', " ] ")
            .replace('!', " ! ");
        let t: Vec<_> = separated.split_whitespace().collect();
        if t.first() != Some(&"ST") {
            continue;
        }
        if t.len() != 14
            || !["[", "!"].contains(&t[3])
            || !["[", "!"].contains(&t[9])
            || t[13] != (if t[9] == "[" { "]" } else { "!" })
        {
            return Err("unknown structural log format".into());
        }
        let saved = t[1].ends_with('s');
        let (step, iteration) = t[1]
            .trim_end_matches('s')
            .split_once('-')
            .ok_or("bad native step label")?;
        let step: usize = step.parse()?;
        let iteration: usize = iteration.parse()?;
        let r1: f64 = t[5].parse()?;
        let r0: f64 = t[6].parse()?;
        if step == 0
            || step > steps
            || !(1..=maximum).contains(&iteration)
            || !r1.is_finite()
            || !r0.is_finite()
            || r1 < 0.0
            || r0 < 0.0
        {
            return Err("invalid native structural status".into());
        }
        if let Some(last) = finals.get(&step) {
            if last["iteration"].as_u64() != Some((iteration - 1) as u64) || last["saved"] == true {
                return Err("nonsequential native iteration".into());
            }
        } else if step != finals.len() + 1 || iteration != 1 {
            return Err("missing native structural step".into());
        }
        let converged = r1.min(r0) <= tolerance;
        finals.insert(step, json!({"step":step,"iteration":iteration,"minimum_printed_relative_residual":r1.min(r0),"linear_success":t[9]=="[","saved":saved,"status":if converged {"converged"} else if iteration==maximum {"iteration_limit"} else {"unconverged"}}));
    }
    if output_interval == 0
        || finals.len() != steps
        || finals
            .iter()
            .any(|(step, v)| v["saved"] != (step % output_interval == 0))
    {
        return Err("incomplete native structural log".into());
    }
    let converged = finals
        .values()
        .filter(|v| v["status"] == "converged")
        .count();
    let capped = finals
        .values()
        .filter(|v| v["status"] == "iteration_limit")
        .count();
    let linear_ok = finals.values().all(|v| v["linear_success"] == true);
    Ok(
        json!({"status":if converged==steps && warnings.is_empty() && linear_ok {"converged"}else{"unaccepted"},"steps":finals.values().collect::<Vec<_>>(),"converged_steps":converged,"iteration_limit_steps":capped,"requested_relative_tolerance":tolerance,"warnings":warnings,"scope":"printed native structural status; completion, reference agreement and medical validation are separate"}),
    )
}

pub(super) fn write(output: &Path, p: &Parameters) -> Result<Value> {
    let case = output.join("case/electromechanics/slab");
    let original_raw = bounded_file(&case.join(format!("result_{}_001.vtu", p.model)), 2_000_000)?;
    let original = decode(&original_raw)?;
    // The pinned Nash-Panfilov reference omits TimeValue. Native output
    // still must carry the exact requested step time below.
    if original.time_value_source_units().is_some_and(|t| t != 1.0) {
        return Err("unexpected reference time".into());
    }
    let log = bounded_file(&output.join("solver.log"), MAX_OUTPUT)?;
    let status = structural_status(std::str::from_utf8(&log)?, p.duration_ms)?;
    let mut frames = Vec::new();
    let mut artifacts = Vec::new();
    let mut comparison = json!({});
    for step in 1..=p.duration_ms {
        let relative = format!("case/electromechanics/slab/1-procs/result_{step:03}.vtu");
        let raw = bounded_file(&output.join(&relative), 2_000_000)?;
        let source = decode(&raw)?;
        if source.cells() != original.cells()
            || source.positions_source_units() != original.positions_source_units()
            || source.time_value_source_units() != Some(step as f64)
        {
            return Err("native slab geometry/order/time changed".into());
        }
        if step == 1 {
            let mut metrics = serde_json::Map::new();
            for ((name, _, limit), (actual, reference)) in FIELDS
                .iter()
                .zip(source.point_arrays().iter().zip(original.point_arrays()))
            {
                let mut failed = 0;
                let mut maximum = 0.0_f64;
                for (&a, &b) in actual.values().iter().zip(reference.values()) {
                    let error = (a - b).abs();
                    maximum = maximum.max(error);
                    if error > limit + limit * b.abs() {
                        failed += 1;
                    }
                }
                metrics.insert(name.to_string(),json!({"components":actual.values().len(),"failed_components":failed,"maximum_absolute_error":maximum,"absolute_and_relative_tolerance":limit}));
            }
            let passed = metrics.values().all(|m| m["failed_components"] == 0);
            let applicable = p.ionic_step_ms == 1.0;
            comparison = json!({"comparison_applicable":applicable,"first_step_reference_fields_passed":if applicable{Some(passed)}else{None},"fields":metrics,"reference_sha256":digest(&original_raw),"actual_sha256":digest(&raw),"scope":if applicable{"original thirteen field gates at 1 ms; not structural, transient, spatial or medical acceptance"}else{"ionic step changed; original startup field gates are not applicable; field deltas are retained without accepting or rejecting the modified experiment"}});
        }
        let mut displacement = field(&source, "Displacement")?;
        for u in &mut displacement {
            *u *= 0.001;
        }
        let max_u = displacement
            .chunks_exact(3)
            .map(|u| u[0].hypot(u[1]).hypot(u[2]))
            .fold(0.0_f64, f64::max);
        let vm = field(&source, "Membrane_potential")?;
        let ca: Vec<_> = field(&source, "Calcium")?
            .into_iter()
            .map(|v| v * 1000.0)
            .collect();
        let tf = field(&source, "Active_tension_fibers")?;
        let ts = field(&source, "Active_tension_sheets")?;
        let tn = field(&source, "Active_tension_normal")?;
        let tension: Vec<_> = tf
            .iter()
            .zip(ts)
            .zip(tn)
            .map(|((&f, s), n)| (f + s + n) * 1e6)
            .collect();
        if !max_u.is_finite() || ca.iter().chain(&tension).any(|v| !v.is_finite()) {
            return Err("converted activation output is nonfinite".into());
        }
        let jacobian = field(&source, "Jacobian")?
            .into_iter()
            .fold(f64::INFINITY, f64::min);
        if jacobian <= 0.0 {
            return Err("nonpositive native reported Jacobian".into());
        }
        let range = |values: &[f64]| {
            json!([
                values.iter().copied().fold(f64::INFINITY, f64::min),
                values.iter().copied().fold(f64::NEG_INFINITY, f64::max)
            ])
        };
        frames.push(json!({"step":step,"time_s":step as f64*0.001,"displacement_m":displacement.chunks_exact(3).collect::<Vec<_>>(),"maximum_displacement_m":max_u,"membrane_potential_mv":vm,"calcium_umol_l":ca,"total_active_tension_pa":tension,"ranges":{"membrane_potential_mv":range(&vm),"calcium_umol_l":range(&ca),"total_active_tension_pa":range(&tension)},"native_reported_jacobian_min":jacobian}));
        artifacts.push(json!({"file":relative,"sha256":digest(&raw),"bytes":raw.len()}));
    }
    let scope = "Research experiment on a fixed idealized slab. Original nonlinear stopping checks remain failed in observed runs. No accepted contraction dynamics, heartbeat, patient-specific or medical prediction.";
    let data = json!({"schema":"heart-native-activation-view-v1","experiment":p,"positions_m":original.positions_source_units().iter().map(|p| p.map(|v| v*0.001)).collect::<Vec<_>>(),"frames":frames,"structural_stopping":status,"first_step_reference":comparison,"scope":scope});
    write_json(&output.join("activation.json"), &data)?;
    let encoded = serde_json::to_string(&data)?.replace('<', "\\u003c");
    let html = include_str!("activation.html").replace("__HEART_ACTIVATION_DATA__", &encoded);
    private_file(&output.join("index.html"))?.write_all(html.as_bytes())?;
    Ok(
        json!({"activation_json_sha256":digest(&bounded_file(&output.join("activation.json"),MAX_OUTPUT)?),"html_sha256":digest(html.as_bytes()),"native_frames":artifacts,"structural_stopping":status,"first_step_reference":comparison,"scope":scope}),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn unsaved_steps_must_also_converge_and_save_flags_match_cadence() {
        let log = " ST 1-1 1.0 [ -240 1e-13 1e-13 0.0 ] [ 1 0 1 ]\n ST 2-1s 1.0 [ -240 1e-13 1e-13 0.0 ] [ 1 0 1 ]";
        assert_eq!(
            structural_status_with_output(log, 2, 1, 1e-10, 2).unwrap()["status"],
            "converged"
        );
        let failed = log.replacen("1e-13 1e-13", "1e-8 1e-8", 1);
        assert_eq!(
            structural_status_with_output(&failed, 2, 1, 1e-10, 2).unwrap()["status"],
            "unaccepted"
        );
        assert!(structural_status_with_output(log, 2, 1, 1e-10, 1).is_err());
    }
    #[test]
    fn status_does_not_promote_quiet_iteration_exhaustion() {
        let log = " ST 1-1 1.0 [ 0 1.0 1.0 0.0 ] [ 1 0 1 ]\n ST 1-2s 1.0 [ -240 1e-13 1e-13 0.0 ] [ 1 0 1 ]";
        assert_eq!(structural_status(log, 1).unwrap()["status"], "converged");
        let exhausted: String = (1..=6)
            .map(|i| {
                format!(
                    " ST 1-{i}{} 1.0 [ -180 1e-9 1e-9 0.0 ] [ 1 0 1 ]\n",
                    if i == 6 { "s" } else { "" }
                )
            })
            .collect();
        let result = structural_status(&exhausted, 1).unwrap();
        assert_eq!(result["status"], "unaccepted");
        assert_eq!(result["iteration_limit_steps"], 1);
        assert!(structural_status(&exhausted.replace("1e-9", "NaN"), 1).is_err());
        assert!(structural_status(&exhausted, 2).is_err());
    }
}
