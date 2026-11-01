//! Bounded experiments derived from the pinned idealized passive LV.
use super::*;
use std::{collections::BTreeMap, ffi::OsString};

#[derive(Serialize, Debug, Clone, Copy)]
pub(super) struct Parameters {
    pub time_step_s: f64,
    pub end_pressure_pa: f64,
    pub young_modulus_pa: f64,
}

impl Parameters {
    pub fn parse(options: &HashMap<&str, &OsString>) -> Result<Self> {
        let number = |key: &str, default: f64| -> Result<f64> {
            Ok(options
                .get(key)
                .map(|s| {
                    s.to_str()
                        .ok_or("invalid numeric option")?
                        .parse::<f64>()
                        .map_err(|_| "invalid numeric option")
                })
                .transpose()?
                .unwrap_or(default))
        };
        let p = Self {
            time_step_s: number("--time-step", 0.01)?,
            end_pressure_pa: number("--end-pressure-pa", 1000.0)?,
            young_modulus_pa: number("--young-modulus-pa", 10000.0)?,
        };
        if ![0.01, 0.005, 0.0025, 0.00125].contains(&p.time_step_s)
            || !p.end_pressure_pa.is_finite()
            || !(250.0..=2000.0).contains(&p.end_pressure_pa)
            || !p.young_modulus_pa.is_finite()
            || !(5000.0..=20000.0).contains(&p.young_modulus_pa)
        {
            return Err("inflate-lv requires dt 0.01/0.005/0.0025/0.00125 s, end pressure 250..2000 Pa and E 5000..20000 Pa".into());
        }
        Ok(p)
    }
    pub fn steps(&self) -> usize {
        (1.0 / self.time_step_s).round() as usize
    }
    pub fn save_interval(&self) -> usize {
        self.steps() / 20
    }
    pub fn saved_steps(&self) -> Vec<usize> {
        (1..=20).map(|i| i * self.save_interval()).collect()
    }

    pub fn effective_inputs(
        &self,
        original: &[(String, Vec<u8>)],
    ) -> Result<Vec<(String, Vec<u8>)>> {
        let mut inputs = original.to_vec();
        let xml = inputs
            .iter_mut()
            .find(|(p, _)| p == "solver.xml")
            .ok_or("missing pinned LV XML")?;
        let mut text = String::from_utf8(xml.1.clone())?;
        for (name, value) in [
            ("Number_of_time_steps", self.steps().to_string()),
            ("Time_step_size", self.time_step_s.to_string()),
            (
                "Increment_in_saving_VTK_files",
                self.save_interval().to_string(),
            ),
            (
                "Elasticity_modulus",
                (self.young_modulus_pa * 10.0).to_string(),
            ),
        ] {
            let start = format!("<{name}>");
            let end = format!("</{name}>");
            if text.matches(&start).count() != 1 || text.matches(&end).count() != 1 {
                return Err("pinned LV XML tag is not unique".into());
            }
            let a = text.find(&start).ok_or("missing LV tag")? + start.len();
            let b = text.find(&end).ok_or("missing LV tag end")?;
            text.replace_range(a..b, &format!(" {value} "));
        }
        xml.1 = text.into_bytes();
        let pressure = inputs
            .iter_mut()
            .find(|(p, _)| p == "endo_pressure.dat")
            .ok_or("missing pinned pressure table")?;
        pressure.1 = format!("2   1\n0.0 0.0\n1.0 {}\n", self.end_pressure_pa * 10.0).into_bytes();
        Ok(inputs)
    }
}

pub(super) fn log_summary(log: &str, steps: usize, save_interval: usize) -> Result<Value> {
    log_summary_policy(log, steps, save_interval, 10, false)
}

pub(super) fn log_summary_policy(
    log: &str,
    steps: usize,
    save_interval: usize,
    max_iterations: usize,
    allow_initial_warning: bool,
) -> Result<Value> {
    if steps == 0 || save_interval == 0 {
        return Err("invalid LV log schedule".into());
    }
    let mut final_rows: BTreeMap<usize, (usize, f64, bool)> = BTreeMap::new();
    let mut warnings = 0;
    for line in log.lines() {
        let warning = line.contains("WARNING: The linear system solution has not converged");
        if line.contains("WARNING:") && !warning {
            return Err("unrecognized native LV warning".into());
        }
        if warning && !allow_initial_warning {
            return Err("native LV linear solve did not converge".into());
        }
        // Fixed-width negative dB values may touch '[' (for example '[-216').
        let separated = line
            .split("WARNING:")
            .next()
            .unwrap_or(line)
            .replace('[', " [ ")
            .replace(']', " ] ")
            .replace('!', " ! ");
        let tokens: Vec<_> = separated.split_whitespace().collect();
        if tokens.first() != Some(&"ST") {
            continue;
        }
        if tokens.len() != 14
            || !["[", "!"].contains(&tokens[3])
            || tokens[9] != (if warning { "!" } else { "[" })
            || tokens[13] != (if warning { "!" } else { "]" })
        {
            return Err("unknown or failed native LV solver log row".into());
        }
        let saved = tokens[1].ends_with('s');
        let label = tokens[1].strip_suffix('s').unwrap_or(tokens[1]);
        let (step, iteration) = label
            .split_once('-')
            .ok_or("invalid native LV iteration label")?;
        let step: usize = step.parse()?;
        let iteration: usize = iteration.parse()?;
        let r1: f64 = tokens[5].parse()?;
        let r0: f64 = tokens[6].parse()?;
        if step == 0
            || step > steps
            || iteration == 0
            || iteration > max_iterations
            || (warning && (iteration != 1 || saved))
            || !r1.is_finite()
            || !r0.is_finite()
            || r1 < 0.0
            || r0 < 0.0
        {
            return Err("invalid native LV residual or iteration".into());
        }
        if warning {
            warnings += 1;
        }
        if let Some(&(last, _, already_saved)) = final_rows.get(&step) {
            if iteration != last + 1 || already_saved {
                return Err("duplicate or nonsequential native LV iteration".into());
            }
        } else if step != final_rows.len() + 1 || iteration != 1 {
            return Err("missing or nonsequential native LV step".into());
        }
        final_rows.insert(step, (iteration, r1.min(r0), saved));
    }
    if final_rows.len() != steps
        || final_rows
            .iter()
            .any(|(&step, &(iteration, residual, saved))| {
                iteration < 3 || residual >= 1e-9 || saved != (step % save_interval == 0)
            })
    {
        return Err("native LV stopped without all requested residual/step gates".into());
    }
    Ok(
        json!({"steps_checked":steps,"maximum_nonlinear_iterations":final_rows.values().map(|r|r.0).max(),"maximum_final_printed_relative_residual":final_rows.values().map(|r|r.1).fold(0.0_f64,f64::max),"initial_iteration_linear_warnings":warnings,"criterion":if allow_initial_warning {"min(printed Ri/R1,Ri/R0) strictly below 1e-9 at every final step; minimum three iterations; initial-iteration linear warnings retained and permitted for this upstream coupling regression only"}else{"min(printed Ri/R1,Ri/R0) strictly below 1e-9 at every final step iteration; minimum three iterations; no linear-solver failure rows"},"scope":"printed native final nonlinear residual checks; no independent momentum, linear-solve accuracy or constitutive validation"}),
    )
}

#[cfg(test)]
mod tests {
    use super::*;
    fn log() -> String {
        let mut s = String::new();
        for step in 1..=2 {
            for i in 1..=3 {
                let saved = if i == 3 { "s" } else { "" };
                let ratio = if i == 3 { "5.000e-10" } else { "1.000e+00" };
                s.push_str(&format!(
                    " ST {step}-{i}{saved} 1.0 [ -100 1.000e-08 {ratio} 1.0] [ 10 -10 0]\n"
                ));
            }
        }
        s
    }
    #[test]
    fn log_checks_actual_residual_not_saved_flag_or_iteration_cap() {
        let good = log();
        assert!(log_summary(&good, 2, 1).is_ok());
        assert!(log_summary(&good.replace("[ -100", "[-100"), 2, 1).is_ok());
        assert!(log_summary(&good.replace("5.000e-10", "1.000e-09"), 2, 1).is_err());
        assert!(log_summary(&good.replace("ST 2-", "ST 3-"), 2, 1).is_err());
        assert!(log_summary(&good.replace("[ 10 -10 0]", "! 10 -10 0!"), 2, 1).is_err());
        assert!(log_summary(&good, 3, 1).is_err());
    }
    #[test]
    fn coupled_policy_keeps_initial_linear_warnings_visible_and_rejects_later_failures() {
        let good = log();
        let warning = good
            .lines()
            .map(|line| {
                if line.contains("-1 ") {
                    line.replace(
                        "[ 10 -10 0]",
                        "! 10 -10 0!  WARNING: The linear system solution has not converged",
                    )
                } else {
                    line.to_string()
                }
            })
            .collect::<Vec<_>>()
            .join("\n");
        assert!(log_summary(&warning, 2, 1).is_err());
        let checked = log_summary_policy(&warning, 2, 1, 20, true).unwrap();
        assert_eq!(checked["initial_iteration_linear_warnings"], 2);
        assert!(log_summary_policy(&warning.replace("-1 ", "-2 "), 2, 1, 20, true).is_err());
        assert!(
            log_summary_policy(&warning.replace("5.000e-10", "1.000e-09"), 2, 1, 20, true).is_err()
        );
    }
    #[test]
    fn parameters_reject_nonfinite_and_out_of_bounds() {
        let empty = HashMap::new();
        let p = Parameters::parse(&empty).unwrap();
        assert_eq!(p.steps(), 100);
        assert_eq!(p.saved_steps().last(), Some(&100));
        for bad in ["NaN", "0.02", "0"] {
            let value = OsString::from(bad);
            let mut opts = HashMap::new();
            opts.insert("--time-step", &value);
            assert!(Parameters::parse(&opts).is_err());
        }
    }

    #[test]
    fn input_changes_preserve_original_and_convert_pa_to_cgs() {
        let base = Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/svmultiphysics-lv");
        let originals = vec![
            (
                "solver.xml".to_string(),
                fs::read(base.join("solver.xml")).unwrap(),
            ),
            (
                "endo_pressure.dat".into(),
                fs::read(base.join("endo_pressure.dat")).unwrap(),
            ),
        ];
        let before = originals.clone();
        let p = Parameters {
            time_step_s: 0.005,
            end_pressure_pa: 500.0,
            young_modulus_pa: 20000.0,
        };
        let effective = p.effective_inputs(&originals).unwrap();
        assert_eq!(originals, before);
        let xml = std::str::from_utf8(&effective[0].1).unwrap();
        assert!(xml.contains("<Number_of_time_steps> 200 </Number_of_time_steps>"));
        assert!(xml.contains("<Elasticity_modulus> 200000 </Elasticity_modulus>"));
        assert!(xml.contains("<Tolerance> 1e-9 </Tolerance>"));
        assert_eq!(
            std::str::from_utf8(&effective[1].1).unwrap(),
            "2   1\n0.0 0.0\n1.0 5000\n"
        );
    }
}
