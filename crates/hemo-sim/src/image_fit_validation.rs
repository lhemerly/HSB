//! Explicit holdout comparisons for a completed grid fit.
use super::*;
use std::ffi::{OsStr, OsString};
use std::path::PathBuf;

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct Config {
    schema: String,
    channels: Vec<Channel>,
}
#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct Channel {
    field: String,
    time_scale: f64,
    time_offset: f64,
    value_scale: f64,
    value_offset: f64,
    time_unit: String,
    value_unit: String,
    provenance: String,
}
pub(super) struct Plan {
    config_bytes: Vec<u8>,
    channels: Vec<Channel>,
    paths: Vec<PathBuf>,
    hashes: Vec<String>,
}
fn label(s: &str) -> bool {
    !s.trim().is_empty() && s.len() <= 256 && !s.chars().any(char::is_control)
}
fn argument(args: &mut Vec<OsString>, name: &str, value: &OsStr) {
    args.push(name.into());
    args.push(value.to_owned());
}
impl Plan {
    pub(super) fn preflight(
        config_path: &Path,
        validation: &[&OsString],
        calibration: &[&OsString],
        inlet: Option<&OsString>,
    ) -> Result<Self> {
        let config_bytes = bounded_file(config_path, MAX_INPUT)?;
        let config: Config =
            serde_json::from_value(serde_json::from_slice::<Unique>(&config_bytes)?.0)?;
        if ![
            "heart-image-fit-validation-v1",
            "heart-svzerod-fit-validation-v1",
        ]
        .contains(&config.schema.as_str())
            || config.channels.is_empty()
            || config.channels.len() > 4
            || validation.len() != config.channels.len()
            || config.channels.iter().any(|c| {
                ![&c.field, &c.time_unit, &c.value_unit, &c.provenance]
                    .iter()
                    .all(|s| label(s))
                    || !c.time_scale.is_finite()
                    || c.time_scale <= 0.0
                    || !c.value_scale.is_finite()
                    || c.value_scale == 0.0
                    || !c.time_offset.is_finite()
                    || !c.value_offset.is_finite()
            })
        {
            return Err("invalid holdout comparison configuration or channel count".into());
        }
        let mut forbidden = Vec::new();
        for path in calibration.iter().copied().chain(inlet) {
            forbidden.push(digest(&bounded_file(Path::new(path), MAX_INPUT)?));
        }
        let mut paths = Vec::new();
        let mut hashes = Vec::new();
        for path in validation {
            let path = PathBuf::from(path);
            let bytes = bounded_file(&path, MAX_INPUT)?;
            observe::parse_data(&bytes)?;
            let identity = digest(&bytes);
            if forbidden.contains(&identity) {
                return Err("holdout bytes match a calibration or inlet input".into());
            }
            paths.push(path);
            hashes.push(identity);
        }
        Ok(Self {
            config_bytes,
            channels: config.channels,
            paths,
            hashes,
        })
    }

    pub(super) fn run(
        &self,
        output: &Path,
        candidate: &Path,
        candidate_hash: &str,
        fit_hash: &str,
    ) -> Result<Value> {
        let fit_raw = bounded_file(
            &candidate
                .parent()
                .ok_or("invalid candidate path")?
                .join("fit.json"),
            MAX_INPUT,
        )?;
        if digest(&fit_raw) != fit_hash {
            return Err("fit changed after verification".into());
        }
        let fit = serde_json::from_slice::<Unique>(&fit_raw)?.0;
        let mut used = vec![
            fit["observations_sha256"]
                .as_str()
                .ok_or("missing calibration identity")?,
        ];
        if let Some(additional) = fit["additional_observation_files"].as_array() {
            for item in additional {
                used.push(
                    item["sha256"]
                        .as_str()
                        .ok_or("missing calibration identity")?,
                );
            }
        }
        if !fit["inlet_input_provenance"].is_null() {
            used.push(
                fit["inlet_input_provenance"]["waveform_sha256"]
                    .as_str()
                    .ok_or("missing inlet identity")?,
            );
        }
        if self.hashes.iter().any(|hash| used.contains(&hash.as_str())) {
            return Err(
                "holdout bytes match a calibration or inlet input in the completed fit".into(),
            );
        }
        let directory = output.join("validation");
        private_dir(&directory)?;
        private_file(&directory.join("config.json"))?.write_all(&self.config_bytes)?;
        let mut records = Vec::new();
        for (index, ((channel, path), identity)) in self
            .channels
            .iter()
            .zip(&self.paths)
            .zip(&self.hashes)
            .enumerate()
        {
            if digest(&bounded_file(path, MAX_INPUT)?) != *identity {
                return Err("holdout input changed after preflight".into());
            }
            let name = format!("channel-{index:03}");
            let dest = directory.join(&name);
            let mut args = Vec::new();
            argument(&mut args, "--run", candidate.as_os_str());
            argument(&mut args, "--data", path.as_os_str());
            argument(&mut args, "--field", OsStr::new(&channel.field));
            argument(&mut args, "--output", dest.as_os_str());
            for (key, value) in [
                ("--time-scale", channel.time_scale),
                ("--time-offset", channel.time_offset),
                ("--value-scale", channel.value_scale),
                ("--value-offset", channel.value_offset),
            ] {
                argument(&mut args, key, OsStr::new(&value.to_string()));
            }
            for (key, value) in [
                ("--time-unit", channel.time_unit.as_str()),
                ("--value-unit", channel.value_unit.as_str()),
                ("--role", "validation"),
                ("--provenance", channel.provenance.as_str()),
            ] {
                argument(&mut args, key, OsStr::new(value));
            }
            observe::run(&args)?;
            let raw = bounded_file(&dest.join("comparison.json"), MAX_OUTPUT)?;
            let report = serde_json::from_slice::<Unique>(&raw)?.0;
            let saved = bounded_file(&dest.join("observations.csv"), MAX_INPUT)?;
            if report["schema"] != "heart-observation-comparison-v1"
                || report["role_asserted"] != "validation"
                || report["field"] != channel.field
                || report["time_unit_asserted"] != channel.time_unit
                || report["value_unit_asserted"] != channel.value_unit
                || report["observation_provenance_asserted"] != channel.provenance
                || report["transform_solver_to_observation"]
                    != json!({"time_scale":channel.time_scale,"time_offset":channel.time_offset,"value_scale":channel.value_scale,"value_offset":channel.value_offset})
                || report["observation_sha256"] != *identity
                || digest(&saved) != *identity
                || report["run_receipt_sha256"] != candidate_hash
            {
                return Err("holdout comparison identity mismatch".into());
            }
            records.push(json!({"directory":name,"field":channel.field,"observation_sha256":identity,"comparison_sha256":digest(&raw),"sample_count":report["result"]["sample_count"],"root_mean_square_error":report["result"]["root_mean_square_error"],"standardized_rmse":report["result"]["standardized_rmse"],"provenance_asserted":channel.provenance}));
        }
        let duplicate = self
            .hashes
            .iter()
            .enumerate()
            .any(|(i, h)| self.hashes[..i].contains(h));
        Ok(
            json!({"config_sha256":digest(&self.config_bytes),"channels":records,"duplicate_holdout_bytes":duplicate,"role_asserted":"validation","limitations":"byte inequality from calibration and inlet inputs does not establish independent patients, acquisitions or model selection; no clinical validation"}),
        )
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn rejects_reused_inlet_and_rechecks_completed_fit_inputs() {
        let tmp = tempfile::tempdir().unwrap();
        let root = tmp.path();
        let config = root.join("validation.json");
        let calibration = root.join("calibration.csv");
        let inlet = root.join("inlet.csv");
        let holdout = root.join("holdout.csv");
        fs::write(&config,serde_json::to_vec(&json!({"schema":"heart-image-fit-validation-v1","channels":[{"field":"a","time_scale":1.0,"time_offset":0.0,"value_scale":1.0,"value_offset":0.0,"time_unit":"s","value_unit":"units","provenance":"synthetic"}]})).unwrap()).unwrap();
        fs::write(&calibration, b"time,value\n0,1\n1,2\n").unwrap();
        fs::write(&inlet, b"time,value\n0,2\n1,3\n").unwrap();
        fs::write(&holdout, fs::read(&inlet).unwrap()).unwrap();
        let c = calibration.into_os_string();
        let i = inlet.into_os_string();
        let h = holdout.clone().into_os_string();
        assert!(Plan::preflight(&config, &[&h], &[&c], Some(&i)).is_err());
        fs::write(&holdout, b"time,value\n0.5,2.5\n").unwrap();
        let plan = Plan::preflight(&config, &[&h], &[&c], Some(&i)).unwrap();
        let fit_dir = root.join("fit");
        let candidate = fit_dir.join("candidate-000");
        fs::create_dir(&fit_dir).unwrap();
        let raw = serde_json::to_vec(&json!({"observations_sha256":digest(&fs::read(&holdout).unwrap()),"inlet_input_provenance":null})).unwrap();
        fs::write(fit_dir.join("fit.json"), &raw).unwrap();
        assert!(
            plan.run(root, &candidate, "candidate-receipt-hash", &digest(&raw))
                .is_err()
        );
        assert!(!root.join("validation").exists());
    }
}
