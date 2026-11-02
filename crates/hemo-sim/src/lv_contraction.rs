//! Adapt the published active-LV case without replacing its constitutive solver.
use super::*;
use std::ffi::OsString;

pub(super) const LOADING_REFERENCE: &[u8] =
    include_bytes!("../../../docs/evidence/active-lv-loading-reference.json");

#[derive(Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub(super) enum LoadingProfile {
    Upstream,
    PublishedOde,
}

#[derive(Clone, Copy, PartialEq, Eq, Serialize)]
#[serde(rename_all = "kebab-case")]
pub(super) enum Formulation {
    Displacement,
    Mixed,
}
impl Formulation {
    pub(super) fn manifest(self) -> &'static [u8] {
        match self {
            Self::Displacement => {
                include_bytes!("../../../docs/evidence/svmultiphysics-active-lv-reference.json")
            }
            Self::Mixed => include_bytes!(
                "../../../docs/evidence/svmultiphysics-active-lv-mixed-reference.json"
            ),
        }
    }
}

#[derive(Clone, Copy, Serialize)]
pub(super) struct Parameters {
    pub time_step_s: f64,
    pub active_scale: f64,
    pub pressure_scale: f64,
    pub loading_profile: LoadingProfile,
    pub formulation: Formulation,
}
impl Parameters {
    pub(super) fn parse(opts: &HashMap<&str, &OsString>) -> Result<Self> {
        let read = |key, default: f64| -> Result<f64> {
            Ok(opts
                .get(key)
                .map(|v| v.to_str().ok_or("invalid parameter"))
                .transpose()?
                .map(str::parse)
                .transpose()?
                .unwrap_or(default))
        };
        let p = Self {
            time_step_s: read("--time-step", 0.005)?,
            active_scale: read("--active-scale", 1.0)?,
            pressure_scale: read("--pressure-scale", 1.0)?,
            loading_profile: match opts.get("--loading-profile").map(|v| v.to_str()) {
                None | Some(Some("upstream")) => LoadingProfile::Upstream,
                Some(Some("published-ode")) => LoadingProfile::PublishedOde,
                _ => return Err("loading profile must be upstream or published-ode".into()),
            },
            formulation: match opts.get("--formulation").map(|v| v.to_str()) {
                None | Some(Some("displacement")) => Formulation::Displacement,
                Some(Some("mixed")) => Formulation::Mixed,
                _ => return Err("formulation must be displacement or mixed".into()),
            },
        };
        if ![0.005, 0.001].contains(&p.time_step_s)
            || !p.active_scale.is_finite()
            || !(0.0..=1.5).contains(&p.active_scale)
            || !p.pressure_scale.is_finite()
            || !(0.5..=1.5).contains(&p.pressure_scale)
        {
            return Err("contract-lv requires dt 0.005 or 0.001 s, active scale 0..1.5 and pressure scale 0.5..1.5".into());
        }
        Ok(p)
    }
    pub(super) fn steps(self) -> usize {
        (1.0 / self.time_step_s).round() as usize
    }
    pub(super) fn saved_steps(self) -> Vec<usize> {
        (1..=20).map(|i| i * self.steps() / 20).collect()
    }
    pub(super) fn process_limits_seconds(self) -> (u64, u64) {
        match (self.formulation, self.steps()) {
            (Formulation::Displacement, 200) => (1800, 2100),
            (Formulation::Displacement, _) => (5400, 5700),
            (Formulation::Mixed, 200) => (3600, 3900),
            (Formulation::Mixed, _) => (10800, 11100),
        }
    }
    pub(super) fn effective_inputs(
        self,
        inputs: &[(String, Vec<u8>)],
    ) -> Result<Vec<(String, Vec<u8>)>> {
        let mut result = inputs.to_vec();
        if self.loading_profile == LoadingProfile::PublishedOde {
            let reference: Value = serde_json::from_slice(LOADING_REFERENCE)?;
            for (name, bytes) in &mut result {
                let master: Option<&[u8]> = match name.as_str() {
                    "LV_stress.dat" => Some(include_bytes!(
                        "../../../examples/svmultiphysics-active-lv/published-loads/LV_stress.dat"
                    )),
                    "pressure.dat" => Some(include_bytes!(
                        "../../../examples/svmultiphysics-active-lv/published-loads/pressure.dat"
                    )),
                    _ => None,
                };
                if let Some(master) = master {
                    if reference["loads"][name.as_str()]["size"].as_u64()
                        != Some(master.len() as u64)
                        || reference["loads"][name.as_str()]["sha256"] != digest(master)
                    {
                        return Err("published loading master does not match its reference".into());
                    }
                    *bytes = master.to_vec();
                }
            }
        }
        for (name, bytes) in &mut result {
            if name == "solver.xml" {
                let text = std::str::from_utf8(bytes)?;
                let old = "<Number_of_time_steps> 1 </Number_of_time_steps>";
                let dt = "<Time_step_size> 1e-3 </Time_step_size>";
                if text.matches(old).count() != 1 || text.matches(dt).count() != 1 {
                    return Err("unknown active LV schedule".into());
                }
                *bytes = text
                    .replace(
                        old,
                        &format!(
                            "<Number_of_time_steps> {} </Number_of_time_steps>",
                            self.steps()
                        ),
                    )
                    .replace(
                        dt,
                        &format!("<Time_step_size> {} </Time_step_size>", self.time_step_s),
                    )
                    .into_bytes();
            } else if (name == "LV_stress.dat" && self.active_scale != 1.0)
                || (name == "pressure.dat" && self.pressure_scale != 1.0)
            {
                let scale = if name == "LV_stress.dat" {
                    self.active_scale
                } else {
                    self.pressure_scale
                };
                let text = std::str::from_utf8(bytes)?;
                let mut lines = text.lines();
                if lines.next() != Some("1001 512") {
                    return Err("unknown active LV waveform".into());
                }
                let mut output = String::from("1001 512\n");
                let mut count = 0;
                for line in lines {
                    let fields: Vec<_> = line.split_whitespace().collect();
                    if fields.len() != 2 {
                        return Err("invalid active LV waveform row".into());
                    }
                    let t: f64 = fields[0].parse()?;
                    let v: f64 = fields[1].parse()?;
                    if !v.is_finite() || (t - count as f64 * 0.001).abs() > 1e-12 {
                        return Err("invalid active LV waveform grid".into());
                    }
                    output.push_str(&format!("{} {:.17e}\n", fields[0], v * scale));
                    count += 1;
                }
                if count != 1001 {
                    return Err("incomplete active LV waveform".into());
                }
                *bytes = output.into_bytes();
            }
        }
        Ok(result)
    }
}

pub(super) fn table_value(case: &Path, name: &str, time: f64) -> Result<f64> {
    let raw = bounded_file(&case.join(name), 100_000)?;
    let text = std::str::from_utf8(&raw)?;
    let mut lines = text.lines();
    if lines.next() != Some("1001 512") {
        return Err("unexpected native waveform header".into());
    }
    let index = (time * 1000.0).round() as usize;
    let fields: Vec<_> = lines
        .nth(index)
        .ok_or("missing waveform time")?
        .split_whitespace()
        .collect();
    if fields.len() != 2 {
        return Err("invalid waveform value".into());
    }
    let t: f64 = fields[0].parse()?;
    let value: f64 = fields[1].parse()?;
    if (t - time).abs() > 1e-10 || !value.is_finite() {
        return Err("unmatched waveform time".into());
    }
    Ok(value)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn controls_reject_invalid_and_nonfinite_values() {
        for (key, value) in [
            ("--time-step", "0"),
            ("--time-step", "0.01"),
            ("--time-step", "NaN"),
            ("--active-scale", "-0.1"),
            ("--active-scale", "inf"),
            ("--pressure-scale", "0.49"),
            ("--pressure-scale", "1.51"),
            ("--loading-profile", "fit"),
            ("--formulation", "unknown"),
        ] {
            let value = OsString::from(value);
            assert!(Parameters::parse(&HashMap::from([(key, &value)])).is_err());
        }
        let fine = OsString::from("0.001");
        let p = Parameters::parse(&HashMap::from([("--time-step", &fine)])).unwrap();
        assert_eq!(p.steps(), 1000);
        assert_eq!(
            p.saved_steps(),
            (1..=20).map(|i| i * 50).collect::<Vec<_>>()
        );
    }

    #[test]
    fn published_loading_uses_verified_master_before_scaling() {
        let profile = OsString::from("published-ode");
        let scale = OsString::from("1.5");
        let p = Parameters::parse(&HashMap::from([
            ("--loading-profile", &profile),
            ("--active-scale", &scale),
            ("--pressure-scale", &scale),
        ]))
        .unwrap();
        let original = vec![
            (
                "LV_stress.dat".into(),
                include_bytes!("../../../examples/svmultiphysics-active-lv/input/LV_stress.dat")
                    .to_vec(),
            ),
            (
                "pressure.dat".into(),
                include_bytes!("../../../examples/svmultiphysics-active-lv/input/pressure.dat")
                    .to_vec(),
            ),
        ];
        let output = p.effective_inputs(&original).unwrap();
        let reference: Value = serde_json::from_slice(LOADING_REFERENCE).unwrap();
        for (name, bytes) in &output {
            let text = std::str::from_utf8(bytes).unwrap();
            assert_eq!(text.lines().count(), 1002);
            let values = reference["loads"][name.as_str()]["corrected_pa"]
                .as_array()
                .unwrap();
            for (index, (line, expected)) in text.lines().skip(1).zip(values).enumerate() {
                let fields: Vec<_> = line.split_whitespace().collect();
                assert!((fields[0].parse::<f64>().unwrap() - index as f64 * 0.001).abs() < 1e-12);
                assert!(
                    (fields[1].parse::<f64>().unwrap() - 1.5 * expected.as_f64().unwrap()).abs()
                        < 1e-6
                );
            }
        }
        assert_eq!(
            std::str::from_utf8(&output[0].1)
                .unwrap()
                .lines()
                .nth(161)
                .unwrap()
                .split_whitespace()
                .nth(1)
                .unwrap()
                .parse::<f64>()
                .unwrap(),
            0.0
        );
        assert_ne!(output[0].1, original[0].1);
        assert_eq!(
            original[0].1,
            include_bytes!("../../../examples/svmultiphysics-active-lv/input/LV_stress.dat")
        );
    }

    #[test]
    fn real_waveforms_preserve_default_bytes_and_scale_only_values() {
        let source = vec![
            (
                "solver.xml".into(),
                include_bytes!("../../../examples/svmultiphysics-active-lv/input/solver.xml")
                    .to_vec(),
            ),
            (
                "LV_stress.dat".into(),
                include_bytes!("../../../examples/svmultiphysics-active-lv/input/LV_stress.dat")
                    .to_vec(),
            ),
            (
                "pressure.dat".into(),
                include_bytes!("../../../examples/svmultiphysics-active-lv/input/pressure.dat")
                    .to_vec(),
            ),
        ];
        let default = Parameters {
            time_step_s: 0.005,
            active_scale: 1.0,
            pressure_scale: 1.0,
            loading_profile: LoadingProfile::Upstream,
            formulation: Formulation::Displacement,
        };
        let output = default.effective_inputs(&source).unwrap();
        assert_eq!(output[1..], source[1..]);
        let changed = Parameters {
            active_scale: 0.0,
            pressure_scale: 0.5,
            ..default
        }
        .effective_inputs(&source)
        .unwrap();
        for (index, scale) in [(1, 0.0), (2, 0.5)] {
            let old = std::str::from_utf8(&source[index].1).unwrap();
            let new = std::str::from_utf8(&changed[index].1).unwrap();
            assert_eq!(new.lines().count(), 1002);
            for (a, b) in old.lines().skip(1).zip(new.lines().skip(1)) {
                let a: Vec<_> = a.split_whitespace().collect();
                let b: Vec<_> = b.split_whitespace().collect();
                assert_eq!(a[0], b[0]);
                assert_eq!(
                    a[1].parse::<f64>().unwrap() * scale,
                    b[1].parse::<f64>().unwrap()
                );
            }
        }
        assert!(
            std::str::from_utf8(&output[0].1)
                .unwrap()
                .contains("<Number_of_time_steps> 200 </Number_of_time_steps>")
        );
        assert_eq!(
            source[1].1,
            include_bytes!("../../../examples/svmultiphysics-active-lv/input/LV_stress.dat")
        );
    }

    #[test]
    fn mixed_profile_binds_its_original_case_and_resource_limits() {
        let mixed = OsString::from("mixed");
        let p = Parameters::parse(&HashMap::from([("--formulation", &mixed)])).unwrap();
        assert_eq!(p.process_limits_seconds(), (3600, 3900));
        let manifest: Value = serde_json::from_slice(p.formulation.manifest()).unwrap();
        let xml =
            include_bytes!("../../../examples/svmultiphysics-active-lv/mixed-input/solver.xml");
        assert_eq!(manifest["equation_type"], "ustruct");
        assert_eq!(manifest["files"]["solver.xml"]["sha256"], digest(xml));
        let output = p
            .effective_inputs(&[("solver.xml".into(), xml.to_vec())])
            .unwrap();
        let text = std::str::from_utf8(&output[0].1).unwrap();
        assert!(text.contains("<Number_of_time_steps> 200 </Number_of_time_steps>"));
        assert!(text.contains("<Add_equation type=\"ustruct\""));
        let fine = Parameters {
            time_step_s: 0.001,
            ..p
        };
        assert_eq!(fine.process_limits_seconds(), (10800, 11100));
        let default = Parameters::parse(&HashMap::new()).unwrap();
        assert_eq!(default.process_limits_seconds(), (1800, 2100));
        assert_ne!(default.formulation.manifest(), p.formulation.manifest());
    }
}
