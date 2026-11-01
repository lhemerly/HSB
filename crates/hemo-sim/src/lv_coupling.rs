//! Fixed native LV / svZeroDSolver regression, including explicit unit/time mapping.
use super::*;
use std::ffi::OsString;

pub(super) struct Library {
    source: PathBuf,
    bytes: Vec<u8>,
    build_record: Option<Vec<u8>>,
}

impl Library {
    pub(super) fn read(opts: &HashMap<&str, &OsString>) -> Result<Self> {
        let source = Path::new(opts["--zero-d-library"]).canonicalize()?;
        let bytes = bounded_file(&source, MAX_OUTPUT)?;
        if bytes.is_empty() {
            return Err("empty svZeroDSolver library".into());
        }
        let build_record = opts
            .get("--zero-d-build-record")
            .map(|p| bounded_file(Path::new(p), MAX_INPUT))
            .transpose()?;
        if let Some(raw) = &build_record {
            let record = serde_json::from_slice::<Unique>(raw)?.0;
            if record["schema"] != "heart-svzerod-native-interface-build-v1"
                || record["status"] != "passed"
                || record["archive_sha256"]
                    != "0fc612fa7bbf299876dd79fa900490e03ddf40aa973b12d4e5acae88941a5330"
                || record["library_sha256"] != digest(&bytes)
            {
                return Err("0D build record does not match the pinned archive profile and supplied library".into());
            }
        }
        Ok(Self {
            source,
            bytes,
            build_record,
        })
    }

    pub(super) fn effective_inputs(
        &self,
        originals: &[(String, Vec<u8>)],
    ) -> Result<Vec<(String, Vec<u8>)>> {
        let old = "../../../../svZeroDSolver/build/src/interface/libsvzero_interface.dylib";
        let mut result = originals.to_vec();
        let xml = result
            .iter_mut()
            .find(|(name, _)| name == "solver.xml")
            .ok_or("missing original coupling XML")?;
        let text = std::str::from_utf8(&xml.1)?;
        if text.matches(old).count() != 1 {
            return Err("ambiguous upstream 0D library location".into());
        }
        xml.1 = text.replace(old, "./libsvzero_interface.so").into_bytes();
        result.push(("libsvzero_interface.so".into(), self.bytes.clone()));
        Ok(result)
    }

    pub(super) fn retain_record(&self, output: &Path) -> Result<Value> {
        if let Some(raw) = &self.build_record {
            private_file(&output.join("zero-d-build-record.json"))?.write_all(raw)?;
        }
        Ok(
            json!({"source_path_asserted":self.source,"file":"case/libsvzero_interface.so","bytes":self.bytes.len(),"sha256":digest(&self.bytes),"build_record_sha256":self.build_record.as_ref().map(|b|digest(b)),"identity_limits":"copied library and optional build record hashes are bound; not authenticated provenance or proof of all loaded libraries"}),
        )
    }

    pub(super) fn recheck(&self) -> Result<()> {
        if bounded_file(&self.source, MAX_OUTPUT)? != self.bytes {
            return Err("supplied 0D library changed during run".into());
        }
        Ok(())
    }
}

#[derive(Clone, Copy, Serialize)]
pub(super) struct FillingParameters {
    pub time_step_s: f64,
    pub source_pressure_pa: f64,
    pub resistance_pa_s_m3: f64,
}

impl FillingParameters {
    pub(super) fn parse(opts: &HashMap<&str, &OsString>) -> Result<Self> {
        let number = |key, default| -> Result<f64> {
            let value = match opts.get(key) {
                Some(s) => s.to_str().ok_or("non-UTF8 parameter")?.parse::<f64>()?,
                None => default,
            };
            if !f64::is_finite(value) {
                return Err("nonfinite filling parameter".into());
            }
            Ok(value)
        };
        let p = Self {
            time_step_s: number("--time-step", 0.01)?,
            source_pressure_pa: number("--source-pressure-pa", 1000.)?,
            resistance_pa_s_m3: number("--resistance-pa-s-m3", 2e7)?,
        };
        if ![0.01, 0.005, 0.0025].contains(&p.time_step_s)
            || !(500.0..=2000.0).contains(&p.source_pressure_pa)
            || !(1e7..=5e7).contains(&p.resistance_pa_s_m3)
        {
            return Err(
                "filling parameters exceed supported software bounds; see fill-lv --help".into(),
            );
        }
        Ok(p)
    }
    pub(super) fn steps(self) -> usize {
        (1.0 / self.time_step_s).round() as usize
    }
    pub(super) fn saved_steps(self) -> Vec<usize> {
        (1..=20).map(|i| i * self.steps() / 20).collect()
    }
    pub(super) fn effective_inputs(
        self,
        inputs: &[(String, Vec<u8>)],
    ) -> Result<Vec<(String, Vec<u8>)>> {
        let mut result = inputs.to_vec();
        let xml = result
            .iter_mut()
            .find(|(name, _)| name == "solver.xml")
            .ok_or("missing coupling XML")?;
        let mut text = std::str::from_utf8(&xml.1)?.to_owned();
        for (old, new) in [
            (
                "<Number_of_time_steps> 3 </Number_of_time_steps>".to_string(),
                format!(
                    "<Number_of_time_steps> {} </Number_of_time_steps>",
                    self.steps()
                ),
            ),
            (
                "<Time_step_size> 1e-2 </Time_step_size>".to_string(),
                format!("<Time_step_size> {} </Time_step_size>", self.time_step_s),
            ),
        ] {
            if text.matches(&old).count() != 1 {
                return Err("unexpected filling XML template".into());
            }
            text = text.replace(&old, &new);
        }
        xml.1 = text.into_bytes();
        let cfg = result
            .iter_mut()
            .find(|(name, _)| name == "svzerod_3Dcoupling.json")
            .ok_or("missing coupled circuit")?;
        let mut data = serde_json::from_slice::<Unique>(&cfg.1)?.0;
        data["boundary_conditions"][0]["bc_values"]["P"] = json!([
            0.,
            self.source_pressure_pa * 10.,
            self.source_pressure_pa * 10.
        ]);
        // Keep the one-second experiment inside the prescribed source interval.
        data["boundary_conditions"][0]["bc_values"]["t"] = json!([0., 0.1, 2.]);
        data["external_solver_coupling_blocks"][0]["values"]["t"] = json!([0., 2.]);
        data["vessels"][0]["zero_d_element_values"]["R_poiseuille"] =
            json!(self.resistance_pa_s_m3 / 1e5);
        cfg.1 = serde_json::to_vec_pretty(&data)?;
        cfg.1.push(b'\n');
        Ok(result)
    }
}

fn circuit(raw: &str, filling: Option<FillingParameters>) -> Result<Value> {
    let steps = filling.map(FillingParameters::steps).unwrap_or(3);
    let dt = filling.map(|p| p.time_step_s).unwrap_or(0.01);
    let mut lines = raw.lines();
    let header = lines.next().ok_or("missing native circuit header")?;
    if header.split_whitespace().collect::<Vec<_>>()
        != [
            "4",
            "flow:P_SOURCE:branch0_seg0",
            "pressure:P_SOURCE:branch0_seg0",
            "flow:branch0_seg0:LV_IN",
            "pressure:branch0_seg0:LV_IN",
        ]
    {
        return Err("native coupling circuit variable ordering differs".into());
    }
    let mut samples = Vec::new();
    for (i, line) in lines.enumerate() {
        if i >= steps {
            return Err("extra native coupling state".into());
        }
        let values = line
            .split_whitespace()
            .map(str::parse::<f64>)
            .collect::<std::result::Result<Vec<_>, _>>()?;
        if values.len() != 5
            || values.iter().any(|v| !v.is_finite())
            || (values[0] - i as f64 * dt).abs() > 1e-12
        {
            return Err("invalid native coupling state or raw time label".into());
        }
        // Pinned svZeroD_interface.cpp writes the advanced last state before
        // incrementing svZeroDTime. Preserve its raw label and map to step end.
        let time = (i + 1) as f64 * dt;
        samples.push(json!({"step":i+1,"state_time_s":time,"native_reported_time_s":values[0],"source_flow_m3_s":values[1]*1e-6,"source_pressure_pa":values[2]*0.1,"lv_flow_m3_s":values[3]*1e-6,"lv_pressure_pa":values[4]*0.1}));
    }
    if samples.len() != steps {
        return Err("missing native coupling states".into());
    }
    Ok(
        json!({"schema":"heart-lv-circuit-v1","samples":samples,"time_step_s":dt,"resistance_pa_s_m3":filling.map(|p|p.resistance_pa_s_m3).unwrap_or(1e10),"time_mapping":"pinned native writer labels the advanced end-of-step state with the preceding step time; raw labels retained; state_time_s = native_reported_time_s + time_step_s","units":"native pressure dyne/cm^2 multiplied by 0.1 to Pa; native flow cm^3/s multiplied by 1e-6 to m^3/s","scope":if filling.is_some(){"one-second finite-pressure passive filling experiment; no full cardiac cycle or medical validation"}else{"printed circuit states from a three-step regression; not a full circulation model or independent physical validation"}}),
    )
}

pub(super) fn write_circuit(output: &Path, filling: Option<FillingParameters>) -> Result<Value> {
    let raw = bounded_file(&output.join("case/1-procs/svZeroD_data"), MAX_INPUT)?;
    let mut data = circuit(std::str::from_utf8(&raw)?, filling)?;
    data["native_data_sha256"] = json!(digest(&raw));
    write_json(&output.join("circuit.json"), &data)?;
    let json_hash = digest(&bounded_file(&output.join("circuit.json"), MAX_INPUT)?);
    data["circuit_json_sha256"] = json!(json_hash);
    Ok(data)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn filling_forwards_si_controls_and_retains_original_inputs() {
        let base =
            Path::new(env!("CARGO_MANIFEST_DIR")).join("../../examples/svmultiphysics-lv-coupled");
        let originals = vec![
            (
                "solver.xml".into(),
                fs::read(base.join("solver.xml")).unwrap(),
            ),
            (
                "svzerod_3Dcoupling.json".into(),
                fs::read(base.join("svzerod_3Dcoupling.json")).unwrap(),
            ),
        ];
        let before = originals.clone();
        let parameters = FillingParameters {
            time_step_s: 0.005,
            source_pressure_pa: 500.,
            resistance_pa_s_m3: 4e7,
        };
        let effective = parameters.effective_inputs(&originals).unwrap();
        assert_eq!(originals, before);
        let xml = std::str::from_utf8(&effective[0].1).unwrap();
        assert!(xml.contains("<Number_of_time_steps> 200 </Number_of_time_steps>"));
        assert!(xml.contains("<Time_step_size> 0.005 </Time_step_size>"));
        assert!(xml.contains("<Krylov_space_dimension> 50 </Krylov_space_dimension>"));
        let cfg: Value = serde_json::from_slice(&effective[1].1).unwrap();
        assert_eq!(
            cfg["boundary_conditions"][0]["bc_values"]["P"],
            json!([0., 5000., 5000.])
        );
        assert_eq!(
            cfg["vessels"][0]["zero_d_element_values"]["R_poiseuille"],
            400.
        );
        assert_eq!(parameters.saved_steps().len(), 20);
        assert_eq!(parameters.saved_steps().last(), Some(&200));
        for (key, value) in [
            ("--time-step", "0.02"),
            ("--source-pressure-pa", "NaN"),
            ("--resistance-pa-s-m3", "0"),
        ] {
            let value = OsString::from(value);
            let opts = HashMap::from([(key, &value)]);
            assert!(FillingParameters::parse(&opts).is_err());
        }
    }
    #[test]
    fn preserves_raw_times_and_converts_advanced_circuit_states_to_si() {
        let raw = "4 flow:P_SOURCE:branch0_seg0 pressure:P_SOURCE:branch0_seg0 flow:branch0_seg0:LV_IN pressure:branch0_seg0:LV_IN\n0 9.99986 1e6 9.99986 14.3786\n0.01 19.9996 2e6 19.9996 37.3244\n0.02 29.9992 3e6 29.9992 79.9689\n";
        let d = circuit(raw, None).unwrap();
        assert_eq!(d["samples"][0]["state_time_s"], 0.01);
        assert_eq!(d["samples"][0]["native_reported_time_s"], 0.0);
        assert_eq!(d["samples"][0]["source_pressure_pa"], 100000.0);
        assert!((d["samples"][0]["lv_pressure_pa"].as_f64().unwrap() - 1.43786).abs() < 1e-14);
        assert!(circuit(&raw.replace("0.02 29", "0.03 29"), None).is_err());
        assert!(circuit(&raw.replace("29.9992", "NaN"), None).is_err());
        assert!(circuit(&raw.replace("4 flow:", "5 flow:"), None).is_err());
    }
}
