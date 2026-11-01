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

fn circuit(raw: &str) -> Result<Value> {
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
        if i >= 3 {
            return Err("extra native coupling state".into());
        }
        let values = line
            .split_whitespace()
            .map(str::parse::<f64>)
            .collect::<std::result::Result<Vec<_>, _>>()?;
        if values.len() != 5
            || values.iter().any(|v| !v.is_finite())
            || (values[0] - i as f64 * 0.01).abs() > 1e-12
        {
            return Err("invalid native coupling state or raw time label".into());
        }
        // Pinned svZeroD_interface.cpp writes the advanced last state before
        // incrementing svZeroDTime. Preserve its raw label and map to step end.
        let time = (i + 1) as f64 * 0.01;
        samples.push(json!({"step":i+1,"state_time_s":time,"native_reported_time_s":values[0],"source_flow_m3_s":values[1]*1e-6,"source_pressure_pa":values[2]*0.1,"lv_flow_m3_s":values[3]*1e-6,"lv_pressure_pa":values[4]*0.1}));
    }
    if samples.len() != 3 {
        return Err("missing native coupling states".into());
    }
    Ok(
        json!({"schema":"heart-lv-circuit-v1","samples":samples,"resistance_pa_s_m3":1e10,"time_mapping":"pinned native writer labels the advanced end-of-step state with the preceding step time; raw labels retained; state_time_s = native_reported_time_s + 0.01","units":"native pressure dyne/cm^2 multiplied by 0.1 to Pa; native flow cm^3/s multiplied by 1e-6 to m^3/s","scope":"printed circuit states from a three-step regression; not a full circulation model or independent physical validation"}),
    )
}

pub(super) fn write_circuit(output: &Path) -> Result<Value> {
    let raw = bounded_file(&output.join("case/1-procs/svZeroD_data"), MAX_INPUT)?;
    let mut data = circuit(std::str::from_utf8(&raw)?)?;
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
    fn preserves_raw_times_and_converts_advanced_circuit_states_to_si() {
        let raw = "4 flow:P_SOURCE:branch0_seg0 pressure:P_SOURCE:branch0_seg0 flow:branch0_seg0:LV_IN pressure:branch0_seg0:LV_IN\n0 9.99986 1e6 9.99986 14.3786\n0.01 19.9996 2e6 19.9996 37.3244\n0.02 29.9992 3e6 29.9992 79.9689\n";
        let d = circuit(raw).unwrap();
        assert_eq!(d["samples"][0]["state_time_s"], 0.01);
        assert_eq!(d["samples"][0]["native_reported_time_s"], 0.0);
        assert_eq!(d["samples"][0]["source_pressure_pa"], 100000.0);
        assert!((d["samples"][0]["lv_pressure_pa"].as_f64().unwrap() - 1.43786).abs() < 1e-14);
        assert!(circuit(&raw.replace("0.02 29", "0.03 29")).is_err());
        assert!(circuit(&raw.replace("29.9992", "NaN")).is_err());
        assert!(circuit(&raw.replace("4 flow:", "5 flow:")).is_err());
    }
}
