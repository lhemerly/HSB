//! Bind a seeded segmentation and surface-derived vessel case to a fit.
use super::*;

pub(super) struct PreparedInput {
    pub case: Vec<u8>,
    geometry: Vec<u8>,
    setup: Vec<u8>,
    original: Vec<u8>,
    segmentation: Vec<u8>,
    segmentation_config: Vec<u8>,
    summary: Value,
    pub pointer: String,
}

fn check_hash(value: &Value, bytes: &[u8]) -> Result<()> {
    if value.as_str() != Some(digest(bytes).as_str()) {
        return Err("prepared workflow input hash mismatch".into());
    }
    Ok(())
}

pub(super) fn load(prepared: &Path, segmented: &Path) -> Result<PreparedInput> {
    let geometry = bounded_file(&prepared.join("geometry.json"), MAX_INPUT)?;
    let setup = bounded_file(&prepared.join("setup.json"), MAX_INPUT)?;
    let original = bounded_file(&prepared.join("source-case.json"), MAX_INPUT)?;
    let case = bounded_file(&prepared.join("case.json"), MAX_INPUT)?;
    let segmentation = bounded_file(&segmented.join("segmentation.json"), MAX_INPUT)?;
    let segmentation_config = bounded_file(&segmented.join("config.json"), MAX_INPUT)?;
    let surface = bounded_file(&segmented.join("surface.vtp"), MAX_ARTIFACT)?;
    let mask = bounded_file(&segmented.join("mask.nrrd"), MAX_ARTIFACT)?;
    let prep = serde_json::from_slice::<Unique>(&geometry)?.0;
    let seg = serde_json::from_slice::<Unique>(&segmentation)?.0;
    // Parse copied JSON too, rejecting duplicate keys before retaining it.
    let setup_value = serde_json::from_slice::<Unique>(&setup)?.0;
    let segment_value = serde_json::from_slice::<Unique>(&segmentation_config)?.0;
    if ![
        "heart-vessel-preparation-v1",
        "heart-vessel-preparation-v2",
        "heart-vessel-preparation-v3",
    ]
    .contains(&prep["schema"].as_str().unwrap_or(""))
        || seg["schema"] != "heart-seeded-segmentation-result-v1"
        || seg["surface"]["file"] != "surface.vtp"
        || seg["surface"]["units"] != "metres"
        || seg["mask"]["file"] != "mask.nrrd"
        || prep["surface_format"] != "vtp"
        || segment_value["schema"] != "heart-seeded-segmentation-v1"
        || !matches!(
            (prep["schema"].as_str(), setup_value["schema"].as_str()),
            (
                Some("heart-vessel-preparation-v1"),
                Some("heart-vessel-setup-v1")
            ) | (
                Some("heart-vessel-preparation-v2"),
                Some("heart-vessel-setup-v2")
            ) | (
                Some("heart-vessel-preparation-v3"),
                Some("heart-vessel-setup-v3")
            )
        )
    {
        return Err("unsupported segmentation or vessel preparation receipt".into());
    }
    check_hash(&seg["config_sha256"], &segmentation_config)?;
    check_hash(&seg["surface"]["sha256"], &surface)?;
    check_hash(&seg["mask"]["sha256"], &mask)?;
    check_hash(&prep["surface_sha256"], &surface)?;
    check_hash(&prep["setup_sha256"], &setup)?;
    check_hash(&prep["source_case_sha256"], &original)?;
    check_hash(&prep["prepared_case_sha256"], &case)?;
    let changes = prep["changes"]
        .as_array()
        .filter(|v| v.len() == 1)
        .ok_or("invalid vessel preparation changes")?;
    let pointer = changes[0]["pointer"]
        .as_str()
        .ok_or("missing vessel pointer")?
        .to_owned();
    let index = setup_value["vessel_index"]
        .as_u64()
        .ok_or("missing prepared vessel index")?;
    if pointer != format!("/vessels/{index}/zero_d_element_values/R_poiseuille") {
        return Err("prepared change does not target the selected vessel resistance".into());
    }
    let original_value = serde_json::from_slice::<Unique>(&original)?.0;
    if original_value.pointer(&format!("/vessels/{index}/zero_d_element_type"))
        != Some(&json!("BloodVessel"))
    {
        return Err("prepared vessel type is not BloodVessel".into());
    }
    let replacement = changes[0]["replacement"]
        .as_f64()
        .filter(|v| v.is_finite() && *v > 0.0)
        .ok_or("invalid prepared resistance")?;
    if prep["resistance_in_case_units"].as_f64() != Some(replacement) {
        return Err("prepared resistance does not match change".into());
    }
    let (replayed, replay_changes) = edit_case(&original, &[format!("{pointer}={replacement}")])?;
    if serde_json::to_value(replay_changes)? != prep["changes"]
        || serde_json::from_slice::<Unique>(&replayed)?.0
            != serde_json::from_slice::<Unique>(&case)?.0
    {
        return Err("prepared case does not match recorded change".into());
    }
    let source_digest = seg["input"]["content_set_sha256"]
        .as_str()
        .filter(|s| {
            s.len() == 64
                && s.bytes()
                    .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
        })
        .ok_or("invalid DICOM content-set digest")?;
    let summary = json!({"schema":"heart-prepared-fit-input-v1","segmentation_record_sha256":digest(&segmentation),"segmentation_config_sha256":digest(&segmentation_config),"dicom_content_set_sha256_asserted":source_digest,"surface_sha256":digest(&surface),"mask_sha256":digest(&mask),"vessel_preparation_record_sha256":digest(&geometry),"vessel_setup_sha256":digest(&setup),"vessel_source_case_sha256":digest(&original),"prepared_case_sha256":digest(&case),"geometry_parameter_pointer":pointer,"centerline_source_asserted":prep["centerline_source"],"limitations":"hash links and numeric case change checked; DICOM source, centerline source, segmentation correctness, geometry and clinical meaning not independently verified"});
    Ok(PreparedInput {
        case,
        geometry,
        setup,
        original,
        segmentation,
        segmentation_config,
        summary,
        pointer,
    })
}

impl PreparedInput {
    pub(super) fn persist(&self, output: &Path, varied: bool) -> Result<Value> {
        let directory = output.join("input-provenance");
        private_dir(&directory)?;
        for (name, bytes) in [
            ("segmentation.json", &self.segmentation),
            ("segmentation-config.json", &self.segmentation_config),
            ("vessel-geometry.json", &self.geometry),
            ("vessel-setup.json", &self.setup),
            ("vessel-source-case.json", &self.original),
        ] {
            private_file(&directory.join(name))?.write_all(bytes)?;
        }
        let mut result = self.summary.clone();
        result["fit_varies_geometry_parameter"] = json!(varied);
        Ok(result)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn checks_cross_file_links_and_case_replay() {
        let tmp = tempfile::tempdir().unwrap();
        let prep = tmp.path().join("prepared");
        let seg = tmp.path().join("segmented");
        fs::create_dir(&prep).unwrap();
        fs::create_dir(&seg).unwrap();
        let original=br#"{"simulation_parameters":{"number_of_cardiac_cycles":1,"number_of_time_pts_per_cardiac_cycle":3,"output_variable_based":true,"output_all_cycles":true},"vessels":[{"zero_d_element_type":"BloodVessel","zero_d_element_values":{"R_poiseuille":10.0}}]}"#;
        let (case, changes) = edit_case(
            original,
            &["/vessels/0/zero_d_element_values/R_poiseuille=12.5".to_string()],
        )
        .unwrap();
        let setup = b"{\"schema\":\"heart-vessel-setup-v2\",\"vessel_index\":0}";
        let seg_cfg = b"{\"schema\":\"heart-seeded-segmentation-v1\"}";
        let surface = b"synthetic surface";
        let mask = b"synthetic mask";
        let seg_report = json!({"schema":"heart-seeded-segmentation-result-v1","input":{"content_set_sha256":digest(b"DICOM")},"config_sha256":digest(seg_cfg),"surface":{"file":"surface.vtp","units":"metres","sha256":digest(surface)},"mask":{"file":"mask.nrrd","sha256":digest(mask)}});
        let prep_report = json!({"schema":"heart-vessel-preparation-v2","surface_format":"vtp","surface_sha256":digest(surface),"setup_sha256":digest(setup),"source_case_sha256":digest(original),"prepared_case_sha256":digest(&case),"changes":changes,"resistance_in_case_units":12.5,"centerline_source":null});
        for (p, bytes) in [
            (
                prep.join("geometry.json"),
                serde_json::to_vec(&prep_report).unwrap(),
            ),
            (prep.join("setup.json"), setup.to_vec()),
            (prep.join("source-case.json"), original.to_vec()),
            (prep.join("case.json"), case.clone()),
            (
                seg.join("segmentation.json"),
                serde_json::to_vec(&seg_report).unwrap(),
            ),
            (seg.join("config.json"), seg_cfg.to_vec()),
            (seg.join("surface.vtp"), surface.to_vec()),
            (seg.join("mask.nrrd"), mask.to_vec()),
        ] {
            fs::write(p, bytes).unwrap();
        }
        let loaded = load(&prep, &seg).unwrap();
        assert_eq!(loaded.case, case);
        assert_eq!(
            loaded.pointer,
            "/vessels/0/zero_d_element_values/R_poiseuille"
        );
        fs::write(seg.join("surface.vtp"), b"tampered").unwrap();
        assert!(load(&prep, &seg).is_err());
        fs::write(seg.join("surface.vtp"), surface).unwrap();
        fs::write(prep.join("case.json"), b"{}").unwrap();
        assert!(load(&prep, &seg).is_err());
        fs::write(prep.join("case.json"), case).unwrap();
        fs::write(seg.join("mask.nrrd"), b"tampered").unwrap();
        assert!(load(&prep, &seg).is_err());
    }
}
