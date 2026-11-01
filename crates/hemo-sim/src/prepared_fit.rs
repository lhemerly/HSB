//! Bind a seeded segmentation or imported labelmap and vessel case to a fit.
use super::*;

pub(super) struct PreparedInput {
    pub case: Vec<u8>,
    geometry: Vec<u8>,
    setup: Vec<u8>,
    original: Vec<u8>,
    segmentation: Vec<u8>,
    segmentation_config: Option<Vec<u8>>,
    record_name: &'static str,
    summary: Value,
    pub pointer: String,
}

fn check_hash(value: &Value, bytes: &[u8]) -> Result<()> {
    if value.as_str() != Some(digest(bytes).as_str()) {
        return Err("prepared workflow input hash mismatch".into());
    }
    Ok(())
}

fn stream_hash(path: &Path, limit: u64) -> Result<String> {
    let mut file = File::open(path)?;
    if !file.metadata()?.is_file() {
        return Err("labelmap must be a regular file".into());
    }
    let mut hasher = Sha256::new();
    let mut buffer = [0u8; 65_536];
    let mut count = 0u64;
    loop {
        let n = file.read(&mut buffer)?;
        if n == 0 {
            break;
        }
        count = count
            .checked_add(n as u64)
            .ok_or("labelmap size overflow")?;
        if count > limit {
            return Err("labelmap input size limit".into());
        }
        hasher.update(&buffer[..n]);
    }
    if count == 0 {
        return Err("empty labelmap".into());
    }
    Ok(format!("{:x}", hasher.finalize()))
}

pub(super) fn load(
    prepared: &Path,
    segmented: &Path,
    labelmap: Option<&Path>,
    centerline: Option<&Path>,
) -> Result<PreparedInput> {
    let geometry = bounded_file(&prepared.join("geometry.json"), MAX_INPUT)?;
    let setup = bounded_file(&prepared.join("setup.json"), MAX_INPUT)?;
    let original = bounded_file(&prepared.join("source-case.json"), MAX_INPUT)?;
    let case = bounded_file(&prepared.join("case.json"), MAX_INPUT)?;
    let seeded = segmented.join("segmentation.json").try_exists()?;
    let imported = segmented.join("import.json").try_exists()?;
    if seeded == imported {
        return Err("segmentation directory must contain exactly one supported receipt".into());
    }
    let record_name = if seeded {
        "segmentation.json"
    } else {
        "import.json"
    };
    let segmentation = bounded_file(&segmented.join(record_name), MAX_INPUT)?;
    let segmentation_config = if seeded {
        Some(bounded_file(&segmented.join("config.json"), MAX_INPUT)?)
    } else {
        None
    };
    let surface = bounded_file(&segmented.join("surface.vtp"), MAX_ARTIFACT)?;
    let mask = bounded_file(&segmented.join("mask.nrrd"), MAX_ARTIFACT)?;
    let prep = serde_json::from_slice::<Unique>(&geometry)?.0;
    let seg = serde_json::from_slice::<Unique>(&segmentation)?.0;
    // Parse copied JSON too, rejecting duplicate keys before retaining it.
    let setup_value = serde_json::from_slice::<Unique>(&setup)?.0;
    let segment_value = segmentation_config
        .as_ref()
        .map(|bytes| serde_json::from_slice::<Unique>(bytes).map(|x| x.0))
        .transpose()?;
    if ![
        "heart-vessel-preparation-v1",
        "heart-vessel-preparation-v2",
        "heart-vessel-preparation-v3",
    ]
    .contains(&prep["schema"].as_str().unwrap_or(""))
        || (seeded && seg["schema"] != "heart-seeded-segmentation-result-v1")
        || (imported && seg["schema"] != "heart-imported-labelmap-result-v1")
        || seg["surface"]["file"] != "surface.vtp"
        || seg["surface"]["units"] != "metres"
        || seg["mask"]["file"] != "mask.nrrd"
        || prep["surface_format"] != "vtp"
        || (seeded
            && segment_value.as_ref().map(|v| &v["schema"])
                != Some(&json!("heart-seeded-segmentation-v1")))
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
    if let Some(config) = &segmentation_config {
        if labelmap.is_some() {
            return Err("--labelmap is only valid for imported labelmaps".into());
        }
        check_hash(&seg["config_sha256"], config)?;
    }
    let labelmap_hash = if imported {
        let path = labelmap.ok_or("imported segmentation requires the original --labelmap")?;
        let actual = stream_hash(path, hemo_io::Limits::default().input_bytes as u64)?;
        if seg["labelmap_sha256"].as_str() != Some(actual.as_str())
            || seg["label"]
                .as_u64()
                .is_none_or(|v| v == 0 || v > u32::MAX as u64)
        {
            return Err("labelmap identity or selected label mismatch".into());
        }
        Some(actual)
    } else {
        None
    };
    check_hash(&seg["surface"]["sha256"], &surface)?;
    check_hash(&seg["mask"]["sha256"], &mask)?;
    check_hash(&prep["surface_sha256"], &surface)?;
    check_hash(&prep["setup_sha256"], &setup)?;
    check_hash(&prep["source_case_sha256"], &original)?;
    check_hash(&prep["prepared_case_sha256"], &case)?;
    let centerline_hash = if prep["schema"] == "heart-vessel-preparation-v3" {
        let path = centerline.ok_or("v3 vessel preparation requires the original --centerline")?;
        let bytes = bounded_file(path, hemo_io::Limits::default().input_bytes as u64)?;
        vessel::verify_centerline_selection(&setup, &bytes, &prep["centerline_source"])?;
        Some(digest(&bytes))
    } else {
        if centerline.is_some() || !prep["centerline_source"].is_null() {
            return Err("--centerline is only valid for v3 vessel preparation".into());
        }
        None
    };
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
    let mut summary = json!({"schema":"heart-prepared-fit-input-v1","segmentation_record_sha256":digest(&segmentation),"segmentation_config_sha256":segmentation_config.as_ref().map(|v|digest(v)),"dicom_content_set_sha256_asserted":source_digest,"surface_sha256":digest(&surface),"mask_sha256":digest(&mask),"vessel_preparation_record_sha256":digest(&geometry),"vessel_setup_sha256":digest(&setup),"vessel_source_case_sha256":digest(&original),"prepared_case_sha256":digest(&case),"geometry_parameter_pointer":pointer,"centerline_source_asserted":prep["centerline_source"],"limitations":"hash links and numeric case change checked; DICOM source, segmentation correctness, geometry and clinical meaning not independently verified"});
    summary["centerline_sha256_verified"] = json!(centerline_hash);
    summary["centerline_selection_replayed"] = json!(centerline_hash.is_some());
    if imported {
        summary["segmentation_record_kind"] = json!("imported-labelmap");
        summary["labelmap_sha256"] = json!(labelmap_hash);
        summary["selected_label_asserted"] = seg["label"].clone();
        summary["limitations"] = json!(
            "labelmap and output hash links and numeric case change checked; DICOM source, labelmap-to-image registration, segmentation correctness, geometry and clinical meaning not independently verified"
        );
    }
    Ok(PreparedInput {
        case,
        geometry,
        setup,
        original,
        segmentation,
        segmentation_config,
        record_name,
        summary,
        pointer,
    })
}

impl PreparedInput {
    pub(super) fn persist(&self, output: &Path, varied: bool) -> Result<Value> {
        let directory = output.join("input-provenance");
        private_dir(&directory)?;
        for (name, bytes) in [
            (self.record_name, &self.segmentation),
            ("vessel-geometry.json", &self.geometry),
            ("vessel-setup.json", &self.setup),
            ("vessel-source-case.json", &self.original),
        ] {
            private_file(&directory.join(name))?.write_all(bytes)?;
        }
        if let Some(config) = &self.segmentation_config {
            private_file(&directory.join("segmentation-config.json"))?.write_all(config)?;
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
        let loaded = load(&prep, &seg, None, None).unwrap();
        assert_eq!(loaded.case, case);
        assert_eq!(
            loaded.pointer,
            "/vessels/0/zero_d_element_values/R_poiseuille"
        );
        fs::write(seg.join("surface.vtp"), b"tampered").unwrap();
        assert!(load(&prep, &seg, None, None).is_err());
        fs::write(seg.join("surface.vtp"), surface).unwrap();
        fs::write(prep.join("case.json"), b"{}").unwrap();
        assert!(load(&prep, &seg, None, None).is_err());
        fs::write(prep.join("case.json"), case).unwrap();
        fs::write(seg.join("mask.nrrd"), b"tampered").unwrap();
        assert!(load(&prep, &seg, None, None).is_err());
        fs::write(seg.join("mask.nrrd"), mask).unwrap();
        fs::remove_file(seg.join("segmentation.json")).unwrap();
        let labelmap = tmp.path().join("original.nrrd");
        fs::write(&labelmap, b"external synthetic labelmap").unwrap();
        let imported = json!({"schema":"heart-imported-labelmap-result-v1","input":{"content_set_sha256":digest(b"DICOM")},"labelmap_sha256":digest(b"external synthetic labelmap"),"label":2,"surface":{"file":"surface.vtp","units":"metres","sha256":digest(surface)},"mask":{"file":"mask.nrrd","sha256":digest(mask)}});
        fs::write(
            seg.join("import.json"),
            serde_json::to_vec(&imported).unwrap(),
        )
        .unwrap();
        assert!(load(&prep, &seg, None, None).is_err());
        let imported_input = load(&prep, &seg, Some(&labelmap), None).unwrap();
        let out = tmp.path().join("output");
        fs::create_dir(&out).unwrap();
        let summary = imported_input.persist(&out, false).unwrap();
        assert_eq!(
            summary["labelmap_sha256"],
            digest(b"external synthetic labelmap")
        );
        assert_eq!(summary["selected_label_asserted"], 2);
        assert!(out.join("input-provenance/import.json").exists());
        assert!(
            !out.join("input-provenance/segmentation-config.json")
                .exists()
        );
        assert!(stream_hash(&labelmap, 3).is_err());
        fs::write(&labelmap, b"tampered").unwrap();
        assert!(load(&prep, &seg, Some(&labelmap), None).is_err());
        fs::write(&labelmap, b"external synthetic labelmap").unwrap();
        let line_path = tmp.path().join("centerline.vtp");
        let line = include_bytes!("../../../examples/svzerod/synthetic-centerline.vtp");
        fs::write(&line_path, line).unwrap();
        assert!(load(&prep, &seg, Some(&labelmap), Some(&line_path)).is_err());
        let mut v3: Value = serde_json::from_slice(include_bytes!(
            "../../../examples/svzerod/synthetic-vtp-vessel-setup.json"
        ))
        .unwrap();
        v3["surface_format"] = json!("vtp");
        let v3_bytes = serde_json::to_vec(&v3).unwrap();
        fs::write(prep.join("setup.json"), &v3_bytes).unwrap();
        let mut v3_report = prep_report.clone();
        v3_report["schema"] = json!("heart-vessel-preparation-v3");
        v3_report["setup_sha256"] = json!(digest(&v3_bytes));
        v3_report["centerline_source"] = json!({
            "sha256":digest(line),"format":"VTK PolyData line", "line_index":0,
            "line_point_count":5,"start_index":0,"end_index_inclusive":4,
            "stride":1,"end_always_included":true,"selected_indices":[0,1,2,3,4],
            "scale_to_m":0.001,
            "selected_points_m":[[0.0,0.0,0.0],[0.0,0.0,10.0_f64*0.001],[0.0,0.0,20.0_f64*0.001],[0.0,0.0,30.0_f64*0.001],[0.0,0.0,40.0_f64*0.001]]
        });
        fs::write(
            prep.join("geometry.json"),
            serde_json::to_vec(&v3_report).unwrap(),
        )
        .unwrap();
        assert!(load(&prep, &seg, Some(&labelmap), None).is_err());
        let checked = load(&prep, &seg, Some(&labelmap), Some(&line_path)).unwrap();
        let out_v3 = tmp.path().join("out-v3");
        fs::create_dir(&out_v3).unwrap();
        let result = checked.persist(&out_v3, false).unwrap();
        assert_eq!(result["centerline_sha256_verified"], digest(line));
        assert_eq!(result["centerline_selection_replayed"], true);
        let mut modified = line.to_vec();
        modified.push(b' ');
        fs::write(&line_path, modified).unwrap();
        assert!(load(&prep, &seg, Some(&labelmap), Some(&line_path)).is_err());
        fs::write(&line_path, line).unwrap();
        v3_report["centerline_source"]["selected_indices"] = json!([0, 4]);
        fs::write(
            prep.join("geometry.json"),
            serde_json::to_vec(&v3_report).unwrap(),
        )
        .unwrap();
        assert!(load(&prep, &seg, Some(&labelmap), Some(&line_path)).is_err());
        fs::write(seg.join("segmentation.json"), b"{}").unwrap();
        assert!(load(&prep, &seg, Some(&labelmap), None).is_err());
    }
}
