//! Verify saved image-to-mechanics identities. Hashes are not authentication.
use super::*;
use hemo_geom::volume::VolumeLimits;
use hemo_io::vtu::{VtuLimits, read_tetrahedral};
use std::ffi::OsString;

const HELP: &str = "Usage: hemo-sim image-case-report --segmentation DIR --mesh DIR --electrical DIR --dynamics DIR (--pressure-data CSV | --circulation-run DIR) --output NEW_DIRECTORY\nChecks saved research artifact identities; not clinical validation.";

fn json_file(path: &Path) -> Result<(Vec<u8>, Value)> {
    let bytes = bounded_file(path, MAX_INPUT)?;
    let value = serde_json::from_slice::<Unique>(&bytes)?.0;
    Ok((bytes, value))
}
fn verify(path: &Path, expected: &Value, limit: u64) -> Result<Vec<u8>> {
    let bytes = bounded_file(path, limit)?;
    if expected.as_str() != Some(digest(&bytes).as_str()) {
        return Err(format!("artifact identity mismatch: {}", path.display()).into());
    }
    Ok(bytes)
}

pub(super) fn run(args: &[OsString]) -> Result<()> {
    if args.len() == 1 && (args[0] == "--help" || args[0] == "-h") {
        println!("{HELP}");
        return Ok(());
    }
    let mut opts = HashMap::new();
    let mut iter = args.iter();
    while let Some(key) = iter.next() {
        let key = key.to_str().ok_or("invalid option")?;
        if opts
            .insert(key, iter.next().ok_or("missing option value")?)
            .is_some()
        {
            return Err("duplicate option".into());
        }
    }
    if opts.len() != 6
        || ![
            "--segmentation",
            "--mesh",
            "--electrical",
            "--dynamics",
            "--output",
        ]
        .iter()
        .all(|k| opts.contains_key(k))
        || (opts.contains_key("--pressure-data") == opts.contains_key("--circulation-run"))
    {
        return Err(HELP.into());
    }
    let seg = Path::new(opts["--segmentation"]);
    let mesh_dir = Path::new(opts["--mesh"]);
    let electric_dir = Path::new(opts["--electrical"]);
    let dynamic_dir = Path::new(opts["--dynamics"]);
    let seeded = seg.join("segmentation.json");
    let imported = seg.join("import.json");
    let seg_path = match (seeded.is_file(), imported.is_file()) {
        (true, false) => seeded,
        (false, true) => imported,
        _ => return Err("expected exactly one segmentation receipt".into()),
    };
    let (seg_bytes, seg_result) = json_file(&seg_path)?;
    let schema = seg_result["schema"]
        .as_str()
        .ok_or("missing segmentation schema")?;
    if !matches!(
        schema,
        "heart-seeded-segmentation-result-v1" | "heart-imported-labelmap-result-v1"
    ) || seg_result["mask"]["file"] != "mask.nrrd"
    {
        return Err("invalid segmentation receipt".into());
    }
    let mask = verify(
        &seg.join("mask.nrrd"),
        &seg_result["mask"]["sha256"],
        4 * 1024 * 1024,
    )?;
    if schema == "heart-seeded-segmentation-result-v1" {
        verify(
            &seg.join("config.json"),
            &seg_result["config_sha256"],
            MAX_INPUT,
        )?;
    }
    let source_digest = seg_result["input"]["content_set_sha256"]
        .as_str()
        .ok_or("missing source identity")?;
    if source_digest.len() != 64
        || !source_digest
            .bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
    {
        return Err("invalid source identity".into());
    }
    let (mesh_receipt_bytes, mesh_receipt) = json_file(&mesh_dir.join("mesh.json"))?;
    if mesh_receipt["schema"] != "heart-mask-tetrahedra-v1"
        || mesh_receipt["status"] != "completed"
        || mesh_receipt["segmentation_receipt_sha256"] != digest(&seg_bytes)
        || mesh_receipt["mask_sha256"] != digest(&mask)
        || mesh_receipt["source_content_set_sha256"] != seg_result["input"]["content_set_sha256"]
        || mesh_receipt["mask_dimensions"] != seg_result["mask"]["dimensions"]
    {
        return Err("segmentation and volume provenance mismatch".into());
    }
    let mesh_bytes = verify(
        &mesh_dir.join("mesh.vtu"),
        &mesh_receipt["mesh_sha256"],
        MAX_ARTIFACT,
    )?;
    let source = read_tetrahedral(
        &mesh_bytes,
        &[],
        VtuLimits {
            input_bytes: MAX_ARTIFACT as usize,
            vertices: 5_000,
            cells: 25_000,
            ..VtuLimits::default()
        },
        || false,
    )?;
    let mesh = source.into_si(
        1.0,
        VolumeLimits {
            maximum_vertices: 5_000,
            maximum_cells: 25_000,
            maximum_face_records: 100_000,
            ..VolumeLimits::default()
        },
        || false,
    )?;
    let nodes = mesh.mesh.vertices_m().len();
    let cells = mesh.mesh.cells().len();
    if mesh_receipt["vertices"].as_u64() != Some(nodes as u64)
        || mesh_receipt["tetrahedra"].as_u64() != Some(cells as u64)
    {
        return Err("volume dimensions mismatch".into());
    }
    let (electric_bytes, electric) = json_file(&electric_dir.join("run.json"))?;
    if electric["schema"] != "heart-br77-mesh-result-v1"
        || electric["status"] != "completed"
        || electric["mesh_sha256"] != digest(&mesh_bytes)
        || electric["nodes"].as_u64() != Some(nodes as u64)
        || electric["tetrahedra"].as_u64() != Some(cells as u64)
    {
        return Err("electrical input identity mismatch".into());
    }
    for (name, key, limit) in [
        ("config.json", "config_sha256", MAX_INPUT),
        ("trace.csv", "trace_sha256", MAX_OUTPUT),
        ("activation.csv", "activation_sha256", MAX_OUTPUT),
        ("activation.vtu", "activation_vtu_sha256", MAX_OUTPUT),
        ("stimulus.csv", "stimulus_sha256", MAX_OUTPUT),
    ] {
        verify(&electric_dir.join(name), &electric[key], limit)?;
    }
    let (_, electric_config) = json_file(&electric_dir.join("config.json"))?;
    if electric_config["mesh_scale_to_m"].as_f64() != Some(1.0) {
        return Err("image-derived mesh must be interpreted in metres".into());
    }
    let (dynamic_bytes, dynamic) = json_file(&dynamic_dir.join("run.json"))?;
    if dynamic["schema"] != "heart-electrical-dynamics-result-v1"
        || dynamic["status"] != "completed"
        || dynamic["mesh_sha256"] != digest(&mesh_bytes)
        || dynamic["electrical_run_sha256"] != digest(&electric_bytes)
        || dynamic["activation_sha256"] != electric["activation_sha256"]
        || dynamic["nodes"].as_u64() != Some(nodes as u64)
        || dynamic["tetrahedra"].as_u64() != Some(cells as u64)
    {
        return Err("mechanics input identity mismatch".into());
    }
    let (dynamic_config_bytes, dynamic_config) = json_file(&dynamic_dir.join("config.json"))?;
    if dynamic["config_sha256"] != digest(&dynamic_config_bytes) {
        return Err("mechanics configuration mismatch".into());
    }
    for (name, key) in [
        ("trace.csv", "trace_sha256"),
        ("diagnostics.csv", "diagnostics_sha256"),
        ("series.pvd", "series_sha256"),
    ] {
        verify(&dynamic_dir.join(name), &dynamic[key], MAX_OUTPUT)?;
    }
    let (mapping, reference, coefficient, pressure_summary) = if let Some(path) =
        opts.get("--pressure-data")
    {
        if !dynamic["circulation_traction"].is_null()
            || !dynamic_config["circulation_traction"].is_null()
        {
            return Err("conflicting circulation and measurement sources".into());
        }
        let pressure = bounded_file(Path::new(path), MAX_INPUT)?;
        let observations = observe::parse_data(&pressure)?;
        let reference = &dynamic["measurement_traction"];
        let mapping = &dynamic_config["measurement_traction"];
        if observations.len() < 2
            || reference["source_csv_sha256"] != digest(&pressure)
            || reference["source_samples"].as_u64() != Some(observations.len() as u64)
            || reference["source_standard_deviation_present"].as_bool()
                != Some(observations[0].stddev.is_some())
            || mapping["source_provenance_asserted"] != reference["source_provenance_asserted"]
            || mapping["source_provenance_asserted"].is_null()
        {
            return Err("pressure input identity mismatch".into());
        }
        let c = mapping["pressure_sigma_multiplier"].as_f64().unwrap_or(0.0);
        if !c.is_finite()
            || c.abs() > 3.0
            || reference["pressure_sigma_multiplier"].as_f64() != Some(c)
            || (c != 0.0 && observations.iter().any(|x| x.stddev.is_none()))
        {
            return Err("pressure scenario mismatch".into());
        }
        let summary = json!({"kind":"measurement", "source_sha256":digest(&pressure),"samples":observations.len(),"source_time_unit_asserted":reference["source_time_unit_asserted"],"source_pressure_unit_asserted":reference["source_pressure_unit_asserted"],"source_provenance_asserted":reference["source_provenance_asserted"],"standard_deviation_present":reference["source_standard_deviation_present"],"standard_deviation_range_source_units":reference["source_standard_deviation_range"]});
        (mapping, reference, json!(c), summary)
    } else {
        if !dynamic["measurement_traction"].is_null()
            || !dynamic_config["measurement_traction"].is_null()
        {
            return Err("conflicting circulation and measurement sources".into());
        }
        let source = compare::read_run(Path::new(opts["--circulation-run"]))?;
        let reference = &dynamic["circulation_traction"];
        let mapping = &dynamic_config["circulation_traction"];
        let field = mapping["field"]
            .as_str()
            .filter(|f| f.starts_with("pressure:"))
            .ok_or("invalid circulation field")?;
        if reference["source_receipt_sha256"] != source.receipt_hash
            || reference["source_case_sha256"] != source.receipt["case_sha256"]
            || reference["source_solver_sha256"] != source.receipt["solver_sha256"]
            || reference["source_csv_sha256"] != source.receipt["result"]["csv_sha256"]
            || reference["field"] != field
            || !source
                .plot
                .fields
                .iter()
                .any(|f| f.name == field && f.values.len() == source.plot.times.len())
        {
            return Err("circulation input identity mismatch".into());
        }
        let summary = json!({"kind":"svzerod-circulation", "source_receipt_sha256":source.receipt_hash,"source_case_sha256":source.receipt["case_sha256"],"source_solver_sha256":source.receipt["solver_sha256"],"source_sha256":source.receipt["result"]["csv_sha256"],"samples":source.plot.times.len(),"field":field,"source_time_unit_asserted":reference["source_time_unit_asserted"],"source_pressure_unit_asserted":reference["source_pressure_unit_asserted"],"source_provenance_asserted":source.receipt["provenance"]});
        (mapping, reference, Value::Null, summary)
    };
    for key in [
        "time_scale_s_per_unit",
        "time_offset_s",
        "pressure_scale_pa_per_unit",
        "pressure_offset_pa",
        "source_time_unit_asserted",
        "source_pressure_unit_asserted",
    ] {
        if mapping[key] != reference[key] || mapping[key].is_null() {
            return Err("pressure mapping differs from receipt".into());
        }
    }
    let directions_match = mapping["direction"]
        .as_array()
        .zip(reference["direction"].as_array())
        .is_some_and(|(a, b)| {
            a.len() == 3
                && b.len() == 3
                && a.iter()
                    .zip(b)
                    .all(|(x, y)| x.as_f64().is_some() && x.as_f64() == y.as_f64())
        });
    if !directions_match {
        return Err("pressure direction differs from receipt".into());
    }
    verify(
        &dynamic_dir.join("load_trace.csv"),
        &reference["load_trace_sha256"],
        MAX_OUTPUT,
    )?;
    let frames = dynamic["frames"]
        .as_array()
        .filter(|v| !v.is_empty() && v.len() <= 101)
        .ok_or("invalid frame manifest")?;
    let steps = dynamic_config["steps"]
        .as_u64()
        .filter(|&n| n > 0 && n <= 1000)
        .ok_or("invalid steps")?;
    let cadence = dynamic_config["save_every_steps"]
        .as_u64()
        .filter(|&n| n > 0 && n <= 1000)
        .ok_or("invalid cadence")?;
    let dt = dynamic_config["dt_s"]
        .as_f64()
        .filter(|v| v.is_finite() && *v > 0.0)
        .ok_or("invalid step time")?;
    if steps % cadence != 0
        || frames.len() != (steps / cadence + 1) as usize
        || dynamic["steps"].as_u64() != Some(steps)
    {
        return Err("frame count mismatch".into());
    }
    let electrical_end = electric["end_time_s"]
        .as_f64()
        .filter(|v| v.is_finite() && *v >= 0.0)
        .ok_or("invalid electrical end time")?;
    let final_time = dynamic["final_time_s"]
        .as_f64()
        .filter(|v| v.is_finite())
        .ok_or("invalid final time")?;
    let extrapolates = final_time > electrical_end + 1e-12;
    if dynamic["dt_s"].as_f64() != Some(dt)
        || (final_time - steps as f64 * dt).abs() > 1e-12
        || dynamic["electrical_end_time_s"].as_f64() != Some(electrical_end)
        || dynamic["extrapolates_beyond_electrical_run"].as_bool() != Some(extrapolates)
        || dynamic["assume_no_reactivation_after_electrical_run"]
            != dynamic_config["assume_no_reactivation_after_electrical_run"]
        || (extrapolates && dynamic["assume_no_reactivation_after_electrical_run"] != true)
    {
        return Err("inconsistent dynamics timing or activation assumption".into());
    }
    let mut total = 0u64;
    for (index, frame) in frames.iter().enumerate() {
        let filename = format!("frames/frame-{index:03}.vtu");
        let step = index as u64 * cadence;
        let time = frame["time_s"]
            .as_f64()
            .filter(|v| v.is_finite())
            .ok_or("invalid frame time")?;
        if frame["file"] != filename
            || frame["step"].as_u64() != Some(step)
            || (time - step as f64 * dt).abs() > 1e-12
        {
            return Err("frame identity or time mismatch".into());
        }
        let data = verify(&dynamic_dir.join(&filename), &frame["sha256"], MAX_ARTIFACT)?;
        total = total
            .checked_add(data.len() as u64)
            .ok_or("frame size overflow")?;
        if total > MAX_OUTPUT {
            return Err("frame size limit".into());
        }
    }
    let result = json!({"schema":"heart-image-case-report-v1","status":"linked","scope":"artifact identity and mesh admission checks only; research, not clinical validation","segmentation":{"receipt_sha256":digest(&seg_bytes),"schema":schema,"source_content_set_sha256":seg_result["input"]["content_set_sha256"],"mask_sha256":digest(&mask),"selected_voxels":seg_result["selected_voxels"]},"volume":{"receipt_sha256":digest(&mesh_receipt_bytes),"mesh_sha256":digest(&mesh_bytes),"nodes":nodes,"tetrahedra":cells,"stride":mesh_receipt["stride"],"block_volume_change_fraction":mesh_receipt["block_volume_change_fraction"],"bounds_min_lps_m":mesh_receipt["bounds_min_lps_m"],"bounds_max_lps_m":mesh_receipt["bounds_max_lps_m"]},"electrical":{"receipt_sha256":digest(&electric_bytes),"config_sha256":electric["config_sha256"],"activation_sha256":electric["activation_sha256"],"activated_nodes":electric["activated_nodes"],"end_time_s":electric["end_time_s"]},"mechanics":{"receipt_sha256":digest(&dynamic_bytes),"config_sha256":dynamic["config_sha256"],"frames":frames.len(),"final_time_s":dynamic["final_time_s"],"extrapolates_beyond_electrical_run":dynamic["extrapolates_beyond_electrical_run"],"assume_no_reactivation_after_electrical_run":dynamic["assume_no_reactivation_after_electrical_run"],"pressure_sigma_multiplier":coefficient},"pressure":pressure_summary,"limitations":"Source DICOM bytes and anatomical correctness are not verified here; hashes are not authentication; pressure units and registration are asserted; no probabilistic uncertainty or clinical validation"});
    let output = Path::new(opts["--output"]);
    private_dir(output)?;
    write_json(&output.join("image-case.json"), &result)?;
    println!(
        "Image case identities linked: {} (research only)",
        output.display()
    );
    Ok(())
}
