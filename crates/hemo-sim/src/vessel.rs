//! Explicit section-based vessel approximation for an existing 0D case.
use super::*;
use hemo_geom::{
    HalfEdgeMesh, Point3, Vector3,
    cross_section::{SectionOptions, measure},
};
use hemo_io::{BufferMeshParser, GeometryUnits, Limits, MeshFormat, MeshParser, ParseOptions};
use std::ffi::OsString;

const HELP: &str = "Usage: hemo-sim prepare-vessel --surface SURFACE --config SETUP.json --case CASE.json --output NEW_DIRECTORY [--centerline FILE.vtp]\nFor VTP centerline imports, select the line, point interval, stride and scale explicitly in a v3 setup. Measures surface sections and replaces one BloodVessel R_poiseuille using a circular-tube approximation. Research use only.";

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct Setup {
    schema: String,
    surface_format: String,
    surface_scale_to_m: f64,
    plane_origin_m: Option<[f64; 3]>,
    plane_normal: Option<[f64; 3]>,
    section_tolerance_m: f64,
    vessel_length_m: Option<f64>,
    centerline_points_m: Option<Vec<[f64; 3]>>,
    maximum_segment_length_m: Option<f64>,
    centerline_line_index: Option<usize>,
    centerline_start_index: Option<usize>,
    centerline_end_index: Option<usize>,
    centerline_stride: Option<usize>,
    centerline_scale_to_m: Option<f64>,
    viscosity_pa_s: f64,
    resistance_case_units_per_si: f64,
    vessel_index: usize,
    area_relative_range: Option<f64>,
    anatomy_provenance: String,
    coordinate_frame: String,
    acquisition_phase: String,
    resistance_units: String,
}

fn validate_setup(s: &Setup) -> Result<MeshFormat> {
    match s.schema.as_str() {
        "heart-vessel-setup-v1" if s.plane_origin_m.is_some() && s.plane_normal.is_some() && s.vessel_length_m.is_some() && s.centerline_points_m.is_none() && s.maximum_segment_length_m.is_none() && s.centerline_line_index.is_none() && s.centerline_start_index.is_none() && s.centerline_end_index.is_none() && s.centerline_stride.is_none() && s.centerline_scale_to_m.is_none() => {},
        "heart-vessel-setup-v2" if s.plane_origin_m.is_none() && s.plane_normal.is_none() && s.vessel_length_m.is_none() && s.centerline_points_m.is_some() && s.maximum_segment_length_m.is_some() && s.centerline_line_index.is_none() && s.centerline_start_index.is_none() && s.centerline_end_index.is_none() && s.centerline_stride.is_none() && s.centerline_scale_to_m.is_none() => {},
        "heart-vessel-setup-v3" if s.plane_origin_m.is_none() && s.plane_normal.is_none() && s.vessel_length_m.is_none() && s.centerline_points_m.is_none() && s.maximum_segment_length_m.is_some() && s.centerline_line_index.is_some() && s.centerline_start_index.is_some() && s.centerline_end_index.is_some() && s.centerline_stride.is_some() && s.centerline_scale_to_m.is_some() => {},
        _ => return Err("setup must specify exactly one geometry mode: explicit plane (v1), point list (v2), or VTP line selection (v3)".into()),
    }
    let format = match s.surface_format.as_str() {
        "stl" => MeshFormat::Stl,
        "ply" => MeshFormat::Ply,
        "vtp" => MeshFormat::Vtp,
        _ => return Err("surface format must be stl, ply or vtp".into()),
    };
    for number in [
        s.surface_scale_to_m,
        s.viscosity_pa_s,
        s.resistance_case_units_per_si,
    ] {
        if !number.is_finite() || number <= 0.0 {
            return Err(
                "scale, length, viscosity and resistance conversion must be finite and positive"
                    .into(),
            );
        }
    }
    if s.vessel_length_m
        .is_some_and(|n| !n.is_finite() || n <= 0.0)
        || s.maximum_segment_length_m
            .is_some_and(|n| !n.is_finite() || n <= 0.0)
    {
        return Err("lengths must be finite and positive".into());
    }
    if s.centerline_scale_to_m
        .is_some_and(|n| !n.is_finite() || n <= 0.0)
        || s.centerline_stride == Some(0)
    {
        return Err("centerline scale and stride must be positive".into());
    }
    if s.area_relative_range
        .is_some_and(|v| !v.is_finite() || !(0.0..1.0).contains(&v))
    {
        return Err("area relative range must be finite and in [0,1)".into());
    }
    for value in [
        &s.anatomy_provenance,
        &s.coordinate_frame,
        &s.acquisition_phase,
        &s.resistance_units,
    ] {
        if value.trim().is_empty() || value.len() > 256 || value.chars().any(char::is_control) {
            return Err("invalid provenance or unit description".into());
        }
    }
    Ok(format)
}

fn target_pointer(source: &[u8], index: usize) -> Result<String> {
    let case = serde_json::from_slice::<Unique>(source)?.0;
    let vessel = case
        .get("vessels")
        .and_then(Value::as_array)
        .and_then(|v| v.get(index))
        .ok_or("vessel index not found")?;
    if vessel["zero_d_element_type"] != "BloodVessel"
        || !vessel["zero_d_element_values"]["R_poiseuille"].is_number()
    {
        return Err(
            "selected vessel must have an existing numeric BloodVessel R_poiseuille".into(),
        );
    }
    Ok(format!(
        "/vessels/{index}/zero_d_element_values/R_poiseuille"
    ))
}

fn resistance(
    area: f64,
    length: f64,
    viscosity: f64,
    case_units_per_si: f64,
) -> Result<(f64, f64)> {
    let si = 8.0 * std::f64::consts::PI * viscosity * length / (area * area);
    let case = si * case_units_per_si;
    if !si.is_finite() || si <= 0.0 || !case.is_finite() || case <= 0.0 {
        return Err("invalid or overflowing estimated resistance".into());
    }
    Ok((si, case))
}

struct Sample {
    length_m: f64,
    section: hemo_geom::cross_section::CrossSection,
}

pub fn list_centerlines(args: &[OsString]) -> Result<()> {
    if args.len() != 1 || args[0] == "--help" {
        println!(
            "Usage: hemo-sim list-centerlines FILE.vtp\nLists line indices and point counts; units and anatomy are not inferred."
        );
        return if args.len() == 1 {
            Ok(())
        } else {
            Err("expected one VTP file".into())
        };
    }
    let limits = Limits::default();
    let bytes = bounded_file(Path::new(&args[0]), limits.input_bytes as u64)?;
    let data = hemo_io::centerline::parse_vtp_lines(&bytes, limits)?;
    println!("SHA256 {}\nLINE  POINTS", digest(&bytes));
    for (i, line) in data.lines.iter().enumerate() {
        println!("{i:4}  {}", line.len());
    }
    Ok(())
}

fn import_centerline(
    setup: &Setup,
    bytes: &[u8],
    limits: Limits,
) -> Result<(Vec<[f64; 3]>, Value)> {
    let data = hemo_io::centerline::parse_vtp_lines(bytes, limits)?;
    let line_index = setup.centerline_line_index.ok_or("missing line index")?;
    let first = setup.centerline_start_index.ok_or("missing start index")?;
    let last = setup.centerline_end_index.ok_or("missing end index")?;
    let stride = setup.centerline_stride.ok_or("missing stride")?;
    let scale = setup
        .centerline_scale_to_m
        .ok_or("missing centerline scale")?;
    let line = data
        .lines
        .get(line_index)
        .ok_or("centerline line index not found")?;
    if stride == 0 || first >= last || last >= line.len() {
        return Err("invalid centerline point interval or stride".into());
    }
    let mut selected = Vec::new();
    for i in (first..=last).step_by(stride) {
        if selected.len() >= 129 {
            return Err("selected centerline exceeds 129 points".into());
        }
        selected.push(i);
    }
    if selected.last() != Some(&last) {
        if selected.len() >= 129 {
            return Err("selected centerline exceeds 129 points".into());
        }
        selected.push(last);
    }
    let points: Vec<[f64; 3]> = selected
        .iter()
        .map(|&i| data.points[line[i]].map(|x| x * scale))
        .collect();
    let metadata = json!({"sha256":digest(bytes),"format":"VTK PolyData line","line_index":line_index,"line_point_count":line.len(),"start_index":first,"end_index_inclusive":last,"stride":stride,"end_always_included":true,"selected_indices":selected,"scale_to_m":scale,"selected_points_m":points});
    Ok((points, metadata))
}

/// Reapply a saved VTP selection against its original setup and compare every
/// recorded selected index and coordinate. This does not validate anatomy.
pub(super) fn verify_centerline_selection(
    setup_bytes: &[u8],
    centerline_bytes: &[u8],
    recorded: &Value,
) -> Result<()> {
    let setup: Setup = serde_json::from_value(serde_json::from_slice::<Unique>(setup_bytes)?.0)?;
    validate_setup(&setup)?;
    if setup.schema != "heart-vessel-setup-v3" {
        return Err("centerline selection requires a v3 setup".into());
    }
    let (_, actual) = import_centerline(&setup, centerline_bytes, Limits::default())?;
    if &actual != recorded {
        return Err("centerline identity or selected path differs from vessel receipt".into());
    }
    Ok(())
}

fn sections(surface: &HalfEdgeMesh, setup: &Setup) -> Result<Vec<Sample>> {
    let options = SectionOptions {
        tolerance_m: setup.section_tolerance_m,
        ..SectionOptions::default()
    };
    if let (Some(origin), Some(normal), Some(length)) = (
        setup.plane_origin_m,
        setup.plane_normal,
        setup.vessel_length_m,
    ) {
        return Ok(vec![Sample {
            length_m: length,
            section: measure(
                surface,
                Point3::from(origin),
                Vector3::from(normal),
                options,
            )?,
        }]);
    }
    let points = setup
        .centerline_points_m
        .as_ref()
        .ok_or("missing centerline")?;
    let max_length = setup
        .maximum_segment_length_m
        .ok_or("missing maximum segment length")?;
    if !(2..=129).contains(&points.len())
        || points
            .iter()
            .flatten()
            .any(|x| !x.is_finite() || x.abs() > 1e6)
    {
        return Err("centerline must have 2 to 129 finite points within coordinate limits".into());
    }
    let mut samples = Vec::new();
    for pair in points.windows(2) {
        let from = Point3::from(pair[0]);
        let delta = Point3::from(pair[1]) - from;
        let length = delta.norm();
        if !length.is_finite() || length <= 1e-12 {
            return Err("centerline has a repeated or too-short edge".into());
        }
        let needed = (length / max_length).ceil();
        if !needed.is_finite() || needed > (128 - samples.len()) as f64 {
            return Err("centerline section limit (128) exceeded".into());
        }
        let count = (needed as usize).max(1);
        for i in 0..count {
            let origin = from + delta * ((i as f64 + 0.5) / count as f64);
            let section = measure(surface, origin, delta, options)
                .map_err(|e| format!("section {} rejected: {e}", samples.len()))?;
            samples.push(Sample {
                length_m: length / count as f64,
                section,
            });
        }
    }
    Ok(samples)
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
    let keys = ["--surface", "--config", "--case", "--output"];
    if !(options.len() == keys.len()
        || (options.len() == keys.len() + 1 && options.contains_key("--centerline")))
        || !keys.iter().all(|key| options.contains_key(key))
    {
        return Err(HELP.into());
    }
    let setup_bytes = bounded_file(Path::new(options["--config"]), MAX_INPUT)?;
    let mut setup: Setup =
        serde_json::from_value(serde_json::from_slice::<Unique>(&setup_bytes)?.0)?;
    let format = validate_setup(&setup)?;
    let limits = Limits::default();
    let centerline_source = if setup.schema == "heart-vessel-setup-v3" {
        let path = options
            .get("--centerline")
            .ok_or("v3 setup requires --centerline")?;
        let bytes = bounded_file(Path::new(path), limits.input_bytes as u64)?;
        let (points, metadata) = import_centerline(&setup, &bytes, limits)?;
        setup.centerline_points_m = Some(points);
        metadata
    } else {
        if options.contains_key("--centerline") {
            return Err("--centerline requires a v3 setup".into());
        }
        Value::Null
    };
    let source = bounded_file(Path::new(options["--case"]), MAX_INPUT)?;
    let pointer = target_pointer(&source, setup.vessel_index)?;
    let surface = bounded_file(Path::new(options["--surface"]), limits.input_bytes as u64)?;
    let parsed = BufferMeshParser.parse(
        format,
        &surface,
        ParseOptions {
            units: GeometryUnits::Metres,
            limits,
        },
    )?;
    let vertices = parsed
        .vertices()
        .iter()
        .map(|p| Point3::from(p.coords * setup.surface_scale_to_m))
        .collect();
    let surface_mesh = HalfEdgeMesh::new(parsed.with_vertices(vertices)?)?;
    let samples = sections(&surface_mesh, &setup)?;
    let mut r_si = 0.0;
    let mut total_length = 0.0;
    for sample in &samples {
        r_si += resistance(
            sample.section.area_m2,
            sample.length_m,
            setup.viscosity_pa_s,
            setup.resistance_case_units_per_si,
        )?
        .0;
        total_length += sample.length_m;
    }
    let r_case = r_si * setup.resistance_case_units_per_si;
    if !r_si.is_finite()
        || r_si <= 0.0
        || !r_case.is_finite()
        || r_case <= 0.0
        || !total_length.is_finite()
    {
        return Err("integrated resistance or length overflow".into());
    }
    let mut range_cases = None;
    let sensitivity = match setup.area_relative_range {
        None => Value::Null,
        Some(range) => {
            let (mut low_si, mut high_si) = (0.0, 0.0);
            for sample in &samples {
                low_si += resistance(
                    sample.section.area_m2 * (1.0 + range),
                    sample.length_m,
                    setup.viscosity_pa_s,
                    setup.resistance_case_units_per_si,
                )?
                .0;
                high_si += resistance(
                    sample.section.area_m2 * (1.0 - range),
                    sample.length_m,
                    setup.viscosity_pa_s,
                    setup.resistance_case_units_per_si,
                )?
                .0;
            }
            let low_case = low_si * setup.resistance_case_units_per_si;
            let high_case = high_si * setup.resistance_case_units_per_si;
            if !low_si.is_finite()
                || !high_si.is_finite()
                || !low_case.is_finite()
                || !high_case.is_finite()
                || low_case <= 0.0
                || high_case <= 0.0
            {
                return Err("area range resistance overflow".into());
            }
            let (low_bytes, _) = edit_case(&source, &[format!("{pointer}={low_case:.17e}")])?;
            let (high_bytes, _) = edit_case(&source, &[format!("{pointer}={high_case:.17e}")])?;
            let single_area = if setup.schema == "heart-vessel-setup-v1" {
                Some(samples[0].section.area_m2)
            } else {
                None
            };
            let result = json!({"area_relative_range_asserted":range,"area_min_m2":single_area.map(|a|a*(1.0-range)),"area_max_m2":single_area.map(|a|a*(1.0+range)),"resistance_min_si":low_si,"resistance_max_si":high_si,"resistance_min_case_units":low_case,"resistance_max_case_units":high_case,"low_resistance_case_sha256":digest(&low_bytes),"high_resistance_case_sha256":digest(&high_bytes),"interpretation":"same assumed relative area change at every section, not a confidence interval"});
            range_cases = Some((low_bytes, high_bytes));
            result
        }
    };
    let (case, changes) = edit_case(&source, &[format!("{pointer}={r_case:.17e}")])?;
    let section_data: Vec<Value> = samples.iter().map(|sample| {
        let s = &sample.section;
        json!({"origin_m":[s.origin_m.x,s.origin_m.y,s.origin_m.z],"unit_normal":[s.unit_normal.x,s.unit_normal.y,s.unit_normal.z],"length_m":sample.length_m,"area_m2":s.area_m2,"perimeter_m":s.perimeter_m,"equivalent_radius_m":s.equivalent_radius_m,"contour_count":s.contour_count,"selected_segments":s.selected_segments})
    }).collect();
    let single = if setup.schema == "heart-vessel-setup-v1" {
        Some(&samples[0].section)
    } else {
        None
    };
    let report = json!({
        "schema":if single.is_some() {"heart-vessel-preparation-v1"} else if setup.schema == "heart-vessel-setup-v3" {"heart-vessel-preparation-v3"} else {"heart-vessel-preparation-v2"}, "scope":"series of locally uniform equivalent circular tubes; research only; not patient or clinical validation",
        "surface_sha256":digest(&surface),"setup_sha256":digest(&setup_bytes),"source_case_sha256":digest(&source),"prepared_case_sha256":digest(&case),
        "source_assertions":{"anatomy_provenance":setup.anatomy_provenance,"coordinate_frame":setup.coordinate_frame,"acquisition_phase":setup.acquisition_phase,"resistance_units":setup.resistance_units},
        "surface_format":setup.surface_format,"surface_scale_to_m":setup.surface_scale_to_m,
        "centerline_source":centerline_source,
        "plane_origin_m":setup.plane_origin_m,"plane_unit_normal":single.map(|s|[s.unit_normal.x,s.unit_normal.y,s.unit_normal.z]),"section_tolerance_m":setup.section_tolerance_m,
        "section":single.map(|s|json!({"area_m2":s.area_m2,"perimeter_m":s.perimeter_m,"equivalent_radius_m":s.equivalent_radius_m,"contour_count":s.contour_count,"selected_segments":s.selected_segments})),
        "sections":section_data,
        "assumptions":{"vessel_length_m":total_length,"viscosity_pa_s":setup.viscosity_pa_s,"resistance_case_units_per_si":setup.resistance_case_units_per_si,"formula":"sum(8*pi*viscosity*segment_length/area^2)"},
        "resistance_si_pa_s_per_m3":r_si,"resistance_in_case_units":r_case,"changes":changes,"area_range_sensitivity":sensitivity
    });
    let directory = Path::new(options["--output"]);
    private_dir(directory)?;
    private_file(&directory.join("setup.json"))?.write_all(&setup_bytes)?;
    private_file(&directory.join("source-case.json"))?.write_all(&source)?;
    private_file(&directory.join("case.json"))?.write_all(&case)?;
    if let Some((low, high)) = range_cases {
        private_file(&directory.join("case-low-resistance.json"))?.write_all(&low)?;
        private_file(&directory.join("case-high-resistance.json"))?.write_all(&high)?;
    }
    write_json(&directory.join("geometry.json"), &report)?;
    println!(
        "Vessel case prepared: {} (research use only)",
        directory.display()
    );
    Ok(())
}
