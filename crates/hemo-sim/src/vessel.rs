//! Explicit single-section vessel approximation for an existing 0D case.
use super::*;
use hemo_geom::{
    HalfEdgeMesh, Point3, Vector3,
    cross_section::{SectionOptions, measure},
};
use hemo_io::{BufferMeshParser, GeometryUnits, Limits, MeshFormat, MeshParser, ParseOptions};
use std::ffi::OsString;

const HELP: &str = "Usage: hemo-sim prepare-vessel --surface SURFACE --config SETUP.json --case CASE.json --output NEW_DIRECTORY\nMeasures a caller-selected surface section and replaces one existing BloodVessel R_poiseuille using a circular-tube approximation. Explicit scale, geometry, viscosity, units and provenance are required in SETUP.json. Research use only.";

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct Setup {
    schema: String,
    surface_format: String,
    surface_scale_to_m: f64,
    plane_origin_m: [f64; 3],
    plane_normal: [f64; 3],
    section_tolerance_m: f64,
    vessel_length_m: f64,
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
    if s.schema != "heart-vessel-setup-v1" {
        return Err("unknown vessel setup schema".into());
    }
    let format = match s.surface_format.as_str() {
        "stl" => MeshFormat::Stl,
        "ply" => MeshFormat::Ply,
        "vtp" => MeshFormat::Vtp,
        _ => return Err("surface format must be stl, ply or vtp".into()),
    };
    for number in [
        s.surface_scale_to_m,
        s.vessel_length_m,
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
    if options.len() != keys.len() || !keys.iter().all(|key| options.contains_key(key)) {
        return Err(HELP.into());
    }
    let setup_bytes = bounded_file(Path::new(options["--config"]), MAX_INPUT)?;
    let setup: Setup = serde_json::from_value(serde_json::from_slice::<Unique>(&setup_bytes)?.0)?;
    let format = validate_setup(&setup)?;
    let source = bounded_file(Path::new(options["--case"]), MAX_INPUT)?;
    let pointer = target_pointer(&source, setup.vessel_index)?;
    let limits = Limits::default();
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
    let section = measure(
        &surface_mesh,
        Point3::from(setup.plane_origin_m),
        Vector3::from(setup.plane_normal),
        SectionOptions {
            tolerance_m: setup.section_tolerance_m,
            ..SectionOptions::default()
        },
    )?;
    let (r_si, r_case) = resistance(
        section.area_m2,
        setup.vessel_length_m,
        setup.viscosity_pa_s,
        setup.resistance_case_units_per_si,
    )?;
    let mut range_cases = None;
    let sensitivity = match setup.area_relative_range {
        None => Value::Null,
        Some(range) => {
            let lo_area = section.area_m2 * (1.0 - range);
            let hi_area = section.area_m2 * (1.0 + range);
            let (low_si, low_case) = resistance(
                hi_area,
                setup.vessel_length_m,
                setup.viscosity_pa_s,
                setup.resistance_case_units_per_si,
            )?;
            let (high_si, high_case) = resistance(
                lo_area,
                setup.vessel_length_m,
                setup.viscosity_pa_s,
                setup.resistance_case_units_per_si,
            )?;
            let (low_bytes, _) = edit_case(&source, &[format!("{pointer}={low_case:.17e}")])?;
            let (high_bytes, _) = edit_case(&source, &[format!("{pointer}={high_case:.17e}")])?;
            let result = json!({"area_relative_range_asserted":range,"area_min_m2":lo_area,"area_max_m2":hi_area,"resistance_min_si":low_si,"resistance_max_si":high_si,"resistance_min_case_units":low_case,"resistance_max_case_units":high_case,"low_resistance_case_sha256":digest(&low_bytes),"high_resistance_case_sha256":digest(&high_bytes),"interpretation":"one-at-a-time assumed area range, not a confidence interval"});
            range_cases = Some((low_bytes, high_bytes));
            result
        }
    };
    let (case, changes) = edit_case(&source, &[format!("{pointer}={r_case:.17e}")])?;
    let report = json!({
        "schema":"heart-vessel-preparation-v1", "scope":"single uniform equivalent circular tube; research only; not patient or clinical validation",
        "surface_sha256":digest(&surface),"setup_sha256":digest(&setup_bytes),"source_case_sha256":digest(&source),"prepared_case_sha256":digest(&case),
        "source_assertions":{"anatomy_provenance":setup.anatomy_provenance,"coordinate_frame":setup.coordinate_frame,"acquisition_phase":setup.acquisition_phase,"resistance_units":setup.resistance_units},
        "surface_format":setup.surface_format,"surface_scale_to_m":setup.surface_scale_to_m,
        "plane_origin_m":setup.plane_origin_m,"plane_unit_normal":[section.unit_normal.x,section.unit_normal.y,section.unit_normal.z],"section_tolerance_m":setup.section_tolerance_m,
        "section":{"area_m2":section.area_m2,"perimeter_m":section.perimeter_m,"equivalent_radius_m":section.equivalent_radius_m,"contour_count":section.contour_count,"selected_segments":section.selected_segments},
        "assumptions":{"vessel_length_m":setup.vessel_length_m,"viscosity_pa_s":setup.viscosity_pa_s,"resistance_case_units_per_si":setup.resistance_case_units_per_si,"formula":"8*pi*viscosity*length/area^2"},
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
