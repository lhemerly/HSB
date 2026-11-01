//! Convert recorded sections into one equivalent, explicitly scaled 1D vessel.
use super::*;
use std::ffi::OsString;

#[derive(serde::Deserialize)]
#[serde(deny_unknown_fields)]
struct Config {
    schema: String,
    length_case_units_per_m: f64,
    area_case_units_per_m2: f64,
    unit_assertion: String,
    provenance: String,
}

fn positive(v: f64) -> Result<f64> {
    if v.is_finite() && v > 0.0 {
        Ok(v)
    } else {
        Err("expected finite positive number".into())
    }
}

pub(super) fn run(args: &[OsString]) -> Result<()> {
    const HELP: &str = "Usage: hemo-sim prepare-1d --geometry GEOMETRY.json --template ONE_SEGMENT.in --config CONFIG.json --output NEW_DIRECTORY\nPrepares an equivalent single 1D vessel from recorded section measurements. Research only.";
    if args.len() == 1 && (args[0] == "--help" || args[0] == "-h") {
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
    if options.len() != 4
        || !["--geometry", "--template", "--config", "--output"]
            .iter()
            .all(|k| options.contains_key(k))
    {
        return Err(HELP.into());
    }
    let geometry = bounded_file(Path::new(options["--geometry"]), MAX_INPUT)?;
    let config = bounded_file(Path::new(options["--config"]), MAX_INPUT)?;
    let template = bounded_file(Path::new(options["--template"]), MAX_INPUT)?;
    let report = serde_json::from_slice::<Unique>(&geometry)?.0;
    if !matches!(
        report["schema"].as_str(),
        Some(
            "heart-vessel-preparation-v1"
                | "heart-vessel-preparation-v2"
                | "heart-vessel-preparation-v3"
        )
    ) {
        return Err("unsupported geometry report schema".into());
    }
    let cfg: Config = serde_json::from_value(serde_json::from_slice::<Unique>(&config)?.0)?;
    if cfg.schema != "heart-prepare-1d-v1" {
        return Err("unsupported configuration schema".into());
    }
    let length_factor = positive(cfg.length_case_units_per_m)?;
    let area_factor = positive(cfg.area_case_units_per_m2)?;
    for text in [&cfg.unit_assertion, &cfg.provenance] {
        if text.trim().is_empty() || text.len() > 256 || text.chars().any(char::is_control) {
            return Err("invalid provenance or unit assertion".into());
        }
    }
    let sections = report["sections"].as_array().ok_or("missing sections")?;
    if sections.is_empty() || sections.len() > 128 {
        return Err("section count limit".into());
    }
    let mut total_length = 0.0;
    let mut inverse_area_integral = 0.0;
    for section in sections {
        let length = positive(
            section["length_m"]
                .as_f64()
                .ok_or("missing section length")?,
        )?;
        let area = positive(section["area_m2"].as_f64().ok_or("missing section area")?)?;
        total_length += length;
        inverse_area_integral += length / (area * area);
    }
    let total_length = positive(total_length)?;
    let effective_area = positive((total_length / positive(inverse_area_integral)?).sqrt())?;
    let length = positive(total_length * length_factor)?;
    let area = positive(effective_area * area_factor)?;
    one_d::validate_case(&template)?;
    let input = std::str::from_utf8(&template)?;
    let mut segment = None;
    let mut node_ids = HashSet::new();
    for line in input.lines() {
        let words: Vec<_> = line
            .split('#')
            .next()
            .unwrap_or("")
            .split_whitespace()
            .collect();
        if words.is_empty() {
            continue;
        }
        match words[0] {
            "SEGMENT" => {
                if segment.is_some() || words.len() != 17 || words[5] == words[6] {
                    return Err(
                        "template must contain exactly one segment with two distinct nodes".into(),
                    );
                }
                segment = Some((
                    words[5].to_owned(),
                    words[6].to_owned(),
                    words[1].to_owned(),
                ));
            }
            "NODE" if words.len() != 5 || !node_ids.insert(words[1].to_owned()) => {
                return Err("invalid or duplicate template node".into());
            }
            "NODE" => (),
            "JOINT" | "JOINTINLET" | "JOINTOUTLET" => {
                return Err("template must not contain joints".into());
            }
            _ => (),
        }
    }
    let (start, end, name) = segment.ok_or("template has no segment")?;
    if node_ids.len() != 2 || !node_ids.contains(&start) || !node_ids.contains(&end) {
        return Err("template must contain only the segment's two nodes".into());
    }
    // Template comments can describe the old geometry and analytic solution.
    let mut case = String::from("# Generated from measured sections; see preparation.json.\n");
    for line in input.lines() {
        let body = line.split('#').next().unwrap_or("");
        let mut words: Vec<String> = body.split_whitespace().map(str::to_owned).collect();
        if words.first().is_some_and(|w| w == "SEGMENT") {
            words[3] = format!("{length:.17e}");
            words[7] = format!("{area:.17e}");
            words[8] = format!("{area:.17e}");
            case.push_str(&words.join(" "));
        } else if words.first().is_some_and(|w| w == "NODE") {
            let z = if words[1] == start { 0.0 } else { length };
            case.push_str(&format!("NODE {} 0 0 {z:.17e}", words[1]));
        } else {
            case.push_str(body);
        }
        case.push('\n');
    }
    if case.len() as u64 > MAX_INPUT {
        return Err("prepared case too large".into());
    }
    one_d::validate_case(case.as_bytes())?;
    let output = Path::new(options["--output"]);
    private_dir(output)?;
    private_file(&output.join("geometry.json"))?.write_all(&geometry)?;
    private_file(&output.join("config.json"))?.write_all(&config)?;
    private_file(&output.join("template.in"))?.write_all(&template)?;
    private_file(&output.join("case.in"))?.write_all(case.as_bytes())?;
    write_json(
        &output.join("preparation.json"),
        &json!({
            "schema":"heart-prepare-1d-result-v1", "scope":"single equivalent straight vessel; research only; not clinical validation",
            "geometry_sha256":digest(&geometry), "config_sha256":digest(&config), "template_sha256":digest(&template), "case_sha256":digest(case.as_bytes()),
            "segment":name, "section_count":sections.len(), "total_length_m":total_length, "equivalent_area_m2":effective_area,
            "formula":"sqrt(sum(length_m)/sum(length_m/area_m2^2))", "length_in_case_units":length, "area_in_case_units":area,
            "length_case_units_per_m":length_factor, "area_case_units_per_m2":area_factor, "unit_assertion":cfg.unit_assertion, "provenance":cfg.provenance,
            "geometry_assumption":"constant-area straight vessel; synthetic node coordinates; preserves the serial circular Poiseuille resistance only for a common viscosity", "boundary_conditions":"unchanged from template; not verified"
        }),
    )?;
    println!(
        "1D vessel prepared: {} (research use only)",
        output.display()
    );
    Ok(())
}
