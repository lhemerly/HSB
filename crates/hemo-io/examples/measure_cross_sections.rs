//! Local research harness; section locations and anatomy are not dataset records.
use hemo_geom::{
    HalfEdgeMesh, Point3, Vector3,
    cross_section::{SectionOptions, measure},
};
use hemo_io::{BufferMeshParser, GeometryUnits, Limits, MeshFormat, MeshParser, ParseOptions};
use serde_json::json;
use std::error::Error;

fn main() -> Result<(), Box<dyn Error>> {
    let args = std::env::args().skip(1).collect::<Vec<_>>();
    if args.len() != 4 {
        return Err(
            "usage: measure_cross_sections surface.vtp scale_to_m planes.txt output.json".into(),
        );
    }
    let scale: f64 = args[1].parse()?;
    if !scale.is_finite() || scale <= 0. {
        return Err("invalid scale".into());
    }
    let bytes = std::fs::read(&args[0])?;
    let parsed = BufferMeshParser.parse(
        MeshFormat::Vtp,
        &bytes,
        ParseOptions {
            units: GeometryUnits::Metres,
            limits: Limits::default(),
        },
    )?;
    let surface = HalfEdgeMesh::new(
        parsed.with_vertices(
            parsed
                .vertices()
                .iter()
                .map(|p| Point3::from(p.coords * scale))
                .collect(),
        )?,
    )?;
    let planes = std::fs::read_to_string(&args[2])?;
    let mut results = Vec::new();
    for line in planes.lines().filter(|s| !s.trim().is_empty()) {
        if results.len() >= 128 {
            return Err("too many planes".into());
        }
        let values = line
            .split_whitespace()
            .map(str::parse::<f64>)
            .collect::<std::result::Result<Vec<_>, _>>()?;
        if values.len() != 6 {
            return Err("plane requires point and normal".into());
        }
        let origin = Point3::new(values[0], values[1], values[2]);
        let normal = Vector3::new(values[3], values[4], values[5]);
        let result = match measure(&surface, origin, normal, SectionOptions::default()) {
            Ok(x) => json!({"status":"ok","area_m2":x.area_m2,"perimeter_m":x.perimeter_m,
                "equivalent_radius_m":x.equivalent_radius_m,"nearest_boundary_m":x.nearest_boundary_m,
                "segments":x.selected_segments,"contours":x.contour_count}),
            Err(e) => json!({"status":"rejected","error":e.to_string()}),
        };
        results.push(result);
    }
    if results.is_empty() {
        return Err("no planes".into());
    }
    std::fs::write(
        &args[3],
        serde_json::to_vec_pretty(&json!({"results":results}))?,
    )?;
    Ok(())
}
