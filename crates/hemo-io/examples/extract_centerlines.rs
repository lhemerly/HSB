//! Local-file validation harness. File IO lives in this example, not the parser
//! or geometry library. JSON output is transient anatomy, not a dataset record.
use hemo_geom::{HalfEdgeMesh, Point3, extraction::*};
use hemo_io::{BufferMeshParser, GeometryUnits, Limits, MeshFormat, MeshParser, ParseOptions};
use serde_json::json;
use std::{error::Error, time::Instant};

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<_> = std::env::args().skip(1).collect();
    if ![2, 4, 5].contains(&args.len()) {
        return Err("usage: extract_centerlines input.vtp scale_to_metres [inlet_boundary output.json [cap_tolerance_m]]".into());
    }
    let scale: f64 = args[1].parse()?;
    if !scale.is_finite() || scale <= 0.0 {
        return Err("invalid coordinate scale".into());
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
    let ports: Vec<_> = surface
        .boundary_loops()
        .iter()
        .enumerate()
        .map(|(id, ring)| {
            let center = ring
                .iter()
                .map(|&i| surface.mesh().vertices()[i as usize].coords)
                .sum::<hemo_geom::Vector3<f64>>()
                / ring.len() as f64;
            json!({"id":id,"vertices":ring.len(),"mean_position_m":[center.x,center.y,center.z]})
        })
        .collect();
    if args.len() == 2 {
        println!(
            "{}",
            serde_json::to_string_pretty(
                &json!({"vertices":surface.mesh().vertices().len(),"triangles":surface.mesh().triangles().len(),"ports":ports})
            )?
        );
        return Ok(());
    }
    let source: usize = args[2].parse()?;
    let request = CenterlineRequest::from_inlet_boundary(&surface, source)?;
    let mut options = CenterlineOptions::default();
    if args.len() == 5 {
        options.caps.tolerance_m = args[4].parse()?;
    }
    let started = Instant::now();
    let result = VoronoiCenterlines.extract(&surface, &request, options)?;
    let elapsed_seconds = started.elapsed().as_secs_f64();
    let report = json!({
        "coordinate_scale_to_metres":scale, "cap_tolerance_m":options.caps.tolerance_m,
        "elapsed_seconds":elapsed_seconds,"source_boundary":source,"ports":ports,
        "stats":result.stats,"terminals":result.terminals,"graph":result.graph,
        "provenance":"Local surface extraction; this is not an independently validated clinical model or a public dataset record"
    });
    std::fs::write(&args[3], serde_json::to_vec_pretty(&report)?)?;
    println!(
        "{}",
        json!({"elapsed_seconds":elapsed_seconds,"stats":result.stats,"branches":result.graph.branches().len(),"nodes":result.graph.nodes().len()})
    );
    Ok(())
}
