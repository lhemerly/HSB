//! Geometry-only whole-cell exclusion connectivity witness.
use hemo_geom::{
    tetra_exclusion_graph::analyze_excluding, tetra_port_graph::Limits, volume::VolumeLimits,
    voxel_links::FaceLabel,
};
use hemo_io::vtu::{VtuLimits, read_tetrahedral};
use serde::Deserialize;
use serde_json::json;
use std::{
    collections::BTreeSet,
    fs::File,
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Request {
    schema: String,
    source_units_status: String,
    metres_per_source_unit: f64,
    wall_label: u32,
    boundary_faces: Vec<[u32; 4]>,
    ports: Vec<u32>,
    excluded_cells: Vec<u32>,
}

fn read(path: &Path, limit: usize) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let mut b = Vec::new();
    File::open(path)?
        .take(limit as u64 + 1)
        .read_to_end(&mut b)?;
    if b.len() > limit {
        return Err("input byte limit".into());
    }
    Ok(b)
}

fn write_u32(path: &Path, values: impl Iterator<Item = u32>) -> std::io::Result<()> {
    let mut f = BufWriter::new(
        std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)?,
    );
    for value in values {
        f.write_all(&value.to_le_bytes())?;
    }
    f.flush()
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 3 {
        return Err("usage: tetra_exclusion_reference INPUT.vtu REQUEST.json NEW_DIRECTORY".into());
    }
    let r: Request = serde_json::from_slice(&read(Path::new(&args[1]), 16_000_000)?)?;
    if r.schema != "hemo-tetra-exclusion-reference-v1"
        || r.source_units_status != "declared_unverified"
        || !r.metres_per_source_unit.is_finite()
        || r.metres_per_source_unit <= 0.
        || r.ports.len() > 100_000
        || r.excluded_cells.len() > 100_000
        || r.ports.iter().collect::<BTreeSet<_>>().len() != r.ports.len()
    {
        return Err("invalid exclusion reference request".into());
    }
    let out = Path::new(&args[2]);
    if out.exists() {
        return Err("output must not exist".into());
    }
    let start = Instant::now();
    let limits = VtuLimits {
        input_bytes: 500_000_000,
        decoded_bytes: 500_000_000,
        vertices: 1_000_000,
        cells: 5_000_000,
        selected_arrays: 0,
    };
    let source = read_tetrahedral(
        &read(Path::new(&args[0]), limits.input_bytes)?,
        &[],
        limits,
        || false,
    )?;
    let volume = source.into_si(
        r.metres_per_source_unit,
        VolumeLimits {
            maximum_vertices: 1_000_000,
            maximum_cells: 5_000_000,
            maximum_face_records: 20_000_000,
            ..Default::default()
        },
        || false,
    )?;
    let mesh = &volume.mesh;
    if r.boundary_faces.len() != mesh.boundary_faces().len() {
        return Err("boundary count mismatch".into());
    }
    let mut labels = Vec::with_capacity(r.boundary_faces.len());
    for (given, face) in r.boundary_faces.iter().zip(mesh.boundary_faces()) {
        let mut ids = face.vertices();
        ids.sort_unstable();
        if given[..3] != ids {
            return Err("boundary identity mismatch".into());
        }
        labels.push(if given[3] == r.wall_label {
            FaceLabel::Wall
        } else {
            FaceLabel::Port(given[3])
        });
    }
    let graph_start = Instant::now();
    let g = analyze_excluding(
        mesh,
        &labels,
        &r.ports,
        &r.excluded_cells,
        Limits::default(),
        1_000_000,
        || false,
    )?;
    let graph_wall = graph_start.elapsed().as_secs_f64();
    std::fs::create_dir(out)?;
    write_u32(
        &out.join("components.u32"),
        g.component_by_cell
            .iter()
            .map(|x| x.map_or(u32::MAX, |v| v as u32)),
    )?;
    write_u32(
        &out.join("witnesses.u32"),
        g.witness_edges.iter().flat_map(|e| e.iter().copied()),
    )?;
    write_u32(
        &out.join("exposed.u32"),
        g.exposed_faces.iter().flat_map(|f| {
            [
                f.vertices[0],
                f.vertices[1],
                f.vertices[2],
                f.active_cell,
                f.excluded_cell,
            ]
        }),
    )?;
    let report = json!({"schema":r.schema,"points":mesh.vertices_m().len(),"cells":mesh.cells().len(),"excluded_cells":r.excluded_cells.len(),
        "components":g.components.iter().map(|c|json!({"first_cell":c.first_cell,"cells":c.cells,"ports":c.ports.iter().map(|p|json!({"id":p.port_id,"faces":p.faces})).collect::<Vec<_>>() })).collect::<Vec<_>>(),
        "ports":g.ports.iter().map(|p|json!({"id":p.port_id,"components":p.components,"faces":p.faces})).collect::<Vec<_>>(),
        "exposed_faces":g.exposed_faces.len(),"excluded_boundary_faces":g.excluded_boundary_faces,"excluded_port_faces":g.excluded_port_faces,
        "witness_edges":g.witness_edges.len(),"graph_wall_seconds":graph_wall,"wall_seconds":start.elapsed().as_secs_f64(),
        "source_units_status":r.source_units_status,"field_arrays_decoded":false,"physical_units_verified":false,"timestamps_verified":false,
        "closed_subdomain_constructed":false,"clinical_validation":false});
    let file = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out.join("report.json"))?;
    serde_json::to_writer_pretty(file, &report)?;
    println!(
        "Found {} components with {} excluded cells",
        g.components.len(),
        r.excluded_cells.len()
    );
    Ok(())
}
