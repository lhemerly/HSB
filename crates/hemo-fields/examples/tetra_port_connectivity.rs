//! Compare source tetrahedral port topology without inferring physical flow.
use hemo_geom::{
    tetra_port_graph::{Limits, analyze},
    volume::VolumeLimits,
    voxel_links::FaceLabel,
};
use hemo_io::vtu::{VtuLimits, read_tetrahedral};
use serde_json::json;
use std::{
    fs::{self, File, OpenOptions},
    io::{BufWriter, Read, Write},
    path::Path,
};
fn read(path: &Path, limit: u64) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let mut v = Vec::new();
    File::open(path)?.take(limit + 1).read_to_end(&mut v)?;
    if v.len() as u64 > limit {
        return Err("input limit".into());
    }
    Ok(v)
}
fn file(p: &Path) -> Result<BufWriter<File>, std::io::Error> {
    Ok(BufWriter::new(
        OpenOptions::new().write(true).create_new(true).open(p)?,
    ))
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 3 {
        return Err(
            "usage: tetra_port_connectivity INPUT.vtu FACE_LABELS.u32 NEW_OUTPUT_DIR".into(),
        );
    }
    let out = Path::new(&args[2]);
    fs::create_dir(out)?;
    let limits = VtuLimits {
        input_bytes: 500_000_000,
        decoded_bytes: 500_000_000,
        vertices: 1_000_000,
        cells: 5_000_000,
        selected_arrays: 6,
    };
    let bytes = read(Path::new(&args[0]), limits.input_bytes as u64)?;
    let vtu = read_tetrahedral(&bytes, &[], limits, || false)?;
    drop(bytes);
    let source = vtu.into_si(
        0.01,
        VolumeLimits {
            maximum_vertices: 1_000_000,
            maximum_cells: 5_000_000,
            maximum_face_records: 20_000_000,
            ..Default::default()
        },
        || false,
    )?;
    let mesh = &source.mesh;
    let records = read(Path::new(&args[1]), 4_000_000)?;
    if records.len() != mesh.boundary_faces().len() * 16 {
        return Err("face label count".into());
    }
    let mut labels = Vec::with_capacity(mesh.boundary_faces().len());
    let mut owners = file(&out.join("boundary-owner.u32"))?;
    for (r, face) in records.chunks_exact(16).zip(mesh.boundary_faces()) {
        let node = |i| u32::from_le_bytes(r[i..i + 4].try_into().expect("validated record"));
        let mut ids = face.vertices();
        ids.sort_unstable();
        if ids != [node(0), node(4), node(8)] {
            return Err("face identity".into());
        }
        labels.push(match node(12) {
            1 => FaceLabel::Wall,
            p @ 2..=27 => FaceLabel::Port(p),
            _ => return Err("label".into()),
        });
        owners.write_all(&face.cell().to_le_bytes())?;
    }
    owners.flush()?;
    let g = analyze(
        mesh,
        &labels,
        &(2..=27).collect::<Vec<_>>(),
        Limits::default(),
        || false,
    )?;
    let mut cells = file(&out.join("cells.u32"))?;
    for c in mesh.cells() {
        for v in c {
            cells.write_all(&v.to_le_bytes())?;
        }
    }
    cells.flush()?;
    let mut mapping = file(&out.join("components.u32"))?;
    for &c in &g.component_by_cell {
        mapping.write_all(&(c as u32).to_le_bytes())?;
    }
    mapping.flush()?;
    let mut witnesses = file(&out.join("witnesses.u32"))?;
    for edge in &g.witness_edges {
        for &x in edge {
            witnesses.write_all(&x.to_le_bytes())?;
        }
    }
    witnesses.flush()?;
    let components:Vec<_>=g.components.iter().map(|c|json!({"first_cell":c.first_cell,"cells":c.cells,"ports":c.ports.iter().map(|p|json!({"port_id":p.port_id,"faces":p.faces})).collect::<Vec<_>>()})).collect();
    let ports: Vec<_> = g
        .ports
        .iter()
        .map(|p| json!({"port_id":p.port_id,"components":p.components,"faces":p.faces}))
        .collect();
    let report = json!({"schema":"tetra-port-connectivity-v1","cells":mesh.cells().len(),"boundary_faces":mesh.boundary_faces().len(),"witness_edges":g.witness_edges.len(),"components":components,"ports":ports,"metres_per_source_unit_assumed":0.01,"physical_units_verified":false});
    serde_json::to_writer_pretty(file(&out.join("report.json"))?, &report)?;
    println!(
        "cells={} components={} witnesses={}",
        mesh.cells().len(),
        g.components.len(),
        g.witness_edges.len()
    );
    Ok(())
}
