//! Export solver continuity rows for comparison with an independent audit.
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_solver_3d::tetra_p2::{Model, Options};
use serde_json::{Value, json};
use std::{
    fs::{File, OpenOptions},
    io::Read,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 3 {
        return Err("usage: tetra_p2_continuity_probe INPUT OUTPUT".into());
    }
    let mut bytes = Vec::new();
    File::open(&args[1])?
        .take(64_000_001)
        .read_to_end(&mut bytes)?;
    if bytes.len() > 64_000_000 {
        return Err("input exceeds byte limit".into());
    }
    let input: Value = serde_json::from_slice(&bytes)?;
    let points: Vec<[f64; 3]> = serde_json::from_value(input["points"].clone())?;
    let cells: Vec<[u32; 4]> = serde_json::from_value(input["cells"].clone())?;
    let velocity: Vec<[f64; 3]> = serde_json::from_value(input["velocity"].clone())?;
    let mesh = TetrahedralMesh::new(
        points
            .into_iter()
            .map(|p| Point3::new(p[0], p[1], p[2]))
            .collect(),
        cells,
        Default::default(),
        || false,
    )?;
    let model = Model::new(
        &mesh,
        0,
        Options {
            maximum_velocity_nodes: 65_536,
            ..Default::default()
        },
        || false,
    )?;
    let (rows, scales) = model.weak_continuity_rows(&velocity, || false)?;
    let output = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&args[2])?;
    serde_json::to_writer(output, &json!({"rows":rows,"scales":scales}))?;
    Ok(())
}
