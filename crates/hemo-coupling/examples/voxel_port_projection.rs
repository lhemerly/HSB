//! Archived 192-grid source diagnostic; caller supplies verified packed SI faces.
use hemo_coupling::voxel_port_projection::{Input, diagnose};
use hemo_geom::voxel_links::FaceLabel;
use hemo_solver_3d::voxel::sparse::pressure::BoundaryNode;
use serde_json::json;
use std::{
    fs::{self, File, OpenOptions},
    io::{Read, Write},
    path::Path,
};
fn read(path: &Path, limit: u64) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let mut bytes = Vec::new();
    File::open(path)?.take(limit + 1).read_to_end(&mut bytes)?;
    if bytes.len() as u64 > limit {
        return Err("input limit".into());
    }
    Ok(bytes)
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 4 {
        return Err(
            "usage: voxel_port_projection FACES.bin NODES.u32 SPACING_M OUTPUT.json".into(),
        );
    }
    let spacing_m: f64 = args[2].to_str().ok_or("spacing")?.parse()?;
    let bytes = read(Path::new(&args[0]), 30_000_000)?;
    if bytes.len() % 28 != 0 {
        return Err("face record length".into());
    }
    let mut vectors = Vec::new();
    let mut labels = Vec::new();
    for r in bytes.chunks_exact(28) {
        let value = |i| f64::from_le_bytes(r[i..i + 8].try_into().expect("eight bytes"));
        vectors.push([value(0), value(8), value(16)]);
        let id = u32::from_le_bytes(r[24..28].try_into()?);
        labels.push(match id {
            1 => FaceLabel::Wall,
            2..=27 => FaceLabel::Port(id),
            _ => return Err("face label".into()),
        });
    }
    let bytes = read(Path::new(&args[1]), 12_000_000)?;
    if bytes.len() % 12 != 0 {
        return Err("node record length".into());
    }
    let mut nodes = Vec::new();
    for r in bytes.chunks_exact(12) {
        let v = |i| u32::from_le_bytes(r[i..i + 4].try_into().expect("four bytes"));
        nodes.push(BoundaryNode {
            dense_index: v(0),
            adjacent_interior_dense_index: v(4),
            port_id: v(8),
        });
    }
    let reports = diagnose(
        Input {
            dimensions: [192; 3],
            spacing_m,
            face_area_vectors_m2: &vectors,
            face_labels: &labels,
            nodes: &nodes,
            port_ids: &(2..=27).collect::<Vec<_>>(),
        },
        || false,
    )?;
    let ports:Vec<_>=reports.iter().map(|p|json!({"port_id":p.port_id,"source_face_count":p.source_face_count,"source_area_m2":p.source_area_m2,"projected_area_m2":p.projected_area_m2,"node_axis_counts":p.node_axis_counts,"node_area_proxy_m2":p.node_area_proxy_m2,"proxy_to_projection":p.proxy_to_projection,"source_area_in_grid_squares":p.source_area_in_grid_squares})).collect();
    let report = json!({"schema":"voxel-port-projection-v1","dimensions":[192,192,192],"spacing_m":spacing_m,"face_count":vectors.len(),"mapped_node_count":nodes.len(),"ports":ports,"interpretation":"Descriptive grid-area proxy; not quadrature, solver admission, accuracy or clinical validation."});
    let mut f = OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(&args[3])?;
    serde_json::to_writer_pretty(&mut f, &report)?;
    f.write_all(b"\n")?;
    f.flush()?;
    assert!(fs::metadata(&args[3])?.len() < 1_000_000);
    Ok(())
}
