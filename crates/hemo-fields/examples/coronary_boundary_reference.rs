//! Independent native admission, boundary reduction and interior target export.
//! Research-only explicit scales; no learned inference or physiological units.
use hemo_core::{
    Pressure, Velocity,
    uom::si::{pressure::pascal, velocity::meter_per_second},
};
use hemo_fields::ports::{BoundaryPartition, BoundaryRole};
use hemo_geom::volume::VolumeLimits;
use hemo_io::vtu::{PointArrayRequest, VtuLimits, read_tetrahedral};
use serde::Deserialize;
use serde_json::json;
use std::{
    collections::BTreeSet,
    fs::File,
    io::{BufWriter, Read, Write},
    path::Path,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Request {
    schema: String,
    source_units_status: String,
    metres_per_source_unit: f64,
    velocity_to_m_s: f64,
    pressure_to_pa: f64,
    wall_label: u32,
    boundary_faces: Vec<[u32; 4]>,
    interior_nodes: Vec<u32>,
    snapshots: Vec<Snapshot>,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Snapshot {
    id: String,
    velocity_array: String,
    pressure_array: String,
}
fn read(path: &Path, limit: usize) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let mut bytes = Vec::new();
    File::open(path)?
        .take(limit as u64 + 1)
        .read_to_end(&mut bytes)?;
    if bytes.len() > limit {
        return Err("input byte limit".into());
    }
    Ok(bytes)
}
fn binary<const N: usize>(
    path: &Path,
    values: impl Iterator<Item = [u8; N]>,
) -> std::io::Result<()> {
    let mut f = BufWriter::new(File::create(path)?);
    for value in values {
        f.write_all(&value)?;
    }
    f.flush()
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() == 4 && args[0] == "admit" {
        let scale: f64 = args[2]
            .to_str()
            .ok_or("coordinate scale must be UTF-8")?
            .parse()?;
        let out = Path::new(&args[3]);
        if out.exists() {
            return Err("admission output must not exist".into());
        }
        let limits = VtuLimits {
            input_bytes: 1_000_000_000,
            decoded_bytes: 700_000_000,
            vertices: 600_000,
            cells: 4_000_000,
            selected_arrays: 160,
        };
        let source = read_tetrahedral(
            &read(Path::new(&args[1]), limits.input_bytes)?,
            &[],
            limits,
            || false,
        )?;
        let volume = source.into_si(
            scale,
            VolumeLimits {
                maximum_vertices: 600_000,
                maximum_cells: 4_000_000,
                maximum_face_records: 16_000_000,
                ..Default::default()
            },
            || false,
        )?;
        let report = json!({"schema":"hemo-coronary-geometry-admission-v1","points":volume.mesh.vertices_m().len(),"cells":volume.mesh.cells().len(),
            "boundary_faces":volume.mesh.boundary_faces().len(),"metres_per_source_unit":scale,"field_arrays_decoded":false,"physical_units_verified":false});
        let file = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(out)?;
        serde_json::to_writer_pretty(file, &report)?;
        println!("Geometry admitted; no point field arrays decoded");
        return Ok(());
    }
    if args.len() != 3 {
        return Err(
            "usage: coronary_boundary_reference INPUT.vtu REQUEST.json NEW_DIRECTORY".into(),
        );
    }
    let r: Request = serde_json::from_slice(&read(Path::new(&args[1]), 16_000_000)?)?;
    if r.schema != "hemo-coronary-boundary-reference-v1"
        || r.source_units_status != "declared_unverified"
        || [
            r.metres_per_source_unit,
            r.velocity_to_m_s,
            r.pressure_to_pa,
        ]
        .iter()
        .any(|x| !x.is_finite() || *x <= 0.)
        || !(3..=80).contains(&r.snapshots.len())
        || !(128..=8192).contains(&r.interior_nodes.len())
        || r.interior_nodes.iter().collect::<BTreeSet<_>>().len() != r.interior_nodes.len()
        || r.snapshots
            .iter()
            .any(|s| s.id.is_empty() || s.id.len() > 64)
        || r.snapshots
            .iter()
            .map(|s| &s.id)
            .collect::<BTreeSet<_>>()
            .len()
            != r.snapshots.len()
    {
        return Err("invalid coronary reference request".into());
    }
    let out = Path::new(&args[2]);
    if out.exists() {
        return Err("output must not exist".into());
    }
    let selections: Vec<_> = r
        .snapshots
        .iter()
        .flat_map(|s| {
            [
                PointArrayRequest {
                    name: &s.velocity_array,
                    components: 3,
                },
                PointArrayRequest {
                    name: &s.pressure_array,
                    components: 1,
                },
            ]
        })
        .collect();
    let limits = VtuLimits {
        input_bytes: 1_000_000_000,
        decoded_bytes: 700_000_000,
        vertices: 600_000,
        cells: 4_000_000,
        selected_arrays: 160,
    };
    let source = read_tetrahedral(
        &read(Path::new(&args[0]), limits.input_bytes)?,
        &selections,
        limits,
        || false,
    )?;
    let volume = source.into_si(
        r.metres_per_source_unit,
        VolumeLimits {
            maximum_vertices: 600_000,
            maximum_cells: 4_000_000,
            maximum_face_records: 16_000_000,
            ..Default::default()
        },
        || false,
    )?;
    let mesh = &volume.mesh;
    if r.boundary_faces.len() != mesh.boundary_faces().len() {
        return Err("boundary count mismatch".into());
    }
    let mut boundary_node = vec![false; mesh.vertices_m().len()];
    let mut roles = Vec::with_capacity(r.boundary_faces.len());
    for (given, face) in r.boundary_faces.iter().zip(mesh.boundary_faces()) {
        let mut ids = face.vertices();
        ids.sort_unstable();
        if given[..3] != ids {
            return Err("boundary identity mismatch".into());
        }
        for id in ids {
            boundary_node[id as usize] = true;
        }
        roles.push(if given[3] == r.wall_label {
            BoundaryRole::Wall
        } else {
            BoundaryRole::Port(given[3])
        });
    }
    if r.interior_nodes
        .iter()
        .any(|&i| i as usize >= boundary_node.len() || boundary_node[i as usize])
    {
        return Err("sample must contain only interior nodes".into());
    }
    let partition = BoundaryPartition::new(mesh, roles, Default::default(), || false)?;
    let mut fields = Vec::with_capacity(r.snapshots.len() * r.interior_nodes.len() * 4);
    let mut snapshots = Vec::new();
    for (i, s) in r.snapshots.iter().enumerate() {
        let u: Vec<_> = volume.point_arrays()[2 * i]
            .values()
            .as_chunks::<3>()
            .0
            .iter()
            .map(|v| v.map(|x| Velocity::new::<meter_per_second>(x * r.velocity_to_m_s)))
            .collect();
        let p: Vec<_> = volume.point_arrays()[2 * i + 1]
            .values()
            .iter()
            .map(|v| Pressure::new::<pascal>(v * r.pressure_to_pa))
            .collect();
        let observation = partition.observe(&u, &p, || false)?;
        for &id in &r.interior_nodes {
            fields.extend(u[id as usize].map(|v| v.value));
            fields.push(p[id as usize].value);
        }
        snapshots.push(json!({"id":s.id,"ports":observation.ports().iter().map(|p|json!({"id":p.id,"area_m2":p.area_m2,"outward_flow_m3_s":p.outward_flow_m3_s,"area_mean_pressure_pa":p.area_mean_pressure_pa})).collect::<Vec<_>>(),
            "wall_outward_flow_m3_s":observation.wall().outward_flow_m3_s,"net_outward_flow_m3_s":observation.net_outward_flow_m3_s()}));
    }
    std::fs::create_dir(out)?;
    binary(
        &out.join("positions.f64"),
        mesh.vertices_m()
            .iter()
            .flat_map(|p| [p.x, p.y, p.z])
            .map(f64::to_le_bytes),
    )?;
    binary(
        &out.join("cells.u32"),
        mesh.cells().iter().flatten().copied().map(u32::to_le_bytes),
    )?;
    binary(
        &out.join("interior-fields.f64"),
        fields.into_iter().map(f64::to_le_bytes),
    )?;
    let result = json!({"schema":r.schema,"points":mesh.vertices_m().len(),"tetrahedra":mesh.cells().len(),"boundary_faces":r.boundary_faces.len(),"interior_nodes":r.interior_nodes,
        "shape":[r.snapshots.len(),r.interior_nodes.len(),4],"snapshots":snapshots,"physical_units_verified":false,"timestamps_verified":false,"scientific_acceptance":false});
    std::fs::write(
        out.join("reference.json"),
        serde_json::to_vec_pretty(&result)?,
    )?;
    println!(
        "Admitted {} points and {} cells; checked {} snapshots",
        mesh.vertices_m().len(),
        mesh.cells().len(),
        r.snapshots.len()
    );
    Ok(())
}
