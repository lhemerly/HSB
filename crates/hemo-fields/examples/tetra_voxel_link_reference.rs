//! Geometric-only boundary tracing on the admitted public development mesh.
use hemo_geom::{
    volume::VolumeLimits,
    voxel_links::{self, Classification, FaceLabel},
    voxel_map::{Grid, Options, VoxelMap},
};
use hemo_io::vtu::{VtuLimits, read_tetrahedral};
use serde_json::json;
use std::{
    fs::{self, File, OpenOptions},
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 3 {
        return Err(
            "usage: tetra_voxel_link_reference INPUT.vtu FACE_LABELS.u32 NEW_OUTPUT_DIR".into(),
        );
    }
    let out = Path::new(&args[2]);
    fs::create_dir(out)?;
    let start = Instant::now();
    let limits = VtuLimits {
        input_bytes: 500_000_000,
        decoded_bytes: 500_000_000,
        vertices: 1_000_000,
        cells: 5_000_000,
        selected_arrays: 6,
    };
    let mut bytes = Vec::new();
    File::open(&args[0])?
        .take(limits.input_bytes as u64 + 1)
        .read_to_end(&mut bytes)?;
    if bytes.len() > limits.input_bytes {
        return Err("input limit".into());
    }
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
    let records = fs::read(&args[1])?;
    if records.len() != mesh.boundary_faces().len() * 16 {
        return Err("label record count mismatch".into());
    }
    let mut labels = Vec::with_capacity(mesh.boundary_faces().len());
    for (record, face) in records.chunks_exact(16).zip(mesh.boundary_faces()) {
        let values: Vec<u32> = record
            .chunks_exact(4)
            .map(|c| u32::from_le_bytes(c.try_into().expect("four bytes")))
            .collect();
        let mut key = face.vertices();
        key.sort_unstable();
        if values[..3] != key {
            return Err("boundary identity mismatch".into());
        }
        labels.push(match values[3] {
            1 => FaceLabel::Wall,
            2..=27 => FaceLabel::Port(values[3]),
            _ => return Err("unrecognized boundary label".into()),
        });
    }
    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    for p in mesh.vertices_m() {
        for j in 0..3 {
            min[j] = min[j].min(p[j]);
            max[j] = max[j].max(p[j]);
        }
    }
    let h = (0..3).map(|j| max[j] - min[j]).fold(0., f64::max) / 46.;
    let grid = Grid {
        origin_m: min.map(|x| x - h),
        spacing_m: h,
        dimensions: [48; 3],
    };
    let map = VoxelMap::build(
        mesh,
        grid,
        Options {
            maximum_voxels: 131_072,
            maximum_tetrahedra: 5_000_000,
            maximum_candidate_tests: 50_000_000,
            ..Default::default()
        },
        || false,
    )?;
    let mut mask = OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(out.join("mask.u8"))?;
    mask.write_all(map.mask())?;
    let traced = voxel_links::trace_links(
        &map,
        &labels,
        voxel_links::Options {
            maximum_surface_faces: 250_000,
            maximum_links: 131_072,
            maximum_work_per_link: 50_000,
            maximum_total_work: 50_000_000,
            maximum_hits_per_link: 64,
            ..Default::default()
        },
        || false,
    )?;
    let mut counts = std::collections::BTreeMap::<String, usize>::new();
    let mut lines = BufWriter::new(
        OpenOptions::new()
            .create_new(true)
            .write(true)
            .open(out.join("links.jsonl"))?,
    );
    for link in &traced.links {
        let status = match link.classification {
            Classification::Label(FaceLabel::Wall) => "wall".to_string(),
            Classification::Label(FaceLabel::Port(p)) => format!("port_{p}"),
            Classification::Label(FaceLabel::Unspecified) => return Err("unexpected label".into()),
            Classification::NoHit => "no_hit".into(),
            Classification::Parallel => "parallel".into(),
            Classification::Endpoint => "endpoint".into(),
            Classification::ConflictingLabels => "conflicting_labels".into(),
            Classification::MultipleCrossings => "multiple_crossings".into(),
            Classification::Unspecified => "unspecified".into(),
            Classification::OuterGrid => "outer_grid".into(),
        };
        *counts.entry(status.clone()).or_default() += 1;
        serde_json::to_writer(
            &mut lines,
            &json!({"voxel":link.voxel_index,"direction":link.direction,"classification":status,"face":link.face,"fraction":link.fraction}),
        )?;
        writeln!(lines)?;
    }
    lines.flush()?;
    let absent: Vec<u32> = (2..=27)
        .filter(|p| !counts.contains_key(&format!("port_{p}")))
        .collect();
    let report = json!({"schema":"tetra-voxel-links-v1","case":"0066_H_CORO_H","grid":48,"origin_m":grid.origin_m,"spacing_m":grid.spacing_m,"source_units_verified":false,"metres_per_source_unit_assumed":0.01,"nodes":mesh.vertices_m().len(),"tetrahedra":mesh.cells().len(),"boundary_faces":labels.len(),"fluid_centers":map.mask().iter().filter(|&&x|x==1).count(),"outer_face_fluid_counts":map.outer_face_fluid_counts,"links":traced.links.len(),"counts":counts,"absent_port_labels":absent,"traversal_work":traced.traversal_work,"wall_seconds":start.elapsed().as_secs_f64(),"boundary_conditions_implemented":false,"clinical_validation":false});
    serde_json::to_writer_pretty(
        OpenOptions::new()
            .create_new(true)
            .write(true)
            .open(out.join("report.json"))?,
        &report,
    )?;
    println!("{report}");
    Ok(())
}
