//! Development-only voxel resolution and segment-connectivity diagnostic.
use hemo_geom::{
    volume::VolumeLimits,
    voxel_links::{self, Classification as B, FaceLabel, FluidLinkClassification as F},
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
    if args.len() != 4 {
        return Err(
            "usage: tetra_voxel_connectivity INPUT.vtu FACE_LABELS.u32 GRID NEW_OUTPUT_DIR".into(),
        );
    }
    let n: usize = args[2].to_str().ok_or("grid")?.parse()?;
    if ![48, 72, 96, 144].contains(&n) {
        return Err("undeclared grid".into());
    }
    let out = Path::new(&args[3]);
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
        return Err("label record count".into());
    }
    let mut labels = Vec::with_capacity(mesh.boundary_faces().len());
    for (record, face) in records.chunks_exact(16).zip(mesh.boundary_faces()) {
        let v: Vec<u32> = record
            .chunks_exact(4)
            .map(|c| u32::from_le_bytes(c.try_into().expect("four bytes")))
            .collect();
        let mut key = face.vertices();
        key.sort_unstable();
        if v[..3] != key {
            return Err("boundary identity mismatch".into());
        }
        labels.push(match v[3] {
            1 => FaceLabel::Wall,
            2..=27 => FaceLabel::Port(v[3]),
            _ => return Err("label value".into()),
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
    let h = (0..3).map(|j| max[j] - min[j]).fold(0., f64::max) / (n - 2) as f64;
    let grid = Grid {
        origin_m: min.map(|v| v - h),
        spacing_m: h,
        dimensions: [n; 3],
    };
    let map = VoxelMap::build(
        mesh,
        grid,
        Options {
            maximum_voxels: 3_500_000,
            maximum_tetrahedra: 5_000_000,
            maximum_candidate_tests: 50_000_000,
            ..Default::default()
        },
        || false,
    )?;
    let mut f = OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(out.join("mask.u8"))?;
    f.write_all(map.mask())?;
    let opt = voxel_links::Options {
        maximum_surface_faces: 250_000,
        maximum_links: 2_000_000,
        maximum_work_per_link: 100_000,
        maximum_total_work: 150_000_000,
        maximum_hits_per_link: 64,
        ..Default::default()
    };
    let boundary = voxel_links::trace_links(&map, &labels, opt, || false)?;
    let mut b = BufWriter::new(
        OpenOptions::new()
            .create_new(true)
            .write(true)
            .open(out.join("boundary.bin"))?,
    );
    let mut boundary_counts = std::collections::BTreeMap::<u8, usize>::new();
    for link in &boundary.links {
        let class = match link.classification {
            B::Label(FaceLabel::Wall) => 1,
            B::Label(FaceLabel::Port(v)) => u8::try_from(v)?,
            B::Label(FaceLabel::Unspecified) => return Err("unspecified label".into()),
            B::NoHit => 28,
            B::Parallel => 29,
            B::Endpoint => 30,
            B::ConflictingLabels => 31,
            B::MultipleCrossings => 32,
            B::Unspecified => 33,
            B::OuterGrid => 34,
        };
        *boundary_counts.entry(class).or_default() += 1;
        b.write_all(&(link.voxel_index as u32).to_le_bytes())?;
        b.write_all(&link.direction.map(|v| v as u8))?;
        b.write_all(&[class])?;
        b.write_all(&link.face.map_or(u32::MAX, |v| v as u32).to_le_bytes())?;
        b.write_all(&link.fraction.unwrap_or(-1.).to_le_bytes())?;
    }
    b.flush()?;
    let interior = voxel_links::trace_fluid_links(&map, opt, || false)?;
    let mut f = BufWriter::new(
        OpenOptions::new()
            .create_new(true)
            .write(true)
            .open(out.join("fluid.bin"))?,
    );
    let mut fluid_counts = [0usize; 5];
    for link in &interior.links {
        let c = match link.classification {
            F::Clear => 0u8,
            F::BoundaryHit => 1,
            F::Endpoint => 2,
            F::Parallel => 3,
            F::PeriodicWrap => 4,
        };
        fluid_counts[c as usize] += 1;
        f.write_all(&(link.voxel_index as u32).to_le_bytes())?;
        f.write_all(&link.direction.map(|v| v as u8))?;
        f.write_all(&[c])?;
    }
    f.flush()?;
    let report = json!({"schema":"tetra-voxel-connectivity-v1","grid":n,"origin_m":grid.origin_m,"spacing_m":h,"metres_per_source_unit_assumed":0.01,"physical_units_verified":false,"boundary_faces":labels.len(),"fluid_centers":map.mask().iter().filter(|&&v|v==1).count(),"source_volume_m3":map.source_volume_m3,"sampled_volume_m3":map.sampled_volume_m3,"candidate_tests":map.candidate_tests,"outer_face_fluid_counts":map.outer_face_fluid_counts,"boundary_counts":boundary_counts,"boundary_work":boundary.traversal_work,"fluid_counts":fluid_counts,"fluid_work":interior.traversal_work,"wall_seconds":start.elapsed().as_secs_f64()});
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
