//! Development-only tetrahedral field sampling onto bounded Cartesian grids.
use hemo_geom::{
    volume::VolumeLimits,
    voxel_map::{Grid, Options, VoxelMap},
};
use hemo_io::vtu::{PointArrayRequest, VtuLimits, read_tetrahedral};
use serde_json::json;
use std::{
    fs::{self, File, OpenOptions},
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};
fn write_bytes(path: &Path, data: &[u8]) -> std::io::Result<()> {
    let mut f = BufWriter::new(OpenOptions::new().create_new(true).write(true).open(path)?);
    f.write_all(data)?;
    f.flush()
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 2 {
        return Err("usage: tetra_voxel_reference INPUT.vtu NEW_OUTPUT_DIR".into());
    }
    let out = Path::new(&args[1]);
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
    File::open(Path::new(&args[0]))?
        .take(limits.input_bytes as u64 + 1)
        .read_to_end(&mut bytes)?;
    if bytes.len() > limits.input_bytes {
        return Err("input byte limit".into());
    }
    let selections = [
        PointArrayRequest {
            name: "pressure_10020",
            components: 1,
        },
        PointArrayRequest {
            name: "velocity_10020",
            components: 3,
        },
    ];
    let vtu = read_tetrahedral(&bytes, &selections, limits, || false)?;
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
    let pressure = source
        .point_arrays()
        .iter()
        .find(|a| a.name() == "pressure_10020")
        .ok_or("pressure array")?
        .values();
    let velocity = source
        .point_arrays()
        .iter()
        .find(|a| a.name() == "velocity_10020")
        .ok_or("velocity array")?
        .values();
    if pressure.len() != mesh.vertices_m().len() || velocity.len() != pressure.len() * 3 {
        return Err("field dimensions".into());
    }
    let values: Vec<[f64; 4]> = pressure
        .iter()
        .enumerate()
        .map(|(i, &p)| [velocity[3 * i], velocity[3 * i + 1], velocity[3 * i + 2], p])
        .collect();
    let mut min = [f64::INFINITY; 3];
    let mut max = [f64::NEG_INFINITY; 3];
    for p in mesh.vertices_m() {
        for j in 0..3 {
            min[j] = min[j].min(p[j]);
            max[j] = max[j].max(p[j]);
        }
    }
    let extent = (0..3).map(|j| max[j] - min[j]).fold(0., f64::max);
    let setup = start.elapsed().as_secs_f64();
    let mut reports = Vec::new();
    for n in [24usize, 36, 48] {
        let begin = Instant::now();
        let h = extent / (n - 2) as f64;
        let grid = Grid {
            origin_m: min.map(|x| x - h),
            spacing_m: h,
            dimensions: [n, n, n],
        };
        match VoxelMap::build(mesh,grid,Options{maximum_voxels:131_072,maximum_tetrahedra:5_000_000,maximum_candidate_tests:50_000_000,..Default::default()},||false){
            Ok(map)=>{
                let fields=map.interpolate(&values,||false)?;let dir=out.join(format!("grid-{n}"));fs::create_dir(&dir)?;write_bytes(&dir.join("mask.u8"),map.mask())?;
                let mut owners=BufWriter::new(OpenOptions::new().create_new(true).write(true).open(dir.join("owner.u32"))?);let mut bary=BufWriter::new(OpenOptions::new().create_new(true).write(true).open(dir.join("bary.f64"))?);let mut sample=BufWriter::new(OpenOptions::new().create_new(true).write(true).open(dir.join("fields.f64"))?);
                for (s,v) in map.samples().iter().zip(fields){let (owner,weights)=s.map_or((u32::MAX,[0.;4]),|x|(x.cell_index as u32,x.barycentric));owners.write_all(&owner.to_le_bytes())?;for x in weights{bary.write_all(&x.to_le_bytes())?;}for x in v.unwrap_or([0.;4]){sample.write_all(&x.to_le_bytes())?;}}
                owners.flush()?;bary.flush()?;sample.flush()?;
                reports.push(json!({"n":n,"status":"completed","origin_m":grid.origin_m,"spacing_m":h,"fluid_centers":map.mask().iter().filter(|&&v|v==1).count(),"source_volume_m3_under_declared_scale":map.source_volume_m3,"sampled_volume_m3_under_declared_scale":map.sampled_volume_m3,"ambiguous_centers":map.ambiguous_centers,"candidate_tests":map.candidate_tests,"outer_face_fluid_counts":map.outer_face_fluid_counts,"wall_seconds":begin.elapsed().as_secs_f64()}));
            }
            Err(e)=>reports.push(json!({"n":n,"status":"failed","error":e.to_string(),"wall_seconds":begin.elapsed().as_secs_f64()})),
        }
    }
    let report = json!({"schema":"hemo-tetra-voxel-reference-v1","nodes":mesh.vertices_m().len(),"tetrahedra":mesh.cells().len(),"metres_per_source_unit_assumed":0.01,"physical_units_verified":false,"geometry_import_seconds":setup,"runs":reports,"total_seconds":start.elapsed().as_secs_f64(),"anatomical_flow_accepted":false,"clinical_validation":false});
    let f = OpenOptions::new()
        .create_new(true)
        .write(true)
        .open(out.join("report.json"))?;
    serde_json::to_writer_pretty(f, &report)?;
    println!("{report}");
    Ok(())
}
