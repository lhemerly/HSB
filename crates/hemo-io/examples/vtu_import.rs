//! Decode selected public/research arrays and optionally admit a declared SI mesh.
//! Usage: vtu_import INPUT.vtu REQUEST.json NEW_OUTPUT_DIRECTORY
use hemo_geom::volume::VolumeLimits;
use hemo_io::vtu::{PointArrayRequest, VtuLimits, read_tetrahedral};
use serde::Deserialize;
use serde_json::json;
use std::{
    fs::File,
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Request {
    schema: String,
    point_arrays: Vec<Selection>,
    /// Caller-declared conversion, never inferred from the VTU itself.
    metres_per_source_unit: Option<f64>,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Selection {
    name: String,
    components: usize,
}
fn bounded_read(path: &Path, maximum: usize) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let mut result = Vec::new();
    File::open(path)?
        .take(maximum as u64 + 1)
        .read_to_end(&mut result)?;
    if result.len() > maximum {
        return Err("input byte limit".into());
    }
    Ok(result)
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 3 {
        return Err("usage: vtu_import INPUT.vtu REQUEST.json NEW_OUTPUT_DIRECTORY".into());
    }
    let request: Request = serde_json::from_slice(&bounded_read(Path::new(&args[1]), 65_536)?)?;
    if request.schema != "hemo-vtu-import-v1" {
        return Err("request schema".into());
    }
    let output = Path::new(&args[2]);
    if output.exists() {
        return Err("output directory must not exist".into());
    }
    let limits = VtuLimits::default();
    let bytes = bounded_read(Path::new(&args[0]), limits.input_bytes)?;
    let requested: Vec<_> = request
        .point_arrays
        .iter()
        .map(|s| PointArrayRequest {
            name: &s.name,
            components: s.components,
        })
        .collect();
    let start = Instant::now();
    let source = read_tetrahedral(&bytes, &requested, limits, || false)?;
    let decoded_seconds = start.elapsed().as_secs_f64();
    let positions = source.positions_source_units().to_vec();
    let cells = source.cells().to_vec();
    let admitted = request.metres_per_source_unit.map(|scale| {
        hemo_geom::volume::TetrahedralMesh::new(
            positions
                .iter()
                .map(|p| hemo_geom::Point3::new(p[0] * scale, p[1] * scale, p[2] * scale))
                .collect(),
            cells.clone(),
            VolumeLimits::default(),
            || false,
        )
    });
    if request
        .metres_per_source_unit
        .is_some_and(|s| !s.is_finite() || s <= 0.0)
    {
        return Err("invalid coordinate scale".into());
    }
    let admitted = admitted.transpose()?;
    let admission_seconds = start.elapsed().as_secs_f64() - decoded_seconds;
    std::fs::create_dir(output)?;
    let mut points = BufWriter::new(File::create(output.join("positions.f64"))?);
    for &v in positions.iter().flatten() {
        points.write_all(&v.to_le_bytes())?;
    }
    points.flush()?;
    let mut topology = BufWriter::new(File::create(output.join("cells.u32"))?);
    for &v in cells.iter().flatten() {
        topology.write_all(&v.to_le_bytes())?;
    }
    topology.flush()?;
    let mut records = Vec::new();
    for (i, array) in source.point_arrays().iter().enumerate() {
        let name = format!("array-{i:03}.f64");
        let mut file = BufWriter::new(File::create(output.join(&name))?);
        for &v in array.values() {
            file.write_all(&v.to_le_bytes())?;
        }
        file.flush()?;
        records.push(json!({"name":array.name(),"components":array.components(),"scalars":array.values().len(),"file":name,"units":"unchanged_source_units"}));
    }
    let report = json!({"schema":"hemo-vtu-import-result-v1","points":positions.len(),"cells":cells.len(),
        "positions_file":"positions.f64","cells_file":"cells.u32","binary_byte_order":"little_endian",
        "point_arrays":records,"metres_per_source_unit":request.metres_per_source_unit,
        "physical_units_verified":false,"timestamps_verified":false,
        "boundary_faces":admitted.as_ref().map(|m|m.boundary_faces().len()),
        "volume_m3_under_declared_scale":admitted.as_ref().map(|m|m.cell_geometry().iter().map(|c|c.volume_m3()).sum::<f64>()),
        "decoded_seconds":decoded_seconds,"admission_seconds":admission_seconds});
    std::fs::write(
        output.join("result.json"),
        serde_json::to_vec_pretty(&report)?,
    )?;
    println!("{}", serde_json::to_string(&report)?);
    Ok(())
}
