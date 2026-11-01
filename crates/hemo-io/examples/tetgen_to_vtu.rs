//! Bounded local conversion of linear TetGen nodes/elements to an SI VTU.
//! Markers are ignored; region/point attributes are rejected rather than inferred.
use hemo_geom::{
    Point3,
    volume::{TetrahedralMesh, VolumeLimits},
};
use sha2::{Digest, Sha256};
use std::{
    collections::{HashMap, HashSet},
    error::Error,
    fs::OpenOptions,
    io::{BufWriter, Read, Write},
    path::Path,
    time::{Duration, Instant},
};
use zeroize::Zeroizing;

type Result<T> = std::result::Result<T, Box<dyn Error>>;

fn records(text: &str) -> impl Iterator<Item = Vec<&str>> {
    text.lines().filter_map(|line| {
        let row: Vec<_> = line
            .split('#')
            .next()
            .unwrap_or("")
            .split_whitespace()
            .collect();
        (!row.is_empty()).then_some(row)
    })
}

fn parse(nodes: &str, elements: &str, scale: f64) -> Result<TetrahedralMesh> {
    if !scale.is_finite() || scale <= 0.0 {
        return Err("positive finite metres-per-source-unit scale required".into());
    }
    let limits = VolumeLimits::default();
    let mut rows = records(nodes);
    let header = rows.next().ok_or("missing node header")?;
    if header.len() != 4 || header[1] != "3" || header[2] != "0" {
        return Err("only 3D nodes without attributes are supported".into());
    }
    let count: usize = header[0].parse()?;
    let markers: usize = header[3].parse()?;
    if count < 4 || count > limits.maximum_vertices || markers > 1 {
        return Err("node count or marker limit".into());
    }
    let mut points = Vec::with_capacity(count);
    let mut ids = HashMap::with_capacity(count);
    for _ in 0..count {
        let row = rows.next().ok_or("truncated node table")?;
        if row.len() != 4 + markers {
            return Err("invalid node row".into());
        }
        let id: u64 = row[0].parse()?;
        if ids.insert(id, points.len() as u32).is_some() {
            return Err("duplicate node identifier".into());
        }
        if markers == 1 {
            let _: i64 = row[4].parse()?;
        }
        let coordinate =
            [row[1].parse::<f64>()?, row[2].parse()?, row[3].parse()?].map(|x| x * scale);
        if coordinate.iter().any(|x| !x.is_finite()) {
            return Err("nonfinite node coordinate".into());
        }
        points.push(Point3::new(coordinate[0], coordinate[1], coordinate[2]));
    }
    if rows.next().is_some() {
        return Err("extra node rows".into());
    }
    let mut rows = records(elements);
    let header = rows.next().ok_or("missing element header")?;
    if header.len() != 3 || header[1] != "4" || header[2] != "0" {
        return Err("only linear tetrahedra without attributes are supported".into());
    }
    let count: usize = header[0].parse()?;
    if count == 0 || count > limits.maximum_cells {
        return Err("tetrahedron count limit".into());
    }
    let mut cells = Vec::with_capacity(count);
    let mut cell_ids = HashSet::with_capacity(count);
    for _ in 0..count {
        let row = rows.next().ok_or("truncated element table")?;
        if row.len() != 5 || !cell_ids.insert(row[0].parse::<u64>()?) {
            return Err("invalid or duplicate element row".into());
        }
        let mut cell = [0; 4];
        for i in 0..4 {
            cell[i] = *ids
                .get(&row[i + 1].parse::<u64>()?)
                .ok_or("element references missing node")?;
        }
        let p = cell.map(|i| points[i as usize]);
        let determinant = (p[1] - p[0]).dot(&(p[2] - p[0]).cross(&(p[3] - p[0])));
        if !determinant.is_finite() || determinant <= 0.0 {
            return Err("tetrahedra must have positive finite orientation".into());
        }
        cells.push(cell);
    }
    if rows.next().is_some() {
        return Err("extra element rows".into());
    }
    let start = Instant::now();
    Ok(TetrahedralMesh::new(points, cells, limits, || {
        start.elapsed() > Duration::from_secs(120)
    })?)
}

fn private_file(path: &Path) -> Result<std::fs::File> {
    let mut options = OpenOptions::new();
    options.write(true).create_new(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        options.mode(0o600);
    }
    Ok(options.open(path)?)
}

fn read(path: &std::ffi::OsStr) -> Result<Zeroizing<String>> {
    let mut bytes = Zeroizing::new(Vec::new());
    std::fs::File::open(path)?
        .take(200_000_001)
        .read_to_end(&mut bytes)?;
    if bytes.len() > 200_000_000 {
        return Err("input byte limit".into());
    }
    Ok(Zeroizing::new(std::str::from_utf8(&bytes)?.to_owned()))
}

fn main() -> Result<()> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 4 {
        return Err(
            "usage: tetgen_to_vtu INPUT.node INPUT.ele METRES_PER_SOURCE_UNIT NEW_DIRECTORY".into(),
        );
    }
    let scale: f64 = args[2].to_str().ok_or("invalid scale")?.parse()?;
    let nodes = read(&args[0])?;
    let elements = read(&args[1])?;
    let mesh = parse(&nodes, &elements, scale)?;
    let directory = Path::new(&args[3]);
    #[cfg(unix)]
    {
        use std::os::unix::fs::DirBuilderExt;
        std::fs::DirBuilder::new().mode(0o700).create(directory)?;
    }
    #[cfg(not(unix))]
    std::fs::create_dir(directory)?;
    let path = directory.join("mesh.vtu");
    let mut out = BufWriter::new(private_file(&path)?);
    writeln!(
        out,
        "<?xml version=\"1.0\"?><VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\"><UnstructuredGrid><Piece NumberOfPoints=\"{}\" NumberOfCells=\"{}\"><Points><DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">",
        mesh.vertices_m().len(),
        mesh.cells().len()
    )?;
    for p in mesh.vertices_m() {
        writeln!(out, "{:.17e} {:.17e} {:.17e}", p.x, p.y, p.z)?;
    }
    writeln!(
        out,
        "</DataArray></Points><Cells><DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">"
    )?;
    for c in mesh.cells() {
        writeln!(out, "{} {} {} {}", c[0], c[1], c[2], c[3])?;
    }
    writeln!(
        out,
        "</DataArray><DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">"
    )?;
    for i in 1..=mesh.cells().len() {
        writeln!(out, "{}", 4 * i)?;
    }
    writeln!(
        out,
        "</DataArray><DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">"
    )?;
    for _ in mesh.cells() {
        writeln!(out, "10")?;
    }
    writeln!(
        out,
        "</DataArray></Cells></Piece></UnstructuredGrid></VTKFile>"
    )?;
    out.flush()?;
    let digest = |bytes: &[u8]| format!("{:x}", Sha256::digest(bytes));
    let volume: f64 = mesh.cell_geometry().iter().map(|g| g.volume_m3()).sum();
    let report = serde_json::json!({"schema":"heart-tetgen-to-vtu-v1","scope":"geometric library admission only; no anatomical, mechanical or clinical validation","node_sha256":digest(nodes.as_bytes()),"element_sha256":digest(elements.as_bytes()),"metres_per_source_unit_asserted":scale,"vertices":mesh.vertices_m().len(),"tetrahedra":mesh.cells().len(),"boundary_faces":mesh.boundary_faces().len(),"volume_m3":volume,"mesh_sha256":digest(&std::fs::read(&path)?),"markers":"node markers ignored; no anatomical labels inferred","minimum_relative_determinant_limit":1e-12,"limitations":"preview runners retain separate smaller limits; source geometry and nonadjacent cell intersection are not certified"});
    private_file(&directory.join("conversion.json"))?
        .write_all(&serde_json::to_vec_pretty(&report)?)?;
    println!(
        "Converted and admitted {} vertices and {} tetrahedra",
        mesh.vertices_m().len(),
        mesh.cells().len()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    const NODES: &str = "4 3 0 1\n10 0 0 0 1\n30 1 0 0 1\n20 0 1 0 1\n40 0 0 1 0\n";
    const CELLS: &str = "1 4 0\n9 10 30 20 40\n";
    #[test]
    fn identifiers_units_and_geometry_are_checked() {
        let mesh = parse(NODES, CELLS, 0.001).unwrap();
        assert!((mesh.cell_geometry()[0].volume_m3() - 1e-9 / 6.0).abs() < 1e-24);
        assert!(parse(&NODES.replace("30 1 0 0", "10 1 0 0"), CELLS, 1.0).is_err());
        assert!(parse(NODES, &CELLS.replace("40", "99"), 1.0).is_err());
        assert!(parse(NODES, &CELLS.replace("10 30 20 40", "10 20 30 40"), 1.0).is_err());
        assert!(parse(NODES, CELLS, 0.0).is_err());
        assert!(parse(NODES, "1 4 1\n9 10 30 20 40 7\n", 1.0).is_err());
    }
}
