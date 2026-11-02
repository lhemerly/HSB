//! Bounded local conversion of linear TetGen nodes/elements to an SI VTU.
//! Markers are ignored; region/point attributes are rejected rather than inferred.
use hemo_geom::volume::{TetrahedralMesh, VolumeLimits};
use sha2::{Digest, Sha256};
use std::{
    error::Error,
    fs::OpenOptions,
    io::{BufWriter, Read, Write},
    path::Path,
    time::{Duration, Instant},
};
use zeroize::Zeroizing;

type Result<T> = std::result::Result<T, Box<dyn Error>>;

fn parse(nodes: &str, elements: &str, scale: f64) -> Result<TetrahedralMesh> {
    let start = Instant::now();
    hemo_io::tetgen::read_linear_tetrahedral(
        nodes,
        elements,
        scale,
        VolumeLimits::default(),
        || start.elapsed() > Duration::from_secs(120),
    )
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
    hemo_io::tetgen::write_vtu(&mesh, &mut out)?;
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
