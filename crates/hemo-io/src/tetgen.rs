//! Interchange for a separately installed TetGen executable; no mesher is linked.
use hemo_geom::{
    HalfEdgeMesh, Point3,
    volume::{TetrahedralMesh, VolumeLimits},
};
use std::{
    collections::{HashMap, HashSet},
    error::Error,
    io::Write,
};
pub type TetgenResult<T> = std::result::Result<T, Box<dyn Error>>;

fn records(text: &str) -> impl Iterator<Item = Vec<&str>> {
    text.lines().filter_map(|line| {
        let row: Vec<_> = line
            .split('#')
            .next()
            .unwrap_or("")
            .split_whitespace()
            .take(8)
            .collect();
        (!row.is_empty()).then_some(row)
    })
}

/// Decode bounded linear TetGen tables with caller-supplied geometry limits.
/// Node markers are ignored; attributes, inverted cells and unknown IDs reject.
/// Geometric admission does not certify nonadjacent intersections or mesh quality.
pub fn read_linear_tetrahedral(
    nodes: &str,
    elements: &str,
    scale: f64,
    limits: VolumeLimits,
    cancelled: impl Fn() -> bool,
) -> TetgenResult<TetrahedralMesh> {
    if nodes.len() > 200_000_000 || elements.len() > 200_000_000 {
        return Err("TetGen input byte limit".into());
    }
    if cancelled() {
        return Err(hemo_core::Error::Cancelled.into());
    }
    if !scale.is_finite() || scale <= 0.0 {
        return Err("positive finite metres-per-source-unit scale required".into());
    }
    let mut rows = records(nodes);
    let header = rows.next().ok_or("missing node header")?;
    if header.len() != 4 || header[1] != "3" || header[2] != "0" {
        return Err("only 3D nodes without attributes are supported".into());
    }
    let count: usize = header[0].parse()?;
    let markers: usize = header[3].parse()?;
    if count < 4
        || count > limits.maximum_vertices
        || count > u32::MAX as usize
        || count > nodes.len() / 8
        || markers > 1
    {
        return Err("node count or marker limit".into());
    }
    let mut points = Vec::with_capacity(count);
    let mut ids = HashMap::with_capacity(count);
    for index in 0..count {
        if index % 4096 == 0 && cancelled() {
            return Err(hemo_core::Error::Cancelled.into());
        }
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
    if count == 0
        || count > limits.maximum_cells
        || count > u32::MAX as usize
        || count > elements.len() / 10
    {
        return Err("tetrahedron count limit".into());
    }
    let mut cells = Vec::with_capacity(count);
    let mut cell_ids = HashSet::with_capacity(count);
    for index in 0..count {
        if index % 4096 == 0 && cancelled() {
            return Err(hemo_core::Error::Cancelled.into());
        }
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
    Ok(TetrahedralMesh::new(points, cells, limits, cancelled)?)
}

/// Write a self-contained ASCII VTU, preserving admitted point/cell order.
pub fn write_vtu(mesh: &TetrahedralMesh, mut out: impl Write) -> std::io::Result<()> {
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
    Ok(())
}

/// Write a closed SI surface as an unchanged TetGen PLC without hole/region hints.
pub fn write_smesh(surface: &HalfEdgeMesh, mut out: impl Write) -> TetgenResult<()> {
    if !surface.is_closed() || surface.signed_volume_m3()? <= 0.0 {
        return Err("positive-volume closed surface required".into());
    }
    let mesh = surface.mesh();
    writeln!(out, "{} 3 0 0", mesh.vertices().len())?;
    for (i, p) in mesh.vertices().iter().enumerate() {
        writeln!(out, "{i} {:.17e} {:.17e} {:.17e}", p.x, p.y, p.z)?;
    }
    writeln!(out, "{} 0", mesh.triangles().len())?;
    for f in mesh.triangles() {
        writeln!(out, "3 {} {} {}", f[0], f[1], f[2])?;
    }
    writeln!(out, "0\n0")?; // No asserted hole or region points.
    out.flush()?;
    Ok(())
}
