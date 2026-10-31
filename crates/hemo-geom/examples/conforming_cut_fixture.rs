//! Emit a small, synthetic oblique cut for independent geometry checks.
use std::io::{self, BufWriter, Write};

use hemo_geom::{
    Point3,
    tetra_conforming_cut::{BoundarySource, CutDomain, VertexSource, cut_mesh},
    volume::TetrahedralMesh,
};

fn emit(out: &mut impl Write, side: &str, domain: &CutDomain) -> io::Result<()> {
    for (i, (point, source)) in domain
        .mesh()
        .vertices_m()
        .iter()
        .zip(domain.vertex_sources())
        .enumerate()
    {
        write!(
            out,
            "v {side} {i} {:.17e} {:.17e} {:.17e} ",
            point.x, point.y, point.z
        )?;
        match source {
            VertexSource::Original(v) => writeln!(out, "o {v}")?,
            VertexSource::Edge { vertices, fraction } => {
                writeln!(out, "e {} {} {:.17e}", vertices[0], vertices[1], fraction)?
            }
            VertexSource::CellInterior { cell, weights } => writeln!(
                out,
                "i {cell} {:.17e} {:.17e} {:.17e} {:.17e}",
                weights[0], weights[1], weights[2], weights[3]
            )?,
        }
    }
    for (i, (cell, parent)) in domain
        .mesh()
        .cells()
        .iter()
        .zip(domain.source_cells())
        .enumerate()
    {
        writeln!(
            out,
            "c {side} {i} {} {} {} {} {parent}",
            cell[0], cell[1], cell[2], cell[3]
        )?;
    }
    for (i, (face, source)) in domain
        .mesh()
        .boundary_faces()
        .iter()
        .zip(domain.boundary_sources())
        .enumerate()
    {
        let v = face.vertices();
        match source {
            BoundarySource::OriginalFace(id) => {
                writeln!(out, "b {side} {i} {} {} {} o {id}", v[0], v[1], v[2])?
            }
            BoundarySource::CutCap => writeln!(out, "b {side} {i} {} {} {} cap", v[0], v[1], v[2])?,
        }
    }
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let points = [
        [0., 0., 0.],
        [1., 0., 0.],
        [1., 1., 0.],
        [0., 1., 0.],
        [0., 0., 1.],
        [1., 0., 1.],
        [1., 1., 1.],
        [0., 1., 1.],
    ];
    let cells = vec![
        [0, 1, 2, 6],
        [0, 2, 3, 6],
        [0, 3, 7, 6],
        [0, 7, 4, 6],
        [0, 4, 5, 6],
        [0, 5, 1, 6],
    ];
    let input = TetrahedralMesh::new(
        points.map(|p| Point3::new(p[0], p[1], p[2])).to_vec(),
        cells,
        Default::default(),
        || false,
    )?;
    let n = 1. / 3_f64.sqrt();
    let result = cut_mesh(
        &input,
        [1.37, 0., 0.],
        [n, n, n],
        Default::default(),
        Default::default(),
        || false,
    )?;
    let mut out = BufWriter::new(io::stdout().lock());
    emit(&mut out, "positive", &result.positive)?;
    emit(&mut out, "negative", &result.negative)?;
    out.flush()?;
    Ok(())
}
