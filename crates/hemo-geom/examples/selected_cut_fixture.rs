//! Export a synthetic U-shaped connected mesh with one selected planar cut.
use std::{
    collections::BTreeMap,
    io::{self, BufWriter, Write},
};

use hemo_geom::{
    Point3,
    tetra_conforming_cut::{BoundarySource, SelectedCutPlane, VertexSource, cut_selected},
    volume::TetrahedralMesh,
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut ids = BTreeMap::new();
    let mut points = Vec::new();
    let mut cells = Vec::new();
    for x in 0..3 {
        for y in 0..3 {
            if x == 1 && y != 2 {
                continue;
            }
            for axes in [
                [0, 1, 2],
                [0, 2, 1],
                [1, 0, 2],
                [1, 2, 0],
                [2, 0, 1],
                [2, 1, 0],
            ] {
                let mut xyz = [x, y, 0];
                let mut cell = [0; 4];
                for i in 0..4 {
                    if i > 0 {
                        xyz[axes[i - 1]] += 1;
                    }
                    let next = points.len() as u32;
                    cell[i] = *ids.entry(xyz).or_insert_with(|| {
                        points.push(Point3::new(xyz[0] as f64, xyz[1] as f64, xyz[2] as f64));
                        next
                    });
                }
                cells.push(cell);
            }
        }
    }
    let mesh = TetrahedralMesh::new(points, cells, Default::default(), || false)?;
    let seed = mesh
        .cells()
        .iter()
        .position(|cell| {
            let p = cell.map(|v| mesh.vertices_m()[v as usize]);
            p.iter().all(|v| v.x <= 1.)
                && p.iter().any(|v| v.y < 0.3)
                && p.iter().any(|v| v.y > 0.3)
        })
        .ok_or("no seed")? as u32;
    let result = cut_selected(
        &mesh,
        SelectedCutPlane {
            origin_m: [0.5, 0.3, 0.5],
            normal: [0., 1., 0.],
            disk_radius_m: 0.8,
        },
        seed,
        Default::default(),
        Default::default(),
        || false,
    )?;
    let mut out = BufWriter::new(io::stdout().lock());
    writeln!(out, "seed {seed}")?;
    for (i, p) in mesh.vertices_m().iter().enumerate() {
        writeln!(out, "v source {i} {:.17e} {:.17e} {:.17e}", p.x, p.y, p.z)?;
    }
    for (i, c) in mesh.cells().iter().enumerate() {
        writeln!(out, "c source {i} {} {} {} {}", c[0], c[1], c[2], c[3])?;
    }
    for &id in result.selected_cells() {
        writeln!(out, "s {id}")?;
    }
    for (side, domain) in result.domains().iter().enumerate() {
        for (i, (p, source)) in domain
            .mesh()
            .vertices_m()
            .iter()
            .zip(domain.vertex_sources())
            .enumerate()
        {
            write!(out, "v d{side} {i} {:.17e} {:.17e} {:.17e} ", p.x, p.y, p.z)?;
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
        for (i, (c, parent)) in domain
            .mesh()
            .cells()
            .iter()
            .zip(domain.source_cells())
            .enumerate()
        {
            writeln!(
                out,
                "c d{side} {i} {} {} {} {} {parent}",
                c[0], c[1], c[2], c[3]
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
                    writeln!(out, "b d{side} {i} {} {} {} o {id}", v[0], v[1], v[2])?
                }
                BoundarySource::CutCap => {
                    writeln!(out, "b d{side} {i} {} {} {} cap", v[0], v[1], v[2])?
                }
            }
        }
    }
    for p in result.cap_pairs() {
        writeln!(
            out,
            "p {} {} {} {}",
            p.positive.domain,
            p.positive.boundary_face,
            p.negative.domain,
            p.negative.boundary_face
        )?;
    }
    out.flush()?;
    Ok(())
}
