//! Analyze archived classified links; does not certify mesh intersections.
use hemo_geom::{
    voxel_links::{
        BoundaryLink, Classification as B, FaceLabel, FluidLink, FluidLinkClassification as F,
    },
    voxel_port_graph::{Limits, analyze},
};
use serde_json::json;
use std::{
    fs::{self, OpenOptions},
    io::{Read, Write},
    path::Path,
};
fn read(path: &Path, limit: u64) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let mut b = Vec::new();
    fs::File::open(path)?.take(limit + 1).read_to_end(&mut b)?;
    if b.len() as u64 > limit {
        return Err("input limit".into());
    }
    Ok(b)
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let a: Vec<_> = std::env::args_os().skip(1).collect();
    if a.len() != 3 {
        return Err("usage: voxel_port_connectivity INPUT_DIR GRID NEW_OUTPUT_DIR".into());
    }
    let n: usize = a[1].to_str().ok_or("grid")?.parse()?;
    if ![48, 72, 96, 144].contains(&n) {
        return Err("undeclared grid".into());
    }
    let input = Path::new(&a[0]);
    let out = Path::new(&a[2]);
    fs::create_dir(out)?;
    let mask = read(&input.join("mask.u8"), 4_000_000)?;
    let fb = read(&input.join("fluid.bin"), 80_000_000)?;
    let bb = read(&input.join("boundary.bin"), 200_000_000)?;
    if fb.len() % 8 != 0 || bb.len() % 20 != 0 {
        return Err("record length".into());
    }
    let mut fluid = Vec::with_capacity(fb.len() / 8);
    for c in fb.chunks_exact(8) {
        let voxel_index = u32::from_le_bytes(c[..4].try_into()?) as usize;
        let direction = [c[4] as i8, c[5] as i8, c[6] as i8];
        let classification = match c[7] {
            0 => F::Clear,
            1 => F::BoundaryHit,
            2 => F::Endpoint,
            3 => F::Parallel,
            4 => F::PeriodicWrap,
            _ => return Err("fluid class".into()),
        };
        fluid.push(FluidLink {
            voxel_index,
            direction,
            classification,
        });
    }
    let mut boundary = Vec::with_capacity(bb.len() / 20);
    for c in bb.chunks_exact(20) {
        let voxel_index = u32::from_le_bytes(c[..4].try_into()?) as usize;
        let direction = [c[4] as i8, c[5] as i8, c[6] as i8];
        let classification = match c[7] {
            1 => B::Label(FaceLabel::Wall),
            2..=27 => B::Label(FaceLabel::Port(c[7] as u32)),
            28 => B::NoHit,
            29 => B::Parallel,
            30 => B::Endpoint,
            31 => B::ConflictingLabels,
            32 => B::MultipleCrossings,
            33 => B::Unspecified,
            34 => B::OuterGrid,
            _ => return Err("boundary class".into()),
        };
        let face = u32::from_le_bytes(c[8..12].try_into()?);
        let frac = f64::from_le_bytes(c[12..20].try_into()?);
        let face = (face != u32::MAX).then_some(face as usize);
        let fraction = (frac != -1.).then_some(frac);
        boundary.push(BoundaryLink {
            voxel_index,
            direction,
            classification,
            face,
            fraction,
        });
    }
    let graph = analyze(
        &mask,
        [n; 3],
        &fluid,
        &boundary,
        &(2..=27).collect::<Vec<_>>(),
        Limits {
            maximum_voxels: 3_500_000,
            maximum_links: 4_000_000,
        },
        || false,
    )?;
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(out.join("components.u32"))?;
    for id in graph.component_by_voxel {
        file.write_all(&id.map_or(u32::MAX, |v| v as u32).to_le_bytes())?;
    }
    file.flush()?;
    let components:Vec<_>=graph.components.iter().map(|c|json!({"first_voxel":c.first_voxel,"centers":c.centers,"unresolved_boundary_links":c.unresolved_boundary_links,"ports":c.ports.iter().map(|p|json!({"port_id":p.port_id,"links":p.links,"centers":p.centers})).collect::<Vec<_>>()})).collect();
    let ports:Vec<_>=graph.ports.iter().map(|p|json!({"port_id":p.port_id,"components":p.components,"links":p.links,"centers":p.centers})).collect();
    let report = json!({"schema":"voxel-port-connectivity-v1","grid":n,"components":components,"ports":ports});
    serde_json::to_writer_pretty(
        OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(out.join("report.json"))?,
        &report,
    )?;
    println!(
        "grid={n} components={} absent={} split={}",
        graph.components.len(),
        graph
            .ports
            .iter()
            .filter(|p| p.components.is_empty())
            .count(),
        graph
            .ports
            .iter()
            .filter(|p| p.components.len() > 1)
            .count()
    );
    Ok(())
}
