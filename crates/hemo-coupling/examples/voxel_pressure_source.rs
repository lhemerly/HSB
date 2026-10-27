//! Exploratory strict candidate mapping for the archived 192-cubed development mesh.
use hemo_coupling::voxel_pressure_map::{
    ClassifiedLinks, MappingOptions, Rejection, map_pressure_nodes,
};
use hemo_geom::voxel_links::{
    BoundaryLink, Classification as B, FaceLabel, FluidLink, FluidLinkClassification as F,
};
use hemo_solver_3d::Config;
use serde_json::{Value, json};
use std::{
    fs::{self, File, OpenOptions},
    io::{BufWriter, Read, Write},
    path::Path,
    time::Instant,
};
fn read(p: &Path, limit: u64) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let mut b = Vec::new();
    File::open(p)?.take(limit + 1).read_to_end(&mut b)?;
    if b.len() as u64 > limit {
        return Err("input limit".into());
    }
    Ok(b)
}
fn writer(p: &Path) -> Result<BufWriter<File>, std::io::Error> {
    Ok(BufWriter::new(
        OpenOptions::new().write(true).create_new(true).open(p)?,
    ))
}
fn reason(r: Option<Rejection>) -> &'static str {
    match r {
        None => "admitted",
        Some(Rejection::OuterGrid) => "outer_grid",
        Some(Rejection::MultiplePorts) => "multiple_ports",
        Some(Rejection::MixedOrUnresolved) => "mixed_or_unresolved",
        Some(Rejection::NoAxis) => "no_axis",
        Some(Rejection::MultipleAxes) => "multiple_axes",
    }
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 3 {
        return Err("usage: voxel_pressure_source GRID_DIR FACE_LABELS.u32 NEW_OUTPUT_DIR".into());
    }
    let input = Path::new(&args[0]);
    let out = Path::new(&args[2]);
    fs::create_dir(out)?;
    let start = Instant::now();
    let n = 192usize;
    let mask = read(&input.join("mask.u8"), 8_000_000)?;
    if mask.len() != n * n * n {
        return Err("mask length".into());
    }
    let face_bytes = read(Path::new(&args[1]), 4_000_000)?;
    if face_bytes.len() % 16 != 0 {
        return Err("face-label record length".into());
    }
    let mut labels = Vec::new();
    for r in face_bytes.chunks_exact(16) {
        let p = u32::from_le_bytes(r[12..16].try_into()?);
        labels.push(match p {
            1 => FaceLabel::Wall,
            2..=27 => FaceLabel::Port(p),
            _ => return Err("face label".into()),
        });
    }
    let bb = read(&input.join("boundary.bin"), 20_000_000)?;
    if bb.len() % 20 != 0 {
        return Err("boundary length".into());
    }
    let mut boundary = Vec::with_capacity(bb.len() / 20);
    for r in bb.chunks_exact(20) {
        let c = match r[7] {
            1 => B::Label(FaceLabel::Wall),
            2..=27 => B::Label(FaceLabel::Port(r[7] as u32)),
            28 => B::NoHit,
            29 => B::Parallel,
            30 => B::Endpoint,
            31 => B::ConflictingLabels,
            32 => B::MultipleCrossings,
            33 => B::Unspecified,
            34 => B::OuterGrid,
            _ => return Err("boundary class".into()),
        };
        let face = u32::from_le_bytes(r[8..12].try_into()?);
        let frac = f64::from_le_bytes(r[12..20].try_into()?);
        boundary.push(BoundaryLink {
            voxel_index: u32::from_le_bytes(r[..4].try_into()?) as usize,
            direction: [r[4] as i8, r[5] as i8, r[6] as i8],
            classification: c,
            face: (face != u32::MAX).then_some(face as usize),
            fraction: (frac != -1.).then_some(frac),
        });
    }
    let fb = read(&input.join("fluid.bin"), 20_000_000)?;
    if fb.len() % 8 != 0 {
        return Err("fluid length".into());
    }
    let mut fluid = Vec::with_capacity(fb.len() / 8);
    for r in fb.chunks_exact(8) {
        let c = match r[7] {
            0 => F::Clear,
            1 => F::BoundaryHit,
            2 => F::Endpoint,
            3 => F::Parallel,
            4 => F::PeriodicWrap,
            _ => return Err("fluid class".into()),
        };
        fluid.push(FluidLink {
            voxel_index: u32::from_le_bytes(r[..4].try_into()?) as usize,
            direction: [r[4] as i8, r[5] as i8, r[6] as i8],
            classification: c,
        });
    }
    let report: Value = serde_json::from_slice(&read(&input.join("report.json"), 1_000_000)?)?;
    let h = report["spacing_m"].as_f64().ok_or("spacing")?;
    let dt = 0.3 * h * h / (3. * (0.004 / 1060.));
    let cfg = Config {
        dimensions: [n; 3],
        spacing_m: h,
        timestep_s: dt,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let mapping = map_pressure_nodes(
        cfg,
        &mask,
        ClassifiedLinks {
            boundary: &boundary,
            fluid: &fluid,
            face_labels: &labels,
        },
        MappingOptions {
            port_ids: &(2..=27).collect::<Vec<_>>(),
            minimum_nodes_per_port: 4,
            limits: Default::default(),
        },
        || false,
    )?;
    let mut f = writer(&out.join("augmented-mask.u8"))?;
    f.write_all(&mapping.augmented_mask)?;
    f.flush()?;
    let mut f = writer(&out.join("barriers.u32"))?;
    for &v in &mapping.blocked_links {
        f.write_all(&v.to_le_bytes())?;
    }
    f.flush()?;
    let mut f = writer(&out.join("nodes.u32"))?;
    for v in &mapping.nodes {
        for x in [v.dense_index, v.adjacent_interior_dense_index, v.port_id] {
            f.write_all(&x.to_le_bytes())?;
        }
    }
    f.flush()?;
    let candidates:Vec<_>=mapping.candidates.iter().map(|c|json!({"dense_index":c.dense_index,"port_ids":c.port_ids,"reason":reason(c.reason),"interior_dense_index":c.interior_dense_index,"incident_links":c.incident_links})).collect();
    let ports:Vec<_>=mapping.ports.iter().map(|p|json!({"port_id":p.port_id,"candidate_nodes":p.candidate_nodes,"admitted_nodes":p.admitted_nodes,"meets_minimum":p.meets_minimum})).collect();
    let result = json!({"schema":"voxel-pressure-source-mapping-v1","grid":n,"minimum_nodes_per_port":4,"original_fluid_centers":mask.iter().filter(|&&v|v==1).count(),"admitted_nodes":mapping.nodes.len(),"original_blocked_pairs":mapping.original_blocked_pairs,"pressure_domain_available":mapping.pressure_domain.is_some(),"ports":ports,"candidates":candidates,"wall_s":start.elapsed().as_secs_f64()});
    serde_json::to_writer_pretty(writer(&out.join("report.json"))?, &result)?;
    println!(
        "candidate_nodes={} admitted={} domain_available={}",
        mapping.candidates.len(),
        mapping.nodes.len(),
        mapping.pressure_domain.is_some()
    );
    Ok(())
}
