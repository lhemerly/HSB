//! Convert a closed, triangulated VTP to a TetGen PLC without remeshing.
//! Research use only; this does not establish anatomical validity.
use hemo_geom::{HalfEdgeMesh, Point3};
use hemo_io::{BufferMeshParser, GeometryUnits, Limits, MeshFormat, MeshParser, ParseOptions};
use std::{
    error::Error,
    fs::OpenOptions,
    io::{BufWriter, Read, Write},
    path::Path,
};

fn main() -> Result<(), Box<dyn Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 3 {
        return Err(
            "usage: surface_to_smesh INPUT.vtp METRES_PER_SOURCE_UNIT NEW_OUTPUT.smesh".into(),
        );
    }
    let scale: f64 = args[1].to_str().ok_or("invalid scale")?.parse()?;
    if !scale.is_finite() || scale <= 0.0 {
        return Err("positive finite source-to-metre scale required".into());
    }
    let mut input = zeroize::Zeroizing::new(Vec::new());
    std::fs::File::open(&args[0])?
        .take(Limits::default().input_bytes as u64 + 1)
        .read_to_end(&mut input)?;
    let parsed = BufferMeshParser.parse(
        MeshFormat::Vtp,
        &input,
        ParseOptions {
            units: GeometryUnits::Metres,
            limits: Limits::default(),
        },
    )?;
    let vertices = parsed
        .vertices()
        .iter()
        .map(|p| Point3::from(p.coords * scale))
        .collect();
    let surface = HalfEdgeMesh::new(parsed.with_vertices(vertices)?)?;
    if !surface.is_closed() {
        return Err("input surface is not closed".into());
    }
    let signed_volume = surface.signed_volume_m3()?;
    if !signed_volume.is_finite() || signed_volume <= 0.0 {
        return Err("invalid signed surface volume".into());
    }
    let mesh = surface.mesh();
    let mut options = OpenOptions::new();
    options.write(true).create_new(true);
    #[cfg(unix)]
    {
        use std::os::unix::fs::OpenOptionsExt;
        options.mode(0o600);
    }
    let mut out = BufWriter::new(options.open(Path::new(&args[2]))?);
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
    println!(
        "Converted {} vertices and {} triangles; signed volume {:.9e} m3",
        mesh.vertices().len(),
        mesh.triangles().len(),
        signed_volume
    );
    Ok(())
}
