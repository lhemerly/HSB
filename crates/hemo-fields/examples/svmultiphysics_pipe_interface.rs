//! Research admission of an explicitly tagged, matching pipe interface.
//! This checks geometry and transfer only; it does not run or validate FSI.
use hemo_coupling::surface_motion::{FaceMapping, SurfaceMotion};
use hemo_geom::volume::{TetrahedralMesh, VolumeLimits};
use hemo_io::vtu::{VtuLimits, read_tetrahedral};
use serde::Deserialize;
use serde_json::json;
use std::{collections::BTreeMap, fs, io, io::Read, path::Path};

#[derive(Deserialize)]
struct BoundaryTags {
    interface: Vec<[u32; 3]>,
}

fn invalid(message: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, message)
}

fn bounded_read(path: &Path, maximum: usize) -> io::Result<Vec<u8>> {
    let mut data = Vec::new();
    fs::File::open(path)?
        .take(maximum as u64 + 1)
        .read_to_end(&mut data)?;
    if data.len() > maximum {
        return Err(invalid("input exceeds example byte limit"));
    }
    Ok(data)
}

fn load_mesh(path: &Path) -> Result<TetrahedralMesh, Box<dyn std::error::Error>> {
    let data = bounded_read(path, 64_000_000)?;
    let source = read_tetrahedral(&data, &[], VtuLimits::default(), || false)?;
    // This numerical probe treats one source unit as one metre solely to
    // satisfy the SI geometry interface. It does not establish physical units.
    Ok(source.into_si(1.0, VolumeLimits::default(), || false)?.mesh)
}

fn key(mut face: [u32; 3]) -> [u32; 3] {
    face.sort_unstable();
    face
}

fn tagged_faces(
    mesh: &TetrahedralMesh,
    path: &Path,
) -> Result<Vec<usize>, Box<dyn std::error::Error>> {
    let tags: BoundaryTags = serde_json::from_slice(&bounded_read(path, 16_000_000)?)?;
    if tags.interface.is_empty() || tags.interface.len() > 333_333 {
        return Err(invalid("interface size").into());
    }
    let index: BTreeMap<_, _> = mesh
        .boundary_faces()
        .iter()
        .enumerate()
        .map(|(i, face)| (key(face.vertices()), i))
        .collect();
    let mut seen = std::collections::BTreeSet::new();
    tags.interface
        .into_iter()
        .map(|triangle| {
            let face = *index
                .get(&key(triangle))
                .ok_or(invalid("tag is not a boundary face"))?;
            if !seen.insert(face) {
                return Err(invalid("duplicate interface face").into());
            }
            Ok(face)
        })
        .collect()
}

fn coord(mesh: &TetrahedralMesh, vertex: u32) -> [u64; 3] {
    let p = mesh.vertices_m()[vertex as usize];
    [p.x.to_bits(), p.y.to_bits(), p.z.to_bits()]
}

fn face_coords(mesh: &TetrahedralMesh, face: usize) -> [[u64; 3]; 3] {
    let mut result = mesh.boundary_faces()[face]
        .vertices()
        .map(|v| coord(mesh, v));
    result.sort_unstable();
    result
}

fn field(p: hemo_geom::Point3<f64>) -> [f64; 3] {
    [p.x + 2.0 * p.y, p.y - p.z, p.z + p.x]
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 5 {
        return Err("usage: svmultiphysics_pipe_interface FLUID.vtu FLUID_TAGS.json SOLID.vtu SOLID_TAGS.json NEW_REPORT.json".into());
    }
    let fluid = load_mesh(Path::new(&args[0]))?;
    let solid = load_mesh(Path::new(&args[2]))?;
    let fluid_faces = tagged_faces(&fluid, Path::new(&args[1]))?;
    let solid_faces = tagged_faces(&solid, Path::new(&args[3]))?;
    if fluid_faces.len() != solid_faces.len() {
        return Err(invalid("interface count mismatch").into());
    }
    let mut solid_by_geometry = BTreeMap::new();
    for &face in &solid_faces {
        if solid_by_geometry
            .insert(face_coords(&solid, face), face)
            .is_some()
        {
            return Err(invalid("duplicate solid interface geometry").into());
        }
    }
    let mut mapping = Vec::with_capacity(fluid_faces.len());
    for &fluid_face in &fluid_faces {
        let solid_face = solid_by_geometry
            .remove(&face_coords(&fluid, fluid_face))
            .ok_or(invalid("unmatched interface triangle"))?;
        let solid_vertices = solid.boundary_faces()[solid_face].vertices();
        let mut weights = [[0.0; 3]; 3];
        for (i, v) in fluid.boundary_faces()[fluid_face]
            .vertices()
            .iter()
            .enumerate()
        {
            let position = coord(&fluid, *v);
            let j = solid_vertices
                .iter()
                .position(|&s| coord(&solid, s) == position)
                .ok_or(invalid("unmatched interface vertex"))?;
            weights[i][j] = 1.0;
        }
        mapping.push(FaceMapping {
            fluid_face,
            structural_face: solid_face,
            structural_weights_at_fluid_vertices: weights,
        });
    }
    if !solid_by_geometry.is_empty() {
        return Err(invalid("unmatched solid faces").into());
    }
    let interface = SurfaceMotion::new(&fluid, &solid, &mapping, 1e-10, 0.999_999, || false)?;
    let values: Vec<_> = solid.vertices_m().iter().copied().map(field).collect();
    let interpolated = interface.interpolate(&values)?;
    let mut maximum_error = 0.0_f64;
    for (&vertex, value) in interface.fluid_vertices().iter().zip(&interpolated) {
        let expected = field(fluid.vertices_m()[vertex]);
        for k in 0..3 {
            maximum_error = maximum_error.max((value[k] - expected[k]).abs());
        }
    }
    if maximum_error > 1e-12 {
        return Err(invalid("linear interpolation mismatch").into());
    }
    // Dimensionless synthetic values exercise the transpose transfer and
    // virtual-work identity; they are not physiological forces or velocities.
    let fluid_forces: Vec<_> = interface
        .fluid_vertices()
        .iter()
        .map(|&v| {
            let p = fluid.vertices_m()[v];
            [1.0 + p.x, 0.5 - p.y, 0.25 + 0.1 * p.z]
        })
        .collect();
    let solid_forces = interface.distribute_vertex_forces(&fluid_forces)?;
    let fluid_work: f64 = fluid_forces
        .iter()
        .zip(&interpolated)
        .map(|(force, velocity)| (0..3).map(|k| force[k] * velocity[k]).sum::<f64>())
        .sum();
    let solid_work: f64 = solid_forces
        .iter()
        .zip(&values)
        .map(|(force, velocity)| (0..3).map(|k| force[k] * velocity[k]).sum::<f64>())
        .sum();
    let work_error = (fluid_work - solid_work).abs();
    if work_error > 1e-11 * fluid_work.abs().max(solid_work.abs()).max(1.0) {
        return Err(invalid("interface virtual work mismatch").into());
    }
    let mut force_error = 0.0_f64;
    for k in 0..3 {
        let source: f64 = fluid_forces.iter().map(|force| force[k]).sum();
        let destination: f64 = solid_forces.iter().map(|force| force[k]).sum();
        force_error = force_error.max((source - destination).abs());
        if (source - destination).abs() > 1e-11 * source.abs().max(destination.abs()).max(1.0) {
            return Err(invalid("interface total force mismatch").into());
        }
    }
    let report = json!({"schema":"heart-svmultiphysics-pipe-interface-v1", "matched_interface_faces": mapping.len(),
        "matched_fluid_vertices":interface.fluid_vertices().len(), "maximum_linear_field_error": maximum_error,
        "synthetic_virtual_work_difference":work_error, "synthetic_maximum_force_balance_error":force_error,
        "source_coordinate_scale_for_probe":1.0, "physical_units_verified":false,
        "simulation_run":false, "scientific_acceptance":false});
    let output = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&args[4])?;
    serde_json::to_writer_pretty(output, &report)?;
    Ok(())
}
