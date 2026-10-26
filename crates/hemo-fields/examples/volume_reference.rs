//! Imported CFD -> SI geometry/fields -> existing postprocessing and port APIs.
//! A research workflow with caller-declared scales, never a 3D inference solver.
use hemo_core::{
    DynamicViscosity, Pressure, Velocity,
    blood::ViscosityModel,
    uom::si::{dynamic_viscosity::pascal_second, pressure::pascal, velocity::meter_per_second},
};
use hemo_fields::{
    FieldLimits, VolumeFields,
    ports::{BoundaryPartition, BoundaryRole, PortLimits},
};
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
    source_units_status: String,
    metres_per_source_unit: f64,
    velocity_to_m_s: f64,
    pressure_to_pa: f64,
    viscosity_pa_s: f64,
    wall_label: u32,
    /// Lexicographically sorted unoriented volume vertex triplets, then label.
    boundary_faces: Vec<[u32; 4]>,
    snapshots: Vec<Snapshot>,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Snapshot {
    id: String,
    velocity_array: String,
    pressure_array: String,
}
fn read(path: &Path, maximum: usize) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let mut bytes = Vec::new();
    File::open(path)?
        .take(maximum as u64 + 1)
        .read_to_end(&mut bytes)?;
    if bytes.len() > maximum {
        return Err("input byte limit".into());
    }
    Ok(bytes)
}
fn binary(path: &Path, values: impl IntoIterator<Item = f64>) -> std::io::Result<()> {
    let mut output = BufWriter::new(File::create(path)?);
    for v in values {
        output.write_all(&v.to_le_bytes())?;
    }
    output.flush()
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() != 3 {
        return Err("usage: volume_reference INPUT.vtu REQUEST.json NEW_OUTPUT_DIRECTORY".into());
    }
    let request: Request = serde_json::from_slice(&read(Path::new(&args[1]), 16_000_000)?)?;
    if request.schema != "hemo-volume-reference-observations-v1"
        || request.source_units_status != "declared_unverified"
        || request.snapshots.is_empty()
        || request.snapshots.len() > 80
        || [
            request.metres_per_source_unit,
            request.velocity_to_m_s,
            request.pressure_to_pa,
            request.viscosity_pa_s,
        ]
        .iter()
        .any(|s| !s.is_finite() || *s <= 0.0)
        || request.snapshots.iter().enumerate().any(|(i, s)| {
            s.id.is_empty()
                || s.id.len() > 64
                || request.snapshots[..i].iter().any(|p| p.id == s.id)
        })
    {
        return Err("invalid research field request".into());
    }
    let out = Path::new(&args[2]);
    if out.exists() {
        return Err("output directory must not exist".into());
    }
    let selections: Vec<_> = request
        .snapshots
        .iter()
        .flat_map(|s| {
            [
                PointArrayRequest {
                    name: &s.velocity_array,
                    components: 3,
                },
                PointArrayRequest {
                    name: &s.pressure_array,
                    components: 1,
                },
            ]
        })
        .collect();
    let bytes = read(Path::new(&args[0]), VtuLimits::default().input_bytes)?;
    let start = Instant::now();
    let source = read_tetrahedral(&bytes, &selections, VtuLimits::default(), || false)?;
    let volume = source.into_si(
        request.metres_per_source_unit,
        VolumeLimits::default(),
        || false,
    )?;
    let mesh = &volume.mesh;
    if request.boundary_faces.len() != mesh.boundary_faces().len() {
        return Err("boundary count mismatch".into());
    }
    let mut roles = Vec::with_capacity(request.boundary_faces.len());
    for (supplied, face) in request.boundary_faces.iter().zip(mesh.boundary_faces()) {
        let mut ids = face.vertices();
        ids.sort_unstable();
        if supplied[..3] != ids {
            return Err("exact boundary vertex correspondence required".into());
        }
        roles.push(if supplied[3] == request.wall_label {
            BoundaryRole::Wall
        } else {
            BoundaryRole::Port(supplied[3])
        });
    }
    let partition = BoundaryPartition::new(mesh, roles, PortLimits::default(), || false)?;
    let admission_seconds = start.elapsed().as_secs_f64();
    let viscosity = ViscosityModel::Newtonian {
        viscosity: DynamicViscosity::new::<pascal_second>(request.viscosity_pa_s),
    };
    viscosity.validate()?;
    std::fs::create_dir(out)?;
    let mut rows = Vec::new();
    for (index, snapshot) in request.snapshots.iter().enumerate() {
        let tick = Instant::now();
        let velocity: Vec<[Velocity; 3]> = volume.point_arrays()[2 * index]
            .values()
            .as_chunks::<3>()
            .0
            .iter()
            .map(|u| u.map(|v| Velocity::new::<meter_per_second>(v * request.velocity_to_m_s)))
            .collect();
        let pressure: Vec<_> = volume.point_arrays()[2 * index + 1]
            .values()
            .iter()
            .map(|&p| Pressure::new::<pascal>(p * request.pressure_to_pa))
            .collect();
        let fields = VolumeFields::evaluate(
            mesh,
            &velocity,
            Some(&pressure),
            viscosity,
            FieldLimits::default(),
            || false,
        )?;
        let observation = partition.observe(&velocity, &pressure, || false)?;
        let d = fields.diagnostics();
        let ports: Vec<_> = observation
            .ports()
            .iter()
            .map(|p| {
                json!({"id":p.id,"area_m2":p.area_m2,
            "outward_flow_m3_s":p.outward_flow_m3_s,"area_mean_pressure_pa":p.area_mean_pressure_pa,
            "outward_pressure_power_w":p.outward_pressure_power_w})
            })
            .collect();
        let row = json!({"id":snapshot.id,"volume_m3":d.volume_m3,
            "integrated_divergence_m3_s":d.integrated_divergence_m3_s,
            "maximum_absolute_divergence_per_second":d.maximum_absolute_divergence_per_second,
            "divergence_theorem_residual_m3_s":d.divergence_theorem_residual_m3_s,
            "net_outward_flow_m3_s":observation.net_outward_flow_m3_s(),
            "net_outward_pressure_power_w":observation.net_outward_pressure_power_w(),
            "wall_outward_flow_m3_s":observation.wall().outward_flow_m3_s,
            "wall_maximum_nodal_normal_speed_m_s":observation.wall().maximum_nodal_normal_speed_m_s,
            "ports":ports,"field_and_port_seconds":tick.elapsed().as_secs_f64()});
        if index == 0 {
            binary(
                &out.join("first-gradient.f64"),
                fields
                    .cells()
                    .iter()
                    .flat_map(|c| c.velocity_gradient_per_second.into_iter().flatten()),
            )?;
            binary(
                &out.join("first-boundary-traction.f64"),
                fields
                    .boundary()
                    .iter()
                    .flat_map(|f| f.fluid_on_exterior_tangential_traction_pa),
            )?;
        }
        rows.push(row);
    }
    let report = json!({"schema":request.schema,"source_units_status":request.source_units_status,
        "physical_units_verified":false,"timestamps_verified":false,"full_system_complete":false,
        "points":mesh.vertices_m().len(),"tetrahedra":mesh.cells().len(),"boundary_faces":mesh.boundary_faces().len(),
        "admission_seconds":admission_seconds,"snapshots":rows});
    std::fs::write(
        out.join("observations.json"),
        serde_json::to_vec_pretty(&report)?,
    )?;
    println!(
        "Processed {} snapshots on {} tetrahedra; declared scales only.",
        rows.len(),
        mesh.cells().len()
    );
    Ok(())
}
