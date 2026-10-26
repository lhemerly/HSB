//! Reproducible face-flux projection on synthetic or explicitly scaled VTU data.
#[allow(dead_code)]
#[path = "../tests/support/mod.rs"]
mod support;
use hemo_core::{
    Velocity, VolumeRate,
    uom::si::{velocity::meter_per_second, volume_rate::cubic_meter_per_second},
};
use hemo_fields::conservative_flux::{BoundaryFlux, ConservativeFlux, FluxTopology};
use hemo_geom::volume::TetrahedralMesh;
use hemo_io::vtu::{PointArrayRequest, VtuLimits, read_tetrahedral};
use serde::Deserialize;
use serde_json::json;
use std::{
    collections::{BTreeMap, BTreeSet},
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
    velocity_array: String,
    boundary_faces: Vec<[u32; 4]>,
    boundaries: Vec<Rule>,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Rule {
    label: u32,
    condition: Condition,
}
#[derive(Deserialize, Clone, Copy)]
#[serde(rename_all = "snake_case")]
enum Condition {
    Zero,
    PreserveInput,
    Correctable,
}

fn read(path: &Path, limit: usize) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let mut bytes = Vec::new();
    File::open(path)?
        .take(limit as u64 + 1)
        .read_to_end(&mut bytes)?;
    if bytes.len() > limit {
        return Err("input byte limit".into());
    }
    Ok(bytes)
}
fn binary<const N: usize>(
    path: &Path,
    values: impl Iterator<Item = [u8; N]>,
) -> std::io::Result<()> {
    let mut file = BufWriter::new(File::create(path)?);
    for v in values {
        file.write_all(&v)?;
    }
    file.flush()
}
fn emit(
    path: &Path,
    u: &[[Velocity; 3]],
    bc: &[BoundaryFlux],
    result: &ConservativeFlux<'_, '_>,
    seconds: f64,
    extra: serde_json::Value,
) -> Result<(), Box<dyn std::error::Error>> {
    std::fs::create_dir(path)?;
    let topology = result.topology();
    let mesh = topology.mesh();
    binary(
        &path.join("positions.f64"),
        mesh.vertices_m()
            .iter()
            .flat_map(|p| [p.x, p.y, p.z])
            .map(f64::to_le_bytes),
    )?;
    binary(
        &path.join("cells.u32"),
        mesh.cells().iter().flatten().copied().map(u32::to_le_bytes),
    )?;
    binary(
        &path.join("velocity.f64"),
        u.iter().flatten().map(|v| v.value.to_le_bytes()),
    )?;
    binary(
        &path.join("boundary.f64"),
        bc.iter()
            .map(|v| match v {
                BoundaryFlux::Prescribed(q) => q.value,
                BoundaryFlux::Correctable => f64::NAN,
            })
            .map(f64::to_le_bytes),
    )?;
    binary(
        &path.join("face-vertices.u32"),
        topology
            .faces()
            .iter()
            .flat_map(|f| f.vertices)
            .map(u32::to_le_bytes),
    )?;
    binary(
        &path.join("face-indices.i32"),
        topology
            .faces()
            .iter()
            .flat_map(|f| {
                [
                    f.owner as i32,
                    f.neighbour.map_or(-1, |i| i as i32),
                    f.boundary_index.map_or(-1, |i| i as i32),
                ]
            })
            .map(i32::to_le_bytes),
    )?;
    binary(
        &path.join("face-geometry.f64"),
        topology
            .faces()
            .iter()
            .flat_map(|f| {
                [
                    f.area_m2,
                    f.weight_m,
                    f.outward_normal[0],
                    f.outward_normal[1],
                    f.outward_normal[2],
                ]
            })
            .map(f64::to_le_bytes),
    )?;
    for (name, values) in [
        ("initial.f64", result.initial_face_flows_m3_s()),
        ("corrected.f64", result.face_flows_m3_s()),
        ("balance.f64", result.cell_balances_m3_s()),
        ("potential.f64", result.correction_potential_m2_s()),
    ] {
        binary(
            &path.join(name),
            values.iter().copied().map(f64::to_le_bytes),
        )?;
    }
    let d = result.diagnostics();
    let report = json!({"schema":"hemo-conservative-flux-workflow-v1","points":mesh.vertices_m().len(),"cells":mesh.cells().len(),"faces":topology.faces().len(),"boundary_faces":bc.len(),
        "iterations":d.iterations,"face_visits":d.face_visits,"components":d.components,"closed_components":d.closed_components,
        "balance_tolerance_m3_s":d.balance_tolerance_m3_s,"maximum_initial_cell_balance_m3_s":d.maximum_initial_cell_balance_m3_s,
        "maximum_final_cell_balance_m3_s":d.maximum_final_cell_balance_m3_s,"maximum_free_face_correction_m3_s":d.maximum_free_face_correction_m3_s,
        "maximum_prescribed_boundary_change_m3_s":d.maximum_prescribed_boundary_change_m3_s,"weighted_correction_squared_m5_s2":d.weighted_correction_squared_m5_s2,
        "projection_seconds":seconds,"input":extra,"pressure_inferred":false,"nodal_velocity_modified":false,"momentum_solved":false,"full_coupling_complete":false,"scientific_acceptance":false});
    std::fs::write(
        path.join("result.json"),
        serde_json::to_vec_pretty(&report)?,
    )?;
    println!("{}", serde_json::to_string(&report)?);
    Ok(())
}
fn run(
    mesh: &TetrahedralMesh,
    u: &[[Velocity; 3]],
    bc: &[BoundaryFlux],
    path: &Path,
    extra: serde_json::Value,
) -> Result<(), Box<dyn std::error::Error>> {
    let topology = FluxTopology::new(mesh, Default::default(), || false)?;
    let start = Instant::now();
    let result = topology.project(u, bc, Default::default(), || false)?;
    emit(path, u, bc, &result, start.elapsed().as_secs_f64(), extra)
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.len() == 2 && args[0] == "fixture" {
        let out = Path::new(&args[1]);
        std::fs::create_dir(out)?;
        let mesh = support::grid(3);
        let u = support::velocity(&mesh, |p| [0.3 + 10. * p.x, 2. * p.y, -3. * p.z]);
        for kind in ["free", "closed", "mixed"] {
            let bc: Vec<_> = mesh
                .boundary_faces()
                .iter()
                .map(|f| match kind {
                    "free" => BoundaryFlux::Correctable,
                    "closed" => {
                        BoundaryFlux::Prescribed(VolumeRate::new::<cubic_meter_per_second>(0.))
                    }
                    _ => {
                        if f.outward_normal()[0] > 0.99 {
                            BoundaryFlux::Correctable
                        } else {
                            BoundaryFlux::Prescribed(VolumeRate::new::<cubic_meter_per_second>(
                                if f.outward_normal()[0] < -0.99 {
                                    -0.2 * f.area_m2()
                                } else {
                                    0.
                                },
                            ))
                        }
                    }
                })
                .collect();
            run(
                &mesh,
                &u,
                &bc,
                &out.join(kind),
                json!({"kind":"synthetic","condition":kind,"physical_units_verified":true}),
            )?;
        }
        return Ok(());
    }
    if args.len() != 3 {
        return Err(
            "usage: conservative_flux fixture NEW_DIRECTORY | INPUT.vtu REQUEST.json NEW_DIRECTORY"
                .into(),
        );
    }
    let request: Request = serde_json::from_slice(&read(Path::new(&args[1]), 16_000_000)?)?;
    if request.schema != "hemo-conservative-flux-request-v1"
        || request.source_units_status != "declared_unverified"
        || [request.metres_per_source_unit, request.velocity_to_m_s]
            .iter()
            .any(|v| !v.is_finite() || *v <= 0.)
    {
        return Err("invalid research flux request".into());
    }
    let out = Path::new(&args[2]);
    if out.exists() {
        return Err("output must not exist".into());
    }
    let rules: BTreeMap<_, _> = request
        .boundaries
        .iter()
        .map(|r| (r.label, r.condition))
        .collect();
    if rules.len() != request.boundaries.len() || rules.is_empty() {
        return Err("boundary rules must be nonempty and unique".into());
    }
    let input = read(Path::new(&args[0]), VtuLimits::default().input_bytes)?;
    let source = read_tetrahedral(
        &input,
        &[PointArrayRequest {
            name: &request.velocity_array,
            components: 3,
        }],
        Default::default(),
        || false,
    )?;
    let volume = source.into_si(request.metres_per_source_unit, Default::default(), || false)?;
    let mesh = &volume.mesh;
    let u: Vec<_> = volume.point_arrays()[0]
        .values()
        .as_chunks::<3>()
        .0
        .iter()
        .map(|v| v.map(|x| Velocity::new::<meter_per_second>(x * request.velocity_to_m_s)))
        .collect();
    if request.boundary_faces.len() != mesh.boundary_faces().len() {
        return Err("boundary count mismatch".into());
    }
    let mut used = BTreeSet::new();
    let mut bc = Vec::with_capacity(request.boundary_faces.len());
    for (supplied, f) in request.boundary_faces.iter().zip(mesh.boundary_faces()) {
        let mut ids = f.vertices();
        ids.sort_unstable();
        if supplied[..3] != ids {
            return Err("boundary identity mismatch".into());
        }
        used.insert(supplied[3]);
        let condition = rules
            .get(&supplied[3])
            .ok_or("missing explicit boundary rule")?;
        bc.push(match condition {
            Condition::Zero => {
                BoundaryFlux::Prescribed(VolumeRate::new::<cubic_meter_per_second>(0.))
            }
            Condition::Correctable => BoundaryFlux::Correctable,
            Condition::PreserveInput => {
                let mut flow = 0.;
                for (axis, normal) in f.outward_normal().iter().enumerate() {
                    flow += f
                        .vertices()
                        .iter()
                        .map(|&i| u[i as usize][axis].value / 3.)
                        .sum::<f64>()
                        * normal
                        * f.area_m2();
                }
                BoundaryFlux::Prescribed(VolumeRate::new::<cubic_meter_per_second>(flow))
            }
        });
    }
    if used.len() != rules.len() {
        return Err("unused boundary rule".into());
    }
    run(
        mesh,
        &u,
        &bc,
        out,
        json!({"kind":"imported_reference","velocity_array":request.velocity_array,"metres_per_source_unit":request.metres_per_source_unit,"velocity_to_m_s":request.velocity_to_m_s,"physical_units_verified":false,"timestamps_verified":false}),
    )
}
