//! Non-affine manufactured static elasticity, synthetic fixed-reference cubes.
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{Constraint, Material, Options, solve};
use serde_json::{Value, json};
use std::time::Instant;

const E: f64 = 1e6;
const NU: f64 = 0.3;
const K: f64 = 0.001;

fn cube(n: usize) -> hemo_core::Result<TetrahedralMesh> {
    let w = n + 1;
    let idx = |x: usize, y: usize, z: usize| -> u32 { (z * w * w + y * w + x) as u32 };
    let mut points = Vec::new();
    for z in 0..=n {
        for y in 0..=n {
            for x in 0..=n {
                points.push(Point3::new(
                    x as f64 / n as f64,
                    y as f64 / n as f64,
                    z as f64 / n as f64,
                ));
            }
        }
    }
    let mut cells = Vec::new();
    for z in 0..n {
        for y in 0..n {
            for x in 0..n {
                for perm in [
                    [0, 1, 2],
                    [0, 2, 1],
                    [1, 0, 2],
                    [1, 2, 0],
                    [2, 0, 1],
                    [2, 1, 0],
                ] {
                    let mut p = [x, y, z];
                    let a = idx(p[0], p[1], p[2]);
                    p[perm[0]] += 1;
                    let b = idx(p[0], p[1], p[2]);
                    p[perm[1]] += 1;
                    let c = idx(p[0], p[1], p[2]);
                    p[perm[2]] += 1;
                    cells.push([a, b, c, idx(p[0], p[1], p[2])]);
                }
            }
        }
    }
    TetrahedralMesh::new(points, cells, Default::default(), || false)
}

fn run(n: usize, maximum_iterations: usize) -> hemo_core::Result<Value> {
    let start = Instant::now();
    let mesh = cube(n)?;
    let mu = E / (2. * (1. + NU));
    let lambda = E * NU / ((1. + NU) * (1. - 2. * NU));
    let body = -2. * K * (lambda + 2. * mu);
    let mut loads = vec![[0.; 3]; mesh.vertices_m().len()];
    for (&ids, geom) in mesh.cells().iter().zip(mesh.cell_geometry()) {
        for &v in &ids {
            loads[v as usize][0] += body * geom.volume_m3() / 4.;
        }
    }
    for face in mesh.boundary_faces() {
        let ids = face.vertices();
        let normal = face.outward_normal();
        let mut values = [[0.; 3]; 3];
        for (a, &v) in ids.iter().enumerate() {
            let x = mesh.vertices_m()[v as usize][0];
            values[a] = [
                2. * K * (lambda + 2. * mu) * x * normal[0],
                2. * K * lambda * x * normal[1],
                2. * K * lambda * x * normal[2],
            ];
        }
        for (a, &v) in ids.iter().enumerate() {
            for axis in 0..3 {
                loads[v as usize][axis] += face.area_m2() / 12.
                    * (2. * values[a][axis]
                        + values[(a + 1) % 3][axis]
                        + values[(a + 2) % 3][axis]);
            }
        }
    }
    let mut constraints = Vec::new();
    for (v, point) in mesh.vertices_m().iter().enumerate() {
        if point[0] == 0. {
            for axis in 0..3 {
                constraints.push(Constraint {
                    vertex: v,
                    axis,
                    displacement_m: 0.,
                });
            }
        }
    }
    let result = solve(
        &mesh,
        Material {
            young_modulus_pa: E,
            poisson_ratio: NU,
        },
        &loads,
        &[],
        &constraints,
        Options {
            maximum_iterations,
            ..Options::default()
        },
        || false,
    )?;
    let vertices: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| [p[0], p[1], p[2]])
        .collect();
    let boundary: Vec<_> = mesh
        .boundary_faces()
        .iter()
        .map(|f| json!({"vertices":f.vertices(),"normal":f.outward_normal(),"area_m2":f.area_m2()}))
        .collect();
    let stress: Vec<_> = result.cell_state.iter().map(|c| c.stress_pa).collect();
    let strain: Vec<_> = result.cell_state.iter().map(|c| c.strain).collect();
    Ok(
        json!({"n":n,"E_pa":E,"nu":NU,"k_per_m":K,"vertices_m":vertices,"cells":mesh.cells(),
        "boundary":boundary,"nodal_force_n":loads,"displacement_m":result.displacement_m,
        "reaction_force_n":result.reaction_force_n,"strain":strain,"stress_pa":stress,
        "strain_energy_j":result.strain_energy_j,"maximum_strain":result.maximum_strain,
        "free_residual_norm_n":result.free_residual_norm_n,"iterations":result.iterations,
        "wall_s":start.elapsed().as_secs_f64()}),
    )
}

fn main() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let fine = match std::env::args().skip(1).collect::<Vec<_>>().as_slice() {
        [] => false,
        [arg] if arg == "--fine" => true,
        _ => return Err("usage: elasticity_refinement [--fine]".into()),
    };
    let maximum_iterations = if fine { 500 } else { 2_000 };
    let mut cases = vec![
        run(2, maximum_iterations)?,
        run(4, maximum_iterations)?,
        run(8, maximum_iterations)?,
    ];
    if fine {
        cases.push(run(16, maximum_iterations)?);
    }
    println!(
        "{}",
        serde_json::to_string(&json!({"schema":"elasticity-refinement-v1",
             "cases":cases,"maximum_iterations":maximum_iterations,"clinical_acceptance":false}))?
    );
    Ok(())
}
