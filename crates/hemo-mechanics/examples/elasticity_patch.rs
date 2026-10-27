//! Synthetic static elasticity fixtures; no patient or clinical data.
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{Constraint, FaceTraction, Material, Options, solve};
use serde_json::{Value, json};
use std::time::Instant;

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

fn run(kind: &str, n: usize) -> hemo_core::Result<Value> {
    let start = Instant::now();
    let mesh = cube(n)?;
    let mut constraints = Vec::new();
    let mut loads = Vec::new();
    if kind == "tension" {
        let w = n + 1;
        let idx = |x: usize, y: usize, z: usize| z * w * w + y * w + x;
        for (vertex, axis) in [
            (idx(0, 0, 0), 0),
            (idx(0, 0, 0), 1),
            (idx(0, 0, 0), 2),
            (idx(n, 0, 0), 1),
            (idx(n, 0, 0), 2),
            (idx(0, n, 0), 2),
        ] {
            constraints.push(Constraint {
                vertex,
                axis,
                displacement_m: 0.,
            });
        }
        for (face, geometry) in mesh.boundary_faces().iter().enumerate() {
            loads.push(FaceTraction {
                face,
                traction_pa: [1000. * geometry.outward_normal()[0], 0., 0.],
            });
        }
    } else {
        for (vertex, p) in mesh.vertices_m().iter().enumerate() {
            if (0..3).any(|i| p[i] == 0. || p[i] == 1.) {
                for axis in 0..3 {
                    constraints.push(Constraint {
                        vertex,
                        axis,
                        displacement_m: if axis == 0 { 0.001 * p[1] } else { 0. },
                    });
                }
            }
        }
    }
    let material = Material {
        young_modulus_pa: 1e6,
        poisson_ratio: 0.3,
    };
    let zero = vec![[0.; 3]; mesh.vertices_m().len()];
    let result = solve(
        &mesh,
        material,
        &zero,
        &loads,
        &constraints,
        Options::default(),
        || false,
    )?;
    let vertices: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|v| [v[0], v[1], v[2]])
        .collect();
    let boundary: Vec<_> = mesh
        .boundary_faces()
        .iter()
        .map(|f| json!({"vertices":f.vertices(),"normal":f.outward_normal(),"area_m2":f.area_m2()}))
        .collect();
    let prescribed: Vec<_> = constraints
        .iter()
        .map(|c| json!({"vertex":c.vertex,"axis":c.axis,"displacement_m":c.displacement_m}))
        .collect();
    let tractions: Vec<_> = loads
        .iter()
        .map(|t| json!({"face":t.face,"traction_pa":t.traction_pa}))
        .collect();
    let stress: Vec<_> = result.cell_state.iter().map(|c| c.stress_pa).collect();
    let strain: Vec<_> = result.cell_state.iter().map(|c| c.strain).collect();
    Ok(
        json!({"kind":kind,"n":n,"young_modulus_pa":material.young_modulus_pa,"poisson_ratio":material.poisson_ratio,
      "vertices_m":vertices,"cells":mesh.cells(),"boundary":boundary,"constraints":prescribed,"tractions":tractions,
      "nodal_force_n":zero,"displacement_m":result.displacement_m,"reaction_force_n":result.reaction_force_n,
      "strain":strain,"stress_pa":stress,"energy_j":result.strain_energy_j,"maximum_strain":result.maximum_strain,
      "free_residual_norm_n":result.free_residual_norm_n,"rhs_norm_n":result.rhs_norm_n,"iterations":result.iterations,"wall_s":start.elapsed().as_secs_f64()}),
    )
}

fn main() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let rows = [run("tension", 2)?, run("tension", 4)?, run("shear", 2)?];
    println!(
        "{}",
        serde_json::to_string(
            &json!({"schema":"passive-elasticity-patch-v1","cases":rows,"clinical_acceptance":false})
        )?
    );
    Ok(())
}
