//! Export the bounded non-affine Stokes manufactured case and solution.
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_solver_3d::tetra_stokes::{Model, Options};
use serde_json::json;
use std::{fs::OpenOptions, path::Path};
fn grid(n: usize) -> TetrahedralMesh {
    let id = |x: usize, y: usize, z: usize| ((x * (n + 1) + y) * (n + 1) + z) as u32;
    let mut p = Vec::new();
    for x in 0..=n {
        for y in 0..=n {
            for z in 0..=n {
                p.push(Point3::new(
                    x as f64 / n as f64,
                    y as f64 / n as f64,
                    z as f64 / n as f64,
                ));
            }
        }
    }
    let mut cells = Vec::new();
    for x in 0..n {
        for y in 0..n {
            for z in 0..n {
                for order in [
                    [0, 1, 2],
                    [0, 2, 1],
                    [1, 0, 2],
                    [1, 2, 0],
                    [2, 0, 1],
                    [2, 1, 0],
                ] {
                    let mut a = [x, y, z];
                    let mut v = [id(x, y, z); 4];
                    for (i, k) in order.into_iter().enumerate() {
                        a[k] += 1;
                        v[i + 1] = id(a[0], a[1], a[2]);
                    }
                    cells.push(v);
                }
            }
        }
    }
    TetrahedralMesh::new(p, cells, Default::default(), || false).unwrap()
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args().collect::<Vec<_>>();
    if args.len() != 3 {
        return Err("usage: tetra_stokes_mini_manufactured N OUTPUT".into());
    }
    let n: usize = args[1].parse()?;
    if ![2, 3, 4].contains(&n) {
        return Err("unsupported grid".into());
    }
    let mesh = grid(n);
    let rho = 2.;
    let mu = 0.3;
    let dt: f64 = 0.1;
    let alpha = 0.05;
    let amp = 1. - (-dt).exp();
    let pi = std::f64::consts::PI;
    let options = Options {
        density_kg_m3: rho,
        dynamic_viscosity_pa_s: mu,
        stabilization_factor: alpha,
        ..Default::default()
    };
    let model = Model::new(&mesh, 0, options, || false)?.with_mini();
    let old_v = vec![[0.; 3]; mesh.vertices_m().len()];
    let old = model.initialize(&old_v, 0.)?;
    let exact_velocity = mesh
        .vertices_m()
        .iter()
        .map(|p| [amp * (pi * p.y).sin() * (pi * p.z).sin(), 0., 0.])
        .collect::<Vec<_>>();
    let exact_pressure = mesh
        .vertices_m()
        .iter()
        .map(|p| 0.4 * p.x - 0.2 * p.y + 0.1 * p.z)
        .collect::<Vec<_>>();
    let force = mesh
        .vertices_m()
        .iter()
        .map(|p| {
            let wave = (pi * p.y).sin() * (pi * p.z).sin();
            [
                0.4 + (rho * amp / dt + mu * 2. * pi * pi * amp) * wave,
                -0.2,
                0.1,
            ]
        })
        .collect::<Vec<_>>();
    let bv = model
        .boundary_vertices()
        .iter()
        .map(|&i| exact_velocity[i])
        .collect::<Vec<_>>();
    let trial = model.trial(&old, dt, &bv, &force, || false)?;
    let d = trial.diagnostics();
    let second = model.trial(trial.state(), dt, &bv, &force, || false)?;
    let second_d = second.diagnostics();
    let points = mesh
        .vertices_m()
        .iter()
        .map(|p| [p.x, p.y, p.z])
        .collect::<Vec<_>>();
    let record = json!({"schema":"tetra-stokes-mini-manufactured-v1","n":n,"vertices":points,"cells":mesh.cells(),"boundary_vertices":model.boundary_vertices(),"boundary_velocity":bv,"initial_velocity":old_v,"body_force":force,"exact_velocity":exact_velocity,"exact_pressure":exact_pressure,"velocity":trial.state().velocity_m_s(),"pressure":trial.state().pressure_pa(),"bubble_velocity":trial.state().bubble_velocity_m_s(),"second_velocity":second.state().velocity_m_s(),"second_pressure":second.state().pressure_pa(),"second_bubble_velocity":second.state().bubble_velocity_m_s(),"second_diagnostics":{"maximum_cell_divergence":second_d.maximum_cell_divergence_per_s,"maximum_weak_divergence":second_d.maximum_weak_divergence_m3_s,"algebraic_residual":second_d.relative_algebraic_residual},"rho":rho,"mu":mu,"dt":dt,"alpha":alpha,"gauge":0,"diagnostics":{"boundary_flux":d.boundary_flux_m3_s,"boundary_tolerance":d.boundary_flux_tolerance_m3_s,"algebraic_residual":d.relative_algebraic_residual,"maximum_cell_divergence":d.maximum_cell_divergence_per_s,"maximum_weak_divergence":d.maximum_weak_divergence_m3_s}});
    let f = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(Path::new(&args[2]))?;
    serde_json::to_writer_pretty(f, &record)?;
    Ok(())
}
