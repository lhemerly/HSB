//! Export a non-affine 3D divergence-free nonlinear manufactured case.
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_solver_3d::tetra_p2::{Inputs, Mode, Model, Options};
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
fn exact(p: Point3<f64>) -> [f64; 3] {
    let pi = std::f64::consts::PI;
    let s = (1..=81)
        .step_by(2)
        .map(|n| {
            let n = n as f64;
            (n * pi * p.y).sin() * (1. - (n * pi * (p.z - 0.5)).cosh() / (n * pi / 2.).cosh())
                / n.powi(3)
        })
        .sum::<f64>();
    [8. / pi.powi(3) * s, 0., 0.]
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args().collect::<Vec<_>>();
    if args.len() != 3 && args.len() != 4 {
        return Err("usage: tetra_p2_duct N OUTPUT [steady]".into());
    }
    let steady = args.get(3).is_some_and(|value| value == "steady");
    if args.len() == 4 && !steady {
        return Err("unknown solve mode".into());
    }
    let n: usize = args[1].parse()?;
    if ![2, 3, 4].contains(&n) {
        return Err("unsupported grid".into());
    }
    let mesh = grid(n);
    let faces = mesh
        .boundary_faces()
        .iter()
        .enumerate()
        .filter_map(|(i, f)| (f.outward_normal()[0].abs() > 0.99).then_some(i))
        .collect::<Vec<_>>();
    let model = Model::new(
        &mesh,
        0,
        Options {
            density_kg_m3: 1.,
            dynamic_viscosity_pa_s: 0.1,
            absolute_boundary_flux_tolerance_m3_s: 1e-10,
            ..Default::default()
        },
        || false,
    )?
    .with_traction_faces(&faces, || false)?;
    let initial = model
        .nodes_m()
        .iter()
        .map(|&p| if steady { [0.; 3] } else { exact(p) })
        .collect::<Vec<_>>();
    let old = model.initialize(&initial, 0.)?;
    let wall = vec![[0.; 3]; model.boundary_nodes().len()];
    let force = vec![[0.; 3]; model.nodes_m().len()];
    let traction = faces
        .iter()
        .map(|&i| {
            if mesh.boundary_faces()[i].outward_normal()[0] < 0. {
                [0.2, 0., 0.]
            } else {
                [0.; 3]
            }
        })
        .collect::<Vec<_>>();
    let inputs = Inputs {
        boundary_velocity: &wall,
        body_force: &force,
    };
    let (state, d) = if steady {
        let result = model.steady_stokes(inputs, &traction, || false)?;
        let d = result.diagnostics();
        (result.commit(), d)
    } else {
        let trial =
            model.trial_with_traction(&old, 1000., inputs, &traction, Mode::Stokes, || false)?;
        let d = trial.diagnostics();
        (trial.commit(), d)
    };
    let vertices = mesh
        .vertices_m()
        .iter()
        .map(|p| [p.x, p.y, p.z])
        .collect::<Vec<_>>();
    let nodes = model
        .nodes_m()
        .iter()
        .map(|p| [p.x, p.y, p.z])
        .collect::<Vec<_>>();
    let cell_nodes = (0..mesh.cells().len())
        .map(|i| model.cell_velocity_nodes(i).unwrap())
        .collect::<Vec<_>>();
    let boundary_faces = mesh
        .boundary_faces()
        .iter()
        .map(|f| json!({"vertices":f.vertices(),"normal":f.outward_normal(),"area":f.area_m2()}))
        .collect::<Vec<_>>();
    let schema = if steady {
        "tetra-p2-steady-duct-v1"
    } else {
        "tetra-p2-duct-v1"
    };
    let mut result = json!({"schema":schema,"n":n,"vertices":vertices,"nodes":nodes,"cells":mesh.cells(),"cell_nodes":cell_nodes,"boundary_nodes":model.boundary_nodes(),"boundary_velocity":wall,"boundary_faces":boundary_faces,"traction_faces":faces,"traction":traction,"initial_velocity":initial,"body_force":force,"velocity":state.velocity_m_s(),"pressure":state.pressure_pa(),"rho":1.,"mu":0.1,"dt":1000.,"pressure_gradient":0.2,"diagnostics":{"algebraic_residual":d.relative_algebraic_residual,"maximum_weak_divergence":d.maximum_weak_divergence_m3_s,"boundary_flux":d.boundary_flux_m3_s,"boundary_flux_tolerance":d.boundary_flux_tolerance_m3_s,"sparse_iterations":d.sparse_iterations,"sparse_work":d.sparse_work}});
    if steady {
        result.as_object_mut().unwrap().remove("dt");
        result["steady"] = json!(true);
        result["time_s"] = json!(state.time_s());
        result["momentum_residual_n"] = json!(state.momentum_residual_n().unwrap());
    }
    let file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(Path::new(&args[2]))?;
    serde_json::to_writer_pretty(file, &result)?;
    Ok(())
}
