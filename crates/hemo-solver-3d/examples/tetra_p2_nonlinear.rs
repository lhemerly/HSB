//! Export a non-affine 3D divergence-free nonlinear manufactured case.
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_solver_3d::tetra_p2::{Inputs, Mode, Model, Options};
use hemo_solver_3d::tetra_stokes::NonlinearOptions;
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
fn base(p: Point3<f64>) -> [f64; 3] {
    let pi = std::f64::consts::PI;
    [
        (pi * p.x).sin() * (pi * p.y).cos() * (pi * p.z).sin(),
        -(pi * p.x).cos() * (pi * p.y).sin() * (pi * p.z).sin(),
        0.,
    ]
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args().collect::<Vec<_>>();
    if args.len() != 3 {
        return Err("usage: tetra_p2_nonlinear N OUTPUT".into());
    }
    let n: usize = args[1].parse()?;
    if ![2, 3, 4, 5, 6].contains(&n) {
        return Err("unsupported grid".into());
    }
    let mesh = grid(n);
    let rho = 2.;
    let mu = 0.3;
    let dt = 0.1;
    let a0 = 0.1;
    let a1 = 0.11;
    let pi = std::f64::consts::PI;
    let opt = Options {
        density_kg_m3: rho,
        dynamic_viscosity_pa_s: mu,
        ..Default::default()
    };
    let model = Model::new(&mesh, 0, opt, || false)?;
    let old_v = model
        .nodes_m()
        .iter()
        .map(|&p| base(p).map(|u| a0 * u))
        .collect::<Vec<_>>();
    let old = model.initialize(&old_v, 0.)?;
    let exact_velocity = model
        .nodes_m()
        .iter()
        .map(|&p| base(p).map(|u| a1 * u))
        .collect::<Vec<_>>();
    let exact_pressure = mesh
        .vertices_m()
        .iter()
        .map(|p| 0.4 * p.x - 0.2 * p.y + 0.1 * p.z)
        .collect::<Vec<_>>();
    let force = model
        .nodes_m()
        .iter()
        .map(|&p| {
            let u = base(p);
            let sinz = (pi * p.z).sin();
            let conv = [
                pi * (pi * p.x).sin() * (pi * p.x).cos() * sinz * sinz,
                pi * (pi * p.y).sin() * (pi * p.y).cos() * sinz * sinz,
                0.,
            ];
            std::array::from_fn(|k| {
                [0.4, -0.2, 0.1][k]
                    + rho * ((a1 - a0) / dt * u[k] + a1 * a1 * conv[k])
                    + mu * 3. * pi * pi * a1 * u[k]
            })
        })
        .collect::<Vec<_>>();
    let bv = model
        .boundary_nodes()
        .iter()
        .map(|&i| exact_velocity[i])
        .collect::<Vec<_>>();
    let inputs = Inputs {
        boundary_velocity: &bv,
        body_force: &force,
    };
    let config = NonlinearOptions {
        absolute_defect_n: 1e-12,
        relative_defect: 1e-10,
        ..Default::default()
    };
    let trial = model.trial(&old, dt, inputs, Mode::Nonlinear(config), || false)?;
    let d = trial.diagnostics();
    let second = model.trial(trial.state(), dt, inputs, Mode::Nonlinear(config), || false)?;
    let ds = second.diagnostics();
    let points = mesh
        .vertices_m()
        .iter()
        .map(|p| [p.x, p.y, p.z])
        .collect::<Vec<_>>();
    let p2nodes = model
        .nodes_m()
        .iter()
        .map(|p| [p.x, p.y, p.z])
        .collect::<Vec<_>>();
    let cell_nodes = (0..mesh.cells().len())
        .map(|i| model.cell_velocity_nodes(i).unwrap())
        .collect::<Vec<_>>();
    let record = json!({"schema":"tetra-p2-nonlinear-v1","n":n,"vertices":points,"nodes":p2nodes,"cells":mesh.cells(),"cell_nodes":cell_nodes,"boundary_nodes":model.boundary_nodes(),"boundary_velocity":bv,"initial_velocity":old_v,"body_force":force,"exact_velocity":exact_velocity,"exact_pressure":exact_pressure,"velocity":trial.state().velocity_m_s(),"pressure":trial.state().pressure_pa(),"second_velocity":second.state().velocity_m_s(),"second_pressure":second.state().pressure_pa(),"rho":rho,"mu":mu,"dt":dt,"gauge":0,"diagnostics":{"solves":d.solves,"convection_defect_n":d.nonlinear_defect_n,"convection_scale_n":d.nonlinear_scale_n,"sparse_iterations":d.sparse_iterations,"sparse_work":d.sparse_work,"algebraic_residual":d.relative_algebraic_residual,"maximum_weak_divergence":d.maximum_weak_divergence_m3_s},"second_diagnostics":{"solves":ds.solves,"convection_defect_n":ds.nonlinear_defect_n,"convection_scale_n":ds.nonlinear_scale_n,"algebraic_residual":ds.relative_algebraic_residual,"maximum_weak_divergence":ds.maximum_weak_divergence_m3_s}});
    let file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(Path::new(&args[2]))?;
    serde_json::to_writer_pretty(file, &record)?;
    Ok(())
}
