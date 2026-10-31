//! Export a mixed-boundary nonlinear ALE momentum-reaction fixture.
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_solver_3d::tetra_ale::{Kinematics, Limits};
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
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args = std::env::args().collect::<Vec<_>>();
    if args.len() != 2 {
        return Err("usage: tetra_p2_reaction_fixture OUTPUT".into());
    }
    let mesh = grid(2);
    let dt = 0.1;
    let rate = 0.2;
    let displacement = mesh
        .vertices_m()
        .iter()
        .map(|p| [rate * dt * p.x, 0., 0.])
        .collect::<Vec<_>>();
    let step = Kinematics::new(&mesh, &displacement, dt, Limits::default(), || false)?;
    let opts = Options {
        density_kg_m3: 2.,
        dynamic_viscosity_pa_s: 0.3,
        absolute_boundary_flux_tolerance_m3_s: 1e-10,
        ..Default::default()
    };
    let previous = Model::new(&mesh, 0, opts, || false)?;
    let old_values = previous
        .nodes_m()
        .iter()
        .map(|p| [rate * p.x, -rate * p.y, 0.])
        .collect::<Vec<_>>();
    let old = previous.initialize(&old_values, 0.)?;
    let faces = step
        .endpoint_mesh()
        .boundary_faces()
        .iter()
        .enumerate()
        .filter_map(|(i, f)| (f.outward_normal()[0] > 0.99).then_some(i))
        .collect::<Vec<_>>();
    let model = Model::new(step.endpoint_mesh(), 0, opts, || false)?
        .with_traction_faces(&faces, || false)?;
    let mapped = step.map_old_p2_velocity(&old, &model, || false)?;
    let mesh_velocity = step.p2_mesh_velocity(&model, || false)?;
    let alpha = rate / (1. + rate * dt);
    let force = model
        .nodes_m()
        .iter()
        .map(|p| {
            [
                0.,
                2. * ((rate - alpha) * p.y / dt + alpha * alpha * p.y),
                0.,
            ]
        })
        .collect::<Vec<_>>();
    let traction = faces
        .iter()
        .map(|&i| {
            let n = step.endpoint_mesh().boundary_faces()[i].outward_normal();
            [0.3 * alpha * n[0], -0.3 * alpha * n[1], 0.]
        })
        .collect::<Vec<_>>();
    let config = NonlinearOptions {
        absolute_defect_n: 1e-12,
        relative_defect: 1e-10,
        ..Default::default()
    };
    let boundary_velocity: Vec<_> = model
        .boundary_nodes()
        .iter()
        .map(|&i| {
            let p = model.nodes_m()[i];
            [alpha * p.x, -alpha * p.y, 0.]
        })
        .collect();
    let t = step.trial_p2(
        &model,
        &old,
        Inputs {
            boundary_velocity: &boundary_velocity,
            body_force: &force,
        },
        &traction,
        Mode::Nonlinear(config),
        || false,
    )?;
    let diag = t.diagnostics();
    let vertices = step
        .endpoint_mesh()
        .vertices_m()
        .iter()
        .map(|p| [p.x, p.y, p.z])
        .collect::<Vec<_>>();
    let old_vertices = mesh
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
    let boundary_faces = step
        .endpoint_mesh()
        .boundary_faces()
        .iter()
        .map(|f| json!({"vertices":f.vertices(),"normal":f.outward_normal(),"area":f.area_m2()}))
        .collect::<Vec<_>>();
    let result = json!({"schema":"tetra-p2-reaction-fixture-v1","vertices":vertices,"old_vertices":old_vertices,"nodes":nodes,"displacement":displacement,"cells":mesh.cells(),"cell_nodes":cell_nodes,"boundary_faces":boundary_faces,"traction_faces":faces,"traction":traction,"boundary_nodes":model.boundary_nodes(),"initial_velocity":mapped,"mesh_velocity":mesh_velocity,"body_force":force,"velocity":t.state().velocity_m_s(),"pressure":t.state().pressure_pa(),"momentum_residual_n":t.state().momentum_residual_n().ok_or("missing momentum residual")?,"rho":2.,"mu":0.3,"dt":dt,"rate":rate,"initial_volume":step.initial_volume_m3(),"final_volume":step.final_volume_m3(),"swept_volume":step.swept_volume_m3(),"minimum_jacobian_ratio":step.minimum_jacobian_ratio(),"diagnostics":{"algebraic_residual":diag.relative_algebraic_residual,"maximum_weak_divergence":diag.maximum_weak_divergence_m3_s,"boundary_flux":diag.boundary_flux_m3_s,"nonlinear_defect":diag.nonlinear_defect_n,"nonlinear_scale":diag.nonlinear_scale_n,"solves":diag.solves}});
    let file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(Path::new(&args[1]))?;
    serde_json::to_writer_pretty(file, &result)?;
    Ok(())
}
