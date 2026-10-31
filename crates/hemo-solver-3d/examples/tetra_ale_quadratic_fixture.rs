//! Export a mixed-boundary nonlinear ALE case with accelerated mesh motion.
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
        return Err("usage: tetra_ale_quadratic_fixture OUTPUT".into());
    }
    let mesh = grid(2);
    let dt = 0.1;
    let rate = 0.2;
    let acceleration = 0.5;
    let stretch = 1. + rate * dt + 0.5 * acceleration * dt * dt;
    let displacement = mesh
        .vertices_m()
        .iter()
        .map(|p| [(stretch - 1.) * p.x, 0., 0.])
        .collect::<Vec<_>>();
    let initial_mesh_velocity = mesh
        .vertices_m()
        .iter()
        .map(|p| [rate * p.x, 0., 0.])
        .collect::<Vec<_>>();
    let step = Kinematics::new_quadratic(
        &mesh,
        &displacement,
        &initial_mesh_velocity,
        dt,
        Limits::default(),
        10000,
        || false,
    )?;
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
    let alpha = (rate + acceleration * dt) / stretch;
    let force = model
        .nodes_m()
        .iter()
        .map(|p| {
            [
                2. * acceleration * p.x / stretch,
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
    let energy = t.energy_diagnostics();
    let energy_json = json!({"old_fluid_kinetic":previous.kinetic_energy_j(&old,||false)?,
        "old_fluid_kinetic_mapped":energy.old_kinetic_on_current_mesh_j,
        "new_fluid_kinetic":energy.new_kinetic_j,"backward_euler_dissipation":energy.backward_euler_dissipation_j,
        "viscous_power":energy.viscous_power_w,"convection_power":energy.convection_power_w,
        "pressure_power":energy.pressure_power_w,"body_force_power":energy.body_force_power_w,
        "traction_power":energy.traction_power_w,"momentum_residual_power":energy.momentum_residual_power_w,
        "fluid_balance_residual":energy.energy_residual_j});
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
    let complex_delta: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| {
            [
                0.04 * p.x + 0.01 * p.y * p.z,
                -0.01 * p.y + 0.005 * p.x * p.z,
                0.01 * p.z + 0.006 * p.x * p.y,
            ]
        })
        .collect();
    let complex_initial: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| {
            [
                -0.2 * p.x + 0.1 * p.y * p.z,
                0.1 * p.y - 0.03 * p.x * p.z,
                -0.05 * p.z + 0.02 * p.x * p.y,
            ]
        })
        .collect();
    let complex = Kinematics::new_quadratic(
        &mesh,
        &complex_delta,
        &complex_initial,
        dt,
        Limits::default(),
        10000,
        || false,
    )?;
    let complex_end: Vec<_> = complex
        .endpoint_mesh()
        .vertices_m()
        .iter()
        .map(|p| [p.x, p.y, p.z])
        .collect();
    let complex_json = json!({"vertices":complex_end,"displacement":complex_delta,
        "initial_velocity":complex_initial,"endpoint_velocity":complex.vertex_velocity_m_s(),
        "initial_volume":complex.initial_volume_m3(),"final_volume":complex.final_volume_m3(),
        "swept_volume":complex.swept_volume_m3(),"minimum_jacobian_ratio":complex.minimum_jacobian_ratio()});
    let result = json!({"schema":"tetra-ale-quadratic-fixture-v1","vertices":vertices,"old_vertices":old_vertices,"nodes":nodes,"displacement":displacement,"initial_mesh_vertex_velocity":initial_mesh_velocity,"cells":mesh.cells(),"cell_nodes":cell_nodes,"boundary_faces":boundary_faces,"traction_faces":faces,"traction":traction,"boundary_nodes":model.boundary_nodes(),"initial_velocity":mapped,"mesh_velocity":mesh_velocity,"body_force":force,"velocity":t.state().velocity_m_s(),"pressure":t.state().pressure_pa(),"momentum_residual_n":t.state().momentum_residual_n().ok_or("missing momentum residual")?,"rho":2.,"mu":0.3,"dt":dt,"rate":rate,"acceleration":acceleration,"initial_volume":step.initial_volume_m3(),"final_volume":step.final_volume_m3(),"swept_volume":step.swept_volume_m3(),"minimum_jacobian_ratio":step.minimum_jacobian_ratio(),"geometry_case":complex_json,"energy":energy_json,"diagnostics":{"algebraic_residual":diag.relative_algebraic_residual,"maximum_weak_divergence":diag.maximum_weak_divergence_m3_s,"boundary_flux":diag.boundary_flux_m3_s,"nonlinear_defect":diag.nonlinear_defect_n,"nonlinear_scale":diag.nonlinear_scale_n,"solves":diag.solves}});
    let file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(Path::new(&args[1]))?;
    serde_json::to_writer_pretty(file, &result)?;
    Ok(())
}
