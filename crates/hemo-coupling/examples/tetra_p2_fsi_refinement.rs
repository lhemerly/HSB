//! Synthetic time-step refinement of coupled P2 ALE flow and elasticity.
use hemo_core::{Error, Result};
use hemo_coupling::{
    surface_motion::{FaceMapping, SurfaceMotion},
    tetra_p2_fsi::{self, Inputs, Options},
};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{
    Material,
    dynamics::{DynamicBody, FixedDof},
};
use hemo_solver_3d::tetra_p2::{Mode, Model, Options as FluidOptions, TimeScheme};
use serde_json::json;
use std::{fs::OpenOptions, path::Path};

fn grid(n: usize, z0: f64, dz: f64) -> TetrahedralMesh {
    let id = |x: usize, y: usize, z: usize| ((x * (n + 1) + y) * (n + 1) + z) as u32;
    let mut points = Vec::new();
    for x in 0..=n {
        for y in 0..=n {
            for z in 0..=n {
                points.push(Point3::new(
                    x as f64 / n as f64,
                    y as f64 / n as f64,
                    z0 + dz * z as f64 / n as f64,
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
                    for (i, axis) in order.into_iter().enumerate() {
                        a[axis] += 1;
                        v[i + 1] = id(a[0], a[1], a[2]);
                    }
                    cells.push(v);
                }
            }
        }
    }
    TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap()
}
fn bary(p: Point3<f64>, a: Point3<f64>, b: Point3<f64>, c: Point3<f64>) -> [f64; 3] {
    let det = (b.y - c.y) * (a.x - c.x) + (c.x - b.x) * (a.y - c.y);
    let x = ((b.y - c.y) * (p.x - c.x) + (c.x - b.x) * (p.y - c.y)) / det;
    let y = ((c.y - a.y) * (p.x - c.x) + (a.x - c.x) * (p.y - c.y)) / det;
    [x, y, 1. - x - y].map(|x| {
        if x.abs() < 1e-14 {
            0.
        } else if (x - 1.).abs() < 1e-14 {
            1.
        } else {
            x
        }
    })
}
fn mappings(fluid: &TetrahedralMesh, solid: &TetrahedralMesh) -> Vec<FaceMapping> {
    let solid_faces: Vec<_> = solid
        .boundary_faces()
        .iter()
        .enumerate()
        .filter(|(_, f)| {
            f.vertices()
                .iter()
                .all(|&v| solid.vertices_m()[v as usize].z == 1.)
        })
        .collect();
    let mut result = Vec::new();
    for (fi, face) in fluid.boundary_faces().iter().enumerate() {
        if !face
            .vertices()
            .iter()
            .all(|&v| fluid.vertices_m()[v as usize].z == 1.)
        {
            continue;
        }
        let points = face.vertices().map(|v| fluid.vertices_m()[v as usize]);
        let found = solid_faces
            .iter()
            .find_map(|(si, sf)| {
                let p = sf.vertices().map(|v| solid.vertices_m()[v as usize]);
                let rows = points.map(|q| bary(q, p[0], p[1], p[2]));
                rows.iter()
                    .flatten()
                    .all(|w| *w >= -1e-12 && *w <= 1. + 1e-12)
                    .then_some((*si, rows))
            })
            .unwrap();
        result.push(FaceMapping {
            fluid_face: fi,
            structural_face: found.0,
            structural_weights_at_fluid_vertices: found.1,
        });
    }
    result
}

#[derive(Default)]
struct Ledger {
    steps: Vec<serde_json::Value>,
    port_relative_volume_m3: f64,
    absolute_port_volume_error_m3: f64,
    absolute_endpoint_port_volume_error_m3: f64,
    absolute_all_face_volume_error_m3: f64,
    structural_interface_work_j: f64,
    fluid_interface_work_j: f64,
    absolute_temporal_work_mismatch_j: f64,
    maximum_interface_velocity_mismatch_m_s: f64,
    maximum_interface_power_mismatch_w: f64,
    total_iterations: usize,
}

struct Runner<'a> {
    interface: &'a SurfaceMotion<'a>,
    other: Vec<[f64; 3]>,
    body_force: Vec<[f64; 3]>,
    zero_solid: Vec<[f64; 3]>,
    port_faces: Vec<usize>,
    duration_s: f64,
    dt: f64,
    options: Options,
}
impl Runner<'_> {
    fn advance(
        &self,
        fluid: &hemo_solver_3d::tetra_p2::State<'_, '_>,
        solid: &hemo_mechanics::dynamics::State<'_, '_>,
        remaining: usize,
        mut ledger: Ledger,
    ) -> Result<serde_json::Value> {
        if remaining == 0 || remaining > 32 {
            return Err(Error::InvalidInput("FSI refinement steps"));
        }
        let pressure =
            vec![20. * ((fluid.time_s() + self.dt) / self.duration_s); self.port_faces.len()];
        let old_pressure = vec![20. * (fluid.time_s() / self.duration_s); self.port_faces.len()];
        let step = tetra_p2_fsi::trial_step(
            self.interface,
            fluid,
            solid,
            self.dt,
            Inputs {
                fluid_mode: Mode::Stokes,
                other_fluid_increment_m: &self.other,
                fluid_body_force_n_m3: &self.body_force,
                port_pressure_pa: &pressure,
                old_port_pressure_pa: Some(&old_pressure),
                port_traction_offsets: None,
                old_external_solid_force_n: &self.zero_solid,
                new_external_solid_force_n: &self.zero_solid,
            },
            self.options,
            || false,
        )?;
        let d = step.diagnostics;
        ledger.port_relative_volume_m3 += d.port_relative_volume_m3;
        ledger.absolute_port_volume_error_m3 += d.port_volume_balance_error_m3.abs();
        ledger.absolute_endpoint_port_volume_error_m3 +=
            d.endpoint_port_volume_balance_error_m3.abs();
        ledger.absolute_all_face_volume_error_m3 += d.relative_volume_balance_error_m3.abs();
        ledger.structural_interface_work_j += d.structural_interface_work_j;
        ledger.fluid_interface_work_j += d.fluid_interface_work_j;
        ledger.absolute_temporal_work_mismatch_j += d.temporal_interface_work_mismatch_j.abs();
        ledger.maximum_interface_velocity_mismatch_m_s = ledger
            .maximum_interface_velocity_mismatch_m_s
            .max(d.endpoint_wall_velocity_mismatch_m_s);
        ledger.maximum_interface_power_mismatch_w = ledger
            .maximum_interface_power_mismatch_w
            .max(d.interface_power_residual_w.abs());
        ledger.total_iterations += d.iterations;
        let model = step.endpoint_model(|| false)?;
        let next_fluid = step.bind_fluid(&model)?;
        let reaction = self.interface.p2_reactions_from_residual(
            &model,
            step.stage_momentum_residual_n(),
            || false,
        )?;
        let old_vertices: Vec<_> = fluid
            .model()
            .mesh()
            .vertices_m()
            .iter()
            .map(|p| [p.x, p.y, p.z])
            .collect();
        let vertices: Vec<_> = step
            .endpoint_mesh()
            .vertices_m()
            .iter()
            .map(|p| [p.x, p.y, p.z])
            .collect();
        let old_faces: Vec<_> = fluid
            .model()
            .mesh()
            .boundary_faces()
            .iter()
            .map(|f| {
                json!({"vertices":f.vertices(),
            "area":f.area_m2(),"normal":f.outward_normal()})
            })
            .collect();
        let faces: Vec<_> = model
            .mesh()
            .boundary_faces()
            .iter()
            .map(|f| {
                json!({"vertices":f.vertices(),
            "area":f.area_m2(),"normal":f.outward_normal()})
            })
            .collect();
        let cells = model.mesh().cells();
        let local_nodes: Vec<_> = (0..cells.len())
            .map(|i| model.cell_velocity_nodes(i).unwrap())
            .collect();
        let exchange: Vec<_> = step
            .boundary_exchange()
            .iter()
            .map(|v| {
                json!({"face":v.face,
                    "initial_flux":v.initial_fluid_flux_m3_s,"flux":v.endpoint_fluid_flux_m3_s,"swept":v.swept_mesh_volume_m3,
            "relative_volume":v.relative_volume_m3})
            })
            .collect();
        let e = d.energy;
        let f = e.fluid;
        let energy = json!({"old_fluid_kinetic":e.old_fluid_kinetic_j,"old_solid":e.old_solid_energy_j,
            "new_solid":e.new_solid_energy_j,"mesh_transport":e.old_field_mesh_transport_j,
            "other_reaction_power":e.other_fluid_reaction_power_w,
            "noninterface_constraint_power":e.noninterface_constraint_power_w,
            "free_momentum_residual_power":e.free_momentum_residual_power_w,"external_solid_work":e.external_solid_work_j,
            "balance_residual":e.balance_residual_j,"balance_scale":e.balance_scale_j,
            "old_fluid_kinetic_mapped":f.old_kinetic_on_current_mesh_j,"new_fluid_kinetic":f.new_kinetic_j,
            "backward_euler_dissipation":f.backward_euler_dissipation_j,"viscous_power":f.viscous_power_w,
            "convection_power":f.convection_power_w,"pressure_power":f.pressure_power_w,
            "body_force_power":f.body_force_power_w,"traction_power":f.traction_power_w,
            "momentum_residual_power":f.momentum_residual_power_w,"fluid_balance_residual":f.energy_residual_j});
        ledger.steps.push(json!({"old_vertices":old_vertices,"vertices":vertices,"cells":cells,"cell_nodes":local_nodes,
            "boundary_faces":faces,"old_boundary_faces":old_faces,"port_faces":self.port_faces,
            "old_fluid_velocity":fluid.velocity_m_s(),"fluid_velocity":step.velocity_m_s(),"fluid_pressure":step.pressure_pa(),
            "old_fluid_pressure":fluid.pressure_pa(),"stage_fluid_velocity":step.stage_velocity_m_s(),
            "stage_fluid_pressure":step.stage_pressure_pa(),"stage_momentum_residual":step.stage_momentum_residual_n(),
            "old_momentum_residual":fluid.momentum_residual_n(),
            "mesh_velocity_initial":step.initial_mesh_velocity_m_s(),"mesh_velocity_final":step.endpoint_mesh_velocity_m_s(),
            "old_solid_displacement":solid.displacement_m(),"solid_displacement":step.solid().displacement_m(),
            "old_solid_velocity":solid.velocity_m_s(),"solid_velocity":step.solid().velocity_m_s(),
            "old_solid_force":solid.force_n(),"solid_force":step.solid().force_n(),
            "reaction_nodes":reaction.fluid_nodes,"reaction_force":reaction.fluid_on_structure_n,
            "momentum_residual":next_fluid.momentum_residual_n(),"fixed_velocity_nodes":model.boundary_nodes(),"port_pressure":pressure,"old_port_pressure":old_pressure,
            "boundary_exchange":exchange,"port_volume_balance_error_m3":d.port_volume_balance_error_m3,
            "endpoint_port_volume_balance_error_m3":d.endpoint_port_volume_balance_error_m3,
            "relative_volume_balance_error_m3":d.relative_volume_balance_error_m3,
            "structural_interface_work_j":d.structural_interface_work_j,
            "fluid_interface_work_j":d.fluid_interface_work_j,
            "temporal_interface_work_mismatch_j":d.temporal_interface_work_mismatch_j,"energy":energy}));
        if remaining == 1 {
            let volume: f64 = step
                .endpoint_mesh()
                .cell_geometry()
                .iter()
                .map(|g| g.volume_m3())
                .sum();
            return Ok(
                json!({"time_s":step.solid().time_s(),"solid_displacement_m":step.solid().displacement_m(),
                "solid_velocity_m_s":step.solid().velocity_m_s(),"fluid_velocity_m_s":step.velocity_m_s(),
                "fluid_pressure_pa":step.pressure_pa(),"fluid_volume_m3":volume,
                "port_relative_volume_m3":ledger.port_relative_volume_m3,
                "absolute_port_volume_error_m3":ledger.absolute_port_volume_error_m3,
                "absolute_endpoint_port_volume_error_m3":ledger.absolute_endpoint_port_volume_error_m3,
                "absolute_all_face_volume_error_m3":ledger.absolute_all_face_volume_error_m3,
                "structural_interface_work_j":ledger.structural_interface_work_j,
                "fluid_interface_work_j":ledger.fluid_interface_work_j,
                "absolute_temporal_work_mismatch_j":ledger.absolute_temporal_work_mismatch_j,
                "maximum_interface_velocity_mismatch_m_s":ledger.maximum_interface_velocity_mismatch_m_s,
                "maximum_interface_power_mismatch_w":ledger.maximum_interface_power_mismatch_w,
                "total_iterations":ledger.total_iterations,"steps":ledger.steps}),
            );
        }
        self.advance(&next_fluid, step.solid(), remaining - 1, ledger)
    }
}

fn main() -> std::result::Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 3 {
        return Err("usage: tetra_p2_fsi_refinement OUTPUT midpoint|backward-euler".into());
    }
    let scheme = match args[2].as_str() {
        "midpoint" => TimeScheme::Midpoint,
        "backward-euler" => TimeScheme::BackwardEuler,
        _ => return Err("unknown time scheme".into()),
    };
    let fluid = grid(2, 0., 1.);
    let solid = grid(1, 1., 0.5);
    let mapping = mappings(&fluid, &solid);
    let interface = SurfaceMotion::new(&fluid, &solid, &mapping, 1e-7, 0.99, || false)?;
    let fixed: Vec<_> = solid
        .vertices_m()
        .iter()
        .enumerate()
        .filter(|(_, p)| p.z == 1.5)
        .flat_map(|(vertex, _)| (0..3).map(move |axis| FixedDof { vertex, axis }))
        .collect();
    let body = DynamicBody::new(
        &solid,
        Material {
            young_modulus_pa: 1000.,
            poisson_ratio: 0.3,
        },
        1000.,
        &fixed,
        Default::default(),
        || false,
    )?;
    let zeros = vec![[0.; 3]; solid.vertices_m().len()];
    let initial_solid = body.initial_state(&zeros, &zeros, &zeros, || false)?;
    let ports: Vec<_> = fluid
        .boundary_faces()
        .iter()
        .enumerate()
        .filter_map(|(i, f)| {
            [0., 1.]
                .into_iter()
                .any(|x| {
                    f.vertices()
                        .iter()
                        .all(|&v| fluid.vertices_m()[v as usize].x == x)
                })
                .then_some(i)
        })
        .collect();
    let model = Model::new(
        &fluid,
        0,
        FluidOptions {
            density_kg_m3: 1.,
            dynamic_viscosity_pa_s: 0.1,
            absolute_boundary_flux_tolerance_m3_s: 1e-10,
            ..Default::default()
        },
        || false,
    )?
    .with_traction_faces(&ports, || false)?;
    let velocity = vec![[0.; 3]; model.nodes_m().len()];
    let initial_fluid = model.initialize_with_momentum_residual(
        &velocity,
        &vec![0.; fluid.vertices_m().len()],
        &velocity,
        0.,
    )?;
    let duration = 0.04;
    let mut cases = Vec::new();
    for n in [2usize, 4, 8, 16] {
        let options = Options {
            time_scheme: scheme,
            maximum_iterations: 30,
            relaxation: 0.7,
            absolute_displacement_tolerance_m: 1e-13,
            relative_displacement_tolerance: 1e-9,
            absolute_interface_velocity_tolerance_m_s: 1e-9,
            maximum_sparse_work: 31_000_000_000,
            ..Default::default()
        };
        let runner = Runner {
            interface: &interface,
            other: vec![[0.; 3]; fluid.vertices_m().len()],
            body_force: vec![[0.; 3]; model.nodes_m().len()],
            zero_solid: zeros.clone(),
            port_faces: ports.clone(),
            duration_s: duration,
            dt: duration / n as f64,
            options,
        };
        let data = runner.advance(&initial_fluid, &initial_solid, n, Ledger::default())?;
        cases.push(json!({"steps":n,"dt_s":duration/n as f64,"result":data}));
    }
    let solid_vertices: Vec<_> = solid.vertices_m().iter().map(|p| [p.x, p.y, p.z]).collect();
    let result = json!({"schema":"tetra-p2-fsi-refinement-v2","time_scheme":args[2],"duration_s":duration,"pressure_ramp_pa":20.,
        "fluid_density":1.,"fluid_viscosity":0.1,"solid_density":1000.,"solid_young_modulus":1000.,
        "solid_poisson_ratio":0.3,"solid_vertices":solid_vertices,"solid_cells":solid.cells(),
        "initial_fluid_volume_m3":fluid.cell_geometry().iter().map(|g|g.volume_m3()).sum::<f64>(),
        "cases":cases});
    let file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(Path::new(&args[1]))?;
    serde_json::to_writer_pretty(file, &result)?;
    Ok(())
}
