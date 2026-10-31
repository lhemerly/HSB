//! Manufactured plane Poiseuille flow with physical or pressure-only open traction.
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_solver_3d::tetra_p2::{BoundaryTraction, Inputs, Model, Options, ViscousForm};
use serde_json::json;
use std::{fs::OpenOptions, path::Path};
fn grid(n: usize) -> TetrahedralMesh {
    let id = |x: usize, y: usize, z: usize| ((x * (n + 1) + y) * (n + 1) + z) as u32;
    let mut points = Vec::new();
    for x in 0..=n {
        for y in 0..=n {
            for z in 0..=n {
                points.push(Point3::new(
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
    TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap()
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 3 {
        return Err("usage: tetra_p2_cauchy_traction GRID OUTPUT".into());
    }
    let n: usize = args[1].parse()?;
    if ![2, 3, 4].contains(&n) {
        return Err("unsupported grid".into());
    }
    let mesh = grid(n);
    let faces: Vec<_> = mesh
        .boundary_faces()
        .iter()
        .enumerate()
        .filter_map(|(i, f)| (f.outward_normal()[0].abs() > 0.99).then_some(i))
        .collect();
    let model = Model::new(
        &mesh,
        0,
        Options {
            density_kg_m3: 1.,
            dynamic_viscosity_pa_s: 0.1,
            viscous_form: ViscousForm::SymmetricGradient,
            absolute_boundary_flux_tolerance_m3_s: 1e-10,
            ..Default::default()
        },
        || false,
    )?
    .with_traction_faces(&faces, || false)?;
    let exact = |p: Point3<f64>| [p.y * (1. - p.y), 0., 0.];
    let wall: Vec<_> = model
        .boundary_nodes()
        .iter()
        .map(|&i| exact(model.nodes_m()[i]))
        .collect();
    let force = vec![[0.; 3]; model.nodes_m().len()];
    let mut traction = Vec::new();
    let mut constant = Vec::new();
    for &face in &faces {
        let normal = mesh.boundary_faces()[face].outward_normal();
        let nodes = model.boundary_face_velocity_nodes(face)?;
        traction.push(nodes.map(|i| {
            let p = model.nodes_m()[i];
            [
                -0.2 * (1. - p.x) * normal[0],
                0.1 * (1. - 2. * p.y) * normal[0],
                0.,
            ]
        }));
        constant.push([
            -0.2 * (1. - mesh.vertices_m()[mesh.boundary_faces()[face].vertices()[0] as usize].x)
                * normal[0],
            0.,
            0.,
        ]);
    }
    let input = Inputs {
        boundary_velocity: &wall,
        body_force: &force,
    };
    let physical = model.steady_stokes_with_boundary_traction(
        input,
        BoundaryTraction::Quadratic(&traction),
        || false,
    )?;
    let pressure_only = model.steady_stokes(input, &constant, || false)?;
    let positions = |pts: &[Point3<f64>]| pts.iter().map(|p| [p.x, p.y, p.z]).collect::<Vec<_>>();
    let boundary_faces: Vec<_> = mesh
        .boundary_faces()
        .iter()
        .map(|f| json!({"vertices":f.vertices(),"normal":f.outward_normal(),"area":f.area_m2()}))
        .collect();
    let cell_nodes: Vec<_> = (0..mesh.cells().len())
        .map(|i| model.cell_velocity_nodes(i).unwrap())
        .collect();
    let data = json!({"schema":"tetra-p2-cauchy-traction-v1","n":n,"vertices":positions(mesh.vertices_m()),"nodes":positions(model.nodes_m()),"cells":mesh.cells(),"cell_nodes":cell_nodes,"boundary_faces":boundary_faces,"traction_faces":faces,"boundary_nodes":model.boundary_nodes(),"traction":traction,"constant_traction":constant,"mu":0.1,
        "physical":{"velocity":physical.state().velocity_m_s(),"pressure":physical.state().pressure_pa(),"momentum_residual_n":physical.state().momentum_residual_n().unwrap()},
        "pressure_only":{"velocity":pressure_only.state().velocity_m_s(),"pressure":pressure_only.state().pressure_pa(),"momentum_residual_n":pressure_only.state().momentum_residual_n().unwrap()}});
    serde_json::to_writer_pretty(
        OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(Path::new(&args[2]))?,
        &data,
    )?;
    Ok(())
}
