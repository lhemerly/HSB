#![cfg(feature = "tetra-stokes")]
use hemo_core::Result;
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_solver_3d::{
    tetra_ale::{Kinematics, Limits},
    tetra_p2::{
        Inputs, Mode, Model, Options, State,
        pressure_estimate::{estimate_endpoint, estimate_endpoint_quadratic},
    },
};
use serde_json::{Value, json};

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
                    let mut p = [x, y, z];
                    let mut cell = [id(x, y, z); 4];
                    for (i, axis) in order.into_iter().enumerate() {
                        p[axis] += 1;
                        cell[i + 1] = id(p[0], p[1], p[2]);
                    }
                    cells.push(cell);
                }
            }
        }
    }
    TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap()
}
fn scale(name: &str, t: f64) -> f64 {
    match name {
        "quadratic" => t * t,
        "cubic" => t * t * t,
        "sinusoid" => (3.7 * t).sin(),
        _ => unreachable!(),
    }
}
fn options() -> Options {
    Options {
        density_kg_m3: 2.0,
        dynamic_viscosity_pa_s: 0.3,
        absolute_boundary_flux_tolerance_m3_s: 1e-10,
        sparse: hemo_solver_3d::tetra_stokes::SparseOptions {
            relative_residual_tolerance: 1e-13,
            ..Default::default()
        },
        ..Default::default()
    }
}

fn advance(
    model: &Model<'_>,
    state: &State<'_, '_>,
    name: &str,
    steps: &[f64],
    stages: &mut Vec<(Vec<f64>, f64)>,
    records: &mut Vec<Value>,
) -> Result<()> {
    let Some((&dt, remaining)) = steps.split_first() else {
        return Ok(());
    };
    let start = state.time_s();
    let displacement: Vec<_> = model
        .mesh()
        .vertices_m()
        .iter()
        .map(|p| [0.2 * dt * p.y, 0.0, 0.0])
        .collect();
    let motion = Kinematics::new(model.mesh(), &displacement, dt, Limits::default(), || false)?;
    let endpoint = Model::new(motion.endpoint_mesh(), 0, options(), || false)?;
    let boundary: Vec<_> = endpoint
        .boundary_nodes()
        .iter()
        .map(|&i| [0.2 * endpoint.nodes_m()[i].y, 0.0, 0.0])
        .collect();
    let g = scale(name, start + dt * 0.5);
    let force = vec![[0.4 * g, -0.2 * g, 0.1 * g]; endpoint.nodes_m().len()];
    let trial = motion.trial_p2_midpoint(
        &endpoint,
        state,
        Inputs {
            boundary_velocity: &boundary,
            body_force: &force,
        },
        &[],
        Mode::Stokes,
        || false,
    )?;
    let stage = trial.stage_pressure_pa().to_vec();
    let two = if let Some((p, h)) = stages.last() {
        Some(estimate_endpoint(p, *h, &stage, dt)?)
    } else {
        None
    };
    let three = if stages.len() >= 2 {
        let (a, ha) = &stages[stages.len() - 2];
        let (b, hb) = &stages[stages.len() - 1];
        Some(estimate_endpoint_quadratic([a, b, &stage], [*ha, *hb, dt])?)
    } else {
        None
    };
    records.push(json!({"time_start_s":start,"dt_s":dt,"mesh_vertices_m":endpoint.mesh().vertices_m().iter().map(|p|[p.x,p.y,p.z]).collect::<Vec<_>>(),"velocity_nodes_m":endpoint.nodes_m().iter().map(|p|[p.x,p.y,p.z]).collect::<Vec<_>>(),"velocity_m_s":trial.state().velocity_m_s(),"stage_pressure_pa":stage,"endpoint_pressure_pa":trial.state().pressure_pa(),"two_stage_pressure_pa":two,"three_stage_pressure_pa":three,"volume_m3":motion.final_volume_m3(),"relative_algebraic_residual":trial.diagnostics().relative_algebraic_residual}));
    stages.push((stage, dt));
    let committed = trial.commit();
    advance(&endpoint, &committed, name, remaining, stages, records)
}

fn run(mesh: &TetrahedralMesh, name: &str, steps: &[f64]) -> Result<Value> {
    let model = Model::new(mesh, 0, options(), || false)?;
    let velocity: Vec<_> = model
        .nodes_m()
        .iter()
        .map(|p| [0.2 * p.y, 0.0, 0.0])
        .collect();
    let zero = vec![[0.0; 3]; model.nodes_m().len()];
    let state = model.initialize_with_momentum_residual(
        &velocity,
        &vec![0.0; mesh.vertices_m().len()],
        &zero,
        0.0,
    )?;
    let mut records = Vec::new();
    advance(&model, &state, name, steps, &mut Vec::new(), &mut records)?;
    Ok(json!({"durations_s":steps,"steps":records}))
}

#[test]
fn moving_manufactured_midpoint_pressure() {
    let mesh = grid(2);
    let mut cases = Vec::new();
    let mut failures = 0;
    for name in ["quadratic", "cubic", "sinusoid"] {
        let mut series = Vec::new();
        for n in [4usize, 8, 16, 32] {
            let steps = vec![1.0 / n as f64; n];
            match run(&mesh, name, &steps) {
                Ok(r) => series.push(json!({"label":n.to_string(),"run":r})),
                Err(e) => {
                    failures += 1;
                    series.push(json!({"label":n.to_string(),"error":format!("{e:?}")}));
                }
            }
        }
        match run(&mesh, name, &[0.1, 0.2, 0.3, 0.4]) {
            Ok(r) => series.push(json!({"label":"unequal","run":r})),
            Err(e) => {
                failures += 1;
                series.push(json!({"label":"unequal","error":format!("{e:?}")}));
            }
        }
        cases.push(json!({"name":name,"series":series}));
    }
    let output = json!({"schema":"heart-midpoint-moving-pressure-v1","completed":failures==0,"initial_vertices_m":mesh.vertices_m().iter().map(|p|[p.x,p.y,p.z]).collect::<Vec<_>>(),"cases":cases});
    if let Ok(path) = std::env::var("HEART_MIDPOINT_MOVING_PRESSURE_TRACE") {
        let f = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)
            .unwrap();
        serde_json::to_writer(f, &output).unwrap();
    }
    assert_eq!(failures, 0, "one or more moving manufactured runs failed");
}
