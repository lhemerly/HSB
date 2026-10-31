#![cfg(feature = "tetra-stokes")]
use hemo_core::Result;
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_solver_3d::tetra_p2::{
    AleInputs, Inputs, Mode, Model, Options, pressure_estimate::estimate_endpoint,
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
        "sinusoid" => (2.3 * t).sin(),
        _ => unreachable!(),
    }
}

fn run(model: &Model<'_>, name: &str, durations: &[f64]) -> Result<Value> {
    let zero = vec![[0.0; 3]; model.nodes_m().len()];
    let pressure = vec![0.0; model.mesh().vertices_m().len()];
    let mut state = model.initialize_with_momentum_residual(&zero, &pressure, &zero, 0.0)?;
    let boundary = vec![[0.0; 3]; model.boundary_nodes().len()];
    let mut previous: Option<(Vec<f64>, f64)> = None;
    let mut records = Vec::new();
    for &dt in durations {
        let start = state.time_s();
        let g = scale(name, start + 0.5 * dt);
        let force = vec![[0.4 * g, -0.2 * g, 0.1 * g]; model.nodes_m().len()];
        let trial = model.trial_ale_midpoint(
            &state,
            dt,
            Inputs {
                boundary_velocity: &boundary,
                body_force: &force,
            },
            AleInputs {
                traction: &[],
                mesh_velocity: &zero,
            },
            Mode::Stokes,
            || false,
        )?;
        let stage = trial.stage_pressure_pa().to_vec();
        let estimate = match &previous {
            Some((p, h)) => Some(estimate_endpoint(p, *h, &stage, dt)?),
            None => None,
        };
        records.push(json!({"time_start_s":start,"dt_s":dt,"stage_pressure_pa":stage,"endpoint_pressure_pa":trial.state().pressure_pa(),"velocity_m_s":trial.state().velocity_m_s(),"two_stage_pressure_pa":estimate,"relative_algebraic_residual":trial.diagnostics().relative_algebraic_residual}));
        previous = Some((stage, dt));
        state = trial.commit();
    }
    Ok(json!({"durations_s":durations,"steps":records}))
}

#[test]
fn manufactured_unsteady_pressure_reference() {
    let mesh = grid(2);
    let model = Model::new(
        &mesh,
        0,
        Options {
            density_kg_m3: 2.0,
            dynamic_viscosity_pa_s: 0.3,
            absolute_boundary_flux_tolerance_m3_s: 1e-10,
            sparse: hemo_solver_3d::tetra_stokes::SparseOptions {
                relative_residual_tolerance: 1e-13,
                ..Default::default()
            },
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    let mut cases = Vec::new();
    let mut failures = 0;
    for name in ["quadratic", "cubic", "sinusoid"] {
        let mut series = Vec::new();
        for n in [2usize, 4, 8, 16, 32] {
            let durations = vec![1.0 / n as f64; n];
            match run(&model, name, &durations) {
                Ok(record) => series.push(json!({"label":n.to_string(),"run":record})),
                Err(error) => {
                    failures += 1;
                    series.push(json!({"label":n.to_string(),"error":format!("{error:?}")}));
                }
            }
        }
        match run(&model, name, &[0.1, 0.2, 0.3, 0.4]) {
            Ok(record) => series.push(json!({"label":"unequal","run":record})),
            Err(error) => {
                failures += 1;
                series.push(json!({"label":"unequal","error":format!("{error:?}")}));
            }
        }
        cases.push(json!({"name":name,"series":series}));
    }
    let output = json!({"schema":"heart-midpoint-pressure-manufactured-v1","completed":failures==0,"pressure_nodes_m":mesh.vertices_m().iter().map(|p|[p.x,p.y,p.z]).collect::<Vec<_>>(),"velocity_node_count":model.nodes_m().len(),"cases":cases});
    if let Ok(path) = std::env::var("HEART_MIDPOINT_PRESSURE_MANUFACTURED_TRACE") {
        let f = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)
            .unwrap();
        serde_json::to_writer(f, &output).unwrap();
    }
    assert_eq!(failures, 0, "one or more manufactured runs failed");
}
