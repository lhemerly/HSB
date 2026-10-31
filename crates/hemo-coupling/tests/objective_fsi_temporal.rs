#![cfg(feature = "p2-fsi")]

use hemo_coupling::surface_overlap::{
    ChartPatch, CoplanarMortar, MortarOptions, ObjectiveMortar, ObjectiveOptions,
    ObjectiveStepOptions, OverlapOptions,
};
use hemo_geom::{Point3, volume::TetrahedralMesh};

fn height(x: f64, y: f64) -> f64 {
    0.01 * (x * x + y * y)
}
fn grid(n: usize, solid: bool) -> TetrahedralMesh {
    let id = |x: usize, y: usize, z: usize| ((x * (n + 1) + y) * (n + 1) + z) as u32;
    let mut points = Vec::new();
    for x in 0..=n {
        for y in 0..=n {
            for z in 0..=n {
                let a = x as f64 / n as f64;
                let b = y as f64 / n as f64;
                points.push(Point3::new(
                    a,
                    b,
                    height(a, b) + z as f64 / n as f64 - if solid { 1. } else { 0. },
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
fn faces(mesh: &TetrahedralMesh) -> Vec<usize> {
    mesh.boundary_faces()
        .iter()
        .enumerate()
        .filter_map(|(i, f)| {
            f.vertices()
                .iter()
                .all(|&v| {
                    let p = mesh.vertices_m()[v as usize];
                    (p.z - height(p.x, p.y)).abs() < 1e-12
                })
                .then_some(i)
        })
        .collect()
}
fn uv(mesh: &TetrahedralMesh) -> Vec<[f64; 2]> {
    mesh.vertices_m().iter().map(|p| [p.x, p.y]).collect()
}
fn options(pair_checks: usize, gap: f64) -> OverlapOptions {
    OverlapOptions {
        distance_tolerance_m: gap,
        relative_area_tolerance: 1e-10,
        maximum_pair_checks: pair_checks,
    }
}
fn parameters() -> ObjectiveOptions {
    ObjectiveOptions {
        minimum_reference_span_m: 1e-6,
        minimum_current_edge_ratio: 0.01,
        maximum_current_edge_ratio: 10.,
        minimum_sine_angle: 0.01,
        maximum_relative_gap: 0.05,
    }
}
fn step_options() -> ObjectiveStepOptions {
    ObjectiveStepOptions {
        absolute_velocity_tolerance_m_s: 1e-12,
        relative_velocity_tolerance: 1e-12,
        minimum_deformation_fraction: 1e-8,
        minimum_normalized_pivot: 1e-10,
        maximum_correction_gain: 10.,
        maximum_rigid_leakage: 1e-8,
        maximum_total_work: 1_000_000_000,
    }
}

use hemo_coupling::surface_overlap::ObjectiveStep;
use hemo_coupling::tetra_p2_fsi::{self, Inputs, MortarFsiOptions, ObjectiveTrialOptions, Options};
use hemo_mechanics::{
    Material,
    dynamics::{DynamicBody, FixedDof},
};
use hemo_solver_3d::tetra_p2::{Mode, Model, Options as FluidOptions};

#[derive(Debug)]
struct Outcome {
    velocity: Vec<[f64; 3]>,
    pressure: Vec<f64>,
    displacement: Vec<[f64; 3]>,
    max_power: f64,
    max_wall: f64,
    iterations: usize,
}

#[allow(clippy::too_many_arguments)]
fn advance<'i, 'm, 'body, 'mesh>(
    mortar: &'i ObjectiveMortar<'m>,
    previous: Option<&'i ObjectiveStep<'i, 'm>>,
    fluid: &hemo_solver_3d::tetra_p2::State<'_, '_>,
    solid: &hemo_mechanics::dynamics::State<'body, 'mesh>,
    dt: f64,
    remaining: usize,
    inputs: Inputs<'_>,
    options: ObjectiveTrialOptions,
) -> hemo_core::Result<Outcome> {
    let this_inputs = Inputs {
        fluid_mode: inputs.fluid_mode,
        other_fluid_increment_m: inputs.other_fluid_increment_m,
        fluid_body_force_n_m3: inputs.fluid_body_force_n_m3,
        port_pressure_pa: inputs.port_pressure_pa,
        old_port_pressure_pa: inputs.old_port_pressure_pa,
        port_traction_offsets: inputs.port_traction_offsets,
        old_external_solid_force_n: inputs.old_external_solid_force_n,
        new_external_solid_force_n: inputs.new_external_solid_force_n,
    };
    let trial = tetra_p2_fsi::trial_objective(
        mortar,
        previous,
        fluid,
        solid,
        dt,
        this_inputs,
        options,
        || false,
    )?;
    let power = trial.physical.diagnostics.interface_power_residual_w.abs();
    let wall = trial
        .physical
        .diagnostics
        .endpoint_wall_velocity_mismatch_m_s;
    let iterations = trial.physical.diagnostics.iterations;
    if remaining == 1 {
        return Ok(Outcome {
            velocity: trial.physical.velocity_m_s().to_vec(),
            pressure: trial.physical.pressure_pa().to_vec(),
            displacement: trial.physical.solid().displacement_m().to_vec(),
            max_power: power,
            max_wall: wall,
            iterations,
        });
    }
    let model = trial.physical.endpoint_model(|| false)?;
    let next_fluid = trial.physical.bind_fluid(&model)?;
    let mut out = advance(
        mortar,
        Some(&trial.interface),
        &next_fluid,
        trial.physical.solid(),
        dt,
        remaining - 1,
        inputs,
        options,
    )?;
    out.max_power = out.max_power.max(power);
    out.max_wall = out.max_wall.max(wall);
    out.iterations += iterations;
    Ok(out)
}

fn vector_diff(a: &[[f64; 3]], b: &[[f64; 3]]) -> f64 {
    a.iter()
        .zip(b)
        .flat_map(|(x, y)| (0..3).map(move |k| x[k] - y[k]))
        .fold(0f64, |n, v| n.hypot(v))
}
fn scalar_diff(a: &[f64], b: &[f64]) -> f64 {
    a.iter()
        .zip(b)
        .map(|(x, y)| x - y)
        .fold(0f64, |n, v| n.hypot(v))
}

#[test]
fn objective_fsi_time_refinement_reports_adjacent_differences() {
    let fluid = grid(3, false);
    let solid = grid(2, true);
    let ff = faces(&fluid);
    let sf = faces(&solid);
    let fu = uv(&fluid);
    let su = uv(&solid);
    let chart = ChartPatch {
        fluid_faces: &ff,
        solid_faces: &sf,
        fluid_uv: &fu,
        solid_uv: &su,
    };
    let base = CoplanarMortar::build_charted(
        &fluid,
        &solid,
        &[chart],
        options(1000, 0.005),
        0.99,
        MortarOptions {
            maximum_work: 1_000_000,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    let mortar = ObjectiveMortar::new(base, parameters(), || false).unwrap();
    let fixed: Vec<_> = solid
        .vertices_m()
        .iter()
        .enumerate()
        .filter(|(_, p)| (p.z - height(p.x, p.y) + 1.).abs() < 1e-12)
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
    )
    .unwrap();
    let zs = vec![[0.; 3]; solid.vertices_m().len()];
    let old_solid = body.initial_state(&zs, &zs, &zs, || false).unwrap();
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
                        .all(|&v| (fluid.vertices_m()[v as usize].x - x).abs() < 1e-12)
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
    )
    .unwrap()
    .with_traction_faces(&ports, || false)
    .unwrap();
    let zero = vec![[0.; 3]; model.nodes_m().len()];
    let old_fluid = model
        .initialize_with_momentum_residual(&zero, &vec![0.; fluid.vertices_m().len()], &zero, 0.)
        .unwrap();
    let boundary = vec![[0.; 3]; fluid.vertices_m().len()];
    let pressure = vec![0.2; ports.len()];
    let inputs = || Inputs {
        fluid_mode: Mode::Stokes,
        other_fluid_increment_m: &boundary,
        fluid_body_force_n_m3: &zero,
        port_pressure_pa: &pressure,
        old_port_pressure_pa: None,
        port_traction_offsets: None,
        old_external_solid_force_n: &zs,
        new_external_solid_force_n: &zs,
    };
    let opts = ObjectiveTrialOptions {
        fsi: Options {
            maximum_iterations: 30,
            relaxation: 0.7,
            absolute_displacement_tolerance_m: 1e-11,
            maximum_sparse_work: 31_000_000_000,
            ..Default::default()
        },
        mortar: MortarFsiOptions {
            maximum_gap_m: 0.005,
            minimum_opposition_cos: 0.99,
            absolute_interface_power_tolerance_w: 1e-12,
            relative_interface_power_tolerance: 1e-9,
            maximum_total_mortar_work: 400_000_000,
        },
        step: ObjectiveStepOptions {
            maximum_total_work: 5_000_000,
            ..step_options()
        },
        history_displacement_tolerance_m: 1e-9,
        history_velocity_tolerance_m_s: 1e-7,
        old_fluid_geometry_tolerance_m: 1e-9,
    };
    let mut outcomes = Vec::new();
    for steps in [1usize, 2, 4, 8] {
        let result = advance(
            &mortar,
            None,
            &old_fluid,
            &old_solid,
            0.01 / steps as f64,
            steps,
            inputs(),
            opts,
        )
        .unwrap();
        assert!(
            result.max_power < 1e-9
                && result.max_wall < opts.fsi.absolute_interface_velocity_tolerance_m_s
        );
        outcomes.push(result);
    }
    let velocity: Vec<_> = outcomes
        .windows(2)
        .map(|w| vector_diff(&w[0].velocity, &w[1].velocity))
        .collect();
    let pressure: Vec<_> = outcomes
        .windows(2)
        .map(|w| scalar_diff(&w[0].pressure, &w[1].pressure))
        .collect();
    let displacement: Vec<_> = outcomes
        .windows(2)
        .map(|w| vector_diff(&w[0].displacement, &w[1].displacement))
        .collect();
    assert!(
        velocity
            .iter()
            .chain(&pressure)
            .chain(&displacement)
            .all(|x| x.is_finite())
    );
    println!(
        "objective_temporal velocity_l2={velocity:?} pressure_l2={pressure:?} solid_displacement_l2={displacement:?} iterations={:?}",
        outcomes.iter().map(|o| o.iterations).collect::<Vec<_>>()
    );
    #[cfg(feature = "p2-fsi-circulation")]
    if let Ok(path) = std::env::var("HEART_OBJECTIVE_TEMPORAL_TRACE") {
        let series:Vec<_>=outcomes.iter().map(|o|serde_json::json!({"velocity":o.velocity,"pressure":o.pressure,"displacement":o.displacement,"max_power":o.max_power,"max_wall":o.max_wall,"iterations":o.iterations})).collect();
        let trace = serde_json::json!({"steps":[1,2,4,8],"duration_s":0.01,"series":series,"velocity_adjacent_l2":velocity,"pressure_adjacent_l2":pressure,"displacement_adjacent_l2":displacement});
        let file = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)
            .unwrap();
        serde_json::to_writer_pretty(file, &trace).unwrap();
    }
}
