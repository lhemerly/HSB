#![cfg(feature = "p2-fsi-circulation")]

use hemo_coupling::surface_overlap::{
    ChartPatch, CoplanarMortar, MortarOptions, ObjectiveMidpointForceLimits,
    ObjectiveMidpointOptions, ObjectiveMortar, ObjectiveOptions, ObjectiveSecantOptions,
    OverlapOptions,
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
use hemo_coupling::tetra_p2_fsi::{
    self, Inputs, MortarFsiOptions, ObjectiveMidpointFsiHistory, ObjectiveMidpointTrialOptions,
    Options,
};
use hemo_mechanics::{
    Material,
    dynamics::{DynamicBody, FixedDof},
};
use hemo_solver_3d::tetra_p2::{Mode, Model, Options as FluidOptions, TimeScheme};

struct Outcome {
    velocity: Vec<[f64; 3]>,
    pressure: Vec<f64>,
    displacement: Vec<[f64; 3]>,
    solid_velocity: Vec<[f64; 3]>,
}

#[derive(Debug)]
struct Failure {
    phase: &'static str,
    error: hemo_core::Error,
}

#[allow(clippy::too_many_arguments)]
fn advance<'i, 'm, 'body, 'mesh>(
    mortar: &'i ObjectiveMortar<'m>,
    previous: Option<&ObjectiveMidpointFsiHistory<'i, 'm>>,
    fluid: &hemo_solver_3d::tetra_p2::State<'_, '_>,
    solid: &hemo_mechanics::dynamics::State<'body, 'mesh>,
    dt: f64,
    remaining: usize,
    boundary: &[[f64; 3]],
    zero: &[[f64; 3]],
    zs: &[[f64; 3]],
    ports: usize,
    options: ObjectiveMidpointTrialOptions,
    compare_same_input: bool,
    records: &mut Vec<serde_json::Value>,
    same_input: &mut Vec<serde_json::Value>,
) -> Result<Outcome, Failure> {
    let t0 = fluid.time_s();
    let pressure = |time: f64| 0.2 * (time / 0.01).powi(3);
    let old_pressure = vec![pressure(t0); ports];
    let new_pressure = vec![pressure(t0 + dt); ports];
    let shared_input = (remaining == 1 && compare_same_input).then(|| serde_json::json!({
        "fluid_velocity":fluid.velocity_m_s(),"fluid_pressure":fluid.pressure_pa(),
        "fluid_momentum_residual":fluid.momentum_residual_n(),
        "fluid_mesh_vertices":fluid.model().mesh().vertices_m().iter().map(|p| [p.x,p.y,p.z]).collect::<Vec<_>>(),
        "solid_displacement":solid.displacement_m(),"solid_velocity":solid.velocity_m_s(),
        "solid_acceleration":solid.acceleration_m_s2(),"solid_force":solid.force_n(),
        "previous_history":previous.map(|p| serde_json::json!({"time_s":p.endpoint_time_s(),
            "structural_force":p.endpoint_structural_force_n(),"fluid_residual":p.endpoint_fluid_residual_n(),
            "structural_displacement":p.step().structural_displacement_m(),
            "structural_stage_velocity":p.step().structural_stage_velocity_m_s(),
            "structural_endpoint_velocity":p.step().structural_endpoint_velocity_m_s(),
            "wall_stage_velocity":p.step().wall_stage_velocity_m_s(),
            "wall_endpoint_velocity":p.step().wall_endpoint_velocity_m_s()})),
    }));
    let run = |opts: ObjectiveMidpointTrialOptions, observations: &mut Vec<serde_json::Value>| {
        tetra_p2_fsi::trial_objective_midpoint_diagnostic(
            mortar,
            previous,
            fluid,
            solid,
            dt,
            Inputs {
                fluid_mode: Mode::Stokes,
                other_fluid_increment_m: boundary,
                fluid_body_force_n_m3: zero,
                port_pressure_pa: &new_pressure,
                old_port_pressure_pa: Some(&old_pressure),
                port_traction_offsets: None,
                old_external_solid_force_n: zs,
                new_external_solid_force_n: zs,
            },
            opts,
            |o| {
                observations.push(serde_json::json!({
                    "iteration":o.iteration,
                    "guess_displacement_m":o.guess_displacement_m,
                    "candidate_displacement_m":o.candidate_displacement_m,
                    "pressure_pa":o.pressure_pa,
                    "pressure_change_pa":o.pressure_iteration_change_pa,
                    "displacement_residual_m":o.displacement_residual_m,
                    "displacement_tolerance_m":o.displacement_tolerance_m,
                    "wall_mismatch_m_s":o.wall_velocity_mismatch_m_s,
                    "relaxation_factor":o.relaxation_factor,
                    "check":format!("{:?}",o.check),
                }));
                Ok(())
            },
            || false,
        )
    };
    if remaining == 1 && compare_same_input {
        for (name, limit) in [("pressure-1e-8", 1e-8), ("pressure-1e-9", 1e-9)] {
            let mut alternative = options;
            alternative.fsi.absolute_pressure_iteration_tolerance_pa = Some(limit);
            let mut observations = Vec::new();
            let trial = run(alternative, &mut observations)
                .map_err(|error| Failure { phase: name, error })?;
            same_input.push(serde_json::json!({
                "name":name,"limit_pa":limit,"time_start_s":t0,"dt_s":dt,
                "velocity":trial.physical.velocity_m_s(),"pressure":trial.physical.pressure_pa(),
                "displacement":trial.physical.solid().displacement_m(),
                "solid_velocity":trial.physical.solid().velocity_m_s(),
                "iterations":trial.physical.diagnostics.iterations,
                "power":trial.physical.diagnostics.interface_power_residual_w.abs(),
                "wall":trial.physical.diagnostics.endpoint_wall_velocity_mismatch_m_s,
                "endpoint":trial.history.step().diagnostics().endpoint_velocity_error_m_s,
                "temporal_work":trial.physical.diagnostics.temporal_interface_work_mismatch_j.abs(),
                "displacement_residual":trial.physical.diagnostics.displacement_residual_m,
                "algebraic_residual":trial.physical.diagnostics.fluid.relative_algebraic_residual,
                "pressure_change":trial.physical.diagnostics.pressure_iteration_change_pa,
                "shared_input":shared_input,
                "observations":observations,
            }));
        }
    }
    let mut observations = Vec::new();
    let trial = run(options, &mut observations).map_err(|error| Failure {
        phase: "trajectory",
        error,
    })?;
    for ((&previous, &stage), &endpoint) in fluid
        .pressure_pa()
        .iter()
        .zip(trial.physical.stage_pressure_pa())
        .zip(trial.physical.pressure_pa())
    {
        assert!((2.0 * stage - previous - endpoint).abs() <= 1e-12);
    }
    records.push(serde_json::json!({
        "time_start_s":t0,"dt_s":dt,"old_port_pressure_pa":old_pressure,"new_port_pressure_pa":new_pressure,"pressure":trial.physical.pressure_pa(),
        "stage_pressure":trial.physical.stage_pressure_pa(),
        "observations":observations,"iterations":trial.physical.diagnostics.iterations,
        "power":trial.physical.diagnostics.interface_power_residual_w.abs(),
        "wall":trial.physical.diagnostics.endpoint_wall_velocity_mismatch_m_s,
        "endpoint":trial.history.step().diagnostics().endpoint_velocity_error_m_s,
        "temporal_work":trial.physical.diagnostics.temporal_interface_work_mismatch_j.abs(),
        "displacement_residual":trial.physical.diagnostics.displacement_residual_m,
        "algebraic_residual":trial.physical.diagnostics.fluid.relative_algebraic_residual,
        "pressure_change":trial.physical.diagnostics.pressure_iteration_change_pa,
        "shared_input":shared_input,
    }));
    if remaining == 1 {
        return Ok(Outcome {
            velocity: trial.physical.velocity_m_s().to_vec(),
            pressure: trial.physical.pressure_pa().to_vec(),
            displacement: trial.physical.solid().displacement_m().to_vec(),
            solid_velocity: trial.physical.solid().velocity_m_s().to_vec(),
        });
    }
    let model = trial
        .physical
        .endpoint_model(|| false)
        .map_err(|error| Failure {
            phase: "endpoint_model",
            error,
        })?;
    let next_fluid = trial.physical.bind_fluid(&model).map_err(|error| Failure {
        phase: "bind_fluid",
        error,
    })?;
    advance(
        mortar,
        Some(&trial.history),
        &next_fluid,
        trial.physical.solid(),
        dt,
        remaining - 1,
        boundary,
        zero,
        zs,
        ports,
        options,
        compare_same_input,
        records,
        same_input,
    )
}

#[test]
fn objective_midpoint_cubic_pressure_comparison() {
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
            sparse: hemo_solver_3d::tetra_stokes::SparseOptions {
                relative_residual_tolerance: 1e-13,
                ..Default::default()
            },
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
    let opts = ObjectiveMidpointTrialOptions {
        fsi: Options {
            time_scheme: TimeScheme::Midpoint,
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
            maximum_total_mortar_work: 7_000_000_000,
        },
        step: ObjectiveMidpointOptions {
            secant: ObjectiveSecantOptions {
                quadrature_panels: 4,
                absolute_displacement_tolerance_m: 1e-11,
                relative_displacement_tolerance: 1e-11,
                maximum_path_intervals: 128,
                maximum_total_work: 40_000_000,
            },
            absolute_stage_velocity_tolerance_m_s: 1e-9,
            relative_stage_velocity_tolerance: 0.,
            absolute_endpoint_velocity_tolerance_m_s: 1e-6,
            relative_endpoint_velocity_tolerance: 0.,
            maximum_total_work: 100_000_000,
        },
        force: ObjectiveMidpointForceLimits {
            absolute_power_tolerance_w: 1e-9,
            relative_power_tolerance: 0.,
            absolute_resultant_tolerance_n: 1e-9,
            relative_resultant_tolerance: 0.,
            absolute_moment_tolerance_nm: 1e-6,
            relative_moment_tolerance: 0.,
            maximum_total_work: 50_000_000,
        },
        history_displacement_tolerance_m: 1e-9,
        history_velocity_tolerance_m_s: 1e-7,
        old_fluid_geometry_tolerance_m: 1e-9,
    };
    let mut cases = Vec::new();
    let output_path =
        std::env::var("HEART_OBJECTIVE_MIDPOINT_CUBIC_TRACE").expect("set a new trace path");
    for (name, pressure_limit) in [
        ("pressure-1e-8", 1e-8),
        ("pressure-1e-9", 1e-9),
        ("pressure-1e-11", 1e-11),
    ] {
        let scale = 0.01;
        let mut tighter = opts;
        tighter.fsi.absolute_displacement_tolerance_m = 1e-11 * scale;
        tighter.fsi.relative_displacement_tolerance = 0.;
        tighter.fsi.absolute_pressure_iteration_tolerance_pa = Some(pressure_limit);
        tighter.fsi.absolute_interface_velocity_tolerance_m_s = 1e-8 * scale;
        tighter.history_displacement_tolerance_m = 1e-9 * scale;
        tighter.history_velocity_tolerance_m_s = 1e-7 * scale;
        tighter.old_fluid_geometry_tolerance_m = 1e-9 * scale;
        let mut series = Vec::new();
        for steps in [4usize, 8, 16] {
            let mut records = Vec::new();
            let mut same_input = Vec::new();
            let outcome = advance(
                &mortar,
                None,
                &old_fluid,
                &old_solid,
                0.01 / steps as f64,
                steps,
                &boundary,
                &zero,
                &zs,
                ports.len(),
                tighter,
                name == "pressure-1e-11",
                &mut records,
                &mut same_input,
            );
            let outcome = match outcome {
                Ok(value) => value,
                Err(failure) => {
                    let trace = serde_json::json!({"completed":false,"failed_case":name,"failed_steps":steps,"phase":failure.phase,"error":format!("{:?}",failure.error),"completed_cases":cases,"completed_levels":series,"partial_steps":records,"same_input":same_input});
                    let file = std::fs::OpenOptions::new()
                        .write(true)
                        .create_new(true)
                        .open(&output_path)
                        .unwrap();
                    serde_json::to_writer_pretty(file, &trace).unwrap();
                    eprintln!("diagnostic did not complete: {name} {steps} {failure:?}");
                    return;
                }
            };
            let stage = |i: usize| -> Vec<f64> {
                serde_json::from_value(records[i]["stage_pressure"].clone()).unwrap()
            };
            let a = stage(steps - 3);
            let b = stage(steps - 2);
            let c = stage(steps - 1);
            let dt = 0.01 / steps as f64;
            let two =
                hemo_solver_3d::tetra_p2::pressure_estimate::estimate_endpoint(&b, dt, &c, dt)
                    .unwrap();
            let three = hemo_solver_3d::tetra_p2::pressure_estimate::estimate_endpoint_quadratic(
                [&a, &b, &c],
                [dt; 3],
            )
            .unwrap();
            series.push(serde_json::json!({"steps":steps,"velocity":outcome.velocity,"pressure":outcome.pressure,"two_stage_pressure":two,"three_stage_pressure":three,"displacement":outcome.displacement,"solid_velocity":outcome.solid_velocity,"step_records":records,"same_input":same_input}));
        }
        cases.push(serde_json::json!({"name":name,"limit_pa":pressure_limit,"series":series}));
    }
    let trace = serde_json::json!({"completed":true,"duration_s":0.01,"steps":[4,8,16],"history":"cubic","cases":cases});
    let file = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(&output_path)
        .unwrap();
    serde_json::to_writer_pretty(file, &trace).unwrap();
}
