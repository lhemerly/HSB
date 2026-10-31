//! Synthetic time-step study of moving FSI coupled to a 0D–1D circulation.
#[path = "../tests/common/mod.rs"]
mod common;
use hemo_coupling::{
    surface_motion::{FaceMapping, SurfaceMotion},
    tetra_multiscale::{Limits, Port},
    tetra_p2_fsi,
    tetra_p2_fsi_circulation::{self, Inputs, Old, Options, SourceProfile},
};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{
    Material,
    dynamics::{DynamicBody, FixedDof},
};
use hemo_solver_1d::network::AdvanceBudget;
use hemo_solver_3d::tetra_p2::{Mode, Model, Options as FluidOptions, TimeScheme};
use serde_json::{Value, json};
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

fn scaled(mesh: &TetrahedralMesh, factor: f64) -> TetrahedralMesh {
    TetrahedralMesh::new(
        mesh.vertices_m()
            .iter()
            .map(|p| Point3::new(p.x * factor, p.y * factor, p.z * factor))
            .collect(),
        mesh.cells().to_vec(),
        Default::default(),
        || false,
    )
    .unwrap()
}

fn evaluate<'body, 'mesh>(
    old: Old<'_, 'body, 'mesh>,
    inputs: Inputs<'_>,
    options: &Options,
    budget: AdvanceBudget,
    rows: &mut Vec<Value>,
) -> hemo_core::Result<(tetra_p2_fsi::Step<'body, 'mesh>, hemo_coupling::Circulation)> {
    let trial = tetra_p2_fsi_circulation::trial_step(old, inputs, options, budget, || false)
        .map_err(|error| {
            eprintln!("failed starting at t={} s: {}", old.fluid.time_s(), error);
            error
        })?;
    let d = trial.fsi().diagnostics;
    rows.push(json!({"time_s":trial.fsi().solid().time_s(), "pressure_pa":trial.port_pressures_pa,
        "relative_volume_m3":trial.port_relative_volumes_m3, "source_start_m3_s":trial.port_source_start_m3_s,
        "source_end_m3_s":trial.port_source_end_m3_s, "pressure_residual_pa":trial.maximum_pressure_residual_pa,
        "volume_change_m3":trial.total_volume_change_m3, "source_residual_m3":trial.circuit_source_residual_m3,
        "fsi_port_volume_error_m3":d.port_volume_balance_error_m3, "fsi_evaluations":trial.fsi_evaluations,
        "accepted_network_steps":trial.network.steps, "accepted_network_attempts":trial.network.attempts,
        "old_fluid_pressure_pa":old.fluid.pressure_pa(), "stage_fluid_pressure_pa":trial.fsi().stage_pressure_pa(),
        "endpoint_fluid_pressure_pa":trial.fsi().pressure_pa(),
        "old_solid_force_n":old.solid.force_n(), "endpoint_solid_force_n":trial.fsi().solid().force_n(),
        "stage_momentum_residual_n":trial.fsi().stage_momentum_residual_n()}));
    Ok(trial.commit())
}

fn advance(
    old: Old<'_, '_, '_>,
    inputs: Inputs<'_>,
    options: &Options,
    budget: AdvanceBudget,
    steps: usize,
    rows: &mut Vec<Value>,
) -> hemo_core::Result<Value> {
    let interface = old.interface;
    let mut state = evaluate(old, inputs, options, budget, rows)?;
    for index in 1..steps {
        let (step, circulation) = &state;
        let model = step.endpoint_model(|| false)?;
        let fluid = step.bind_fluid(&model)?;
        let next = Old {
            interface,
            fluid: &fluid,
            solid: step.solid(),
            circulation,
            face_pressure_pa: step.endpoint_port_pressure_pa(),
        };
        state = evaluate(next, inputs, options, budget, rows)?;
        if (index + 1) % 32 == 0 {
            eprintln!("completed {} of {steps} steps", index + 1);
        }
    }
    let (step, circulation) = state;
    Ok(
        json!({"time_s":step.solid().time_s(), "solid_displacement_m":step.solid().displacement_m(),
        "solid_velocity_m_s":step.solid().velocity_m_s(), "fluid_velocity_m_s":step.velocity_m_s(),
        "fluid_pressure_pa":step.pressure_pa(), "circulation_volumes_m3":circulation.volumes_m3(),
        "circulation_pressure_pa":circulation.pressures()?.iter().map(|p|p.value).collect::<Vec<_>>(), "steps":rows}),
    )
}

fn run(
    steps: usize,
    profile: SourceProfile,
    relaxation: f64,
    iterations: usize,
    network_step: f64,
    scheme: TimeScheme,
) -> hemo_core::Result<Value> {
    let duration = 0.0004;
    let unit_fluid = grid(2, 0., 1.);
    let unit_solid = grid(1, 1., 0.5);
    let mapping = mappings(&unit_fluid, &unit_solid);
    let fluid = scaled(&unit_fluid, 0.001);
    let solid = scaled(&unit_solid, 0.001);
    let interface = SurfaceMotion::new(&fluid, &solid, &mapping, 1e-12, 0.99, || false).unwrap();
    let fixed: Vec<_> = solid
        .vertices_m()
        .iter()
        .enumerate()
        .filter(|(_, p)| p.z == 0.0015)
        .flat_map(|(vertex, _)| (0..3).map(move |axis| FixedDof { vertex, axis }))
        .collect();
    let body = DynamicBody::new(
        &solid,
        Material {
            young_modulus_pa: 1e6,
            poisson_ratio: 0.3,
        },
        1060.,
        &fixed,
        hemo_mechanics::Options {
            absolute_tolerance_n: 1e-16,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    let solid_zero = vec![[0.; 3]; solid.vertices_m().len()];
    let old_solid = body
        .initial_state(&solid_zero, &solid_zero, &solid_zero, || false)
        .unwrap();
    let groups: Vec<Vec<usize>> = [0., 0.001]
        .into_iter()
        .map(|x| {
            fluid
                .boundary_faces()
                .iter()
                .enumerate()
                .filter_map(|(i, f)| {
                    f.vertices()
                        .iter()
                        .all(|&v| (fluid.vertices_m()[v as usize].x - x).abs() < 1e-15)
                        .then_some(i)
                })
                .collect()
        })
        .collect();
    let selected: Vec<_> = groups.iter().flatten().copied().collect();
    let model = Model::new(
        &fluid,
        0,
        FluidOptions {
            density_kg_m3: 1060.,
            dynamic_viscosity_pa_s: 0.004,
            absolute_boundary_flux_tolerance_m3_s: 1e-18,
            ..Default::default()
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(&selected, || false)
    .unwrap();
    let zero = vec![[0.; 3]; model.nodes_m().len()];
    let old_fluid = model
        .initialize_with_momentum_residual(&zero, &vec![0.; fluid.vertices_m().len()], &zero, 0.)
        .unwrap();
    let circulation = common::passive([0., 0.], network_step, false);
    let pressures = vec![0.; selected.len()];
    let old = Old {
        interface: &interface,
        fluid: &old_fluid,
        solid: &old_solid,
        circulation: &circulation,
        face_pressure_pa: &pressures,
    };
    let fluid_delta = vec![[0.; 3]; fluid.vertices_m().len()];
    let inputs = Inputs {
        dt_s: duration / steps as f64,
        fluid_mode: Mode::Stokes,
        other_fluid_increment_m: &fluid_delta,
        fluid_body_force_n_m3: &zero,
        port_traction_offsets: None,
        old_external_solid_force_n: &solid_zero,
        new_external_solid_force_n: &solid_zero,
    };
    let options = Options {
        source_profile: profile,
        ports: groups
            .iter()
            .enumerate()
            .map(|(i, f)| Port {
                faces: f.clone(),
                compartment: i,
            })
            .collect(),
        coupling: Limits {
            probe_pressure_pa: 0.1,
            pressure_tolerance_pa: 1e-5,
            volume_tolerance_m3: 1e-18,
            ..Default::default()
        },
        fsi: tetra_p2_fsi::Options {
            time_scheme: scheme,
            maximum_iterations: iterations,
            relaxation,
            maximum_sparse_work: 70_000_000_000,
            maximum_structural_cell_applications: 2_000_000_000,
            maximum_harmonic_cell_applications: 1_000_000_000,
            maximum_total_jacobian_subintervals: 60_000_000,
            harmonic: hemo_solver_3d::tetra_harmonic::Options {
                absolute_residual_m2: 1e-25,
                ..Default::default()
            },
            absolute_displacement_tolerance_m: 1e-14,
            absolute_interface_velocity_tolerance_m_s: 1e-9,
            ..Default::default()
        },
        maximum_fsi_evaluations: 16,
        maximum_total_sparse_work: 2_000_000_000_000,
        ..Default::default()
    };
    let budget = AdvanceBudget {
        maximum_steps: 10000,
        maximum_attempts: 20000,
    };

    let mut rows = Vec::new();
    let result = advance(old, inputs, &options, budget, steps, &mut rows)?;
    Ok(
        json!({"steps":steps, "dt_s":inputs.dt_s, "profile":format!("{:?}",profile), "relaxation":relaxation, "maximum_iterations":iterations, "network_max_step_s":network_step, "time_scheme":format!("{:?}",scheme), "result":result}),
    )
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 2 && args.len() != 5 && args.len() != 6 && args.len() != 8 {
        return Err("usage: tetra_p2_fsi_circulation_refinement OUTPUT [NETWORK_MAX_STEP midpoint|backward constant|linear] or OUTPUT STEPS constant|linear RELAXATION ITERATIONS [NETWORK_MAX_STEP midpoint|backward]".into());
    }
    let path = &args[1];
    let mut cases = Vec::new();
    if args.len() == 6 || args.len() == 8 {
        let steps: usize = args[2].parse()?;
        if !(1..=512).contains(&steps) {
            return Err("steps must be 1..=512".into());
        }
        let profile = match args[3].as_str() {
            "constant" => SourceProfile::Constant,
            "linear" => SourceProfile::Linear,
            _ => return Err("unknown profile".into()),
        };
        let relaxation: f64 = args[4].parse()?;
        let iterations: usize = args[5].parse()?;
        let (network_step, scheme) = if args.len() == 8 {
            let limit: f64 = args[6].parse()?;
            if !limit.is_finite() || limit <= 0. {
                return Err("network step must be positive".into());
            }
            let scheme = match args[7].as_str() {
                "midpoint" => TimeScheme::Midpoint,
                "backward" => TimeScheme::BackwardEuler,
                _ => return Err("unknown time scheme".into()),
            };
            (limit, scheme)
        } else {
            (0.0001, TimeScheme::Midpoint)
        };
        eprintln!(
            "running {profile:?}, {steps} steps, relaxation {relaxation}, maximum iterations {iterations}"
        );
        cases.push(run(
            steps,
            profile,
            relaxation,
            iterations,
            network_step,
            scheme,
        )?);
    } else if args.len() == 5 {
        let network_step: f64 = args[2].parse()?;
        if !network_step.is_finite() || network_step <= 0. {
            return Err("network step must be positive".into());
        }
        let scheme = match args[3].as_str() {
            "midpoint" => TimeScheme::Midpoint,
            "backward" => TimeScheme::BackwardEuler,
            _ => return Err("unknown time scheme".into()),
        };
        let profile = match args[4].as_str() {
            "constant" => SourceProfile::Constant,
            "linear" => SourceProfile::Linear,
            _ => return Err("unknown source profile".into()),
        };
        for steps in [1, 2, 4, 8, 16] {
            eprintln!(
                "running {profile:?}, {scheme:?}, {steps} steps, network limit {network_step}"
            );
            cases.push(run(steps, profile, 0.5, 50, network_step, scheme)?);
        }
    } else {
        for profile in [SourceProfile::Constant, SourceProfile::Linear] {
            for steps in [1, 2, 4, 8, 16] {
                eprintln!("running {profile:?}, {steps} steps");
                cases.push(run(steps, profile, 0.5, 50, 0.0001, TimeScheme::Midpoint)?);
            }
        }
    }
    let output = json!({"schema":"tetra-p2-fsi-circulation-refinement-v1", "duration_s":0.0004,
        "description":"Synthetic passive circuit startup; successive differences are not exact errors.", "cases":cases});
    let file = std::fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(path)?;
    serde_json::to_writer_pretty(file, &output)?;
    Ok(())
}
