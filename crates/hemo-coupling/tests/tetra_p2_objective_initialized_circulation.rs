#![cfg(feature = "p2-fsi-circulation")]
mod common;
use hemo_core::PA_PER_MMHG;
use hemo_coupling::{
    surface_overlap::{
        ChartPatch, CoplanarMortar, MortarOptions, ObjectiveMortar, ObjectiveOptions,
        ObjectiveStepOptions, OverlapOptions,
    },
    tetra_multiscale::{Limits, Port},
    tetra_p2_fsi,
    tetra_p2_fsi_circulation::{
        self as coupled, Inputs, ObjectiveCirculationOptions, ObjectiveOld, Options,
    },
    tetra_p2_hydrostatic::{self, MortarInitializationOptions},
    tetra_p2_steady_fsi,
};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{
    Material,
    dynamics::{DynamicBody, FixedDof},
};
use hemo_solver_1d::network::AdvanceBudget;
use hemo_solver_3d::tetra_p2::{Mode, Model, Options as FluidOptions};
fn height(x: f64, y: f64) -> f64 {
    0.01 * (x * x + y * y)
}
fn grid(n: usize, z0: f64, dz: f64) -> TetrahedralMesh {
    let id = |x: usize, y: usize, z: usize| ((x * (n + 1) + y) * (n + 1) + z) as u32;
    let mut points = Vec::new();
    for x in 0..=n {
        for y in 0..=n {
            for z in 0..=n {
                points.push(Point3::new(
                    x as f64 / n as f64,
                    y as f64 / n as f64,
                    z0 + dz * z as f64 / n as f64
                        + height(x as f64 / n as f64, y as f64 / n as f64),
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
                    let mut position = [x, y, z];
                    let mut cell = [id(x, y, z); 4];
                    for (i, axis) in order.into_iter().enumerate() {
                        position[axis] += 1;
                        cell[i + 1] = id(position[0], position[1], position[2]);
                    }
                    cells.push(cell);
                }
            }
        }
    }
    TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap()
}

fn patch(mesh: &TetrahedralMesh) -> Vec<usize> {
    mesh.boundary_faces()
        .iter()
        .enumerate()
        .filter(|(_, face)| {
            face.vertices().iter().all(|v| {
                let p = mesh.vertices_m()[*v as usize];
                (p.z - 0.001 * height(p.x / 0.001, p.y / 0.001)).abs() < 1e-14
            })
        })
        .map(|(i, _)| i)
        .collect()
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

#[test]
fn initialized_flowing_objective_state_advances_with_circulation() {
    let fluid = scaled(&grid(3, 0., 1.), 0.001);
    let solid = scaled(&grid(2, -1., 1.), 0.001);
    let ff = patch(&fluid);
    let sf = patch(&solid);
    let fu: Vec<_> = fluid.vertices_m().iter().map(|p| [p.x, p.y]).collect();
    let su: Vec<_> = solid.vertices_m().iter().map(|p| [p.x, p.y]).collect();
    let base = CoplanarMortar::build_charted(
        &fluid,
        &solid,
        &[ChartPatch {
            fluid_faces: &ff,
            solid_faces: &sf,
            fluid_uv: &fu,
            solid_uv: &su,
        }],
        OverlapOptions {
            distance_tolerance_m: 2e-6,
            relative_area_tolerance: 1e-10,
            maximum_pair_checks: 1000,
        },
        0.99,
        MortarOptions {
            maximum_work: 1_000_000,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    let interface = ObjectiveMortar::new(
        base,
        ObjectiveOptions {
            minimum_reference_span_m: 1e-9,
            minimum_current_edge_ratio: 0.01,
            maximum_current_edge_ratio: 10.,
            minimum_sine_angle: 0.01,
            maximum_relative_gap: 0.05,
        },
        || false,
    )
    .unwrap();
    let fixed: Vec<_> = solid
        .vertices_m()
        .iter()
        .enumerate()
        .filter(|(_, p)| (p.z + 0.001 - 0.001 * height(p.x / 0.001, p.y / 0.001)).abs() < 1e-14)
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
            absolute_tolerance_n: 1e-14,
            relative_tolerance: 1e-10,
            ..Default::default()
        },
        || false,
    )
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
    let solid_zero = vec![[0.; 3]; solid.vertices_m().len()];
    let fluid_zero = vec![[0.; 3]; model.nodes_m().len()];
    let delta = vec![[0.; 3]; fluid.vertices_m().len()];
    let circuit = common::passive([0.2 / PA_PER_MMHG, 0.1 / PA_PER_MMHG], 0.0001, false);
    let pressures = circuit.pressures().unwrap();
    let face_pressure: Vec<_> = selected
        .iter()
        .map(|f| {
            if groups[0].contains(f) {
                pressures[0].value
            } else {
                pressures[1].value
            }
        })
        .collect();
    let fixed_point = tetra_p2_hydrostatic::Options {
        maximum_iterations: 30,
        relaxation: 0.7,
        absolute_displacement_tolerance_m: 1e-15,
        relative_displacement_tolerance: 0.,
        absolute_force_tolerance_n: 1e-12,
        relative_force_tolerance: 0.,
        ..Default::default()
    };
    let init_mortar = MortarInitializationOptions {
        maximum_gap_m: 2e-6,
        minimum_opposition_cos: 0.99,
        maximum_total_mortar_work: tetra_p2_hydrostatic::objective_mortar_work_bound(
            &interface,
            fixed_point.maximum_iterations,
        )
        .unwrap(),
    };
    let bounded = tetra_p2_hydrostatic::objective_mortar_work_bound(
        &interface,
        fixed_point.maximum_iterations,
    )
    .unwrap();
    assert_eq!(init_mortar.maximum_total_mortar_work, bounded);
    assert!(matches!(
        tetra_p2_hydrostatic::initialize_objective(
            &interface,
            &model,
            &body,
            0.15,
            &solid_zero,
            fixed_point,
            MortarInitializationOptions {
                maximum_total_mortar_work: bounded - 1,
                ..init_mortar
            },
            || false
        ),
        Err(hemo_core::Error::ResourceLimit(
            "FSI initialization mortar work"
        ))
    ));
    assert!(matches!(
        tetra_p2_hydrostatic::initialize_objective(
            &interface,
            &model,
            &body,
            0.15,
            &solid_zero,
            fixed_point,
            init_mortar,
            || true
        ),
        Err(hemo_core::Error::Cancelled)
    ));
    let hydro = tetra_p2_hydrostatic::initialize_objective(
        &interface,
        &model,
        &body,
        0.15,
        &solid_zero,
        fixed_point,
        init_mortar,
        || false,
    )
    .unwrap();
    assert!(hydro.maximum_free_force_residual_n() <= fixed_point.absolute_force_tolerance_n);
    let hydro_model = Model::new(
        hydro.fluid_mesh(),
        model.gauge_vertex(),
        model.options(),
        || false,
    )
    .unwrap()
    .with_traction_faces(&selected, || false)
    .unwrap();
    let hydro_fluid = hydro.fluid_state(&hydro_model).unwrap();
    assert!(
        hydro_fluid
            .velocity_m_s()
            .iter()
            .flatten()
            .all(|x| *x == 0.)
    );
    let hydro_reaction = interface
        .base()
        .condense_p2_reactions(
            &hydro_model,
            hydro_fluid.momentum_residual_n().unwrap(),
            || false,
        )
        .unwrap();
    let hydro_force = interface
        .state(hydro.solid().displacement_m(), || false)
        .unwrap()
        .distribute_forces(&hydro_reaction.vertex_forces_n, || false)
        .unwrap();
    assert_eq!(hydro_force.values, hydro.interface_force_n());
    assert!(matches!(
        tetra_p2_steady_fsi::initialize_objective(
            &interface,
            &model,
            &body,
            tetra_p2_steady_fsi::Inputs {
                face_pressures_pa: &face_pressure,
                port_traction_offsets_pa: None,
                fluid_body_force_n_m3: &fluid_zero,
                external_solid_force_n: &solid_zero
            },
            tetra_p2_steady_fsi::Options {
                fixed_point,
                ..Default::default()
            },
            MortarInitializationOptions {
                maximum_total_mortar_work: bounded - 1,
                ..init_mortar
            },
            || false
        ),
        Err(hemo_core::Error::ResourceLimit(
            "FSI initialization mortar work"
        ))
    ));
    let init = tetra_p2_steady_fsi::initialize_objective(
        &interface,
        &model,
        &body,
        tetra_p2_steady_fsi::Inputs {
            face_pressures_pa: &face_pressure,
            port_traction_offsets_pa: None,
            fluid_body_force_n_m3: &fluid_zero,
            external_solid_force_n: &solid_zero,
        },
        tetra_p2_steady_fsi::Options {
            fixed_point,
            ..Default::default()
        },
        init_mortar,
        || false,
    )
    .unwrap();
    let current = Model::new(
        init.fluid_mesh(),
        model.gauge_vertex(),
        model.options(),
        || false,
    )
    .unwrap()
    .with_traction_faces(&selected, || false)
    .unwrap();
    let old_fluid = init.fluid_state(&current).unwrap();
    eprintln!(
        "steady_initialization update_m={:.17e} force_residual_n={:.17e} max_displacement_m={:.17e}",
        init.maximum_displacement_update_m(),
        init.maximum_free_force_residual_n(),
        init.solid()
            .displacement_m()
            .iter()
            .flatten()
            .fold(0f64, |m, x| m.max(x.abs()))
    );
    assert!(
        old_fluid
            .velocity_m_s()
            .iter()
            .flatten()
            .any(|x| x.abs() > 1e-7)
    );
    assert_eq!(init.face_pressures_pa(), face_pressure);
    let objective_state = interface
        .state(init.solid().displacement_m(), || false)
        .unwrap();
    let condensed = interface
        .base()
        .condense_p2_reactions(&current, old_fluid.momentum_residual_n().unwrap(), || false)
        .unwrap();
    let mapped_force = objective_state
        .distribute_forces(&condensed.vertex_forces_n, || false)
        .unwrap();
    assert_eq!(mapped_force.values, init.interface_force_n());
    assert_eq!(init.solid().force_n(), init.interface_force_n());
    for (&node, displacement) in interface
        .fluid_vertices()
        .iter()
        .zip(objective_state.displacement_m())
    {
        let current = init.fluid_mesh().vertices_m()[node];
        let reference = fluid.vertices_m()[node];
        for k in 0..3 {
            assert!((current[k] - reference[k] - displacement[k]).abs() < 1e-18);
        }
    }
    if let Ok(dir) = std::env::var("HEART_OBJECTIVE_INITIALIZATION_DIR") {
        use std::io::Write;
        let write = |name: &str, bytes: &[u8]| {
            let mut file = std::fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(std::path::Path::new(&dir).join(name))
                .unwrap();
            file.write_all(bytes).unwrap();
        };
        for (name, bytes) in [
            (
                "fluid-layout.bin",
                current.checkpoint_layout(|| false).unwrap(),
            ),
            (
                "fluid-state.bin",
                old_fluid.checkpoint_state(|| false).unwrap(),
            ),
            (
                "solid-layout.bin",
                body.checkpoint_layout(|| false).unwrap(),
            ),
            (
                "solid-state.bin",
                init.solid().checkpoint_state(|| false).unwrap(),
            ),
            (
                "circuit-layout.bin",
                circuit.checkpoint_layout(|| false).unwrap(),
            ),
            (
                "circuit-state.bin",
                circuit.checkpoint_state(|| false).unwrap(),
            ),
        ] {
            write(name, &bytes);
        }
        let xyz = |mesh: &TetrahedralMesh| {
            mesh.vertices_m()
                .iter()
                .map(|p| [p.x, p.y, p.z])
                .collect::<Vec<_>>()
        };
        let samples: Vec<_> = interface.base().overlap().transfer.samples().iter().map(|s| serde_json::json!({
            "face":s.face, "position":s.position_m, "bary":s.barycentric, "area":s.area_weight_m2,
        })).collect();
        let fluid_faces: Vec<_> = ff
            .iter()
            .map(|&i| (i, fluid.boundary_faces()[i].vertices()))
            .collect();
        let solid_faces: Vec<_> = sf
            .iter()
            .map(|&i| solid.boundary_faces()[i].vertices())
            .collect();
        let current_faces: Vec<_> = init
            .fluid_mesh()
            .boundary_faces()
            .iter()
            .map(|f| {
                serde_json::json!({
                    "vertices":f.vertices(), "normal":f.outward_normal(), "area":f.area_m2(),
                })
            })
            .collect();
        let velocity_input: Vec<_> = (0..solid.vertices_m().len())
            .map(|i| {
                [
                    1e-5 * (i as f64).sin(),
                    1e-5 * (i as f64).cos(),
                    1e-5 * ((i * 3) as f64).sin(),
                ]
            })
            .collect();
        let mapped_velocity = objective_state.velocity(&velocity_input, || false).unwrap();
        let trace = serde_json::json!({
            "fluid_points":xyz(&fluid), "solid_points":xyz(&solid), "fluid_faces":fluid_faces, "solid_faces":solid_faces,
            "fluid_nodes":interface.fluid_vertices(), "samples":samples, "anchors":interface.anchors(),
            "displacement":init.solid().displacement_m(), "velocity_input":velocity_input,
            "mapped_displacement":objective_state.displacement_m(), "mapped_velocity":mapped_velocity.values,
            "fluid_forces":condensed.vertex_forces_n, "solid_forces":init.interface_force_n(),
            "current_fluid":xyz(init.fluid_mesh()), "fluid_cells":fluid.cells(),
            "fluid_cell_nodes":(0..fluid.cells().len()).map(|i| current.cell_velocity_nodes(i).unwrap()).collect::<Vec<_>>(),
            "current_faces":current_faces, "interface_face_nodes":ff.iter().map(|&i| current.boundary_face_velocity_nodes(i).unwrap()).collect::<Vec<_>>(),
            "fluid_boundary_nodes":current.boundary_nodes(), "traction_faces":selected, "face_pressure":face_pressure,
            "fluid_velocity":old_fluid.velocity_m_s(), "fluid_pressure":old_fluid.pressure_pa(),
            "fluid_momentum_residual":old_fluid.momentum_residual_n().unwrap(), "body_force":fluid_zero,
            "rho":current.density_kg_m3(), "mu":current.dynamic_viscosity_pa_s(),
            "init_iterations":init.iterations(), "init_force_residual_n":init.maximum_free_force_residual_n(),
            "init_update_m":init.maximum_displacement_update_m(), "hydro_force_residual_n":hydro.maximum_free_force_residual_n(),
        });
        write("trace.json", &serde_json::to_vec_pretty(&trace).unwrap());
    }
    let old = ObjectiveOld {
        previous: None,
        interface: &interface,
        fluid: &old_fluid,
        solid: init.solid(),
        circulation: &circuit,
        face_pressure_pa: init.face_pressures_pa(),
    };
    let inputs = Inputs {
        dt_s: 0.0001,
        fluid_mode: Mode::Stokes,
        other_fluid_increment_m: &delta,
        fluid_body_force_n_m3: &fluid_zero,
        port_traction_offsets: None,
        old_external_solid_force_n: &solid_zero,
        new_external_solid_force_n: &solid_zero,
    };
    let options = Options {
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
            maximum_iterations: 25,
            absolute_displacement_tolerance_m: 1e-14,
            absolute_interface_velocity_tolerance_m_s: 1e-9,
            ..Default::default()
        },
        maximum_fsi_evaluations: 16,
        ..Default::default()
    };
    let objective_step = ObjectiveStepOptions {
        absolute_velocity_tolerance_m_s: 1e-12,
        relative_velocity_tolerance: 1e-12,
        minimum_deformation_fraction: 1e-8,
        minimum_normalized_pivot: 1e-10,
        maximum_correction_gain: 10.,
        maximum_rigid_leakage: 1e-8,
        maximum_total_work: 5_000_000,
    };
    let per = tetra_p2_fsi::objective_mortar_work_bound(
        &interface,
        options.fsi.maximum_iterations,
        objective_step.maximum_total_work,
    )
    .unwrap();
    let mortar = ObjectiveCirculationOptions {
        step: objective_step,
        history_displacement_tolerance_m: 1e-12,
        history_velocity_tolerance_m_s: 1e-8,
        old_fluid_geometry_tolerance_m: 1e-12,
        fsi: tetra_p2_fsi::MortarFsiOptions {
            maximum_gap_m: 2e-6,
            minimum_opposition_cos: 0.99,
            absolute_interface_power_tolerance_w: 1e-14,
            relative_interface_power_tolerance: 1e-9,
            maximum_total_mortar_work: per,
        },
        maximum_total_mortar_work: 16 * per,
    };
    let nonlinear = hemo_solver_3d::tetra_stokes::NonlinearOptions {
        maximum_solves: 16,
        absolute_defect_n: 1e-14,
        relative_defect: 1e-8,
        ..Default::default()
    };
    let nonlinear_init = tetra_p2_steady_fsi::initialize_objective(
        &interface,
        &model,
        &body,
        tetra_p2_steady_fsi::Inputs {
            face_pressures_pa: &face_pressure,
            port_traction_offsets_pa: None,
            fluid_body_force_n_m3: &fluid_zero,
            external_solid_force_n: &solid_zero,
        },
        tetra_p2_steady_fsi::Options {
            fixed_point,
            fluid_mode: tetra_p2_steady_fsi::FluidMode::NavierStokes(nonlinear),
            maximum_total_sparse_work: u64::MAX,
        },
        init_mortar,
        || false,
    )
    .unwrap();
    assert!(
        nonlinear_init.fluid_diagnostics().nonlinear_defect_n
            <= nonlinear.absolute_defect_n
                + nonlinear.relative_defect * nonlinear_init.fluid_diagnostics().nonlinear_scale_n
    );
    let nonlinear_model = Model::new(
        nonlinear_init.fluid_mesh(),
        model.gauge_vertex(),
        model.options(),
        || false,
    )
    .unwrap()
    .with_traction_faces(&selected, || false)
    .unwrap();
    let nonlinear_fluid = nonlinear_init.fluid_state(&nonlinear_model).unwrap();
    assert!(
        nonlinear_fluid
            .velocity_m_s()
            .iter()
            .flatten()
            .any(|x| x.abs() > 1e-7)
    );
    let nonlinear_step = tetra_p2_fsi::trial_objective(
        &interface,
        None,
        &nonlinear_fluid,
        nonlinear_init.solid(),
        inputs.dt_s,
        tetra_p2_fsi::Inputs {
            fluid_mode: Mode::Nonlinear(nonlinear),
            other_fluid_increment_m: &delta,
            fluid_body_force_n_m3: &fluid_zero,
            port_pressure_pa: &face_pressure,
            old_port_pressure_pa: Some(&face_pressure),
            port_traction_offsets: None,
            old_external_solid_force_n: &solid_zero,
            new_external_solid_force_n: &solid_zero,
        },
        tetra_p2_fsi::ObjectiveTrialOptions {
            fsi: tetra_p2_fsi::Options {
                maximum_sparse_work: u64::MAX,
                ..options.fsi
            },
            mortar: mortar.fsi,
            step: objective_step,
            history_displacement_tolerance_m: 1e-12,
            history_velocity_tolerance_m_s: 1e-8,
            old_fluid_geometry_tolerance_m: 1e-12,
        },
        || false,
    )
    .unwrap();
    assert!(nonlinear_step.physical.diagnostics.old_force_residual_n < 1e-9);
    eprintln!(
        "objective nonlinear init_iterations={} solves={} defect_n={:.17e} startup_old_force_residual_n={:.17e}",
        nonlinear_init.iterations(),
        nonlinear_init.fluid_diagnostics().solves,
        nonlinear_init.fluid_diagnostics().nonlinear_defect_n,
        nonlinear_step.physical.diagnostics.old_force_residual_n
    );
    let budget = AdvanceBudget {
        maximum_steps: 10000,
        maximum_attempts: 20000,
    };
    let run_budget = coupled::RunBudget {
        maximum_steps: 2,
        maximum_fsi_evaluations: 32,
        maximum_network_evaluations: 32,
        maximum_network_steps: 20000,
        maximum_network_attempts: 40000,
        maximum_sparse_work: 32 * options.fsi.maximum_sparse_work,
        maximum_structural_cell_applications: 32 * options.fsi.maximum_structural_cell_applications,
        maximum_harmonic_cell_applications: 32 * options.fsi.maximum_harmonic_cell_applications,
        maximum_jacobian_subintervals: 32 * options.fsi.maximum_total_jacobian_subintervals,
        maximum_cumulative_volume_error_m3: 1e-18,
    };
    let start_volumes = circuit.volumes_m3().to_vec();
    let run = coupled::run_objective(
        old,
        &[inputs, inputs],
        &options,
        mortar,
        budget,
        run_budget,
        32 * per,
        || false,
    )
    .unwrap();
    assert_eq!(run.steps().len(), 2);
    assert!(
        run.steps()
            .iter()
            .all(|s| s.maximum_pressure_residual_pa <= options.coupling.pressure_tolerance_pa)
    );
    assert!(
        run.steps()
            .iter()
            .all(|s| s.cumulative_volume_change_m3.abs()
                <= run_budget.maximum_cumulative_volume_error_m3)
    );
    assert!(run.steps()[0].fsi.old_force_residual_n < 1e-9);
    assert_eq!(circuit.volumes_m3(), start_volumes);
    assert_eq!(init.solid().time_s(), 0.);
    assert_eq!(
        run.mortar_usage().admitted_work,
        per * run.usage().fsi_evaluations as u64
    );
    use coupled::checkpoint::{
        CheckpointLimits, ObjectiveRestoreTemplate, RestorePolicy, restore_objective_checkpoint,
    };
    let checkpoint_limits = CheckpointLimits {
        maximum_bytes: 32 * 1024 * 1024,
        maximum_json_bytes: 16 * 1024 * 1024,
    };
    let bytes = run
        .to_objective_checkpoint_bytes(&interface, checkpoint_limits, || false)
        .unwrap();
    let restored = restore_objective_checkpoint(
        &bytes,
        ObjectiveRestoreTemplate {
            interface: &interface,
            objective: mortar,
            fluid_reference_model: &model,
            body: &body,
            circulation: &circuit,
            options: &options,
            policy: RestorePolicy {
                limits: checkpoint_limits,
                maximum_budget: run_budget,
                maximum_mortar_work: 32 * per,
                structural_tolerance: hemo_mechanics::dynamics::checkpoint::RestoreTolerance {
                    absolute_force_n: 1e-9,
                    relative_force: 1e-9,
                },
                geometry_limits: Default::default(),
            },
        },
        || false,
    )
    .unwrap();
    assert_eq!(
        restored
            .to_objective_checkpoint_bytes(&interface, checkpoint_limits, || false)
            .unwrap(),
        bytes
    );
    assert_eq!(restored.usage(), run.usage());
    assert_eq!(restored.fsi().velocity_m_s(), run.fsi().velocity_m_s());
    assert_eq!(
        restored.fsi().solid().displacement_m(),
        run.fsi().solid().displacement_m()
    );
    assert_eq!(
        restored.circulation().volumes_m3(),
        run.circulation().volumes_m3()
    );
    assert!(matches!(
        coupled::continue_objective_run(
            &restored,
            &interface,
            &[inputs],
            &options,
            mortar,
            budget,
            || false
        ),
        Err(hemo_core::Error::ResourceLimit("FSI circulation run steps"))
    ));
    eprintln!(
        "init_iterations={} pressure_residual_pa={:.17e} steps={} evaluations={} cumulative_volume_m3={:.17e}",
        init.iterations(),
        run.steps()[0].maximum_pressure_residual_pa,
        run.steps().len(),
        run.usage().fsi_evaluations,
        run.steps()[1].cumulative_volume_change_m3
    );
}
