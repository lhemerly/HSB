#![cfg(feature = "p2-fsi-circulation")]
use hemo_core::Error;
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

mod common;
use hemo_coupling::{
    tetra_multiscale::{Limits, Port},
    tetra_p2_fsi,
    tetra_p2_fsi_circulation::{
        self as coupled, Inputs, ObjectiveCirculationOptions, ObjectiveOld, Options,
    },
};
use hemo_mechanics::{
    Material,
    dynamics::{DynamicBody, FixedDof},
};
use hemo_solver_1d::network::AdvanceBudget;
use hemo_solver_3d::tetra_p2::{Mode, Model, Options as FluidOptions};

#[test]
fn objective_circulation_pressure_probes_and_two_step_history_are_transactional() {
    let f0 = grid(3, false);
    let s0 = grid(2, true);
    let ff = faces(&f0);
    let sf = faces(&s0);
    let fixed: Vec<_> = s0
        .vertices_m()
        .iter()
        .enumerate()
        .filter(|(_, p)| (p.z - height(p.x, p.y) + 1.).abs() < 1e-12)
        .flat_map(|(vertex, _)| (0..3).map(move |axis| FixedDof { vertex, axis }))
        .collect();
    let scale = |m: TetrahedralMesh| {
        TetrahedralMesh::new(
            m.vertices_m()
                .iter()
                .map(|p| Point3::new(0.001 * p.x, 0.001 * p.y, 0.001 * p.z))
                .collect(),
            m.cells().to_vec(),
            Default::default(),
            || false,
        )
        .unwrap()
    };
    let fluid = scale(f0);
    let solid = scale(s0);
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
        options(1000, 2e-6),
        0.99,
        MortarOptions {
            maximum_work: 1_000_000,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    let mortar = ObjectiveMortar::new(
        base,
        ObjectiveOptions {
            minimum_reference_span_m: 1e-9,
            ..parameters()
        },
        || false,
    )
    .unwrap();
    let body = DynamicBody::new(
        &solid,
        Material {
            young_modulus_pa: 1e6,
            poisson_ratio: 0.3,
        },
        1060.,
        &fixed,
        Default::default(),
        || false,
    )
    .unwrap();
    let zs = vec![[0.; 3]; solid.vertices_m().len()];
    let old_solid = body.initial_state(&zs, &zs, &zs, || false).unwrap();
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
    let circuit = common::passive([0., 0.], 0.0001, false);
    let pressure = vec![0.; selected.len()];
    let old = ObjectiveOld {
        interface: &mortar,
        previous: None,
        fluid: &old_fluid,
        solid: &old_solid,
        circulation: &circuit,
        face_pressure_pa: &pressure,
    };
    let boundary = vec![[0.; 3]; fluid.vertices_m().len()];
    let inputs = Inputs {
        dt_s: 0.0001,
        fluid_mode: Mode::Stokes,
        other_fluid_increment_m: &boundary,
        fluid_body_force_n_m3: &zero,
        port_traction_offsets: None,
        old_external_solid_force_n: &zs,
        new_external_solid_force_n: &zs,
    };
    let opts = Options {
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
    let step = ObjectiveStepOptions {
        maximum_total_work: 5_000_000,
        ..step_options()
    };
    let per = tetra_p2_fsi::objective_mortar_work_bound(
        &mortar,
        opts.fsi.maximum_iterations,
        step.maximum_total_work,
    )
    .unwrap();
    let total = coupled::objective_mortar_work_bound(
        &mortar,
        opts.fsi.maximum_iterations,
        step.maximum_total_work,
        opts.maximum_fsi_evaluations,
    )
    .unwrap();
    let limits = ObjectiveCirculationOptions {
        fsi: tetra_p2_fsi::MortarFsiOptions {
            maximum_gap_m: 2e-6,
            minimum_opposition_cos: 0.99,
            absolute_interface_power_tolerance_w: 1e-14,
            relative_interface_power_tolerance: 1e-9,
            maximum_total_mortar_work: per,
        },
        step,
        history_displacement_tolerance_m: 1e-12,
        history_velocity_tolerance_m_s: 1e-8,
        old_fluid_geometry_tolerance_m: 1e-12,
        maximum_total_mortar_work: total,
    };
    let budget = AdvanceBudget {
        maximum_steps: 10000,
        maximum_attempts: 20000,
    };
    let original = circuit.checkpoint_state(|| false).unwrap();
    assert!(matches!(
        coupled::trial_objective(
            old,
            inputs,
            &opts,
            ObjectiveCirculationOptions {
                maximum_total_mortar_work: total - 1,
                ..limits
            },
            budget,
            || false
        ),
        Err(Error::ResourceLimit("FSI circulation mortar work"))
    ));
    assert!(matches!(
        coupled::trial_objective(
            old,
            inputs,
            &opts,
            ObjectiveCirculationOptions {
                fsi: tetra_p2_fsi::MortarFsiOptions {
                    maximum_total_mortar_work: per - 1,
                    ..limits.fsi
                },
                ..limits
            },
            budget,
            || false
        ),
        Err(Error::ResourceLimit("FSI circulation mortar work"))
    ));
    assert!(matches!(
        coupled::trial_objective(old, inputs, &opts, limits, budget, || true),
        Err(Error::Cancelled)
    ));
    let mut midpoint = opts.clone();
    midpoint.fsi.time_scheme = hemo_solver_3d::tetra_p2::TimeScheme::Midpoint;
    assert!(matches!(
        coupled::trial_objective(old, inputs, &midpoint, limits, budget, || false),
        Err(Error::Unsupported("objective FSI requires backward Euler"))
    ));
    let wrong = vec![1.; selected.len()];
    assert!(matches!(
        coupled::trial_objective(
            ObjectiveOld {
                face_pressure_pa: &wrong,
                ..old
            },
            inputs,
            &opts,
            limits,
            budget,
            || false
        ),
        Err(Error::InvalidInput(
            "FSI circulation prior pressure mismatch"
        ))
    ));
    let mut one_probe = opts.clone();
    one_probe.maximum_fsi_evaluations = 1;
    assert!(matches!(
        coupled::trial_objective(old, inputs, &one_probe, limits, budget, || false),
        Err(Error::ResourceLimit("FSI circulation evaluations"))
    ));
    assert_eq!(original, circuit.checkpoint_state(|| false).unwrap());
    assert_eq!(old_solid.time_s(), 0.);
    assert!(old_fluid.velocity_m_s().iter().flatten().all(|x| *x == 0.));
    let first = coupled::trial_objective(old, inputs, &opts, limits, budget, || false).unwrap();
    let mut pressure_events = Vec::new();
    let diagnosed = coupled::trial_objective_pressure_diagnostic(
        old,
        inputs,
        &opts,
        limits,
        budget,
        |event| {
            pressure_events.push((
                event.pressure_pa.to_vec(),
                event.error.cloned(),
                event.pressure_residual_pa,
                event.fsi_evaluations,
                event.network_evaluations,
            ));
            Ok(())
        },
        || false,
    )
    .unwrap();
    assert_eq!(pressure_events.len(), first.trial.fsi_evaluations);
    assert!(
        pressure_events
            .iter()
            .enumerate()
            .all(|(i, e)| e.1.is_none() && e.2.is_some() && e.3 == i + 1 && e.4 == i + 1)
    );
    assert_eq!(
        diagnosed.trial.fsi().velocity_m_s(),
        first.trial.fsi().velocity_m_s()
    );
    assert_eq!(
        diagnosed.interface.wall_velocity_m_s(),
        first.interface.wall_velocity_m_s()
    );
    let mut diagnostic_calls = 0;
    assert!(matches!(
        coupled::trial_objective_pressure_diagnostic(
            old,
            inputs,
            &opts,
            limits,
            budget,
            |_| {
                diagnostic_calls += 1;
                Err(Error::InvalidInput("pressure observer"))
            },
            || false
        ),
        Err(Error::InvalidInput("pressure observer"))
    ));
    assert_eq!(diagnostic_calls, 1);
    assert_eq!(original, circuit.checkpoint_state(|| false).unwrap());
    assert!(
        first.trial.fsi_evaluations > 1
            && first.trial.fsi_evaluations == first.trial.network_evaluations
    );
    assert!(
        first.trial.maximum_pressure_residual_pa <= opts.coupling.pressure_tolerance_pa
            && first.trial.total_volume_change_m3.abs() <= opts.coupling.volume_tolerance_m3
    );
    assert_eq!(original, circuit.checkpoint_state(|| false).unwrap());
    let other_base = CoplanarMortar::build_charted(
        &fluid,
        &solid,
        &[chart],
        options(1000, 2e-6),
        0.99,
        MortarOptions {
            maximum_work: 1_000_000,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    let other = ObjectiveMortar::new(
        other_base,
        ObjectiveOptions {
            minimum_reference_span_m: 1e-9,
            ..parameters()
        },
        || false,
    )
    .unwrap();
    assert!(matches!(
        coupled::trial_objective(
            ObjectiveOld {
                interface: &other,
                previous: Some(&first.interface),
                ..old
            },
            inputs,
            &opts,
            limits,
            budget,
            || false
        ),
        Err(Error::InvalidInput("objective step operator changed"))
    ));
    let next_model = first.trial.fsi().endpoint_model(|| false).unwrap();
    let next_fluid = first.trial.fsi().bind_fluid(&next_model).unwrap();
    let accepted_reactions = mortar
        .base()
        .condense_p2_reactions(
            &next_model,
            first.trial.fsi().stage_momentum_residual_n(),
            || false,
        )
        .unwrap();
    let accepted_load = first
        .interface
        .distribute_forces(&accepted_reactions.vertex_forces_n, || false)
        .unwrap();
    assert_eq!(accepted_load.values, first.trial.fsi().solid().force_n());
    for (&vertex, wall) in mortar
        .fluid_vertices()
        .iter()
        .zip(first.interface.wall_velocity_m_s())
    {
        for (a, b) in wall
            .iter()
            .zip(first.trial.fsi().endpoint_mesh_velocity_m_s()[vertex])
        {
            assert!((a - b).abs() < opts.fsi.absolute_interface_velocity_tolerance_m_s);
        }
    }
    let next_old = ObjectiveOld {
        interface: &mortar,
        previous: Some(&first.interface),
        fluid: &next_fluid,
        solid: first.trial.fsi().solid(),
        circulation: first.trial.circulation(),
        face_pressure_pa: first.trial.fsi().endpoint_port_pressure_pa(),
    };
    let next = coupled::trial_objective(next_old, inputs, &opts, limits, budget, || false).unwrap();
    assert!((next.trial.fsi().solid().time_s() - 0.0002).abs() < 1e-15);
    assert!(next.trial.total_volume_change_m3.abs() <= opts.coupling.volume_tolerance_m3);
    assert!(
        next.trial
            .fsi()
            .diagnostics
            .interface_power_residual_w
            .abs()
            <= 1e-14
    );
    let run_budget = coupled::RunBudget {
        maximum_steps: 4,
        maximum_fsi_evaluations: 64,
        maximum_network_evaluations: 64,
        maximum_network_steps: 100_000,
        maximum_network_attempts: 200_000,
        maximum_sparse_work: u64::MAX,
        maximum_structural_cell_applications: u64::MAX,
        maximum_harmonic_cell_applications: u64::MAX,
        maximum_jacobian_subintervals: u64::MAX,
        maximum_cumulative_volume_error_m3: 1e-18,
    };
    assert!(matches!(
        coupled::run_objective(
            old,
            &[inputs, inputs],
            &opts,
            limits,
            budget,
            coupled::RunBudget {
                maximum_steps: 1,
                ..run_budget
            },
            total * 8,
            || false
        ),
        Err(Error::ResourceLimit("FSI circulation run steps"))
    ));
    assert!(matches!(
        coupled::run_objective(
            old,
            &[inputs],
            &opts,
            limits,
            budget,
            run_budget,
            per - 1,
            || false
        ),
        Err(Error::ResourceLimit("FSI circulation run budget"))
    ));
    let run = coupled::run_objective(
        old,
        &[inputs, inputs],
        &opts,
        limits,
        budget,
        run_budget,
        total * 8,
        || false,
    )
    .unwrap();
    let (observed_run, observations) = coupled::run_objective_observed(
        old,
        &[inputs, inputs],
        &opts,
        limits,
        budget,
        run_budget,
        total * 8,
        |fsi, circuit, history, record| {
            assert!(history.belongs_to(&mortar));
            assert_eq!(fsi.solid().time_s(), record.time_s);
            assert_eq!(circuit.time_seconds(), record.time_s);
            Ok((
                record.time_s,
                fsi.velocity_m_s().to_vec(),
                history.wall_velocity_m_s().to_vec(),
            ))
        },
        || false,
    )
    .unwrap();
    assert_eq!(observations.len(), 2);
    assert_eq!(observations[0].0, first.trial.fsi().solid().time_s());
    assert_eq!(observations[0].1, first.trial.fsi().velocity_m_s());
    assert_eq!(observations[1].1, next.trial.fsi().velocity_m_s());
    assert_eq!(observations[1].2, next.interface.wall_velocity_m_s());
    assert_eq!(run.usage(), observed_run.usage());
    assert_eq!(run.fsi().velocity_m_s(), observed_run.fsi().velocity_m_s());
    let calls = std::cell::Cell::new(0);
    assert!(matches!(
        coupled::run_objective_observed(
            old,
            &[inputs, inputs],
            &opts,
            limits,
            budget,
            run_budget,
            total * 8,
            |_, _, _, _| {
                calls.set(calls.get() + 1);
                if calls.get() == 2 {
                    Err::<(), _>(Error::InvalidInput("objective observation"))
                } else {
                    Ok(())
                }
            },
            || false
        ),
        Err(Error::InvalidInput("objective observation"))
    ));
    assert_eq!(calls.get(), 2);
    assert_eq!(original, circuit.checkpoint_state(|| false).unwrap());
    let stop = std::cell::Cell::new(false);
    assert!(matches!(
        coupled::run_objective_observed(
            old,
            &[inputs, inputs],
            &opts,
            limits,
            budget,
            run_budget,
            total * 8,
            |_, _, _, _| {
                stop.set(true);
                Ok(())
            },
            || stop.get()
        ),
        Err(Error::Cancelled)
    ));
    assert!(stop.get());
    assert_eq!(original, circuit.checkpoint_state(|| false).unwrap());
    assert_eq!(run.steps().len(), 2);
    assert_eq!(
        run.usage().fsi_evaluations,
        first.trial.fsi_evaluations + next.trial.fsi_evaluations
    );
    assert_eq!(
        run.mortar_usage().admitted_work,
        per * run.usage().fsi_evaluations as u64
    );
    assert_eq!(run.fsi().velocity_m_s(), next.trial.fsi().velocity_m_s());
    assert_eq!(
        run.fsi().solid().displacement_m(),
        next.trial.fsi().solid().displacement_m()
    );
    assert_eq!(
        run.circulation().checkpoint_state(|| false).unwrap(),
        next.trial.circulation().checkpoint_state(|| false).unwrap()
    );
    assert!(run.interface().belongs_to(&mortar));
    assert_eq!(
        run.interface().wall_velocity_m_s(),
        next.interface.wall_velocity_m_s()
    );
    assert_eq!(
        run.interface().structural_displacement_m(),
        next.interface.structural_displacement_m()
    );
    assert_eq!(
        run.interface().structural_velocity_m_s(),
        next.interface.structural_velocity_m_s()
    );
    let split = coupled::run_objective(
        old,
        &[inputs],
        &opts,
        limits,
        budget,
        run_budget,
        total * 8,
        || false,
    )
    .unwrap();
    use coupled::checkpoint::{
        CheckpointLimits, ObjectiveRestoreTemplate, RestorePolicy, restore_objective_checkpoint,
    };
    let cap = CheckpointLimits {
        maximum_bytes: 32 * 1024 * 1024,
        maximum_json_bytes: 16 * 1024 * 1024,
    };
    let policy = RestorePolicy {
        limits: cap,
        maximum_budget: run_budget,
        maximum_mortar_work: total * 8,
        structural_tolerance: hemo_mechanics::dynamics::checkpoint::RestoreTolerance {
            absolute_force_n: 1e-9,
            relative_force: 1e-9,
        },
        geometry_limits: Default::default(),
    };
    let template = |interface, objective| ObjectiveRestoreTemplate {
        interface,
        fluid_reference_model: &model,
        body: &body,
        circulation: &circuit,
        options: &opts,
        objective,
        policy,
    };
    let split_bytes = split
        .to_objective_checkpoint_bytes(&mortar, cap, || false)
        .unwrap();
    let restored =
        restore_objective_checkpoint(&split_bytes, template(&other, limits), || false).unwrap();
    assert_eq!(
        restored.interface().wall_velocity_m_s(),
        split.interface().wall_velocity_m_s()
    );
    assert_eq!(
        restored.interface().structural_displacement_m(),
        split.interface().structural_displacement_m()
    );
    assert_eq!(
        restored.interface().structural_velocity_m_s(),
        split.interface().structural_velocity_m_s()
    );
    assert_eq!(
        split_bytes,
        restored
            .to_objective_checkpoint_bytes(&other, cap, || false)
            .unwrap()
    );
    assert_eq!(restored.usage(), split.usage());
    assert_eq!(restored.mortar_usage(), split.mortar_usage());
    assert!(matches!(
        restore_objective_checkpoint(&split_bytes, template(&other, limits), || true),
        Err(Error::Cancelled)
    ));
    let mut corrupted = split_bytes.clone();
    corrupted[64] ^= 1;
    assert!(matches!(
        restore_objective_checkpoint(&corrupted, template(&other, limits), || false),
        Err(Error::InvalidInput("objective checkpoint checksum"))
    ));
    // Recompute the outer checksum after changing the stored step time; the
    // restored run must reject inconsistent history even with a valid digest.
    use sha2::{Digest, Sha256};
    let history_len = u64::from_le_bytes(split_bytes[48..56].try_into().unwrap()) as usize;
    let inner_offset = 64 + history_len;
    let inner_end = split_bytes.len() - 32;
    let mut history: serde_json::Value =
        serde_json::from_slice(&split_bytes[64..inner_offset]).unwrap();
    history["dt_s"] = serde_json::json!(0.0002);
    let history = serde_json::to_vec(&history).unwrap();
    let mut forged = split_bytes[..48].to_vec();
    forged.extend_from_slice(&(history.len() as u64).to_le_bytes());
    forged.extend_from_slice(&((inner_end - inner_offset) as u64).to_le_bytes());
    forged.extend_from_slice(&history);
    forged.extend_from_slice(&split_bytes[inner_offset..inner_end]);
    forged.extend_from_slice(&Sha256::digest(&forged));
    assert!(matches!(
        restore_objective_checkpoint(&forged, template(&other, limits), || false),
        Err(Error::InvalidInput("objective checkpoint step time"))
    ));
    let mut altered_limits = limits;
    altered_limits.step.maximum_correction_gain *= 0.5;
    assert!(matches!(
        restore_objective_checkpoint(&split_bytes, template(&other, altered_limits), || false),
        Err(Error::InvalidInput("objective checkpoint step options"))
    ));
    assert!(matches!(
        split.to_objective_checkpoint_bytes(&other, cap, || false),
        Err(Error::InvalidInput("objective checkpoint operator"))
    ));
    let restarted = coupled::continue_objective_run(
        &restored,
        &other,
        &[inputs],
        &opts,
        limits,
        budget,
        || false,
    )
    .unwrap();
    assert_eq!(run.fsi().velocity_m_s(), restarted.fsi().velocity_m_s());
    assert_eq!(
        run.interface().wall_velocity_m_s(),
        restarted.interface().wall_velocity_m_s()
    );
    assert_eq!(
        run.circulation().checkpoint_state(|| false).unwrap(),
        restarted.circulation().checkpoint_state(|| false).unwrap()
    );
    assert_eq!(run.usage(), restarted.usage());
    assert_eq!(
        run.to_objective_checkpoint_bytes(&mortar, cap, || false)
            .unwrap(),
        restarted
            .to_objective_checkpoint_bytes(&other, cap, || false)
            .unwrap()
    );
    if let Ok(role) = std::env::var("HEART_OBJECTIVE_CHECKPOINT_ROLE") {
        let dir =
            std::path::PathBuf::from(std::env::var_os("HEART_OBJECTIVE_CHECKPOINT_DIR").unwrap());
        if role == "writer" {
            std::fs::write(dir.join("split.bin"), &split_bytes).unwrap();
            let charged = match coupled::attempt_continue_objective(
                split,
                &mortar,
                inputs,
                &one_probe,
                limits,
                budget,
                || false,
            ) {
                coupled::ObjectiveContinuationAttempt::Rejected {
                    run,
                    reservation_charged: true,
                    ..
                } => run,
                _ => panic!("writer must charge a rejected probe"),
            };
            std::fs::write(
                dir.join("charged.bin"),
                charged
                    .to_objective_checkpoint_bytes(&mortar, cap, || false)
                    .unwrap(),
            )
            .unwrap();
            let resumed_charged = coupled::continue_objective_run(
                &charged,
                &mortar,
                &[inputs],
                &opts,
                limits,
                budget,
                || false,
            )
            .unwrap();
            std::fs::write(
                dir.join("charged-uninterrupted.bin"),
                resumed_charged
                    .to_objective_checkpoint_bytes(&mortar, cap, || false)
                    .unwrap(),
            )
            .unwrap();
            std::fs::write(
                dir.join("uninterrupted.bin"),
                run.to_objective_checkpoint_bytes(&mortar, cap, || false)
                    .unwrap(),
            )
            .unwrap();
        } else if role == "reader" {
            let charged_bytes = std::fs::read(dir.join("charged.bin")).unwrap();
            let charged =
                restore_objective_checkpoint(&charged_bytes, template(&other, limits), || false)
                    .unwrap();
            assert_eq!(charged.retry_reservations().fsi_evaluations, 1);
            assert_eq!(charged.mortar_usage().retry_reserved_work, per);
            let charged_resumed = coupled::continue_objective_run(
                &charged,
                &other,
                &[inputs],
                &opts,
                limits,
                budget,
                || false,
            )
            .unwrap();
            std::fs::write(
                dir.join("charged-resumed.bin"),
                charged_resumed
                    .to_objective_checkpoint_bytes(&other, cap, || false)
                    .unwrap(),
            )
            .unwrap();
            let saved = std::fs::read(dir.join("split.bin")).unwrap();
            let restored =
                restore_objective_checkpoint(&saved, template(&other, limits), || false).unwrap();
            let resumed = coupled::continue_objective_run(
                &restored,
                &other,
                &[inputs],
                &opts,
                limits,
                budget,
                || false,
            )
            .unwrap();
            std::fs::write(
                dir.join("resumed.bin"),
                resumed
                    .to_objective_checkpoint_bytes(&other, cap, || false)
                    .unwrap(),
            )
            .unwrap();
        } else {
            panic!("unknown objective checkpoint role");
        }
        return;
    }
    assert!(matches!(
        coupled::continue_objective_run(&split, &other, &[inputs], &opts, limits, budget, || false),
        Err(Error::InvalidInput(
            "FSI circulation continuation definition"
        ))
    ));
    let mut wrong_profile = opts.clone();
    wrong_profile.source_profile = coupled::SourceProfile::Constant;
    assert!(matches!(
        coupled::continue_objective_run(
            &split,
            &mortar,
            &[inputs],
            &wrong_profile,
            limits,
            budget,
            || false
        ),
        Err(Error::InvalidInput(
            "FSI circulation continuation definition"
        ))
    ));
    let (observed_continued, continuation_observations) = coupled::continue_objective_run_observed(
        &split,
        &mortar,
        &[inputs],
        &opts,
        limits,
        budget,
        |fsi, _, history, record| {
            Ok((
                record.time_s,
                fsi.velocity_m_s().to_vec(),
                history.wall_velocity_m_s().to_vec(),
            ))
        },
        || false,
    )
    .unwrap();
    assert_eq!(continuation_observations.len(), 1);
    assert_eq!(
        continuation_observations[0].1,
        next.trial.fsi().velocity_m_s()
    );
    assert_eq!(
        continuation_observations[0].2,
        next.interface.wall_velocity_m_s()
    );
    assert_eq!(observed_continued.usage(), run.usage());
    let continued =
        coupled::continue_objective_run(&split, &mortar, &[inputs], &opts, limits, budget, || {
            false
        })
        .unwrap();
    assert_eq!(run.fsi().velocity_m_s(), continued.fsi().velocity_m_s());
    assert_eq!(
        run.fsi().solid().displacement_m(),
        continued.fsi().solid().displacement_m()
    );
    assert_eq!(
        run.circulation().checkpoint_state(|| false).unwrap(),
        continued.circulation().checkpoint_state(|| false).unwrap()
    );
    assert_eq!(run.usage(), continued.usage());
    let success = match coupled::attempt_continue_objective(
        coupled::run_objective(
            old,
            &[inputs],
            &opts,
            limits,
            budget,
            run_budget,
            total * 8,
            || false,
        )
        .unwrap(),
        &mortar,
        inputs,
        &opts,
        limits,
        budget,
        || false,
    ) {
        coupled::ObjectiveContinuationAttempt::Advanced(run) => run,
        _ => panic!("successful attempt should advance"),
    };
    assert_eq!(run.fsi().velocity_m_s(), success.fsi().velocity_m_s());
    assert_eq!(
        run.interface().wall_velocity_m_s(),
        success.interface().wall_velocity_m_s()
    );
    assert_eq!(run.usage(), success.usage());
    let old_bytes = split.circulation().checkpoint_state(|| false).unwrap();
    let old_velocity = split.fsi().velocity_m_s().to_vec();
    let mut oversized = opts.clone();
    oversized.maximum_fsi_evaluations = 64;
    let split = match coupled::attempt_continue_objective(
        split,
        &mortar,
        inputs,
        &oversized,
        limits,
        budget,
        || false,
    ) {
        coupled::ObjectiveContinuationAttempt::Rejected {
            run,
            error: Error::ResourceLimit("FSI circulation retry budget"),
            reservation_charged: false,
        } => run,
        _ => panic!("insufficient retry budget must preserve uncharged run"),
    };
    let split = match coupled::attempt_continue_objective(
        split,
        &mortar,
        inputs,
        &opts,
        limits,
        budget,
        || true,
    ) {
        coupled::ObjectiveContinuationAttempt::Rejected {
            run,
            error: Error::Cancelled,
            reservation_charged: false,
        } => run,
        _ => panic!("cancelled preflight must preserve uncharged run"),
    };
    assert_eq!(split.retry_reservations(), coupled::RunUsage::default());
    let successful_attempt = coupled::run_objective(
        old,
        &[inputs],
        &opts,
        limits,
        budget,
        run_budget,
        total * 8,
        || false,
    )
    .unwrap();
    match coupled::attempt_continue_objective_observed(
        successful_attempt,
        &mortar,
        inputs,
        &opts,
        limits,
        budget,
        |fsi, _, history, record| {
            Ok((
                record.time_s,
                fsi.velocity_m_s().to_vec(),
                history.wall_velocity_m_s().to_vec(),
            ))
        },
        || false,
    ) {
        coupled::ObjectiveContinuationObserved::Advanced {
            run: advanced,
            observations,
        } => {
            assert_eq!(observations.len(), 1);
            assert_eq!(observations[0].1, next.trial.fsi().velocity_m_s());
            assert_eq!(observations[0].2, next.interface.wall_velocity_m_s());
            assert_eq!(advanced.usage(), run.usage());
            assert_eq!(advanced.retry_reservations(), coupled::RunUsage::default());
        }
        _ => panic!("successful observed continuation should advance"),
    }
    let observer_attempt = coupled::run_objective(
        old,
        &[inputs],
        &opts,
        limits,
        budget,
        run_budget,
        total * 8,
        || false,
    )
    .unwrap();
    let before = observer_attempt
        .circulation()
        .checkpoint_state(|| false)
        .unwrap();
    let observer_attempt = match coupled::attempt_continue_objective_observed(
        observer_attempt,
        &mortar,
        inputs,
        &opts,
        limits,
        budget,
        |_, _, _, _| Err::<(), _>(Error::InvalidInput("objective observation")),
        || false,
    ) {
        coupled::ObjectiveContinuationObserved::Rejected {
            run,
            error: Error::InvalidInput("objective observation"),
            reservation_charged: true,
        } => run,
        _ => panic!("observer rejection must retain state and charge reservation"),
    };
    assert_eq!(
        before,
        observer_attempt
            .circulation()
            .checkpoint_state(|| false)
            .unwrap()
    );
    assert_eq!(
        observer_attempt.retry_reservations().fsi_evaluations,
        opts.maximum_fsi_evaluations
    );
    assert_eq!(observer_attempt.mortar_usage().retry_reserved_work, total);
    let uncalled = std::cell::Cell::new(false);
    match coupled::attempt_continue_objective_observed(
        observer_attempt,
        &mortar,
        inputs,
        &opts,
        limits,
        budget,
        |_, _, _, _| {
            uncalled.set(true);
            Ok(())
        },
        || true,
    ) {
        coupled::ObjectiveContinuationObserved::Rejected {
            error: Error::Cancelled,
            reservation_charged: false,
            ..
        } => {}
        _ => panic!("cancelled preflight must not observe"),
    }
    assert!(!uncalled.get());
    let rejected = match coupled::attempt_continue_objective(
        split,
        &mortar,
        inputs,
        &one_probe,
        limits,
        budget,
        || false,
    ) {
        coupled::ObjectiveContinuationAttempt::Rejected {
            run,
            error: Error::ResourceLimit("FSI circulation evaluations"),
            reservation_charged: true,
        } => run,
        _ => panic!("failed probe must return charged run"),
    };
    assert_eq!(rejected.retry_reservations().fsi_evaluations, 1);
    assert_eq!(rejected.mortar_usage().retry_reserved_work, per);
    assert_eq!(
        old_bytes,
        rejected.circulation().checkpoint_state(|| false).unwrap()
    );
    assert_eq!(old_velocity, rejected.fsi().velocity_m_s());
    let rejected_bytes = rejected
        .to_objective_checkpoint_bytes(&mortar, cap, || false)
        .unwrap();
    let restored_rejected =
        restore_objective_checkpoint(&rejected_bytes, template(&other, limits), || false).unwrap();
    assert_eq!(
        rejected.retry_reservations(),
        restored_rejected.retry_reservations()
    );
    assert_eq!(rejected.mortar_usage(), restored_rejected.mortar_usage());
    assert_eq!(
        rejected_bytes,
        restored_rejected
            .to_objective_checkpoint_bytes(&other, cap, || false)
            .unwrap()
    );
    let resumed_retry = coupled::continue_objective_run(
        &restored_rejected,
        &other,
        &[inputs],
        &opts,
        limits,
        budget,
        || false,
    )
    .unwrap();
    assert_eq!(run.fsi().velocity_m_s(), resumed_retry.fsi().velocity_m_s());
    assert_eq!(
        restored_rejected.retry_reservations(),
        resumed_retry.retry_reservations()
    );
    let retried = coupled::continue_objective_run(
        &rejected,
        &mortar,
        &[inputs],
        &opts,
        limits,
        budget,
        || false,
    )
    .unwrap();
    assert_eq!(run.fsi().velocity_m_s(), retried.fsi().velocity_m_s());
    assert_eq!(rejected.retry_reservations(), retried.retry_reservations());
    assert_eq!(original, circuit.checkpoint_state(|| false).unwrap());

    let repeat = coupled::trial_objective(old, inputs, &opts, limits, budget, || false).unwrap();
    assert_eq!(
        first.trial.fsi().velocity_m_s(),
        repeat.trial.fsi().velocity_m_s()
    );
    assert_eq!(
        first.trial.fsi().solid().displacement_m(),
        repeat.trial.fsi().solid().displacement_m()
    );
    assert_eq!(
        first
            .trial
            .circulation()
            .checkpoint_state(|| false)
            .unwrap(),
        repeat
            .trial
            .circulation()
            .checkpoint_state(|| false)
            .unwrap()
    );
    let (replayed_fsi, replayed_circuit, replayed_interface) = repeat.commit();
    assert_eq!(
        first.trial.fsi().velocity_m_s(),
        replayed_fsi.velocity_m_s()
    );
    assert_eq!(
        first.trial.circulation().volumes_m3(),
        replayed_circuit.volumes_m3()
    );
    assert!(replayed_interface.belongs_to(&mortar));
    let mut constant = opts.clone();
    constant.source_profile = coupled::SourceProfile::Constant;
    let constant_trial =
        coupled::trial_objective(old, inputs, &constant, limits, budget, || false).unwrap();
    assert_eq!(
        constant_trial.trial.port_source_start_m3_s,
        constant_trial.trial.port_source_end_m3_s
    );
    assert!(
        constant_trial.trial.total_volume_change_m3.abs() <= constant.coupling.volume_tolerance_m3
    );
    assert_eq!(original, circuit.checkpoint_state(|| false).unwrap());
    if let Ok(dir) = std::env::var("HEART_OBJECTIVE_CIRC_DIR") {
        use std::io::Write;
        let write = |name: &str, bytes: &[u8]| {
            let path = std::path::Path::new(&dir).join(name);
            let mut file = std::fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(path)
                .unwrap();
            file.write_all(bytes).unwrap();
        };
        let last_model = next.trial.fsi().endpoint_model(|| false).unwrap();
        let last_fluid = next.trial.fsi().bind_fluid(&last_model).unwrap();
        for (name, bytes) in [
            (
                "fluid0-layout.bin",
                model.checkpoint_layout(|| false).unwrap(),
            ),
            (
                "fluid0-state.bin",
                old_fluid.checkpoint_state(|| false).unwrap(),
            ),
            (
                "fluid1-layout.bin",
                next_model.checkpoint_layout(|| false).unwrap(),
            ),
            (
                "fluid1-state.bin",
                next_fluid.checkpoint_state(|| false).unwrap(),
            ),
            (
                "fluid2-layout.bin",
                last_model.checkpoint_layout(|| false).unwrap(),
            ),
            (
                "fluid2-state.bin",
                last_fluid.checkpoint_state(|| false).unwrap(),
            ),
            (
                "solid-layout.bin",
                body.checkpoint_layout(|| false).unwrap(),
            ),
            (
                "solid0-state.bin",
                old_solid.checkpoint_state(|| false).unwrap(),
            ),
            (
                "solid1-state.bin",
                first
                    .trial
                    .fsi()
                    .solid()
                    .checkpoint_state(|| false)
                    .unwrap(),
            ),
            (
                "solid2-state.bin",
                next.trial.fsi().solid().checkpoint_state(|| false).unwrap(),
            ),
            (
                "circuit-layout.bin",
                circuit.checkpoint_layout(|| false).unwrap(),
            ),
            (
                "circuit0-state.bin",
                circuit.checkpoint_state(|| false).unwrap(),
            ),
            (
                "circuit1-state.bin",
                first
                    .trial
                    .circulation()
                    .checkpoint_state(|| false)
                    .unwrap(),
            ),
            (
                "circuit2-state.bin",
                next.trial.circulation().checkpoint_state(|| false).unwrap(),
            ),
        ] {
            write(name, &bytes);
        }
        let mesh_faces = |m: &TetrahedralMesh| {
            m.boundary_faces()
                .iter()
                .map(|f| {
                    serde_json::json!({
                        "vertices":f.vertices(),"normal":f.outward_normal(),"area":f.area_m2(),
                    })
                })
                .collect::<Vec<_>>()
        };
        let face_nodes = |m: &Model<'_>| {
            m.traction_faces()
                .iter()
                .map(|&i| (i, m.boundary_face_velocity_nodes(i).unwrap()))
                .collect::<Vec<_>>()
        };
        let row = |trial: &coupled::Trial<'_, '_>, old_model: &Model<'_>, new_model: &Model<'_>| {
            serde_json::json!({
                "pressure_pa":trial.port_pressures_pa,"port_volume_m3":trial.port_relative_volumes_m3,
                "source_start_m3_s":trial.port_source_start_m3_s,"source_end_m3_s":trial.port_source_end_m3_s,
                "pressure_residual_pa":trial.maximum_pressure_residual_pa,"source_residual_m3":trial.circuit_source_residual_m3,
                "total_change_m3":trial.total_volume_change_m3,"fsi_evaluations":trial.fsi_evaluations,
                "network_evaluations":trial.network_evaluations,"network_steps":trial.network_steps,"network_attempts":trial.network_attempts,
                "exchanges":trial.fsi().boundary_exchange(),"initial_mesh_velocity":trial.fsi().initial_mesh_velocity_m_s(),
                "endpoint_mesh_velocity":trial.fsi().endpoint_mesh_velocity_m_s(),"old_faces":mesh_faces(old_model.mesh()),
                "new_faces":mesh_faces(new_model.mesh()),"old_face_nodes":face_nodes(old_model),"new_face_nodes":face_nodes(new_model),
            })
        };
        let trace = serde_json::json!({"dt_s":inputs.dt_s,"groups":groups,
            "first":row(&first.trial,&model,&next_model),"next":row(&next.trial,&next_model,&last_model),
            "per_probe_work":per,"max_probe_work":total});
        let bytes = serde_json::to_vec_pretty(&trace).unwrap();
        write("trace.json", &bytes);
    }
    println!(
        "objective_circulation first_probes={} next_probes={} first_pressure_residual_pa={} next_pressure_residual_pa={} first_volume_error_m3={} next_volume_error_m3={} per_probe_work={} max_work={}",
        first.trial.fsi_evaluations,
        next.trial.fsi_evaluations,
        first.trial.maximum_pressure_residual_pa,
        next.trial.maximum_pressure_residual_pa,
        first.trial.total_volume_change_m3,
        next.trial.total_volume_change_m3,
        per,
        total
    );
}

#[test]
fn objective_midpoint_circulation_matches_pressure_and_retains_history() {
    let f0 = grid(3, false);
    let s0 = grid(2, true);
    let ff = faces(&f0);
    let sf = faces(&s0);
    let fixed: Vec<_> = s0
        .vertices_m()
        .iter()
        .enumerate()
        .filter(|(_, p)| (p.z - height(p.x, p.y) + 1.).abs() < 1e-12)
        .flat_map(|(vertex, _)| (0..3).map(move |axis| FixedDof { vertex, axis }))
        .collect();
    let scale = |m: TetrahedralMesh| {
        TetrahedralMesh::new(
            m.vertices_m()
                .iter()
                .map(|p| Point3::new(0.001 * p.x, 0.001 * p.y, 0.001 * p.z))
                .collect(),
            m.cells().to_vec(),
            Default::default(),
            || false,
        )
        .unwrap()
    };
    let fluid = scale(f0);
    let solid = scale(s0);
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
        options(1000, 2e-6),
        0.99,
        MortarOptions {
            maximum_work: 1_000_000,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    let mortar = ObjectiveMortar::new(
        base,
        ObjectiveOptions {
            minimum_reference_span_m: 1e-9,
            ..parameters()
        },
        || false,
    )
    .unwrap();
    let body = DynamicBody::new(
        &solid,
        Material {
            young_modulus_pa: 1e6,
            poisson_ratio: 0.3,
        },
        1060.,
        &fixed,
        Default::default(),
        || false,
    )
    .unwrap();
    let zs = vec![[0.; 3]; solid.vertices_m().len()];
    let old_solid = body.initial_state(&zs, &zs, &zs, || false).unwrap();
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
    let circuit = common::passive([0., 0.], 0.0001, false);
    let pressure = vec![0.; selected.len()];
    let old = coupled::ObjectiveMidpointOld {
        interface: &mortar,
        previous: None,
        fluid: &old_fluid,
        solid: &old_solid,
        circulation: &circuit,
        face_pressure_pa: &pressure,
    };
    let boundary = vec![[0.; 3]; fluid.vertices_m().len()];
    let inputs = Inputs {
        dt_s: 0.0001,
        fluid_mode: Mode::Stokes,
        other_fluid_increment_m: &boundary,
        fluid_body_force_n_m3: &zero,
        port_traction_offsets: None,
        old_external_solid_force_n: &zs,
        new_external_solid_force_n: &zs,
    };
    let opts = Options {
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
            time_scheme: hemo_solver_3d::tetra_p2::TimeScheme::Midpoint,
            maximum_iterations: 25,
            absolute_displacement_tolerance_m: 1e-14,
            absolute_interface_velocity_tolerance_m_s: 1e-9,
            ..Default::default()
        },
        maximum_fsi_evaluations: 16,
        ..Default::default()
    };
    use hemo_coupling::surface_overlap::{
        ObjectiveMidpointForceLimits, ObjectiveMidpointOptions, ObjectiveSecantOptions,
    };
    let step = ObjectiveMidpointOptions {
        secant: ObjectiveSecantOptions {
            quadrature_panels: 4,
            absolute_displacement_tolerance_m: 1e-14,
            relative_displacement_tolerance: 1e-11,
            maximum_path_intervals: 128,
            maximum_total_work: 40_000_000,
        },
        absolute_stage_velocity_tolerance_m_s: 1e-10,
        relative_stage_velocity_tolerance: 0.,
        absolute_endpoint_velocity_tolerance_m_s: 1e-7,
        relative_endpoint_velocity_tolerance: 0.,
        maximum_total_work: 100_000_000,
    };
    let force = ObjectiveMidpointForceLimits {
        absolute_power_tolerance_w: 1e-14,
        relative_power_tolerance: 0.,
        absolute_resultant_tolerance_n: 1e-12,
        relative_resultant_tolerance: 0.,
        absolute_moment_tolerance_nm: 1e-10,
        relative_moment_tolerance: 0.,
        maximum_total_work: 50_000_000,
    };
    let per = tetra_p2_fsi::objective_midpoint_mortar_work_bound(
        &mortar,
        opts.fsi.maximum_iterations,
        step,
        force,
    )
    .unwrap();
    let total = coupled::objective_midpoint_mortar_work_bound(
        &mortar,
        opts.fsi.maximum_iterations,
        step,
        force,
        opts.maximum_fsi_evaluations,
    )
    .unwrap();
    assert_eq!(total, per * opts.maximum_fsi_evaluations as u64);
    let limits = coupled::ObjectiveMidpointCirculationOptions {
        fsi: tetra_p2_fsi::MortarFsiOptions {
            maximum_gap_m: 2e-6,
            minimum_opposition_cos: 0.99,
            absolute_interface_power_tolerance_w: 1e-14,
            relative_interface_power_tolerance: 1e-9,
            maximum_total_mortar_work: per,
        },
        step,
        force,
        history_displacement_tolerance_m: 1e-12,
        history_velocity_tolerance_m_s: 1e-8,
        old_fluid_geometry_tolerance_m: 1e-12,
        maximum_total_mortar_work: total,
    };
    let budget = AdvanceBudget {
        maximum_steps: 10000,
        maximum_attempts: 20000,
    };
    let original = circuit.checkpoint_state(|| false).unwrap();
    let low = coupled::ObjectiveMidpointCirculationOptions {
        maximum_total_mortar_work: total - 1,
        ..limits
    };
    assert!(matches!(
        coupled::trial_objective_midpoint(old, inputs, &opts, &low, budget, || false),
        Err(Error::ResourceLimit("FSI circulation mortar work"))
    ));
    assert!(matches!(
        coupled::trial_objective_midpoint(old, inputs, &opts, &limits, budget, || true),
        Err(Error::Cancelled)
    ));
    let mut wrong_scheme = opts.clone();
    wrong_scheme.fsi.time_scheme = hemo_solver_3d::tetra_p2::TimeScheme::BackwardEuler;
    assert!(matches!(
        coupled::trial_objective_midpoint(old, inputs, &wrong_scheme, &limits, budget, || false),
        Err(Error::Unsupported(
            "objective midpoint FSI requires midpoint"
        ))
    ));
    let mut one_probe = opts.clone();
    one_probe.maximum_fsi_evaluations = 1;
    assert!(matches!(
        coupled::trial_objective_midpoint(old, inputs, &one_probe, &limits, budget, || false),
        Err(Error::ResourceLimit("FSI circulation evaluations"))
    ));
    assert_eq!(original, circuit.checkpoint_state(|| false).unwrap());
    let first =
        coupled::trial_objective_midpoint(old, inputs, &opts, &limits, budget, || false).unwrap();
    assert!(first.trial.fsi_evaluations > 1);
    assert!(first.trial.maximum_pressure_residual_pa <= opts.coupling.pressure_tolerance_pa);
    assert!(first.trial.total_volume_change_m3.abs() <= opts.coupling.volume_tolerance_m3);
    assert_eq!(original, circuit.checkpoint_state(|| false).unwrap());
    let model1 = first.trial.fsi().endpoint_model(|| false).unwrap();
    let fluid1 = first.trial.fsi().bind_fluid(&model1).unwrap();
    let next_old = coupled::ObjectiveMidpointOld {
        interface: &mortar,
        previous: Some(&first.history),
        fluid: &fluid1,
        solid: first.trial.fsi().solid(),
        circulation: first.trial.circulation(),
        face_pressure_pa: first.trial.fsi().endpoint_port_pressure_pa(),
    };
    let next =
        coupled::trial_objective_midpoint(next_old, inputs, &opts, &limits, budget, || false)
            .unwrap();
    assert!((next.trial.fsi().solid().time_s() - 0.0002).abs() < 1e-15);
    assert!(next.trial.maximum_pressure_residual_pa <= opts.coupling.pressure_tolerance_pa);
    assert!(next.trial.total_volume_change_m3.abs() <= opts.coupling.volume_tolerance_m3);
    assert!(
        next.trial
            .fsi()
            .diagnostics
            .interface_power_residual_w
            .abs()
            <= 1e-14
    );
    for ((wall, prior), mid) in next
        .history
        .step()
        .wall_endpoint_velocity_m_s()
        .iter()
        .zip(first.history.step().wall_endpoint_velocity_m_s())
        .zip(next.history.step().wall_stage_velocity_m_s())
    {
        for k in 0..3 {
            assert!((wall[k] + prior[k] - 2. * mid[k]).abs() < 1e-12);
        }
    }
    let model2 = next.trial.fsi().endpoint_model(|| false).unwrap();
    let condensed = mortar
        .base()
        .condense_p2_reactions(
            &model2,
            next.trial.fsi().stage_momentum_residual_n(),
            || false,
        )
        .unwrap();
    let force = next
        .history
        .step()
        .secant()
        .distribute_forces(&condensed.vertex_forces_n, || false)
        .unwrap();
    for ((end, stage), prior) in next
        .history
        .endpoint_structural_force_n()
        .iter()
        .zip(force.values)
        .zip(first.history.endpoint_structural_force_n())
    {
        for k in 0..3 {
            assert!((end[k] - (2. * stage[k] - prior[k])).abs() < 1e-12);
        }
    }
    let run_budget = coupled::RunBudget {
        maximum_steps: 4,
        maximum_fsi_evaluations: 64,
        maximum_network_evaluations: 64,
        maximum_network_steps: 100_000,
        maximum_network_attempts: 200_000,
        maximum_sparse_work: u64::MAX,
        maximum_structural_cell_applications: u64::MAX,
        maximum_harmonic_cell_applications: u64::MAX,
        maximum_jacobian_subintervals: u64::MAX,
        maximum_cumulative_volume_error_m3: 1e-18,
    };
    assert!(matches!(
        coupled::run_objective_midpoint(
            old,
            &[inputs, inputs],
            &opts,
            limits,
            budget,
            coupled::RunBudget {
                maximum_steps: 1,
                ..run_budget
            },
            total * 8,
            || false,
        ),
        Err(Error::ResourceLimit("FSI circulation run steps"))
    ));
    let (direct, observations) = coupled::run_objective_midpoint_observed(
        old,
        &[inputs, inputs],
        &opts,
        limits,
        budget,
        run_budget,
        total * 8,
        |fsi, circulation, history, record| {
            assert_eq!(fsi.solid().time_s(), record.time_s);
            assert_eq!(circulation.time_seconds(), record.time_s);
            assert!(history.step().belongs_to(&mortar));
            Ok((
                fsi.velocity_m_s().to_vec(),
                history.step().wall_endpoint_velocity_m_s().to_vec(),
            ))
        },
        || false,
    )
    .unwrap();
    assert_eq!(observations.len(), 2);
    assert_eq!(observations[0].0, first.trial.fsi().velocity_m_s());
    assert_eq!(observations[1].0, next.trial.fsi().velocity_m_s());
    assert_eq!(direct.fsi().pressure_pa(), next.trial.fsi().pressure_pa());
    assert_eq!(
        direct.fsi().solid().displacement_m(),
        next.trial.fsi().solid().displacement_m()
    );
    assert_eq!(
        direct.fsi().solid().velocity_m_s(),
        next.trial.fsi().solid().velocity_m_s()
    );
    assert_eq!(
        direct.fsi().solid().force_n(),
        next.trial.fsi().solid().force_n()
    );
    assert_eq!(
        direct.interface().endpoint_fluid_residual_n(),
        next.history.endpoint_fluid_residual_n()
    );
    assert_eq!(
        direct.interface().endpoint_structural_force_n(),
        next.history.endpoint_structural_force_n()
    );
    assert_eq!(
        direct.circulation().checkpoint_state(|| false).unwrap(),
        next.trial.circulation().checkpoint_state(|| false).unwrap()
    );
    assert_eq!(direct.steps().len(), 2);
    assert_eq!(
        direct.usage().fsi_evaluations,
        first.trial.fsi_evaluations + next.trial.fsi_evaluations
    );
    assert_eq!(
        direct.mortar_usage().admitted_work,
        per * direct.usage().fsi_evaluations as u64
    );
    assert!(
        direct
            .steps()
            .iter()
            .all(|s| s.cumulative_volume_change_m3.abs()
                <= run_budget.maximum_cumulative_volume_error_m3)
    );
    let split = coupled::run_objective_midpoint(
        old,
        &[inputs],
        &opts,
        limits,
        budget,
        run_budget,
        total * 8,
        || false,
    )
    .unwrap();
    let saved_velocity = split.fsi().velocity_m_s().to_vec();
    let saved_wall = split
        .interface()
        .step()
        .wall_endpoint_velocity_m_s()
        .to_vec();
    let saved_circuit = split.circulation().checkpoint_state(|| false).unwrap();
    let mut incompatible = opts.clone();
    incompatible.source_profile = coupled::SourceProfile::Constant;
    let retry = match coupled::attempt_continue_objective_midpoint(
        split,
        &mortar,
        inputs,
        &incompatible,
        limits,
        budget,
        || false,
    ) {
        coupled::ObjectiveMidpointContinuationAttempt::Rejected {
            run,
            error: Error::InvalidInput("FSI circulation continuation definition"),
            reservation_charged: true,
        } => run,
        _ => panic!("retry must preserve the endpoint and charge the reservation"),
    };
    assert_eq!(retry.fsi().velocity_m_s(), saved_velocity);
    assert_eq!(
        retry.interface().step().wall_endpoint_velocity_m_s(),
        saved_wall
    );
    assert_eq!(
        retry.circulation().checkpoint_state(|| false).unwrap(),
        saved_circuit
    );
    assert_eq!(
        retry.retry_reservations().fsi_evaluations,
        opts.maximum_fsi_evaluations
    );
    assert_eq!(retry.mortar_usage().retry_reserved_work, total);
    use coupled::checkpoint::{
        CheckpointLimits, ObjectiveMidpointRestoreTemplate, RestorePolicy,
        restore_objective_midpoint_checkpoint,
    };
    let cap = CheckpointLimits {
        maximum_bytes: 32 * 1024 * 1024,
        maximum_json_bytes: 16 * 1024 * 1024,
    };
    let policy = RestorePolicy {
        limits: cap,
        maximum_budget: run_budget,
        maximum_mortar_work: total * 8,
        structural_tolerance: hemo_mechanics::dynamics::checkpoint::RestoreTolerance {
            absolute_force_n: 1e-9,
            relative_force: 1e-9,
        },
        geometry_limits: Default::default(),
    };
    let template = |objective| ObjectiveMidpointRestoreTemplate {
        interface: &mortar,
        fluid_reference_model: &model,
        body: &body,
        circulation: &circuit,
        options: &opts,
        objective,
        policy,
    };
    let local_split_bytes = retry
        .to_midpoint_checkpoint_bytes(&mortar, cap, || false)
        .unwrap();
    let restart = std::env::var("HEART_OBJECTIVE_MIDPOINT_RESTART_DIR").ok();
    let role = std::env::var("HEART_OBJECTIVE_MIDPOINT_RESTART_ROLE").ok();
    let split_bytes = if let Some(dir) = &restart {
        match role.as_deref() {
            Some("writer") => {
                std::fs::write(
                    std::path::Path::new(dir).join("split.bin"),
                    &local_split_bytes,
                )
                .unwrap();
                local_split_bytes
            }
            Some("reader") => {
                let saved = std::fs::read(std::path::Path::new(dir).join("split.bin")).unwrap();
                assert_eq!(saved, local_split_bytes);
                saved
            }
            _ => panic!("checkpoint restart role must be writer or reader"),
        }
    } else {
        local_split_bytes
    };
    let restored =
        restore_objective_midpoint_checkpoint(&split_bytes, template(limits), || false).unwrap();
    assert_eq!(
        split_bytes,
        restored
            .to_midpoint_checkpoint_bytes(&mortar, cap, || false)
            .unwrap()
    );
    assert_eq!(restored.usage(), retry.usage());
    assert_eq!(restored.retry_reservations(), retry.retry_reservations());
    assert_eq!(restored.mortar_usage(), retry.mortar_usage());
    assert_eq!(
        restored.interface().step().wall_endpoint_velocity_m_s(),
        retry.interface().step().wall_endpoint_velocity_m_s()
    );
    assert!(matches!(
        restore_objective_midpoint_checkpoint(&split_bytes, template(limits), || true),
        Err(Error::Cancelled)
    ));
    let mut corrupted = split_bytes.clone();
    corrupted[64] ^= 1;
    assert!(matches!(
        restore_objective_midpoint_checkpoint(&corrupted, template(limits), || false),
        Err(Error::InvalidInput(
            "objective midpoint checkpoint checksum"
        ))
    ));
    let mut different = limits;
    different.force.absolute_moment_tolerance_nm *= 0.5;
    assert!(matches!(
        restore_objective_midpoint_checkpoint(&split_bytes, template(different), || false),
        Err(Error::InvalidInput("objective midpoint checkpoint options"))
    ));
    let mut insufficient = limits;
    insufficient.fsi.maximum_total_mortar_work = 1;
    assert!(matches!(
        restore_objective_midpoint_checkpoint(&split_bytes, template(insufficient), || false),
        Err(Error::ResourceLimit("objective midpoint checkpoint work"))
    ));
    use sha2::{Digest, Sha256};
    let history_len = u64::from_le_bytes(split_bytes[48..56].try_into().unwrap()) as usize;
    let inner_offset = 64 + history_len;
    let inner_end = split_bytes.len() - 32;
    let original_history: serde_json::Value =
        serde_json::from_slice(&split_bytes[64..inner_offset]).unwrap();
    let rebuild = |history: &serde_json::Value| {
        let history = serde_json::to_vec(history).unwrap();
        let mut forged = split_bytes[..48].to_vec();
        forged.extend_from_slice(&(history.len() as u64).to_le_bytes());
        forged.extend_from_slice(&((inner_end - inner_offset) as u64).to_le_bytes());
        forged.extend_from_slice(&history);
        forged.extend_from_slice(&split_bytes[inner_offset..inner_end]);
        forged.extend_from_slice(&Sha256::digest(&forged));
        forged
    };
    let mut altered = original_history.clone();
    altered["step"]["dt_s"] = serde_json::json!(0.0002);
    assert!(matches!(
        restore_objective_midpoint_checkpoint(&rebuild(&altered), template(limits), || false),
        Err(Error::InvalidInput(
            "objective midpoint checkpoint step time"
        ))
    ));
    let mut altered = original_history.clone();
    altered["old_fluid_residual_n"][0][0] = serde_json::json!(0.01);
    assert!(matches!(
        restore_objective_midpoint_checkpoint(&rebuild(&altered), template(limits), || false),
        Err(Error::InvalidInput(
            "objective midpoint checkpoint fluid residual"
        ))
    ));
    let mut altered = original_history.clone();
    altered["endpoint_structural_force_n"][0][0] = serde_json::json!(0.01);
    assert!(matches!(
        restore_objective_midpoint_checkpoint(&rebuild(&altered), template(limits), || false),
        Err(Error::InvalidInput(
            "objective midpoint checkpoint structural load"
        ))
    ));
    let mut forged_inner = split_bytes[inner_offset..inner_end].to_vec();
    let meta_len = u64::from_le_bytes(forged_inner[48..56].try_into().unwrap()) as usize;
    let fluid_layout_len = u64::from_le_bytes(forged_inner[56..64].try_into().unwrap()) as usize;
    let vertex = mortar.fluid_vertices()[0];
    let velocity_offset = 104 + meta_len + fluid_layout_len + 40 + 24 * vertex;
    let original_velocity = f64::from_le_bytes(
        forged_inner[velocity_offset..velocity_offset + 8]
            .try_into()
            .unwrap(),
    );
    forged_inner[velocity_offset..velocity_offset + 8]
        .copy_from_slice(&(original_velocity + 0.01).to_le_bytes());
    let inner_payload_len = forged_inner.len() - 32;
    let inner_digest = Sha256::digest(&forged_inner[..inner_payload_len]);
    forged_inner[inner_payload_len..].copy_from_slice(&inner_digest);
    let mut forged = split_bytes[..inner_offset].to_vec();
    forged.extend_from_slice(&forged_inner);
    forged.extend_from_slice(&Sha256::digest(&forged));
    assert!(matches!(
        restore_objective_midpoint_checkpoint(&forged, template(limits), || false),
        Err(Error::InvalidInput(
            "objective midpoint checkpoint fluid velocity"
        ))
    ));
    let resumed = coupled::continue_objective_midpoint_run(
        &restored,
        &mortar,
        &[inputs],
        &opts,
        limits,
        budget,
        || false,
    )
    .unwrap();
    assert_eq!(resumed.fsi().velocity_m_s(), direct.fsi().velocity_m_s());
    assert_eq!(resumed.fsi().pressure_pa(), direct.fsi().pressure_pa());
    assert_eq!(
        resumed.fsi().solid().displacement_m(),
        direct.fsi().solid().displacement_m()
    );
    assert_eq!(
        resumed.fsi().solid().velocity_m_s(),
        direct.fsi().solid().velocity_m_s()
    );
    assert_eq!(
        resumed.fsi().solid().force_n(),
        direct.fsi().solid().force_n()
    );
    assert_eq!(
        resumed.interface().endpoint_fluid_residual_n(),
        direct.interface().endpoint_fluid_residual_n()
    );
    assert_eq!(
        resumed.interface().step().wall_endpoint_velocity_m_s(),
        direct.interface().step().wall_endpoint_velocity_m_s()
    );
    assert_eq!(
        resumed.interface().endpoint_structural_force_n(),
        direct.interface().endpoint_structural_force_n()
    );
    assert_eq!(
        resumed.circulation().checkpoint_state(|| false).unwrap(),
        direct.circulation().checkpoint_state(|| false).unwrap()
    );
    assert_eq!(resumed.usage(), direct.usage());
    if let Some(dir) = &restart {
        let checkpoint = resumed
            .to_midpoint_checkpoint_bytes(&mortar, cap, || false)
            .unwrap();
        let name = match role.as_deref() {
            Some("writer") => "resumed-expected.bin",
            Some("reader") => "resumed.bin",
            _ => unreachable!(),
        };
        std::fs::write(std::path::Path::new(dir).join(name), checkpoint).unwrap();
    }
    assert_eq!(original, circuit.checkpoint_state(|| false).unwrap());

    if let Ok(dir) = std::env::var("HEART_OBJECTIVE_MIDPOINT_CIRC_DIR") {
        use std::io::Write;
        let write = |name: &str, bytes: &[u8]| {
            let path = std::path::Path::new(&dir).join(name);
            let mut file = std::fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(path)
                .unwrap();
            file.write_all(bytes).unwrap();
        };
        let last_model = next.trial.fsi().endpoint_model(|| false).unwrap();
        let last_fluid = next.trial.fsi().bind_fluid(&last_model).unwrap();
        for (name, bytes) in [
            (
                "fluid0-layout.bin",
                model.checkpoint_layout(|| false).unwrap(),
            ),
            (
                "fluid0-state.bin",
                old_fluid.checkpoint_state(|| false).unwrap(),
            ),
            (
                "fluid1-layout.bin",
                model1.checkpoint_layout(|| false).unwrap(),
            ),
            (
                "fluid1-state.bin",
                fluid1.checkpoint_state(|| false).unwrap(),
            ),
            (
                "fluid2-layout.bin",
                last_model.checkpoint_layout(|| false).unwrap(),
            ),
            (
                "fluid2-state.bin",
                last_fluid.checkpoint_state(|| false).unwrap(),
            ),
            (
                "solid-layout.bin",
                body.checkpoint_layout(|| false).unwrap(),
            ),
            (
                "solid0-state.bin",
                old_solid.checkpoint_state(|| false).unwrap(),
            ),
            (
                "solid1-state.bin",
                first
                    .trial
                    .fsi()
                    .solid()
                    .checkpoint_state(|| false)
                    .unwrap(),
            ),
            (
                "solid2-state.bin",
                next.trial.fsi().solid().checkpoint_state(|| false).unwrap(),
            ),
            (
                "circuit-layout.bin",
                circuit.checkpoint_layout(|| false).unwrap(),
            ),
            (
                "circuit0-state.bin",
                circuit.checkpoint_state(|| false).unwrap(),
            ),
            (
                "circuit1-state.bin",
                first
                    .trial
                    .circulation()
                    .checkpoint_state(|| false)
                    .unwrap(),
            ),
            (
                "circuit2-state.bin",
                next.trial.circulation().checkpoint_state(|| false).unwrap(),
            ),
        ] {
            write(name, &bytes);
        }
        let mesh_faces = |m: &TetrahedralMesh| {
            m.boundary_faces()
                .iter()
                .map(|f| {
                    serde_json::json!({
                        "vertices":f.vertices(),"normal":f.outward_normal(),"area":f.area_m2(),
                    })
                })
                .collect::<Vec<_>>()
        };
        let face_nodes = |m: &Model<'_>| {
            m.traction_faces()
                .iter()
                .map(|&i| (i, m.boundary_face_velocity_nodes(i).unwrap()))
                .collect::<Vec<_>>()
        };
        let row = |trial: &coupled::Trial<'_, '_>, old_model: &Model<'_>, new_model: &Model<'_>| {
            serde_json::json!({
                "pressure_pa":trial.port_pressures_pa,"port_volume_m3":trial.port_relative_volumes_m3,
                "source_start_m3_s":trial.port_source_start_m3_s,"source_end_m3_s":trial.port_source_end_m3_s,
                "pressure_residual_pa":trial.maximum_pressure_residual_pa,"source_residual_m3":trial.circuit_source_residual_m3,
                "total_change_m3":trial.total_volume_change_m3,"fsi_evaluations":trial.fsi_evaluations,
                "network_evaluations":trial.network_evaluations,"network_steps":trial.network_steps,"network_attempts":trial.network_attempts,
                "exchanges":trial.fsi().boundary_exchange(),"initial_mesh_velocity":trial.fsi().initial_mesh_velocity_m_s(),
                "endpoint_mesh_velocity":trial.fsi().endpoint_mesh_velocity_m_s(),"old_faces":mesh_faces(old_model.mesh()),
                "new_faces":mesh_faces(new_model.mesh()),"old_face_nodes":face_nodes(old_model),"new_face_nodes":face_nodes(new_model),
            })
        };
        let xyz = |mesh: &TetrahedralMesh| {
            mesh.vertices_m()
                .iter()
                .map(|p| [p.x, p.y, p.z])
                .collect::<Vec<_>>()
        };
        let fluid_faces: Vec<_> = ff
            .iter()
            .map(|&i| (i, fluid.boundary_faces()[i].vertices()))
            .collect();
        let solid_faces: Vec<_> = sf
            .iter()
            .map(|&i| (i, solid.boundary_faces()[i].vertices()))
            .collect();
        let samples: Vec<_> = mortar.base().overlap().transfer.samples().iter().map(|s| serde_json::json!({
            "face":s.face,"position":s.position_m,"bary":s.barycentric,"area":s.area_weight_m2,
        })).collect();
        let interface_nodes = |model: &Model<'_>| {
            ff.iter()
                .map(|&i| model.boundary_face_velocity_nodes(i).unwrap())
                .collect::<Vec<_>>()
        };
        let trace = serde_json::json!({"dt_s":inputs.dt_s,"groups":groups,"fluid_nodes":mortar.fluid_vertices(),
            "fluid_points":xyz(&fluid),"solid_points":xyz(&solid),"fluid_faces":fluid_faces,"solid_faces":solid_faces,
            "samples":samples,"anchors":mortar.anchors(),"first_interface_nodes":interface_nodes(&model1),"next_interface_nodes":interface_nodes(&last_model),
            "first":row(&first.trial,&model,&model1),"next":row(&next.trial,&model1,&last_model),
            "per_probe_work":per,"max_probe_work":total,
            "direct_steps":direct.steps(),"direct_usage":direct.usage(),"direct_mortar":direct.mortar_usage(),
            "resumed_steps":resumed.steps(),"resumed_usage":resumed.usage(),"resumed_mortar":resumed.mortar_usage(),
            "retry_usage":retry.retry_reservations(),"max_total_mortar_work":total*8,
            "cumulative_volume_limit":run_budget.maximum_cumulative_volume_error_m3});
        let bytes = serde_json::to_vec_pretty(&trace).unwrap();
        write("trace.json", &bytes);
    }
    println!(
        "midpoint circulation probes={}+{} pressure={}+{} volume={}+{}",
        first.trial.fsi_evaluations,
        next.trial.fsi_evaluations,
        first.trial.maximum_pressure_residual_pa,
        next.trial.maximum_pressure_residual_pa,
        first.trial.total_volume_change_m3,
        next.trial.total_volume_change_m3
    );
}
