#![cfg(feature = "p2-fsi-circulation")]
use hemo_core::Error;
use hemo_coupling::surface_overlap::{
    ChartPatch, CoplanarMortar, MortarOptions, ObjectiveMidpointForceLimits,
    ObjectiveMidpointOptions, ObjectiveMortar, ObjectiveOptions, ObjectiveSecantOptions,
    OverlapOptions,
};
use hemo_geom::{Point3, volume::TetrahedralMesh};

fn height(x: f64, y: f64) -> f64 {
    0.001 * (x * x + y * y)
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

mod common;
use hemo_coupling::{
    tetra_multiscale::{Limits, Port},
    tetra_p2_fsi,
    tetra_p2_fsi_circulation::{
        self as coupled, HyperelasticObjectiveMidpointOld, Inputs,
        ObjectiveMidpointCirculationOptions, Options,
    },
};
use hemo_mechanics::{
    dynamics::FixedDof,
    hyperelastic::{Material, dynamics::DynamicBody},
};
use hemo_solver_1d::network::AdvanceBudget;
use hemo_solver_3d::tetra_p2::{Mode, Model, Options as FluidOptions};

#[test]
fn finite_midpoint_checkpoint_process_fixture() {
    let Ok(role) = std::env::var("HEART_FINITE_MIDPOINT_CHILD") else {
        return;
    };
    let directory =
        std::path::PathBuf::from(std::env::var_os("HEART_FINITE_MIDPOINT_DIR").unwrap());
    let f0 = grid(2, false);
    let s0 = grid(1, true);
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
    let old = HyperelasticObjectiveMidpointOld {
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

    let step = ObjectiveMidpointOptions {
        secant: ObjectiveSecantOptions {
            quadrature_panels: 4,
            absolute_displacement_tolerance_m: 1e-14,
            relative_displacement_tolerance: 1e-11,
            maximum_path_intervals: 128,
            maximum_total_work: 40_000_000,
        },
        absolute_stage_velocity_tolerance_m_s: 1e-9,
        relative_stage_velocity_tolerance: 0.,
        absolute_endpoint_velocity_tolerance_m_s: 1e-6,
        relative_endpoint_velocity_tolerance: 0.,
        maximum_total_work: 100_000_000,
    };
    let force = ObjectiveMidpointForceLimits {
        absolute_power_tolerance_w: 1e-14,
        relative_power_tolerance: 1e-9,
        absolute_resultant_tolerance_n: 1e-12,
        relative_resultant_tolerance: 1e-9,
        absolute_moment_tolerance_nm: 1e-12,
        relative_moment_tolerance: 1e-9,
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
    let limits = ObjectiveMidpointCirculationOptions {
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

    let run_budget = coupled::RunBudget {
        maximum_steps: 3,
        maximum_fsi_evaluations: 64,
        maximum_network_evaluations: 64,
        maximum_network_steps: 40000,
        maximum_network_attempts: 80000,
        maximum_sparse_work: 2_000_000_000_000,
        maximum_structural_cell_applications: 80_000_000_000,
        maximum_harmonic_cell_applications: 40_000_000_000,
        maximum_jacobian_subintervals: 2_000_000_000,
        maximum_cumulative_volume_error_m3: 2e-18,
    };
    let cap = per * 64;

    use coupled::checkpoint::{
        CheckpointLimits, HyperelasticObjectiveMidpointRestoreTemplate, RestorePolicy,
        restore_hyperelastic_objective_midpoint_checkpoint,
    };
    let checkpoint_limits = CheckpointLimits {
        maximum_bytes: 32 * 1024 * 1024,
        maximum_json_bytes: 16 * 1024 * 1024,
    };
    let policy = RestorePolicy {
        limits: checkpoint_limits,
        maximum_budget: run_budget,
        maximum_mortar_work: cap,
        structural_tolerance: hemo_mechanics::dynamics::checkpoint::RestoreTolerance {
            absolute_force_n: 1e-8,
            relative_force: 1e-8,
        },
        geometry_limits: Default::default(),
    };
    let template = || HyperelasticObjectiveMidpointRestoreTemplate {
        interface: &mortar,
        fluid_reference_model: &model,
        body: &body,
        circulation: &circuit,
        options: &opts,
        objective: limits,
        policy,
    };
    match role.as_str() {
        "writer" => {
            let one = coupled::run_hyperelastic_objective_midpoint(
                old,
                &[inputs],
                &opts,
                limits,
                budget,
                run_budget,
                cap,
                || false,
            )
            .unwrap();
            let one = match coupled::attempt_continue_hyperelastic_objective_midpoint_observed(
                one,
                &mortar,
                inputs,
                &opts,
                limits,
                budget,
                |_, _, _, _| Err::<(), _>(Error::InvalidInput("fixture observer")),
                || false,
            ) {
                coupled::HyperelasticObjectiveMidpointContinuationObserved::Rejected {
                    run,
                    error: Error::InvalidInput("fixture observer"),
                    reservation_charged: true,
                } => run,
                _ => panic!("fixture retry must be charged"),
            };
            assert_eq!(one.mortar_usage().retry_reserved_work, total);
            assert!(matches!(
                one.to_hyperelastic_midpoint_checkpoint_bytes(&mortar, checkpoint_limits, || true),
                Err(Error::Cancelled)
            ));
            std::fs::write(
                directory.join("split.bin"),
                one.to_hyperelastic_midpoint_checkpoint_bytes(&mortar, checkpoint_limits, || false)
                    .unwrap(),
            )
            .unwrap();
            let full = coupled::continue_hyperelastic_objective_midpoint_run(
                &one,
                &mortar,
                &[inputs],
                &opts,
                limits,
                budget,
                || false,
            )
            .unwrap();
            std::fs::write(
                directory.join("uninterrupted.bin"),
                full.to_hyperelastic_midpoint_checkpoint_bytes(&mortar, checkpoint_limits, || {
                    false
                })
                .unwrap(),
            )
            .unwrap();
        }
        "reader" => {
            let bytes = std::fs::read(directory.join("split.bin")).unwrap();
            assert!(matches!(
                restore_hyperelastic_objective_midpoint_checkpoint(&bytes, template(), || true),
                Err(Error::Cancelled)
            ));
            let mut corrupt = bytes.clone();
            corrupt[70] ^= 1;
            assert!(matches!(
                restore_hyperelastic_objective_midpoint_checkpoint(&corrupt, template(), || false),
                Err(Error::InvalidInput(
                    "objective midpoint checkpoint checksum"
                ))
            ));
            let mut wrong_step = limits;
            wrong_step.step.maximum_total_work += 1;
            assert!(matches!(
                restore_hyperelastic_objective_midpoint_checkpoint(
                    &bytes,
                    HyperelasticObjectiveMidpointRestoreTemplate {
                        objective: wrong_step,
                        ..template()
                    },
                    || false
                ),
                Err(Error::InvalidInput("objective midpoint checkpoint options"))
            ));
            let mut wrong_policy = policy;
            wrong_policy.maximum_mortar_work = 1;
            assert!(
                restore_hyperelastic_objective_midpoint_checkpoint(
                    &bytes,
                    HyperelasticObjectiveMidpointRestoreTemplate {
                        policy: wrong_policy,
                        ..template()
                    },
                    || false
                )
                .is_err()
            );
            let mut wrong_scheme = opts.clone();
            wrong_scheme.fsi.time_scheme = hemo_solver_3d::tetra_p2::TimeScheme::BackwardEuler;
            assert!(matches!(
                restore_hyperelastic_objective_midpoint_checkpoint(
                    &bytes,
                    HyperelasticObjectiveMidpointRestoreTemplate {
                        options: &wrong_scheme,
                        ..template()
                    },
                    || false
                ),
                Err(Error::Unsupported(
                    "objective midpoint FSI requires midpoint"
                ))
            ));
            // Keep valid outer checksums so semantic history checks are exercised.
            fn forge_history(bytes: &[u8], change: impl FnOnce(&mut serde_json::Value)) -> Vec<u8> {
                use sha2::{Digest, Sha256};
                let history_len = u64::from_le_bytes(bytes[48..56].try_into().unwrap()) as usize;
                let inner_len = u64::from_le_bytes(bytes[56..64].try_into().unwrap()) as usize;
                let mut history: serde_json::Value =
                    serde_json::from_slice(&bytes[64..64 + history_len]).unwrap();
                change(&mut history);
                let changed = serde_json::to_vec(&history).unwrap();
                let mut forged = bytes[..48].to_vec();
                forged.extend_from_slice(&(changed.len() as u64).to_le_bytes());
                forged.extend_from_slice(&(inner_len as u64).to_le_bytes());
                forged.extend_from_slice(&changed);
                forged.extend_from_slice(&bytes[64 + history_len..64 + history_len + inner_len]);
                forged.extend_from_slice(&Sha256::digest(&forged));
                forged
            }
            let forged_time = forge_history(&bytes, |history| {
                history["step"]["dt_s"] = serde_json::json!(0.0002)
            });
            assert!(matches!(
                restore_hyperelastic_objective_midpoint_checkpoint(
                    &forged_time,
                    template(),
                    || false
                ),
                Err(Error::InvalidInput(
                    "objective midpoint checkpoint step time"
                ))
            ));
            let forged_load = forge_history(&bytes, |history| {
                let old = history["endpoint_structural_force_n"][0][0]
                    .as_f64()
                    .unwrap();
                history["endpoint_structural_force_n"][0][0] = serde_json::json!(old + 1e-4);
            });
            assert!(matches!(
                restore_hyperelastic_objective_midpoint_checkpoint(
                    &forged_load,
                    template(),
                    || false
                ),
                Err(Error::InvalidInput(
                    "objective midpoint checkpoint structural load"
                ))
            ));
            let forged_residual = forge_history(&bytes, |history| {
                let old = history["old_fluid_residual_n"][0][0].as_f64().unwrap();
                history["old_fluid_residual_n"][0][0] = serde_json::json!(old + 1e-4);
            });
            assert!(matches!(
                restore_hyperelastic_objective_midpoint_checkpoint(
                    &forged_residual,
                    template(),
                    || false
                ),
                Err(Error::InvalidInput(
                    "objective midpoint checkpoint fluid residual"
                ))
            ));
            let one =
                restore_hyperelastic_objective_midpoint_checkpoint(&bytes, template(), || false)
                    .unwrap();
            assert_eq!(one.mortar_usage().retry_reserved_work, total);
            assert_eq!(one.retry_reservations().fsi_evaluations, 16);
            assert_eq!(
                one.to_hyperelastic_midpoint_checkpoint_bytes(&mortar, checkpoint_limits, || false)
                    .unwrap(),
                bytes
            );
            let resumed = coupled::continue_hyperelastic_objective_midpoint_run(
                &one,
                &mortar,
                &[inputs],
                &opts,
                limits,
                budget,
                || false,
            )
            .unwrap();
            std::fs::write(
                directory.join("resumed.bin"),
                resumed
                    .to_hyperelastic_midpoint_checkpoint_bytes(&mortar, checkpoint_limits, || false)
                    .unwrap(),
            )
            .unwrap();
        }
        _ => panic!("unknown fixture role"),
    }
}

#[test]
fn finite_midpoint_checkpoint_restart_in_separate_process_preserves_history_and_retry() {
    let unique = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let directory = std::env::temp_dir().join(format!(
        "heart-finite-midpoint-{}-{unique}",
        std::process::id()
    ));
    std::fs::create_dir(&directory).unwrap();
    for role in ["writer", "reader"] {
        let output = std::process::Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "finite_midpoint_checkpoint_process_fixture",
                "--nocapture",
            ])
            .env("HEART_FINITE_MIDPOINT_CHILD", role)
            .env("HEART_FINITE_MIDPOINT_DIR", &directory)
            .output()
            .unwrap();
        assert!(
            output.status.success(),
            "{role}: {}\n{}",
            String::from_utf8_lossy(&output.stdout),
            String::from_utf8_lossy(&output.stderr)
        );
    }
    assert_eq!(
        std::fs::read(directory.join("uninterrupted.bin")).unwrap(),
        std::fs::read(directory.join("resumed.bin")).unwrap()
    );
    std::fs::remove_dir_all(directory).unwrap();
}
