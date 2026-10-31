#![cfg(feature = "p2-fsi-circulation")]
mod common;
use hemo_core::Error;
use hemo_coupling::{
    surface_overlap::{CoplanarMortar, MortarOptions, OverlapOptions},
    tetra_multiscale::{Limits, Port},
    tetra_p2_fsi,
    tetra_p2_fsi_circulation::{
        self as coupled, Inputs, MortarCirculationOptions, MortarOld, Options,
        checkpoint::{
            CheckpointInterface, CheckpointLimits, RestorePolicy, RestoreTemplate,
            restore_checkpoint,
        },
    },
};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{
    Material,
    dynamics::{DynamicBody, FixedDof, checkpoint::RestoreTolerance},
};
use hemo_solver_1d::network::AdvanceBudget;
use hemo_solver_3d::tetra_p2::{Mode, Model, Options as FluidOptions};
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
            face.vertices()
                .iter()
                .all(|v| mesh.vertices_m()[*v as usize].z == 0.)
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
fn joint_checkpoint_process_fixture() {
    let Ok(role) = std::env::var("HEART_JOINT_FSI_CHILD") else {
        return;
    };
    let directory = std::path::PathBuf::from(std::env::var_os("HEART_JOINT_FSI_DIR").unwrap());
    let fluid = scaled(&grid(3, 0., 1.), 0.001);
    let solid = scaled(&grid(2, -1., 1.), 0.001);
    let ff = patch(&fluid);
    let sf = patch(&solid);
    let interface = CoplanarMortar::build(
        &fluid,
        &solid,
        &ff,
        &sf,
        OverlapOptions {
            distance_tolerance_m: 1e-12,
            relative_area_tolerance: 1e-10,
            maximum_pair_checks: 1000,
        },
        MortarOptions {
            maximum_work: 1_000_000,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    let fixed: Vec<_> = solid
        .vertices_m()
        .iter()
        .enumerate()
        .filter(|(_, p)| p.z == -0.001)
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
        Default::default(),
        || false,
    )
    .unwrap();
    let solid_zero = vec![[0.; 3]; solid.vertices_m().len()];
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
                        .all(|v| (fluid.vertices_m()[*v as usize].x - x).abs() < 1e-15)
                        .then_some(i)
                })
                .collect()
        })
        .collect();
    let faces: Vec<_> = groups.iter().flatten().copied().collect();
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
    .with_traction_faces(&faces, || false)
    .unwrap();
    let zero = vec![[0.; 3]; model.nodes_m().len()];
    let boundary = vec![[0.; 3]; fluid.vertices_m().len()];
    let circulation = common::passive([0., 0.], 0.0001, false);
    let inputs = Inputs {
        dt_s: 0.0001,
        fluid_mode: Mode::Stokes,
        other_fluid_increment_m: &boundary,
        fluid_body_force_n_m3: &zero,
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
    let per = tetra_p2_fsi::mortar_work_bound(&interface, 25).unwrap();
    let mortar = MortarCirculationOptions {
        fsi: tetra_p2_fsi::MortarFsiOptions {
            maximum_gap_m: 1e-10,
            minimum_opposition_cos: 0.99,
            absolute_interface_power_tolerance_w: 1e-14,
            relative_interface_power_tolerance: 1e-9,
            maximum_total_mortar_work: per,
        },
        maximum_total_mortar_work: 16 * per,
    };
    let step_budget = AdvanceBudget {
        maximum_steps: 10000,
        maximum_attempts: 20000,
    };
    let budget = coupled::RunBudget {
        maximum_steps: 4,
        maximum_fsi_evaluations: 64,
        maximum_network_evaluations: 64,
        maximum_network_steps: 50000,
        maximum_network_attempts: 100000,
        maximum_sparse_work: 64 * options.fsi.maximum_sparse_work,
        maximum_structural_cell_applications: 64 * options.fsi.maximum_structural_cell_applications,
        maximum_harmonic_cell_applications: 64 * options.fsi.maximum_harmonic_cell_applications,
        maximum_jacobian_subintervals: 64 * options.fsi.maximum_total_jacobian_subintervals,
        maximum_cumulative_volume_error_m3: 1e-18,
    };
    let cap = CheckpointLimits {
        maximum_bytes: 32 * 1024 * 1024,
        maximum_json_bytes: 16 * 1024 * 1024,
    };
    let policy = RestorePolicy {
        limits: cap,
        maximum_budget: budget,
        maximum_mortar_work: 24 * per,
        structural_tolerance: RestoreTolerance {
            absolute_force_n: 1e-9,
            relative_force: 1e-9,
        },
        geometry_limits: Default::default(),
    };
    let template = || RestoreTemplate {
        interface: CheckpointInterface::Mortar(&interface, mortar.fsi),
        fluid_reference_model: &model,
        body: &body,
        circulation: &circulation,
        options: &options,
        policy,
    };
    match role.as_str() {
        "writer" => {
            let solid_initial = body
                .initial_state(&solid_zero, &solid_zero, &solid_zero, || false)
                .unwrap();
            let fluid_initial = model
                .initialize_with_momentum_residual(
                    &zero,
                    &vec![0.; fluid.vertices_m().len()],
                    &zero,
                    0.,
                )
                .unwrap();
            let pressure = vec![0.; faces.len()];
            let old = MortarOld {
                interface: &interface,
                fluid: &fluid_initial,
                solid: &solid_initial,
                circulation: &circulation,
                face_pressure_pa: &pressure,
            };
            let first = coupled::run_mortar(
                old,
                &[inputs],
                &options,
                mortar,
                step_budget,
                budget,
                24 * per,
                || false,
            )
            .unwrap();
            let first = match coupled::attempt_continue_mortar_observed(
                first,
                &interface,
                inputs,
                &options,
                mortar,
                step_budget,
                |_, _, _| Err::<(), _>(Error::InvalidInput("fixture observer")),
                || false,
            ) {
                coupled::ContinuationAttempt::Rejected {
                    run,
                    error: Error::InvalidInput("fixture observer"),
                    reservation_charged: true,
                } => run,
                _ => panic!("fixture retry must be charged"),
            };
            assert_eq!(first.mortar_usage().unwrap().retry_reserved_work, 16 * per);
            std::fs::write(
                directory.join("split.bin"),
                first.to_checkpoint_bytes(cap, || false).unwrap(),
            )
            .unwrap();
            let full = coupled::continue_mortar_run(
                &first,
                &interface,
                &[inputs],
                &options,
                mortar,
                step_budget,
                || false,
            )
            .unwrap();
            assert_eq!(full.steps().len(), 2);
            std::fs::write(
                directory.join("uninterrupted.bin"),
                full.to_checkpoint_bytes(cap, || false).unwrap(),
            )
            .unwrap();
        }
        "reader" => {
            let bytes = std::fs::read(directory.join("split.bin")).unwrap();
            let first = restore_checkpoint(&bytes, template(), || false).unwrap();
            assert_eq!(first.mortar_usage().unwrap().retry_reserved_work, 16 * per);
            assert_eq!(first.retry_reservations().fsi_evaluations, 16);
            let resumed = coupled::continue_mortar_run(
                &first,
                &interface,
                &[inputs],
                &options,
                mortar,
                step_budget,
                || false,
            )
            .unwrap();
            std::fs::write(
                directory.join("resumed.bin"),
                resumed.to_checkpoint_bytes(cap, || false).unwrap(),
            )
            .unwrap();
        }
        _ => panic!("unknown fixture role"),
    }
}
#[test]
fn joint_checkpoint_separate_process_retry_and_restart_are_exact() {
    let unique = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let directory =
        std::env::temp_dir().join(format!("heart-joint-fsi-{}-{unique}", std::process::id()));
    std::fs::create_dir(&directory).unwrap();
    for role in ["writer", "reader"] {
        let result = std::process::Command::new(std::env::current_exe().unwrap())
            .args(["--exact", "joint_checkpoint_process_fixture", "--nocapture"])
            .env("HEART_JOINT_FSI_CHILD", role)
            .env("HEART_JOINT_FSI_DIR", &directory)
            .output()
            .unwrap();
        assert!(
            result.status.success(),
            "{role}: {}",
            String::from_utf8_lossy(&result.stderr)
        );
    }
    let full = std::fs::read(directory.join("uninterrupted.bin")).unwrap();
    let resumed = std::fs::read(directory.join("resumed.bin")).unwrap();
    assert_eq!(full, resumed);
    eprintln!("joint_checkpoint_final_bytes={}", resumed.len());
    std::fs::remove_dir_all(directory).unwrap();
}
