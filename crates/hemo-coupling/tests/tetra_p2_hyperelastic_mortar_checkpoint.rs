#![cfg(feature = "p2-fsi-circulation")]
mod common;
use hemo_core::Error;
use hemo_coupling::{
    surface_overlap::{CoplanarMortar, MortarOptions, OverlapOptions},
    tetra_multiscale::{Limits, Port},
    tetra_p2_fsi,
    tetra_p2_fsi_circulation::{
        self as coupled, HyperelasticMortarOld, Inputs, MortarCirculationOptions, Options,
    },
};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{
    dynamics::FixedDof,
    hyperelastic::{Material as FiniteMaterial, dynamics::DynamicBody as FiniteBody},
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
fn finite_mortar_checkpoint_process_fixture() {
    let Ok(role) = std::env::var("HEART_FINITE_MORTAR_CHILD") else {
        return;
    };
    let directory = std::path::PathBuf::from(std::env::var_os("HEART_FINITE_MORTAR_DIR").unwrap());
    let fluid = scaled(&grid(2, 0., 1.), 0.001);
    let solid = scaled(&grid(1, -1., 1.), 0.001);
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
    let body = FiniteBody::new(
        &solid,
        FiniteMaterial {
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
    assert_ne!(ff.len(), sf.len());
    let per = tetra_p2_fsi::mortar_work_bound(&interface, options.fsi.maximum_iterations).unwrap();
    let mortar = MortarCirculationOptions {
        fsi: tetra_p2_fsi::MortarFsiOptions {
            maximum_gap_m: 1e-10,
            minimum_opposition_cos: 0.99,
            absolute_interface_power_tolerance_w: 1e-14,
            relative_interface_power_tolerance: 1e-9,
            maximum_total_mortar_work: per,
        },
        maximum_total_mortar_work: per * options.maximum_fsi_evaluations as u64,
    };
    let budget = AdvanceBudget {
        maximum_steps: 10000,
        maximum_attempts: 20000,
    };
    let solid_initial = body
        .initial_state(&solid_zero, &solid_zero, &solid_zero, || false)
        .unwrap();
    let fluid_initial = model
        .initialize_with_momentum_residual(&zero, &vec![0.; fluid.vertices_m().len()], &zero, 0.)
        .unwrap();
    let pressure = vec![0.; faces.len()];
    let old = HyperelasticMortarOld {
        interface: &interface,
        fluid: &fluid_initial,
        solid: &solid_initial,
        circulation: &circulation,
        face_pressure_pa: &pressure,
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
    let maximum_mortar_work = 64 * per;
    use coupled::checkpoint::{
        CheckpointLimits, HyperelasticMortarRestoreTemplate, RestorePolicy,
        restore_hyperelastic_mortar_checkpoint,
    };
    let limits = CheckpointLimits {
        maximum_bytes: 32 * 1024 * 1024,
        maximum_json_bytes: 16 * 1024 * 1024,
    };
    let policy = RestorePolicy {
        limits,
        maximum_budget: run_budget,
        maximum_mortar_work,
        structural_tolerance: hemo_mechanics::dynamics::checkpoint::RestoreTolerance {
            absolute_force_n: 1e-8,
            relative_force: 1e-8,
        },
        geometry_limits: Default::default(),
    };
    match role.as_str() {
        "writer" => {
            let one = coupled::run_hyperelastic_mortar(
                old,
                &[inputs],
                &options,
                mortar,
                budget,
                run_budget,
                maximum_mortar_work,
                || false,
            )
            .unwrap();
            let one = match coupled::attempt_continue_hyperelastic_mortar_observed(
                one,
                &interface,
                inputs,
                &options,
                mortar,
                budget,
                |_, _, _| Err::<(), _>(Error::InvalidInput("fixture observer")),
                || false,
            ) {
                coupled::HyperelasticMortarContinuationAttempt::Rejected {
                    run,
                    error: Error::InvalidInput("fixture observer"),
                    reservation_charged: true,
                } => run,
                _ => panic!("fixture retry must be charged"),
            };
            assert_eq!(one.mortar_usage().retry_reserved_work, 16 * per);
            std::fs::write(
                directory.join("split.bin"),
                one.to_hyperelastic_mortar_checkpoint_bytes(limits, || false)
                    .unwrap(),
            )
            .unwrap();
            let full = coupled::continue_hyperelastic_mortar_run(
                &one,
                &interface,
                &[inputs],
                &options,
                mortar,
                budget,
                || false,
            )
            .unwrap();
            std::fs::write(
                directory.join("uninterrupted.bin"),
                full.to_hyperelastic_mortar_checkpoint_bytes(limits, || false)
                    .unwrap(),
            )
            .unwrap();
        }
        "reader" => {
            let bytes = std::fs::read(directory.join("split.bin")).unwrap();
            let one = restore_hyperelastic_mortar_checkpoint(
                &bytes,
                HyperelasticMortarRestoreTemplate {
                    interface: &interface,
                    mortar: mortar.fsi,
                    fluid_reference_model: &model,
                    body: &body,
                    circulation: &circulation,
                    options: &options,
                    policy,
                },
                || false,
            )
            .unwrap();
            assert_eq!(one.mortar_usage().retry_reserved_work, 16 * per);
            assert_eq!(one.retry_reservations().fsi_evaluations, 16);
            let resumed = coupled::continue_hyperelastic_mortar_run(
                &one,
                &interface,
                &[inputs],
                &options,
                mortar,
                budget,
                || false,
            )
            .unwrap();
            std::fs::write(
                directory.join("resumed.bin"),
                resumed
                    .to_hyperelastic_mortar_checkpoint_bytes(limits, || false)
                    .unwrap(),
            )
            .unwrap();
        }
        _ => panic!("unknown fixture role"),
    }
}

#[test]
fn finite_mortar_checkpoint_separate_process_preserves_retry_and_endpoint() {
    let unique = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let directory = std::env::temp_dir().join(format!(
        "heart-finite-mortar-{}-{unique}",
        std::process::id()
    ));
    std::fs::create_dir(&directory).unwrap();
    for role in ["writer", "reader"] {
        let output = std::process::Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "finite_mortar_checkpoint_process_fixture",
                "--nocapture",
            ])
            .env("HEART_FINITE_MORTAR_CHILD", role)
            .env("HEART_FINITE_MORTAR_DIR", &directory)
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
