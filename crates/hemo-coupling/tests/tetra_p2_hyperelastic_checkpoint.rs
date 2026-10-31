#![cfg(feature = "p2-fsi-circulation")]
mod common;
use hemo_core::Error;
use hemo_coupling::{
    surface_motion::{FaceMapping, SurfaceMotion},
    tetra_multiscale::{Limits, Port},
    tetra_p2_fsi,
    tetra_p2_fsi_circulation::{
        self as coupled, HyperelasticOld, Inputs, Options, RunBudget,
        checkpoint::{
            CheckpointLimits, HyperelasticRestoreTemplate, RestorePolicy,
            restore_hyperelastic_checkpoint,
        },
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

#[test]
fn finite_checkpoint_process_fixture() {
    let Ok(role) = std::env::var("HEART_FINITE_FSI_CHILD") else {
        return;
    };
    let directory = std::path::PathBuf::from(std::env::var_os("HEART_FINITE_FSI_DIR").unwrap());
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
    let circulation = common::passive([0., 0.], 0.0001, false);
    let face_pressure = vec![0.; selected.len()];
    let fluid_delta = vec![[0.; 3]; fluid.vertices_m().len()];
    let inputs = Inputs {
        dt_s: 0.0001,
        fluid_mode: Mode::Stokes,
        other_fluid_increment_m: &fluid_delta,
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
    let budget = AdvanceBudget {
        maximum_steps: 10000,
        maximum_attempts: 20000,
    };
    let old = HyperelasticOld {
        interface: &interface,
        fluid: &old_fluid,
        solid: &old_solid,
        circulation: &circulation,
        face_pressure_pa: &face_pressure,
    };
    let run_budget = RunBudget {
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
    let limits = CheckpointLimits {
        maximum_bytes: 32 * 1024 * 1024,
        maximum_json_bytes: 16 * 1024 * 1024,
    };
    let policy = RestorePolicy {
        limits,
        maximum_budget: run_budget,
        maximum_mortar_work: 0,
        structural_tolerance: hemo_mechanics::dynamics::checkpoint::RestoreTolerance {
            absolute_force_n: 1e-8,
            relative_force: 1e-8,
        },
        geometry_limits: Default::default(),
    };
    match role.as_str() {
        "writer" => {
            let first =
                coupled::run_hyperelastic(old, &[inputs], &options, budget, run_budget, || false)
                    .unwrap();
            let first = match coupled::attempt_continue_hyperelastic_observed(
                first,
                &interface,
                inputs,
                &options,
                budget,
                |_, _, _| Err::<(), _>(Error::InvalidInput("fixture observer")),
                || false,
            ) {
                coupled::HyperelasticContinuationAttempt::Rejected {
                    run,
                    error: Error::InvalidInput("fixture observer"),
                    reservation_charged: true,
                } => run,
                _ => panic!("fixture retry must be charged"),
            };
            assert_eq!(first.retry_reservations().fsi_evaluations, 16);
            std::fs::write(
                directory.join("split.bin"),
                first
                    .to_hyperelastic_checkpoint_bytes(limits, || false)
                    .unwrap(),
            )
            .unwrap();
            let full = coupled::continue_hyperelastic_run(
                &first,
                &interface,
                &[inputs],
                &options,
                budget,
                || false,
            )
            .unwrap();
            std::fs::write(
                directory.join("uninterrupted.bin"),
                full.to_hyperelastic_checkpoint_bytes(limits, || false)
                    .unwrap(),
            )
            .unwrap();
        }
        "reader" => {
            let bytes = std::fs::read(directory.join("split.bin")).unwrap();
            let restored = restore_hyperelastic_checkpoint(
                &bytes,
                HyperelasticRestoreTemplate {
                    interface: &interface,
                    fluid_reference_model: &model,
                    body: &body,
                    circulation: &circulation,
                    options: &options,
                    policy,
                },
                || false,
            )
            .unwrap();
            assert_eq!(restored.retry_reservations().fsi_evaluations, 16);
            let resumed = coupled::continue_hyperelastic_run(
                &restored,
                &interface,
                &[inputs],
                &options,
                budget,
                || false,
            )
            .unwrap();
            std::fs::write(
                directory.join("resumed.bin"),
                resumed
                    .to_hyperelastic_checkpoint_bytes(limits, || false)
                    .unwrap(),
            )
            .unwrap();
        }
        _ => panic!("unknown fixture role"),
    }
}

#[test]
fn finite_checkpoint_restart_in_separate_process_preserves_retry_and_endpoint() {
    let unique = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let directory =
        std::env::temp_dir().join(format!("heart-finite-fsi-{}-{unique}", std::process::id()));
    std::fs::create_dir(&directory).unwrap();
    for role in ["writer", "reader"] {
        let output = std::process::Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "finite_checkpoint_process_fixture",
                "--nocapture",
            ])
            .env("HEART_FINITE_FSI_CHILD", role)
            .env("HEART_FINITE_FSI_DIR", &directory)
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
