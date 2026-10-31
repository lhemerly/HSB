#![cfg(feature = "tetra-stokes")]
use hemo_core::Error;
use hemo_geom::{
    Point3,
    volume::{TetrahedralMesh, VolumeLimits},
};
use hemo_solver_3d::tetra_p2::{
    self, Inputs, Mode, Model, Options, ViscousForm, WeakContinuityLimits,
    checkpoint::mesh_from_checkpoint_layout,
};
use hemo_solver_3d::tetra_stokes::NonlinearOptions;
use std::cell::Cell;

fn mesh() -> TetrahedralMesh {
    let points = vec![
        Point3::new(0., 0., 0.),
        Point3::new(0., 0., 1.01),
        Point3::new(0., 1., 0.),
        Point3::new(0., 1., 1.01),
        Point3::new(1., 0., 0.),
        Point3::new(1., 0., 1.01),
        Point3::new(1., 1., 0.),
        Point3::new(1., 1., 1.01),
    ];
    let id = |x: usize, y: usize, z: usize| ((x * 2 + y) * 2 + z) as u32;
    let cells = [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ]
    .into_iter()
    .map(|order| {
        let mut p = [0; 3];
        let mut cell = [id(0, 0, 0); 4];
        for (i, axis) in order.into_iter().enumerate() {
            p[axis] += 1;
            cell[i + 1] = id(p[0], p[1], p[2]);
        }
        cell
    })
    .collect();
    TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap()
}
fn options() -> Options {
    Options {
        density_kg_m3: 1.,
        dynamic_viscosity_pa_s: 0.1,
        absolute_boundary_flux_tolerance_m3_s: 1e-10,
        ..Default::default()
    }
}
fn faces(mesh: &TetrahedralMesh) -> Vec<usize> {
    mesh.boundary_faces()
        .iter()
        .enumerate()
        .filter_map(|(i, f)| {
            [0., 1.]
                .into_iter()
                .any(|x| {
                    f.vertices()
                        .iter()
                        .all(|v| mesh.vertices_m()[*v as usize].x == x)
                })
                .then_some(i)
        })
        .collect()
}
fn model(mesh: &TetrahedralMesh) -> Model<'_> {
    Model::new(mesh, 0, options(), || false)
        .unwrap()
        .with_traction_faces(&faces(mesh), || false)
        .unwrap()
}
fn child_model(mesh: &TetrahedralMesh) -> Model<'_> {
    let base = if std::env::var_os("HEART_P2_CONTINUITY").is_some() {
        Model::new(
            mesh,
            0,
            Options {
                weak_continuity: Some(WeakContinuityLimits {
                    absolute_m3_s: 1e-8,
                    relative: 1e-7,
                }),
                ..options()
            },
            || false,
        )
        .unwrap()
        .with_traction_faces(&faces(mesh), || false)
        .unwrap()
    } else {
        model(mesh)
    };
    if std::env::var_os("HEART_P2_BACKFLOW").is_some() {
        let inlet: Vec<_> = faces(mesh)
            .into_iter()
            .filter(|&i| mesh.boundary_faces()[i].outward_normal()[0] < 0.)
            .collect();
        base.with_backflow_stabilization(&inlet, 0.2, || false)
            .unwrap()
    } else {
        base
    }
}
fn advance<'a, 'm>(model: &'a Model<'m>, old: &tetra_p2::State<'a, 'm>) -> tetra_p2::State<'a, 'm> {
    let zero = vec![[0.; 3]; model.nodes_m().len()];
    let wall = vec![[0.; 3]; model.boundary_nodes().len()];
    let traction: Vec<_> = model
        .traction_faces()
        .iter()
        .map(|&i| {
            let face = &model.mesh().boundary_faces()[i];
            let pressure = if face.outward_normal()[0] < 0. {
                0.2
            } else {
                0.1
            };
            face.outward_normal().map(|n| -pressure * n)
        })
        .collect();
    model
        .trial_with_traction(
            old,
            0.01,
            Inputs {
                boundary_velocity: &wall,
                body_force: &zero,
            },
            &traction,
            if model.backflow_faces().is_empty() {
                Mode::Stokes
            } else {
                Mode::Nonlinear(NonlinearOptions {
                    maximum_solves: 20,
                    ..Default::default()
                })
            },
            || false,
        )
        .unwrap()
        .commit()
}
fn set_f64(bytes: &mut [u8], offset: usize, value: f64) {
    bytes[offset..offset + 8].copy_from_slice(&value.to_le_bytes());
}

#[test]
fn continuity_layout_preserves_limits_with_and_without_backflow() {
    fn make(mesh: &TetrahedralMesh, limits: WeakContinuityLimits, backflow: bool) -> Model<'_> {
        let base = Model::new(
            mesh,
            0,
            Options {
                weak_continuity: Some(limits),
                ..options()
            },
            || false,
        )
        .unwrap()
        .with_traction_faces(&faces(mesh), || false)
        .unwrap();
        if backflow {
            let inlet: Vec<_> = faces(mesh)
                .into_iter()
                .filter(|&i| mesh.boundary_faces()[i].outward_normal()[0] < 0.)
                .collect();
            base.with_backflow_stabilization(&inlet, 0.2, || false)
                .unwrap()
        } else {
            base
        }
    }
    let mesh = mesh();
    let limits = WeakContinuityLimits {
        absolute_m3_s: 1e-8,
        relative: 1e-7,
    };
    for backflow in [false, true] {
        let configured = make(&mesh, limits, backflow);
        let zero = vec![[0.; 3]; configured.nodes_m().len()];
        let state = configured.initialize(&zero, 0.).unwrap();
        let state_bytes = state.checkpoint_state(|| false).unwrap();
        let layout = configured.checkpoint_layout(|| false).unwrap();
        assert_eq!(&layout[..8], b"HEMOP2L3");
        let rebuilt =
            mesh_from_checkpoint_layout(&layout, VolumeLimits::default(), || false).unwrap();
        let rebound = make(&rebuilt, limits, backflow);
        assert_eq!(rebound.options().weak_continuity, Some(limits));
        assert!(
            rebound
                .checkpoint_restore(&layout, &state_bytes, || false)
                .is_ok()
        );
        let mismatch = model(&rebuilt);
        assert!(matches!(
            mismatch.checkpoint_restore(&layout, &state_bytes, || false),
            Err(Error::InvalidInput("P2 checkpoint layout"))
        ));
        let mut invalid = layout.clone();
        set_f64(&mut invalid, 80, f64::NAN);
        assert!(mesh_from_checkpoint_layout(&invalid, VolumeLimits::default(), || false).is_err());
        assert!(
            rebound
                .checkpoint_restore(&invalid, &state_bytes, || false)
                .is_err()
        );
        for (absolute, relative) in [(0., 0.), (1e-8, -1.), (1e-8, f64::INFINITY)] {
            let mut invalid = layout.clone();
            set_f64(&mut invalid, 80, absolute);
            set_f64(&mut invalid, 88, relative);
            assert!(
                mesh_from_checkpoint_layout(&invalid, VolumeLimits::default(), || false).is_err()
            );
        }
        assert!(
            mesh_from_checkpoint_layout(
                &layout[..layout.len() - 1],
                VolumeLimits::default(),
                || false
            )
            .is_err()
        );
    }
    assert_eq!(
        &model(&mesh).checkpoint_layout(|| false).unwrap()[..8],
        b"HEMOP2L1"
    );
}

#[test]
fn continuity_gate_rejects_a_solve_without_changing_the_old_state() {
    let mesh = mesh();
    let strict = Model::new(
        &mesh,
        0,
        Options {
            weak_continuity: Some(WeakContinuityLimits {
                absolute_m3_s: 1e-100,
                relative: 0.,
            }),
            ..options()
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(&faces(&mesh), || false)
    .unwrap();
    let zero = vec![[0.; 3]; strict.nodes_m().len()];
    let initial = strict.initialize(&zero, 0.).unwrap();
    let old = initial.checkpoint_state(|| false).unwrap();
    let wall = vec![[0.; 3]; strict.boundary_nodes().len()];
    let traction: Vec<_> = strict
        .traction_faces()
        .iter()
        .map(|&face| {
            let normal = mesh.boundary_faces()[face].outward_normal();
            normal.map(|n| -if normal[0] < 0. { 0.2 } else { 0.1 } * n)
        })
        .collect();
    let result = strict.trial_with_traction(
        &initial,
        0.01,
        Inputs {
            boundary_velocity: &wall,
            body_force: &zero,
        },
        &traction,
        Mode::Stokes,
        || false,
    );
    assert!(matches!(
        result,
        Err(Error::Numerical("P2 weak continuity acceptance"))
    ));
    assert_eq!(initial.checkpoint_state(|| false).unwrap(), old);
    let permitted = Model::new(
        &mesh,
        0,
        Options {
            weak_continuity: Some(WeakContinuityLimits {
                absolute_m3_s: 1e-8,
                relative: 1e-7,
            }),
            ..options()
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(&faces(&mesh), || false)
    .unwrap();
    let initial = permitted.initialize(&zero, 0.).unwrap();
    let _accepted = advance(&permitted, &initial);
}

#[test]
fn backflow_layout_preserves_configuration_and_restart() {
    let mesh = mesh();
    let inlet: Vec<_> = faces(&mesh)
        .into_iter()
        .filter(|&i| mesh.boundary_faces()[i].outward_normal()[0] < 0.)
        .collect();
    let configured = model(&mesh)
        .with_backflow_stabilization(&inlet, 0.2, || false)
        .unwrap();
    let zero = vec![[0.; 3]; configured.nodes_m().len()];
    let initial = configured.initialize(&zero, 0.).unwrap();
    let evolve = |model: &Model<'_>, state: &tetra_p2::State<'_, '_>| {
        let wall = vec![[0.; 3]; model.boundary_nodes().len()];
        let body = vec![[0.; 3]; model.nodes_m().len()];
        let traction: Vec<_> = model
            .traction_faces()
            .iter()
            .map(|&i| {
                let normal = model.mesh().boundary_faces()[i].outward_normal();
                normal.map(|n| -if normal[0] < 0. { 0.2 } else { 0.1 } * n)
            })
            .collect();
        let trial = model
            .trial_with_traction(
                state,
                0.01,
                Inputs {
                    boundary_velocity: &wall,
                    body_force: &body,
                },
                &traction,
                Mode::Nonlinear(NonlinearOptions {
                    maximum_solves: 20,
                    ..Default::default()
                }),
                || false,
            )
            .unwrap();
        (
            trial.state().checkpoint_state(|| false).unwrap(),
            trial.state().velocity_m_s().to_vec(),
        )
    };
    let (first_bytes, first_velocity) = evolve(&configured, &initial);
    let layout = configured.checkpoint_layout(|| false).unwrap();
    assert_eq!(&layout[..8], b"HEMOP2L2");
    assert_eq!(
        &model(&mesh).checkpoint_layout(|| false).unwrap()[..8],
        b"HEMOP2L1"
    );
    let reconstructed =
        mesh_from_checkpoint_layout(&layout, VolumeLimits::default(), || false).unwrap();
    let fresh = model(&reconstructed)
        .with_backflow_stabilization(&inlet, 0.2, || false)
        .unwrap();
    let restored = fresh
        .checkpoint_restore(&layout, &first_bytes, || false)
        .unwrap();
    assert_eq!(restored.velocity_m_s(), first_velocity);
    let original_restored = configured
        .checkpoint_restore(&layout, &first_bytes, || false)
        .unwrap();
    assert_eq!(
        evolve(&fresh, &restored).0,
        evolve(&configured, &original_restored).0
    );
    let wrong = model(&reconstructed)
        .with_backflow_stabilization(&inlet, 0.3, || false)
        .unwrap();
    assert!(matches!(
        wrong.checkpoint_restore(&layout, &first_bytes, || false),
        Err(Error::InvalidInput("P2 checkpoint layout"))
    ));
    let outlet: Vec<_> = faces(&reconstructed)
        .into_iter()
        .filter(|&i| reconstructed.boundary_faces()[i].outward_normal()[0] > 0.)
        .collect();
    let wrong_faces = model(&reconstructed)
        .with_backflow_stabilization(&outlet, 0.2, || false)
        .unwrap();
    assert!(matches!(
        wrong_faces.checkpoint_restore(&layout, &first_bytes, || false),
        Err(Error::InvalidInput("P2 checkpoint layout"))
    ));
    let mut invalid_coefficient = layout.clone();
    set_f64(&mut invalid_coefficient, 72, 0.);
    assert!(
        mesh_from_checkpoint_layout(&invalid_coefficient, VolumeLimits::default(), || false)
            .is_err()
    );
    assert!(
        fresh
            .checkpoint_restore(&invalid_coefficient, &first_bytes, || false)
            .is_err()
    );
    assert!(
        mesh_from_checkpoint_layout(&layout[..layout.len() - 1], VolumeLimits::default(), || {
            false
        })
        .is_err()
    );
}
#[test]
fn moved_mesh_and_residual_restart_exactly_and_reject_bad_inputs() {
    let mesh = mesh();
    let original = model(&mesh);
    let zero = vec![[0.; 3]; original.nodes_m().len()];
    let initial = original.initialize(&zero, 0.).unwrap();
    let initial_layout = original.checkpoint_layout(|| false).unwrap();
    let empty = initial.checkpoint_state(|| false).unwrap();
    let empty_restored = original
        .checkpoint_restore(&initial_layout, &empty, || false)
        .unwrap();
    assert!(empty_restored.momentum_residual_n().is_none());
    let wall = vec![[0.; 3]; original.boundary_nodes().len()];
    let traction: Vec<_> = original
        .traction_faces()
        .iter()
        .map(|&face| {
            let normal = mesh.boundary_faces()[face].outward_normal();
            normal.map(|n| -0.1 * n)
        })
        .collect();
    let candidate = original
        .trial_with_traction(
            &initial,
            0.01,
            Inputs {
                boundary_velocity: &wall,
                body_force: &zero,
            },
            &traction,
            Mode::Stokes,
            || false,
        )
        .unwrap();
    let candidate_bytes = candidate.state().checkpoint_state(|| false).unwrap();
    assert_eq!(
        original
            .checkpoint_restore(&initial_layout, &candidate_bytes, || false)
            .unwrap()
            .time_s(),
        0.01
    );
    assert_eq!(initial.time_s(), 0.);
    let split = advance(&original, &initial);
    assert!(split.momentum_residual_n().is_some());
    assert!(
        split
            .velocity_m_s()
            .iter()
            .flatten()
            .any(|x| x.abs() > 1e-6)
    );
    let full = advance(&original, &split);
    let layout = original.checkpoint_layout(|| false).unwrap();
    let state = split.checkpoint_state(|| false).unwrap();
    assert_eq!(layout, original.checkpoint_layout(|| false).unwrap());
    let reconstructed =
        mesh_from_checkpoint_layout(&layout, VolumeLimits::default(), || false).unwrap();
    assert_eq!(reconstructed.vertices_m(), mesh.vertices_m());
    assert_eq!(reconstructed.cells(), mesh.cells());
    let fresh = model(&reconstructed);
    let restored = fresh.checkpoint_restore(&layout, &state, || false).unwrap();
    assert_eq!(restored.time_s().to_bits(), split.time_s().to_bits());
    assert_eq!(restored.velocity_m_s(), split.velocity_m_s());
    assert_eq!(restored.pressure_pa(), split.pressure_pa());
    assert_eq!(restored.momentum_residual_n(), split.momentum_residual_n());
    assert_eq!(restored.checkpoint_state(|| false).unwrap(), state);
    let resumed = advance(&fresh, &restored);
    assert_eq!(
        resumed.checkpoint_state(|| false).unwrap(),
        full.checkpoint_state(|| false).unwrap()
    );
    let altered = Model::new(
        &reconstructed,
        0,
        Options {
            density_kg_m3: 2.,
            ..options()
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(&faces(&reconstructed), || false)
    .unwrap();
    assert!(matches!(
        altered.checkpoint_restore(&layout, &state, || false),
        Err(Error::InvalidInput("P2 checkpoint layout"))
    ));
    let wrong_form = Model::new(
        &reconstructed,
        0,
        Options {
            viscous_form: ViscousForm::SymmetricGradient,
            ..options()
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(&faces(&reconstructed), || false)
    .unwrap();
    assert!(matches!(
        wrong_form.checkpoint_restore(&layout, &state, || false),
        Err(Error::InvalidInput("P2 checkpoint layout"))
    ));
    let kinetic = Model::new(&reconstructed, 0, options(), || false)
        .unwrap()
        .with_traction_faces(&faces(&reconstructed), || false)
        .unwrap()
        .with_kinetic_pressure_faces(&faces(&reconstructed)[..1], || false)
        .unwrap();
    assert!(matches!(
        kinetic.checkpoint_restore(&layout, &state, || false),
        Err(Error::InvalidInput("P2 checkpoint layout"))
    ));
    let kinetic_state = kinetic.initialize(&zero, 0.).unwrap();
    let k_layout = kinetic.checkpoint_layout(|| false).unwrap();
    assert!(
        kinetic
            .checkpoint_restore(
                &k_layout,
                &kinetic_state.checkpoint_state(|| false).unwrap(),
                || false
            )
            .is_ok()
    );
    let mut wrong_layout = layout.clone();
    wrong_layout[177 + 24 * mesh.vertices_m().len() + 16 * mesh.cells().len()] ^= 1;
    assert!(matches!(
        fresh.checkpoint_restore(&wrong_layout, &state, || false),
        Err(Error::InvalidInput("P2 checkpoint layout"))
    ));
    assert!(
        mesh_from_checkpoint_layout(&layout[..layout.len() - 1], VolumeLimits::default(), || {
            false
        })
        .is_err()
    );
    let mut bad_mesh = layout.clone();
    let p = 177 + 24 * mesh.vertices_m().len();
    bad_mesh[p..p + 4].copy_from_slice(&999u32.to_le_bytes());
    assert!(mesh_from_checkpoint_layout(&bad_mesh, VolumeLimits::default(), || false).is_err());
    assert!(matches!(
        mesh_from_checkpoint_layout(
            &layout,
            VolumeLimits {
                maximum_vertices: 1,
                ..Default::default()
            },
            || false
        ),
        Err(Error::ResourceLimit("P2 checkpoint mesh limits"))
    ));
    let mut bad_count = layout.clone();
    bad_count[8..16].copy_from_slice(&40_001u64.to_le_bytes());
    assert!(matches!(
        mesh_from_checkpoint_layout(&bad_count, VolumeLimits::default(), || false),
        Err(Error::InvalidInput("P2 checkpoint layout counts"))
    ));
    assert!(matches!(
        fresh.checkpoint_restore(&layout, &state[..state.len() - 1], || false),
        Err(Error::InvalidInput("P2 checkpoint state length"))
    ));
    let mut trailing = state.clone();
    trailing.push(0);
    assert!(matches!(
        fresh.checkpoint_restore(&layout, &trailing, || false),
        Err(Error::InvalidInput("P2 checkpoint state length"))
    ));
    let mut bad_time = state.clone();
    set_f64(&mut bad_time, 32, f64::NAN);
    assert!(matches!(
        fresh.checkpoint_restore(&layout, &bad_time, || false),
        Err(Error::InvalidInput("P2 initial state"))
    ));
    let mut bad_velocity = state.clone();
    set_f64(&mut bad_velocity, 40, f64::INFINITY);
    assert!(matches!(
        fresh.checkpoint_restore(&layout, &bad_velocity, || false),
        Err(Error::InvalidInput("P2 initial state"))
    ));
    let mut bad_residual = state.clone();
    let offset = 40 + 24 * original.nodes_m().len() + 8 * mesh.vertices_m().len();
    set_f64(&mut bad_residual, offset, f64::NAN);
    assert!(matches!(
        fresh.checkpoint_restore(&layout, &bad_residual, || false),
        Err(Error::InvalidInput("P2 initial momentum residual"))
    ));
    // The uncondensed residual cannot be authenticated or reconstructed without its forcing history.
    let mut forged = state.clone();
    set_f64(&mut forged, offset, 123.);
    assert_eq!(
        fresh
            .checkpoint_restore(&layout, &forged, || false)
            .unwrap()
            .momentum_residual_n()
            .unwrap()[0][0],
        123.
    );
    assert!(matches!(
        mesh_from_checkpoint_layout(&layout, VolumeLimits::default(), || true),
        Err(Error::Cancelled)
    ));
    assert!(matches!(
        fresh.checkpoint_restore(&layout, &state, || true),
        Err(Error::Cancelled)
    ));
    let polls = Cell::new(0);
    let interrupted = fresh.checkpoint_restore(&layout, &state, || {
        polls.set(polls.get() + 1);
        polls.get() > 3
    });
    assert!(matches!(interrupted, Err(Error::Cancelled)));
    assert_eq!(split.checkpoint_state(|| false).unwrap(), state);
    eprintln!(
        "p2_layout_bytes={} state_bytes={} velocity_nodes={} split_time_s={:.17e}",
        layout.len(),
        state.len(),
        original.nodes_m().len(),
        split.time_s()
    );
}

#[test]
fn p2_checkpoint_process_fixture() {
    let Ok(role) = std::env::var("HEART_P2_RESTART_CHILD") else {
        return;
    };
    let dir = std::path::PathBuf::from(std::env::var_os("HEART_P2_RESTART_DIR").unwrap());
    match role.as_str() {
        "writer" => {
            let mesh = mesh();
            let model = child_model(&mesh);
            let zero = vec![[0.; 3]; model.nodes_m().len()];
            let initial = model.initialize(&zero, 0.).unwrap();
            let split = advance(&model, &initial);
            let full = advance(&model, &split);
            std::fs::write(
                dir.join("layout.bin"),
                model.checkpoint_layout(|| false).unwrap(),
            )
            .unwrap();
            std::fs::write(
                dir.join("split.bin"),
                split.checkpoint_state(|| false).unwrap(),
            )
            .unwrap();
            std::fs::write(
                dir.join("uninterrupted.bin"),
                full.checkpoint_state(|| false).unwrap(),
            )
            .unwrap();
        }
        "reader" => {
            let layout = std::fs::read(dir.join("layout.bin")).unwrap();
            let data = std::fs::read(dir.join("split.bin")).unwrap();
            let mesh =
                mesh_from_checkpoint_layout(&layout, VolumeLimits::default(), || false).unwrap();
            let model = child_model(&mesh);
            let split = model.checkpoint_restore(&layout, &data, || false).unwrap();
            let resumed = advance(&model, &split);
            std::fs::write(
                dir.join("resumed.bin"),
                resumed.checkpoint_state(|| false).unwrap(),
            )
            .unwrap();
        }
        _ => panic!("unknown fixture role"),
    }
}
#[test]
fn p2_separate_process_restart_matches_uninterrupted_bytes() {
    let unique = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let dir = std::env::temp_dir().join(format!(
        "heart-p2-checkpoint-{}-{unique}",
        std::process::id()
    ));
    std::fs::create_dir(&dir).unwrap();
    for role in ["writer", "reader"] {
        let result = std::process::Command::new(std::env::current_exe().unwrap())
            .args(["--exact", "p2_checkpoint_process_fixture", "--nocapture"])
            .env("HEART_P2_RESTART_CHILD", role)
            .env("HEART_P2_RESTART_DIR", &dir)
            .output()
            .unwrap();
        assert!(
            result.status.success(),
            "{role}: {}",
            String::from_utf8_lossy(&result.stderr)
        );
    }
    let full = std::fs::read(dir.join("uninterrupted.bin")).unwrap();
    let resumed = std::fs::read(dir.join("resumed.bin")).unwrap();
    assert_eq!(full, resumed);
    eprintln!("p2_separate_process_final_bytes={}", resumed.len());
    std::fs::remove_dir_all(dir).unwrap();
}

#[test]
fn p2_continuity_separate_process_restart_matches_uninterrupted_bytes() {
    for backflow in [false, true] {
        let unique = std::time::SystemTime::now()
            .duration_since(std::time::UNIX_EPOCH)
            .unwrap()
            .as_nanos();
        let dir = std::env::temp_dir().join(format!(
            "heart-p2-continuity-{}-{unique}",
            std::process::id()
        ));
        std::fs::create_dir(&dir).unwrap();
        for role in ["writer", "reader"] {
            let mut command = std::process::Command::new(std::env::current_exe().unwrap());
            command
                .args(["--exact", "p2_checkpoint_process_fixture", "--nocapture"])
                .env("HEART_P2_RESTART_CHILD", role)
                .env("HEART_P2_RESTART_DIR", &dir)
                .env("HEART_P2_CONTINUITY", "1");
            if backflow {
                command.env("HEART_P2_BACKFLOW", "1");
            }
            let result = command.output().unwrap();
            assert!(
                result.status.success(),
                "{role}: {}",
                String::from_utf8_lossy(&result.stderr)
            );
        }
        assert_eq!(
            std::fs::read(dir.join("uninterrupted.bin")).unwrap(),
            std::fs::read(dir.join("resumed.bin")).unwrap()
        );
        assert_eq!(
            &std::fs::read(dir.join("layout.bin")).unwrap()[..8],
            b"HEMOP2L3"
        );
        std::fs::remove_dir_all(dir).unwrap();
    }
}

#[test]
fn p2_backflow_separate_process_restart_matches_uninterrupted_bytes() {
    let unique = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let dir = std::env::temp_dir().join(format!(
        "heart-p2-backflow-checkpoint-{}-{unique}",
        std::process::id()
    ));
    std::fs::create_dir(&dir).unwrap();
    for role in ["writer", "reader"] {
        let result = std::process::Command::new(std::env::current_exe().unwrap())
            .args(["--exact", "p2_checkpoint_process_fixture", "--nocapture"])
            .env("HEART_P2_RESTART_CHILD", role)
            .env("HEART_P2_RESTART_DIR", &dir)
            .env("HEART_P2_BACKFLOW", "1")
            .output()
            .unwrap();
        assert!(
            result.status.success(),
            "{role}: {}",
            String::from_utf8_lossy(&result.stderr)
        );
    }
    assert_eq!(
        &std::fs::read(dir.join("layout.bin")).unwrap()[..8],
        b"HEMOP2L2"
    );
    assert_eq!(
        std::fs::read(dir.join("uninterrupted.bin")).unwrap(),
        std::fs::read(dir.join("resumed.bin")).unwrap()
    );
    std::fs::remove_dir_all(dir).unwrap();
}
