use hemo_core::Error;
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{
    dynamics::FixedDof,
    hyperelastic::{
        Material,
        dynamics::{Acceptance, DynamicBody, State, checkpoint::RestoreTolerance},
        static_solve::Options,
    },
};
use std::cell::Cell;

fn mesh() -> TetrahedralMesh {
    TetrahedralMesh::new(
        vec![
            Point3::new(0., 0., 0.),
            Point3::new(1., 0., 0.),
            Point3::new(0., 1., 0.),
            Point3::new(0., 0., 1.),
        ],
        vec![[0, 1, 2, 3]],
        Default::default(),
        || false,
    )
    .unwrap()
}
fn constraints() -> Vec<FixedDof> {
    (0..4)
        .flat_map(|vertex| {
            (0..3).filter_map(move |axis| {
                if vertex == 1 && axis == 0 {
                    None
                } else {
                    Some(FixedDof { vertex, axis })
                }
            })
        })
        .collect()
}
fn options() -> Options {
    Options {
        relative_tolerance: 0.,
        absolute_tolerance_n: 1e-7,
        linear_relative_tolerance: 1e-8,
        ..Default::default()
    }
}
fn body<'a>(mesh: &'a TetrahedralMesh, density: f64) -> DynamicBody<'a> {
    DynamicBody::new(
        mesh,
        Material {
            young_modulus_pa: 1e6,
            poisson_ratio: 0.3,
        },
        density,
        &constraints(),
        options(),
        || false,
    )
    .unwrap()
}
fn advance<'a, 'b>(mut state: State<'a, 'b>, begin: usize, end: usize) -> State<'a, 'b> {
    for i in begin..end {
        let mut force = vec![[0.; 3]; 4];
        force[1][0] = 0.5 + 0.1 * (i as f64 * 0.2).sin();
        state = state
            .trial_step(0.001, &force, || false)
            .unwrap()
            .commit(Acceptance {
                relative_energy_residual: 1e-3,
                absolute_energy_residual_j: 1e-10,
            })
            .unwrap();
    }
    state
}
fn tol() -> RestoreTolerance {
    RestoreTolerance {
        absolute_force_n: 1e-6,
        relative_force: 1e-8,
    }
}
fn set_f64(bytes: &mut [u8], offset: usize, value: f64) {
    bytes[offset..offset + 8].copy_from_slice(&value.to_le_bytes());
}

#[test]
fn checkpoint_layout_binds_material_constraints_geometry_and_solver_limits() {
    let mesh = mesh();
    let original = body(&mesh, 1000.);
    let zero = vec![[0.; 3]; 4];
    let state = original
        .initial_state(&zero, &zero, &zero, || false)
        .unwrap();
    let layout = original.checkpoint_layout(|| false).unwrap();
    let bytes = state.checkpoint_state(|| false).unwrap();
    let material = Material {
        young_modulus_pa: 1e6,
        poisson_ratio: 0.3,
    };
    let base = options();
    let mut variants = Vec::new();
    let mut x = base;
    x.relative_tolerance = 1e-9;
    variants.push(x);
    let mut x = base;
    x.absolute_tolerance_n *= 2.;
    variants.push(x);
    let mut x = base;
    x.linear_relative_tolerance *= 2.;
    variants.push(x);
    let mut x = base;
    x.limits.minimum_jacobian *= 2.;
    variants.push(x);
    let mut x = base;
    x.limits.maximum_vertices += 1;
    variants.push(x);
    let mut x = base;
    x.limits.maximum_cells += 1;
    variants.push(x);
    let mut x = base;
    x.maximum_newton_iterations += 1;
    variants.push(x);
    let mut x = base;
    x.maximum_linear_iterations += 1;
    variants.push(x);
    let mut x = base;
    x.maximum_backtracks += 1;
    variants.push(x);
    let mut x = base;
    x.maximum_cell_applications += 1;
    variants.push(x);
    for options in variants {
        let changed =
            DynamicBody::new(&mesh, material, 1000., &constraints(), options, || false).unwrap();
        assert!(matches!(
            changed.checkpoint_restore(&layout, &bytes, tol(), || false),
            Err(Error::InvalidInput(
                "hyperelastic dynamic checkpoint layout"
            ))
        ));
    }
    let changed_material = DynamicBody::new(
        &mesh,
        Material {
            young_modulus_pa: 1.1e6,
            ..material
        },
        1000.,
        &constraints(),
        base,
        || false,
    )
    .unwrap();
    assert!(
        changed_material
            .checkpoint_restore(&layout, &bytes, tol(), || false)
            .is_err()
    );
    let mut fewer_constraints = constraints();
    fewer_constraints.pop();
    let changed_constraints =
        DynamicBody::new(&mesh, material, 1000., &fewer_constraints, base, || false).unwrap();
    assert!(
        changed_constraints
            .checkpoint_restore(&layout, &bytes, tol(), || false)
            .is_err()
    );
    let changed_mesh = TetrahedralMesh::new(
        vec![
            Point3::new(0., 0., 0.),
            Point3::new(1., 0., 0.),
            Point3::new(0., 1., 0.),
            Point3::new(0., 0., 1.2),
        ],
        vec![[0, 1, 2, 3]],
        Default::default(),
        || false,
    )
    .unwrap();
    let changed_geometry = body(&changed_mesh, 1000.);
    assert!(
        changed_geometry
            .checkpoint_restore(&layout, &bytes, tol(), || false)
            .is_err()
    );
}

#[test]
fn checkpoint_process_fixture() {
    let Ok(role) = std::env::var("HEART_HYPERELASTIC_RESTART_CHILD") else {
        return;
    };
    let directory =
        std::path::PathBuf::from(std::env::var_os("HEART_HYPERELASTIC_RESTART_DIR").unwrap());
    let mesh = mesh();
    let body = body(&mesh, 1000.);
    match role.as_str() {
        "writer" => {
            let zero = vec![[0.; 3]; 4];
            let mut displacement = zero.clone();
            displacement[1][0] = 0.001;
            let start = body
                .initial_state(&displacement, &zero, &zero, || false)
                .unwrap();
            let split = advance(start.clone(), 0, 7);
            let full = advance(start, 0, 20);
            std::fs::write(
                directory.join("layout.bin"),
                body.checkpoint_layout(|| false).unwrap(),
            )
            .unwrap();
            std::fs::write(
                directory.join("split.bin"),
                split.checkpoint_state(|| false).unwrap(),
            )
            .unwrap();
            std::fs::write(
                directory.join("uninterrupted.bin"),
                full.checkpoint_state(|| false).unwrap(),
            )
            .unwrap();
        }
        "reader" => {
            let layout = std::fs::read(directory.join("layout.bin")).unwrap();
            let bytes = std::fs::read(directory.join("split.bin")).unwrap();
            let restored = body
                .checkpoint_restore(&layout, &bytes, tol(), || false)
                .unwrap();
            let resumed = advance(restored, 7, 20);
            std::fs::write(
                directory.join("resumed.bin"),
                resumed.checkpoint_state(|| false).unwrap(),
            )
            .unwrap();
        }
        _ => panic!("unknown fixture role"),
    }
}

#[test]
fn separate_process_checkpoint_restart_matches_uninterrupted_bytes() {
    let unique = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let directory = std::env::temp_dir().join(format!(
        "heart-hyperelastic-checkpoint-{}-{unique}",
        std::process::id()
    ));
    std::fs::create_dir(&directory).unwrap();
    for role in ["writer", "reader"] {
        let result = std::process::Command::new(std::env::current_exe().unwrap())
            .args(["--exact", "checkpoint_process_fixture", "--nocapture"])
            .env("HEART_HYPERELASTIC_RESTART_CHILD", role)
            .env("HEART_HYPERELASTIC_RESTART_DIR", &directory)
            .output()
            .unwrap();
        assert!(
            result.status.success(),
            "{role}: {}",
            String::from_utf8_lossy(&result.stderr)
        );
    }
    let uninterrupted = std::fs::read(directory.join("uninterrupted.bin")).unwrap();
    let resumed = std::fs::read(directory.join("resumed.bin")).unwrap();
    assert_eq!(resumed, uninterrupted);
    eprintln!("separate_process_final_state_bytes={}", resumed.len());
    std::fs::remove_dir_all(directory).unwrap();
}

#[test]
fn committed_state_round_trips_exactly_and_resumes_with_force_history() {
    let mesh = mesh();
    let b = body(&mesh, 1000.);
    let zero = vec![[0.; 3]; 4];
    let mut displacement = zero.clone();
    displacement[1][0] = 0.001;
    let start = b
        .initial_state(&displacement, &zero, &zero, || false)
        .unwrap();
    let uninterrupted = advance(start.clone(), 0, 20);
    let split = advance(start, 0, 7);
    let layout = b.checkpoint_layout(|| false).unwrap();
    let snapshot = split.checkpoint_state(|| false).unwrap();
    assert_eq!(layout, b.checkpoint_layout(|| false).unwrap());
    assert_eq!(snapshot, split.checkpoint_state(|| false).unwrap());
    let fresh_body = body(&mesh, 1000.);
    let restored = fresh_body
        .checkpoint_restore(&layout, &snapshot, tol(), || false)
        .unwrap();
    assert_eq!(restored.time_s().to_bits(), split.time_s().to_bits());
    assert_eq!(restored.displacement_m(), split.displacement_m());
    assert_eq!(restored.velocity_m_s(), split.velocity_m_s());
    assert_eq!(restored.acceleration_m_s2(), split.acceleration_m_s2());
    assert_eq!(restored.force_n(), split.force_n());
    assert_eq!(
        restored.kinetic_energy_j().to_bits(),
        split.kinetic_energy_j().to_bits()
    );
    assert_eq!(
        restored.strain_energy_j().to_bits(),
        split.strain_energy_j().to_bits()
    );
    assert_eq!(restored.checkpoint_state(|| false).unwrap(), snapshot);
    let resumed = advance(restored, 7, 20);
    assert_eq!(
        resumed.checkpoint_state(|| false).unwrap(),
        uninterrupted.checkpoint_state(|| false).unwrap()
    );
    eprintln!(
        "layout_bytes={} state_bytes={} split_time_s={:.17e}",
        layout.len(),
        snapshot.len(),
        split.time_s()
    );
}

#[test]
fn rejects_mismatched_templates_and_inconsistent_or_truncated_state() {
    let mesh = mesh();
    let b = body(&mesh, 1000.);
    let zero = vec![[0.; 3]; 4];
    let mut displacement = zero.clone();
    displacement[1][0] = 0.001;
    let initial = b
        .initial_state(&displacement, &zero, &zero, || false)
        .unwrap();
    let split = advance(initial, 0, 3);
    let layout = b.checkpoint_layout(|| false).unwrap();
    let snapshot = split.checkpoint_state(|| false).unwrap();
    let altered_body = body(&mesh, 1100.);
    assert!(matches!(
        altered_body.checkpoint_restore(&layout, &snapshot, tol(), || false),
        Err(Error::InvalidInput(
            "hyperelastic dynamic checkpoint layout"
        ))
    ));
    let mut bad_layout = layout.clone();
    bad_layout[40] ^= 1;
    assert!(matches!(
        b.checkpoint_restore(&bad_layout, &snapshot, tol(), || false),
        Err(Error::InvalidInput(
            "hyperelastic dynamic checkpoint layout"
        ))
    ));
    assert!(matches!(
        b.checkpoint_restore(&layout, &snapshot[..snapshot.len() - 1], tol(), || false),
        Err(Error::InvalidInput(
            "hyperelastic dynamic checkpoint length"
        ))
    ));
    let mut trailing = snapshot.clone();
    trailing.push(0);
    assert!(matches!(
        b.checkpoint_restore(&layout, &trailing, tol(), || false),
        Err(Error::InvalidInput(
            "hyperelastic dynamic checkpoint length"
        ))
    ));
    let mut header = snapshot.clone();
    header[0] ^= 1;
    assert!(matches!(
        b.checkpoint_restore(&layout, &header, tol(), || false),
        Err(Error::InvalidInput(
            "hyperelastic dynamic checkpoint header"
        ))
    ));
    let mut time = snapshot.clone();
    set_f64(&mut time, 16, -1.);
    assert!(matches!(
        b.checkpoint_restore(&layout, &time, tol(), || false),
        Err(Error::InvalidInput(
            "hyperelastic dynamic checkpoint scalar"
        ))
    ));
    // These raw components are not authenticated or protected from rollback.
    let mut forged_time = snapshot.clone();
    set_f64(&mut forged_time, 16, 0.);
    assert_eq!(
        b.checkpoint_restore(&layout, &forged_time, tol(), || false)
            .unwrap()
            .time_s(),
        0.
    );
    let mut nonfinite = snapshot.clone();
    set_f64(&mut nonfinite, 40, f64::NAN);
    assert!(matches!(
        b.checkpoint_restore(&layout, &nonfinite, tol(), || false),
        Err(Error::InvalidInput("hyperelastic dynamic field"))
    ));
    let mut fixed = snapshot.clone();
    set_f64(&mut fixed, 40, 1e-5);
    assert!(matches!(
        b.checkpoint_restore(&layout, &fixed, tol(), || false),
        Err(Error::InvalidInput(
            "hyperelastic dynamic checkpoint fixed state"
        ))
    ));
    let mut energy = snapshot.clone();
    set_f64(&mut energy, 24, 123.);
    assert!(matches!(
        b.checkpoint_restore(&layout, &energy, tol(), || false),
        Err(Error::InvalidInput(
            "hyperelastic dynamic checkpoint energy"
        ))
    ));
    let mut acceleration = snapshot.clone();
    set_f64(&mut acceleration, 40 + 2 * 4 * 24 + 24, 1e9);
    assert!(matches!(
        b.checkpoint_restore(&layout, &acceleration, tol(), || false),
        Err(Error::InvalidInput(
            "hyperelastic dynamic checkpoint force balance"
        ))
    ));
    assert!(matches!(
        b.checkpoint_restore(
            &layout,
            &snapshot,
            RestoreTolerance {
                absolute_force_n: 0.,
                relative_force: 0.
            },
            || false
        ),
        Err(Error::InvalidInput(
            "hyperelastic dynamic checkpoint tolerance"
        ))
    ));
    assert!(matches!(
        b.checkpoint_restore(&layout, &snapshot, tol(), || true),
        Err(Error::Cancelled)
    ));
    assert!(matches!(
        split.checkpoint_state(|| true),
        Err(Error::Cancelled)
    ));
    let polls = Cell::new(0usize);
    let interrupted = b.checkpoint_restore(&layout, &snapshot, tol(), || {
        polls.set(polls.get() + 1);
        polls.get() > 3
    });
    assert!(matches!(interrupted, Err(Error::Cancelled)));
    assert_eq!(split.checkpoint_state(|| false).unwrap(), snapshot);
}
