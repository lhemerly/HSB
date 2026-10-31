mod common;
use hemo_core::{Error, Time, boundary::FlowRestriction, uom::si::time::second};
use hemo_coupling::Circulation;

fn advance(mut c: Circulation, count: usize) -> Circulation {
    for _ in 0..count {
        c.advance(Time::new::<second>(0.0001)).unwrap();
    }
    c
}
fn set_f64(bytes: &mut [u8], offset: usize, value: f64) {
    bytes[offset..offset + 8].copy_from_slice(&value.to_le_bytes());
}

#[test]
fn circulation_checkpoint_process_fixture() {
    let Ok(role) = std::env::var("HEART_CIRCULATION_RESTART_CHILD") else {
        return;
    };
    let directory =
        std::path::PathBuf::from(std::env::var_os("HEART_CIRCULATION_RESTART_DIR").unwrap());
    let template = common::passive([90., 20.], 0.0001, false);
    match role.as_str() {
        "writer" => {
            let split = advance(template.clone(), 5);
            let full = advance(template, 12);
            std::fs::write(
                directory.join("layout.bin"),
                split.checkpoint_layout(|| false).unwrap(),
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
            let state = std::fs::read(directory.join("split.bin")).unwrap();
            let restored = template
                .checkpoint_restore(&layout, &state, || false)
                .unwrap();
            let resumed = advance(restored, 7);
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
fn circulation_separate_process_restart_matches_uninterrupted_bytes() {
    let unique = std::time::SystemTime::now()
        .duration_since(std::time::UNIX_EPOCH)
        .unwrap()
        .as_nanos();
    let directory = std::env::temp_dir().join(format!(
        "heart-circulation-checkpoint-{}-{unique}",
        std::process::id()
    ));
    std::fs::create_dir(&directory).unwrap();
    for role in ["writer", "reader"] {
        let result = std::process::Command::new(std::env::current_exe().unwrap())
            .args([
                "--exact",
                "circulation_checkpoint_process_fixture",
                "--nocapture",
            ])
            .env("HEART_CIRCULATION_RESTART_CHILD", role)
            .env("HEART_CIRCULATION_RESTART_DIR", &directory)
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
    eprintln!("separate_process_final_circulation_bytes={}", resumed.len());
    std::fs::remove_dir_all(directory).unwrap();
}
#[test]
fn circulation_state_resumes_exactly_and_rejects_invalid_templates() {
    let initial = common::passive([90., 20.], 0.0001, false);
    let full = advance(initial.clone(), 12);
    let split = advance(initial.clone(), 5);
    let layout = split.checkpoint_layout(|| false).unwrap();
    let bytes = split.checkpoint_state(|| false).unwrap();
    assert_eq!(layout, initial.checkpoint_layout(|| false).unwrap());
    assert_eq!(bytes, split.checkpoint_state(|| false).unwrap());
    let restored = initial
        .checkpoint_restore(&layout, &bytes, || false)
        .unwrap();
    assert_eq!(restored.checkpoint_state(|| false).unwrap(), bytes);
    assert_eq!(
        restored.time_seconds().to_bits(),
        split.time_seconds().to_bits()
    );
    assert_eq!(restored.volumes_m3(), split.volumes_m3());
    let resumed = advance(restored, 7);
    assert_eq!(
        resumed.checkpoint_state(|| false).unwrap(),
        full.checkpoint_state(|| false).unwrap()
    );
    let mut modified = initial.clone();
    modified
        .set_restriction(7, FlowRestriction::ResistanceMultiplier(2.))
        .unwrap();
    assert!(matches!(
        modified.checkpoint_restore(&layout, &bytes, || false),
        Err(Error::InvalidInput("circulation checkpoint layout"))
    ));
    let mut closed = initial.clone();
    closed.set_restriction(7, FlowRestriction::Closed).unwrap();
    let closed_layout = closed.checkpoint_layout(|| false).unwrap();
    assert_eq!(closed_layout.len() + 8, layout.len());
    let mut wrong_layout = layout.clone();
    wrong_layout[10] ^= 1;
    assert!(matches!(
        initial.checkpoint_restore(&wrong_layout, &bytes, || false),
        Err(Error::InvalidInput("circulation checkpoint layout"))
    ));
    assert!(
        initial
            .checkpoint_restore(&layout, &bytes[..bytes.len() - 1], || false)
            .is_err()
    );
    let mut trailing = bytes.clone();
    trailing.push(0);
    assert!(matches!(
        initial.checkpoint_restore(&layout, &trailing, || false),
        Err(Error::InvalidInput("circulation checkpoint length"))
    ));
    let mut header = bytes.clone();
    header[0] ^= 1;
    assert!(matches!(
        initial.checkpoint_restore(&layout, &header, || false),
        Err(Error::InvalidInput("circulation checkpoint header"))
    ));
    let mut bad_volume = bytes.clone();
    set_f64(&mut bad_volume, 24, -1.);
    assert!(matches!(
        initial.checkpoint_restore(&layout, &bad_volume, || false),
        Err(Error::Numerical("invalid coupled compartment volumes"))
    ));
    let mut bad_time = bytes.clone();
    set_f64(&mut bad_time, 24 + 2 * 8, -1.);
    assert!(matches!(
        initial.checkpoint_restore(&layout, &bad_time, || false),
        Err(Error::InvalidInput("network checkpoint time"))
    ));
    // Raw components do not authenticate or protect the saved time from rollback.
    let mut forged_time = bytes.clone();
    set_f64(&mut forged_time, 24 + 2 * 8, 0.);
    assert_eq!(
        initial
            .checkpoint_restore(&layout, &forged_time, || false)
            .unwrap()
            .time_seconds(),
        0.
    );
    let mut bad_area = bytes.clone();
    set_f64(&mut bad_area, 24 + 2 * 8 + 8, -1.);
    assert!(
        initial
            .checkpoint_restore(&layout, &bad_area, || false)
            .is_err()
    );
    assert!(matches!(
        initial.checkpoint_restore(&layout, &bytes, || true),
        Err(Error::Cancelled)
    ));
    assert_eq!(initial.time_seconds(), 0.);
    assert_eq!(split.checkpoint_state(|| false).unwrap(), bytes);
    eprintln!(
        "circulation_layout_bytes={} state_bytes={} split_time_s={:.17e}",
        layout.len(),
        bytes.len(),
        split.time_seconds()
    );
}

#[test]
fn asymmetric_chamber_timing_is_bound_to_checkpoint_template() {
    use hemo_coupling::{CirculationOptions, PortConnection};
    use hemo_solver_0d::circuit::{
        AsymmetricElastance, ClosedLoop, Compartment, Connection, PressureLaw,
    };
    let make = |relaxation_seconds| {
        let chamber = Compartment {
            unstressed_volume: common::volume(10.),
            pressure_law: PressureLaw::AsymmetricChamber {
                elastance: AsymmetricElastance {
                    minimum_pa_per_m3: hemo_core::PA_PER_MMHG * 1e6,
                    maximum_pa_per_m3: 2. * hemo_core::PA_PER_MMHG * 1e6,
                    period: Time::new::<second>(0.8),
                    start_seconds: 0.08,
                    contraction_seconds: 0.12,
                    relaxation_seconds,
                },
            },
        };
        let model = ClosedLoop::new(
            vec![chamber, common::vascular(200., 4.)],
            vec![Connection {
                from: 0,
                to: 1,
                forward_resistance: common::resistance(0.5),
                reverse_resistance: common::resistance(0.5),
            }],
        )
        .unwrap();
        Circulation::new(
            common::network(16, false, Default::default()),
            model,
            &[common::volume(90.), common::volume(280.)],
            vec![
                PortConnection {
                    network_node: 0,
                    compartment: 0,
                    vessel_to_compartment: common::resistance(0.2),
                    compartment_to_vessel: common::resistance(0.01),
                },
                PortConnection {
                    network_node: 1,
                    compartment: 1,
                    vessel_to_compartment: common::resistance(0.1),
                    compartment_to_vessel: common::resistance(0.4),
                },
            ],
            CirculationOptions {
                maximum_step: Time::new::<second>(0.0001),
                ..Default::default()
            },
        )
        .unwrap()
    };
    let original = make(0.28);
    let layout = original.checkpoint_layout(|| false).unwrap();
    let state = original.checkpoint_state(|| false).unwrap();
    assert!(
        original
            .checkpoint_restore(&layout, &state, || false)
            .is_ok()
    );
    let changed = make(0.30);
    assert_ne!(layout, changed.checkpoint_layout(|| false).unwrap());
    assert!(
        changed
            .checkpoint_restore(&layout, &state, || false)
            .is_err()
    );
}

#[test]
fn pending_external_coupling_is_preserved_and_not_armed() {
    use hemo_coupling::{CirculationOptions, PortConnection};
    use hemo_solver_0d::circuit::ClosedLoop;
    let circuit = Circulation::new_with_external_links(
        common::network(16, false, Default::default()),
        ClosedLoop::new_components(
            vec![common::vascular(100., 2.), common::vascular(200., 4.)],
            vec![],
        )
        .unwrap(),
        &[common::volume(100.), common::volume(200.)],
        vec![
            PortConnection {
                network_node: 0,
                compartment: 0,
                vessel_to_compartment: common::resistance(0.2),
                compartment_to_vessel: common::resistance(0.01),
            },
            PortConnection {
                network_node: 1,
                compartment: 0,
                vessel_to_compartment: common::resistance(0.1),
                compartment_to_vessel: common::resistance(0.4),
            },
        ],
        CirculationOptions {
            maximum_step: Time::new::<second>(0.0001),
            ..Default::default()
        },
        vec![[0, 1]],
    )
    .unwrap();
    let layout = circuit.checkpoint_layout(|| false).unwrap();
    let bytes = circuit.checkpoint_state(|| false).unwrap();
    let mut restored = circuit
        .checkpoint_restore(&layout, &bytes, || false)
        .unwrap();
    assert_eq!(restored.external_links(), &[[0, 1]]);
    assert!(matches!(
        restored.advance(Time::new::<second>(0.0001)),
        Err(Error::InvalidInput(
            "circulation requires declared external coupling"
        ))
    ));
    assert_eq!(restored.checkpoint_state(|| false).unwrap(), bytes);
    assert!(matches!(
        common::passive([0., 0.], 0.0001, false).checkpoint_restore(&layout, &bytes, || false),
        Err(Error::InvalidInput("circulation checkpoint layout"))
    ));
}
