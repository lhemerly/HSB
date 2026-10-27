#![cfg(feature = "pressure-channel")]
#[allow(dead_code)]
#[path = "../examples/support/pressure_channel_circulation.rs"]
mod fixture;
use hemo_core::{
    Error, Time, Volume,
    boundary::{FlowRestriction, Resistance},
    uom::si::{time::second, volume::cubic_meter},
};
use hemo_coupling::{
    Circulation, CirculationOptions, PortConnection,
    pressure_reservoir::circulation::{
        MultiscaleState, checkpoint::MAX_MULTISCALE_CHECKPOINT_BYTES,
    },
};
use hemo_solver_0d::circuit::ClosedLoop;
use hemo_solver_3d::pressure_channel::CollisionMode;
use sha2::{Digest, Sha256};
fn altered(input: &[u8], offset: usize, value: &[u8]) -> Vec<u8> {
    let mut bytes = input.to_vec();
    bytes[offset..offset + value.len()].copy_from_slice(value);
    let n = bytes.len() - 32;
    let h = Sha256::digest(&bytes[..n]);
    bytes[n..].copy_from_slice(&h);
    bytes
}
fn read_size(bytes: &[u8], offset: usize) -> usize {
    u64::from_le_bytes(bytes[offset..offset + 8].try_into().unwrap()) as usize
}
fn state() -> MultiscaleState {
    fixture::build(12, 123, 140., 0.0005, false, 1060., None)
}
#[test]
fn exact_roundtrip_and_split_restart_preserve_all_state() {
    let start = state();
    let template = start.clone();
    let full = start
        .trial_cpu(12, fixture::limits(), fixture::budget(), |_| false)
        .unwrap()
        .commit();
    let first = start
        .trial_cpu(5, fixture::limits(), fixture::budget(), |_| false)
        .unwrap()
        .commit();
    let bytes = first.to_checkpoint_bytes().unwrap();
    assert_eq!(bytes, first.to_checkpoint_bytes().unwrap());
    let restored = MultiscaleState::from_checkpoint_bytes(&bytes, &template, 1e-5).unwrap();
    assert_eq!(format!("{first:?}"), format!("{restored:?}"));
    assert_eq!(restored.to_checkpoint_bytes().unwrap(), bytes);
    let resumed = restored
        .trial_cpu(7, fixture::limits(), fixture::budget(), |_| false)
        .unwrap()
        .commit();
    assert_eq!(
        full.to_checkpoint_bytes().unwrap(),
        resumed.to_checkpoint_bytes().unwrap()
    );
    assert_eq!(format!("{full:?}"), format!("{resumed:?}"));
    assert_eq!(
        first.collision_source_ledger(),
        restored.collision_source_ledger()
    );
    let mut zero = fixture::limits();
    zero.maximum_relative_collision_source = Some(0.);
    assert!(
        restored
            .trial_cpu(1, zero, fixture::budget(), |_| false)
            .is_err()
    );
    assert_eq!(restored.to_checkpoint_bytes().unwrap(), bytes);
}
#[test]
fn stages_and_wrong_templates_are_rejected() {
    let original = state();
    let bytes = original.to_checkpoint_bytes().unwrap();
    let staged = original
        .trial_cpu(2, fixture::limits(), fixture::budget(), |_| false)
        .unwrap();
    assert!(staged.state().to_checkpoint_bytes().is_err());
    assert!(MultiscaleState::from_checkpoint_bytes(&bytes, staged.state(), 1e-5).is_err());
    let reversed = fixture::build(12, 123, 140., 0.0005, true, 1060., None);
    let other_step = fixture::build(12, 123, 140., 0.00025, false, 1060., None);
    let other_lattice = fixture::build(12, 246, 140., 0.0005, false, 1060., None);
    let legacy = MultiscaleState::new(
        original
            .channel()
            .channel()
            .clone()
            .with_collision_mode(CollisionMode::Legacy),
        original.circulation().clone(),
        [0, 1],
        1e-5,
    )
    .unwrap();
    let mut restricted = original.circulation().clone();
    restricted
        .set_restriction(7, FlowRestriction::Closed)
        .unwrap();
    let restricted = MultiscaleState::new(
        original.channel().channel().clone(),
        restricted,
        [0, 1],
        1e-5,
    )
    .unwrap();
    let old = original.circulation();
    let mut connections = old.circuit().connections().to_vec();
    connections[0].forward_resistance = Resistance::from_si(6e6).unwrap();
    let model = ClosedLoop::new(old.circuit().compartments().to_vec(), connections).unwrap();
    let port_r = Resistance::from_si(1e6).unwrap();
    let ports = (0..2)
        .map(|i| PortConnection {
            network_node: i,
            compartment: i,
            vessel_to_compartment: port_r,
            compartment_to_vessel: port_r,
        })
        .collect();
    let volumes: Vec<_> = old
        .volumes_m3()
        .iter()
        .map(|&v| Volume::new::<cubic_meter>(v))
        .collect();
    let circuit = Circulation::new(
        old.network().clone(),
        model,
        &volumes,
        ports,
        CirculationOptions {
            maximum_step: Time::new::<second>(0.0005),
            ..Default::default()
        },
    )
    .unwrap();
    let different_model =
        MultiscaleState::new(original.channel().channel().clone(), circuit, [0, 1], 1e-5).unwrap();
    for t in [
        &reversed,
        &other_step,
        &other_lattice,
        &legacy,
        &restricted,
        &different_model,
    ] {
        assert!(matches!(
            MultiscaleState::from_checkpoint_bytes(&bytes, t, 1e-5),
            Err(Error::InvalidInput(_))
        ));
    }
}
#[test]
fn malformed_and_rehashed_invalid_states_are_rejected() {
    let template = state();
    let progressed = template
        .trial_cpu(2, fixture::limits(), fixture::budget(), |_| false)
        .unwrap()
        .commit();
    let bytes = progressed.to_checkpoint_bytes().unwrap();
    for n in [0, 8, 87, bytes.len() - 1] {
        assert!(MultiscaleState::from_checkpoint_bytes(&bytes[..n], &template, 1e-5).is_err());
    }
    let mut corrupt = bytes.clone();
    corrupt[100] ^= 1;
    assert!(MultiscaleState::from_checkpoint_bytes(&corrupt, &template, 1e-5).is_err());
    let mut extra = bytes.clone();
    extra.push(0);
    assert!(MultiscaleState::from_checkpoint_bytes(&extra, &template, 1e-5).is_err());
    let clen = read_size(&bytes, 64);
    let volumes = read_size(&bytes, 80);
    let network = 88 + 8 * volumes + clen;
    let cases = [
        (0, b"NOPE".to_vec()),
        (8, 2u32.to_le_bytes().to_vec()),
        (12, 1u32.to_le_bytes().to_vec()),
        (48, 99u64.to_le_bytes().to_vec()),
        (64, u64::MAX.to_le_bytes().to_vec()),
        (88, (-1f64).to_le_bytes().to_vec()),
        (network, 0f64.to_le_bytes().to_vec()),
        (network + 8, 0f64.to_le_bytes().to_vec()),
        (network + 16, f64::NAN.to_le_bytes().to_vec()),
        (network + 16, 1e300f64.to_le_bytes().to_vec()),
    ];
    for (offset, change) in cases {
        let value = altered(&bytes, offset, &change);
        assert!(
            MultiscaleState::from_checkpoint_bytes(&value, &template, 1e-5).is_err(),
            "offset {offset}"
        );
    }
    // A rehashed nested channel must still match the original model layout.
    let channel_start = 88 + 8 * volumes;
    let mut wrong_mode = bytes.clone();
    wrong_mode[channel_start + 28..channel_start + 32].copy_from_slice(&0u32.to_le_bytes());
    let inner_end = channel_start + clen - 32;
    let inner = Sha256::digest(&wrong_mode[channel_start..inner_end]);
    wrong_mode[inner_end..inner_end + 32].copy_from_slice(&inner);
    let outer_end = wrong_mode.len() - 32;
    let outer = Sha256::digest(&wrong_mode[..outer_end]);
    wrong_mode[outer_end..].copy_from_slice(&outer);
    assert!(MultiscaleState::from_checkpoint_bytes(&wrong_mode, &template, 1e-5).is_err());
    // A digest is not authentication: a writer can alter a valid ledger and
    // recompute both the nested and outer digests.
    let channel_start = 88 + 8 * volumes;
    let mut forged = bytes.clone();
    forged[channel_start + 152..channel_start + 160].copy_from_slice(&0f64.to_le_bytes());
    let inner_end = channel_start + clen - 32;
    let inner = Sha256::digest(&forged[channel_start..inner_end]);
    forged[inner_end..inner_end + 32].copy_from_slice(&inner);
    let outer_end = forged.len() - 32;
    let outer = Sha256::digest(&forged[..outer_end]);
    forged[outer_end..].copy_from_slice(&outer);
    let reset = MultiscaleState::from_checkpoint_bytes(&forged, &template, 1e-5).unwrap();
    assert!(
        progressed
            .collision_source_ledger()
            .accumulated_absolute_collision_kg
            > 0.
    );
    assert_eq!(
        reset
            .collision_source_ledger()
            .accumulated_absolute_collision_kg,
        0.
    );
    for t in [0., -1., f64::NAN] {
        assert!(MultiscaleState::from_checkpoint_bytes(&bytes, &template, t).is_err());
    }
    assert!(matches!(
        MultiscaleState::from_checkpoint_bytes(
            &vec![0; MAX_MULTISCALE_CHECKPOINT_BYTES + 1],
            &template,
            1e-5
        ),
        Err(Error::ResourceLimit(_))
    ));
}
