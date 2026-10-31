#![cfg(feature = "pressure-channel")]

use hemo_core::Error;
use hemo_coupling::sparse_pressure_reservoir::{
    Limits,
    circulation::{Binding, MultiscaleState, checkpoint::MAX_CHECKPOINT_BYTES},
};
use hemo_solver_3d::voxel::{
    CollisionMode,
    sparse::pressure::{Acceptance, BoundaryNode, PressureDomain, PressureState},
};
use sha2::{Digest, Sha256};
use std::cell::Cell;

#[allow(dead_code)]
#[path = "../examples/support/pressure_channel_circulation.rs"]
mod circulation_fixture;
#[path = "../../hemo-solver-3d/examples/support/sparse_pressure_channel.rs"]
mod compact_fixture;

fn limits() -> Limits {
    Limits {
        pressure_tolerance_pa: 1e-5,
        probe_mass_tolerance_kg: 1e-13,
        global_relative_mass_tolerance: 1e-9,
        maximum_relative_collision_source: None,
        solver: Acceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_balance_residual: 1e-8,
        },
    }
}
fn initial(mode: CollisionMode, gradient: f64, fraction: Option<f64>) -> MultiscaleState {
    let (channel, circulation) =
        circulation_fixture::parts(8, 91, gradient, 0.0005, false, 1060., None);
    let flow = compact_fixture::build(
        channel.config().clone(),
        channel.shifted_populations().to_vec(),
        0,
        mode,
    )
    .unwrap();
    let flow = if let Some(fraction) = fraction {
        let base = flow.domain().base().clone();
        let ids = base.dense_indices();
        let nodes: Vec<_> = flow
            .domain()
            .nodes()
            .map(|node| BoundaryNode {
                dense_index: ids[node.compact_index],
                adjacent_interior_dense_index: ids[node.interior_compact_index],
                port_id: node.port_id,
            })
            .collect();
        let domain = PressureDomain::new_with_experimental_fractions(
            base,
            &nodes,
            flow.domain().port_ids(),
            &vec![fraction; nodes.len()],
            || false,
        )
        .unwrap();
        PressureState::new(domain, flow.sparse().clone()).unwrap()
    } else {
        flow
    };
    MultiscaleState::new(
        flow,
        circulation,
        vec![
            Binding {
                port_id: 1,
                compartment: 0,
            },
            Binding {
                port_id: 2,
                compartment: 1,
            },
        ],
        1e-5,
        || false,
    )
    .unwrap()
}
fn rehash(bytes: &mut [u8]) {
    let n = bytes.len() - 32;
    let digest = Sha256::digest(&bytes[..n]);
    bytes[n..].copy_from_slice(&digest);
}

fn signature(step: &hemo_coupling::sparse_pressure_reservoir::circulation::Step) -> Vec<u64> {
    let mut out = vec![
        step.exchange.end_time_s.to_bits(),
        step.exchange.collision_mass_change_kg.to_bits(),
        step.global_mass_residual_kg.to_bits(),
        step.pressure_residual_pa.to_bits(),
        step.probe_transfer_max_difference_kg.to_bits(),
        step.circulation_source_residual_m3.to_bits(),
        step.network.steps as u64,
        step.network.attempts as u64,
    ];
    for p in &step.exchange.ports {
        out.extend([
            u64::from(p.port_id),
            p.outward_mass_kg.to_bits(),
            p.outward_nominal_m3_s.to_bits(),
        ]);
    }
    for p in &step.pressures_pa {
        out.extend([u64::from(p.port_id), p.gauge_pa.to_bits()]);
    }
    for x in &step.compartment_volumes_m3 {
        out.push(x.to_bits());
    }
    for p in &step.port_states {
        out.extend([
            p.network_node as u64,
            p.compartment as u64,
            p.vessel_pressure.value.to_bits(),
            p.compartment_pressure.value.to_bits(),
            p.outward_flow.value.to_bits(),
            u64::from(p.blocked),
        ]);
    }
    out
}

fn blocked_interior_template() -> MultiscaleState {
    use hemo_solver_3d::{
        DIRECTIONS, OPPOSITE, Q,
        voxel::sparse::{SparseDomain, SparseState},
    };
    let state = initial(CollisionMode::Legacy, 0., None);
    let flow = state.fluid().flow();
    let old = flow.sparse().domain();
    let config = old.config().clone();
    let [nx, ny, nz] = config.dimensions;
    let count = nx * ny * nz;
    let mask = vec![1u8; count];
    let mut barriers = vec![0u32; count];
    for z in 0..nz {
        for y in 0..ny {
            for x in 0..nx {
                let i = (z * ny + y) * nx + x;
                for q in 1..Q {
                    let c = DIRECTIONS[q];
                    let target_y = y as isize + c[1] as isize;
                    if target_y < 0 || target_y >= ny as isize {
                        let xx = (x as isize + c[0] as isize).rem_euclid(nx as isize) as usize;
                        let yy = target_y.rem_euclid(ny as isize) as usize;
                        let zz = (z as isize + c[2] as isize).rem_euclid(nz as isize) as usize;
                        let j = (zz * ny + yy) * nx + xx;
                        barriers[i] |= 1 << q;
                        barriers[j] |= 1 << OPPOSITE[q];
                    }
                }
            }
        }
    }
    let left = (3 * ny + 3) * nx + 3;
    let right = left + 1;
    barriers[left] |= 1 << 1;
    barriers[right] |= 1 << 2;
    let base = SparseDomain::new(config, &mask, Some(&barriers), || false).unwrap();
    assert_eq!(base.dense_indices(), old.dense_indices());
    assert_ne!(base.pull_sources(), old.pull_sources());
    let ids = base.dense_indices();
    let nodes: Vec<_> = flow
        .domain()
        .nodes()
        .map(|x| BoundaryNode {
            dense_index: ids[x.compact_index],
            adjacent_interior_dense_index: ids[x.interior_compact_index],
            port_id: x.port_id,
        })
        .collect();
    let domain =
        PressureDomain::new(base.clone(), &nodes, flow.domain().port_ids(), || false).unwrap();
    let sparse =
        SparseState::from_shifted(base, flow.sparse().shifted_populations().to_vec(), 0).unwrap();
    let altered = PressureState::new(domain, sparse).unwrap();
    MultiscaleState::new(
        altered,
        state.circulation().clone(),
        state.bindings().to_vec(),
        1e-5,
        || false,
    )
    .unwrap()
}

#[test]
fn exact_resume_preserves_flow_network_volumes_and_collision_window() {
    for mode in [CollisionMode::Legacy, CollisionMode::RestMassCorrection] {
        let state = initial(mode, 100., None);
        let original = state.to_checkpoint_bytes(|| false).unwrap();
        assert_eq!(original, state.to_checkpoint_bytes(|| false).unwrap());
        let full_trial = state
            .trial_cpu(8, limits(), circulation_fixture::budget(), |_| false)
            .unwrap();
        let full_history: Vec<_> = full_trial.steps().iter().map(signature).collect();
        let full = full_trial.commit();
        let part_trial = state
            .trial_cpu(3, limits(), circulation_fixture::budget(), |_| false)
            .unwrap();
        let mut resumed_history: Vec<_> = part_trial.steps().iter().map(signature).collect();
        let part = part_trial.commit();
        let saved = part.to_checkpoint_bytes(|| false).unwrap();
        let restored =
            MultiscaleState::from_checkpoint_bytes(&saved, &state, 1e-5, || false).unwrap();
        assert_eq!(saved, restored.to_checkpoint_bytes(|| false).unwrap());
        assert_eq!(
            part.fluid().relative_absolute_collision_source().to_bits(),
            restored
                .fluid()
                .relative_absolute_collision_source()
                .to_bits()
        );
        let continued = part
            .trial_cpu(5, limits(), circulation_fixture::budget(), |_| false)
            .unwrap()
            .commit();
        let resumed_trial = restored
            .trial_cpu(5, limits(), circulation_fixture::budget(), |_| false)
            .unwrap();
        resumed_history.extend(resumed_trial.steps().iter().map(signature));
        assert_eq!(full_history, resumed_history);
        let resumed = resumed_trial.commit();
        for other in [&continued, &resumed] {
            assert_eq!(
                full.fluid().flow().sparse().shifted_populations(),
                other.fluid().flow().sparse().shifted_populations()
            );
            assert_eq!(
                full.circulation().volumes_m3(),
                other.circulation().volumes_m3()
            );
            assert_eq!(
                full.circulation()
                    .network()
                    .closed_checkpoint_state()
                    .unwrap(),
                other
                    .circulation()
                    .network()
                    .closed_checkpoint_state()
                    .unwrap()
            );
            assert_eq!(
                full.fluid().relative_absolute_collision_source().to_bits(),
                other.fluid().relative_absolute_collision_source().to_bits()
            );
        }
        let strict = Limits {
            maximum_relative_collision_source: Some(0.),
            ..limits()
        };
        if restored.fluid().relative_absolute_collision_source() > 0. {
            assert!(
                matches!(restored.trial_cpu(1,strict,circulation_fixture::budget(),|_|false),Err(e) if matches!(e.cause,Error::Numerical(_)) && e.completed_steps==0)
            );
        }
        assert_eq!(state.to_checkpoint_bytes(|| false).unwrap(), original);
    }
}

#[test]
fn template_binds_fractional_pressure_nodes_and_collision_mode() {
    let ordinary = initial(CollisionMode::Legacy, 0., Some(1.));
    let midpoint = initial(CollisionMode::Legacy, 0., Some(0.5));
    let other_mode = initial(CollisionMode::RestMassCorrection, 0., Some(1.));
    let saved = ordinary.to_checkpoint_bytes(|| false).unwrap();
    assert!(matches!(
        MultiscaleState::from_checkpoint_bytes(&saved, &midpoint, 1e-5, || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        MultiscaleState::from_checkpoint_bytes(&saved, &other_mode, 1e-5, || false),
        Err(Error::InvalidInput(_))
    ));
    let midpoint_bytes = midpoint.to_checkpoint_bytes(|| false).unwrap();
    let same =
        MultiscaleState::from_checkpoint_bytes(&midpoint_bytes, &midpoint, 1e-5, || false).unwrap();
    assert_eq!(same.to_checkpoint_bytes(|| false).unwrap(), midpoint_bytes);
    let swapped = MultiscaleState::new(
        ordinary.fluid().flow().clone(),
        ordinary.circulation().clone(),
        vec![
            Binding {
                port_id: 1,
                compartment: 1,
            },
            Binding {
                port_id: 2,
                compartment: 0,
            },
        ],
        1e-5,
        || false,
    )
    .unwrap();
    assert!(matches!(
        MultiscaleState::from_checkpoint_bytes(&saved, &swapped, 1e-5, || false),
        Err(Error::InvalidInput(_))
    ));
    // Dynamic state is not model identity: a different initial volume/pressure
    // of the same model can serve as the template for the saved state.
    let nonuniform = initial(CollisionMode::Legacy, 100., None);
    let nonuniform_bytes = nonuniform.to_checkpoint_bytes(|| false).unwrap();
    let uniform_template = initial(CollisionMode::Legacy, 0., None);
    let reloaded =
        MultiscaleState::from_checkpoint_bytes(&nonuniform_bytes, &uniform_template, 1e-5, || {
            false
        })
        .unwrap();
    assert_eq!(
        reloaded.to_checkpoint_bytes(|| false).unwrap(),
        nonuniform_bytes
    );
    let unblocked = initial(CollisionMode::Legacy, 0., None);
    let saved = unblocked.to_checkpoint_bytes(|| false).unwrap();
    assert!(matches!(
        MultiscaleState::from_checkpoint_bytes(&saved, &blocked_interior_template(), 1e-5, || {
            false
        }),
        Err(Error::InvalidInput(_))
    ));
}

#[test]
fn corruption_rehashed_semantic_errors_bounds_and_cancellation_reject() {
    let state = initial(CollisionMode::RestMassCorrection, 100., None);
    let bytes = state.to_checkpoint_bytes(|| false).unwrap();
    for bad in [&bytes[..bytes.len() - 1], &bytes[..bytes.len() - 33]] {
        assert!(MultiscaleState::from_checkpoint_bytes(bad, &state, 1e-5, || false).is_err());
    }
    let mut bad = bytes.clone();
    bad[96] ^= 1;
    assert!(MultiscaleState::from_checkpoint_bytes(&bad, &state, 1e-5, || false).is_err());
    for (offset, data) in [
        (8, 2u32.to_le_bytes().to_vec()),
        (12, 1u32.to_le_bytes().to_vec()),
        (48, 0u64.to_le_bytes().to_vec()),
        (56, u64::MAX.to_le_bytes().to_vec()),
        (80, f64::NAN.to_le_bytes().to_vec()),
        (88, (-1f64).to_le_bytes().to_vec()),
        (96, f32::NAN.to_le_bytes().to_vec()),
    ] {
        let mut bad = bytes.clone();
        bad[offset..offset + data.len()].copy_from_slice(&data);
        rehash(&mut bad);
        assert!(
            MultiscaleState::from_checkpoint_bytes(&bad, &state, 1e-5, || false).is_err(),
            "offset {offset}"
        );
    }
    let pop = state.fluid().flow().sparse().shifted_populations().len();
    let vol_offset = 96 + 4 * pop;
    for (offset, data) in [
        (vol_offset, 0f64.to_le_bytes()),
        (vol_offset + 16, 123f64.to_le_bytes()),
    ] {
        let mut bad = bytes.clone();
        bad[offset..offset + 8].copy_from_slice(&data);
        rehash(&mut bad);
        assert!(MultiscaleState::from_checkpoint_bytes(&bad, &state, 1e-5, || false).is_err());
    }
    let mut trailing = bytes.clone();
    let pos = trailing.len() - 32;
    trailing.insert(pos, 0);
    rehash(&mut trailing);
    assert!(MultiscaleState::from_checkpoint_bytes(&trailing, &state, 1e-5, || false).is_err());
    assert!(matches!(
        MultiscaleState::from_checkpoint_bytes(
            &vec![0; MAX_CHECKPOINT_BYTES + 1],
            &state,
            1e-5,
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        state.to_checkpoint_bytes(|| true),
        Err(Error::Cancelled)
    ));
    assert!(matches!(
        MultiscaleState::from_checkpoint_bytes(&bytes, &state, 1e-5, || true),
        Err(Error::Cancelled)
    ));
    let calls = Cell::new(0);
    assert!(matches!(
        state.to_checkpoint_bytes(|| {
            calls.set(calls.get() + 1);
            calls.get() >= 5
        }),
        Err(Error::Cancelled)
    ));
    assert!(MultiscaleState::from_checkpoint_bytes(&bytes, &state, 0., || false).is_err());
}
