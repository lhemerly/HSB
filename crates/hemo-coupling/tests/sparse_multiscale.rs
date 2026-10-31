#![cfg(feature = "pressure-channel")]

use hemo_core::Error;
use hemo_coupling::{
    pressure_reservoir::circulation::MultiscaleState as DenseMultiscale,
    sparse_pressure_reservoir::{
        Limits,
        circulation::{Binding, MultiscaleState},
    },
};
use hemo_solver_1d::network::AdvanceBudget;
use hemo_solver_3d::voxel::{CollisionMode, sparse::pressure::Acceptance};

#[path = "../../hemo-solver-3d/examples/support/sparse_pressure_channel.rs"]
mod compact_fixture;
#[allow(dead_code)]
#[path = "../examples/support/pressure_channel_circulation.rs"]
mod dense_fixture;

fn initial() -> (MultiscaleState, DenseMultiscale) {
    let (channel, circulation) = dense_fixture::parts(8, 91, 100., 0.0005, false, 1060., None);
    let compact = compact_fixture::build(
        channel.config().clone(),
        channel.shifted_populations().to_vec(),
        channel.steps(),
        CollisionMode::RestMassCorrection,
    )
    .unwrap();
    let dense = DenseMultiscale::new(channel, circulation.clone(), [0, 1], 1e-5).unwrap();
    let sparse = MultiscaleState::new(
        compact,
        circulation,
        vec![
            Binding {
                port_id: 2,
                compartment: 1,
            },
            Binding {
                port_id: 1,
                compartment: 0,
            },
        ],
        1e-5,
        || false,
    )
    .unwrap();
    (sparse, dense)
}
fn limits() -> Limits {
    Limits {
        pressure_tolerance_pa: 1e-5,
        probe_mass_tolerance_kg: 1e-13,
        global_relative_mass_tolerance: 1e-9,
        maximum_relative_collision_source: Some(1e-8),
        solver: Acceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_balance_residual: 1e-8,
        },
    }
}
fn budget() -> AdvanceBudget {
    AdvanceBudget {
        maximum_steps: 1_000_000,
        maximum_attempts: 2_000_000,
    }
}

#[test]
fn compact_multiscale_matches_aligned_implementation_and_split_replay() {
    let (sparse, dense) = initial();
    let a = sparse.trial_cpu(8, limits(), budget(), |_| false).unwrap();
    let b = dense
        .trial_cpu(8, dense_fixture::limits(), budget(), |_| false)
        .unwrap();
    assert_eq!(a.steps().len(), b.steps.len());
    for (x, y) in a.steps().iter().zip(&b.steps) {
        assert!((x.initial_interior_mass_kg - y.channel.channel_initial_mass_kg).abs() < 1e-15);
        assert!((x.final_interior_mass_kg - y.channel.channel_final_mass_kg).abs() < 1e-15);
        assert!((x.final_vessel_volume_m3 - y.final_vessel_volume_m3).abs() < 1e-19);
        assert!((x.final_circuit_volume_m3 - y.final_circuit_volume_m3).abs() < 1e-19);
        assert_eq!(x.network.steps, y.network.steps);
        assert_eq!(x.network.attempts, y.network.attempts);
        assert!(
            (x.exchange.ports[0].outward_mass_kg - y.channel.exchange.inlet_outward_mass_kg).abs()
                < 1e-18
        );
        assert!(
            (x.exchange.ports[1].outward_mass_kg - y.channel.exchange.outlet_outward_mass_kg).abs()
                < 1e-18
        );
        assert!(x.pressure_residual_pa < limits().pressure_tolerance_pa);
        assert!(x.global_mass_residual_kg.abs() < 1e-9 * 0.3);
        for (p, q) in x
            .compartment_volumes_m3
            .iter()
            .zip(y.channel.reservoir_volume_m3)
        {
            assert!((p - q).abs() < 1e-19);
        }
    }
    let final_sparse = a.commit();
    let final_dense = b.commit();
    assert_eq!(
        final_sparse.fluid().flow().sparse().shifted_populations(),
        final_dense.channel().channel().shifted_populations()
    );
    for (a, b) in final_sparse
        .circulation()
        .volumes_m3()
        .iter()
        .zip(final_dense.circulation().volumes_m3())
    {
        assert!((a - b).abs() < 1e-19);
    }
    let split = sparse
        .trial_cpu(3, limits(), budget(), |_| false)
        .unwrap()
        .commit()
        .trial_cpu(5, limits(), budget(), |_| false)
        .unwrap()
        .commit();
    assert_eq!(
        final_sparse.fluid().flow().sparse().shifted_populations(),
        split.fluid().flow().sparse().shifted_populations()
    );
    assert_eq!(
        final_sparse.circulation().volumes_m3(),
        split.circulation().volumes_m3()
    );
    assert_eq!(
        final_sparse
            .fluid()
            .relative_absolute_collision_source()
            .to_bits(),
        split.fluid().relative_absolute_collision_source().to_bits()
    );
}

#[test]
fn rejects_invalid_bindings_budgets_and_cancellation_atomically() {
    use hemo_core::{Time, uom::si::time::second};
    let (sparse, _) = initial();
    let initial = sparse
        .fluid()
        .flow()
        .sparse()
        .shifted_populations()
        .to_vec();
    let circ = sparse.circulation().clone();
    let flow = sparse.fluid().flow().clone();
    assert!(matches!(
        MultiscaleState::new(
            flow.clone(),
            circ.clone(),
            vec![
                Binding {
                    port_id: 1,
                    compartment: 0
                },
                Binding {
                    port_id: 1,
                    compartment: 1
                }
            ],
            1e-5,
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        MultiscaleState::new(
            flow.clone(),
            circ.clone(),
            vec![
                Binding {
                    port_id: 1,
                    compartment: 0
                },
                Binding {
                    port_id: 2,
                    compartment: 9
                }
            ],
            1e-5,
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        MultiscaleState::new(
            flow,
            circ,
            vec![
                Binding {
                    port_id: 1,
                    compartment: 0
                },
                Binding {
                    port_id: 2,
                    compartment: 1
                }
            ],
            1e-5,
            || true
        ),
        Err(Error::Cancelled)
    ));
    let (_, wrong_density) = dense_fixture::parts(8, 91, 100., 0.0005, false, 1000., None);
    assert!(matches!(
        MultiscaleState::new(
            sparse.fluid().flow().clone(),
            wrong_density,
            vec![
                Binding {
                    port_id: 1,
                    compartment: 0
                },
                Binding {
                    port_id: 2,
                    compartment: 1
                }
            ],
            1e-5,
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    let mut advanced = sparse.circulation().clone();
    advanced.advance(Time::new::<second>(0.001)).unwrap();
    assert!(matches!(
        MultiscaleState::new(
            sparse.fluid().flow().clone(),
            advanced,
            vec![
                Binding {
                    port_id: 1,
                    compartment: 0
                },
                Binding {
                    port_id: 2,
                    compartment: 1
                }
            ],
            1e-5,
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    let failure = sparse
        .trial_cpu(8, limits(), budget(), |n| n >= 2)
        .unwrap_err();
    assert!(matches!(failure.cause, Error::Cancelled));
    assert_eq!(failure.completed_steps, 2);
    let tight = AdvanceBudget {
        maximum_steps: 1,
        maximum_attempts: 1,
    };
    assert!(
        matches!(sparse.trial_cpu(8, limits(), tight, |_| false), Err(e) if matches!(e.cause, Error::ResourceLimit(_)))
    );
    assert_eq!(
        sparse.fluid().flow().sparse().shifted_populations(),
        initial
    );
    assert_eq!(sparse.circulation().time_seconds(), 0.);
}

#[test]
fn three_ports_can_feed_two_compartments_with_shared_source() {
    use hemo_solver_3d::{
        Config,
        voxel::sparse::{
            SparseDomain, SparseState,
            pressure::{BoundaryNode, PortPressure, PressureDomain, PressureState},
        },
    };
    let (_, circulation) = dense_fixture::parts(8, 91, 100., 0.0005, false, 1060., None);
    let config = Config {
        dimensions: [6, 6, 5],
        spacing_m: 0.0005,
        timestep_s: 0.12 / 91.,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let at = |x: usize, y: usize, z: usize| ((z * 6 + y) * 6 + x) as u32;
    let mut mask = vec![0u8; 180];
    let mut nodes = Vec::new();
    for z in 1..4 {
        for y in 1..5 {
            for x in 1..5 {
                mask[at(x, y, z) as usize] = 1;
            }
            for (x, inner, port_id) in [(0, 1, 3), (5, 4, 7)] {
                mask[at(x, y, z) as usize] = 1;
                nodes.push(BoundaryNode {
                    dense_index: at(x, y, z),
                    adjacent_interior_dense_index: at(inner, y, z),
                    port_id,
                });
            }
        }
        for x in 1..5 {
            mask[at(x, 0, z) as usize] = 1;
            nodes.push(BoundaryNode {
                dense_index: at(x, 0, z),
                adjacent_interior_dense_index: at(x, 1, z),
                port_id: 42,
            });
        }
    }
    let base = SparseDomain::new(config, &mask, None, || false).unwrap();
    let domain = PressureDomain::new(base.clone(), &nodes, &[3, 7, 42], || false).unwrap();
    let rest =
        PressureState::new(domain.clone(), SparseState::at_rest(base.clone()).unwrap()).unwrap();
    let pressures = circulation.pressures().unwrap();
    let row = vec![
        PortPressure {
            port_id: 3,
            gauge_pa: pressures[0].value,
        },
        PortPressure {
            port_id: 7,
            gauge_pa: pressures[1].value,
        },
        PortPressure {
            port_id: 42,
            gauge_pa: pressures[0].value,
        },
    ];
    let seeded = rest
        .trial_cpu(&[row], || false)
        .unwrap()
        .commit(limits().solver)
        .unwrap();
    // Treat this explicitly reimported population as the caller's initial state
    // at time zero, so it matches the separately initialized circulation clock.
    let reset =
        SparseState::from_shifted(base, seeded.sparse().shifted_populations().to_vec(), 0).unwrap();
    let flow = PressureState::new(domain, reset).unwrap();
    let state = MultiscaleState::new(
        flow,
        circulation,
        vec![
            Binding {
                port_id: 42,
                compartment: 0,
            },
            Binding {
                port_id: 3,
                compartment: 0,
            },
            Binding {
                port_id: 7,
                compartment: 1,
            },
        ],
        1e-5,
        || false,
    )
    .unwrap();
    let guarded = state
        .trial_cpu(4, limits(), budget(), |_| false)
        .unwrap_err();
    assert!(matches!(
        guarded.cause,
        Error::Numerical("sparse multiscale collision budget")
    ));
    let uncapped = Limits {
        maximum_relative_collision_source: None,
        ..limits()
    };
    let trial = state.trial_cpu(4, uncapped, budget(), |_| false).unwrap();
    for step in trial.steps() {
        assert_eq!(
            step.exchange
                .ports
                .iter()
                .map(|p| p.port_id)
                .collect::<Vec<_>>(),
            [3, 7, 42]
        );
        assert_eq!(
            step.compartment_volumes_m3[0].to_bits(),
            step.compartment_volumes_m3[2].to_bits()
        );
        assert_eq!(
            step.pressures_pa[0].gauge_pa.to_bits(),
            step.pressures_pa[2].gauge_pa.to_bits()
        );
        assert!(step.circulation_source_residual_m3.abs() < 1e-14);
        assert!(step.global_mass_residual_kg.abs() < 1e-9 * 0.3);
    }
    let final_state = trial.commit();
    eprintln!(
        "uncapped shared-source collision fraction {}",
        final_state.fluid().relative_absolute_collision_source()
    );
    assert!(final_state.fluid().relative_absolute_collision_source() > 1e-8);
    assert!(final_state.circulation().time_seconds() > 0.);
    assert_eq!(state.circulation().time_seconds(), 0.);
}

#[test]
fn preview_path_matches_two_solve_steps_and_split_commit() {
    let (sparse, _) = initial();
    let prior = sparse
        .fluid()
        .flow()
        .sparse()
        .shifted_populations()
        .to_vec();
    let original = sparse.trial_cpu(8, limits(), budget(), |_| false).unwrap();
    let preview = sparse
        .trial_cpu_preview(8, limits(), budget(), |_| false)
        .unwrap();
    for (a, b) in original.steps().iter().zip(preview.steps()) {
        assert_eq!(
            a.exchange.end_time_s.to_bits(),
            b.exchange.end_time_s.to_bits()
        );
        assert_eq!(
            a.exchange.collision_mass_change_kg.to_bits(),
            b.exchange.collision_mass_change_kg.to_bits()
        );
        for (x, y) in a.exchange.ports.iter().zip(&b.exchange.ports) {
            assert_eq!(x.port_id, y.port_id);
            assert_eq!(x.outward_mass_kg.to_bits(), y.outward_mass_kg.to_bits());
        }
        assert_eq!(a.compartment_volumes_m3, b.compartment_volumes_m3);
        assert_eq!(a.network.steps, b.network.steps);
        assert_eq!(a.network.attempts, b.network.attempts);
        assert_eq!(
            a.global_mass_residual_kg.to_bits(),
            b.global_mass_residual_kg.to_bits()
        );
        assert_eq!(b.probe_transfer_max_difference_kg.to_bits(), 0f64.to_bits());
    }
    let old = original.commit();
    let new = preview.commit();
    assert_eq!(
        old.fluid().flow().sparse().shifted_populations(),
        new.fluid().flow().sparse().shifted_populations()
    );
    assert_eq!(
        old.circulation().volumes_m3(),
        new.circulation().volumes_m3()
    );
    assert_eq!(
        old.circulation()
            .network()
            .closed_checkpoint_state()
            .unwrap(),
        new.circulation()
            .network()
            .closed_checkpoint_state()
            .unwrap()
    );
    assert_eq!(
        old.fluid().relative_absolute_collision_source().to_bits(),
        new.fluid().relative_absolute_collision_source().to_bits()
    );
    let split = sparse
        .trial_cpu_preview(3, limits(), budget(), |_| false)
        .unwrap()
        .commit()
        .trial_cpu_preview(5, limits(), budget(), |_| false)
        .unwrap()
        .commit();
    assert_eq!(
        new.fluid().flow().sparse().shifted_populations(),
        split.fluid().flow().sparse().shifted_populations()
    );
    assert_eq!(
        new.circulation()
            .network()
            .closed_checkpoint_state()
            .unwrap(),
        split
            .circulation()
            .network()
            .closed_checkpoint_state()
            .unwrap()
    );
    assert!(
        matches!(sparse.trial_cpu_preview(8,limits(),budget(),|n|n>=2),Err(e) if matches!(e.cause,Error::Cancelled)&&e.completed_steps==2)
    );
    let small = AdvanceBudget {
        maximum_steps: 1,
        maximum_attempts: 1,
    };
    assert!(
        matches!(sparse.trial_cpu_preview(8,limits(),small,|_|false),Err(e) if matches!(e.cause,Error::ResourceLimit(_)))
    );
    assert_eq!(sparse.fluid().flow().sparse().shifted_populations(), prior);
}

#[test]
fn preview_legacy_matches_and_can_resume_checkpoint() {
    let (channel, circulation) = dense_fixture::parts(8, 91, 100., 0.0005, false, 1060., None);
    let flow = compact_fixture::build(
        channel.config().clone(),
        channel.shifted_populations().to_vec(),
        0,
        CollisionMode::Legacy,
    )
    .unwrap();
    let state = MultiscaleState::new(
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
    .unwrap();
    let mut uncapped = limits();
    uncapped.maximum_relative_collision_source = None;
    let full = state
        .trial_cpu(8, uncapped, budget(), |_| false)
        .unwrap()
        .commit();
    let part = state
        .trial_cpu_preview(3, uncapped, budget(), |_| false)
        .unwrap()
        .commit();
    let bytes = part.to_checkpoint_bytes(|| false).unwrap();
    let restored = MultiscaleState::from_checkpoint_bytes(&bytes, &state, 1e-5, || false).unwrap();
    let resumed = restored
        .trial_cpu_preview(5, uncapped, budget(), |_| false)
        .unwrap()
        .commit();
    assert_eq!(
        full.to_checkpoint_bytes(|| false).unwrap(),
        resumed.to_checkpoint_bytes(|| false).unwrap()
    );
}
