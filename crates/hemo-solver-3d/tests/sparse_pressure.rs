use hemo_solver_3d::{
    Config, Q,
    pressure_channel::{
        ChannelAcceptance, CollisionMode as DenseMode, PressureChannelState, PressureSample,
    },
    voxel::{
        CollisionMode,
        sparse::{
            SparseDomain, SparseState,
            pressure::{
                Acceptance as SparseAcceptance, BoundaryNode, PortPressure, PressureDomain,
                PressureState,
            },
        },
    },
};
#[path = "../examples/support/sparse_pressure_channel.rs"]
mod support;
fn config() -> Config {
    Config {
        dimensions: [8, 6, 5],
        spacing_m: 0.0005,
        timestep_s: 0.2 / 91.,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: true,
    }
}
fn pressure_limits() -> SparseAcceptance {
    SparseAcceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_balance_residual: 1e-8,
    }
}
fn dense_limits() -> ChannelAcceptance {
    ChannelAcceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_balance_residual: 1e-8,
    }
}
#[test]
fn varying_pressure_dense_exact_and_storage_ledger_agrees() {
    let cfg = config();
    let count = cfg.cells().unwrap();
    let ratios: Vec<_> = (0..count)
        .map(|i| 1. + 0.0001 * (i as f64 * 0.17).sin())
        .collect();
    let vel: Vec<_> = (0..count)
        .map(|i| [0.0002 * (i as f64 * 0.13).sin(), 0.0001, -0.00008])
        .collect();
    let initial = PressureChannelState::initialize(cfg.clone(), &ratios, &vel).unwrap();
    let rows = [
        (0.1, -0.06),
        (-0.08, 0.04),
        (0.03, 0.01),
        (0., 0.),
        (-0.1, 0.07),
        (0.08, -0.05),
        (0., 0.),
    ];
    let dense_schedule: Vec<_> = rows
        .iter()
        .map(|&(a, b)| PressureSample {
            inlet_pa: a,
            outlet_pa: b,
        })
        .collect();
    let sparse_schedule: Vec<_> = rows
        .iter()
        .map(|&(a, b)| {
            vec![
                PortPressure {
                    port_id: 2,
                    gauge_pa: b,
                },
                PortPressure {
                    port_id: 1,
                    gauge_pa: a,
                },
            ]
        })
        .collect();
    for (dm, sm) in [
        (DenseMode::Legacy, CollisionMode::Legacy),
        (
            DenseMode::RestMassCorrection,
            CollisionMode::RestMassCorrection,
        ),
    ] {
        let dense = initial.clone().with_collision_mode(dm);
        let sparse =
            support::build(cfg.clone(), initial.shifted_populations().to_vec(), 0, sm).unwrap();
        let before = sparse.sparse().shifted_populations().to_vec();
        for steps in [1, 7] {
            let d = dense.trial_cpu(&dense_schedule[..steps], || false).unwrap();
            let s = sparse
                .trial_cpu(&sparse_schedule[..steps], || false)
                .unwrap();
            assert_eq!(
                s.state().sparse().shifted_populations(),
                d.state().shifted_populations()
            );
            let mass = d.diagnostics().initial_interior_mass_kg;
            assert!((s.diagnostics().initial_interior_mass_kg - mass).abs() / mass < 1e-12);
            assert!(
                (s.diagnostics().final_interior_mass_kg - d.diagnostics().final_interior_mass_kg)
                    .abs()
                    / mass
                    < 1e-12
            );
            for (a, b) in s
                .diagnostics()
                .exchanges
                .iter()
                .zip(&d.diagnostics().exchanges)
            {
                assert_eq!(a.end_time_s, b.end_time_s);
                assert!(
                    (a.ports[0].outward_mass_kg - b.inlet_outward_mass_kg).abs() / mass < 1e-12
                );
                assert!(
                    (a.ports[1].outward_mass_kg - b.outlet_outward_mass_kg).abs() / mass < 1e-12
                );
                assert!(
                    (a.collision_mass_change_kg - b.collision_mass_change_kg).abs() / mass < 1e-12
                );
            }
            assert!(s.diagnostics().mass_balance_residual_kg.abs() / mass < 1e-8);
            s.commit(pressure_limits()).unwrap();
            d.commit(dense_limits()).unwrap();
        }
        let full = sparse
            .trial_cpu(&sparse_schedule, || false)
            .unwrap()
            .commit(pressure_limits())
            .unwrap();
        let part = sparse
            .trial_cpu(&sparse_schedule[..3], || false)
            .unwrap()
            .commit(pressure_limits())
            .unwrap();
        let split = part
            .trial_cpu(&sparse_schedule[3..], || false)
            .unwrap()
            .commit(pressure_limits())
            .unwrap();
        assert_eq!(
            full.sparse().shifted_populations(),
            split.sparse().shifted_populations()
        );
        assert_eq!(sparse.sparse().shifted_populations(), before);
        let rejected = sparse
            .trial_cpu(&sparse_schedule[..1], || false)
            .unwrap()
            .commit(SparseAcceptance {
                maximum_mach: 0.,
                maximum_relative_mass_balance_residual: 1e-8,
            });
        assert!(rejected.is_err());
        assert_eq!(sparse.sparse().shifted_populations(), before);
        assert!(sparse.trial_cpu(&sparse_schedule[..1], || true).is_err());
        assert!(sparse.trial_cpu(&[], || false).is_err());
        let invalid = [
            vec![PortPressure {
                port_id: 1,
                gauge_pa: 0.,
            }],
            vec![
                PortPressure {
                    port_id: 1,
                    gauge_pa: 0.,
                },
                PortPressure {
                    port_id: 1,
                    gauge_pa: 0.,
                },
            ],
            vec![
                PortPressure {
                    port_id: 1,
                    gauge_pa: f64::NAN,
                },
                PortPressure {
                    port_id: 2,
                    gauge_pa: 0.,
                },
            ],
            vec![
                PortPressure {
                    port_id: 1,
                    gauge_pa: 1e99,
                },
                PortPressure {
                    port_id: 2,
                    gauge_pa: 0.,
                },
            ],
        ];
        for bad in invalid {
            assert!(sparse.trial_cpu(&[bad], || false).is_err());
        }
    }
}
#[test]
fn topology_invalid_ports_nodes_and_blocked_neighbours_are_rejected() {
    let mut cfg = config();
    cfg.dimensions = [4, 4, 4];
    cfg.wall_y = false;
    let mask = vec![1u8; 64];
    let base = SparseDomain::new(cfg.clone(), &mask, None, || false).unwrap();
    let node = BoundaryNode {
        dense_index: 0,
        adjacent_interior_dense_index: 1,
        port_id: 5,
    };
    assert!(PressureDomain::new(base.clone(), &[], &[5], || false).is_err());
    assert!(PressureDomain::new(base.clone(), &[node], &[5, 5], || false).is_err());
    assert!(PressureDomain::new(base.clone(), &[node, node], &[5], || false).is_err());
    assert!(PressureDomain::new(base.clone(), &[node], &[6], || false).is_err());
    assert!(
        PressureDomain::new(
            base.clone(),
            &[BoundaryNode {
                adjacent_interior_dense_index: 2,
                ..node
            }],
            &[5],
            || false
        )
        .is_err()
    );
    assert!(PressureDomain::new(base.clone(), &[node], &[5], || true).is_err());
    let other = BoundaryNode {
        dense_index: 1,
        adjacent_interior_dense_index: 2,
        port_id: 5,
    };
    assert!(PressureDomain::new(base.clone(), &[node, other], &[5], || false).is_err());
    let mut barriers = vec![0u32; 64];
    barriers[0] |= 1 << 1;
    barriers[1] |= 1 << 2;
    let blocked = SparseDomain::new(cfg.clone(), &mask, Some(&barriers), || false).unwrap();
    assert!(PressureDomain::new(blocked, &[node], &[5], || false).is_err());
    let domain = PressureDomain::new(base.clone(), &[node], &[5], || false).unwrap();
    let mut excessive = vec![0.; 64 * Q];
    excessive[1] = 0.1;
    let high_mach = SparseState::from_shifted(base.clone(), excessive, 0).unwrap();
    assert!(PressureState::new(domain.clone(), high_mach).is_err());
    let other_base = SparseDomain::new(cfg.clone(), &mask, None, || false).unwrap();
    assert!(PressureState::new(domain.clone(), SparseState::at_rest(other_base).unwrap()).is_err());
    let mut values = vec![0.; 64 * Q];
    values[0] = f32::NAN;
    assert!(SparseState::from_shifted(base.clone(), values, 0).is_err());
    let state = PressureState::new(
        domain,
        SparseState::from_shifted(base, vec![0.; 64 * Q], usize::MAX).unwrap(),
    )
    .unwrap();
    assert!(state.preview_next_transfer(|| false).is_err());
    assert!(
        state
            .trial_cpu(
                &[vec![PortPressure {
                    port_id: 5,
                    gauge_pa: 0.
                }]],
                || false
            )
            .is_err()
    );
    cfg.acceleration_x_m_s2 = 0.001;
    let forced = SparseDomain::new(cfg, &mask, None, || false).unwrap();
    assert!(PressureDomain::new(forced, &[node], &[5], || false).is_err());
}

#[test]
fn experimental_diagonal_is_explicit_and_retains_topology_and_trial_checks() {
    let mut cfg = config();
    cfg.dimensions = [5, 5, 5];
    cfg.wall_y = false;
    let mask = vec![1u8; 125];
    let base = SparseDomain::new(cfg.clone(), &mask, None, || false).unwrap();
    let node = BoundaryNode {
        dense_index: 31,
        adjacent_interior_dense_index: 37,
        port_id: 5,
    };
    assert!(PressureDomain::new(base.clone(), &[node], &[5], || false).is_err());
    let domain =
        PressureDomain::new_with_experimental_diagonal(base.clone(), &[node], &[5], || false)
            .unwrap();
    assert!(
        PressureDomain::new_with_experimental_diagonal(base.clone(), &[node], &[5], || true)
            .is_err()
    );
    for bad in [
        BoundaryNode {
            adjacent_interior_dense_index: 31,
            ..node
        },
        BoundaryNode {
            adjacent_interior_dense_index: 38,
            ..node
        },
        BoundaryNode {
            adjacent_interior_dense_index: 62,
            ..node
        },
        BoundaryNode {
            dense_index: 30,
            adjacent_interior_dense_index: 39,
            ..node
        },
    ] {
        assert!(
            PressureDomain::new_with_experimental_diagonal(base.clone(), &[bad], &[5], || false)
                .is_err()
        );
    }
    let mut barriers = vec![0u32; 125];
    barriers[31] |= 1 << 7;
    barriers[37] |= 1 << 8;
    let blocked = SparseDomain::new(cfg, &mask, Some(&barriers), || false).unwrap();
    assert!(
        PressureDomain::new_with_experimental_diagonal(blocked, &[node], &[5], || false).is_err()
    );
    let state = PressureState::new(domain.clone(), SparseState::at_rest(base).unwrap()).unwrap();
    let original = state.sparse().shifted_populations().to_vec();
    let schedule = vec![
        vec![PortPressure {
            port_id: 5,
            gauge_pa: 0.1
        }];
        2
    ];
    let trial = state.trial_cpu(&schedule, || false).unwrap();
    let staged = trial.state().clone();
    assert!(!staged.is_committed());
    assert!(
        matches!(staged.trial_cpu(&schedule, || false), Err(e) if matches!(e.cause, hemo_core::Error::InvalidInput(_)) && e.completed_steps == 0)
    );
    assert!(staged.sparse().trial_cpu(1, || false).is_err());
    assert!(PressureState::new(domain, staged.sparse().clone()).is_err());
    assert!(
        trial.diagnostics().mass_balance_residual_kg.abs()
            / trial.diagnostics().initial_interior_mass_kg
            < 1e-8
    );
    let mut detached_report = trial.diagnostics().clone();
    assert!(detached_report.maximum_mach > 0.);
    detached_report.maximum_mach = 0.;
    assert_eq!(detached_report.maximum_mach, 0.);
    assert!(
        trial
            .commit(SparseAcceptance {
                maximum_mach: 0.,
                maximum_relative_mass_balance_residual: 1e-8,
            })
            .is_err()
    );
    assert_eq!(state.sparse().shifted_populations(), original);
    let accepted = state
        .trial_cpu(&schedule, || false)
        .unwrap()
        .commit(pressure_limits())
        .unwrap();
    assert!(accepted.is_committed());
    assert!(accepted.trial_cpu(&schedule, || false).is_ok());
}

#[test]
fn experimental_fraction_is_bounded_and_imposes_midpoint_pressure() {
    let mut cfg = config();
    cfg.dimensions = [5, 5, 5];
    cfg.wall_y = false;
    let mask = vec![1u8; 125];
    let base = SparseDomain::new(cfg.clone(), &mask, None, || false).unwrap();
    let node = BoundaryNode {
        dense_index: 31,
        adjacent_interior_dense_index: 37,
        port_id: 5,
    };
    for fractions in [
        &[][..],
        &[0.][..],
        &[0.249][..],
        &[1.001][..],
        &[f64::NAN][..],
        &[f64::INFINITY][..],
        &[0.5, 0.5][..],
    ] {
        assert!(
            PressureDomain::new_with_experimental_fractions(
                base.clone(),
                &[node],
                &[5],
                fractions,
                || false
            )
            .is_err()
        );
    }
    assert!(
        PressureDomain::new_with_experimental_fractions(
            base.clone(),
            &[node],
            &[5],
            &[0.5],
            || true
        )
        .is_err()
    );
    let a = PressureDomain::new_with_experimental_diagonal(base.clone(), &[node], &[5], || false)
        .unwrap();
    let b =
        PressureDomain::new_with_experimental_fractions(base.clone(), &[node], &[5], &[1.], || {
            false
        })
        .unwrap();
    let mid = PressureDomain::new_with_experimental_fractions(
        base.clone(),
        &[node],
        &[5],
        &[0.5],
        || false,
    )
    .unwrap();
    let start = SparseState::at_rest(base).unwrap();
    let reference = PressureState::new(a, start.clone()).unwrap();
    let fraction_one = PressureState::new(b, start.clone()).unwrap();
    let midpoint = PressureState::new(mid, start).unwrap();
    let schedule = vec![
        vec![PortPressure {
            port_id: 5,
            gauge_pa: 0.1
        }];
        2
    ];
    let expected = reference.trial_cpu(&schedule, || false).unwrap();
    let same = fraction_one.trial_cpu(&schedule, || false).unwrap();
    assert_eq!(
        expected.state().sparse().shifted_populations(),
        same.state().sparse().shifted_populations()
    );
    let original = midpoint.sparse().shifted_populations().to_vec();
    let trial = midpoint.trial_cpu(&schedule, || false).unwrap();
    let fields = trial.state().sparse().fields().unwrap();
    let scale = (cfg.spacing_m / cfg.timestep_s).powi(2) / 3.;
    let ghost = (fields[31].density_kg_m3 - cfg.density_kg_m3) * scale;
    let interior = (fields[37].density_kg_m3 - cfg.density_kg_m3) * scale;
    assert!(((ghost + interior) / 2. - 0.1).abs() < 1e-4);
    let residual = trial
        .state()
        .boundary_pressure_residual_pa(&schedule[0], || false)
        .unwrap();
    assert!((residual - ((ghost + interior) / 2. - 0.1).abs()).abs() < 1e-10);
    assert!(
        trial
            .state()
            .boundary_pressure_residual_pa(&[], || false)
            .is_err()
    );
    assert!(
        trial
            .state()
            .boundary_pressure_residual_pa(
                &[PortPressure {
                    port_id: 6,
                    gauge_pa: 0.1
                }],
                || false
            )
            .is_err()
    );
    assert!(
        trial
            .state()
            .boundary_pressure_residual_pa(
                &[PortPressure {
                    port_id: 5,
                    gauge_pa: f64::NAN
                }],
                || false
            )
            .is_err()
    );
    assert!(
        trial
            .state()
            .boundary_pressure_residual_pa(&schedule[0], || true)
            .is_err()
    );
    assert_eq!(trial.state().domain().port_ids(), &[5]);
    assert!(
        trial.diagnostics().mass_balance_residual_kg.abs()
            / trial.diagnostics().initial_interior_mass_kg
            < 1e-8
    );
    trial.commit(pressure_limits()).unwrap();
    assert_eq!(midpoint.sparse().shifted_populations(), original);
}

#[test]
fn transfer_preview_is_target_independent_and_matches_link_ledger() {
    use hemo_core::Error;
    use hemo_solver_3d::{OPPOSITE, WEIGHTS};
    let cfg = config();
    let count = cfg.cells().unwrap();
    let ratios: Vec<_> = (0..count)
        .map(|i| 1. + 0.0001 * (i as f64 * 0.17).sin())
        .collect();
    let velocity: Vec<_> = (0..count)
        .map(|i| [0.0002 * (i as f64 * 0.13).sin(), 0.0001, -0.00008])
        .collect();
    let dense = PressureChannelState::initialize(cfg.clone(), &ratios, &velocity).unwrap();
    for mode in [CollisionMode::Legacy, CollisionMode::RestMassCorrection] {
        let original =
            support::build(cfg.clone(), dense.shifted_populations().to_vec(), 0, mode).unwrap();
        let old_domain = original.domain();
        let base = old_domain.base().clone();
        let dense_ids = base.dense_indices();
        let nodes: Vec<_> = old_domain
            .nodes()
            .map(|n| BoundaryNode {
                dense_index: dense_ids[n.compact_index],
                adjacent_interior_dense_index: dense_ids[n.interior_compact_index],
                port_id: n.port_id,
            })
            .collect();
        let fractions = vec![0.5; nodes.len()];
        let fractional = PressureDomain::new_with_experimental_fractions(
            base,
            &nodes,
            old_domain.port_ids(),
            &fractions,
            || false,
        )
        .unwrap();
        let state = PressureState::new(fractional, original.sparse().clone()).unwrap();
        let snapshot = state.sparse().shifted_populations().to_vec();
        let preview = state.preview_next_transfer(|| false).unwrap();
        let domain = state.domain();
        let topology = domain.base();
        let node_ports: std::collections::BTreeMap<_, _> = domain
            .nodes()
            .map(|n| (n.compact_index, n.port_id))
            .collect();
        let mut sums = std::collections::BTreeMap::<u32, f64>::new();
        for k in 0..topology.fluid_cells() {
            if node_ports.contains_key(&k) {
                continue;
            }
            for q in 0..Q {
                let source = topology.pull_sources()[k * Q + q] as usize;
                if let Some(port) = node_ports.get(&(source / Q)) {
                    *sums.entry(*port).or_default() += (snapshot[source] as f64
                        + WEIGHTS[q] as f64)
                        - (snapshot[k * Q + OPPOSITE[q]] as f64 + WEIGHTS[OPPOSITE[q]] as f64);
                }
            }
        }
        for port in &preview.ports {
            let expected = -sums[&port.port_id] * cfg.density_kg_m3 * cfg.spacing_m.powi(3);
            assert!((expected - port.outward_mass_kg).abs() < 1e-22);
        }
        for (a, b) in [(0.1, -0.06), (-0.08, 0.04), (0., 0.)] {
            let trial = state
                .trial_cpu(
                    &[vec![
                        PortPressure {
                            port_id: 1,
                            gauge_pa: a,
                        },
                        PortPressure {
                            port_id: 2,
                            gauge_pa: b,
                        },
                    ]],
                    || false,
                )
                .unwrap();
            let exchange = &trial.diagnostics().exchanges[0];
            assert_eq!(preview.end_time_s.to_bits(), exchange.end_time_s.to_bits());
            for (x, y) in preview.ports.iter().zip(&exchange.ports) {
                assert_eq!(x.port_id, y.port_id);
                assert_eq!(x.outward_mass_kg.to_bits(), y.outward_mass_kg.to_bits());
                assert_eq!(
                    x.outward_nominal_m3_s.to_bits(),
                    y.outward_nominal_m3_s.to_bits()
                );
            }
            assert!(matches!(
                trial.state().preview_next_transfer(|| false),
                Err(Error::InvalidInput(_))
            ));
        }
        assert!(matches!(
            state.preview_next_transfer(|| true),
            Err(Error::Cancelled)
        ));
        let calls = std::cell::Cell::new(0);
        assert!(matches!(
            state.preview_next_transfer(|| {
                calls.set(calls.get() + 1);
                calls.get() >= 3
            }),
            Err(Error::Cancelled)
        ));
        assert_eq!(state.sparse().shifted_populations(), snapshot);
    }
}
