#![cfg(feature = "gpu")]
use hemo_solver_3d::{
    Config,
    pressure_channel::PressureChannelState,
    voxel::{
        CollisionMode,
        sparse::pressure::{Acceptance, PortPressure, PressureState, gpu::PressureGpu},
    },
};
#[path = "../examples/support/sparse_pressure_channel.rs"]
mod support;
fn initial(mode: CollisionMode) -> PressureState {
    let cfg = Config {
        dimensions: [8, 6, 5],
        spacing_m: 0.0005,
        timestep_s: 0.2 / 91.,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: true,
    };
    let n = cfg.cells().unwrap();
    let density = (0..n)
        .map(|i| 1. + 0.0001 * (i as f64 * 0.17).sin())
        .collect::<Vec<_>>();
    let velocity = (0..n)
        .map(|i| [0.0002 * (i as f64 * 0.13).sin(), 0.0001, -0.00008])
        .collect::<Vec<_>>();
    let dense = PressureChannelState::initialize(cfg.clone(), &density, &velocity).unwrap();
    support::build(cfg, dense.shifted_populations().to_vec(), 0, mode).unwrap()
}
fn schedule(steps: usize) -> Vec<Vec<PortPressure>> {
    (0..steps)
        .map(|i| {
            let a = 0.09 * (i as f64 * 0.19).sin();
            let b = 0.06 * (i as f64 * 0.13).cos();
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
        .collect()
}
fn limits() -> Acceptance {
    Acceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_balance_residual: 1e-8,
    }
}
#[test]
#[ignore = "requires actual hardware Vulkan"]
fn pressure_gpu_matches_cpu_over_multiple_chunks_and_preserves_state() {
    let gpu = PressureGpu::new_vulkan().unwrap();
    assert_eq!(gpu.identity().backend, "Vulkan");
    for mode in [CollisionMode::Legacy, CollisionMode::RestMassCorrection] {
        let base = initial(mode);
        let before = base.sparse().shifted_populations().to_vec();
        let schedule = schedule(70);
        for count in [1, 7, 70] {
            let cpu = base.trial_cpu(&schedule[..count], || false).unwrap();
            let (trial, timing) = gpu.trial(&base, &schedule[..count], || false).unwrap();
            if count == 1 {
                let staged = trial.state().clone();
                assert!(!staged.is_committed());
                assert!(gpu.trial(&staged, &schedule[..1], || false).is_err());
                assert!(staged.trial_cpu(&schedule[..1], || false).is_err());
                assert!(staged.sparse().trial_cpu(1, || false).is_err());
            }
            assert!(timing.allocated_buffer_bytes <= 128 * 1024 * 1024);
            assert!(timing.chunk_capacity <= 64);
            assert!(
                trial.diagnostics().mass_balance_residual_kg.abs()
                    / trial.diagnostics().initial_interior_mass_kg
                    <= 1e-8
            );
            let max = cpu
                .state()
                .sparse()
                .shifted_populations()
                .iter()
                .zip(trial.state().sparse().shifted_populations())
                .map(|(a, b)| (a - b).abs())
                .fold(0f32, f32::max);
            assert!(max <= 2e-7, "population error {max}");
            let c = base.sparse().domain().config();
            let scale = (c.spacing_m / c.timestep_s).powi(2) / 3.;
            let cf = cpu.state().sparse().fields().unwrap();
            let gf = trial.state().sparse().fields().unwrap();
            for (a, b) in cf.iter().zip(&gf) {
                for (x, y) in a.velocity_m_s.iter().zip(b.velocity_m_s) {
                    assert!((x - y).abs() <= 1e-4)
                }
                assert!((a.density_kg_m3 - b.density_kg_m3).abs() * scale <= 0.001);
            }
            for (a, b) in cpu
                .diagnostics()
                .exchanges
                .iter()
                .zip(&trial.diagnostics().exchanges)
            {
                for (x, y) in a.ports.iter().zip(&b.ports) {
                    assert_eq!(x.port_id, y.port_id);
                    assert!((x.outward_mass_kg - y.outward_mass_kg).abs() <= 1e-11)
                }
                assert!((a.collision_mass_change_kg - b.collision_mass_change_kg).abs() <= 1e-11);
            }
            cpu.commit(limits()).unwrap();
            let accepted = trial.commit(limits()).unwrap();
            assert!(accepted.is_committed());
            if count == 1 {
                assert!(gpu.trial(&accepted, &schedule[..1], || false).is_ok());
            }
        }
        let full = gpu
            .trial(&base, &schedule[..7], || false)
            .unwrap()
            .0
            .commit(limits())
            .unwrap();
        let first = gpu
            .trial(&base, &schedule[..3], || false)
            .unwrap()
            .0
            .commit(limits())
            .unwrap();
        let split = gpu
            .trial(&first, &schedule[3..7], || false)
            .unwrap()
            .0
            .commit(limits())
            .unwrap();
        assert_eq!(
            full.sparse().shifted_populations(),
            split.sparse().shifted_populations()
        );
        assert!(gpu.trial(&base, &[], || false).is_err());
        assert!(gpu.trial(&base, &schedule[..1], || true).is_err());
        let invalid = vec![vec![
            PortPressure {
                port_id: 1,
                gauge_pa: f64::NAN,
            },
            PortPressure {
                port_id: 2,
                gauge_pa: 0.,
            },
        ]];
        assert!(gpu.trial(&base, &invalid, || false).is_err());
        let t = gpu.trial(&base, &schedule[..1], || false).unwrap().0;
        assert!(
            t.commit(Acceptance {
                maximum_mach: 0.,
                maximum_relative_mass_balance_residual: 1e-8
            })
            .is_err()
        );
        assert_eq!(base.sparse().shifted_populations(), before);
    }
}
#[test]
#[ignore = "requires actual hardware Vulkan"]
fn three_port_irregular_mask_gpu_matches_cpu() {
    use hemo_solver_3d::{
        Q,
        voxel::sparse::{
            SparseDomain, SparseState,
            pressure::{BoundaryNode, PressureDomain},
        },
    };
    let cfg = Config {
        dimensions: [6, 6, 5],
        spacing_m: 0.0005,
        timestep_s: 0.2 / 91.,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let at = |x: usize, y: usize, z: usize| (z * 6 + y) * 6 + x;
    let mut mask = vec![0u8; 180];
    let mut nodes = Vec::new();
    for z in 1..4 {
        for y in 1..5 {
            for x in 1..5 {
                mask[at(x, y, z)] = 1;
            }
            for &(x, interior, port) in &[(0, 1, 3), (5, 4, 7)] {
                let i = at(x, y, z);
                mask[i] = 1;
                nodes.push(BoundaryNode {
                    dense_index: i as u32,
                    adjacent_interior_dense_index: at(interior, y, z) as u32,
                    port_id: port,
                });
            }
        }
        for x in 1..5 {
            let i = at(x, 0, z);
            mask[i] = 1;
            nodes.push(BoundaryNode {
                dense_index: i as u32,
                adjacent_interior_dense_index: at(x, 1, z) as u32,
                port_id: 42,
            });
        }
    }
    let base = SparseDomain::new(cfg, &mask, None, || false).unwrap();
    let domain = PressureDomain::new(base.clone(), &nodes, &[42, 3, 7], || false).unwrap();
    let seed = (0..base.fluid_cells() * Q)
        .map(|i| ((i * 37 % 101) as f32 - 50.) * 0.000001)
        .collect();
    let state =
        PressureState::new(domain, SparseState::from_shifted(base, seed, 0).unwrap()).unwrap();
    let row = vec![
        PortPressure {
            port_id: 3,
            gauge_pa: 0.1,
        },
        PortPressure {
            port_id: 7,
            gauge_pa: -0.1,
        },
        PortPressure {
            port_id: 42,
            gauge_pa: 0.02,
        },
    ];
    let sched = vec![row; 8];
    let cpu = state.trial_cpu(&sched, || false).unwrap();
    let gpu = PressureGpu::new_vulkan().unwrap();
    let actual = gpu.trial(&state, &sched, || false).unwrap().0;
    let max = cpu
        .state()
        .sparse()
        .shifted_populations()
        .iter()
        .zip(actual.state().sparse().shifted_populations())
        .map(|(a, b)| (a - b).abs())
        .fold(0f32, f32::max);
    assert!(max <= 2e-7);
    assert!(
        actual.diagnostics().mass_balance_residual_kg.abs()
            / actual.diagnostics().initial_interior_mass_kg
            <= 1e-8
    );
    for (a, b) in cpu
        .diagnostics()
        .exchanges
        .iter()
        .zip(&actual.diagnostics().exchanges)
    {
        assert_eq!(
            b.ports.iter().map(|p| p.port_id).collect::<Vec<_>>(),
            vec![3, 7, 42]
        );
        for (x, y) in a.ports.iter().zip(&b.ports) {
            assert!((x.outward_mass_kg - y.outward_mass_kg).abs() <= 1e-11)
        }
        assert!((a.collision_mass_change_kg - b.collision_mass_change_kg).abs() <= 1e-11);
    }
    cpu.commit(limits()).unwrap();
    actual.commit(limits()).unwrap();
}
#[test]
#[ignore = "requires actual hardware Vulkan"]
fn large_compact_pressure_resource_limit_is_checked_before_submission() {
    use hemo_solver_3d::voxel::sparse::{
        SparseDomain, SparseState,
        pressure::{BoundaryNode, PressureDomain},
    };
    let cfg = Config {
        dimensions: [77; 3],
        spacing_m: 0.01,
        timestep_s: 0.001,
        density_kg_m3: 1000.,
        dynamic_viscosity_pa_s: 1.,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let mask = vec![1u8; 77 * 77 * 77];
    let base = SparseDomain::new(cfg, &mask, None, || false).unwrap();
    let domain = PressureDomain::new(
        base.clone(),
        &[BoundaryNode {
            dense_index: 0,
            adjacent_interior_dense_index: 1,
            port_id: 4,
        }],
        &[4],
        || false,
    )
    .unwrap();
    let state = PressureState::new(domain, SparseState::at_rest(base).unwrap()).unwrap();
    let gpu = PressureGpu::new_vulkan().unwrap();
    let failed = gpu
        .trial(
            &state,
            &[vec![PortPressure {
                port_id: 4,
                gauge_pa: 0.,
            }]],
            || false,
        )
        .unwrap_err();
    assert!(matches!(failed.cause, hemo_core::Error::ResourceLimit(_)));
    assert_eq!(state.sparse().steps(), 0);
}
#[test]
#[ignore = "requires actual hardware Vulkan"]
fn chunk_capacity_adapts_to_the_buffer_budget() {
    use hemo_solver_3d::voxel::sparse::{
        SparseDomain, SparseState,
        pressure::{BoundaryNode, PressureDomain},
    };
    let cfg = Config {
        dimensions: [64; 3],
        spacing_m: 0.01,
        timestep_s: 0.001,
        density_kg_m3: 1000.,
        dynamic_viscosity_pa_s: 1.,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let mask = vec![1u8; 64 * 64 * 64];
    let base = SparseDomain::new(cfg, &mask, None, || false).unwrap();
    let domain = PressureDomain::new(
        base.clone(),
        &[BoundaryNode {
            dense_index: 0,
            adjacent_interior_dense_index: 1,
            port_id: 4,
        }],
        &[4],
        || false,
    )
    .unwrap();
    let state = PressureState::new(
        domain,
        SparseState::at_rest(base)
            .unwrap()
            .with_collision_mode(CollisionMode::RestMassCorrection),
    )
    .unwrap();
    let schedule = vec![
        vec![PortPressure {
            port_id: 4,
            gauge_pa: 0.
        }];
        65
    ];
    let gpu = PressureGpu::new_vulkan().unwrap();
    let (trial, timing) = gpu.trial(&state, &schedule, || false).unwrap();
    assert!(timing.chunk_capacity < 64 && timing.chunks > 2);
    assert!(timing.allocated_buffer_bytes <= 128 * 1024 * 1024);
    trial.commit(limits()).unwrap();
    assert_eq!(state.sparse().steps(), 0);
}

#[test]
#[ignore = "requires actual hardware Vulkan"]
fn fractional_pressure_gpu_preserves_unit_fraction_and_matches_cpu() {
    use hemo_solver_3d::voxel::sparse::{
        SparseDomain, SparseState,
        pressure::{BoundaryNode, PressureDomain},
    };
    let cfg = Config {
        dimensions: [5, 5, 5],
        spacing_m: 0.0005,
        timestep_s: 0.2 / 91.,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let base = SparseDomain::new(cfg, &[1; 125], None, || false).unwrap();
    let node = BoundaryNode {
        dense_index: 31,
        adjacent_interior_dense_index: 37,
        port_id: 5,
    };
    let state = |fraction: Option<f64>| {
        let domain = match fraction {
            Some(f) => PressureDomain::new_with_experimental_fractions(
                base.clone(),
                &[node],
                &[5],
                &[f],
                || false,
            )
            .unwrap(),
            None => {
                PressureDomain::new_with_experimental_diagonal(base.clone(), &[node], &[5], || {
                    false
                })
                .unwrap()
            }
        };
        PressureState::new(domain, SparseState::at_rest(base.clone()).unwrap()).unwrap()
    };
    let schedule = vec![
        vec![PortPressure {
            port_id: 5,
            gauge_pa: 0.1
        }];
        3
    ];
    let gpu = PressureGpu::new_vulkan().unwrap();
    let old = gpu.trial(&state(None), &schedule, || false).unwrap().0;
    let one = gpu.trial(&state(Some(1.)), &schedule, || false).unwrap().0;
    assert_eq!(
        old.state().sparse().shifted_populations(),
        one.state().sparse().shifted_populations()
    );
    let start = state(Some(0.5));
    let cpu = start.trial_cpu(&schedule, || false).unwrap();
    let device = gpu.trial(&start, &schedule, || false).unwrap().0;
    let max = cpu
        .state()
        .sparse()
        .shifted_populations()
        .iter()
        .zip(device.state().sparse().shifted_populations())
        .map(|(a, b)| (a - b).abs())
        .fold(0f32, f32::max);
    assert!(max <= 2e-7);
    assert!(
        device.diagnostics().mass_balance_residual_kg.abs()
            / device.diagnostics().initial_interior_mass_kg
            <= 1e-8
    );
}
