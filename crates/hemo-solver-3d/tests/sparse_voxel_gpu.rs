#![cfg(feature = "gpu")]
use hemo_solver_3d::{
    Acceptance, Config, Q,
    voxel::{
        CollisionMode, Domain, VoxelState,
        gpu::VoxelGpu,
        sparse::{SparseDomain, SparseState, gpu::SparseVoxelGpu},
    },
};
fn cfg(force: f64) -> Config {
    Config {
        dimensions: [5, 4, 3],
        spacing_m: 0.01,
        timestep_s: 0.001,
        density_kg_m3: 1000.,
        dynamic_viscosity_pa_s: 1.,
        acceleration_x_m_s2: force,
        wall_y: false,
    }
}
fn idx(x: usize, y: usize, z: usize) -> usize {
    (z * 4 + y) * 5 + x
}
fn fixture(kind: u8, force: f64, mode: CollisionMode) -> VoxelState {
    let mut mask = vec![1; 60];
    if kind > 0 {
        mask[idx(2, 2, 1)] = 0;
        mask[idx(4, 0, 2)] = 0;
    }
    let mut bits = vec![0; 60];
    if kind == 2 {
        let a = idx(1, 1, 1);
        let b = idx(2, 1, 1);
        bits[a] |= 1 << 1;
        bits[b] |= 1 << 2;
        let a = idx(4, 1, 0);
        let b = idx(0, 1, 0);
        bits[a] |= 1 << 1;
        bits[b] |= 1 << 2;
    }
    let d = Domain::new_with_blocked_links(cfg(force), mask, bits).unwrap();
    let g = (0..60 * Q)
        .map(|i| ((i * 37 % 101) as f32 - 50.) * 0.000001)
        .collect();
    VoxelState::from_shifted(d, g, 0)
        .unwrap()
        .with_collision_mode(mode)
}
fn acceptance() -> Acceptance {
    Acceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_drift: 0.0001,
    }
}
fn compare(a: &SparseState, b: &SparseState) {
    assert_eq!(a.domain().dense_indices(), b.domain().dense_indices());
    let m = a
        .shifted_populations()
        .iter()
        .zip(b.shifted_populations())
        .map(|(a, b)| (a - b).abs())
        .fold(0f32, f32::max);
    assert!(m <= 1e-7, "population {m}");
    let cfg = a.domain().config();
    let c2 = (cfg.spacing_m / cfg.timestep_s).powi(2);
    let af = a.fields().unwrap();
    let bf = b.fields().unwrap();
    for (a, b) in af.iter().zip(&bf) {
        for (x, y) in a.velocity_m_s.iter().zip(b.velocity_m_s) {
            assert!((x - y).abs() <= 1e-7);
        }
        assert!((a.density_kg_m3 - b.density_kg_m3).abs() * c2 / 3. <= 0.1);
    }
}
#[test]
#[ignore = "requires actual hardware Vulkan"]
fn hardware_sparse_matches_cpu_dense_and_split_preserves_state() {
    let gpu = SparseVoxelGpu::new_vulkan().unwrap();
    let dense_gpu = VoxelGpu::new_vulkan().unwrap();
    assert_eq!(gpu.identity().backend, "Vulkan");
    for kind in 0..=2 {
        for force in [0., 0.001] {
            for mode in [CollisionMode::Legacy, CollisionMode::RestMassCorrection] {
                let dense = fixture(kind, force, mode);
                let state = SparseState::from_dense(&dense, || false).unwrap();
                let before = state.shifted_populations().to_vec();
                for steps in [1, 7] {
                    let cpu = state
                        .trial_cpu(steps, || false)
                        .unwrap()
                        .commit(acceptance())
                        .unwrap();
                    let (trial, timing) = gpu.trial(&state, steps, || false).unwrap();
                    assert!(timing.allocated_buffer_bytes <= 128 * 1024 * 1024);
                    if steps == 1 {
                        let staged = trial.state().clone();
                        assert!(!staged.is_committed());
                        assert!(gpu.trial(&staged, 1, || false).is_err());
                        assert!(staged.trial_cpu(1, || false).is_err());
                    }
                    let actual = trial.commit(acceptance()).unwrap();
                    assert!(actual.is_committed());
                    compare(&cpu, &actual);
                    let (dense_trial, _) = dense_gpu.trial(&dense, steps, || false).unwrap();
                    let dense_actual = dense_trial.commit(acceptance()).unwrap();
                    let dense_sparse = SparseState::from_dense(&dense_actual, || false).unwrap();
                    compare(&dense_sparse, &actual);
                }
                let full = gpu
                    .trial(&state, 7, || false)
                    .unwrap()
                    .0
                    .commit(acceptance())
                    .unwrap();
                let part = gpu
                    .trial(&state, 3, || false)
                    .unwrap()
                    .0
                    .commit(acceptance())
                    .unwrap();
                let split = gpu
                    .trial(&part, 4, || false)
                    .unwrap()
                    .0
                    .commit(acceptance())
                    .unwrap();
                assert_eq!(full.shifted_populations(), split.shifted_populations());
                assert!(gpu.trial(&state, 0, || false).is_err());
                assert!(gpu.trial(&state, 1, || true).is_err());
                assert_eq!(state.shifted_populations(), before);
                let trial = gpu.trial(&state, 2, || false).unwrap().0;
                assert!(
                    trial
                        .commit(Acceptance {
                            maximum_mach: 0.,
                            maximum_relative_mass_drift: 0.1
                        })
                        .is_err()
                );
                assert_eq!(state.shifted_populations(), before);
            }
        }
    }
}
#[test]
#[ignore = "requires actual hardware Vulkan"]
fn gpu_resource_limit_rejects_before_submission() {
    let mut c = cfg(0.);
    c.dimensions = [77; 3];
    let mask = vec![1; 77 * 77 * 77];
    let domain = SparseDomain::new(c, &mask, None, || false).unwrap();
    let state = SparseState::at_rest(domain).unwrap();
    let before = state.shifted_populations().len();
    let gpu = SparseVoxelGpu::new_vulkan().unwrap();
    let err = gpu.trial(&state, 1, || false).unwrap_err();
    assert!(matches!(err.cause, hemo_core::Error::ResourceLimit(_)));
    assert_eq!(state.steps(), 0);
    assert_eq!(state.shifted_populations().len(), before);
}
