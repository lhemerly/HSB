//! Exercise an invalid intermediate state without corrupting the committed one.
use hemo_core::Error;
use hemo_solver_3d::{Config, Q, State};

fn unstable_trial() -> State {
    let config = Config {
        dimensions: [8, 8, 8],
        spacing_m: 0.0005,
        timestep_s: 0.2 / 91.,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let mut f = vec![0f32; 512 * Q];
    for node in 0..512 {
        f[node * Q] = 1.;
    }
    let cell = |x: usize| (8 + 1) * 8 + x;
    let center = cell(0);
    f[center * Q] = 0.05;
    f[center * Q + 1] = 0.475;
    f[center * Q + 2] = 0.475;
    for node in [cell(7), cell(1)] {
        f[node * Q] = 1.94;
        f[node * Q + 1] = -0.47;
        f[node * Q + 2] = -0.47;
    }
    // Every initial node has positive density and zero momentum. Streaming
    // combines the two negative populations at the center, producing invalid
    // density. Negative individual populations are allowed by the input API.
    State::from_populations(config, f, 0).unwrap()
}

#[test]
fn cpu_rejects_invalid_intermediate_density_without_mutation() {
    let state = unstable_trial();
    let before = state.populations().to_vec();
    assert!(matches!(
        state.trial_cpu(1, || false),
        Err(Error::Numerical(_))
    ));
    assert_eq!(state.populations(), before);
    assert_eq!(state.steps(), 0);
}

#[test]
#[cfg(feature = "gpu")]
#[ignore = "requires an actual hardware Vulkan device"]
fn gpu_reports_intermediate_failure_without_mutation() {
    use hemo_solver_3d::gpu::GpuSolver;
    let state = unstable_trial();
    let before = state.populations().to_vec();
    let gpu = GpuSolver::new_vulkan().unwrap();
    assert!(matches!(
        gpu.trial(&state, 1, || false),
        Err(Error::Numerical(_))
    ));
    assert_eq!(state.populations(), before);
    assert_eq!(state.steps(), 0);
}
