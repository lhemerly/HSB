use hemo_core::Error;
use hemo_solver_3d::{Config, State};
use std::sync::atomic::{AtomicUsize, Ordering};

fn state() -> State {
    let config = Config {
        dimensions: [8, 8, 8],
        spacing_m: 0.0005,
        timestep_s: 0.2 / 91.,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 100. / 1060.,
        wall_y: true,
    };
    State::initialize(config, &vec![1.; 512], &vec![[0.; 3]; 512]).unwrap()
}

#[test]
fn cpu_cancellation_after_a_complete_step_preserves_the_committed_state() {
    let state = state();
    let snapshot = state.populations().to_vec();
    let calls = AtomicUsize::new(0);
    assert!(matches!(
        state.trial_cpu(8, || calls.fetch_add(1, Ordering::SeqCst) >= 3),
        Err(Error::Cancelled)
    ));
    assert!(calls.load(Ordering::SeqCst) >= 4);
    assert_eq!(state.populations(), snapshot);
    assert_eq!(state.steps(), 0);
}

#[test]
#[cfg(feature = "gpu")]
#[ignore = "requires an actual hardware Vulkan device"]
fn gpu_cancellation_after_a_submitted_chunk_preserves_the_committed_state() {
    use hemo_solver_3d::gpu::GpuSolver;
    let state = state();
    let snapshot = state.populations().to_vec();
    let calls = AtomicUsize::new(0);
    let gpu = GpuSolver::new_vulkan().unwrap();
    assert!(matches!(
        gpu.trial(&state, 65, || calls.fetch_add(1, Ordering::SeqCst) >= 2),
        Err(Error::Cancelled)
    ));
    assert!(calls.load(Ordering::SeqCst) >= 3);
    assert_eq!(state.populations(), snapshot);
    assert_eq!(state.steps(), 0);
}

#[test]
#[cfg(feature = "gpu")]
#[ignore = "requires an actual hardware Vulkan device"]
fn concurrent_gpu_trials_cannot_interleave_error_scopes() {
    use hemo_solver_3d::gpu::GpuSolver;
    use std::sync::{Arc, Barrier};
    let gpu = Arc::new(GpuSolver::new_vulkan().unwrap());
    let state = Arc::new(state());
    let snapshot = state.populations().to_vec();
    let reached = Arc::new(Barrier::new(2));
    let release = Arc::new(Barrier::new(2));
    let calls = Arc::new(AtomicUsize::new(0));
    let worker = {
        let gpu = Arc::clone(&gpu);
        let state = Arc::clone(&state);
        let reached = Arc::clone(&reached);
        let release = Arc::clone(&release);
        let calls = Arc::clone(&calls);
        std::thread::spawn(move || {
            gpu.trial(&state, 2, || {
                if calls.fetch_add(1, Ordering::SeqCst) == 1 {
                    reached.wait();
                    release.wait();
                }
                false
            })
        })
    };
    reached.wait();
    let other = gpu.trial(&state, 1, || false);
    release.wait();
    let completed = worker.join().unwrap();
    assert!(matches!(other, Err(Error::ResourceLimit("D3Q19 GPU busy"))));
    assert!(completed.is_ok());
    assert_eq!(state.populations(), snapshot);
    assert_eq!(state.steps(), 0);
}
