use hemo_core::Error;
use hemo_solver_3d::{
    Acceptance, Config, Q, WEIGHTS,
    voxel::{Domain, VoxelState},
};
use std::sync::atomic::{AtomicUsize, Ordering};

fn config() -> Config {
    Config {
        dimensions: [8, 8, 8],
        spacing_m: 0.0005,
        timestep_s: 0.2 / 91.,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 100. / 1060.,
        wall_y: false,
    }
}
fn mask() -> Vec<u8> {
    (0..512)
        .map(|i| {
            let x = i % 8;
            let y = (i / 8) % 8;
            let z = i / 64;
            u8::from(!(y == 0 || z == 0 || (x == 3 && y == 3 && (2..=4).contains(&z))))
        })
        .collect()
}
fn state() -> VoxelState {
    VoxelState::initialize(
        Domain::new(config(), mask()).unwrap(),
        &vec![1.; 512],
        &vec![[0.; 3]; 512],
    )
    .unwrap()
}

#[test]
fn observation_gauges_and_periodic_link_geometry_are_read_only() {
    use hemo_solver_3d::{
        DIRECTIONS,
        voxel::observe::{Axis, Normal, PressureGauge},
    };
    let initial = state();
    let before = initial.shifted_populations().to_vec();
    let mean = initial.pressure(PressureGauge::MeanFluid).unwrap();
    let fixed = initial
        .pressure(PressureGauge::ReferenceDensityKgM3(1059.))
        .unwrap();
    let scale = (config().spacing_m / config().timestep_s).powi(2) / 3.;
    for (i, (a, b)) in mean.values_pa.iter().zip(&fixed.values_pa).enumerate() {
        if initial.domain().mask()[i] == 0 {
            assert!(a.is_none() && b.is_none());
        } else {
            assert!(
                (b.unwrap() - a.unwrap() - (mean.reference_density_kg_m3 - 1059.) * scale).abs()
                    < 1e-10
            );
        }
    }
    for bad in [0., -1., f64::NAN, f64::INFINITY] {
        assert!(
            initial
                .pressure(PressureGauge::ReferenceDensityKgM3(bad))
                .is_err()
        );
    }
    for axis in [Axis::X, Axis::Y, Axis::Z] {
        for layer in 0..8 {
            let positive = initial
                .plane_transfer(axis, layer, Normal::Positive)
                .unwrap();
            let negative = initial
                .plane_transfer(axis, layer, Normal::Negative)
                .unwrap();
            assert_eq!(positive.mass_kg, -negative.mass_kg);
            // Independently enumerate all fluid origins and directions, including
            // transversely shifted neighbors and the periodic wrap.
            let k = match axis {
                Axis::X => 0,
                Axis::Y => 1,
                Axis::Z => 2,
            };
            let mut net = 0.;
            let mut counts = [0usize; 4];
            for i in 0..512 {
                if initial.domain().mask()[i] == 0 {
                    continue;
                }
                let pos = [i % 8, (i / 8) % 8, i / 64];
                for (q, c) in DIRECTIONS.iter().enumerate() {
                    let sign = if c[k] == 1 && pos[k] == layer {
                        1
                    } else if c[k] == -1 && pos[k] == (layer + 1) % 8 {
                        -1
                    } else {
                        continue;
                    };
                    let dest = [0, 1, 2].map(|j| (pos[j] as i32 + c[j] + 8) as usize % 8);
                    let j = (dest[2] * 8 + dest[1]) * 8 + dest[0];
                    let blocked = initial.domain().mask()[j] == 0;
                    counts[if sign == 1 {
                        if blocked { 2 } else { 0 }
                    } else if blocked {
                        3
                    } else {
                        1
                    }] += 1;
                    if !blocked {
                        net += f64::from(sign)
                            * (f64::from(before[i * Q + q]) + f64::from(WEIGHTS[q]));
                    }
                }
            }
            assert_eq!(
                counts,
                [
                    positive.forward_open_links,
                    positive.reverse_open_links,
                    positive.forward_blocked_links,
                    positive.reverse_blocked_links
                ]
            );
            assert!(
                (positive.mass_kg - net * config().density_kg_m3 * config().spacing_m.powi(3))
                    .abs()
                    < 1e-20
            );
        }
        assert!(initial.plane_transfer(axis, 8, Normal::Positive).is_err());
    }
    assert_eq!(initial.shifted_populations(), before);
    assert_eq!(initial.steps(), 0);
}
fn limits() -> Acceptance {
    Acceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_drift: 0.002,
    }
}

#[test]
fn domain_and_state_inputs_are_checked() {
    let mut c = config();
    c.wall_y = true;
    assert!(Domain::new(c, mask()).is_err());
    assert!(Domain::new(config(), vec![0; 512]).is_err());
    assert!(Domain::new(config(), vec![1; 511]).is_err());
    let mut bad = mask();
    bad[0] = 2;
    assert!(Domain::new(config(), bad).is_err());
    let domain = Domain::new(config(), mask()).unwrap();
    assert!(VoxelState::from_shifted(domain.clone(), vec![0.; 511 * Q], 0).is_err());
    let mut bad = vec![0.; 512 * Q];
    bad[0] = f32::NAN;
    assert!(VoxelState::from_shifted(domain.clone(), bad, 0).is_err());
    assert!(VoxelState::initialize(domain, &[1.], &[[0.; 3]]).is_err());
    let initial = state();
    assert!(initial.trial_cpu(0, || false).is_err());
    assert!(initial.trial_cpu(8193, || false).is_err());
    let exhausted = VoxelState::from_shifted(
        initial.domain().clone(),
        initial.shifted_populations().to_vec(),
        usize::MAX,
    )
    .unwrap();
    assert!(
        matches!(exhausted.trial_cpu(1, || false), Err(f) if matches!(f.cause, Error::ResourceLimit(_)))
    );
}

#[test]
fn trial_fields_restore_and_rejection_preserve_committed_state() {
    let initial = state();
    let snapshot = initial.shifted_populations().to_vec();
    let fields = initial.fields().unwrap();
    assert_eq!(
        fields.iter().filter(|v| v.is_some()).count(),
        initial.domain().fluid_cells()
    );
    assert_eq!(
        fields.iter().filter(|v| v.is_none()).count(),
        512 - initial.domain().fluid_cells()
    );
    let trial = initial.trial_cpu(5, || false).unwrap();
    assert_eq!(initial.shifted_populations(), snapshot);
    assert_eq!(initial.steps(), 0);
    let clone = trial.state().clone();
    assert!(!clone.is_committed());
    assert!(
        matches!(clone.trial_cpu(1, || false), Err(e) if matches!(e.cause, Error::InvalidInput(_)) && e.completed_steps == 0)
    );
    assert!(hemo_solver_3d::voxel::sparse::SparseState::from_dense(&clone, || false).is_err());
    assert!(
        !clone
            .clone()
            .with_collision_mode(hemo_solver_3d::voxel::CollisionMode::RestMassCorrection)
            .is_committed()
    );
    let saved = clone.shifted_populations().to_vec();
    let restored = VoxelState::from_shifted(clone.domain().clone(), saved, clone.steps()).unwrap();
    assert_eq!(restored.fields().unwrap(), clone.fields().unwrap());
    assert_eq!(restored.time_s(), 5. * config().timestep_s);
    assert!(trial.diagnostics().maximum_mach > 0.);
    let mut detached = *trial.diagnostics();
    detached.maximum_mach = 0.;
    assert_eq!(detached.maximum_mach, 0.);
    assert!(matches!(
        trial.commit(Acceptance {
            maximum_mach: 0.,
            maximum_relative_mass_drift: 0.002
        }),
        Err(Error::Numerical(_))
    ));
    assert_eq!(initial.shifted_populations(), snapshot);
    let committed = initial
        .trial_cpu(5, || false)
        .unwrap()
        .commit(limits())
        .unwrap();
    assert_eq!(committed.steps(), 5);
    assert!(committed.is_committed());
    assert!(hemo_solver_3d::voxel::sparse::SparseState::from_dense(&committed, || false).is_ok());
    let split = committed
        .trial_cpu(3, || false)
        .unwrap()
        .commit(limits())
        .unwrap();
    let single = initial
        .trial_cpu(8, || false)
        .unwrap()
        .commit(limits())
        .unwrap();
    assert_eq!(split.shifted_populations(), single.shifted_populations());
}

#[test]
fn cpu_cancellation_reports_completed_steps_and_keeps_state() {
    let initial = state();
    let snapshot = initial.shifted_populations().to_vec();
    let calls = AtomicUsize::new(0);
    let failure = initial
        .trial_cpu(8, || calls.fetch_add(1, Ordering::SeqCst) >= 3)
        .unwrap_err();
    assert_eq!(failure.cause, Error::Cancelled);
    assert!(failure.completed_steps >= 1);
    assert!(failure.completed_steps < 8);
    assert_eq!(initial.shifted_populations(), snapshot);
    assert_eq!(initial.steps(), 0);
}

fn unstable() -> VoxelState {
    let mut c = config();
    c.acceleration_x_m_s2 = 0.;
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
    let shifted = f
        .iter()
        .enumerate()
        .map(|(i, &v)| v - WEIGHTS[i % Q])
        .collect();
    VoxelState::from_shifted(Domain::new(c, vec![1; 512]).unwrap(), shifted, 0).unwrap()
}

#[test]
fn cpu_intermediate_failure_identifies_cell_without_mutation() {
    let initial = unstable();
    let snapshot = initial.shifted_populations().to_vec();
    let err = initial.trial_cpu(1, || false).unwrap_err();
    assert!(matches!(err.cause, Error::Numerical(_)));
    assert_eq!(err.completed_steps, 0);
    assert!(err.failing_cell.is_some());
    assert_eq!(initial.shifted_populations(), snapshot);
}

#[test]
#[cfg(feature = "gpu")]
#[ignore = "requires an actual hardware Vulkan device"]
fn gpu_parity_cancellation_and_failure_report_progress() {
    use hemo_solver_3d::voxel::gpu::VoxelGpu;
    let gpu = VoxelGpu::new_vulkan().unwrap();
    assert_eq!(gpu.identity().backend, "Vulkan");
    let initial = state();
    let before = initial.shifted_populations().to_vec();
    let cpu = initial.trial_cpu(1, || false).unwrap();
    let (other, timing) = gpu.trial(&initial, 1, || false).unwrap();
    let staged = other.state().clone();
    assert!(!staged.is_committed());
    assert!(
        matches!(gpu.trial(&staged, 1, || false), Err(e) if matches!(e.cause, Error::InvalidInput(_)) && e.completed_steps == 0)
    );
    let accepted = other.commit(limits()).unwrap();
    assert!(accepted.is_committed());
    assert!(gpu.trial(&accepted, 1, || false).is_ok());
    assert!(timing.allocated_buffer_bytes < 128 * 1024 * 1024);
    for (&a, &b) in cpu
        .state()
        .shifted_populations()
        .iter()
        .zip(accepted.shifted_populations())
    {
        assert!((a - b).abs() < 2e-6);
    }
    let calls = AtomicUsize::new(0);
    let failure = gpu
        .trial(&initial, 65, || calls.fetch_add(1, Ordering::SeqCst) >= 2)
        .unwrap_err();
    assert_eq!(failure.cause, Error::Cancelled);
    assert_eq!(failure.completed_steps, 64);
    assert_eq!(initial.shifted_populations(), before);
    let bad = unstable();
    let bad_before = bad.shifted_populations().to_vec();
    let failure = gpu.trial(&bad, 65, || false).unwrap_err();
    assert!(matches!(failure.cause, Error::Numerical(_)));
    assert_eq!(failure.completed_steps, 0);
    assert!(failure.gpu_status.is_some());
    assert_eq!(bad.shifted_populations(), bad_before);
}

#[test]
#[cfg(feature = "gpu")]
#[ignore = "requires an actual hardware Vulkan device"]
fn gpu_simultaneous_use_is_rejected() {
    use hemo_solver_3d::voxel::gpu::VoxelGpu;
    use std::sync::{Arc, Barrier};
    let gpu = Arc::new(VoxelGpu::new_vulkan().unwrap());
    let state = Arc::new(state());
    let before = state.shifted_populations().to_vec();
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
    let concurrent = gpu.trial(&state, 1, || false);
    release.wait();
    let complete = worker.join().unwrap();
    assert!(matches!(concurrent,Err(f) if matches!(f.cause,Error::ResourceLimit(_))));
    assert!(complete.is_ok());
    assert_eq!(state.shifted_populations(), before);
}
