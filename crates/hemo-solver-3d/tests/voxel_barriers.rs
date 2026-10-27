use hemo_solver_3d::{
    Config, DIRECTIONS, OPPOSITE, Q, WEIGHTS,
    voxel::{
        Domain, VoxelState,
        observe::{Axis, Normal},
    },
};
fn cfg() -> Config {
    Config {
        dimensions: [4, 4, 4],
        spacing_m: 0.01,
        timestep_s: 0.001,
        density_kg_m3: 1000.,
        dynamic_viscosity_pa_s: 1.,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    }
}
fn index(x: usize, y: usize, z: usize) -> usize {
    (z * 4 + y) * 4 + x
}
fn bits() -> Vec<u32> {
    let mut b = vec![0; 64];
    let i = index(1, 1, 1);
    let j = index(2, 1, 1);
    b[i] |= 1 << 1;
    b[j] |= 1 << 2;
    b
}
#[test]
fn barriers_validate_reciprocity_endpoints_bits_and_periodic() {
    let all = vec![1; 64];
    let mut b = bits();
    assert!(Domain::new_with_blocked_links(cfg(), all.clone(), vec![0; 63]).is_err());
    b[index(2, 1, 1)] = 0;
    assert!(Domain::new_with_blocked_links(cfg(), all.clone(), b).is_err());
    for bad in [1, 1 << 19, 1 << 31] {
        let mut b = vec![0; 64];
        b[0] = bad;
        assert!(Domain::new_with_blocked_links(cfg(), all.clone(), b).is_err());
    }
    let mut mask = all.clone();
    mask[index(2, 1, 1)] = 0;
    assert!(Domain::new_with_blocked_links(cfg(), mask, bits()).is_err());
    let empty = Domain::new_with_blocked_links(cfg(), all.clone(), vec![0; 64]).unwrap();
    assert!(empty.blocked_links().is_none());
    let mut p = vec![0; 64];
    p[index(3, 1, 1)] |= 1 << 1;
    p[index(0, 1, 1)] |= 1 << 2;
    assert!(Domain::new_with_blocked_links(cfg(), all, p).is_ok());
}
#[test]
fn independent_one_step_matches_every_population_and_observation() {
    let domain = Domain::new_with_blocked_links(cfg(), vec![1; 64], bits()).unwrap();
    let shifted: Vec<f32> = (0..64 * Q)
        .map(|i| ((i * 37 % 101) as f32 - 50.) * 0.000001)
        .collect();
    let initial = VoxelState::from_shifted(domain, shifted.clone(), 0).unwrap();
    let observed = initial
        .plane_transfer(Axis::X, 1, Normal::Positive)
        .unwrap();
    assert_eq!(observed.forward_blocked_links, 1);
    assert_eq!(observed.reverse_blocked_links, 1);
    let got = initial.trial_cpu(1, || false).unwrap();
    assert_eq!(initial.shifted_populations(), shifted);
    let tau = 0.5
        + 3. * (cfg().dynamic_viscosity_pa_s / cfg().density_kg_m3) * cfg().timestep_s
            / cfg().spacing_m.powi(2);
    let omega = (1. / tau) as f32;
    let base = (WEIGHTS.iter().map(|&w| f64::from(w)).sum::<f64>() - 1.) as f32;
    let mut expected = vec![0f32; 64 * Q];
    for z in 0..4 {
        for y in 0..4 {
            for x in 0..4 {
                let i = index(x, y, z);
                let mut g = [0f32; Q];
                for q in 0..Q {
                    let d = DIRECTIONS[q];
                    let s = [x, y, z].map(|v| v as i32);
                    let sx = (s[0] - d[0] + 4) % 4;
                    let sy = (s[1] - d[1] + 4) % 4;
                    let sz = (s[2] - d[2] + 4) % 4;
                    let j = index(sx as usize, sy as usize, sz as usize);
                    let is_gap = (i == index(1, 1, 1) && j == index(2, 1, 1))
                        || (i == index(2, 1, 1) && j == index(1, 1, 1));
                    g[q] = if is_gap {
                        shifted[i * Q + OPPOSITE[q]]
                    } else {
                        shifted[j * Q + q]
                    };
                }
                let mut delta = base;
                let mut m = [0f32; 3];
                for q in 0..Q {
                    delta += g[q];
                    for (j, v) in m.iter_mut().enumerate() {
                        *v += g[q] * DIRECTIONS[q][j] as f32;
                    }
                }
                let rho = 1. + delta;
                let u = m.map(|x| x / rho);
                let speed = u.iter().map(|x| x * x).sum::<f32>();
                for q in 0..Q {
                    let c = DIRECTIONS[q];
                    let cu = c[0] as f32 * u[0] + c[1] as f32 * u[1] + c[2] as f32 * u[2];
                    let eq = WEIGHTS[q] * (delta + rho * (3. * cu + 4.5 * cu * cu - 1.5 * speed));
                    expected[i * Q + q] = g[q] - omega * (g[q] - eq);
                }
            }
        }
    }
    for (a, b) in expected.iter().zip(got.state().shifted_populations()) {
        assert!((a - b).abs() < 1e-7, "{a} {b}");
    }
    let no = Domain::new(cfg(), vec![1; 64]).unwrap();
    let zero = Domain::new_with_blocked_links(cfg(), vec![1; 64], vec![0; 64]).unwrap();
    let a = VoxelState::from_shifted(no, shifted.clone(), 0)
        .unwrap()
        .trial_cpu(2, || false)
        .unwrap();
    let b = VoxelState::from_shifted(zero, shifted, 0)
        .unwrap()
        .trial_cpu(2, || false)
        .unwrap();
    assert_eq!(
        a.state().shifted_populations(),
        b.state().shifted_populations()
    );
}

#[test]
fn correction_is_explicit_and_preserved_across_cpu_trials() {
    use hemo_solver_3d::voxel::CollisionMode;
    let mut c = cfg();
    c.acceleration_x_m_s2 = 0.001;
    let domain = Domain::new_with_blocked_links(c, vec![1; 64], bits()).unwrap();
    let initial = VoxelState::initialize(domain, &vec![1.; 64], &vec![[0.; 3]; 64]).unwrap();
    let before = initial.shifted_populations().to_vec();
    let corrected = initial
        .clone()
        .with_collision_mode(CollisionMode::RestMassCorrection);
    assert_eq!(initial.collision_mode(), CollisionMode::Legacy);
    assert_eq!(corrected.shifted_populations(), before);
    let full = corrected.trial_cpu(4, || false).unwrap();
    assert_eq!(
        full.state().collision_mode(),
        CollisionMode::RestMassCorrection
    );
    let split = corrected
        .trial_cpu(2, || false)
        .unwrap()
        .commit(hemo_solver_3d::Acceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_drift: 0.1,
        })
        .unwrap()
        .trial_cpu(2, || false)
        .unwrap();
    assert_eq!(
        full.state().shifted_populations(),
        split.state().shifted_populations()
    );
    let restored = VoxelState::from_shifted(
        full.state().domain().clone(),
        full.state().shifted_populations().to_vec(),
        full.state().steps(),
    )
    .unwrap();
    assert_eq!(restored.collision_mode(), CollisionMode::Legacy);
    assert_eq!(
        restored
            .clone()
            .with_collision_mode(CollisionMode::RestMassCorrection)
            .shifted_populations(),
        restored.shifted_populations()
    );
    assert!(corrected.trial_cpu(1, || true).is_err());
    assert_eq!(corrected.shifted_populations(), before);
    let legacy = initial.trial_cpu(4, || false).unwrap();
    assert_eq!(legacy.state().collision_mode(), CollisionMode::Legacy);
    for (&a, &b) in full
        .state()
        .shifted_populations()
        .iter()
        .zip(legacy.state().shifted_populations())
    {
        assert!((a - b).abs() < 1e-5);
    }
    let committed = full
        .commit(hemo_solver_3d::Acceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_drift: 0.001,
        })
        .unwrap();
    assert_eq!(
        committed.collision_mode(),
        CollisionMode::RestMassCorrection
    );
    let zero = VoxelState::initialize(
        Domain::new_with_blocked_links(cfg(), vec![1; 64], bits()).unwrap(),
        &vec![1.; 64],
        &vec![[0.; 3]; 64],
    )
    .unwrap()
    .with_collision_mode(CollisionMode::RestMassCorrection);
    assert!(zero.trial_cpu(2, || false).is_ok());
}

#[test]
#[cfg(feature = "gpu")]
#[ignore = "requires actual hardware Vulkan"]
fn corrected_cpu_vulkan_one_step_and_split_match() {
    use hemo_solver_3d::voxel::{CollisionMode, gpu::VoxelGpu};
    let gpu = VoxelGpu::new_vulkan().unwrap();
    println!("hardware {:?}", gpu.identity());
    for force in [0., 0.001] {
        let mut config = cfg();
        config.acceleration_x_m_s2 = force;
        let d = Domain::new_with_blocked_links(config, vec![1; 64], bits()).unwrap();
        let values: Vec<f32> = (0..64 * Q)
            .map(|i| ((i * 37 % 101) as f32 - 50.) * 0.000001)
            .collect();
        let initial = VoxelState::from_shifted(d, values.clone(), 0)
            .unwrap()
            .with_collision_mode(CollisionMode::RestMassCorrection);
        let c = initial.trial_cpu(1, || false).unwrap();
        let (g, _) = gpu.trial(&initial, 1, || false).unwrap();
        let diff = c
            .state()
            .shifted_populations()
            .iter()
            .zip(g.state().shifted_populations())
            .map(|(&x, &y)| (x - y).abs())
            .fold(0f32, f32::max);
        println!("force={force} single_step_max_diff={diff}");
        assert!(diff < 1e-6);
        let (whole, _) = gpu.trial(&initial, 4, || false).unwrap();
        let (half, _) = gpu.trial(&initial, 2, || false).unwrap();
        let half = half
            .commit(hemo_solver_3d::Acceptance {
                maximum_mach: 0.15,
                maximum_relative_mass_drift: 0.1,
            })
            .unwrap();
        let (split, _) = gpu.trial(&half, 2, || false).unwrap();
        assert_eq!(
            whole.state().collision_mode(),
            CollisionMode::RestMassCorrection
        );
        assert_eq!(
            whole.state().shifted_populations(),
            split.state().shifted_populations()
        );
        assert_eq!(initial.shifted_populations(), values);
        assert!(gpu.trial(&initial, 1, || true).is_err());
    }
}

#[test]
fn corrected_one_step_matches_independent_f64_collision_for_forced_states() {
    use hemo_solver_3d::voxel::CollisionMode;
    for force in [0., 0.001] {
        let mut c = cfg();
        c.acceleration_x_m_s2 = force;
        let b = bits();
        let d = Domain::new_with_blocked_links(c.clone(), vec![1; 64], b.clone()).unwrap();
        let values: Vec<f32> = (0..64 * Q)
            .map(|i| ((i * 37 % 101) as f32 - 50.) * 0.000001)
            .collect();
        let initial = VoxelState::from_shifted(d, values.clone(), 0)
            .unwrap()
            .with_collision_mode(CollisionMode::RestMassCorrection);
        let actual = initial.trial_cpu(1, || false).unwrap();
        let mut max_error = 0f64;
        let omega = f64::from(
            (1.0 / (0.5
                + 3. * (c.dynamic_viscosity_pa_s / c.density_kg_m3) * c.timestep_s
                    / c.spacing_m.powi(2))) as f32,
        );
        let acc = f64::from((force * c.timestep_s.powi(2) / c.spacing_m) as f32);
        for z in 0..4 {
            for y in 0..4 {
                for x in 0..4 {
                    let i = index(x, y, z);
                    let mut g = [0f64; Q];
                    for q in 0..Q {
                        let v = DIRECTIONS[q];
                        let j = index(
                            (x as i32 - v[0]).rem_euclid(4) as usize,
                            (y as i32 - v[1]).rem_euclid(4) as usize,
                            (z as i32 - v[2]).rem_euclid(4) as usize,
                        );
                        g[q] = if b[i] & (1 << OPPOSITE[q]) != 0 {
                            f64::from(values[i * Q + OPPOSITE[q]])
                        } else {
                            f64::from(values[j * Q + q])
                        };
                    }
                    let delta = WEIGHTS.iter().map(|&w| f64::from(w)).sum::<f64>() - 1.
                        + g.iter().sum::<f64>();
                    let rho = 1. + delta;
                    let mut u = [0f64; 3];
                    for q in 0..Q {
                        for (axis, v) in u.iter_mut().enumerate() {
                            *v += g[q] * f64::from(DIRECTIONS[q][axis]);
                        }
                    }
                    u = u.map(|v| v / rho);
                    u[0] += acc * 0.5;
                    let speed = u.iter().map(|v| v * v).sum::<f64>();
                    let mut out = [0f64; Q];
                    for q in 0..Q {
                        let c = DIRECTIONS[q];
                        let cu = (0..3).map(|j| f64::from(c[j]) * u[j]).sum::<f64>();
                        let w = f64::from(WEIGHTS[q]);
                        let eq = w * (delta + rho * (3. * cu + 4.5 * cu * cu - 1.5 * speed));
                        let forcing = w
                            * (1. - 0.5 * omega)
                            * rho
                            * acc
                            * (3. * (f64::from(c[0]) - u[0]) + 9. * cu * f64::from(c[0]));
                        out[q] = g[q] - omega * (g[q] - eq) + forcing;
                    }
                    let correction = (0..Q).map(|q| out[q] - g[q]).sum::<f64>();
                    out[0] -= correction;
                    for (q, &value) in out.iter().enumerate() {
                        max_error = max_error.max(
                            (value - f64::from(actual.state().shifted_populations()[i * Q + q]))
                                .abs(),
                        );
                    }
                }
            }
        }
        println!("force={force} f64_max_population_error={max_error}");
        assert!(max_error < 1e-7);
    }
}
