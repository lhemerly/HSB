use hemo_solver_3d::{
    Acceptance, Config, DIRECTIONS, OPPOSITE, Q,
    voxel::{
        CollisionMode, Domain, VoxelState,
        sparse::{SparseDomain, SparseState},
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
fn at(x: usize, y: usize, z: usize) -> usize {
    (z * 4 + y) * 5 + x
}
fn acceptance() -> Acceptance {
    Acceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_drift: 0.01,
    }
}
fn fixture(kind: u8, force: f64, mode: CollisionMode) -> VoxelState {
    let mut mask = vec![1; 60];
    if kind > 0 {
        mask[at(2, 2, 1)] = 0;
        mask[at(4, 0, 2)] = 0;
    }
    let mut bits = vec![0; 60];
    if kind == 2 {
        let a = at(1, 1, 1);
        let b = at(2, 1, 1);
        bits[a] |= 1 << 1;
        bits[b] |= 1 << 2;
        let a = at(4, 1, 0);
        let b = at(0, 1, 0);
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
fn independent_sources(state: &VoxelState, sparse: &SparseState) {
    let [nx, ny, nz] = state.domain().config().dimensions;
    let mut map = vec![usize::MAX; nx * ny * nz];
    for (k, &i) in sparse.domain().dense_indices().iter().enumerate() {
        map[i as usize] = k;
    }
    for (k, &i) in sparse.domain().dense_indices().iter().enumerate() {
        let i = i as usize;
        let p = [i % nx, i / nx % ny, i / (nx * ny)];
        for q in 0..Q {
            let c = DIRECTIONS[q];
            let x = (p[0] as i32 - c[0]).rem_euclid(nx as i32) as usize;
            let y = (p[1] as i32 - c[1]).rem_euclid(ny as i32) as usize;
            let z = (p[2] as i32 - c[2]).rem_euclid(nz as i32) as usize;
            let other = (z * ny + y) * nx + x;
            let blocked = state
                .domain()
                .blocked_links()
                .is_some_and(|b| b[i] & (1 << OPPOSITE[q]) != 0);
            let expected = if map[other] == usize::MAX || blocked {
                k * Q + OPPOSITE[q]
            } else {
                map[other] * Q + q
            };
            assert_eq!(sparse.domain().pull_sources()[k * Q + q] as usize, expected);
        }
    }
}
#[test]
fn exact_dense_equivalence_across_masks_modes_forces_and_splits() {
    for kind in 0..=2 {
        for force in [0., 0.001] {
            for mode in [CollisionMode::Legacy, CollisionMode::RestMassCorrection] {
                let dense = fixture(kind, force, mode);
                let before = dense.shifted_populations().to_vec();
                let sparse = SparseState::from_dense(&dense, || false).unwrap();
                let sparse_before = sparse.shifted_populations().to_vec();
                independent_sources(&dense, &sparse);
                for steps in [1, 7] {
                    let d = dense.trial_cpu(steps, || false).unwrap();
                    let s = sparse.trial_cpu(steps, || false).unwrap();
                    for (k, &i) in sparse.domain().dense_indices().iter().enumerate() {
                        assert_eq!(
                            &s.state().shifted_populations()[k * Q..(k + 1) * Q],
                            &d.state().shifted_populations()[i as usize * Q..(i as usize + 1) * Q]
                        );
                    }
                    assert_eq!(
                        s.diagnostics().initial_mass_lattice,
                        d.diagnostics().initial_mass_lattice
                    );
                    assert_eq!(
                        s.diagnostics().final_mass_lattice,
                        d.diagnostics().final_mass_lattice
                    );
                    assert_eq!(s.diagnostics().maximum_mach, d.diagnostics().maximum_mach);
                    assert_eq!(
                        s.diagnostics().maximum_density_departure,
                        d.diagnostics().maximum_density_departure
                    );
                    let df = d.state().fields().unwrap();
                    let sf = s.state().fields().unwrap();
                    for (k, &i) in sparse.domain().dense_indices().iter().enumerate() {
                        assert_eq!(Some(sf[k]), df[i as usize]);
                    }
                    s.commit(acceptance()).unwrap();
                    d.commit(acceptance()).unwrap();
                }
                let full = sparse
                    .trial_cpu(7, || false)
                    .unwrap()
                    .commit(acceptance())
                    .unwrap();
                let part = sparse
                    .trial_cpu(3, || false)
                    .unwrap()
                    .commit(acceptance())
                    .unwrap()
                    .trial_cpu(4, || false)
                    .unwrap()
                    .commit(acceptance())
                    .unwrap();
                assert_eq!(full.shifted_populations(), part.shifted_populations());
                assert_eq!(full.steps(), 7);
                assert_eq!(full.collision_mode(), mode);
                assert_eq!(sparse.shifted_populations(), sparse_before);
                assert_eq!(dense.shifted_populations(), before);
            }
        }
    }
}
#[test]
fn rejects_invalid_masks_barriers_states_budgets_and_cancellation() {
    let cfg = cfg(0.);
    let mask = vec![1; 60];
    assert!(SparseDomain::new(cfg.clone(), &mask[..59], None, || false).is_err());
    let mut bad = mask.clone();
    bad[0] = 2;
    assert!(SparseDomain::new(cfg.clone(), &bad, None, || false).is_err());
    assert!(SparseDomain::new(cfg.clone(), &[0; 60], None, || false).is_err());
    let mut bits = vec![0; 60];
    bits[at(1, 1, 1)] = 1 << 1;
    assert!(SparseDomain::new(cfg.clone(), &mask, Some(&bits), || false).is_err());
    bits[at(2, 1, 1)] |= 1 << 2;
    let d = SparseDomain::new(cfg.clone(), &mask, Some(&bits), || false).unwrap();
    assert!(SparseState::from_shifted(d.clone(), vec![0.; 1], 0).is_err());
    let mut value = vec![0.; 60 * Q];
    value[11] = f32::NAN;
    assert!(SparseState::from_shifted(d.clone(), value, 0).is_err());
    let s = SparseState::at_rest(d).unwrap();
    let before = s.shifted_populations().to_vec();
    assert!(s.trial_cpu(0, || false).is_err());
    assert!(s.trial_cpu(8193, || false).is_err());
    assert!(s.trial_cpu(1, || true).is_err());
    assert_eq!(s.shifted_populations(), before);
    assert!(SparseDomain::new(cfg, &mask, None, || true).is_err());
}
#[test]
fn compact_domain_enforces_bounding_and_fluid_caps_before_large_allocation() {
    let mut c = cfg(0.);
    c.dimensions = [512, 512, 40];
    assert!(matches!(
        SparseDomain::new(c, &[], None, || false),
        Err(hemo_core::Error::ResourceLimit(_))
    ));
    let mut c = cfg(0.);
    c.dimensions = [100, 100, 51];
    assert!(matches!(
        SparseDomain::new(c, &vec![1; 510_000], None, || false),
        Err(hemo_core::Error::ResourceLimit(_))
    ));
}
#[test]
fn rejected_sparse_trial_preserves_committed_state() {
    let dense = fixture(2, 0.001, CollisionMode::RestMassCorrection);
    let state = SparseState::from_dense(&dense, || false).unwrap();
    let original = state.shifted_populations().to_vec();
    let trial = state.trial_cpu(2, || false).unwrap();
    let staged = trial.state().clone();
    assert!(!staged.is_committed());
    assert!(
        matches!(staged.trial_cpu(1, || false), Err(e) if matches!(e.cause, hemo_core::Error::InvalidInput(_)) && e.completed_steps == 0)
    );
    assert!(
        !staged
            .with_collision_mode(CollisionMode::Legacy)
            .is_committed()
    );
    assert!(trial.diagnostics().maximum_mach > 0.);
    let mut detached = *trial.diagnostics();
    detached.maximum_mach = 0.;
    assert_eq!(detached.maximum_mach, 0.);
    assert!(
        trial
            .commit(Acceptance {
                maximum_mach: 0.,
                maximum_relative_mass_drift: 0.1
            })
            .is_err()
    );
    assert_eq!(state.steps(), 0);
    assert_eq!(state.shifted_populations(), original);
    let accepted = state
        .trial_cpu(2, || false)
        .unwrap()
        .commit(acceptance())
        .unwrap();
    assert!(accepted.is_committed());
    assert!(accepted.trial_cpu(1, || false).is_ok());
}
