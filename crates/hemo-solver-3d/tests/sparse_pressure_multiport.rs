use hemo_solver_3d::{
    Config, DIRECTIONS, OPPOSITE, Q, WEIGHTS,
    voxel::sparse::{
        SparseDomain, SparseState,
        pressure::{Acceptance, BoundaryNode, PortPressure, PressureDomain, PressureState},
    },
};
fn at(x: usize, y: usize, z: usize) -> usize {
    (z * 6 + y) * 6 + x
}
#[test]
fn three_ports_on_irregular_mask_have_independently_reconstructed_transfers() {
    let config = Config {
        dimensions: [6, 6, 5],
        spacing_m: 0.0005,
        timestep_s: 0.2 / 91.,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let mut mask = vec![0u8; 180];
    let mut labels = vec![0u32; 180];
    let mut nodes = Vec::new();
    for z in 1..4 {
        for y in 1..5 {
            for x in 1..5 {
                mask[at(x, y, z)] = 1;
            }
            for &(x, inside, port) in &[(0, 1, 3), (5, 4, 7)] {
                let i = at(x, y, z);
                mask[i] = 1;
                labels[i] = port;
                nodes.push(BoundaryNode {
                    dense_index: i as u32,
                    adjacent_interior_dense_index: at(inside, y, z) as u32,
                    port_id: port,
                });
            }
        }
        for x in 1..5 {
            let i = at(x, 0, z);
            mask[i] = 1;
            labels[i] = 42;
            nodes.push(BoundaryNode {
                dense_index: i as u32,
                adjacent_interior_dense_index: at(x, 1, z) as u32,
                port_id: 42,
            });
        }
    }
    let base = SparseDomain::new(config.clone(), &mask, None, || false).unwrap();
    let domain = PressureDomain::new(base.clone(), &nodes, &[42, 7, 3], || false).unwrap();
    let initial = PressureState::new(domain, SparseState::at_rest(base).unwrap()).unwrap();
    let input = vec![
        PortPressure {
            port_id: 42,
            gauge_pa: 0.,
        },
        PortPressure {
            port_id: 3,
            gauge_pa: 0.1,
        },
        PortPressure {
            port_id: 7,
            gauge_pa: -0.1,
        },
    ];
    let limit = Acceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_balance_residual: 1e-8,
    };
    let staged = initial
        .trial_cpu(std::slice::from_ref(&input), || false)
        .unwrap()
        .commit(limit)
        .unwrap();
    let before = staged.sparse().shifted_populations();
    let trial = staged.trial_cpu(&[input], || false).unwrap();
    let after = trial.state().sparse().shifted_populations();
    let ids = staged.sparse().domain().dense_indices();
    let mut inverse = vec![usize::MAX; 180];
    for (k, &dense) in ids.iter().enumerate() {
        inverse[dense as usize] = k;
    }
    let mut transfers = [0f64; 3];
    let mut collision = 0f64;
    for (k, &raw) in ids.iter().enumerate() {
        let i = raw as usize;
        if labels[i] != 0 {
            continue;
        }
        let p = [i % 6, i / 6 % 6, i / 36];
        for q in 0..Q {
            let c = DIRECTIONS[q];
            let x = (p[0] as i32 - c[0]).rem_euclid(6) as usize;
            let y = (p[1] as i32 - c[1]).rem_euclid(6) as usize;
            let z = (p[2] as i32 - c[2]).rem_euclid(5) as usize;
            let j = at(x, y, z);
            let incoming = if mask[j] == 0 {
                before[k * Q + OPPOSITE[q]]
            } else {
                before[inverse[j] * Q + q]
            };
            collision += f64::from(after[k * Q + q]) - f64::from(incoming);
            if labels[j] != 0 {
                let port = match labels[j] {
                    3 => 0,
                    7 => 1,
                    42 => 2,
                    _ => unreachable!(),
                };
                transfers[port] += f64::from(incoming) + f64::from(WEIGHTS[q])
                    - f64::from(before[k * Q + OPPOSITE[q]])
                    - f64::from(WEIGHTS[OPPOSITE[q]]);
            }
        }
    }
    let exchange = &trial.diagnostics().exchanges[0];
    let mass_scale = config.density_kg_m3 * config.spacing_m.powi(3);
    let initial_mass = trial.diagnostics().initial_interior_mass_kg;
    assert_eq!(
        exchange.ports.iter().map(|p| p.port_id).collect::<Vec<_>>(),
        vec![3, 7, 42]
    );
    for (i, p) in exchange.ports.iter().enumerate() {
        assert!((p.outward_mass_kg + transfers[i] * mass_scale).abs() / initial_mass < 1e-12);
    }
    assert!(
        (exchange.collision_mass_change_kg - collision * mass_scale).abs() / initial_mass < 1e-12
    );
    assert!(exchange.ports[0].outward_mass_kg < 0.);
    assert!(exchange.ports[1].outward_mass_kg > 0.);
    assert!(trial.diagnostics().mass_balance_residual_kg.abs() / initial_mass < 1e-12);
    let saved = staged.sparse().shifted_populations().to_vec();
    trial.commit(limit).unwrap();
    assert_eq!(staged.sparse().shifted_populations(), saved);
}
