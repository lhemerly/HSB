#![cfg(feature = "pressure-channel")]

use hemo_core::{
    Pressure, Volume,
    boundary::Compliance,
    uom::si::{pressure::pascal, volume::cubic_meter},
};
use hemo_coupling::sparse_pressure_reservoir::{Limits, Reservoir, State};
use hemo_solver_0d::circuit::{Compartment, PressureLaw};
use hemo_solver_3d::{
    Config,
    voxel::sparse::{
        SparseDomain, SparseState,
        pressure::{Acceptance, BoundaryNode, PortPressure, PressureDomain, PressureState},
    },
};

#[path = "../../hemo-solver-3d/examples/support/sparse_pressure_channel.rs"]
mod aligned_fixture;

fn setup() -> (State, Limits) {
    let config = Config {
        dimensions: [6, 6, 5],
        spacing_m: 0.0005,
        timestep_s: 0.2 / 91.,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let at = |x: usize, y: usize, z: usize| ((z * 6 + y) * 6 + x) as u32;
    let mut mask = vec![0; 180];
    let mut nodes = Vec::new();
    for z in 1..4 {
        for y in 1..5 {
            for x in 1..5 {
                mask[at(x, y, z) as usize] = 1;
            }
            for (x, adjacent, port_id) in [(0, 1, 3), (5, 4, 7)] {
                mask[at(x, y, z) as usize] = 1;
                nodes.push(BoundaryNode {
                    dense_index: at(x, y, z),
                    adjacent_interior_dense_index: at(adjacent, y, z),
                    port_id,
                });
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
    }
    // The y-port row is common to all y iterations; retain each node once.
    nodes.sort_unstable_by_key(|x| x.dense_index);
    nodes.dedup_by_key(|x| x.dense_index);
    let base = SparseDomain::new(config, &mask, None, || false).unwrap();
    let domain = PressureDomain::new(base.clone(), &nodes, &[42, 7, 3], || false).unwrap();
    let initial = PressureState::new(domain, SparseState::at_rest(base).unwrap()).unwrap();
    let prescribed = vec![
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
            gauge_pa: 0.,
        },
    ];
    let acceptance = Acceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_balance_residual: 1e-8,
    };
    let flow = initial
        .trial_cpu(&[prescribed], || false)
        .unwrap()
        .commit(acceptance)
        .unwrap();
    let compartment = Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(1e-4),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(5e-7).unwrap(),
            reference_pressure: Pressure::new::<pascal>(0.),
        },
    };
    let reservoirs = [(42, 0.), (3, 0.1), (7, -0.1)]
        .into_iter()
        .map(|(port_id, p)| Reservoir {
            port_id,
            compartment,
            volume: Volume::new::<cubic_meter>(1e-4 + 5e-7 * p),
        })
        .collect();
    let state = State::new(flow, reservoirs, 1e-5, || false).unwrap();
    let limits = Limits {
        pressure_tolerance_pa: 1e-5,
        probe_mass_tolerance_kg: 1e-20,
        global_relative_mass_tolerance: 1e-9,
        maximum_relative_collision_source: None,
        solver: acceptance,
    };
    (state, limits)
}

#[test]
fn three_ports_match_independent_step_replay_and_conserve_storage() {
    let (state, limits) = setup();
    let coupled = state.trial_cpu(4, limits, |_| false).unwrap();
    let mut flow = state.flow().clone();
    let mut volumes: Vec<_> = state.reservoirs().iter().map(|r| r.volume.value).collect();
    let density = flow.sparse().domain().config().density_kg_m3;
    for record in coupled.steps() {
        let before: Vec<_> = [3, 7, 42]
            .into_iter()
            .zip(&volumes)
            .map(|(id, v)| PortPressure {
                port_id: id,
                gauge_pa: (v - 1e-4) / 5e-7,
            })
            .collect();
        let probe = flow.trial_cpu(&[before], || false).unwrap();
        let prior_mass = probe.diagnostics().initial_interior_mass_kg;
        let mut next = volumes.clone();
        for (v, x) in next.iter_mut().zip(&probe.diagnostics().exchanges[0].ports) {
            *v += x.outward_mass_kg / density;
        }
        let targets: Vec<_> = [3, 7, 42]
            .into_iter()
            .zip(&next)
            .map(|(id, v)| PortPressure {
                port_id: id,
                gauge_pa: (v - 1e-4) / 5e-7,
            })
            .collect();
        let corrected = flow.trial_cpu(&[targets], || false).unwrap();
        let diag = corrected.diagnostics();
        assert_eq!(
            record
                .exchange
                .ports
                .iter()
                .map(|p| p.port_id)
                .collect::<Vec<_>>(),
            [3, 7, 42]
        );
        for ((actual, expected), v) in record
            .exchange
            .ports
            .iter()
            .zip(&diag.exchanges[0].ports)
            .zip(&record.reservoir_volumes_m3)
        {
            assert_eq!(
                actual.outward_mass_kg.to_bits(),
                expected.outward_mass_kg.to_bits()
            );
            assert_eq!(
                v.to_bits(),
                next[record
                    .exchange
                    .ports
                    .iter()
                    .position(|p| p.port_id == actual.port_id)
                    .unwrap()]
                .to_bits()
            );
        }
        let change: f64 = next.iter().zip(&volumes).map(|(a, b)| a - b).sum();
        let independent_residual = diag.final_interior_mass_kg - prior_mass + density * change
            - diag.exchanges[0].collision_mass_change_kg;
        assert_eq!(
            independent_residual.to_bits(),
            record.global_mass_residual_kg.to_bits()
        );
        assert!(record.pressure_residual_pa <= limits.pressure_tolerance_pa);
        flow = corrected.commit(limits.solver).unwrap();
        volumes = next;
    }
    let finished = coupled.commit();
    assert_eq!(
        finished.flow().sparse().shifted_populations(),
        flow.sparse().shifted_populations()
    );
    assert_eq!(
        finished
            .reservoirs()
            .iter()
            .map(|r| r.volume.value.to_bits())
            .collect::<Vec<_>>(),
        volumes.iter().map(|v| v.to_bits()).collect::<Vec<_>>()
    );
}

#[test]
fn matched_aligned_channel_coupling_matches_existing_reservoir_path() {
    use hemo_coupling::pressure_reservoir::{CoupledState, CouplingLimits};
    use hemo_solver_3d::{
        pressure_channel::{ChannelAcceptance, CollisionMode as DenseMode, PressureChannelState},
        voxel::CollisionMode as SparseMode,
    };
    let n = 8usize;
    let config = Config {
        dimensions: [n, n, n],
        spacing_m: 0.004 / n as f64,
        timestep_s: 0.2 / 91.,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: true,
    };
    let scale = config.density_kg_m3 * (config.spacing_m / config.timestep_s).powi(2) / 3.;
    let pin = 50. * (n - 1) as f64 * config.spacing_m;
    let ratios: Vec<_> = (0..n * n * n)
        .map(|i| 1. + pin * (1. - 2. * (i % n) as f64 / (n - 1) as f64) / scale)
        .collect();
    let compartment = Compartment {
        unstressed_volume: Volume::new::<cubic_meter>(1e-4),
        pressure_law: PressureLaw::Vascular {
            compliance: Compliance::from_si(5e-7).unwrap(),
            reference_pressure: Pressure::new::<pascal>(0.),
        },
    };
    let volumes = [
        Volume::new::<cubic_meter>(1e-4 + 5e-7 * pin),
        Volume::new::<cubic_meter>(1e-4 - 5e-7 * pin),
    ];
    let solver_limits = Acceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_balance_residual: 1e-8,
    };
    let dense_limits = CouplingLimits {
        pressure_tolerance_pa: 1e-5,
        probe_mass_tolerance_kg: 1e-13,
        global_relative_mass_tolerance: 1e-9,
        maximum_relative_collision_source: None,
        channel: ChannelAcceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_balance_residual: 1e-8,
        },
    };
    let sparse_limits = Limits {
        pressure_tolerance_pa: 1e-5,
        probe_mass_tolerance_kg: 1e-13,
        global_relative_mass_tolerance: 1e-9,
        maximum_relative_collision_source: None,
        solver: solver_limits,
    };
    for (dense_mode, sparse_mode) in [
        (DenseMode::Legacy, SparseMode::Legacy),
        (
            DenseMode::RestMassCorrection,
            SparseMode::RestMassCorrection,
        ),
    ] {
        let channel =
            PressureChannelState::initialize(config.clone(), &ratios, &vec![[0.; 3]; n * n * n])
                .unwrap()
                .with_collision_mode(dense_mode);
        let sparse = aligned_fixture::build(
            config.clone(),
            channel.shifted_populations().to_vec(),
            0,
            sparse_mode,
        )
        .unwrap();
        let dense = CoupledState::new(channel, [compartment; 2], volumes, 1e-5).unwrap();
        let sparse = State::new(
            sparse,
            vec![
                Reservoir {
                    port_id: 1,
                    compartment,
                    volume: volumes[0],
                },
                Reservoir {
                    port_id: 2,
                    compartment,
                    volume: volumes[1],
                },
            ],
            1e-5,
            || false,
        )
        .unwrap();
        let dense_trial = dense.trial_cpu(8, dense_limits, || false).unwrap();
        let sparse_trial = sparse.trial_cpu(8, sparse_limits, |_| false).unwrap();
        for (a, b) in dense_trial.steps.iter().zip(sparse_trial.steps()) {
            assert!(
                (a.exchange.inlet_outward_mass_kg - b.exchange.ports[0].outward_mass_kg).abs()
                    < 1e-18
            );
            assert!(
                (a.exchange.outlet_outward_mass_kg - b.exchange.ports[1].outward_mass_kg).abs()
                    < 1e-18
            );
            for (x, y) in a.reservoir_volume_m3.iter().zip(&b.reservoir_volumes_m3) {
                assert!((x - y).abs() < 1e-19);
            }
        }
        let dense_final = dense_trial.commit();
        let sparse_final = sparse_trial.commit();
        assert_eq!(
            dense_final.channel().shifted_populations(),
            sparse_final.flow().sparse().shifted_populations()
        );
    }
}

#[test]
fn invalid_reservoirs_and_work_limits_reject_without_state_change() {
    use hemo_core::Error;
    let (state, limits) = setup();
    let original = state.flow().sparse().shifted_populations().to_vec();
    let mut reservoirs = state.reservoirs().to_vec();
    reservoirs[0].volume = Volume::new::<cubic_meter>(0.);
    assert!(matches!(
        State::new(state.flow().clone(), reservoirs, 1e-5, || false),
        Err(Error::InvalidInput(_))
    ));
    let mut reservoirs = state.reservoirs().to_vec();
    reservoirs[0].compartment.unstressed_volume = Volume::new::<cubic_meter>(f64::NAN);
    assert!(matches!(
        State::new(state.flow().clone(), reservoirs, 1e-5, || false),
        Err(Error::InvalidInput(_))
    ));
    let mut reservoirs = state.reservoirs().to_vec();
    reservoirs[0].volume = Volume::new::<cubic_meter>(1.);
    assert!(matches!(
        State::new(state.flow().clone(), reservoirs, 1e12, || false),
        Err(Error::InvalidInput(_))
    ));
    for steps in [0, 2049] {
        assert!(
            matches!(state.trial_cpu(steps, limits, |_| false), Err(e) if matches!(e.cause, Error::ResourceLimit(_)))
        );
    }
    let bad = Limits {
        pressure_tolerance_pa: f64::NAN,
        ..limits
    };
    assert!(
        matches!(state.trial_cpu(1, bad, |_| false), Err(e) if matches!(e.cause, Error::InvalidInput(_)))
    );
    assert_eq!(state.flow().sparse().shifted_populations(), original);
}
