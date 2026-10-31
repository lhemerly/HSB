#![cfg(feature = "p2-fsi-circulation")]
mod common;
use hemo_core::Error;
use hemo_coupling::{
    surface_motion::{FaceMapping, SurfaceMotion},
    tetra_multiscale::{Limits, Port},
    tetra_p2_fsi,
    tetra_p2_fsi_circulation::{self, Inputs, Old, Options, RunBudget, SourceProfile},
};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{
    Material,
    dynamics::{DynamicBody, FixedDof},
};
use hemo_solver_1d::network::AdvanceBudget;
use hemo_solver_3d::tetra_p2::{Mode, Model, Options as FluidOptions, TimeScheme};
use std::cell::Cell;

#[test]
fn finite_strain_matching_fsi_circulation_advances_transactionally() {
    use hemo_mechanics::hyperelastic::{
        Material as FiniteMaterial, dynamics::DynamicBody as FiniteBody,
    };
    use tetra_p2_fsi_circulation::{HyperelasticOld, trial_hyperelastic};
    let unit_fluid = grid(2, 0., 1.);
    let unit_solid = grid(1, 1., 0.5);
    let mapping = mappings(&unit_fluid, &unit_solid);
    let fluid = scaled(&unit_fluid, 0.001);
    let solid = scaled(&unit_solid, 0.001);
    let interface = SurfaceMotion::new(&fluid, &solid, &mapping, 1e-12, 0.99, || false).unwrap();
    let fixed: Vec<_> = solid
        .vertices_m()
        .iter()
        .enumerate()
        .filter(|(_, p)| p.z == 0.0015)
        .flat_map(|(vertex, _)| (0..3).map(move |axis| FixedDof { vertex, axis }))
        .collect();
    let body = FiniteBody::new(
        &solid,
        FiniteMaterial {
            young_modulus_pa: 1e6,
            poisson_ratio: 0.3,
        },
        1060.,
        &fixed,
        Default::default(),
        || false,
    )
    .unwrap();
    let solid_zero = vec![[0.; 3]; solid.vertices_m().len()];
    let old_solid = body
        .initial_state(&solid_zero, &solid_zero, &solid_zero, || false)
        .unwrap();
    let groups: Vec<Vec<usize>> = [0., 0.001]
        .into_iter()
        .map(|x| {
            fluid
                .boundary_faces()
                .iter()
                .enumerate()
                .filter_map(|(i, f)| {
                    f.vertices()
                        .iter()
                        .all(|&v| (fluid.vertices_m()[v as usize].x - x).abs() < 1e-15)
                        .then_some(i)
                })
                .collect()
        })
        .collect();
    let selected: Vec<_> = groups.iter().flatten().copied().collect();
    let model = Model::new(
        &fluid,
        0,
        FluidOptions {
            density_kg_m3: 1060.,
            dynamic_viscosity_pa_s: 0.004,
            absolute_boundary_flux_tolerance_m3_s: 1e-18,
            ..Default::default()
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(&selected, || false)
    .unwrap();
    let zero = vec![[0.; 3]; model.nodes_m().len()];
    let old_fluid = model
        .initialize_with_momentum_residual(&zero, &vec![0.; fluid.vertices_m().len()], &zero, 0.)
        .unwrap();
    let circulation = common::passive([0., 0.], 0.0001, false);
    let initial_volumes = circulation.volumes_m3().to_vec();
    let face_pressure = vec![0.; selected.len()];
    let fluid_delta = vec![[0.; 3]; fluid.vertices_m().len()];
    let inputs = Inputs {
        dt_s: 0.0001,
        fluid_mode: Mode::Stokes,
        other_fluid_increment_m: &fluid_delta,
        fluid_body_force_n_m3: &zero,
        port_traction_offsets: None,
        old_external_solid_force_n: &solid_zero,
        new_external_solid_force_n: &solid_zero,
    };
    let options = Options {
        ports: groups
            .iter()
            .enumerate()
            .map(|(i, f)| Port {
                faces: f.clone(),
                compartment: i,
            })
            .collect(),
        coupling: Limits {
            probe_pressure_pa: 0.1,
            pressure_tolerance_pa: 1e-5,
            volume_tolerance_m3: 1e-18,
            ..Default::default()
        },
        fsi: tetra_p2_fsi::Options {
            maximum_iterations: 25,
            absolute_displacement_tolerance_m: 1e-14,
            absolute_interface_velocity_tolerance_m_s: 1e-9,
            ..Default::default()
        },
        maximum_fsi_evaluations: 16,
        ..Default::default()
    };
    let budget = AdvanceBudget {
        maximum_steps: 10000,
        maximum_attempts: 20000,
    };
    let old = HyperelasticOld {
        interface: &interface,
        fluid: &old_fluid,
        solid: &old_solid,
        circulation: &circulation,
        face_pressure_pa: &face_pressure,
    };
    assert!(matches!(
        trial_hyperelastic(old, inputs, &options, budget, || true),
        Err(Error::Cancelled)
    ));
    let mut bad_pressures = face_pressure.clone();
    bad_pressures[0] = 1.;
    assert!(matches!(
        trial_hyperelastic(
            HyperelasticOld {
                face_pressure_pa: &bad_pressures,
                ..old
            },
            inputs,
            &options,
            budget,
            || false
        ),
        Err(Error::InvalidInput(
            "FSI circulation prior pressure mismatch"
        ))
    ));
    let mut bad_work = options.clone();
    bad_work.maximum_total_sparse_work = 1;
    assert!(matches!(
        trial_hyperelastic(old, inputs, &bad_work, budget, || false),
        Err(Error::ResourceLimit("FSI circulation admitted work"))
    ));
    let trial = trial_hyperelastic(old, inputs, &options, budget, || false).unwrap();
    assert!(trial.maximum_pressure_residual_pa <= options.coupling.pressure_tolerance_pa);
    assert!(trial.total_volume_change_m3.abs() <= options.coupling.volume_tolerance_m3);
    assert!(trial.circuit_source_residual_m3.abs() <= options.coupling.volume_tolerance_m3);
    assert_eq!(trial.fsi_evaluations, trial.network_evaluations);
    assert!(trial.network.steps > 0 && trial.fsi_evaluations > 1);
    assert!(
        trial
            .port_relative_volumes_m3
            .iter()
            .any(|v| v.abs() > 1e-18)
    );
    for (port, group) in groups.iter().enumerate() {
        let volume: f64 = group
            .iter()
            .map(|&f| trial.fsi().boundary_exchange()[f].relative_volume_m3)
            .sum();
        assert!((volume - trial.port_relative_volumes_m3[port]).abs() < 1e-23);
        let mean = 0.5 * (trial.port_source_start_m3_s[port] + trial.port_source_end_m3_s[port]);
        assert!((mean * inputs.dt_s - volume).abs() < 1e-27);
        let mut change = 0.;
        for &face in group {
            let exchange = trial.fsi().boundary_exchange()[face];
            let face_flux = |mesh: &TetrahedralMesh, velocity: &[[f64; 3]]| {
                let f = &mesh.boundary_faces()[face];
                f.vertices()
                    .iter()
                    .map(|&v| {
                        velocity[v as usize]
                            .iter()
                            .zip(f.outward_normal())
                            .map(|(u, n)| u * n)
                            .sum::<f64>()
                    })
                    .sum::<f64>()
                    * f.area_m2()
                    / 3.
            };
            change += exchange.endpoint_fluid_flux_m3_s
                - face_flux(
                    trial.fsi().endpoint_mesh(),
                    trial.fsi().endpoint_mesh_velocity_m_s(),
                )
                - exchange.initial_fluid_flux_m3_s
                + face_flux(&fluid, trial.fsi().initial_mesh_velocity_m_s());
        }
        assert!(
            (trial.port_source_end_m3_s[port] - trial.port_source_start_m3_s[port] - change).abs()
                < 1e-22
        );
        assert!(
            (trial.circulation().pressures().unwrap()[port].value - trial.port_pressures_pa[port])
                .abs()
                <= options.coupling.pressure_tolerance_pa
        );
    }
    let matched_pressures: Vec<_> = model
        .traction_faces()
        .iter()
        .map(|face| {
            let port = groups.iter().position(|g| g.contains(face)).unwrap();
            trial.port_pressures_pa[port]
        })
        .collect();
    let replay = tetra_p2_fsi::trial_hyperelastic_step(
        &interface,
        &old_fluid,
        &old_solid,
        inputs.dt_s,
        tetra_p2_fsi::Inputs {
            fluid_mode: inputs.fluid_mode,
            other_fluid_increment_m: &fluid_delta,
            fluid_body_force_n_m3: &zero,
            port_pressure_pa: &matched_pressures,
            old_port_pressure_pa: Some(&face_pressure),
            port_traction_offsets: None,
            old_external_solid_force_n: &solid_zero,
            new_external_solid_force_n: &solid_zero,
        },
        options.fsi,
        || false,
    )
    .unwrap();
    assert!(
        replay
            .velocity_m_s()
            .iter()
            .flatten()
            .zip(trial.fsi().velocity_m_s().iter().flatten())
            .all(|(a, b)| (a - b).abs() < 1e-12)
    );
    assert!(
        replay
            .solid()
            .displacement_m()
            .iter()
            .flatten()
            .zip(trial.fsi().solid().displacement_m().iter().flatten())
            .all(|(a, b)| (a - b).abs() < 1e-15)
    );
    {
        use hemo_core::{
            Time, Volume,
            uom::si::{time::second, volume::cubic_meter},
        };
        use hemo_solver_1d::dynamics::BoundaryDynamics;
        let mut network = common::network(16, false, Default::default());
        let circuit = hemo_coupling::CircuitBoundary::new(
            &network,
            circulation.circuit().clone(),
            &circulation
                .volumes_m3()
                .iter()
                .map(|v| Volume::new::<cubic_meter>(*v))
                .collect::<Vec<_>>(),
            vec![
                hemo_coupling::PortConnection {
                    network_node: 0,
                    compartment: 0,
                    vessel_to_compartment: common::resistance(0.2),
                    compartment_to_vessel: common::resistance(0.01),
                },
                hemo_coupling::PortConnection {
                    network_node: 1,
                    compartment: 1,
                    vessel_to_compartment: common::resistance(0.1),
                    compartment_to_vessel: common::resistance(0.4),
                },
            ],
            Time::new::<second>(inputs.dt_s),
        )
        .unwrap();
        let mut independent = IndependentSources {
            circuit,
            sources: [
                trial.port_relative_volumes_m3[0] / inputs.dt_s,
                trial.port_relative_volumes_m3[1] / inputs.dt_s,
            ],
            changes: [
                trial.port_source_end_m3_s[0] - trial.port_source_start_m3_s[0],
                trial.port_source_end_m3_s[1] - trial.port_source_start_m3_s[1],
            ],
            start: circulation.time_seconds(),
            dt: inputs.dt_s,
        };
        network
            .advance_coupled_bounded(
                Time::new::<second>(inputs.dt_s),
                &mut independent,
                || Ok(()),
                budget,
            )
            .unwrap();
        assert!(
            independent
                .state()
                .iter()
                .zip(trial.circulation().volumes_m3())
                .all(|(a, b)| (a - b).abs() < 1e-16)
        );
        for (a, b) in network.segments()[0]
            .vessel()
            .cells()
            .zip(trial.circulation().network().segments()[0].vessel().cells())
        {
            assert!(
                (a.area.value - b.area.value).abs() < 1e-16
                    && (a.flow.value - b.flow.value).abs() < 1e-16
            );
        }
    }
    let alternate = Options {
        source_profile: SourceProfile::Constant,
        fsi: tetra_p2_fsi::Options {
            time_scheme: TimeScheme::Midpoint,
            ..options.fsi
        },
        ..options.clone()
    };
    let midpoint = trial_hyperelastic(old, inputs, &alternate, budget, || false).unwrap();
    for i in 0..groups.len() {
        assert_eq!(
            midpoint.port_source_start_m3_s[i],
            midpoint.port_source_end_m3_s[i]
        );
        assert!(
            (midpoint.port_source_start_m3_s[i] * inputs.dt_s
                - midpoint.port_relative_volumes_m3[i])
                .abs()
                < 1e-27
        );
    }
    assert_eq!(circulation.volumes_m3(), initial_volumes);
    assert_eq!(old_fluid.time_s(), 0.);
    assert_eq!(old_solid.time_s(), 0.);
    assert_eq!(old_fluid.velocity_m_s(), zero);
    assert_eq!(old_solid.displacement_m(), solid_zero);
    let (first, next_circulation) = trial.commit();
    let next_model = first.endpoint_model(|| false).unwrap();
    let next_fluid = first.bind_fluid(&next_model).unwrap();
    let next = trial_hyperelastic(
        HyperelasticOld {
            interface: &interface,
            fluid: &next_fluid,
            solid: first.solid(),
            circulation: &next_circulation,
            face_pressure_pa: &matched_pressures,
        },
        inputs,
        &options,
        budget,
        || false,
    )
    .unwrap();
    assert!((next.fsi().solid().time_s() - 2. * inputs.dt_s).abs() < 1e-15);
    assert!((next.circulation().time_seconds() - 2. * inputs.dt_s).abs() < 1e-15);
    assert!(next.total_volume_change_m3.abs() <= options.coupling.volume_tolerance_m3);

    let run_budget = RunBudget {
        maximum_steps: 2,
        maximum_fsi_evaluations: 64,
        maximum_network_evaluations: 64,
        maximum_network_steps: 40000,
        maximum_network_attempts: 80000,
        maximum_sparse_work: 2_000_000_000_000,
        maximum_structural_cell_applications: 80_000_000_000,
        maximum_harmonic_cell_applications: 40_000_000_000,
        maximum_jacobian_subintervals: 2_000_000_000,
        maximum_cumulative_volume_error_m3: 2e-18,
    };
    let (one, observations) = tetra_p2_fsi_circulation::run_hyperelastic_observed(
        old,
        &[inputs],
        &options,
        budget,
        run_budget,
        |fsi, circuit, step| {
            assert_eq!(fsi.solid().time_s(), circuit.time_seconds());
            Ok((step.time_s, circuit.volumes_m3().to_vec()))
        },
        || false,
    )
    .unwrap();
    assert_eq!(observations.len(), 1);
    assert_eq!(observations[0].0, inputs.dt_s);
    assert_eq!(one.steps().len(), 1);
    let one_usage = one.usage();
    assert!(one_usage.fsi_evaluations > 1);
    assert_eq!(one_usage.network_evaluations, one_usage.fsi_evaluations);
    let (continued, observations) = tetra_p2_fsi_circulation::continue_hyperelastic_run_observed(
        &one,
        &interface,
        &[inputs],
        &options,
        budget,
        |_, _, record| Ok(record.time_s),
        || false,
    )
    .unwrap();
    assert_eq!(observations, vec![2. * inputs.dt_s]);
    assert_eq!(continued.steps().len(), 2);
    assert_eq!(continued.initial_volumes_m3(), one.initial_volumes_m3());
    assert_eq!(
        continued.usage().fsi_evaluations,
        continued
            .steps()
            .iter()
            .map(|step| step.fsi_evaluations)
            .sum::<usize>()
    );
    assert!(continued.usage().fsi_evaluations > one_usage.fsi_evaluations);
    assert!(
        continued
            .steps()
            .iter()
            .all(|step| step.cumulative_volume_change_m3.abs()
                <= run_budget.maximum_cumulative_volume_error_m3)
    );
    assert!(
        continued
            .fsi()
            .velocity_m_s()
            .iter()
            .flatten()
            .zip(next.fsi().velocity_m_s().iter().flatten())
            .all(|(a, b)| (a - b).abs() < 1e-12)
    );
    assert!(
        continued
            .circulation()
            .volumes_m3()
            .iter()
            .zip(next.circulation().volumes_m3())
            .all(|(a, b)| (a - b).abs() < 1e-16)
    );
    let combined = tetra_p2_fsi_circulation::run_hyperelastic(
        old,
        &[inputs, inputs],
        &options,
        budget,
        run_budget,
        || false,
    )
    .unwrap();
    assert_eq!(combined.steps().len(), 2);
    assert_eq!(combined.usage(), continued.usage());
    assert!(
        combined
            .fsi()
            .velocity_m_s()
            .iter()
            .flatten()
            .zip(continued.fsi().velocity_m_s().iter().flatten())
            .all(|(a, b)| (a - b).abs() < 1e-12)
    );
    assert!(
        combined
            .circulation()
            .volumes_m3()
            .iter()
            .zip(continued.circulation().volumes_m3())
            .all(|(a, b)| (a - b).abs() < 1e-16)
    );
    assert!(matches!(
        tetra_p2_fsi_circulation::continue_hyperelastic_run(
            &continued,
            &interface,
            &[inputs],
            &options,
            budget,
            || false
        ),
        Err(Error::ResourceLimit("FSI circulation run steps"))
    ));
    let different_profile = Options {
        source_profile: SourceProfile::Constant,
        ..options.clone()
    };
    assert!(matches!(
        tetra_p2_fsi_circulation::continue_hyperelastic_run(
            &one,
            &interface,
            &[inputs],
            &different_profile,
            budget,
            || false
        ),
        Err(Error::InvalidInput(
            "FSI circulation continuation definition"
        ))
    ));
    let invalid_second = Inputs {
        dt_s: -1.,
        ..inputs
    };
    assert!(
        tetra_p2_fsi_circulation::run_hyperelastic(
            old,
            &[inputs, invalid_second],
            &options,
            budget,
            run_budget,
            || false
        )
        .is_err()
    );
    assert_eq!(old_fluid.time_s(), 0.);
    assert_eq!(old_solid.time_s(), 0.);
    assert_eq!(circulation.volumes_m3(), initial_volumes);
    assert_eq!(one.steps().len(), 1);
    assert_eq!(one.usage(), one_usage);

    use tetra_p2_fsi_circulation::{
        HyperelasticContinuationAttempt as Attempt, attempt_continue_hyperelastic,
        attempt_continue_hyperelastic_observed,
    };
    let one =
        match attempt_continue_hyperelastic(one, &interface, inputs, &options, budget, || true) {
            Attempt::Rejected {
                run,
                error: Error::Cancelled,
                reservation_charged: false,
            } => run,
            _ => panic!("cancellation should not reserve work"),
        };
    assert_eq!(one.retry_reservations(), Default::default());
    let oversized = AdvanceBudget {
        maximum_steps: run_budget.maximum_network_steps,
        ..budget
    };
    let one =
        match attempt_continue_hyperelastic(one, &interface, inputs, &options, oversized, || false)
        {
            Attempt::Rejected {
                run,
                error: Error::ResourceLimit(_),
                reservation_charged: false,
            } => run,
            _ => panic!("over-budget attempt should fail before admission"),
        };
    let one = match attempt_continue_hyperelastic_observed(
        one,
        &interface,
        inputs,
        &options,
        budget,
        |_, _, _| Err::<(), _>(Error::Numerical("observer rejected")),
        || false,
    ) {
        Attempt::Rejected {
            run,
            error: Error::Numerical("observer rejected"),
            reservation_charged: true,
        } => run,
        _ => panic!("failed observer should retain a work reservation"),
    };
    let reserved = one.retry_reservations();
    assert_eq!(reserved.fsi_evaluations, options.maximum_fsi_evaluations);
    assert_eq!(reserved.network_steps, budget.maximum_steps);
    assert_eq!(
        reserved.admitted_sparse_work,
        options.fsi.maximum_sparse_work * options.maximum_fsi_evaluations as u64
    );
    assert_eq!(one.usage(), one_usage);
    assert_eq!(one.steps().len(), 1);
    assert_eq!(
        one.circulation().volumes_m3(),
        next_circulation.volumes_m3()
    );
    use tetra_p2_fsi_circulation::checkpoint::{
        CheckpointLimits, HyperelasticRestoreTemplate, RestorePolicy,
        restore_hyperelastic_checkpoint,
    };
    let checkpoint_limits = CheckpointLimits {
        maximum_bytes: 32 * 1024 * 1024,
        maximum_json_bytes: 16 * 1024 * 1024,
    };
    let policy = RestorePolicy {
        limits: checkpoint_limits,
        maximum_budget: run_budget,
        maximum_mortar_work: 0,
        structural_tolerance: hemo_mechanics::dynamics::checkpoint::RestoreTolerance {
            absolute_force_n: 1e-8,
            relative_force: 1e-8,
        },
        geometry_limits: Default::default(),
    };
    let template = HyperelasticRestoreTemplate {
        interface: &interface,
        fluid_reference_model: &model,
        body: &body,
        circulation: &circulation,
        options: &options,
        policy,
    };
    let checkpoint = one
        .to_hyperelastic_checkpoint_bytes(checkpoint_limits, || false)
        .unwrap();
    let restored = restore_hyperelastic_checkpoint(&checkpoint, template, || false).unwrap();
    assert_eq!(
        restored
            .to_hyperelastic_checkpoint_bytes(checkpoint_limits, || false)
            .unwrap(),
        checkpoint
    );
    assert_eq!(restored.usage(), one_usage);
    assert_eq!(restored.retry_reservations(), reserved);
    assert_eq!(restored.initial_volumes_m3(), one.initial_volumes_m3());
    assert_eq!(restored.fsi().velocity_m_s(), one.fsi().velocity_m_s());
    assert_eq!(
        restored.fsi().solid().displacement_m(),
        one.fsi().solid().displacement_m()
    );
    assert_eq!(
        restored.circulation().volumes_m3(),
        one.circulation().volumes_m3()
    );
    assert!(matches!(
        restore_hyperelastic_checkpoint(&checkpoint[..checkpoint.len() - 1], template, || false),
        Err(Error::InvalidInput("FSI checkpoint checksum"))
    ));
    assert!(matches!(
        restore_hyperelastic_checkpoint(&checkpoint, template, || true),
        Err(Error::Cancelled)
    ));
    let mut corrupt = checkpoint.clone();
    corrupt[120] ^= 1;
    assert!(matches!(
        restore_hyperelastic_checkpoint(&corrupt, template, || false),
        Err(Error::InvalidInput("FSI checkpoint checksum"))
    ));
    use sha2::{Digest, Sha256};
    let rehash = |bytes: &mut Vec<u8>| {
        let n = bytes.len();
        let digest = Sha256::digest(&bytes[..n - 32]);
        bytes[n - 32..].copy_from_slice(&digest);
    };
    let mut forged = checkpoint.clone();
    let sizes: Vec<usize> = (0..7)
        .map(|i| u64::from_le_bytes(forged[48 + i * 8..56 + i * 8].try_into().unwrap()) as usize)
        .collect();
    let solid_state = 104 + sizes[..4].iter().sum::<usize>();
    forged[solid_state + 16..solid_state + 24].copy_from_slice(&(-1f64).to_le_bytes());
    rehash(&mut forged);
    assert!(matches!(
        restore_hyperelastic_checkpoint(&forged, template, || false),
        Err(Error::InvalidInput(
            "hyperelastic dynamic checkpoint scalar"
        ))
    ));
    let mut forged = checkpoint.clone();
    let needle = b"\"usage\":{\"fsi_evaluations\":";
    let position = forged[..104 + sizes[0]]
        .windows(needle.len())
        .position(|v| v == needle)
        .unwrap()
        + needle.len();
    assert!(forged[position].is_ascii_digit() && forged[position] != b'0');
    forged[position] = b'0';
    rehash(&mut forged);
    assert!(restore_hyperelastic_checkpoint(&forged, template, || false).is_err());
    let mut restrictive_policy = policy;
    restrictive_policy.maximum_budget.maximum_steps = 1;
    assert!(matches!(
        restore_hyperelastic_checkpoint(
            &checkpoint,
            HyperelasticRestoreTemplate {
                policy: restrictive_policy,
                ..template
            },
            || false
        ),
        Err(Error::InvalidInput("FSI checkpoint run metadata"))
    ));
    let mismatched = Options {
        source_profile: SourceProfile::Constant,
        ..options.clone()
    };
    assert!(matches!(
        restore_hyperelastic_checkpoint(
            &checkpoint,
            HyperelasticRestoreTemplate {
                options: &mismatched,
                ..template
            },
            || false
        ),
        Err(Error::InvalidInput(
            "FSI checkpoint continuation definition"
        ))
    ));
    let changed_interface =
        SurfaceMotion::new(&fluid, &solid, &mapping, 2e-12, 0.99, || false).unwrap();
    assert!(matches!(
        restore_hyperelastic_checkpoint(
            &checkpoint,
            HyperelasticRestoreTemplate {
                interface: &changed_interface,
                ..template
            },
            || false,
        ),
        Err(Error::InvalidInput("FSI checkpoint interface"))
    ));
    let changed_body = FiniteBody::new(
        &solid,
        FiniteMaterial {
            young_modulus_pa: 1.1e6,
            poisson_ratio: 0.3,
        },
        1060.,
        &fixed,
        Default::default(),
        || false,
    )
    .unwrap();
    assert!(matches!(
        restore_hyperelastic_checkpoint(
            &checkpoint,
            HyperelasticRestoreTemplate {
                body: &changed_body,
                ..template
            },
            || false,
        ),
        Err(Error::InvalidInput(
            "hyperelastic dynamic checkpoint layout"
        ))
    ));
    let one = restored;
    let mut exhausted_options = options.clone();
    exhausted_options.fsi.maximum_sparse_work = run_budget.maximum_sparse_work;
    assert!(matches!(
        tetra_p2_fsi_circulation::continue_hyperelastic_run(
            &one,
            &interface,
            &[inputs],
            &exhausted_options,
            budget,
            || false,
        ),
        Err(Error::ResourceLimit("FSI circulation run budget"))
    ));
    assert_eq!(one.retry_reservations(), reserved);
    let advanced =
        match attempt_continue_hyperelastic(one, &interface, inputs, &options, budget, || false) {
            Attempt::Advanced { run, observations } => {
                assert_eq!(observations.len(), 1);
                run
            }
            _ => panic!("retry should advance within remaining budget"),
        };
    assert_eq!(advanced.retry_reservations(), reserved);
    assert_eq!(advanced.usage(), continued.usage());
    assert_eq!(advanced.steps().len(), 2);
    assert!(
        advanced.usage().fsi_evaluations + reserved.fsi_evaluations
            <= run_budget.maximum_fsi_evaluations
    );
    assert!(
        advanced
            .fsi()
            .velocity_m_s()
            .iter()
            .flatten()
            .zip(continued.fsi().velocity_m_s().iter().flatten())
            .all(|(a, b)| (a - b).abs() < 1e-12)
    );
}

#[derive(Clone)]
struct IndependentSources {
    circuit: hemo_coupling::CircuitBoundary,
    sources: [f64; 2],
    changes: [f64; 2],
    start: f64,
    dt: f64,
}
impl hemo_solver_1d::dynamics::BoundaryDynamics for IndependentSources {
    fn state(&self) -> &[f64] {
        self.circuit.state()
    }
    fn set_state(&mut self, state: &[f64]) -> hemo_core::Result<()> {
        self.circuit.set_state(state)
    }
    fn boundary(&self, node: usize, time: f64) -> hemo_core::Result<hemo_solver_1d::Boundary> {
        self.circuit.boundary(node, time)
    }
    fn rhs(
        &self,
        time: f64,
        exchanges: &[hemo_solver_1d::dynamics::BoundaryExchange],
        derivative: &mut [f64],
    ) -> hemo_core::Result<()> {
        self.circuit.rhs(time, exchanges, derivative)?;
        for ((value, source), change) in derivative.iter_mut().zip(self.sources).zip(self.changes) {
            *value += source + ((time - self.start) / self.dt - 0.5) * change;
        }
        Ok(())
    }
    fn maximum_step_seconds(&self, time: f64) -> hemo_core::Result<f64> {
        self.circuit.maximum_step_seconds(time)
    }
}

fn grid(n: usize, z0: f64, dz: f64) -> TetrahedralMesh {
    let id = |x: usize, y: usize, z: usize| ((x * (n + 1) + y) * (n + 1) + z) as u32;
    let mut points = Vec::new();
    for x in 0..=n {
        for y in 0..=n {
            for z in 0..=n {
                points.push(Point3::new(
                    x as f64 / n as f64,
                    y as f64 / n as f64,
                    z0 + dz * z as f64 / n as f64,
                ));
            }
        }
    }
    let mut cells = Vec::new();
    for x in 0..n {
        for y in 0..n {
            for z in 0..n {
                for order in [
                    [0, 1, 2],
                    [0, 2, 1],
                    [1, 0, 2],
                    [1, 2, 0],
                    [2, 0, 1],
                    [2, 1, 0],
                ] {
                    let mut a = [x, y, z];
                    let mut v = [id(x, y, z); 4];
                    for (i, axis) in order.into_iter().enumerate() {
                        a[axis] += 1;
                        v[i + 1] = id(a[0], a[1], a[2]);
                    }
                    cells.push(v);
                }
            }
        }
    }
    TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap()
}
fn bary(p: Point3<f64>, a: Point3<f64>, b: Point3<f64>, c: Point3<f64>) -> [f64; 3] {
    let det = (b.y - c.y) * (a.x - c.x) + (c.x - b.x) * (a.y - c.y);
    let x = ((b.y - c.y) * (p.x - c.x) + (c.x - b.x) * (p.y - c.y)) / det;
    let y = ((c.y - a.y) * (p.x - c.x) + (a.x - c.x) * (p.y - c.y)) / det;
    [x, y, 1. - x - y].map(|x| {
        if x.abs() < 1e-14 {
            0.
        } else if (x - 1.).abs() < 1e-14 {
            1.
        } else {
            x
        }
    })
}
fn mappings(fluid: &TetrahedralMesh, solid: &TetrahedralMesh) -> Vec<FaceMapping> {
    let solid_faces: Vec<_> = solid
        .boundary_faces()
        .iter()
        .enumerate()
        .filter(|(_, f)| {
            f.vertices()
                .iter()
                .all(|&v| solid.vertices_m()[v as usize].z == 1.)
        })
        .collect();
    let mut result = Vec::new();
    for (fi, face) in fluid.boundary_faces().iter().enumerate() {
        if !face
            .vertices()
            .iter()
            .all(|&v| fluid.vertices_m()[v as usize].z == 1.)
        {
            continue;
        }
        let points = face.vertices().map(|v| fluid.vertices_m()[v as usize]);
        let found = solid_faces
            .iter()
            .find_map(|(si, sf)| {
                let p = sf.vertices().map(|v| solid.vertices_m()[v as usize]);
                let rows = points.map(|q| bary(q, p[0], p[1], p[2]));
                rows.iter()
                    .flatten()
                    .all(|w| *w >= -1e-12 && *w <= 1. + 1e-12)
                    .then_some((*si, rows))
            })
            .unwrap();
        result.push(FaceMapping {
            fluid_face: fi,
            structural_face: found.0,
            structural_weights_at_fluid_vertices: found.1,
        });
    }
    result
}

fn scaled(mesh: &TetrahedralMesh, factor: f64) -> TetrahedralMesh {
    TetrahedralMesh::new(
        mesh.vertices_m()
            .iter()
            .map(|p| Point3::new(p.x * factor, p.y * factor, p.z * factor))
            .collect(),
        mesh.cells().to_vec(),
        Default::default(),
        || false,
    )
    .unwrap()
}

#[test]
fn moving_fluid_structure_and_circulation_exchange_transactionally() {
    let unit_fluid = grid(2, 0., 1.);
    let unit_solid = grid(1, 1., 0.5);
    let mapping = mappings(&unit_fluid, &unit_solid);
    let fluid = scaled(&unit_fluid, 0.001);
    let solid = scaled(&unit_solid, 0.001);
    let interface = SurfaceMotion::new(&fluid, &solid, &mapping, 1e-12, 0.99, || false).unwrap();
    let fixed: Vec<_> = solid
        .vertices_m()
        .iter()
        .enumerate()
        .filter(|(_, p)| p.z == 0.0015)
        .flat_map(|(vertex, _)| (0..3).map(move |axis| FixedDof { vertex, axis }))
        .collect();
    let body = DynamicBody::new(
        &solid,
        Material {
            young_modulus_pa: 1e6,
            poisson_ratio: 0.3,
        },
        1060.,
        &fixed,
        Default::default(),
        || false,
    )
    .unwrap();
    let solid_zero = vec![[0.; 3]; solid.vertices_m().len()];
    let old_solid = body
        .initial_state(&solid_zero, &solid_zero, &solid_zero, || false)
        .unwrap();
    let groups: Vec<Vec<usize>> = [0., 0.001]
        .into_iter()
        .map(|x| {
            fluid
                .boundary_faces()
                .iter()
                .enumerate()
                .filter_map(|(i, f)| {
                    f.vertices()
                        .iter()
                        .all(|&v| (fluid.vertices_m()[v as usize].x - x).abs() < 1e-15)
                        .then_some(i)
                })
                .collect()
        })
        .collect();
    let selected: Vec<_> = groups.iter().flatten().copied().collect();
    let model = Model::new(
        &fluid,
        0,
        FluidOptions {
            density_kg_m3: 1060.,
            dynamic_viscosity_pa_s: 0.004,
            absolute_boundary_flux_tolerance_m3_s: 1e-18,
            ..Default::default()
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(&selected, || false)
    .unwrap();
    let zero = vec![[0.; 3]; model.nodes_m().len()];
    let old_fluid = model
        .initialize_with_momentum_residual(&zero, &vec![0.; fluid.vertices_m().len()], &zero, 0.)
        .unwrap();
    let circulation = common::passive([0., 0.], 0.0001, false);
    let pressures = vec![0.; selected.len()];
    let old = Old {
        interface: &interface,
        fluid: &old_fluid,
        solid: &old_solid,
        circulation: &circulation,
        face_pressure_pa: &pressures,
    };
    let fluid_delta = vec![[0.; 3]; fluid.vertices_m().len()];
    let inputs = Inputs {
        dt_s: 0.0001,
        fluid_mode: Mode::Stokes,
        other_fluid_increment_m: &fluid_delta,
        fluid_body_force_n_m3: &zero,
        port_traction_offsets: None,
        old_external_solid_force_n: &solid_zero,
        new_external_solid_force_n: &solid_zero,
    };
    let options = Options {
        ports: groups
            .iter()
            .enumerate()
            .map(|(i, f)| Port {
                faces: f.clone(),
                compartment: i,
            })
            .collect(),
        coupling: Limits {
            probe_pressure_pa: 0.1,
            pressure_tolerance_pa: 1e-5,
            volume_tolerance_m3: 1e-18,
            ..Default::default()
        },
        fsi: tetra_p2_fsi::Options {
            time_scheme: TimeScheme::Midpoint,
            maximum_iterations: 25,
            absolute_displacement_tolerance_m: 1e-14,
            absolute_interface_velocity_tolerance_m_s: 1e-9,
            ..Default::default()
        },
        maximum_fsi_evaluations: 16,
        ..Default::default()
    };
    let budget = AdvanceBudget {
        maximum_steps: 10000,
        maximum_attempts: 20000,
    };
    let initial_total = circulation.total_volume().value;
    let initial_circuit_volumes = circulation.volumes_m3().to_vec();
    let initial_cells: Vec<_> = circulation.network().segments()[0]
        .vessel()
        .cells()
        .map(|c| (c.area.value, c.flow.value))
        .collect();
    let t = tetra_p2_fsi_circulation::trial_step(old, inputs, &options, budget, || false).unwrap();
    eprintln!(
        "pressure={:?} volumes={:?} pressure_residual={} total={} source={} fsi={} network={} iterations={}",
        t.port_pressures_pa,
        t.port_relative_volumes_m3,
        t.maximum_pressure_residual_pa,
        t.total_volume_change_m3,
        t.circuit_source_residual_m3,
        t.fsi_evaluations,
        t.network_evaluations,
        t.pressure_updates
    );
    assert!(t.maximum_pressure_residual_pa <= options.coupling.pressure_tolerance_pa);
    assert!(t.total_volume_change_m3.abs() < options.coupling.volume_tolerance_m3);
    assert!(t.circuit_source_residual_m3.abs() < options.coupling.volume_tolerance_m3);
    assert_eq!(t.fsi_evaluations, t.network_evaluations);
    assert!(t.network.steps > 0 && t.fsi_evaluations > 1);
    assert!(
        t.fsi()
            .solid()
            .displacement_m()
            .iter()
            .flatten()
            .any(|v| v.abs() > 1e-16)
    );
    assert!(t.port_relative_volumes_m3.iter().any(|v| v.abs() > 1e-18));
    for (i, group) in groups.iter().enumerate() {
        let sum: f64 = group
            .iter()
            .map(|&face| t.fsi().boundary_exchange()[face].relative_volume_m3)
            .sum();
        assert!((sum - t.port_relative_volumes_m3[i]).abs() < 1e-23);
        let pressure = t.circulation().pressures().unwrap()[i].value;
        assert!((pressure - t.port_pressures_pa[i]).abs() < options.coupling.pressure_tolerance_pa);
        let average = 0.5 * (t.port_source_start_m3_s[i] + t.port_source_end_m3_s[i]);
        assert!((average * inputs.dt_s - sum).abs() < 1e-27);
        let mut change = 0.;
        for &face in group {
            let row = t.fsi().boundary_exchange()[face];
            let face_flux = |mesh: &TetrahedralMesh, velocity: &[[f64; 3]]| {
                let f = &mesh.boundary_faces()[face];
                f.vertices()
                    .iter()
                    .map(|&v| {
                        velocity[v as usize]
                            .iter()
                            .zip(f.outward_normal())
                            .map(|(u, n)| u * n)
                            .sum::<f64>()
                    })
                    .sum::<f64>()
                    * f.area_m2()
                    / 3.
            };
            change += row.endpoint_fluid_flux_m3_s
                - face_flux(
                    t.fsi().endpoint_mesh(),
                    t.fsi().endpoint_mesh_velocity_m_s(),
                )
                - row.initial_fluid_flux_m3_s
                + face_flux(&fluid, t.fsi().initial_mesh_velocity_m_s());
        }
        assert!((t.port_source_end_m3_s[i] - t.port_source_start_m3_s[i] - change).abs() < 1e-22);
    }
    assert!(
        t.port_source_end_m3_s
            .iter()
            .zip(&t.port_source_start_m3_s)
            .any(|(a, b)| (a - b).abs() > 1e-14)
    );
    let constant_options = Options {
        source_profile: SourceProfile::Constant,
        ..options.clone()
    };
    let constant =
        tetra_p2_fsi_circulation::trial_step(old, inputs, &constant_options, budget, || false)
            .unwrap();
    for i in 0..groups.len() {
        assert_eq!(
            constant.port_source_start_m3_s[i],
            constant.port_source_end_m3_s[i]
        );
        assert!(
            (constant.port_source_start_m3_s[i] * inputs.dt_s
                - constant.port_relative_volumes_m3[i])
                .abs()
                < 1e-27
        );
    }
    assert!(
        t.port_pressures_pa
            .iter()
            .zip(&constant.port_pressures_pa)
            .any(|(a, b)| (a - b).abs() > 1e-13)
    );
    let face_pressure: Vec<_> = selected
        .iter()
        .map(|&face| {
            let index = usize::from(groups[1].contains(&face));
            t.port_pressures_pa[index]
        })
        .collect();
    let replay = tetra_p2_fsi::trial_step(
        &interface,
        &old_fluid,
        &old_solid,
        inputs.dt_s,
        tetra_p2_fsi::Inputs {
            fluid_mode: inputs.fluid_mode,
            other_fluid_increment_m: &fluid_delta,
            fluid_body_force_n_m3: &zero,
            port_pressure_pa: &face_pressure,
            old_port_pressure_pa: Some(&pressures),
            port_traction_offsets: None,
            old_external_solid_force_n: &solid_zero,
            new_external_solid_force_n: &solid_zero,
        },
        options.fsi,
        || false,
    )
    .unwrap();
    for (a, b) in replay
        .velocity_m_s()
        .iter()
        .flatten()
        .zip(t.fsi().velocity_m_s().iter().flatten())
    {
        assert!((a - b).abs() < 1e-12);
    }
    use hemo_core::{
        Time, Volume,
        uom::si::{time::second, volume::cubic_meter},
    };
    use hemo_solver_1d::dynamics::BoundaryDynamics;
    let mut network = common::network(16, false, Default::default());
    let circuit = hemo_coupling::CircuitBoundary::new(
        &network,
        circulation.circuit().clone(),
        &circulation
            .volumes_m3()
            .iter()
            .map(|v| Volume::new::<cubic_meter>(*v))
            .collect::<Vec<_>>(),
        vec![
            hemo_coupling::PortConnection {
                network_node: 0,
                compartment: 0,
                vessel_to_compartment: common::resistance(0.2),
                compartment_to_vessel: common::resistance(0.01),
            },
            hemo_coupling::PortConnection {
                network_node: 1,
                compartment: 1,
                vessel_to_compartment: common::resistance(0.1),
                compartment_to_vessel: common::resistance(0.4),
            },
        ],
        Time::new::<second>(0.0001),
    )
    .unwrap();
    let mut independent = IndependentSources {
        circuit,
        sources: [
            t.port_relative_volumes_m3[0] / inputs.dt_s,
            t.port_relative_volumes_m3[1] / inputs.dt_s,
        ],
        changes: [
            t.port_source_end_m3_s[0] - t.port_source_start_m3_s[0],
            t.port_source_end_m3_s[1] - t.port_source_start_m3_s[1],
        ],
        start: circulation.time_seconds(),
        dt: inputs.dt_s,
    };
    network
        .advance_coupled_bounded(
            Time::new::<second>(inputs.dt_s),
            &mut independent,
            || Ok(()),
            budget,
        )
        .unwrap();
    for (a, b) in independent.state().iter().zip(t.circulation().volumes_m3()) {
        assert!((a - b).abs() < 1e-16);
    }
    for (a, b) in network.segments()[0]
        .vessel()
        .cells()
        .zip(t.circulation().network().segments()[0].vessel().cells())
    {
        assert!((a.area.value - b.area.value).abs() < 1e-16);
        assert!((a.flow.value - b.flow.value).abs() < 1e-16);
    }
    assert_eq!(old_solid.time_s(), 0.);
    assert_eq!(old_fluid.time_s(), 0.);
    assert_eq!(circulation.time_seconds(), 0.);
    assert_eq!(circulation.total_volume().value, initial_total);
    assert_eq!(circulation.volumes_m3(), initial_circuit_volumes);
    assert_eq!(old_solid.displacement_m(), solid_zero);
    assert_eq!(old_fluid.velocity_m_s(), zero);
    let final_original_cells: Vec<_> = circulation.network().segments()[0]
        .vessel()
        .cells()
        .map(|c| (c.area.value, c.flow.value))
        .collect();
    assert_eq!(final_original_cells, initial_cells);
    let first_fsi_evaluations = t.fsi_evaluations;
    let first_network_evaluations = t.network_evaluations;
    let first_network_steps = t.network_steps;
    let first_network_attempts = t.network_attempts;
    let (step, next_circulation) = t.commit();
    let next_model = step.endpoint_model(|| false).unwrap();
    let next_fluid = step.bind_fluid(&next_model).unwrap();
    let next_old = Old {
        interface: &interface,
        fluid: &next_fluid,
        solid: step.solid(),
        circulation: &next_circulation,
        face_pressure_pa: step.endpoint_port_pressure_pa(),
    };
    let second_inputs = Inputs {
        dt_s: 0.00008,
        ..inputs
    };
    let next =
        tetra_p2_fsi_circulation::trial_step(next_old, second_inputs, &options, budget, || false)
            .unwrap();
    assert!((next.fsi().solid().time_s() - 0.00018).abs() < 1e-14);
    assert!(next.total_volume_change_m3.abs() < options.coupling.volume_tolerance_m3);
    let run_budget = RunBudget {
        maximum_steps: 4,
        maximum_fsi_evaluations: 32,
        maximum_network_evaluations: 32,
        maximum_network_steps: 20000,
        maximum_network_attempts: 40000,
        maximum_sparse_work: 1_000_000_000_000,
        maximum_structural_cell_applications: 40_000_000_000,
        maximum_harmonic_cell_applications: 20_000_000_000,
        maximum_jacobian_subintervals: 1_000_000_000,
        maximum_cumulative_volume_error_m3: 1e-18,
    };
    let (combined, observed) = tetra_p2_fsi_circulation::run_observed(
        old,
        &[inputs, second_inputs],
        &options,
        budget,
        run_budget,
        |fsi, circulation, record| {
            assert_eq!(fsi.solid().time_s(), record.time_s);
            assert_eq!(circulation.time_seconds(), record.time_s);
            Ok((
                record.time_s,
                fsi.velocity_m_s().to_vec(),
                circulation.volumes_m3().to_vec(),
            ))
        },
        || false,
    )
    .unwrap();
    assert_eq!(observed.len(), 2);
    assert_eq!(observed[0].1, step.velocity_m_s());
    assert_eq!(observed[1].1, next.fsi().velocity_m_s());
    assert_eq!(observed[1].2, next.circulation().volumes_m3());
    assert_eq!(observed[0].0, combined.steps()[0].time_s);
    assert_eq!(observed[1].0, combined.steps()[1].time_s);
    assert_eq!(combined.steps()[0].dt_s, inputs.dt_s);
    assert_eq!(combined.steps()[1].dt_s, second_inputs.dt_s);
    let first_batch =
        tetra_p2_fsi_circulation::run(old, &[inputs], &options, budget, run_budget, || false)
            .unwrap();
    use tetra_p2_fsi_circulation::checkpoint::{
        CheckpointInterface, CheckpointLimits, RestorePolicy, RestoreTemplate, restore_checkpoint,
    };
    let checkpoint_limits = CheckpointLimits {
        maximum_bytes: 32 * 1024 * 1024,
        maximum_json_bytes: 16 * 1024 * 1024,
    };
    let policy = RestorePolicy {
        limits: checkpoint_limits,
        maximum_budget: run_budget,
        maximum_mortar_work: 0,
        structural_tolerance: hemo_mechanics::dynamics::checkpoint::RestoreTolerance {
            absolute_force_n: 1e-9,
            relative_force: 1e-9,
        },
        geometry_limits: Default::default(),
    };
    let checkpoint = first_batch
        .to_checkpoint_bytes(checkpoint_limits, || false)
        .unwrap();
    let restored_first = restore_checkpoint(
        &checkpoint,
        RestoreTemplate {
            interface: CheckpointInterface::Matching(&interface),
            fluid_reference_model: &model,
            body: &body,
            circulation: &circulation,
            options: &options,
            policy,
        },
        || false,
    )
    .unwrap();
    assert_eq!(
        restored_first
            .to_checkpoint_bytes(checkpoint_limits, || false)
            .unwrap(),
        checkpoint
    );
    assert_eq!(restored_first.usage(), first_batch.usage());
    assert!(restored_first.mortar_usage().is_none());
    let (continued, continuation_observations) = tetra_p2_fsi_circulation::continue_run_observed(
        &restored_first,
        &interface,
        &[second_inputs],
        &options,
        budget,
        |fsi, circuit, record| {
            Ok((
                fsi.velocity_m_s().to_vec(),
                circuit.volumes_m3().to_vec(),
                record.time_s,
            ))
        },
        || false,
    )
    .unwrap();
    assert_eq!(continuation_observations.len(), 1);
    assert_eq!(
        continued.fsi().velocity_m_s(),
        combined.fsi().velocity_m_s()
    );
    assert_eq!(continued.fsi().pressure_pa(), combined.fsi().pressure_pa());
    assert_eq!(
        continued.initial_volumes_m3(),
        first_batch.initial_volumes_m3()
    );
    let (initial_circuit, initial_fluid) = continued.initial_volumes_m3();
    assert_eq!(initial_circuit, circulation.total_volume().value);
    let independently_summed_initial_fluid: f64 =
        fluid.cell_geometry().iter().map(|g| g.volume_m3()).sum();
    assert_eq!(initial_fluid, independently_summed_initial_fluid);
    let current_fluid: f64 = continued
        .fsi()
        .endpoint_mesh()
        .cell_geometry()
        .iter()
        .map(|g| g.volume_m3())
        .sum();
    let ledger = (continued.circulation().total_volume().value - initial_circuit)
        + (current_fluid - initial_fluid);
    assert_eq!(
        continued
            .steps()
            .last()
            .unwrap()
            .cumulative_volume_change_m3,
        ledger
    );
    assert_eq!(
        continued.fsi().solid().displacement_m(),
        combined.fsi().solid().displacement_m()
    );
    assert_eq!(
        continued.circulation().volumes_m3(),
        combined.circulation().volumes_m3()
    );
    assert_eq!(
        continued.usage().fsi_evaluations,
        combined.usage().fsi_evaluations
    );
    assert_eq!(
        continued.usage().network_steps,
        combined.usage().network_steps
    );
    assert_eq!(
        continued.usage().admitted_sparse_work,
        combined.usage().admitted_sparse_work
    );
    assert_eq!(
        continued
            .steps()
            .iter()
            .map(|s| s.cumulative_volume_change_m3)
            .collect::<Vec<_>>(),
        combined
            .steps()
            .iter()
            .map(|s| s.cumulative_volume_change_m3)
            .collect::<Vec<_>>()
    );
    let third_inputs = Inputs {
        dt_s: 0.00005,
        ..inputs
    };
    let third_batch = tetra_p2_fsi_circulation::continue_run(
        &continued,
        &interface,
        &[third_inputs],
        &options,
        budget,
        || false,
    )
    .unwrap();
    let uninterrupted = tetra_p2_fsi_circulation::run(
        old,
        &[inputs, second_inputs, third_inputs],
        &options,
        budget,
        run_budget,
        || false,
    )
    .unwrap();
    assert_eq!(
        third_batch.fsi().velocity_m_s(),
        uninterrupted.fsi().velocity_m_s()
    );
    assert_eq!(
        third_batch.circulation().volumes_m3(),
        uninterrupted.circulation().volumes_m3()
    );
    assert_eq!(
        third_batch.usage().fsi_evaluations,
        uninterrupted.usage().fsi_evaluations
    );
    assert_eq!(
        third_batch
            .steps()
            .last()
            .unwrap()
            .cumulative_volume_change_m3,
        uninterrupted
            .steps()
            .last()
            .unwrap()
            .cumulative_volume_change_m3
    );
    assert_eq!(
        third_batch.initial_volumes_m3(),
        first_batch.initial_volumes_m3()
    );
    assert_eq!(first_batch.steps().len(), 1);
    assert_eq!(first_batch.fsi().velocity_m_s(), step.velocity_m_s());
    let changed_interface =
        SurfaceMotion::new(&fluid, &solid, &mapping, 2e-12, 0.99, || false).unwrap();
    assert!(matches!(
        tetra_p2_fsi_circulation::continue_run(
            &first_batch,
            &changed_interface,
            &[second_inputs],
            &options,
            budget,
            || false
        ),
        Err(Error::InvalidInput(
            "FSI circulation continuation definition"
        ))
    ));
    let mut changed_ports = options.clone();
    changed_ports.ports.swap(0, 1);
    assert!(matches!(
        tetra_p2_fsi_circulation::continue_run(
            &first_batch,
            &interface,
            &[second_inputs],
            &changed_ports,
            budget,
            || false
        ),
        Err(Error::InvalidInput(
            "FSI circulation continuation definition"
        ))
    ));
    assert!(matches!(
        tetra_p2_fsi_circulation::continue_run_observed(
            &first_batch,
            &interface,
            &[second_inputs],
            &options,
            budget,
            |_, _, _| Err::<(), _>(Error::InvalidInput("continuation observer")),
            || false
        ),
        Err(Error::InvalidInput("continuation observer"))
    ));
    assert_eq!(first_batch.steps().len(), 1);
    assert_eq!(first_batch.fsi().velocity_m_s(), step.velocity_m_s());
    let measured_before_retry = first_batch.usage();
    let velocity_before_retry = first_batch.fsi().velocity_m_s().to_vec();
    let mut retry_options = options.clone();
    retry_options.maximum_fsi_evaluations = 8;
    let retry_step_budget = AdvanceBudget {
        maximum_steps: 1000,
        maximum_attempts: 2000,
    };
    let invalid_retry = Inputs {
        dt_s: 0.,
        ..second_inputs
    };
    let rejected_run = match tetra_p2_fsi_circulation::attempt_continue_observed(
        first_batch,
        &interface,
        invalid_retry,
        &retry_options,
        retry_step_budget,
        |_, _, _| Ok(()),
        || false,
    ) {
        tetra_p2_fsi_circulation::ContinuationAttempt::Rejected {
            run,
            error: Error::InvalidInput(_),
            reservation_charged: true,
        } => run,
        _ => panic!("invalid retry must return the prior state and charge its reservation"),
    };
    assert_eq!(rejected_run.usage(), measured_before_retry);
    assert_eq!(rejected_run.fsi().velocity_m_s(), velocity_before_retry);
    assert_eq!(rejected_run.steps().len(), 1);
    let reserved = rejected_run.retry_reservations();
    assert_eq!(
        reserved.fsi_evaluations,
        retry_options.maximum_fsi_evaluations
    );
    assert_eq!(reserved.network_steps, retry_step_budget.maximum_steps);
    let resumed = match tetra_p2_fsi_circulation::attempt_continue_observed(
        rejected_run,
        &interface,
        second_inputs,
        &retry_options,
        retry_step_budget,
        |fsi, _, _| Ok(fsi.velocity_m_s().to_vec()),
        || false,
    ) {
        tetra_p2_fsi_circulation::ContinuationAttempt::Advanced { run, observations } => {
            assert_eq!(observations.len(), 1);
            assert_eq!(observations[0], continued.fsi().velocity_m_s());
            run
        }
        _ => panic!("valid retry should advance"),
    };
    assert_eq!(resumed.retry_reservations(), reserved);
    assert_eq!(resumed.usage(), continued.usage());
    assert_eq!(resumed.fsi().velocity_m_s(), continued.fsi().velocity_m_s());
    assert_eq!(resumed.initial_volumes_m3(), continued.initial_volumes_m3());
    let refused = match tetra_p2_fsi_circulation::attempt_continue(
        resumed,
        &interface,
        third_inputs,
        &retry_options,
        AdvanceBudget {
            maximum_steps: usize::MAX,
            maximum_attempts: usize::MAX,
        },
        || false,
    ) {
        tetra_p2_fsi_circulation::ContinuationAttempt::Rejected {
            run,
            error: Error::ResourceLimit(_),
            reservation_charged: false,
        } => run,
        _ => panic!("oversized retry must be refused before work"),
    };
    assert_eq!(refused.retry_reservations(), reserved);
    assert_eq!(refused.usage(), continued.usage());
    let bounded = RunBudget {
        maximum_fsi_evaluations: first_fsi_evaluations,
        maximum_network_evaluations: first_network_evaluations,
        ..run_budget
    };
    let first_bounded =
        tetra_p2_fsi_circulation::run(old, &[inputs], &options, budget, bounded, || false).unwrap();
    assert!(matches!(
        tetra_p2_fsi_circulation::continue_run(
            &first_bounded,
            &interface,
            &[second_inputs],
            &options,
            budget,
            || false
        ),
        Err(Error::ResourceLimit("FSI circulation run budget"))
    ));
    assert_eq!(first_bounded.steps().len(), 1);
    let short_budget = RunBudget {
        maximum_steps: 1,
        ..run_budget
    };
    let first_short =
        tetra_p2_fsi_circulation::run(old, &[inputs], &options, budget, short_budget, || false)
            .unwrap();
    assert!(matches!(
        tetra_p2_fsi_circulation::continue_run(
            &first_short,
            &interface,
            &[second_inputs],
            &options,
            budget,
            || false
        ),
        Err(Error::ResourceLimit("FSI circulation run steps"))
    ));
    let zero_offsets = vec![[[0.; 3]; 6]; selected.len()];
    let offsets: Vec<_> = selected
        .iter()
        .map(|&face| {
            let n = fluid.boundary_faces()[face].outward_normal();
            model
                .boundary_face_velocity_nodes(face)
                .unwrap()
                .map(|node| {
                    let y = model.nodes_m()[node].y / 0.001;
                    [0., 0.01 * (1. - 2. * y) * n[0], 0.]
                })
        })
        .collect();
    let offsets2: Vec<_> = offsets
        .iter()
        .map(|f| f.map(|v| v.map(|x| 2. * x)))
        .collect();
    let loaded_first = Inputs {
        port_traction_offsets: Some(tetra_p2_fsi::PortTractionOffsets {
            old_pa: &zero_offsets,
            endpoint_pa: &offsets,
        }),
        ..inputs
    };
    let loaded_second = Inputs {
        port_traction_offsets: Some(tetra_p2_fsi::PortTractionOffsets {
            old_pa: &offsets,
            endpoint_pa: &offsets2,
        }),
        ..second_inputs
    };
    let loaded = tetra_p2_fsi_circulation::run(
        old,
        &[loaded_first, loaded_second],
        &options,
        budget,
        run_budget,
        || false,
    )
    .unwrap();
    let first_loaded =
        tetra_p2_fsi_circulation::run(old, &[loaded_first], &options, budget, run_budget, || false)
            .unwrap();
    let loaded_bytes = first_loaded
        .to_checkpoint_bytes(checkpoint_limits, || false)
        .unwrap();
    let loaded_restored = restore_checkpoint(
        &loaded_bytes,
        RestoreTemplate {
            interface: CheckpointInterface::Matching(&interface),
            fluid_reference_model: &model,
            body: &body,
            circulation: &circulation,
            options: &options,
            policy,
        },
        || false,
    )
    .unwrap();
    assert_eq!(
        loaded_restored
            .fsi()
            .endpoint_port_traction_offsets_pa()
            .unwrap(),
        offsets
    );
    let continued_loaded = tetra_p2_fsi_circulation::continue_run(
        &loaded_restored,
        &interface,
        &[loaded_second],
        &options,
        budget,
        || false,
    )
    .unwrap();
    assert_eq!(
        continued_loaded.fsi().velocity_m_s(),
        loaded.fsi().velocity_m_s()
    );
    assert_eq!(
        continued_loaded.circulation().volumes_m3(),
        loaded.circulation().volumes_m3()
    );
    assert_eq!(
        continued_loaded.fsi().endpoint_port_traction_offsets_pa(),
        loaded.fsi().endpoint_port_traction_offsets_pa()
    );
    assert_eq!(
        continued_loaded
            .steps()
            .last()
            .unwrap()
            .cumulative_volume_change_m3,
        loaded.steps().last().unwrap().cumulative_volume_change_m3
    );
    assert_eq!(
        loaded.fsi().endpoint_port_traction_offsets_pa().unwrap(),
        offsets2
    );
    assert!(
        loaded
            .steps()
            .iter()
            .all(|s| s.maximum_pressure_residual_pa <= options.coupling.pressure_tolerance_pa)
    );
    assert!(
        loaded
            .steps()
            .iter()
            .all(|s| s.cumulative_volume_change_m3.abs()
                <= run_budget.maximum_cumulative_volume_error_m3)
    );
    assert!(
        loaded
            .fsi()
            .velocity_m_s()
            .iter()
            .flatten()
            .zip(combined.fsi().velocity_m_s().iter().flatten())
            .any(|(a, b)| (a - b).abs() > 1e-10)
    );
    let inconsistent = Inputs {
        port_traction_offsets: Some(tetra_p2_fsi::PortTractionOffsets {
            old_pa: &zero_offsets,
            endpoint_pa: &offsets2,
        }),
        ..second_inputs
    };
    assert!(matches!(
        tetra_p2_fsi_circulation::continue_run(
            &first_loaded,
            &interface,
            &[inconsistent],
            &options,
            budget,
            || false
        ),
        Err(Error::InvalidInput("FSI circulation traction history"))
    ));
    assert_eq!(first_loaded.steps().len(), 1);
    assert!(matches!(
        tetra_p2_fsi_circulation::run(
            old,
            &[loaded_first, inconsistent],
            &options,
            budget,
            run_budget,
            || false
        ),
        Err(Error::InvalidInput("FSI circulation traction history"))
    ));
    assert_eq!(circulation.volumes_m3(), initial_circuit_volumes);
    // These two deliberately supplied histories have the same midpoint load.
    // They test stage interpolation; the caller normally supplies the actual
    // prior endpoint rather than the artificial second history used here.
    let rise = Inputs {
        port_traction_offsets: Some(tetra_p2_fsi::PortTractionOffsets {
            old_pa: &zero_offsets,
            endpoint_pa: &offsets2,
        }),
        ..inputs
    };
    let constant = Inputs {
        port_traction_offsets: Some(tetra_p2_fsi::PortTractionOffsets {
            old_pa: &offsets,
            endpoint_pa: &offsets,
        }),
        ..inputs
    };
    let rise_result =
        tetra_p2_fsi_circulation::trial_step(old, rise, &options, budget, || false).unwrap();
    let constant_result =
        tetra_p2_fsi_circulation::trial_step(old, constant, &options, budget, || false).unwrap();
    assert_eq!(
        rise_result.fsi().velocity_m_s(),
        constant_result.fsi().velocity_m_s()
    );
    assert_eq!(
        rise_result.port_pressures_pa,
        constant_result.port_pressures_pa
    );
    let mut bad_offsets = offsets.clone();
    bad_offsets[0][0][0] = f64::NAN;
    let invalid = Inputs {
        port_traction_offsets: Some(tetra_p2_fsi::PortTractionOffsets {
            old_pa: &zero_offsets,
            endpoint_pa: &bad_offsets,
        }),
        ..inputs
    };
    assert!(
        tetra_p2_fsi_circulation::trial_step(old, invalid, &options, budget, || false).is_err()
    );
    let calls = Cell::new(0);
    assert!(matches!(
        tetra_p2_fsi_circulation::run_observed(
            old,
            &[inputs, second_inputs],
            &options,
            budget,
            run_budget,
            |_, _, _| {
                calls.set(calls.get() + 1);
                if calls.get() == 2 {
                    Err(Error::InvalidInput("observer failure"))
                } else {
                    Ok(())
                }
            },
            || false,
        ),
        Err(Error::InvalidInput("observer failure"))
    ));
    assert_eq!(calls.get(), 2);
    assert_eq!(old_fluid.time_s(), 0.);
    assert_eq!(old_solid.time_s(), 0.);
    assert_eq!(circulation.volumes_m3(), initial_circuit_volumes);
    eprintln!(
        "run steps={} time={} fsi_evaluations={} network_evaluations={} network_steps={} network_attempts={} cumulative_volume_change={}",
        combined.steps().len(),
        combined.fsi().solid().time_s(),
        combined.usage().fsi_evaluations,
        combined.usage().network_evaluations,
        combined.usage().network_steps,
        combined.usage().network_attempts,
        combined.steps().last().unwrap().cumulative_volume_change_m3
    );
    assert_eq!(combined.steps().len(), 2);
    assert_eq!(combined.fsi().velocity_m_s(), next.fsi().velocity_m_s());
    assert_eq!(combined.fsi().pressure_pa(), next.fsi().pressure_pa());
    assert_eq!(
        combined.fsi().solid().displacement_m(),
        next.fsi().solid().displacement_m()
    );
    assert_eq!(
        combined.circulation().volumes_m3(),
        next.circulation().volumes_m3()
    );
    assert_eq!(
        combined.usage().fsi_evaluations,
        first_fsi_evaluations + next.fsi_evaluations
    );
    assert_eq!(
        combined.usage().network_evaluations,
        first_network_evaluations + next.network_evaluations
    );
    assert_eq!(
        combined.usage().network_steps,
        first_network_steps + next.network_steps
    );
    assert_eq!(
        combined.usage().network_attempts,
        first_network_attempts + next.network_attempts
    );
    assert_eq!(
        combined.usage().admitted_sparse_work,
        combined.usage().fsi_evaluations as u64 * options.fsi.maximum_sparse_work
    );
    assert_eq!(
        combined.usage().admitted_structural_cell_applications,
        combined.usage().fsi_evaluations as u64 * options.fsi.maximum_structural_cell_applications
    );
    assert_eq!(
        combined.usage().admitted_harmonic_cell_applications,
        combined.usage().fsi_evaluations as u64 * options.fsi.maximum_harmonic_cell_applications
    );
    assert_eq!(
        combined.usage().admitted_jacobian_subintervals,
        combined.usage().fsi_evaluations as u64 * options.fsi.maximum_total_jacobian_subintervals
    );
    assert_eq!(
        combined
            .steps()
            .iter()
            .map(|s| s.fsi_evaluations)
            .sum::<usize>(),
        combined.usage().fsi_evaluations
    );
    assert_eq!(
        combined
            .steps()
            .iter()
            .map(|s| s.network_evaluations)
            .sum::<usize>(),
        combined.usage().network_evaluations
    );
    assert_eq!(
        combined
            .steps()
            .iter()
            .map(|s| s.network_steps)
            .sum::<usize>(),
        combined.usage().network_steps
    );
    assert_eq!(
        combined
            .steps()
            .iter()
            .map(|s| s.network_attempts)
            .sum::<usize>(),
        combined.usage().network_attempts
    );
    assert!(
        combined
            .steps()
            .iter()
            .all(|s| s.cumulative_volume_change_m3.abs() < 1e-18)
    );
    let (final_fsi, final_circulation) = combined.commit();
    let final_model = final_fsi.endpoint_model(|| false).unwrap();
    let final_fluid = final_fsi.bind_fluid(&final_model).unwrap();
    let restart = Old {
        interface: &interface,
        fluid: &final_fluid,
        solid: final_fsi.solid(),
        circulation: &final_circulation,
        face_pressure_pa: final_fsi.endpoint_port_pressure_pa(),
    };
    let continued =
        tetra_p2_fsi_circulation::run(restart, &[inputs], &options, budget, run_budget, || false)
            .unwrap();
    assert!((continued.fsi().solid().time_s() - 0.00028).abs() < 1e-14);
    let late_invalid = Inputs {
        dt_s: -1.,
        ..inputs
    };
    assert!(matches!(
        tetra_p2_fsi_circulation::run(
            old,
            &[inputs, late_invalid],
            &options,
            budget,
            run_budget,
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    let exhausted = RunBudget {
        maximum_fsi_evaluations: first_fsi_evaluations,
        ..run_budget
    };
    assert!(matches!(
        tetra_p2_fsi_circulation::run(
            old,
            &[inputs, second_inputs],
            &options,
            budget,
            exhausted,
            || { false }
        ),
        Err(Error::ResourceLimit("FSI circulation run budget"))
    ));
    let tight = RunBudget {
        maximum_cumulative_volume_error_m3: 1e-30,
        ..run_budget
    };
    assert!(matches!(
        tetra_p2_fsi_circulation::run(old, &[inputs], &options, budget, tight, || false),
        Err(Error::Numerical("FSI circulation cumulative volume"))
    ));
    let short = RunBudget {
        maximum_steps: 1,
        ..run_budget
    };
    assert!(matches!(
        tetra_p2_fsi_circulation::run(old, &[inputs, inputs], &options, budget, short, || false),
        Err(Error::ResourceLimit("FSI circulation run steps"))
    ));
    assert!(matches!(
        tetra_p2_fsi_circulation::run(old, &[inputs], &options, budget, run_budget, || true),
        Err(Error::Cancelled)
    ));
    let one_step_checks = Cell::new(0usize);
    let one_step =
        tetra_p2_fsi_circulation::run(old, &[inputs], &options, budget, run_budget, || {
            one_step_checks.set(one_step_checks.get() + 1);
            false
        })
        .unwrap();
    assert_eq!(one_step.steps().len(), 1);
    let later_checks = Cell::new(0usize);
    assert!(matches!(
        tetra_p2_fsi_circulation::run(
            old,
            &[inputs, second_inputs],
            &options,
            budget,
            run_budget,
            || {
                later_checks.set(later_checks.get() + 1);
                later_checks.get() > one_step_checks.get() + 4
            }
        ),
        Err(Error::Cancelled)
    ));
    assert!(later_checks.get() > one_step_checks.get());
    for limited in [
        RunBudget {
            maximum_network_evaluations: 0,
            ..run_budget
        },
        RunBudget {
            maximum_network_steps: 0,
            ..run_budget
        },
        RunBudget {
            maximum_network_attempts: 0,
            ..run_budget
        },
        RunBudget {
            maximum_sparse_work: options.fsi.maximum_sparse_work - 1,
            ..run_budget
        },
        RunBudget {
            maximum_structural_cell_applications: options.fsi.maximum_structural_cell_applications
                - 1,
            ..run_budget
        },
        RunBudget {
            maximum_harmonic_cell_applications: options.fsi.maximum_harmonic_cell_applications - 1,
            ..run_budget
        },
        RunBudget {
            maximum_jacobian_subintervals: options.fsi.maximum_total_jacobian_subintervals - 1,
            ..run_budget
        },
    ] {
        assert!(matches!(
            tetra_p2_fsi_circulation::run(old, &[inputs], &options, budget, limited, || false),
            Err(Error::ResourceLimit("FSI circulation run budget"))
        ));
    }
    assert_eq!(old_solid.time_s(), 0.);
    assert_eq!(old_fluid.time_s(), 0.);
    assert_eq!(circulation.time_seconds(), 0.);
    assert_eq!(circulation.total_volume().value, initial_total);
    assert_eq!(circulation.volumes_m3(), initial_circuit_volumes);
    assert_eq!(old_solid.displacement_m(), solid_zero);
    assert_eq!(old_fluid.velocity_m_s(), zero);
    let after_cancel_cells: Vec<_> = circulation.network().segments()[0]
        .vessel()
        .cells()
        .map(|c| (c.area.value, c.flow.value))
        .collect();
    assert_eq!(after_cancel_cells, initial_cells);
    // Here the 1D vessel connects only to compartment 0. Compartment 1 has no
    // 0D or 1D path and is reachable solely through the declared 3D domain.
    use hemo_coupling::{Circulation, CirculationOptions, PortConnection};
    use hemo_solver_0d::circuit::ClosedLoop;
    let disconnected = ClosedLoop::new_components(
        vec![common::vascular(100., 2.), common::vascular(200., 4.)],
        vec![],
    )
    .unwrap();
    let vessel_ports = vec![
        PortConnection {
            network_node: 0,
            compartment: 0,
            vessel_to_compartment: common::resistance(0.2),
            compartment_to_vessel: common::resistance(0.01),
        },
        PortConnection {
            network_node: 1,
            compartment: 0,
            vessel_to_compartment: common::resistance(0.1),
            compartment_to_vessel: common::resistance(0.4),
        },
    ];
    let pending = Circulation::new_with_external_links(
        common::network(16, false, Default::default()),
        disconnected,
        &[common::volume(100.), common::volume(200.)],
        vessel_ports,
        CirculationOptions {
            maximum_step: Time::new::<second>(0.0001),
            ..Default::default()
        },
        vec![[0, 1]],
    )
    .unwrap();
    assert_eq!(pending.circuit().connected_component_count(), 2);
    assert!(pending.circuit().connections().is_empty());
    let pending_old = Old {
        circulation: &pending,
        ..old
    };
    let mut wrong_ports = options.clone();
    wrong_ports.ports[1].compartment = 0;
    assert!(matches!(
        tetra_p2_fsi_circulation::trial_step(pending_old, inputs, &wrong_ports, budget, || false),
        Err(Error::InvalidInput("FSI declared external ports"))
    ));
    assert!(matches!(
        hemo_coupling::tetra_p2_multiscale::Coupler::new(
            &model,
            pending.clone(),
            options.ports.clone(),
            options.coupling,
            hemo_coupling::tetra_p2_multiscale::FluidMode::Stokes
        ),
        Err(Error::InvalidInput(
            "circulation requires moving FSI external coupling"
        ))
    ));
    let initial_isolated = pending.volumes_m3()[1];
    let bridged = tetra_p2_fsi_circulation::run(
        pending_old,
        &[inputs, second_inputs],
        &options,
        budget,
        run_budget,
        || false,
    )
    .unwrap();
    let exchanged: f64 = bridged
        .steps()
        .iter()
        .map(|s| s.port_relative_volumes_m3[1])
        .sum();
    let isolated_change = bridged.circulation().volumes_m3()[1] - initial_isolated;
    assert!(exchanged.abs() > 1e-18);
    assert!((isolated_change - exchanged).abs() < 2e-19);
    assert_eq!(bridged.circulation().external_links(), &[[0, 1]]);
    eprintln!(
        "3d_only_bridge steps={} isolated_volume_change={} external_exchange={} error={}",
        bridged.steps().len(),
        isolated_change,
        exchanged,
        isolated_change - exchanged
    );
    let (bridge_step, mut bridge_circulation) = bridged.commit();
    assert!(matches!(
        bridge_circulation.advance(Time::new::<second>(0.0001)),
        Err(Error::InvalidInput(
            "circulation requires declared external coupling"
        ))
    ));
    let bridge_model = bridge_step.endpoint_model(|| false).unwrap();
    let bridge_fluid = bridge_step.bind_fluid(&bridge_model).unwrap();
    let bridge_restart = Old {
        interface: &interface,
        fluid: &bridge_fluid,
        solid: bridge_step.solid(),
        circulation: &bridge_circulation,
        face_pressure_pa: bridge_step.endpoint_port_pressure_pa(),
    };
    let bridge_next = tetra_p2_fsi_circulation::run(
        bridge_restart,
        &[inputs],
        &options,
        budget,
        run_budget,
        || false,
    )
    .unwrap();
    assert!((bridge_next.fsi().solid().time_s() - 0.00028).abs() < 1e-14);
    assert_eq!(pending.time_seconds(), 0.);
    assert_eq!(pending.volumes_m3()[1], initial_isolated);
    let third_faces: Vec<_> = fluid
        .boundary_faces()
        .iter()
        .enumerate()
        .filter_map(|(i, f)| {
            f.vertices()
                .iter()
                .all(|&v| fluid.vertices_m()[v as usize].y.abs() < 1e-15)
                .then_some(i)
        })
        .collect();
    let mut selected_three = selected.clone();
    selected_three.extend(&third_faces);
    let model_three = Model::new(&fluid, 0, model.options(), || false)
        .unwrap()
        .with_traction_faces(&selected_three, || false)
        .unwrap();
    let zero_three = vec![[0.; 3]; model_three.nodes_m().len()];
    let fluid_three = model_three
        .initialize_with_momentum_residual(
            &zero_three,
            &vec![0.; fluid.vertices_m().len()],
            &zero_three,
            0.,
        )
        .unwrap();
    let three_circuit = ClosedLoop::new_components(
        vec![
            common::vascular(100., 2.),
            common::vascular(200., 4.),
            common::vascular(300., 6.),
        ],
        vec![],
    )
    .unwrap();
    let three_bindings = vec![
        PortConnection {
            network_node: 0,
            compartment: 0,
            vessel_to_compartment: common::resistance(0.2),
            compartment_to_vessel: common::resistance(0.01),
        },
        PortConnection {
            network_node: 1,
            compartment: 0,
            vessel_to_compartment: common::resistance(0.1),
            compartment_to_vessel: common::resistance(0.4),
        },
    ];
    let three_circulation = Circulation::new_with_external_links(
        common::network(16, false, Default::default()),
        three_circuit,
        &[
            common::volume(100.),
            common::volume(200.),
            common::volume(300.),
        ],
        three_bindings,
        CirculationOptions {
            maximum_step: Time::new::<second>(0.0001),
            ..Default::default()
        },
        vec![[0, 1], [1, 2]],
    )
    .unwrap();
    let three_pressure = vec![0.; selected_three.len()];
    let three_old = Old {
        interface: &interface,
        fluid: &fluid_three,
        solid: &old_solid,
        circulation: &three_circulation,
        face_pressure_pa: &three_pressure,
    };
    let three_inputs = Inputs {
        fluid_body_force_n_m3: &zero_three,
        ..inputs
    };
    let mut three_options = options.clone();
    three_options.ports.push(Port {
        faces: third_faces,
        compartment: 2,
    });
    let three = tetra_p2_fsi_circulation::run(
        three_old,
        &[three_inputs],
        &three_options,
        budget,
        run_budget,
        || false,
    )
    .unwrap();
    for compartment in [1, 2] {
        let change = three.circulation().volumes_m3()[compartment]
            - three_circulation.volumes_m3()[compartment];
        assert!((change - three.steps()[0].port_relative_volumes_m3[compartment]).abs() < 2e-19);
    }
    assert_eq!(three.circulation().external_links(), &[[0, 1], [1, 2]]);
    eprintln!(
        "3d_tree compartments=3 port_volumes={:?}",
        three.steps()[0].port_relative_volumes_m3
    );
    assert!(matches!(
        tetra_p2_fsi_circulation::trial_step(old, inputs, &options, budget, || true),
        Err(Error::Cancelled)
    ));
    let wrong_pressure = vec![1.; selected.len()];
    let wrong = Old {
        face_pressure_pa: &wrong_pressure,
        ..old
    };
    assert!(matches!(
        tetra_p2_fsi_circulation::trial_step(wrong, inputs, &options, budget, || false),
        Err(Error::InvalidInput(
            "FSI circulation prior pressure mismatch"
        ))
    ));
    let bad = Options {
        maximum_fsi_evaluations: 1,
        ..options.clone()
    };
    assert!(matches!(
        tetra_p2_fsi_circulation::trial_step(old, inputs, &bad, budget, || false),
        Err(Error::ResourceLimit("FSI circulation evaluations"))
    ));
}
