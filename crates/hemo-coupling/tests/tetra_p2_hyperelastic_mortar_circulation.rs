#![cfg(feature = "p2-fsi-circulation")]
mod common;
use hemo_core::Error;
use hemo_coupling::{
    surface_overlap::{CoplanarMortar, MortarOptions, OverlapOptions},
    tetra_multiscale::{Limits, Port},
    tetra_p2_fsi,
    tetra_p2_fsi_circulation::{
        self as coupled, HyperelasticMortarOld, Inputs, MortarCirculationOptions, Options,
    },
};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{
    dynamics::FixedDof,
    hyperelastic::{Material as FiniteMaterial, dynamics::DynamicBody as FiniteBody},
};
use hemo_solver_1d::network::AdvanceBudget;
use hemo_solver_3d::tetra_p2::{Mode, Model, Options as FluidOptions};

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
                    let mut position = [x, y, z];
                    let mut cell = [id(x, y, z); 4];
                    for (i, axis) in order.into_iter().enumerate() {
                        position[axis] += 1;
                        cell[i + 1] = id(position[0], position[1], position[2]);
                    }
                    cells.push(cell);
                }
            }
        }
    }
    TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap()
}

fn patch(mesh: &TetrahedralMesh) -> Vec<usize> {
    mesh.boundary_faces()
        .iter()
        .enumerate()
        .filter(|(_, face)| {
            face.vertices()
                .iter()
                .all(|v| mesh.vertices_m()[*v as usize].z == 0.)
        })
        .map(|(i, _)| i)
        .collect()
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
fn finite_strain_nonmatching_mortar_circulation_is_transactional() {
    let fluid = scaled(&grid(2, 0., 1.), 0.001);
    let solid = scaled(&grid(1, -1., 1.), 0.001);
    let ff = patch(&fluid);
    let sf = patch(&solid);
    let interface = CoplanarMortar::build(
        &fluid,
        &solid,
        &ff,
        &sf,
        OverlapOptions {
            distance_tolerance_m: 1e-12,
            relative_area_tolerance: 1e-10,
            maximum_pair_checks: 1000,
        },
        MortarOptions {
            maximum_work: 1_000_000,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    let fixed: Vec<_> = solid
        .vertices_m()
        .iter()
        .enumerate()
        .filter(|(_, p)| p.z == -0.001)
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
                        .all(|v| (fluid.vertices_m()[*v as usize].x - x).abs() < 1e-15)
                        .then_some(i)
                })
                .collect()
        })
        .collect();
    let faces: Vec<_> = groups.iter().flatten().copied().collect();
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
    .with_traction_faces(&faces, || false)
    .unwrap();
    let zero = vec![[0.; 3]; model.nodes_m().len()];
    let boundary = vec![[0.; 3]; fluid.vertices_m().len()];
    let circulation = common::passive([0., 0.], 0.0001, false);
    let inputs = Inputs {
        dt_s: 0.0001,
        fluid_mode: Mode::Stokes,
        other_fluid_increment_m: &boundary,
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
    assert_ne!(ff.len(), sf.len());
    let per = tetra_p2_fsi::mortar_work_bound(&interface, options.fsi.maximum_iterations).unwrap();
    let mortar = MortarCirculationOptions {
        fsi: tetra_p2_fsi::MortarFsiOptions {
            maximum_gap_m: 1e-10,
            minimum_opposition_cos: 0.99,
            absolute_interface_power_tolerance_w: 1e-14,
            relative_interface_power_tolerance: 1e-9,
            maximum_total_mortar_work: per,
        },
        maximum_total_mortar_work: per * options.maximum_fsi_evaluations as u64,
    };
    let budget = AdvanceBudget {
        maximum_steps: 10000,
        maximum_attempts: 20000,
    };
    let solid_initial = body
        .initial_state(&solid_zero, &solid_zero, &solid_zero, || false)
        .unwrap();
    let fluid_initial = model
        .initialize_with_momentum_residual(&zero, &vec![0.; fluid.vertices_m().len()], &zero, 0.)
        .unwrap();
    let pressure = vec![0.; faces.len()];
    let old = HyperelasticMortarOld {
        interface: &interface,
        fluid: &fluid_initial,
        solid: &solid_initial,
        circulation: &circulation,
        face_pressure_pa: &pressure,
    };
    assert!(matches!(
        coupled::trial_hyperelastic_mortar(
            old,
            inputs,
            &options,
            MortarCirculationOptions {
                maximum_total_mortar_work: mortar.maximum_total_mortar_work - 1,
                ..mortar
            },
            budget,
            || false
        ),
        Err(Error::ResourceLimit("FSI circulation mortar work"))
    ));
    assert!(matches!(
        coupled::trial_hyperelastic_mortar(old, inputs, &options, mortar, budget, || true),
        Err(Error::Cancelled)
    ));
    let result =
        coupled::trial_hyperelastic_mortar(old, inputs, &options, mortar, budget, || false)
            .unwrap();
    assert!(result.maximum_pressure_residual_pa <= options.coupling.pressure_tolerance_pa);
    assert!(result.total_volume_change_m3.abs() <= options.coupling.volume_tolerance_m3);
    assert!(result.circuit_source_residual_m3.abs() <= options.coupling.volume_tolerance_m3);
    assert!(result.fsi_evaluations > 1 && result.network.steps > 0);
    assert!(
        result
            .port_relative_volumes_m3
            .iter()
            .any(|v| v.abs() > 1e-18)
    );
    let endpoint_model = result.fsi().endpoint_model(|| false).unwrap();
    let condensed = interface
        .condense_p2_reactions(
            &endpoint_model,
            result.fsi().stage_momentum_residual_n(),
            || false,
        )
        .unwrap();
    let transferred = interface
        .distribute_forces(&condensed.vertex_forces_n, || false)
        .unwrap();
    assert!(
        transferred
            .values
            .iter()
            .flatten()
            .zip(result.fsi().solid().force_n().iter().flatten())
            .all(|(a, b)| (a - b).abs() < 1e-10)
    );
    let projected = interface
        .interpolate(result.fsi().solid().velocity_m_s(), || false)
        .unwrap();
    let dot = |a: &[[f64; 3]], b: &[[f64; 3]]| -> f64 {
        a.iter()
            .flatten()
            .zip(b.iter().flatten())
            .map(|(x, y)| x * y)
            .sum()
    };
    let fluid_power = dot(&condensed.vertex_forces_n, &projected.values);
    let solid_power = dot(&transferred.values, result.fsi().solid().velocity_m_s());
    assert!(
        (fluid_power - solid_power).abs()
            <= mortar.fsi.absolute_interface_power_tolerance_w
                + mortar.fsi.relative_interface_power_tolerance
                    * fluid_power.abs().max(solid_power.abs())
    );
    let current_solid = TetrahedralMesh::new(
        solid
            .vertices_m()
            .iter()
            .zip(result.fsi().solid().displacement_m())
            .map(|(p, d)| Point3::new(p.x + d[0], p.y + d[1], p.z + d[2]))
            .collect(),
        solid.cells().to_vec(),
        Default::default(),
        || false,
    )
    .unwrap();
    interface
        .measure_configuration(result.fsi().endpoint_mesh(), &current_solid, || false)
        .unwrap()
        .admit(mortar.fsi.maximum_gap_m, mortar.fsi.minimum_opposition_cos)
        .unwrap();
    let matched: Vec<_> = model
        .traction_faces()
        .iter()
        .map(|face| {
            let port = groups
                .iter()
                .position(|group| group.contains(face))
                .unwrap();
            result.port_pressures_pa[port]
        })
        .collect();
    let replay = tetra_p2_fsi::trial_hyperelastic_mortar(
        &interface,
        &fluid_initial,
        &solid_initial,
        inputs.dt_s,
        tetra_p2_fsi::Inputs {
            fluid_mode: inputs.fluid_mode,
            other_fluid_increment_m: &boundary,
            fluid_body_force_n_m3: &zero,
            port_pressure_pa: &matched,
            old_port_pressure_pa: Some(&pressure),
            port_traction_offsets: None,
            old_external_solid_force_n: &solid_zero,
            new_external_solid_force_n: &solid_zero,
        },
        tetra_p2_fsi::MortarTrialOptions {
            fsi: options.fsi,
            mortar: mortar.fsi,
        },
        || false,
    )
    .unwrap();
    assert!(
        replay
            .velocity_m_s()
            .iter()
            .flatten()
            .zip(result.fsi().velocity_m_s().iter().flatten())
            .all(|(a, b)| (a - b).abs() < 1e-12)
    );
    assert!(
        replay
            .solid()
            .displacement_m()
            .iter()
            .flatten()
            .zip(result.fsi().solid().displacement_m().iter().flatten())
            .all(|(a, b)| (a - b).abs() < 1e-15)
    );
    let volumes_before = circulation.volumes_m3().to_vec();
    let (step, next_circuit) = result.commit();
    let next_model = step.endpoint_model(|| false).unwrap();
    let next_fluid = step.bind_fluid(&next_model).unwrap();
    let next = coupled::trial_hyperelastic_mortar(
        HyperelasticMortarOld {
            interface: &interface,
            fluid: &next_fluid,
            solid: step.solid(),
            circulation: &next_circuit,
            face_pressure_pa: step.endpoint_port_pressure_pa(),
        },
        inputs,
        &options,
        mortar,
        budget,
        || false,
    )
    .unwrap();
    assert!((next.fsi().solid().time_s() - 2. * inputs.dt_s).abs() < 1e-15);
    assert!((next.circulation().time_seconds() - 2. * inputs.dt_s).abs() < 1e-15);
    assert!(next.total_volume_change_m3.abs() <= options.coupling.volume_tolerance_m3);
    assert_eq!(circulation.volumes_m3(), volumes_before);
    assert_eq!(fluid_initial.time_s(), 0.);
    assert_eq!(solid_initial.time_s(), 0.);

    let run_budget = coupled::RunBudget {
        maximum_steps: 3,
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
    let maximum_mortar_work = per * 64;
    let (one, observations) = coupled::run_hyperelastic_mortar_observed(
        old,
        &[inputs],
        &options,
        mortar,
        budget,
        run_budget,
        maximum_mortar_work,
        |fsi, circuit, record| {
            assert_eq!(fsi.solid().time_s(), circuit.time_seconds());
            Ok(record.time_s)
        },
        || false,
    )
    .unwrap();
    assert_eq!(observations, vec![inputs.dt_s]);
    assert_eq!(one.steps().len(), 1);
    assert_eq!(
        one.mortar_usage().admitted_work,
        per * one.usage().fsi_evaluations as u64
    );
    assert_eq!(one.mortar_usage().retry_reserved_work, 0);
    assert_eq!(one.fsi().velocity_m_s(), step.velocity_m_s());
    let continued = coupled::continue_hyperelastic_mortar_run(
        &one,
        &interface,
        &[inputs],
        &options,
        mortar,
        budget,
        || false,
    )
    .unwrap();
    assert_eq!(continued.steps().len(), 2);
    assert_eq!(continued.initial_volumes_m3(), one.initial_volumes_m3());
    assert_eq!(
        continued.mortar_usage().admitted_work,
        per * continued.usage().fsi_evaluations as u64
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
    let combined = coupled::run_hyperelastic_mortar(
        old,
        &[inputs, inputs],
        &options,
        mortar,
        budget,
        run_budget,
        maximum_mortar_work,
        || false,
    )
    .unwrap();
    assert_eq!(combined.usage(), continued.usage());
    assert_eq!(combined.mortar_usage(), continued.mortar_usage());
    assert_eq!(
        combined.fsi().velocity_m_s(),
        continued.fsi().velocity_m_s()
    );
    let changed_options = Options {
        source_profile: coupled::SourceProfile::Constant,
        ..options.clone()
    };
    assert!(matches!(
        coupled::continue_hyperelastic_mortar_run(
            &one,
            &interface,
            &[inputs],
            &changed_options,
            mortar,
            budget,
            || false
        ),
        Err(Error::InvalidInput(
            "FSI circulation continuation definition"
        ))
    ));

    use coupled::HyperelasticMortarContinuationAttempt as Attempt;
    let one = match coupled::attempt_continue_hyperelastic_mortar(
        one,
        &interface,
        inputs,
        &options,
        mortar,
        budget,
        || true,
    ) {
        Attempt::Rejected {
            run,
            error: Error::Cancelled,
            reservation_charged: false,
        } => run,
        _ => panic!("cancellation must not charge work"),
    };
    let original_usage = one.usage();
    let one = match coupled::attempt_continue_hyperelastic_mortar_observed(
        one,
        &interface,
        inputs,
        &options,
        mortar,
        budget,
        |_, _, _| Err::<(), _>(Error::Numerical("observer rejected")),
        || false,
    ) {
        Attempt::Rejected {
            run,
            error: Error::Numerical("observer rejected"),
            reservation_charged: true,
        } => run,
        _ => panic!("failed admitted attempt must retain both reservations"),
    };
    assert_eq!(one.usage(), original_usage);
    assert_eq!(one.steps().len(), 1);
    assert_eq!(
        one.mortar_usage().retry_reserved_work,
        per * options.maximum_fsi_evaluations as u64
    );
    assert_eq!(
        one.retry_reservations().fsi_evaluations,
        options.maximum_fsi_evaluations
    );
    assert_eq!(one.fsi().velocity_m_s(), step.velocity_m_s());
    use coupled::checkpoint::{
        CheckpointLimits, HyperelasticMortarRestoreTemplate, RestorePolicy,
        restore_hyperelastic_mortar_checkpoint,
    };
    let checkpoint_limits = CheckpointLimits {
        maximum_bytes: 32 * 1024 * 1024,
        maximum_json_bytes: 16 * 1024 * 1024,
    };
    let policy = RestorePolicy {
        limits: checkpoint_limits,
        maximum_budget: run_budget,
        maximum_mortar_work,
        structural_tolerance: hemo_mechanics::dynamics::checkpoint::RestoreTolerance {
            absolute_force_n: 1e-8,
            relative_force: 1e-8,
        },
        geometry_limits: Default::default(),
    };
    let template = HyperelasticMortarRestoreTemplate {
        interface: &interface,
        mortar: mortar.fsi,
        fluid_reference_model: &model,
        body: &body,
        circulation: &circulation,
        options: &options,
        policy,
    };
    let checkpoint = one
        .to_hyperelastic_mortar_checkpoint_bytes(checkpoint_limits, || false)
        .unwrap();
    let restored = restore_hyperelastic_mortar_checkpoint(&checkpoint, template, || false).unwrap();
    assert_eq!(
        restored
            .to_hyperelastic_mortar_checkpoint_bytes(checkpoint_limits, || false)
            .unwrap(),
        checkpoint
    );
    assert_eq!(restored.usage(), one.usage());
    assert_eq!(restored.retry_reservations(), one.retry_reservations());
    assert_eq!(restored.mortar_usage(), one.mortar_usage());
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
        restore_hyperelastic_mortar_checkpoint(
            &checkpoint[..checkpoint.len() - 1],
            template,
            || false
        ),
        Err(Error::InvalidInput("FSI checkpoint checksum"))
    ));
    assert!(matches!(
        restore_hyperelastic_mortar_checkpoint(&checkpoint, template, || true),
        Err(Error::Cancelled)
    ));
    let mut corrupt = checkpoint.clone();
    corrupt[120] ^= 1;
    assert!(matches!(
        restore_hyperelastic_mortar_checkpoint(&corrupt, template, || false),
        Err(Error::InvalidInput("FSI checkpoint checksum"))
    ));
    let mut policy_too_small = policy;
    policy_too_small.maximum_mortar_work = maximum_mortar_work - 1;
    assert!(matches!(
        restore_hyperelastic_mortar_checkpoint(
            &checkpoint,
            HyperelasticMortarRestoreTemplate {
                policy: policy_too_small,
                ..template
            },
            || false
        ),
        Err(Error::InvalidInput("FSI checkpoint mortar budget"))
    ));
    let changed_interface = CoplanarMortar::build(
        &fluid,
        &solid,
        &ff,
        &sf,
        OverlapOptions {
            distance_tolerance_m: 1e-12,
            relative_area_tolerance: 1e-10,
            maximum_pair_checks: 1000,
        },
        MortarOptions {
            maximum_work: 1_000_001,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    assert!(matches!(
        restore_hyperelastic_mortar_checkpoint(
            &checkpoint,
            HyperelasticMortarRestoreTemplate {
                interface: &changed_interface,
                ..template
            },
            || false
        ),
        Err(Error::InvalidInput("FSI checkpoint interface"))
    ));
    use sha2::{Digest, Sha256};
    let mut forged = checkpoint.clone();
    let metadata_len = u64::from_le_bytes(forged[48..56].try_into().unwrap()) as usize;
    let mut metadata: serde_json::Value =
        serde_json::from_slice(&forged[104..104 + metadata_len]).unwrap();
    metadata["mortar_usage"]["retry_reserved_work"] = serde_json::json!(maximum_mortar_work + 1);
    let encoded = serde_json::to_vec(&metadata).unwrap();
    let mut rebuilt = forged[..104].to_vec();
    rebuilt[48..56].copy_from_slice(&(encoded.len() as u64).to_le_bytes());
    rebuilt.extend_from_slice(&encoded);
    rebuilt.extend_from_slice(&forged[104 + metadata_len..forged.len() - 32]);
    let digest = Sha256::digest(&rebuilt);
    rebuilt.extend_from_slice(&digest);
    assert!(matches!(
        restore_hyperelastic_mortar_checkpoint(&rebuilt, template, || false),
        Err(Error::InvalidInput("FSI checkpoint mortar budget"))
    ));
    forged[0] ^= 1;
    let n = forged.len();
    let digest = Sha256::digest(&forged[..n - 32]);
    forged[n - 32..].copy_from_slice(&digest);
    assert!(matches!(
        restore_hyperelastic_mortar_checkpoint(&forged, template, || false),
        Err(Error::InvalidInput("FSI checkpoint header"))
    ));
    let one = restored;
    let exhausted = MortarCirculationOptions {
        maximum_total_mortar_work: per - 1,
        ..mortar
    };
    let one = match coupled::attempt_continue_hyperelastic_mortar(
        one,
        &interface,
        inputs,
        &options,
        exhausted,
        budget,
        || false,
    ) {
        Attempt::Rejected {
            run,
            error: Error::ResourceLimit("FSI circulation mortar work"),
            reservation_charged: false,
        } => run,
        _ => panic!("invalid mortar budget must fail before admission"),
    };
    let advanced = match coupled::attempt_continue_hyperelastic_mortar(
        one,
        &interface,
        inputs,
        &options,
        mortar,
        budget,
        || false,
    ) {
        Attempt::Advanced { run, observations } => {
            assert_eq!(observations.len(), 1);
            run
        }
        _ => panic!("retry within remaining budget must advance"),
    };
    assert_eq!(
        advanced.mortar_usage().retry_reserved_work,
        per * options.maximum_fsi_evaluations as u64
    );
    assert_eq!(advanced.usage(), continued.usage());
    assert_eq!(
        advanced.fsi().velocity_m_s(),
        continued.fsi().velocity_m_s()
    );
}
