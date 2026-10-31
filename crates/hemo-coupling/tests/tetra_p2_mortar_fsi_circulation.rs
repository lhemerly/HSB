#![cfg(feature = "p2-fsi-circulation")]
mod common;
use hemo_core::Error;
use hemo_coupling::{
    surface_overlap::{CoplanarMortar, MortarOptions, OverlapOptions},
    tetra_multiscale::{Limits, Port},
    tetra_p2_fsi,
    tetra_p2_fsi_circulation::{
        self as coupled, Inputs, MortarCirculationOptions, MortarOld, Options,
    },
};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{
    Material,
    dynamics::{DynamicBody, FixedDof},
};
use hemo_solver_1d::network::AdvanceBudget;
use hemo_solver_3d::tetra_p2::{Mode, Model, Options as FluidOptions};
use sha2::{Digest, Sha256};

fn rewrite_checkpoint_metadata(bytes: &[u8], edit: impl FnOnce(&mut serde_json::Value)) -> Vec<u8> {
    let old_len = u64::from_le_bytes(bytes[48..56].try_into().unwrap()) as usize;
    let mut metadata: serde_json::Value =
        serde_json::from_slice(&bytes[104..104 + old_len]).unwrap();
    edit(&mut metadata);
    let encoded = serde_json::to_vec(&metadata).unwrap();
    let mut out = bytes[..104].to_vec();
    out[48..56].copy_from_slice(&(encoded.len() as u64).to_le_bytes());
    out.extend_from_slice(&encoded);
    out.extend_from_slice(&bytes[104 + old_len..bytes.len() - 32]);
    let digest = Sha256::digest(&out);
    out.extend_from_slice(&digest);
    out
}

fn rehash_checkpoint(mut bytes: Vec<u8>) -> Vec<u8> {
    let payload = bytes.len() - 32;
    let digest = Sha256::digest(&bytes[..payload]);
    bytes[payload..].copy_from_slice(&digest);
    bytes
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
fn crossing_mortar_circulation_pressure_probes_and_restart_are_transactional() {
    let fluid = scaled(&grid(3, 0., 1.), 0.001);
    let solid = scaled(&grid(2, -1., 1.), 0.001);
    let ff = patch(&fluid);
    let sf = patch(&solid);
    assert_eq!((ff.len(), sf.len()), (18, 8));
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
    let pressure = vec![0.; selected.len()];
    let old = MortarOld {
        interface: &interface,
        fluid: &old_fluid,
        solid: &old_solid,
        circulation: &circulation,
        face_pressure_pa: &pressure,
    };
    let boundary = vec![[0.; 3]; fluid.vertices_m().len()];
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
    let per = tetra_p2_fsi::mortar_work_bound(&interface, options.fsi.maximum_iterations).unwrap();
    let total = coupled::mortar_work_bound(
        &interface,
        options.fsi.maximum_iterations,
        options.maximum_fsi_evaluations,
    )
    .unwrap();
    assert_eq!(per, 179_000_000);
    assert_eq!(total, 2_864_000_000);
    let limits = MortarCirculationOptions {
        fsi: tetra_p2_fsi::MortarFsiOptions {
            maximum_gap_m: 1e-10,
            minimum_opposition_cos: 0.99,
            absolute_interface_power_tolerance_w: 1e-14,
            relative_interface_power_tolerance: 1e-9,
            maximum_total_mortar_work: per,
        },
        maximum_total_mortar_work: total,
    };
    let budget = AdvanceBudget {
        maximum_steps: 10000,
        maximum_attempts: 20000,
    };
    let before = circulation.volumes_m3().to_vec();
    assert!(matches!(
        coupled::trial_mortar(
            old,
            inputs,
            &options,
            MortarCirculationOptions {
                maximum_total_mortar_work: total - 1,
                ..limits
            },
            budget,
            || false
        ),
        Err(Error::ResourceLimit("FSI circulation mortar work"))
    ));
    assert!(matches!(
        coupled::trial_mortar(
            old,
            inputs,
            &options,
            MortarCirculationOptions {
                fsi: tetra_p2_fsi::MortarFsiOptions {
                    maximum_total_mortar_work: per - 1,
                    ..limits.fsi
                },
                ..limits
            },
            budget,
            || false
        ),
        Err(Error::ResourceLimit("FSI circulation mortar work"))
    ));
    assert!(matches!(
        coupled::trial_mortar(old, inputs, &options, limits, budget, || true),
        Err(Error::Cancelled)
    ));
    let wrong_pressure = vec![1.; selected.len()];
    assert!(matches!(
        coupled::trial_mortar(
            MortarOld {
                face_pressure_pa: &wrong_pressure,
                ..old
            },
            inputs,
            &options,
            limits,
            budget,
            || false
        ),
        Err(Error::InvalidInput(
            "FSI circulation prior pressure mismatch"
        ))
    ));
    let trial = coupled::trial_mortar(old, inputs, &options, limits, budget, || false).unwrap();
    assert!(trial.fsi_evaluations > 1);
    assert_eq!(trial.fsi_evaluations, trial.network_evaluations);
    assert!(trial.maximum_pressure_residual_pa <= options.coupling.pressure_tolerance_pa);
    assert!(trial.total_volume_change_m3.abs() <= options.coupling.volume_tolerance_m3);
    assert!(trial.circuit_source_residual_m3.abs() <= options.coupling.volume_tolerance_m3);
    assert!(
        trial
            .fsi()
            .solid()
            .displacement_m()
            .iter()
            .flatten()
            .any(|x| x.abs() > 1e-16)
    );
    assert_eq!(circulation.volumes_m3(), before);
    assert_eq!(old_solid.time_s(), 0.);
    for (i, group) in groups.iter().enumerate() {
        let sum: f64 = group
            .iter()
            .map(|&f| trial.fsi().boundary_exchange()[f].relative_volume_m3)
            .sum();
        assert!((sum - trial.port_relative_volumes_m3[i]).abs() < 1e-23);
        assert!(
            (0.5 * (trial.port_source_start_m3_s[i] + trial.port_source_end_m3_s[i]) * inputs.dt_s
                - sum)
                .abs()
                < 1e-25
        );
        let mut change = 0.;
        for &face in group {
            let row = trial.fsi().boundary_exchange()[face];
            let mesh_flux = |mesh: &TetrahedralMesh, velocity: &[[f64; 3]]| {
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
                - mesh_flux(
                    trial.fsi().endpoint_mesh(),
                    trial.fsi().endpoint_mesh_velocity_m_s(),
                )
                - row.initial_fluid_flux_m3_s
                + mesh_flux(&fluid, trial.fsi().initial_mesh_velocity_m_s());
        }
        assert!(
            (trial.port_source_end_m3_s[i] - trial.port_source_start_m3_s[i] - change).abs()
                < 1e-22
        );
    }
    let face_pressure: Vec<_> = selected
        .iter()
        .map(|&face| {
            let index = usize::from(groups[1].contains(&face));
            trial.port_pressures_pa[index]
        })
        .collect();
    let replay = tetra_p2_fsi::trial_mortar(
        &interface,
        &old_fluid,
        &old_solid,
        inputs.dt_s,
        tetra_p2_fsi::Inputs {
            fluid_mode: inputs.fluid_mode,
            other_fluid_increment_m: &boundary,
            fluid_body_force_n_m3: &zero,
            port_pressure_pa: &face_pressure,
            old_port_pressure_pa: Some(&pressure),
            port_traction_offsets: None,
            old_external_solid_force_n: &solid_zero,
            new_external_solid_force_n: &solid_zero,
        },
        tetra_p2_fsi::MortarTrialOptions {
            fsi: options.fsi,
            mortar: limits.fsi,
        },
        || false,
    )
    .unwrap();
    for (a, b) in replay
        .velocity_m_s()
        .iter()
        .flatten()
        .zip(trial.fsi().velocity_m_s().iter().flatten())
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
    for (a, b) in independent
        .state()
        .iter()
        .zip(trial.circulation().volumes_m3())
    {
        assert!((a - b).abs() < 1e-16);
    }
    for (a, b) in network.segments()[0]
        .vessel()
        .cells()
        .zip(trial.circulation().network().segments()[0].vessel().cells())
    {
        assert!((a.area.value - b.area.value).abs() < 1e-16);
        assert!((a.flow.value - b.flow.value).abs() < 1e-16);
    }
    let next_model = trial.fsi().endpoint_model(|| false).unwrap();
    let next_fluid = trial.fsi().bind_fluid(&next_model).unwrap();
    let next_old = MortarOld {
        interface: &interface,
        fluid: &next_fluid,
        solid: trial.fsi().solid(),
        circulation: trial.circulation(),
        face_pressure_pa: trial.fsi().endpoint_port_pressure_pa(),
    };
    let next = coupled::trial_mortar(next_old, inputs, &options, limits, budget, || false).unwrap();
    assert!((next.fsi().solid().time_s() - 2. * inputs.dt_s).abs() < 1e-15);
    assert!(next.total_volume_change_m3.abs() <= options.coupling.volume_tolerance_m3);
    let solid_layout = body.checkpoint_layout(|| false).unwrap();
    let solid_bytes = trial.fsi().solid().checkpoint_state(|| false).unwrap();
    let restored_solid = body
        .checkpoint_restore(
            &solid_layout,
            &solid_bytes,
            hemo_mechanics::dynamics::checkpoint::RestoreTolerance {
                absolute_force_n: 1e-9,
                relative_force: 1e-9,
            },
            || false,
        )
        .unwrap();
    let circuit_layout = circulation.checkpoint_layout(|| false).unwrap();
    let circuit_bytes = trial.circulation().checkpoint_state(|| false).unwrap();
    let restored_circuit = circulation
        .checkpoint_restore(&circuit_layout, &circuit_bytes, || false)
        .unwrap();
    let fluid_layout = next_model.checkpoint_layout(|| false).unwrap();
    let fluid_bytes = next_fluid.checkpoint_state(|| false).unwrap();
    let restored_mesh = hemo_solver_3d::tetra_p2::checkpoint::mesh_from_checkpoint_layout(
        &fluid_layout,
        Default::default(),
        || false,
    )
    .unwrap();
    let restored_model = Model::new(
        &restored_mesh,
        next_model.gauge_vertex(),
        next_model.options(),
        || false,
    )
    .unwrap()
    .with_traction_faces(next_model.traction_faces(), || false)
    .unwrap()
    .with_kinetic_pressure_faces(next_model.kinetic_pressure_faces(), || false)
    .unwrap();
    let restored_fluid = restored_model
        .checkpoint_restore(&fluid_layout, &fluid_bytes, || false)
        .unwrap();
    let restored_old = MortarOld {
        interface: &interface,
        fluid: &restored_fluid,
        solid: &restored_solid,
        circulation: &restored_circuit,
        face_pressure_pa: trial.fsi().endpoint_port_pressure_pa(),
    };
    let restored_next =
        coupled::trial_mortar(restored_old, inputs, &options, limits, budget, || false).unwrap();
    assert_eq!(
        restored_next.fsi().velocity_m_s(),
        next.fsi().velocity_m_s()
    );
    assert_eq!(restored_next.fsi().pressure_pa(), next.fsi().pressure_pa());
    assert_eq!(
        restored_next.fsi().solid().displacement_m(),
        next.fsi().solid().displacement_m()
    );
    assert_eq!(
        restored_next.fsi().solid().acceleration_m_s2(),
        next.fsi().solid().acceleration_m_s2()
    );
    assert_eq!(
        restored_next
            .circulation()
            .checkpoint_state(|| false)
            .unwrap(),
        next.circulation().checkpoint_state(|| false).unwrap()
    );

    let run_budget = coupled::RunBudget {
        maximum_steps: 4,
        maximum_fsi_evaluations: 64,
        maximum_network_evaluations: 64,
        maximum_network_steps: 50_000,
        maximum_network_attempts: 100_000,
        maximum_sparse_work: 64 * options.fsi.maximum_sparse_work,
        maximum_structural_cell_applications: 64 * options.fsi.maximum_structural_cell_applications,
        maximum_harmonic_cell_applications: 64 * options.fsi.maximum_harmonic_cell_applications,
        maximum_jacobian_subintervals: 64 * options.fsi.maximum_total_jacobian_subintervals,
        maximum_cumulative_volume_error_m3: 1e-18,
    };
    assert!(matches!(
        coupled::run_mortar(
            old,
            &[inputs],
            &options,
            limits,
            budget,
            run_budget,
            3 * per,
            || false
        ),
        Err(Error::ResourceLimit("FSI circulation evaluations"))
    ));
    assert_eq!(circulation.volumes_m3(), before);
    let two_step = coupled::run_mortar(
        old,
        &[inputs, inputs],
        &options,
        limits,
        budget,
        run_budget,
        8 * per,
        || false,
    )
    .unwrap();
    assert_eq!(two_step.steps().len(), 2);
    assert_eq!(two_step.fsi().velocity_m_s(), next.fsi().velocity_m_s());
    assert_eq!(
        two_step.circulation().volumes_m3(),
        next.circulation().volumes_m3()
    );
    assert_eq!(two_step.mortar_usage().unwrap().admitted_work, 8 * per);
    let max_mortar_work = 24 * per;
    let success_base = coupled::run_mortar(
        old,
        &[inputs],
        &options,
        limits,
        budget,
        run_budget,
        max_mortar_work,
        || false,
    )
    .unwrap();
    let success = match coupled::attempt_continue_mortar(
        success_base,
        &interface,
        inputs,
        &options,
        limits,
        budget,
        || false,
    ) {
        coupled::ContinuationAttempt::Advanced { run, observations } => {
            assert_eq!(observations, vec![()]);
            run
        }
        _ => panic!("valid continuation attempt must advance"),
    };
    assert_eq!(success.fsi().velocity_m_s(), next.fsi().velocity_m_s());
    assert_eq!(success.mortar_usage().unwrap().admitted_work, 8 * per);
    assert_eq!(success.mortar_usage().unwrap().retry_reserved_work, 0);
    assert_eq!(success.retry_reservations().fsi_evaluations, 0);
    let (run, observations) = coupled::run_mortar_observed(
        old,
        &[inputs],
        &options,
        limits,
        budget,
        run_budget,
        max_mortar_work,
        |_, _, record| Ok(record.time_s),
        || false,
    )
    .unwrap();
    assert_eq!(observations, vec![inputs.dt_s]);
    assert_eq!(run.steps().len(), 1);
    assert_eq!(run.usage().fsi_evaluations, trial.fsi_evaluations);
    assert_eq!(
        run.mortar_usage().unwrap().admitted_work,
        per * trial.fsi_evaluations as u64
    );
    assert_eq!(run.mortar_usage().unwrap().retry_reserved_work, 0);
    assert_eq!(run.fsi().velocity_m_s(), trial.fsi().velocity_m_s());
    assert_eq!(
        run.circulation().volumes_m3(),
        trial.circulation().volumes_m3()
    );
    use coupled::checkpoint::{
        CheckpointInterface, CheckpointLimits, RestorePolicy, RestoreTemplate, restore_checkpoint,
    };
    let checkpoint_limits = CheckpointLimits {
        maximum_bytes: 32 * 1024 * 1024,
        maximum_json_bytes: 16 * 1024 * 1024,
    };
    let policy = RestorePolicy {
        limits: checkpoint_limits,
        maximum_budget: run_budget,
        maximum_mortar_work: max_mortar_work,
        structural_tolerance: hemo_mechanics::dynamics::checkpoint::RestoreTolerance {
            absolute_force_n: 1e-9,
            relative_force: 1e-9,
        },
        geometry_limits: Default::default(),
    };
    let template = || RestoreTemplate {
        interface: CheckpointInterface::Mortar(&interface, limits.fsi),
        fluid_reference_model: &model,
        body: &body,
        circulation: &circulation,
        options: &options,
        policy,
    };
    let checkpoint = run
        .to_checkpoint_bytes(checkpoint_limits, || false)
        .unwrap();
    let restored_run = restore_checkpoint(&checkpoint, template(), || false).unwrap();
    assert_eq!(
        restored_run
            .to_checkpoint_bytes(checkpoint_limits, || false)
            .unwrap(),
        checkpoint
    );
    assert_eq!(restored_run.usage(), run.usage());
    assert_eq!(restored_run.retry_reservations(), run.retry_reservations());
    assert_eq!(restored_run.mortar_usage(), run.mortar_usage());
    assert_eq!(restored_run.steps().len(), run.steps().len());
    assert_eq!(restored_run.fsi().velocity_m_s(), run.fsi().velocity_m_s());
    assert_eq!(
        restored_run.fsi().solid().acceleration_m_s2(),
        run.fsi().solid().acceleration_m_s2()
    );
    assert_eq!(
        restored_run.circulation().volumes_m3(),
        run.circulation().volumes_m3()
    );
    let restored_continued = coupled::continue_mortar_run(
        &restored_run,
        &interface,
        &[inputs],
        &options,
        limits,
        budget,
        || false,
    )
    .unwrap();
    assert_eq!(
        restored_continued.fsi().velocity_m_s(),
        next.fsi().velocity_m_s()
    );
    assert_eq!(
        restored_continued.circulation().volumes_m3(),
        next.circulation().volumes_m3()
    );
    let mut damaged = checkpoint.clone();
    damaged[110] ^= 1;
    assert!(matches!(
        restore_checkpoint(&damaged, template(), || false),
        Err(Error::InvalidInput("FSI checkpoint checksum"))
    ));
    assert!(matches!(
        restore_checkpoint(&checkpoint[..checkpoint.len() - 1], template(), || false),
        Err(Error::InvalidInput("FSI checkpoint checksum"))
    ));
    assert!(matches!(
        restore_checkpoint(&checkpoint, template(), || true),
        Err(Error::Cancelled)
    ));
    let polls = std::cell::Cell::new(0usize);
    assert!(matches!(
        run.to_checkpoint_bytes(checkpoint_limits, || {
            polls.set(polls.get() + 1);
            polls.get() > 20
        }),
        Err(Error::Cancelled)
    ));
    let mut future_version = checkpoint.clone();
    future_version[8..12].copy_from_slice(&2u32.to_le_bytes());
    assert!(matches!(
        restore_checkpoint(&rehash_checkpoint(future_version), template(), || false),
        Err(Error::Unsupported("FSI checkpoint version"))
    ));
    let mut overflow_length = checkpoint.clone();
    overflow_length[48..56].copy_from_slice(&u64::MAX.to_le_bytes());
    assert!(restore_checkpoint(&rehash_checkpoint(overflow_length), template(), || false).is_err());
    assert!(matches!(
        run.to_checkpoint_bytes(
            CheckpointLimits {
                maximum_bytes: 136,
                ..checkpoint_limits
            },
            || false
        ),
        Err(Error::ResourceLimit("FSI checkpoint size"))
    ));
    assert!(matches!(
        restore_checkpoint(
            &checkpoint,
            RestoreTemplate {
                policy: RestorePolicy {
                    maximum_mortar_work: max_mortar_work - 1,
                    ..policy
                },
                ..template()
            },
            || false
        ),
        Err(Error::InvalidInput("FSI checkpoint mortar budget"))
    ));
    let invalid_counters = rewrite_checkpoint_metadata(&checkpoint, |m| {
        m["usage"]["fsi_evaluations"] = 0.into();
    });
    assert!(matches!(
        restore_checkpoint(&invalid_counters, template(), || false),
        Err(Error::InvalidInput("FSI checkpoint counters"))
    ));
    let invalid_trace = rewrite_checkpoint_metadata(&checkpoint, |m| {
        m["steps"][0]["network"]["accepted_step_durations_seconds"][0] = 0.into();
    });
    assert!(matches!(
        restore_checkpoint(&invalid_trace, template(), || false),
        Err(Error::InvalidInput("FSI checkpoint step history"))
    ));
    assert!(matches!(
        run.to_checkpoint_bytes(
            CheckpointLimits {
                maximum_json_bytes: 1,
                ..checkpoint_limits
            },
            || false
        ),
        Err(Error::ResourceLimit("FSI checkpoint JSON size"))
    ));
    let wrong_model = Model::new(
        &fluid,
        0,
        FluidOptions {
            density_kg_m3: 1061.,
            ..model.options()
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(&selected, || false)
    .unwrap();
    assert!(matches!(
        restore_checkpoint(
            &checkpoint,
            RestoreTemplate {
                fluid_reference_model: &wrong_model,
                ..template()
            },
            || false
        ),
        Err(Error::InvalidInput("P2 checkpoint layout"))
    ));
    let wrong_body = DynamicBody::new(
        &solid,
        Material {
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
        restore_checkpoint(
            &checkpoint,
            RestoreTemplate {
                body: &wrong_body,
                ..template()
            },
            || false
        ),
        Err(Error::InvalidInput("dynamic checkpoint layout"))
    ));
    // A plain digest does not authenticate budgets: a rehashed edit within
    // the caller's policy can still be accepted.
    let forged_budget = rewrite_checkpoint_metadata(&checkpoint, |m| {
        m["budget"]["maximum_steps"] = 3.into();
    });
    assert_eq!(
        restore_checkpoint(&forged_budget, template(), || false)
            .unwrap()
            .budget()
            .maximum_steps,
        3
    );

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
        coupled::continue_mortar_run(
            &run,
            &changed_interface,
            &[inputs],
            &options,
            limits,
            budget,
            || false
        ),
        Err(Error::InvalidInput(
            "FSI circulation continuation definition"
        ))
    ));
    assert!(matches!(
        restore_checkpoint(
            &checkpoint,
            RestoreTemplate {
                interface: CheckpointInterface::Mortar(&changed_interface, limits.fsi),
                ..template()
            },
            || false
        ),
        Err(Error::InvalidInput("FSI checkpoint interface"))
    ));
    let equivalent_interface = CoplanarMortar::build(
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
    let copied_solid = scaled(&solid, 1.);
    let foreign_interface = CoplanarMortar::build(
        &fluid,
        &copied_solid,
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
    assert!(matches!(
        coupled::continue_mortar_run(
            &run,
            &foreign_interface,
            &[inputs],
            &options,
            limits,
            budget,
            || false
        ),
        Err(Error::InvalidInput(
            "FSI circulation continuation definition"
        ))
    ));
    let old_displacement = run.fsi().solid().displacement_m().to_vec();
    let old_volumes = run.circulation().volumes_m3().to_vec();
    let mut calls = 0;
    let failed = coupled::attempt_continue_mortar_observed(
        run,
        &equivalent_interface,
        inputs,
        &options,
        limits,
        budget,
        |_, _, _| {
            calls += 1;
            Err::<(), _>(Error::InvalidInput("synthetic observer"))
        },
        || false,
    );
    let run = match failed {
        coupled::ContinuationAttempt::Rejected {
            run,
            error: Error::InvalidInput("synthetic observer"),
            reservation_charged: true,
        } => run,
        _ => panic!("observer failure must return the reserved old run"),
    };
    assert_eq!(calls, 1);
    assert_eq!(run.fsi().solid().displacement_m(), old_displacement);
    assert_eq!(run.circulation().volumes_m3(), old_volumes);
    assert_eq!(run.mortar_usage().unwrap().retry_reserved_work, total);
    assert_eq!(
        run.retry_reservations().fsi_evaluations,
        options.maximum_fsi_evaluations
    );
    let reserved_checkpoint = run
        .to_checkpoint_bytes(checkpoint_limits, || false)
        .unwrap();
    let reserved_restored = restore_checkpoint(&reserved_checkpoint, template(), || false).unwrap();
    assert_eq!(
        reserved_restored.retry_reservations(),
        run.retry_reservations()
    );
    assert_eq!(reserved_restored.mortar_usage(), run.mortar_usage());
    let continued = coupled::continue_mortar_run(
        &reserved_restored,
        &equivalent_interface,
        &[inputs],
        &options,
        limits,
        budget,
        || false,
    )
    .unwrap();
    assert_eq!(continued.steps().len(), 2);
    assert_eq!(continued.fsi().velocity_m_s(), next.fsi().velocity_m_s());
    assert_eq!(
        continued.circulation().volumes_m3(),
        next.circulation().volumes_m3()
    );
    let ledger = continued.mortar_usage().unwrap();
    assert_eq!(
        ledger.admitted_work,
        per * (trial.fsi_evaluations + next.fsi_evaluations) as u64
    );
    assert_eq!(ledger.retry_reserved_work, total);
    assert_eq!(
        ledger.admitted_work + ledger.retry_reserved_work,
        ledger.maximum_work
    );
    assert!(matches!(
        coupled::attempt_continue_mortar(
            continued,
            &equivalent_interface,
            inputs,
            &options,
            limits,
            budget,
            || false
        ),
        coupled::ContinuationAttempt::Rejected {
            error: Error::ResourceLimit("FSI circulation run mortar work"),
            reservation_charged: false,
            ..
        }
    ));
    eprintln!(
        "probes={} next_probes={} residual_pa={:.17e} volume_error_m3={:.17e}",
        trial.fsi_evaluations,
        next.fsi_evaluations,
        trial.maximum_pressure_residual_pa,
        trial.total_volume_change_m3
    );
}
