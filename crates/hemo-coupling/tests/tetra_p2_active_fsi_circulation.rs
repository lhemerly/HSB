#![cfg(feature = "p2-fsi-circulation")]
mod common;
use hemo_core::Error;
#[cfg(feature = "p2-fsi-electrical-circulation")]
use hemo_coupling::tetra_p2_electrical_circulation::{
    self as electro_coupled, ElectricalInputs, ElectricalOptions,
};
use hemo_coupling::{
    surface_motion::{FaceMapping, SurfaceMotion},
    tetra_multiscale::{Limits, Port},
    tetra_p2_fsi,
    tetra_p2_fsi_circulation::{self as coupled, ActiveHyperelasticOld, Inputs, Options},
};
use hemo_electrophysiology::{Conductivity, Model as ElectricalModel};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{
    dynamics::FixedDof,
    hyperelastic::{Material, active, dynamics::DynamicBody},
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
fn active_fsi_circulation_matches_pressures_and_continues_transactionally() {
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
    let zeros = vec![[0.; 3]; solid.vertices_m().len()];
    let fibers = vec![[0., 0., 1.]; solid.cells().len()];
    let inactive = vec![0.; solid.cells().len()];
    // Synthetic one-way excitation-to-tension bridge: the electrical and FSI
    // endpoint clocks both reach 0.0001 s. No electromechanical feedback is
    // implied by this test.
    let electrical = ElectricalModel::new(
        &solid,
        &vec![
            Conductivity {
                fiber: [0., 0., 1.],
                longitudinal_m2_s: 1e-12,
                transverse_m2_s: 1e-12
            };
            solid.cells().len()
        ],
        None,
        Default::default(),
        || false,
    )
    .unwrap();
    let initial_electrical = electrical
        .initial_state(
            &vec![0.; solid.vertices_m().len()],
            &vec![0.; solid.vertices_m().len()],
            0.5,
        )
        .unwrap();
    let stimulated = electrical
        .step(
            &initial_electrical,
            0.0001,
            &vec![10_000.; solid.vertices_m().len()],
            || false,
        )
        .unwrap();
    let tension = electrical.cell_tension_pa(&stimulated, 0.0002, 2.).unwrap();
    assert!((stimulated.time_s() - 0.0001).abs() < 1e-15);
    assert!(tension.iter().all(|t| (t - 1.).abs() < 1e-12));
    let old_solid = body
        .initial_active_state(
            &zeros,
            &zeros,
            &zeros,
            active::Field {
                reference_fibers: &fibers,
                tension_pa: &inactive,
            },
            || false,
        )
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
    let zero_fluid = vec![[0.; 3]; model.nodes_m().len()];
    let old_fluid = model
        .initialize_with_momentum_residual(
            &zero_fluid,
            &vec![0.; fluid.vertices_m().len()],
            &zero_fluid,
            0.,
        )
        .unwrap();
    let circulation = common::passive([0., 0.], 0.0001, false);
    let initial_volume = circulation.total_volume().value;
    let face_pressure = vec![0.; selected.len()];
    let fluid_delta = vec![[0.; 3]; fluid.vertices_m().len()];
    let inputs = Inputs {
        dt_s: 0.0001,
        fluid_mode: Mode::Stokes,
        other_fluid_increment_m: &fluid_delta,
        fluid_body_force_n_m3: &zero_fluid,
        port_traction_offsets: None,
        old_external_solid_force_n: &zeros,
        new_external_solid_force_n: &zeros,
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
    let old = ActiveHyperelasticOld {
        interface: &interface,
        fluid: &old_fluid,
        solid: &old_solid,
        circulation: &circulation,
        face_pressure_pa: &face_pressure,
    };
    assert!(matches!(
        coupled::trial_active_hyperelastic(old, inputs, &tension, &options, budget, || true),
        Err(Error::Cancelled)
    ));
    assert!(matches!(
        coupled::trial_active_hyperelastic(old, inputs, &tension[..1], &options, budget, || false),
        Err(Error::InvalidInput(_))
    ));
    let mut bad_work = options.clone();
    bad_work.maximum_total_sparse_work = 1;
    assert!(matches!(
        coupled::trial_active_hyperelastic(old, inputs, &tension, &bad_work, budget, || false),
        Err(Error::ResourceLimit(_))
    ));
    let mut wrong_pressure = face_pressure.clone();
    wrong_pressure[0] = 1.;
    assert!(matches!(
        coupled::trial_active_hyperelastic(
            ActiveHyperelasticOld {
                face_pressure_pa: &wrong_pressure,
                ..old
            },
            inputs,
            &tension,
            &options,
            budget,
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    assert_eq!(old_solid.time_s(), 0.);
    assert_eq!(circulation.total_volume().value, initial_volume);
    let control =
        coupled::trial_active_hyperelastic(old, inputs, &inactive, &options, budget, || false)
            .unwrap();
    let trial =
        coupled::trial_active_hyperelastic(old, inputs, &tension, &options, budget, || false)
            .unwrap();
    #[cfg(feature = "p2-fsi-electrical-circulation")]
    {
        let electrical_options = ElectricalOptions {
            substeps: 2,
            maximum_cell_applications: solid.cells().len() * 4,
            pulse_duration_s: 0.0002,
            peak_tension_pa: 2.,
        };
        let applied = vec![10_000.; solid.vertices_m().len()];
        let duplicate_solid = scaled(&unit_solid, 0.001);
        let duplicate_electrical = ElectricalModel::new(
            &duplicate_solid,
            &vec![
                Conductivity {
                    fiber: [0., 0., 1.],
                    longitudinal_m2_s: 1e-12,
                    transverse_m2_s: 1e-12
                };
                duplicate_solid.cells().len()
            ],
            None,
            Default::default(),
            || false,
        )
        .unwrap();
        let duplicate_state = duplicate_electrical
            .initial_state(
                &vec![0.; duplicate_solid.vertices_m().len()],
                &vec![0.; duplicate_solid.vertices_m().len()],
                0.5,
            )
            .unwrap();
        assert!(matches!(
            electro_coupled::trial(
                ElectricalInputs {
                    model: &duplicate_electrical,
                    old: &duplicate_state,
                    applied_per_s: &applied,
                    options: electrical_options,
                },
                old,
                inputs,
                &options,
                budget,
                || false
            ),
            Err(Error::InvalidInput(_))
        ));
        assert!(matches!(
            electro_coupled::trial(
                ElectricalInputs {
                    model: &electrical,
                    old: &stimulated,
                    applied_per_s: &applied,
                    options: electrical_options,
                },
                old,
                inputs,
                &options,
                budget,
                || false
            ),
            Err(Error::InvalidInput(_))
        ));
        assert!(matches!(
            electro_coupled::trial(
                ElectricalInputs {
                    model: &electrical,
                    old: &initial_electrical,
                    applied_per_s: &applied,
                    options: ElectricalOptions {
                        maximum_cell_applications: 1,
                        ..electrical_options
                    },
                },
                old,
                inputs,
                &options,
                budget,
                || false
            ),
            Err(Error::ResourceLimit(_))
        ));
        assert!(matches!(
            electro_coupled::trial(
                ElectricalInputs {
                    model: &electrical,
                    old: &initial_electrical,
                    applied_per_s: &applied,
                    options: electrical_options,
                },
                old,
                inputs,
                &options,
                budget,
                || true
            ),
            Err(Error::Cancelled)
        ));
        assert!(matches!(
            electro_coupled::trial(
                ElectricalInputs {
                    model: &electrical,
                    old: &initial_electrical,
                    applied_per_s: &applied,
                    options: electrical_options,
                },
                old,
                inputs,
                &bad_work,
                budget,
                || false
            ),
            Err(Error::ResourceLimit(_))
        ));
        assert_eq!(initial_electrical.time_s(), 0.);
        assert!(initial_electrical.voltage().iter().all(|x| *x == 0.));
        assert_eq!(old_solid.time_s(), 0.);
        assert_eq!(circulation.total_volume().value, initial_volume);

        let candidate = electro_coupled::trial(
            ElectricalInputs {
                model: &electrical,
                old: &initial_electrical,
                applied_per_s: &applied,
                options: electrical_options,
            },
            old,
            inputs,
            &options,
            budget,
            || false,
        )
        .unwrap();
        assert!((candidate.electrical().time_s() - 0.0001).abs() < 1e-15);
        assert!(
            candidate
                .electrical()
                .voltage()
                .iter()
                .zip(stimulated.voltage())
                .all(|(a, b)| (a - b).abs() < 1e-12)
        );
        assert!(
            candidate
                .coupled()
                .fsi()
                .solid()
                .displacement_m()
                .iter()
                .flatten()
                .zip(trial.fsi().solid().displacement_m().iter().flatten())
                .all(|(a, b)| (a - b).abs() < 1e-18)
        );
        let pressures = candidate.coupled().port_pressures_pa.clone();
        let (electrical1, step1, circuit1) = candidate.commit();
        let endpoint = step1.endpoint_model(|| false).unwrap();
        let fluid1 = step1.bind_fluid(&endpoint).unwrap();
        let next_face_pressure: Vec<_> = groups
            .iter()
            .enumerate()
            .flat_map(|(i, g)| std::iter::repeat_n(pressures[i], g.len()))
            .collect();
        let old1 = ActiveHyperelasticOld {
            interface: &interface,
            fluid: &fluid1,
            solid: step1.solid(),
            circulation: &circuit1,
            face_pressure_pa: &next_face_pressure,
        };
        assert!(matches!(
            electro_coupled::trial(
                ElectricalInputs {
                    model: &electrical,
                    old: &electrical1,
                    applied_per_s: &applied,
                    options: ElectricalOptions {
                        peak_tension_pa: 0.,
                        ..electrical_options
                    },
                },
                old1,
                inputs,
                &options,
                budget,
                || false
            ),
            Err(Error::InvalidInput(_))
        ));
        let second = electro_coupled::trial(
            ElectricalInputs {
                model: &electrical,
                old: &electrical1,
                applied_per_s: &vec![0.; solid.vertices_m().len()],
                options: electrical_options,
            },
            old1,
            inputs,
            &options,
            budget,
            || false,
        )
        .unwrap();
        assert!((second.electrical().time_s() - 0.0002).abs() < 1e-15);
        assert!((second.coupled().fsi().solid().time_s() - 0.0002).abs() < 1e-15);
        assert!(
            second.coupled().maximum_pressure_residual_pa <= options.coupling.pressure_tolerance_pa
        );
        assert!(
            second.coupled().total_volume_change_m3.abs() <= options.coupling.volume_tolerance_m3
        );
    }
    let activation_effect = trial
        .fsi()
        .solid()
        .displacement_m()
        .iter()
        .flatten()
        .zip(control.fsi().solid().displacement_m().iter().flatten())
        .fold(0_f64, |m, (a, b)| m.max((a - b).abs()));
    assert!(
        activation_effect > 1e-15,
        "activation effect {activation_effect}"
    );
    assert!(trial.maximum_pressure_residual_pa <= options.coupling.pressure_tolerance_pa);
    assert!(trial.circuit_source_residual_m3.abs() <= options.coupling.volume_tolerance_m3);
    assert!(trial.total_volume_change_m3.abs() <= options.coupling.volume_tolerance_m3);
    assert!(
        trial
            .fsi()
            .solid()
            .displacement_m()
            .iter()
            .flatten()
            .any(|v| v.abs() > 1e-15)
    );
    assert!(
        trial
            .fsi()
            .diagnostics()
            .energy
            .active_solid_work_j
            .unwrap()
            .is_finite()
    );
    assert!(trial.fsi_evaluations <= options.maximum_fsi_evaluations);
    let solid_snapshot = |state: &hemo_mechanics::hyperelastic::dynamics::active::State<'_, '_>,
                          work: Option<f64>| {
        serde_json::json!({"time_s":state.time_s(),"displacement_m":state.displacement_m(),
            "velocity_m_s":state.velocity_m_s(),"acceleration_m_s2":state.acceleration_m_s2(),
            "force_n":state.force_n(),"active_force_n":state.active_force_n(),"tension_pa":state.tension_pa(),
            "kinetic_energy_j":state.kinetic_energy_j(),"passive_strain_energy_j":state.passive_strain_energy_j(),"active_work_j":work})
    };
    let circulation_snapshot = |trial: &coupled::ActiveHyperelasticTrial<'_, '_>| {
        serde_json::json!({"fluid_volume_m3":trial.fsi().endpoint_mesh().cell_geometry().iter().map(|g|g.volume_m3()).sum::<f64>(),
            "circuit_volume_m3":trial.circulation().total_volume().value,
            "compartment_volumes_m3":trial.circulation().volumes_m3(),
            "compartment_pressures_pa":trial.circulation().pressures().unwrap().iter().map(|p|p.value).collect::<Vec<_>>(),
            "port_pressures_pa":trial.port_pressures_pa,"port_relative_volumes_m3":trial.port_relative_volumes_m3,
            "source_start_m3_s":trial.port_source_start_m3_s,"source_end_m3_s":trial.port_source_end_m3_s,
            "circuit_source_residual_m3":trial.circuit_source_residual_m3,"total_volume_change_m3":trial.total_volume_change_m3,
            "maximum_pressure_residual_pa":trial.maximum_pressure_residual_pa,"fsi_evaluations":trial.fsi_evaluations})
    };
    let state1 = solid_snapshot(
        trial.fsi().solid(),
        trial.fsi().diagnostics().energy.active_solid_work_j,
    );
    let circuit1 = circulation_snapshot(&trial);
    let port_pressures = trial.port_pressures_pa.clone();
    let (step, circulation1) = trial.commit();
    let endpoint_model = step.endpoint_model(|| false).unwrap();
    let fluid1 = step.bind_fluid(&endpoint_model).unwrap();
    let next_face_pressure: Vec<_> = groups
        .iter()
        .enumerate()
        .flat_map(|(i, g)| std::iter::repeat_n(port_pressures[i], g.len()))
        .collect();
    let next = coupled::trial_active_hyperelastic(
        ActiveHyperelasticOld {
            interface: &interface,
            fluid: &fluid1,
            solid: step.solid(),
            circulation: &circulation1,
            face_pressure_pa: &next_face_pressure,
        },
        inputs,
        &inactive,
        &options,
        budget,
        || false,
    )
    .unwrap();
    assert!((next.fsi().solid().time_s() - 0.0002).abs() < 1e-15);
    assert!(next.maximum_pressure_residual_pa <= options.coupling.pressure_tolerance_pa);
    assert!(next.total_volume_change_m3.abs() <= options.coupling.volume_tolerance_m3);
    assert_eq!(next.fsi().solid().tension_pa(), inactive);
    let run_budget = coupled::RunBudget {
        maximum_steps: 2,
        maximum_fsi_evaluations: 32,
        maximum_network_evaluations: 64,
        maximum_network_steps: 100000,
        maximum_network_attempts: 200000,
        maximum_sparse_work: 2_000_000_000_000,
        maximum_structural_cell_applications: 64_000_000_000,
        maximum_harmonic_cell_applications: 32_000_000_000,
        maximum_jacobian_subintervals: 64_000_000_000,
        maximum_cumulative_volume_error_m3: 1e-18,
    };
    let schedule = [
        coupled::ActiveRunInput {
            coupling: inputs,
            next_tension_pa: &tension,
        },
        coupled::ActiveRunInput {
            coupling: inputs,
            next_tension_pa: &inactive,
        },
    ];
    assert!(matches!(
        coupled::run_active_hyperelastic(
            old,
            &schedule,
            &options,
            budget,
            coupled::RunBudget {
                maximum_steps: 1,
                ..run_budget
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        coupled::run_active_hyperelastic(old, &schedule, &options, budget, run_budget, || true),
        Err(Error::Cancelled)
    ));
    let (run, observed) = coupled::run_active_hyperelastic_observed(
        old,
        &schedule,
        &options,
        budget,
        run_budget,
        |fsi, _, record| Ok((fsi.solid().time_s(), record.maximum_pressure_residual_pa)),
        || false,
    )
    .unwrap();
    assert_eq!(run.steps().len(), 2);
    assert_eq!(observed.len(), 2);
    assert!(run.usage().fsi_evaluations <= run_budget.maximum_fsi_evaluations);
    assert!(
        run.steps()[1].cumulative_volume_change_m3.abs()
            <= run_budget.maximum_cumulative_volume_error_m3
    );
    for (a, b) in run
        .fsi()
        .solid()
        .displacement_m()
        .iter()
        .flatten()
        .zip(next.fsi().solid().displacement_m().iter().flatten())
    {
        assert!((a - b).abs() < 1e-18);
    }
    if let Ok(path) = std::env::var("HEART_ACTIVE_CIRCULATION_TRACE") {
        use std::io::Write;
        let trace = serde_json::json!({"schema":"heart-active-fsi-solid-v1","dt_s":inputs.dt_s,
            "reference_vertices":solid.vertices_m().iter().map(|p|[p.x,p.y,p.z]).collect::<Vec<_>>(),"cells":solid.cells(),
            "fixed_dofs":fixed.iter().map(|d|[d.vertex,d.axis]).collect::<Vec<_>>(),"reference_fibers":fibers,
            "young_pa":1e6,"poisson":0.3,"density_kg_m3":1060.,"lumped_mass_kg":body.lumped_mass_kg(),
            "states":[solid_snapshot(&old_solid,None),state1,solid_snapshot(next.fsi().solid(),next.fsi().diagnostics().energy.active_solid_work_j)],
            "circulation":{"initial_circuit_volume_m3":initial_volume,
                "initial_fluid_volume_m3":fluid.cell_geometry().iter().map(|g|g.volume_m3()).sum::<f64>(),
                "pressure_tolerance_pa":options.coupling.pressure_tolerance_pa,
                "volume_tolerance_m3":options.coupling.volume_tolerance_m3,
                "activation_effect_m":activation_effect,"observations":[circuit1,circulation_snapshot(&next)]}});
        let mut f = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)
            .unwrap();
        serde_json::to_writer(&mut f, &trace).unwrap();
        writeln!(f).unwrap();
    }
}
