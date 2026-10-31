#![cfg(feature = "p2-fsi")]
use hemo_core::Error;
use hemo_coupling::{
    surface_motion::{FaceMapping, SurfaceMotion},
    tetra_p2_fsi::{self, Inputs, Options},
};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{
    Material,
    dynamics::{DynamicBody, FixedDof},
};
use hemo_solver_3d::tetra_p2::{
    Inputs as FluidInputs, Mode, Model, Options as FluidOptions, TimeScheme, WeakContinuityLimits,
};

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

#[test]
fn active_finite_strain_matching_fsi_accounts_for_work_and_continues() {
    use hemo_mechanics::hyperelastic::{
        Material as FiniteMaterial, active, dynamics::DynamicBody as FiniteBody,
    };
    let fluid = grid(2, 0., 1.);
    let solid = grid(1, 1., 0.5);
    let interface = SurfaceMotion::new(
        &fluid,
        &solid,
        &mappings(&fluid, &solid),
        1e-7,
        0.99,
        || false,
    )
    .unwrap();
    let fixed: Vec<_> = solid
        .vertices_m()
        .iter()
        .enumerate()
        .filter(|(_, p)| p.z == 1.5)
        .flat_map(|(vertex, _)| (0..3).map(move |axis| FixedDof { vertex, axis }))
        .collect();
    let body = FiniteBody::new(
        &solid,
        FiniteMaterial {
            young_modulus_pa: 1000.,
            poisson_ratio: 0.3,
        },
        1000.,
        &fixed,
        Default::default(),
        || false,
    )
    .unwrap();
    let zeros = vec![[0.; 3]; solid.vertices_m().len()];
    let fibers = vec![[0., 0., 1.]; solid.cells().len()];
    let inactive = vec![0.; solid.cells().len()];
    let active_tension = vec![1.; solid.cells().len()];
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
    let passive_solid = body
        .initial_state(&zeros, &zeros, &zeros, || false)
        .unwrap();
    let ports: Vec<_> = fluid
        .boundary_faces()
        .iter()
        .enumerate()
        .filter_map(|(i, f)| {
            [0., 1.]
                .into_iter()
                .any(|x| {
                    f.vertices()
                        .iter()
                        .all(|&v| fluid.vertices_m()[v as usize].x == x)
                })
                .then_some(i)
        })
        .collect();
    let model = Model::new(
        &fluid,
        0,
        FluidOptions {
            density_kg_m3: 1.,
            dynamic_viscosity_pa_s: 0.1,
            absolute_boundary_flux_tolerance_m3_s: 1e-10,
            ..Default::default()
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(&ports, || false)
    .unwrap();
    let old_velocity = vec![[0.; 3]; model.nodes_m().len()];
    let old_fluid = model
        .initialize_with_momentum_residual(
            &old_velocity,
            &vec![0.; fluid.vertices_m().len()],
            &old_velocity,
            0.,
        )
        .unwrap();
    let other = vec![[0.; 3]; fluid.vertices_m().len()];
    let body_force = vec![[0.; 3]; model.nodes_m().len()];
    let pressure = vec![0.; ports.len()];
    let inputs = || Inputs {
        fluid_mode: Mode::Stokes,
        other_fluid_increment_m: &other,
        fluid_body_force_n_m3: &body_force,
        port_pressure_pa: &pressure,
        old_port_pressure_pa: None,
        port_traction_offsets: None,
        old_external_solid_force_n: &zeros,
        new_external_solid_force_n: &zeros,
    };
    let options = Options {
        maximum_iterations: 30,
        relaxation: 0.7,
        absolute_displacement_tolerance_m: 1e-11,
        maximum_sparse_work: 31_000_000_000,
        absolute_energy_balance_tolerance_j: 1e-10,
        relative_energy_balance_tolerance: 1e-4,
        structural_acceptance: hemo_mechanics::dynamics::Acceptance {
            relative_energy_residual: 1e-4,
            absolute_energy_residual_j: 1e-10,
        },
        ..Default::default()
    };
    assert!(matches!(
        tetra_p2_fsi::trial_active_hyperelastic_step(
            &interface,
            &old_fluid,
            &old_solid,
            &active_tension[..1],
            0.01,
            inputs(),
            options,
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        tetra_p2_fsi::trial_active_hyperelastic_step(
            &interface,
            &old_fluid,
            &old_solid,
            &active_tension,
            0.01,
            inputs(),
            Options {
                maximum_structural_cell_applications: 1,
                ..options
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        tetra_p2_fsi::trial_active_hyperelastic_step(
            &interface,
            &old_fluid,
            &old_solid,
            &active_tension,
            0.01,
            inputs(),
            options,
            || true
        ),
        Err(Error::Cancelled)
    ));
    assert_eq!(old_solid.time_s(), 0.);
    let passive = tetra_p2_fsi::trial_hyperelastic_step(
        &interface,
        &old_fluid,
        &passive_solid,
        0.01,
        inputs(),
        options,
        || false,
    )
    .unwrap();
    let zero = tetra_p2_fsi::trial_active_hyperelastic_step(
        &interface,
        &old_fluid,
        &old_solid,
        &inactive,
        0.01,
        inputs(),
        options,
        || false,
    )
    .unwrap();
    assert!(passive.diagnostics().energy.active_solid_work_j.is_none());
    assert_eq!(zero.diagnostics().energy.active_solid_work_j, Some(0.));
    for (a, b) in zero
        .solid()
        .displacement_m()
        .iter()
        .flatten()
        .zip(passive.solid().displacement_m().iter().flatten())
    {
        assert!((a - b).abs() < 1e-13);
    }
    let step = tetra_p2_fsi::trial_active_hyperelastic_step(
        &interface,
        &old_fluid,
        &old_solid,
        &active_tension,
        0.01,
        inputs(),
        options,
        || false,
    )
    .unwrap();
    assert!(
        step.solid()
            .displacement_m()
            .iter()
            .flatten()
            .any(|x| x.abs() > 1e-10)
    );
    let active_work = step.diagnostics().energy.active_solid_work_j.unwrap();
    let expected: f64 = old_solid
        .active_force_n()
        .iter()
        .zip(step.solid().active_force_n())
        .zip(old_solid.displacement_m())
        .zip(step.solid().displacement_m())
        .map(|(((a, b), u0), u1)| {
            (0..3)
                .map(|j| -0.5 * (a[j] + b[j]) * (u1[j] - u0[j]))
                .sum::<f64>()
        })
        .sum();
    assert!(active_work > 0. && (expected - active_work).abs() < 1e-15);
    assert!(
        step.diagnostics().energy.balance_residual_j.abs()
            <= 1e-10 + 1e-4 * step.diagnostics().energy.balance_scale_j
    );
    let endpoint_model = step.endpoint_model(|| false).unwrap();
    let next_fluid = step.bind_fluid(&endpoint_model).unwrap();
    let next = tetra_p2_fsi::trial_active_hyperelastic_step(
        &interface,
        &next_fluid,
        step.solid(),
        &inactive,
        0.01,
        inputs(),
        options,
        || false,
    )
    .unwrap();
    assert!((next.solid().time_s() - 0.02).abs() < 1e-15);
    assert_eq!(next.solid().tension_pa(), inactive);
    assert!(
        next.diagnostics()
            .energy
            .active_solid_work_j
            .unwrap()
            .is_finite()
    );
    if let Ok(path) = std::env::var("HEART_ACTIVE_FSI_TRACE") {
        use std::io::Write;
        let snapshot = |state: &hemo_mechanics::hyperelastic::dynamics::active::State<'_, '_>,
                        work: Option<f64>| {
            serde_json::json!({"time_s":state.time_s(),"displacement_m":state.displacement_m(),
                "velocity_m_s":state.velocity_m_s(),"acceleration_m_s2":state.acceleration_m_s2(),
                "force_n":state.force_n(),"active_force_n":state.active_force_n(),"tension_pa":state.tension_pa(),
                "kinetic_energy_j":state.kinetic_energy_j(),"passive_strain_energy_j":state.passive_strain_energy_j(),"active_work_j":work})
        };
        let trace = serde_json::json!({"schema":"heart-active-fsi-solid-v1", "dt_s":0.01,
            "reference_vertices":solid.vertices_m().iter().map(|p|[p.x,p.y,p.z]).collect::<Vec<_>>(),
            "cells":solid.cells(),"fixed_dofs":fixed.iter().map(|d|[d.vertex,d.axis]).collect::<Vec<_>>(),
            "reference_fibers":fibers,"young_pa":1000.,"poisson":0.3,"density_kg_m3":1000.,
            "lumped_mass_kg":body.lumped_mass_kg(),
            "states":[snapshot(&old_solid,None),snapshot(step.solid(),step.diagnostics().energy.active_solid_work_j),
                      snapshot(next.solid(),next.diagnostics().energy.active_solid_work_j)]});
        let mut file = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)
            .unwrap();
        serde_json::to_writer(&mut file, &trace).unwrap();
        writeln!(file).unwrap();
    }
}

#[test]
fn finite_strain_matching_fsi_advances_and_rejects_invalid_history() {
    type FluidSnapshot = (Vec<[f64; 3]>, Vec<f64>, Vec<[f64; 3]>, Vec<[f64; 3]>);
    use hemo_mechanics::hyperelastic::{
        Material as FiniteMaterial, dynamics::DynamicBody as FiniteBody,
    };
    fn snapshot(
        step: &tetra_p2_fsi::HyperelasticStep<'_, '_>,
        endpoint_residual: &[[f64; 3]],
    ) -> serde_json::Value {
        let solid = step.solid();
        let d = step.diagnostics();
        serde_json::json!({"time_s":solid.time_s(), "displacement_m":solid.displacement_m(),
            "velocity_m_s":solid.velocity_m_s(), "acceleration_m_s2":solid.acceleration_m_s2(),
            "force_n":solid.force_n(), "kinetic_energy_j":solid.kinetic_energy_j(), "strain_energy_j":solid.strain_energy_j(),
            "fluid_velocity_m_s":step.velocity_m_s(), "fluid_pressure_pa":step.pressure_pa(),
            "fluid_stage_momentum_residual_n":step.stage_momentum_residual_n(), "fluid_endpoint_momentum_residual_n":endpoint_residual,
            "fluid_solves":d.fluid.solves,
            "fsi_iterations":d.iterations, "displacement_residual_m":d.displacement_residual_m,
            "old_force_residual_n":d.old_force_residual_n, "solid_energy_residual_j":d.solid_energy_residual_j,
            "interface_power_residual_w":d.interface_power_residual_w, "energy_balance_residual_j":d.energy.balance_residual_j,
            "minimum_mesh_jacobian_ratio":d.minimum_mesh_jacobian_ratio})
    }
    let fluid = grid(2, 0., 1.);
    let solid = grid(1, 1., 0.5);
    let mapping = mappings(&fluid, &solid);
    let interface = SurfaceMotion::new(&fluid, &solid, &mapping, 1e-7, 0.99, || false).unwrap();
    let fixed: Vec<_> = solid
        .vertices_m()
        .iter()
        .enumerate()
        .filter(|(_, p)| p.z == 1.5)
        .flat_map(|(vertex, _)| (0..3).map(move |axis| FixedDof { vertex, axis }))
        .collect();
    let body = FiniteBody::new(
        &solid,
        FiniteMaterial {
            young_modulus_pa: 1000.,
            poisson_ratio: 0.3,
        },
        1000.,
        &fixed,
        Default::default(),
        || false,
    )
    .unwrap();
    let zeros = vec![[0.; 3]; solid.vertices_m().len()];
    let old_solid = body
        .initial_state(&zeros, &zeros, &zeros, || false)
        .unwrap();
    let ports: Vec<_> = fluid
        .boundary_faces()
        .iter()
        .enumerate()
        .filter_map(|(i, f)| {
            [0., 1.]
                .into_iter()
                .any(|x| {
                    f.vertices()
                        .iter()
                        .all(|&v| fluid.vertices_m()[v as usize].x == x)
                })
                .then_some(i)
        })
        .collect();
    let model = Model::new(
        &fluid,
        0,
        FluidOptions {
            density_kg_m3: 1.,
            dynamic_viscosity_pa_s: 0.1,
            absolute_boundary_flux_tolerance_m3_s: 1e-10,
            ..Default::default()
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(&ports, || false)
    .unwrap();
    let old_velocity = vec![[0.; 3]; model.nodes_m().len()];
    let old_fluid = model
        .initialize_with_momentum_residual(
            &old_velocity,
            &vec![0.; fluid.vertices_m().len()],
            &old_velocity,
            0.,
        )
        .unwrap();
    let other = vec![[0.; 3]; fluid.vertices_m().len()];
    let body_force = vec![[0.; 3]; model.nodes_m().len()];
    let pressure = vec![0.2; ports.len()];
    let zero_pressure = vec![0.; ports.len()];
    let options = Options {
        maximum_iterations: 30,
        relaxation: 0.7,
        absolute_displacement_tolerance_m: 1e-11,
        maximum_sparse_work: 31_000_000_000,
        absolute_energy_balance_tolerance_j: 1e-10,
        relative_energy_balance_tolerance: 1e-4,
        structural_acceptance: hemo_mechanics::dynamics::Acceptance {
            relative_energy_residual: 1e-4,
            absolute_energy_residual_j: 1e-10,
        },
        ..Default::default()
    };
    let inputs = || Inputs {
        fluid_mode: Mode::Stokes,
        other_fluid_increment_m: &other,
        fluid_body_force_n_m3: &body_force,
        port_pressure_pa: &pressure,
        old_port_pressure_pa: None,
        port_traction_offsets: None,
        old_external_solid_force_n: &zeros,
        new_external_solid_force_n: &zeros,
    };
    assert!(matches!(
        tetra_p2_fsi::trial_hyperelastic_step(
            &interface,
            &old_fluid,
            &old_solid,
            0.01,
            inputs(),
            options,
            || true
        ),
        Err(Error::Cancelled)
    ));
    assert!(matches!(
        tetra_p2_fsi::trial_hyperelastic_step(
            &interface,
            &old_fluid,
            &old_solid,
            0.01,
            inputs(),
            Options {
                maximum_structural_cell_applications: 1,
                ..options
            },
            || false
        ),
        Err(Error::ResourceLimit("FSI admitted work"))
    ));
    let mut bad_force = zeros.clone();
    bad_force[0][0] = 1.;
    let inconsistent = body
        .initial_state(&zeros, &zeros, &bad_force, || false)
        .unwrap();
    assert!(matches!(
        tetra_p2_fsi::trial_hyperelastic_step(
            &interface,
            &old_fluid,
            &inconsistent,
            0.01,
            inputs(),
            options,
            || false
        ),
        Err(Error::InvalidInput("FSI inconsistent old structural force"))
    ));
    assert!(matches!(
        tetra_p2_fsi::trial_hyperelastic_step_diagnostic(
            &interface,
            &old_fluid,
            &old_solid,
            0.01,
            inputs(),
            options,
            |_| Err(Error::Cancelled),
            || false,
        ),
        Err(Error::Cancelled)
    ));
    assert_eq!(old_solid.time_s(), 0.0);
    assert_eq!(old_fluid.time_s(), 0.0);
    let mut rejected_energy = Vec::new();
    assert!(matches!(
        tetra_p2_fsi::trial_hyperelastic_step_inspected(
            &interface,
            &old_fluid,
            &old_solid,
            0.01,
            inputs(),
            Options {
                structural_acceptance: hemo_mechanics::dynamics::Acceptance {
                    relative_energy_residual: 0.0,
                    absolute_energy_residual_j: 0.0,
                },
                ..options
            },
            |_| Ok(()),
            |s| {
                rejected_energy.push(s);
                Ok(())
            },
            || false,
        ),
        Err(Error::Numerical("hyperelastic dynamic energy acceptance"))
    ));
    assert_eq!(rejected_energy.len(), 1);
    assert_ne!(rejected_energy[0].energy_residual_j, 0.0);
    assert_eq!(old_solid.time_s(), 0.0);
    assert!(matches!(
        tetra_p2_fsi::trial_hyperelastic_step_warm_inspected(
            &interface,
            &old_fluid,
            &old_solid,
            0.01,
            inputs(),
            Options {
                time_scheme: TimeScheme::Midpoint,
                ..options
            },
            |_| Ok(()),
            |_| Ok(()),
            || false,
        ),
        Err(Error::Unsupported(
            "FSI warm start requires backward-Euler Stokes"
        ))
    ));
    let trace_path = std::env::var_os("HEART_HYPERELASTIC_FSI_TRACE");
    let nonlinear_trace_path = std::env::var_os("HEART_HYPERELASTIC_NONLINEAR_FSI_TRACE");
    let mut trace_runs = Vec::new();
    let mut nonlinear_trace_steps = Vec::new();
    for scheme in [TimeScheme::BackwardEuler, TimeScheme::Midpoint] {
        let strategy = if scheme == TimeScheme::BackwardEuler {
            tetra_p2_fsi::RelaxationStrategy::Multisecant {
                depth: 4,
                regularization: 1e-10,
                step_limit: 5.0,
            }
        } else {
            tetra_p2_fsi::RelaxationStrategy::Fixed
        };
        let mut first_input = inputs();
        first_input.old_port_pressure_pa =
            (scheme == TimeScheme::Midpoint).then_some(zero_pressure.as_slice());
        let mut observations = Vec::new();
        let mut solid_observations = Vec::new();
        let step = tetra_p2_fsi::trial_hyperelastic_step_inspected(
            &interface,
            &old_fluid,
            &old_solid,
            0.01,
            first_input,
            Options {
                time_scheme: scheme,
                relaxation_strategy: strategy,
                ..options
            },
            |observation| {
                observations.push((
                    observation.iteration,
                    observation.check,
                    observation.fluid_sparse_iterations,
                ));
                Ok(())
            },
            |observation| {
                solid_observations.push(observation);
                Ok(())
            },
            || false,
        )
        .unwrap();
        assert_eq!(observations.len(), step.diagnostics().iterations);
        assert_eq!(solid_observations.len(), step.diagnostics().iterations);
        assert!(
            solid_observations
                .iter()
                .all(|s| s.energy_residual_j.is_finite())
        );
        assert_eq!(
            observations.last().unwrap().1,
            tetra_p2_fsi::IterationCheck::KinematicsPassed
        );
        assert!((step.solid().time_s() - 0.01).abs() < 1e-15);
        assert!(
            step.solid()
                .displacement_m()
                .iter()
                .flatten()
                .any(|v| v.abs() > 1e-12)
        );
        assert!(step.diagnostics().energy.balance_residual_j.is_finite());
        if scheme == TimeScheme::BackwardEuler {
            let mut warm_iterations = Vec::new();
            let warm = tetra_p2_fsi::trial_hyperelastic_step_warm_inspected(
                &interface,
                &old_fluid,
                &old_solid,
                0.01,
                inputs(),
                Options {
                    time_scheme: scheme,
                    relaxation_strategy: strategy,
                    ..options
                },
                |o| {
                    warm_iterations.push(o.fluid_sparse_iterations);
                    Ok(())
                },
                |_| Ok(()),
                || false,
            )
            .unwrap();
            assert!(
                warm.velocity_m_s()
                    .iter()
                    .flatten()
                    .zip(step.velocity_m_s().iter().flatten())
                    .all(|(a, b)| (a - b).abs() < 1e-6)
            );
            assert!(
                warm.pressure_pa()
                    .iter()
                    .zip(step.pressure_pa())
                    .all(|(a, b)| (a - b).abs() < 1e-6)
            );
            assert!(
                warm.solid()
                    .displacement_m()
                    .iter()
                    .flatten()
                    .zip(step.solid().displacement_m().iter().flatten())
                    .all(|(a, b)| (a - b).abs() < 1e-9)
            );
            assert!(warm.diagnostics().energy.balance_residual_j.abs() < 1e-10);
            let extended_options = Options {
                maximum_iterations: 80,
                maximum_sparse_work: 100_000_000_000,
                maximum_structural_cell_applications: 100_000_000_000,
                maximum_harmonic_cell_applications: 100_000_000_000,
                maximum_total_jacobian_subintervals: 100_000_000,
                ..options
            };
            assert!(matches!(
                tetra_p2_fsi::trial_hyperelastic_step_warm_inspected(
                    &interface,
                    &old_fluid,
                    &old_solid,
                    0.01,
                    inputs(),
                    extended_options,
                    |_| Ok(()),
                    |_| Ok(()),
                    || false,
                ),
                Err(Error::InvalidInput("FSI options or timestep"))
            ));
            assert!(matches!(
                tetra_p2_fsi::trial_hyperelastic_step_warm_extended_inspected(
                    &interface,
                    &old_fluid,
                    &old_solid,
                    0.01,
                    inputs(),
                    Options {
                        maximum_iterations: 101,
                        ..extended_options
                    },
                    |_| Ok(()),
                    |_| Ok(()),
                    || false,
                ),
                Err(Error::InvalidInput("FSI options or timestep"))
            ));
            assert!(matches!(
                tetra_p2_fsi::trial_hyperelastic_step_warm_extended_inspected(
                    &interface,
                    &old_fluid,
                    &old_solid,
                    0.01,
                    inputs(),
                    Options {
                        maximum_sparse_work: 1,
                        ..extended_options
                    },
                    |_| Ok(()),
                    |_| Ok(()),
                    || false,
                ),
                Err(Error::ResourceLimit("FSI admitted work"))
            ));
            assert!(matches!(
                tetra_p2_fsi::trial_hyperelastic_step_warm_extended_inspected(
                    &interface,
                    &old_fluid,
                    &old_solid,
                    0.01,
                    inputs(),
                    extended_options,
                    |_| Ok(()),
                    |_| Ok(()),
                    || true,
                ),
                Err(Error::Cancelled)
            ));
            let extended = tetra_p2_fsi::trial_hyperelastic_step_warm_extended_inspected(
                &interface,
                &old_fluid,
                &old_solid,
                0.01,
                inputs(),
                extended_options,
                |_| Ok(()),
                |_| Ok(()),
                || false,
            )
            .unwrap();
            assert!(
                extended
                    .solid()
                    .displacement_m()
                    .iter()
                    .flatten()
                    .zip(warm.solid().displacement_m().iter().flatten())
                    .all(|(a, b)| (a - b).abs() < 1e-9)
            );
            assert!(extended.diagnostics().energy.balance_residual_j.abs() < 1e-10);
            // A zero relative term keeps the solver's observed stopping limit
            // aligned with an absolute audit gate at every iteration.
            let mut strict_observations = 0;
            let strict = tetra_p2_fsi::trial_hyperelastic_step_warm_extended_inspected(
                &interface,
                &old_fluid,
                &old_solid,
                0.01,
                inputs(),
                Options {
                    absolute_displacement_tolerance_m: 1e-9,
                    relative_displacement_tolerance: 0.,
                    ..extended_options
                },
                |observation| {
                    assert_eq!(observation.displacement_tolerance_m, 1e-9);
                    strict_observations += 1;
                    Ok(())
                },
                |_| Ok(()),
                || false,
            )
            .unwrap();
            assert!(strict_observations > 0);
            assert!(strict.diagnostics().displacement_residual_m <= 1e-9);
            let mut observed_iteration = 0;
            let beyond_old_limit = tetra_p2_fsi::trial_hyperelastic_step_warm_extended_inspected(
                &interface,
                &old_fluid,
                &old_solid,
                0.01,
                inputs(),
                Options {
                    maximum_iterations: 60,
                    relaxation: 0.01,
                    relaxation_strategy: tetra_p2_fsi::RelaxationStrategy::Fixed,
                    absolute_displacement_tolerance_m: 1e-20,
                    relative_displacement_tolerance: 0.0,
                    ..extended_options
                },
                |o| {
                    observed_iteration = o.iteration;
                    if o.iteration == 51 {
                        Err(Error::Cancelled)
                    } else {
                        Ok(())
                    }
                },
                |_| Ok(()),
                || false,
            );
            assert!(matches!(beyond_old_limit, Err(Error::Cancelled)));
            assert_eq!(observed_iteration, 51);
            let filtered = tetra_p2_fsi::trial_hyperelastic_step(
                &interface,
                &old_fluid,
                &old_solid,
                0.01,
                inputs(),
                Options {
                    relaxation_strategy: tetra_p2_fsi::RelaxationStrategy::FilteredMultisecant {
                        depth: 4,
                        filter: 1e-3,
                        step_limit: 5.0,
                    },
                    ..options
                },
                || false,
            )
            .unwrap();
            assert!(
                filtered
                    .solid()
                    .displacement_m()
                    .iter()
                    .flatten()
                    .zip(step.solid().displacement_m().iter().flatten())
                    .all(|(a, b)| (a - b).abs() < 1e-9)
            );
            assert!(filtered.diagnostics().energy.balance_residual_j.abs() < 1e-10);
            println!(
                "fsi_cold_iterations={:?} fsi_warm_iterations={warm_iterations:?}",
                observations.iter().map(|x| x.2).collect::<Vec<_>>()
            );
        }
        assert!(step.bind_fluid(&model).is_err());
        let next_model = step.endpoint_model(|| false).unwrap();
        let next_fluid = step.bind_fluid(&next_model).unwrap();
        let mut next_input = inputs();
        next_input.old_port_pressure_pa =
            (scheme == TimeScheme::Midpoint).then_some(step.endpoint_port_pressure_pa());
        let next = tetra_p2_fsi::trial_hyperelastic_step(
            &interface,
            &next_fluid,
            step.solid(),
            0.01,
            next_input,
            Options {
                time_scheme: scheme,
                relaxation_strategy: strategy,
                ..options
            },
            || false,
        )
        .unwrap();
        assert!((next.solid().time_s() - 0.02).abs() < 1e-15);
        if trace_path.is_some() {
            let next_endpoint_model = next.endpoint_model(|| false).unwrap();
            let next_endpoint_fluid = next.bind_fluid(&next_endpoint_model).unwrap();
            trace_runs.push(serde_json::json!({
                "scheme":if scheme == TimeScheme::Midpoint { "midpoint" } else { "backward_euler" },
                "steps":[snapshot(&step, next_fluid.momentum_residual_n().unwrap()),
                         snapshot(&next, next_endpoint_fluid.momentum_residual_n().unwrap())]
            }));
        }
    }
    let mut times = Vec::new();
    let mut iteration_counts = [0usize; 5];
    let mut solid_counts = [0usize; 5];
    let mut previous_state: Option<[Vec<[f64; 3]>; 4]> = None;
    let mut previous_fluid: Option<FluidSnapshot> = None;
    tetra_p2_fsi::trial_hyperelastic_sequence_full_inspected(
        &interface,
        &old_fluid,
        &old_solid,
        0.01,
        inputs(),
        options,
        5,
        |index, _| {
            iteration_counts[index - 1] += 1;
            Ok(())
        },
        |index, _| {
            solid_counts[index - 1] += 1;
            Ok(())
        },
        |index, old_fluid_state, previous, step, endpoint_fluid| {
            assert_eq!(index, times.len() + 1);
            if let Some((velocity, pressure, momentum, points)) = &previous_fluid {
                assert_eq!(old_fluid_state.velocity_m_s(), velocity);
                assert_eq!(old_fluid_state.pressure_pa(), pressure);
                assert_eq!(old_fluid_state.momentum_residual_n().unwrap(), momentum);
                let old_points: Vec<_> = old_fluid_state
                    .model()
                    .mesh()
                    .vertices_m()
                    .iter()
                    .map(|p| [p.x, p.y, p.z])
                    .collect();
                assert_eq!(&old_points, points);
            }
            assert_eq!(endpoint_fluid.velocity_m_s(), step.velocity_m_s());
            assert_eq!(endpoint_fluid.pressure_pa(), step.pressure_pa());
            assert!((endpoint_fluid.time_s() - index as f64 * 0.01).abs() < 1e-14);
            previous_fluid = Some((
                endpoint_fluid.velocity_m_s().to_vec(),
                endpoint_fluid.pressure_pa().to_vec(),
                endpoint_fluid.momentum_residual_n().unwrap().to_vec(),
                endpoint_fluid
                    .model()
                    .mesh()
                    .vertices_m()
                    .iter()
                    .map(|p| [p.x, p.y, p.z])
                    .collect(),
            ));
            assert!((previous.time_s() - (index - 1) as f64 * 0.01).abs() < 1e-14);
            assert!((step.solid().time_s() - index as f64 * 0.01).abs() < 1e-14);
            if let Some(state) = &previous_state {
                assert_eq!(previous.displacement_m(), state[0]);
                assert_eq!(previous.velocity_m_s(), state[1]);
                assert_eq!(previous.acceleration_m_s2(), state[2]);
                assert_eq!(previous.force_n(), state[3]);
            }
            previous_state = Some([
                step.solid().displacement_m().to_vec(),
                step.solid().velocity_m_s().to_vec(),
                step.solid().acceleration_m_s2().to_vec(),
                step.solid().force_n().to_vec(),
            ]);
            times.push(step.solid().time_s());
            Ok(())
        },
        || false,
    )
    .unwrap();
    assert_eq!(times.len(), 5);
    assert!(iteration_counts.iter().all(|&n| n > 0));
    assert_eq!(iteration_counts, solid_counts);
    // Exercise finite-strain coupling with actual advective fluid solves and
    // verify that each step starts from the accepted previous fluid state.
    let driven_pressure: Vec<_> = ports
        .iter()
        .map(|&face| {
            if fluid.boundary_faces()[face]
                .vertices()
                .iter()
                .all(|&v| fluid.vertices_m()[v as usize].x == 0.)
            {
                0.2
            } else {
                0.
            }
        })
        .collect();
    let nonlinear = hemo_solver_3d::tetra_stokes::NonlinearOptions {
        maximum_solves: 10,
        absolute_defect_n: 1e-15,
        relative_defect: 1e-6,
        ..Default::default()
    };
    let nonlinear_input = || Inputs {
        fluid_mode: Mode::Nonlinear(nonlinear),
        port_pressure_pa: &driven_pressure,
        ..inputs()
    };
    let nonlinear_options = Options {
        maximum_sparse_work: 301_000_000_000,
        ..options
    };
    let mut nonlinear_times = Vec::new();
    let mut nonlinear_fluid: Option<FluidSnapshot> = None;
    let mut nonlinear_solid: Option<[Vec<[f64; 3]>; 4]> = None;
    let mut first_velocity = None;
    tetra_p2_fsi::trial_hyperelastic_nonlinear_sequence_full_inspected(
        &interface,
        &old_fluid,
        &old_solid,
        0.01,
        nonlinear_input(),
        nonlinear_options,
        5,
        |_, _| Ok(()),
        |_, _| Ok(()),
        |index, old, previous, step, endpoint| {
            if let Some((velocity, pressure, momentum, points)) = &nonlinear_fluid {
                assert_eq!(old.velocity_m_s(), velocity);
                assert_eq!(old.pressure_pa(), pressure);
                assert_eq!(old.momentum_residual_n().unwrap(), momentum);
                assert_eq!(
                    old.model()
                        .mesh()
                        .vertices_m()
                        .iter()
                        .map(|p| [p.x, p.y, p.z])
                        .collect::<Vec<_>>(),
                    *points
                );
            }
            if let Some(state) = &nonlinear_solid {
                assert_eq!(previous.displacement_m(), state[0]);
                assert_eq!(previous.velocity_m_s(), state[1]);
                assert_eq!(previous.acceleration_m_s2(), state[2]);
                assert_eq!(previous.force_n(), state[3]);
            }
            assert!((previous.time_s() - (index - 1) as f64 * 0.01).abs() < 1e-14);
            assert!(step.diagnostics().fluid.solves > 1);
            assert!(step.velocity_m_s().iter().flatten().any(|x| x.abs() > 1e-9));
            if index == 1 {
                first_velocity = Some(step.velocity_m_s().to_vec());
            }
            if nonlinear_trace_path.is_some() {
                let mut record = snapshot(step, endpoint.momentum_residual_n().unwrap());
                record["old_fluid_velocity_m_s"] = serde_json::json!(old.velocity_m_s());
                record["old_fluid_pressure_pa"] = serde_json::json!(old.pressure_pa());
                record["old_fluid_momentum_residual_n"] =
                    serde_json::json!(old.momentum_residual_n().unwrap());
                record["old_solid_displacement_m"] = serde_json::json!(previous.displacement_m());
                record["old_solid_velocity_m_s"] = serde_json::json!(previous.velocity_m_s());
                record["old_solid_acceleration_m_s2"] =
                    serde_json::json!(previous.acceleration_m_s2());
                record["old_solid_force_n"] = serde_json::json!(previous.force_n());
                nonlinear_trace_steps.push(record);
            }
            nonlinear_fluid = Some((
                endpoint.velocity_m_s().to_vec(),
                endpoint.pressure_pa().to_vec(),
                endpoint.momentum_residual_n().unwrap().to_vec(),
                endpoint
                    .model()
                    .mesh()
                    .vertices_m()
                    .iter()
                    .map(|p| [p.x, p.y, p.z])
                    .collect(),
            ));
            nonlinear_solid = Some([
                step.solid().displacement_m().to_vec(),
                step.solid().velocity_m_s().to_vec(),
                step.solid().acceleration_m_s2().to_vec(),
                step.solid().force_n().to_vec(),
            ]);
            nonlinear_times.push(step.solid().time_s());
            Ok(())
        },
        || false,
    )
    .unwrap();
    assert_eq!(nonlinear_times.len(), 5);
    let stokes_driven = tetra_p2_fsi::trial_hyperelastic_step(
        &interface,
        &old_fluid,
        &old_solid,
        0.01,
        Inputs {
            port_pressure_pa: &driven_pressure,
            ..inputs()
        },
        options,
        || false,
    )
    .unwrap();
    assert!(
        first_velocity
            .as_ref()
            .unwrap()
            .iter()
            .flatten()
            .zip(stokes_driven.velocity_m_s().iter().flatten())
            .any(|(a, b)| (a - b).abs() > 1e-12)
    );
    for mode in [Mode::Newton(nonlinear), Mode::NewtonLineSearch(nonlinear)] {
        let mut accepted = 0;
        tetra_p2_fsi::trial_hyperelastic_nonlinear_sequence_full_inspected(
            &interface,
            &old_fluid,
            &old_solid,
            0.01,
            Inputs {
                fluid_mode: mode,
                ..nonlinear_input()
            },
            nonlinear_options,
            1,
            |_, _| Ok(()),
            |_, _| Ok(()),
            |_, _, _, step, _| {
                assert!(step.diagnostics().fluid.solves > 1);
                accepted += 1;
                Ok(())
            },
            || false,
        )
        .unwrap();
        assert_eq!(accepted, 1);
    }
    let inlet_faces: Vec<_> = ports
        .iter()
        .copied()
        .filter(|&i| fluid.boundary_faces()[i].outward_normal()[0] < -0.99)
        .collect();
    let continuity_limits = WeakContinuityLimits {
        absolute_m3_s: 1e-8,
        relative: 1e-7,
    };
    let backflow_model = Model::new(
        &fluid,
        0,
        FluidOptions {
            weak_continuity: Some(continuity_limits),
            ..model.options()
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(&ports, || false)
    .unwrap()
    .with_backflow_stabilization(&inlet_faces, 0.2, || false)
    .unwrap();
    let backflow_old = backflow_model
        .initialize_with_momentum_residual(
            &old_velocity,
            &vec![0.; fluid.vertices_m().len()],
            &old_velocity,
            0.,
        )
        .unwrap();
    let mut backflow_steps = 0;
    tetra_p2_fsi::trial_hyperelastic_nonlinear_sequence_full_inspected(
        &interface,
        &backflow_old,
        &old_solid,
        0.01,
        nonlinear_input(),
        nonlinear_options,
        2,
        |_, _| Ok(()),
        |_, _| Ok(()),
        |index, _, _, step, endpoint| {
            assert_eq!(endpoint.model().backflow_faces(), inlet_faces);
            assert_eq!(endpoint.model().backflow_coefficient(), 0.2);
            assert_eq!(
                endpoint.model().options().weak_continuity,
                Some(continuity_limits)
            );
            let without_gate = Model::new(endpoint.model().mesh(), 0, model.options(), || false)
                .unwrap()
                .with_traction_faces(&ports, || false)
                .unwrap()
                .with_backflow_stabilization(&inlet_faces, 0.2, || false)
                .unwrap();
            assert!(step.bind_fluid(&without_gate).is_err());
            let unconfigured = Model::new(endpoint.model().mesh(), 0, model.options(), || false)
                .unwrap()
                .with_traction_faces(&ports, || false)
                .unwrap();
            assert!(step.bind_fluid(&unconfigured).is_err());
            assert!(step.diagnostics().energy.balance_residual_j.abs() < 1e-10);
            if index == 1 {
                assert!(
                    step.velocity_m_s()
                        .iter()
                        .flatten()
                        .zip(first_velocity.as_ref().unwrap().iter().flatten())
                        .any(|(a, b)| (a - b).abs() > 1e-12)
                );
            }
            backflow_steps += 1;
            Ok(())
        },
        || false,
    )
    .unwrap();
    assert_eq!(backflow_steps, 2);
    let extended_nonlinear = Options {
        maximum_iterations: 51,
        maximum_sparse_work: 511_000_000_000,
        maximum_structural_cell_applications: 100_000_000_000,
        maximum_harmonic_cell_applications: 100_000_000_000,
        maximum_total_jacobian_subintervals: 100_000_000,
        ..nonlinear_options
    };
    tetra_p2_fsi::trial_hyperelastic_nonlinear_sequence_full_inspected(
        &interface,
        &old_fluid,
        &old_solid,
        0.01,
        nonlinear_input(),
        extended_nonlinear,
        1,
        |_, _| Ok(()),
        |_, _| Ok(()),
        |_, _, _, _, _| Ok(()),
        || false,
    )
    .unwrap();
    assert!(matches!(
        tetra_p2_fsi::trial_hyperelastic_nonlinear_sequence_full_inspected(
            &interface,
            &old_fluid,
            &old_solid,
            0.01,
            inputs(),
            nonlinear_options,
            1,
            |_, _| Ok(()),
            |_, _| Ok(()),
            |_, _, _, _, _| Ok(()),
            || false,
        ),
        Err(Error::InvalidInput("FSI sequence options or varying loads"))
    ));
    assert!(matches!(
        tetra_p2_fsi::trial_hyperelastic_nonlinear_sequence_full_inspected(
            &interface,
            &old_fluid,
            &old_solid,
            0.01,
            nonlinear_input(),
            options,
            1,
            |_, _| Ok(()),
            |_, _| Ok(()),
            |_, _, _, _, _| Ok(()),
            || false,
        ),
        Err(Error::ResourceLimit("FSI admitted work"))
    ));
    assert!(matches!(
        tetra_p2_fsi::trial_hyperelastic_nonlinear_sequence_full_inspected(
            &interface,
            &old_fluid,
            &old_solid,
            0.01,
            nonlinear_input(),
            Options {
                maximum_iterations: 101,
                ..nonlinear_options
            },
            1,
            |_, _| Ok(()),
            |_, _| Ok(()),
            |_, _, _, _, _| Ok(()),
            || false,
        ),
        Err(Error::InvalidInput("FSI options or timestep"))
    ));
    assert!(matches!(
        tetra_p2_fsi::trial_hyperelastic_nonlinear_sequence_full_inspected(
            &interface,
            &old_fluid,
            &old_solid,
            0.01,
            nonlinear_input(),
            nonlinear_options,
            1,
            |_, _| Ok(()),
            |_, _| Ok(()),
            |_, _, _, _, _| Ok(()),
            || true,
        ),
        Err(Error::Cancelled)
    ));
    for count in [0, 6] {
        assert!(matches!(
            tetra_p2_fsi::trial_hyperelastic_nonlinear_sequence_full_inspected(
                &interface,
                &old_fluid,
                &old_solid,
                0.01,
                nonlinear_input(),
                nonlinear_options,
                count,
                |_, _| Ok(()),
                |_, _| Ok(()),
                |_, _, _, _, _| Ok(()),
                || false,
            ),
            Err(Error::InvalidInput("FSI sequence options or varying loads"))
        ));
    }
    assert!(matches!(
        tetra_p2_fsi::trial_hyperelastic_nonlinear_sequence_full_inspected(
            &interface,
            &old_fluid,
            &old_solid,
            0.01,
            nonlinear_input(),
            Options {
                maximum_sparse_work: u64::MAX,
                ..nonlinear_options
            },
            2,
            |_, _| Ok(()),
            |_, _| Ok(()),
            |_, _, _, _, _| Ok(()),
            || false,
        ),
        Err(Error::ResourceLimit("FSI sequence work"))
    ));
    for steps in [0, 6] {
        assert!(matches!(
            tetra_p2_fsi::trial_hyperelastic_sequence_inspected(
                &interface,
                &old_fluid,
                &old_solid,
                0.01,
                inputs(),
                options,
                steps,
                |_, _| Ok(()),
                |_, _| Ok(()),
                |_, _, _| Ok(()),
                || false,
            ),
            Err(Error::InvalidInput("FSI sequence options or varying loads"))
        ));
    }
    let mut varying = inputs();
    varying.new_external_solid_force_n = &bad_force;
    assert!(matches!(
        tetra_p2_fsi::trial_hyperelastic_sequence_inspected(
            &interface,
            &old_fluid,
            &old_solid,
            0.01,
            varying,
            options,
            2,
            |_, _| Ok(()),
            |_, _| Ok(()),
            |_, _, _| Ok(()),
            || false,
        ),
        Err(Error::InvalidInput("FSI sequence options or varying loads"))
    ));
    assert!(matches!(
        tetra_p2_fsi::trial_hyperelastic_sequence_inspected(
            &interface,
            &old_fluid,
            &old_solid,
            0.01,
            inputs(),
            Options {
                maximum_sparse_work: u64::MAX,
                ..options
            },
            2,
            |_, _| Ok(()),
            |_, _| Ok(()),
            |_, _, _| Ok(()),
            || false,
        ),
        Err(Error::ResourceLimit("FSI sequence work"))
    ));
    assert!(matches!(
        tetra_p2_fsi::trial_hyperelastic_sequence_inspected(
            &interface,
            &old_fluid,
            &old_solid,
            0.01,
            inputs(),
            options,
            1,
            |_, _| Ok(()),
            |_, _| Ok(()),
            |_, _, _| Ok(()),
            || true,
        ),
        Err(Error::Cancelled)
    ));
    let mut accepted_after_iteration_error = false;
    assert!(matches!(
        tetra_p2_fsi::trial_hyperelastic_sequence_inspected(
            &interface,
            &old_fluid,
            &old_solid,
            0.01,
            inputs(),
            options,
            1,
            |_, _| Err(Error::Cancelled),
            |_, _| Ok(()),
            |_, _, _| {
                accepted_after_iteration_error = true;
                Ok(())
            },
            || false,
        ),
        Err(Error::Cancelled)
    ));
    assert!(!accepted_after_iteration_error);
    let mut varying_pressure = inputs();
    varying_pressure.old_port_pressure_pa = Some(&zero_pressure);
    assert!(matches!(
        tetra_p2_fsi::trial_hyperelastic_sequence_inspected(
            &interface,
            &old_fluid,
            &old_solid,
            0.01,
            varying_pressure,
            options,
            1,
            |_, _| Ok(()),
            |_, _| Ok(()),
            |_, _, _| Ok(()),
            || false,
        ),
        Err(Error::InvalidInput("FSI sequence options or varying loads"))
    ));
    let mut observed = 0;
    assert!(matches!(
        tetra_p2_fsi::trial_hyperelastic_sequence_inspected(
            &interface,
            &old_fluid,
            &old_solid,
            0.01,
            inputs(),
            options,
            2,
            |_, _| Ok(()),
            |_, _| Ok(()),
            |_, _, _| {
                observed += 1;
                if observed == 2 {
                    Err(Error::Cancelled)
                } else {
                    Ok(())
                }
            },
            || false,
        ),
        Err(Error::Cancelled)
    ));
    assert_eq!(observed, 2);
    assert_eq!(old_solid.time_s(), 0.);
    assert_eq!(old_fluid.time_s(), 0.);
    if trace_path.is_some() || nonlinear_trace_path.is_some() {
        let interface_faces: Vec<_> = mapping
            .iter()
            .map(|entry| {
                serde_json::json!({
                    "fluid_nodes":model.boundary_face_velocity_nodes(entry.fluid_face).unwrap(),
                    "solid_vertices":solid.boundary_faces()[entry.structural_face].vertices(),
                    "weights":entry.structural_weights_at_fluid_vertices,
                })
            })
            .collect();
        let points: Vec<_> = solid.vertices_m().iter().map(|p| [p.x, p.y, p.z]).collect();
        let fixed_dofs: Vec<_> = fixed.iter().map(|d| [d.vertex, d.axis]).collect();
        let trace = serde_json::json!({"schema":"heart-hyperelastic-matching-fsi-v1", "completed":true,
            "dt_s":0.01, "young_modulus_pa":1000.0, "poisson_ratio":0.3, "density_kg_m3":1000.0,
            "fluid_nodes":model.nodes_m().len(), "solid_points":points, "solid_cells":solid.cells(),
            "lumped_mass_kg":body.lumped_mass_kg(), "fixed_dofs":fixed_dofs,
            "interface_faces":interface_faces, "runs":trace_runs});
        for (path, output) in [
            (trace_path, trace.clone()),
            (nonlinear_trace_path, {
                let mut output = trace;
                output["schema"] =
                    serde_json::json!("heart-hyperelastic-nonlinear-sequence-fsi-v1");
                output["runs"] = serde_json::json!([{"scheme":"backward_euler", "fluid_mode":"nonlinear", "steps":nonlinear_trace_steps}]);
                output
            }),
        ] {
            if let Some(path) = path {
                let out = std::fs::OpenOptions::new()
                    .write(true)
                    .create_new(true)
                    .open(path)
                    .unwrap();
                serde_json::to_writer(out, &output).unwrap();
            }
        }
    }
}

#[test]
fn pressure_driven_two_way_steps_restart_and_reject_inconsistent_history() {
    let fluid = grid(2, 0., 1.);
    let solid = grid(1, 1., 0.5);
    let mapping = mappings(&fluid, &solid);
    assert_eq!(mapping.len(), 8);
    let interface = SurfaceMotion::new(&fluid, &solid, &mapping, 1e-7, 0.99, || false).unwrap();
    let fixed: Vec<_> = solid
        .vertices_m()
        .iter()
        .enumerate()
        .filter(|(_, p)| p.z == 1.5)
        .flat_map(|(vertex, _)| (0..3).map(move |axis| FixedDof { vertex, axis }))
        .collect();
    let body = DynamicBody::new(
        &solid,
        Material {
            young_modulus_pa: 1000.,
            poisson_ratio: 0.3,
        },
        1000.,
        &fixed,
        Default::default(),
        || false,
    )
    .unwrap();
    let zeros = vec![[0.; 3]; solid.vertices_m().len()];
    let old_solid = body
        .initial_state(&zeros, &zeros, &zeros, || false)
        .unwrap();
    let ports: Vec<_> = fluid
        .boundary_faces()
        .iter()
        .enumerate()
        .filter_map(|(i, f)| {
            [0., 1.]
                .into_iter()
                .any(|x| {
                    f.vertices()
                        .iter()
                        .all(|&v| fluid.vertices_m()[v as usize].x == x)
                })
                .then_some(i)
        })
        .collect();
    let model = Model::new(
        &fluid,
        0,
        FluidOptions {
            density_kg_m3: 1.,
            dynamic_viscosity_pa_s: 0.1,
            absolute_boundary_flux_tolerance_m3_s: 1e-10,
            ..Default::default()
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(&ports, || false)
    .unwrap();
    let old_velocity = vec![[0.; 3]; model.nodes_m().len()];
    let old_fluid = model
        .initialize_with_momentum_residual(
            &old_velocity,
            &vec![0.; fluid.vertices_m().len()],
            &old_velocity,
            0.,
        )
        .unwrap();
    let other = vec![[0.; 3]; fluid.vertices_m().len()];
    let body_force = vec![[0.; 3]; model.nodes_m().len()];
    let pressure = vec![0.2; ports.len()];
    let options = Options {
        maximum_iterations: 30,
        relaxation: 0.7,
        absolute_displacement_tolerance_m: 1e-11,
        maximum_sparse_work: 31_000_000_000,
        ..Default::default()
    };
    let input = || Inputs {
        fluid_mode: Mode::Stokes,
        other_fluid_increment_m: &other,
        fluid_body_force_n_m3: &body_force,
        port_pressure_pa: &pressure,
        old_port_pressure_pa: None,
        port_traction_offsets: None,
        old_external_solid_force_n: &zeros,
        new_external_solid_force_n: &zeros,
    };
    let newton_options = hemo_solver_3d::tetra_stokes::NonlinearOptions {
        maximum_solves: 2,
        ..Default::default()
    };
    for mode in [
        Mode::Newton(newton_options),
        Mode::NewtonLineSearch(newton_options),
    ] {
        let mut bounded_newton = input();
        bounded_newton.fluid_mode = mode;
        assert!(matches!(
            tetra_p2_fsi::trial_step(
                &interface,
                &old_fluid,
                &old_solid,
                0.01,
                bounded_newton,
                options,
                || false
            ),
            Err(Error::ResourceLimit("FSI admitted work"))
        ));
    }
    for strategy in [
        tetra_p2_fsi::RelaxationStrategy::Aitken {
            minimum: 0.,
            maximum: 1.,
        },
        tetra_p2_fsi::RelaxationStrategy::Aitken {
            minimum: 0.1,
            maximum: 1.1,
        },
        tetra_p2_fsi::RelaxationStrategy::Aitken {
            minimum: 0.8,
            maximum: 0.9,
        },
        tetra_p2_fsi::RelaxationStrategy::FilteredMultisecant {
            depth: 4,
            filter: f64::NAN,
            step_limit: 1.0,
        },
        tetra_p2_fsi::RelaxationStrategy::FilteredMultisecant {
            depth: 0,
            filter: 1e-3,
            step_limit: 1.0,
        },
        tetra_p2_fsi::RelaxationStrategy::Multisecant {
            depth: 0,
            regularization: 1e-10,
            step_limit: 1.0,
        },
        tetra_p2_fsi::RelaxationStrategy::Multisecant {
            depth: 4,
            regularization: f64::NAN,
            step_limit: 1.0,
        },
        tetra_p2_fsi::RelaxationStrategy::Multisecant {
            depth: 4,
            regularization: 1e-10,
            step_limit: 0.0,
        },
    ] {
        assert!(matches!(
            tetra_p2_fsi::trial_step(
                &interface,
                &old_fluid,
                &old_solid,
                0.01,
                input(),
                Options {
                    relaxation_strategy: strategy,
                    ..options
                },
                || false
            ),
            Err(Error::InvalidInput(_))
        ));
    }
    let mut inconsistent_velocity = old_velocity.clone();
    let edge = model
        .boundary_face_velocity_nodes(mapping[0].fluid_face)
        .unwrap()[3];
    inconsistent_velocity[edge][1] = 1e-3;
    let inconsistent = model
        .initialize_with_momentum_residual(
            &inconsistent_velocity,
            &vec![0.; fluid.vertices_m().len()],
            &old_velocity,
            0.,
        )
        .unwrap();
    assert!(matches!(
        tetra_p2_fsi::trial_step(
            &interface,
            &inconsistent,
            &old_solid,
            0.01,
            input(),
            options,
            || false
        ),
        Err(Error::InvalidInput(
            "FSI initial interface velocity mismatch"
        ))
    ));
    let free_port_edge = ports
        .iter()
        .flat_map(|&face| model.boundary_face_velocity_nodes(face).unwrap()[3..].to_vec())
        .find(|node| !model.boundary_nodes().contains(node))
        .unwrap();
    let mut leaking_velocity = old_velocity.clone();
    leaking_velocity[free_port_edge][0] = 1e-3;
    let leaking = model
        .initialize_with_momentum_residual(
            &leaking_velocity,
            &vec![0.; fluid.vertices_m().len()],
            &old_velocity,
            0.,
        )
        .unwrap();
    assert!(matches!(
        tetra_p2_fsi::trial_step(
            &interface,
            &leaking,
            &old_solid,
            0.01,
            input(),
            options,
            || false
        ),
        Err(Error::InvalidInput("FSI initial boundary flux"))
    ));
    let fixed_bottom = *model
        .boundary_nodes()
        .iter()
        .find(|&&node| {
            let p = model.nodes_m()[node];
            p.z == 0. && p.x > 0. && p.x < 1. && p.y > 0. && p.y < 1.
        })
        .unwrap();
    let mut moving_wall = old_velocity.clone();
    moving_wall[fixed_bottom][0] = 1e-3;
    let moving = model
        .initialize_with_momentum_residual(
            &moving_wall,
            &vec![0.; fluid.vertices_m().len()],
            &old_velocity,
            0.,
        )
        .unwrap();
    assert!(matches!(
        tetra_p2_fsi::trial_step(
            &interface,
            &moving,
            &old_solid,
            0.01,
            input(),
            options,
            || false
        ),
        Err(Error::InvalidInput(
            "FSI initial boundary velocity mismatch"
        ))
    ));
    let failed = tetra_p2_fsi::trial_step(
        &interface,
        &old_fluid,
        &old_solid,
        0.01,
        input(),
        Options {
            maximum_iterations: 1,
            ..options
        },
        || false,
    );
    assert!(matches!(
        failed,
        Err(Error::Numerical("FSI coupling did not converge"))
    ));
    assert_eq!(old_solid.time_s(), 0.);
    assert!(
        old_solid
            .displacement_m()
            .iter()
            .flatten()
            .all(|x| *x == 0.)
    );
    assert!(old_fluid.velocity_m_s().iter().flatten().all(|x| *x == 0.));
    // Deliberately inconsistent supplied history is admitted by a loose old
    // force tolerance, then rejected by a strict coupled energy gate.
    let mut false_reaction = old_velocity.clone();
    false_reaction[interface.fluid_vertices()[0]][2] = 1e-4;
    let false_history = model
        .initialize_with_momentum_residual(
            &old_velocity,
            &vec![0.; fluid.vertices_m().len()],
            &false_reaction,
            0.,
        )
        .unwrap();
    let strict = Options {
        absolute_old_force_tolerance_n: 1.,
        relative_old_force_tolerance: 0.,
        absolute_energy_balance_tolerance_j: 1e-25,
        relative_energy_balance_tolerance: 0.,
        ..options
    };
    assert!(matches!(
        tetra_p2_fsi::trial_step(
            &interface,
            &false_history,
            &old_solid,
            0.01,
            input(),
            strict,
            || false
        ),
        Err(Error::Numerical("FSI discrete energy balance"))
    ));
    assert_eq!(old_solid.time_s(), 0.);
    let fixed_boundary = vec![[0.; 3]; model.boundary_nodes().len()];
    let traction: Vec<_> = ports
        .iter()
        .map(|&i| fluid.boundary_faces()[i].outward_normal().map(|n| -0.2 * n))
        .collect();
    let fixed_wall = model
        .trial_with_traction(
            &old_fluid,
            0.01,
            FluidInputs {
                boundary_velocity: &fixed_boundary,
                body_force: &body_force,
            },
            &traction,
            Mode::Stokes,
            || false,
        )
        .unwrap();
    assert!(
        fixed_wall
            .state()
            .velocity_m_s()
            .iter()
            .flatten()
            .all(|x| x.abs() < 1e-8)
    );
    let zero_pressure = vec![0.; ports.len()];
    let midpoint_options = Options {
        time_scheme: TimeScheme::Midpoint,
        absolute_displacement_tolerance_m: 1e-14,
        relative_displacement_tolerance: 1e-9,
        absolute_interface_velocity_tolerance_m_s: 1e-10,
        ..options
    };
    let mid = tetra_p2_fsi::trial_step(
        &interface,
        &old_fluid,
        &old_solid,
        0.01,
        Inputs {
            old_port_pressure_pa: Some(&zero_pressure),
            port_traction_offsets: None,
            ..input()
        },
        midpoint_options,
        || false,
    )
    .unwrap();
    assert!(mid.diagnostics.temporal_interface_work_mismatch_j.abs() < 1e-13);
    assert!(mid.diagnostics.energy.balance_residual_j.abs() < 1e-12);
    assert_eq!(
        mid.diagnostics.energy.fluid.backward_euler_dissipation_j,
        0.
    );
    let mid_nonlinear = tetra_p2_fsi::trial_step(
        &interface,
        &old_fluid,
        &old_solid,
        0.01,
        Inputs {
            old_port_pressure_pa: Some(&zero_pressure),
            port_traction_offsets: None,
            fluid_mode: Mode::Nonlinear(hemo_solver_3d::tetra_stokes::NonlinearOptions {
                maximum_solves: 10,
                absolute_defect_n: 1e-15,
                relative_defect: 1e-6,
                ..Default::default()
            }),
            ..input()
        },
        Options {
            maximum_sparse_work: 301_000_000_000,
            ..midpoint_options
        },
        || false,
    )
    .unwrap();
    assert!(mid_nonlinear.diagnostics.fluid.solves > 1);
    assert!(
        mid_nonlinear
            .diagnostics
            .temporal_interface_work_mismatch_j
            .abs()
            < 1e-13
    );
    assert!(mid_nonlinear.diagnostics.energy.balance_residual_j.abs() < 1e-12);
    let mid_model = mid.endpoint_model(|| false).unwrap();
    let mid_fluid = mid.bind_fluid(&mid_model).unwrap();
    let mid_next = tetra_p2_fsi::trial_step(
        &interface,
        &mid_fluid,
        mid.solid(),
        0.01,
        Inputs {
            old_port_pressure_pa: Some(mid.endpoint_port_pressure_pa()),
            port_traction_offsets: None,
            ..input()
        },
        midpoint_options,
        || false,
    )
    .unwrap();
    assert!(
        mid_next
            .diagnostics
            .temporal_interface_work_mismatch_j
            .abs()
            < 1e-13
    );
    assert!(mid_next.diagnostics.old_force_residual_n < 1e-8);
    assert!(matches!(
        tetra_p2_fsi::trial_step(
            &interface,
            &old_fluid,
            &old_solid,
            0.01,
            input(),
            midpoint_options,
            || false
        ),
        Err(Error::InvalidInput("FSI port/interface selection"))
    ));
    let first = tetra_p2_fsi::trial_step(
        &interface,
        &old_fluid,
        &old_solid,
        0.01,
        input(),
        options,
        || false,
    )
    .unwrap();
    assert!(first.diagnostics.iterations > 1);
    assert!(first.solid().displacement_m().iter().any(|v| v[2] > 1e-8));
    assert!(first.pressure_pa().iter().any(|p| *p > 0.01));
    assert!(
        first
            .velocity_m_s()
            .iter()
            .flatten()
            .any(|v| v.abs() > 1e-7)
    );
    assert!(first.diagnostics.fluid.maximum_weak_divergence_m3_s < 1e-8);
    assert!(first.diagnostics.solid_energy_residual_j.abs() < 1e-10);
    assert!(first.diagnostics.energy.balance_residual_j.abs() < 1e-12);
    assert!(first.diagnostics.interface_power_residual_w.abs() < 1e-15);
    assert!(first.diagnostics.endpoint_wall_velocity_mismatch_m_s < 1e-8);
    assert!(first.diagnostics.relative_volume_balance_error_m3.abs() < 1e-12);
    let accelerated = tetra_p2_fsi::trial_step(
        &interface,
        &old_fluid,
        &old_solid,
        0.01,
        input(),
        Options {
            relaxation_strategy: tetra_p2_fsi::RelaxationStrategy::Aitken {
                minimum: 0.1,
                maximum: 1.,
            },
            ..options
        },
        || false,
    )
    .unwrap();
    assert!(accelerated.diagnostics.aitken_updates > 0);
    assert!(
        accelerated
            .diagnostics
            .last_relaxation_factor
            .is_some_and(|v| (0.1..=1.).contains(&v))
    );
    assert!(
        accelerated
            .velocity_m_s()
            .iter()
            .flatten()
            .zip(first.velocity_m_s().iter().flatten())
            .all(|(a, b)| (a - b).abs() < 1e-6)
    );
    assert!(
        accelerated
            .solid()
            .displacement_m()
            .iter()
            .flatten()
            .zip(first.solid().displacement_m().iter().flatten())
            .all(|(a, b)| (a - b).abs() < 1e-9)
    );
    assert!(accelerated.diagnostics.endpoint_wall_velocity_mismatch_m_s < 1e-8);
    assert!(accelerated.diagnostics.energy.balance_residual_j.abs() < 1e-12);
    let multisecant = tetra_p2_fsi::trial_step(
        &interface,
        &old_fluid,
        &old_solid,
        0.01,
        input(),
        Options {
            relaxation_strategy: tetra_p2_fsi::RelaxationStrategy::Multisecant {
                depth: 4,
                regularization: 1e-10,
                step_limit: 5.0,
            },
            ..options
        },
        || false,
    )
    .unwrap();
    assert!(multisecant.diagnostics.relaxation_updates > 0);
    assert!(
        multisecant
            .velocity_m_s()
            .iter()
            .flatten()
            .zip(first.velocity_m_s().iter().flatten())
            .all(|(a, b)| (a - b).abs() < 1e-6)
    );
    assert!(
        multisecant
            .solid()
            .displacement_m()
            .iter()
            .flatten()
            .zip(first.solid().displacement_m().iter().flatten())
            .all(|(a, b)| (a - b).abs() < 1e-9)
    );
    assert!(multisecant.diagnostics.endpoint_wall_velocity_mismatch_m_s < 1e-8);
    assert!(multisecant.diagnostics.energy.balance_residual_j.abs() < 1e-12);
    let sum_swept: f64 = first
        .boundary_exchange()
        .iter()
        .map(|x| x.swept_mesh_volume_m3)
        .sum();
    assert!((sum_swept - first.diagnostics.swept_volume_m3).abs() < 1e-14);
    for exchange in first.boundary_exchange() {
        assert!(
            (exchange.relative_volume_m3
                - (0.005 * (exchange.initial_fluid_flux_m3_s + exchange.endpoint_fluid_flux_m3_s)
                    - exchange.swept_mesh_volume_m3))
                .abs()
                < 1e-14
        );
    }
    assert!(
        (first.diagnostics.temporal_interface_work_mismatch_j
            - (first.diagnostics.fluid_interface_work_j
                - first.diagnostics.structural_interface_work_j))
            .abs()
            < 1e-20
    );
    let nonlinear_inputs = Inputs {
        fluid_mode: Mode::Nonlinear(hemo_solver_3d::tetra_stokes::NonlinearOptions {
            maximum_solves: 10,
            absolute_defect_n: 1e-15,
            relative_defect: 1e-6,
            ..Default::default()
        }),
        ..input()
    };
    let nonlinear = tetra_p2_fsi::trial_step(
        &interface,
        &old_fluid,
        &old_solid,
        0.01,
        nonlinear_inputs,
        Options {
            maximum_sparse_work: 301_000_000_000,
            ..options
        },
        || false,
    )
    .unwrap();
    assert!(nonlinear.diagnostics.fluid.solves > 1);
    assert!(
        nonlinear.diagnostics.fluid.nonlinear_defect_n
            <= 1e-15 + 1e-6 * nonlinear.diagnostics.fluid.nonlinear_scale_n
    );
    assert!(nonlinear.diagnostics.interface_power_residual_w.abs() < 1e-15);
    assert!(
        nonlinear
            .solid()
            .displacement_m()
            .iter()
            .zip(first.solid().displacement_m())
            .flat_map(|(a, b)| a.iter().zip(b))
            .all(|(a, b)| (a - b).abs() < 1e-9)
    );
    let next_model = first.endpoint_model(|| false).unwrap();
    let next_fluid = first.bind_fluid(&next_model).unwrap();
    let other_form = Model::new(
        first.endpoint_mesh(),
        next_model.gauge_vertex(),
        FluidOptions {
            viscous_form: hemo_solver_3d::tetra_p2::ViscousForm::SymmetricGradient,
            ..next_model.options()
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(next_model.traction_faces(), || false)
    .unwrap();
    assert!(first.bind_fluid(&other_form).is_err());
    assert_eq!(next_fluid.pressure_pa(), first.pressure_pa());
    assert!(next_fluid.momentum_residual_n().is_some());
    let solid_wall_velocity = interface.interpolate(first.solid().velocity_m_s()).unwrap();
    for (i, &vertex) in interface.fluid_vertices().iter().enumerate() {
        for k in 0..3 {
            assert!(
                (next_fluid.velocity_m_s()[vertex][k] - solid_wall_velocity[i][k]).abs() < 1e-8
            );
        }
    }
    for &vertex in interface.fluid_vertices() {
        let before = fluid.vertices_m()[vertex];
        let after = first.endpoint_mesh().vertices_m()[vertex];
        for k in 0..3 {
            assert!(
                (next_fluid.velocity_m_s()[vertex][k] - 2. * (after[k] - before[k]) / 0.01).abs()
                    < 1e-10
            );
        }
    }
    let second = tetra_p2_fsi::trial_step(
        &interface,
        &next_fluid,
        first.solid(),
        0.01,
        input(),
        options,
        || false,
    )
    .unwrap();
    assert!((second.solid().time_s() - 0.02).abs() < 1e-14);
    assert!(second.diagnostics.old_force_residual_n < 1e-8);
    let mut applied_force = zeros.clone();
    let free_solid_vertex = solid.vertices_m().iter().position(|p| p.z == 1.).unwrap();
    applied_force[free_solid_vertex][2] = 0.1;
    let loaded = tetra_p2_fsi::trial_step(
        &interface,
        &next_fluid,
        first.solid(),
        0.01,
        Inputs {
            new_external_solid_force_n: &applied_force,
            ..input()
        },
        options,
        || false,
    )
    .unwrap();
    assert!(loaded.diagnostics.energy.external_solid_work_j.abs() > 1e-15);
    assert!(loaded.diagnostics.energy.balance_residual_j.abs() < 1e-12);
    eprintln!(
        "first={:?} second={:?} nonlinear={:?} maximum_wall_displacement_m={:.12e} maximum_fluid_velocity_m_s={:.12e}",
        first.diagnostics,
        second.diagnostics,
        nonlinear.diagnostics,
        first
            .solid()
            .displacement_m()
            .iter()
            .flatten()
            .fold(0f64, |m, x| m.max(x.abs())),
        first
            .velocity_m_s()
            .iter()
            .flatten()
            .fold(0f64, |m, x| m.max(x.abs()))
    );
    let bad_extra = vec![[1., 0., 0.]; solid.vertices_m().len()];
    let bad = Inputs {
        old_external_solid_force_n: &bad_extra,
        ..input()
    };
    assert!(matches!(
        tetra_p2_fsi::trial_step(
            &interface,
            &next_fluid,
            first.solid(),
            0.01,
            bad,
            options,
            || false
        ),
        Err(Error::InvalidInput("FSI inconsistent old structural force"))
    ));
    assert!(matches!(
        tetra_p2_fsi::trial_step(
            &interface,
            &next_fluid,
            first.solid(),
            0.01,
            input(),
            options,
            || true
        ),
        Err(Error::Cancelled)
    ));
}

#[test]
fn hydrostatic_initialization_balances_deformed_interface_and_rejects_failures() {
    use hemo_coupling::tetra_p2_hydrostatic::{self, Options as HydrostaticOptions};
    use std::cell::Cell;

    let reference_fluid = grid(2, 0., 1.);
    let reference_solid = grid(1, 1., 0.5);
    let mapping = mappings(&reference_fluid, &reference_solid);
    let ports: Vec<_> = reference_fluid
        .boundary_faces()
        .iter()
        .enumerate()
        .filter_map(|(i, f)| {
            [0., 1.]
                .into_iter()
                .any(|x| {
                    f.vertices()
                        .iter()
                        .all(|&v| reference_fluid.vertices_m()[v as usize].x == x)
                })
                .then_some(i)
        })
        .collect();
    // A common affine shear and translation preserve the nonmatching map but
    // exercise non-axis-aligned faces and nonuniform outward normals.
    let transform = |mesh: &TetrahedralMesh| {
        TetrahedralMesh::new(
            mesh.vertices_m()
                .iter()
                .map(|p| Point3::new(p.x + 0.12 * p.y + 0.3, p.y - 0.2, p.z + 0.08 * p.x + 0.4))
                .collect(),
            mesh.cells().to_vec(),
            Default::default(),
            || false,
        )
        .unwrap()
    };
    let fluid = transform(&reference_fluid);
    let solid = transform(&reference_solid);
    let interface = SurfaceMotion::new(&fluid, &solid, &mapping, 1e-10, 0.95, || false).unwrap();
    let fixed: Vec<_> = reference_solid
        .vertices_m()
        .iter()
        .enumerate()
        .filter(|(_, p)| p.z == 1.5)
        .flat_map(|(vertex, _)| (0..3).map(move |axis| FixedDof { vertex, axis }))
        .collect();
    let material = Material {
        young_modulus_pa: 1000.,
        poisson_ratio: 0.3,
    };
    let mechanical_options = hemo_mechanics::Options {
        absolute_tolerance_n: 1e-13,
        relative_tolerance: 1e-12,
        ..Default::default()
    };
    let body = DynamicBody::new(&solid, material, 1000., &fixed, mechanical_options, || {
        false
    })
    .unwrap();
    let reference_model = Model::new(
        &fluid,
        0,
        FluidOptions {
            density_kg_m3: 1.,
            dynamic_viscosity_pa_s: 0.1,
            ..Default::default()
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(&ports, || false)
    .unwrap();
    let options = HydrostaticOptions {
        relaxation: 1.,
        absolute_displacement_tolerance_m: 1e-12,
        relative_displacement_tolerance: 0.,
        absolute_force_tolerance_n: 1e-10,
        relative_force_tolerance: 0.,
        ..Default::default()
    };
    let zeros = vec![[0.; 3]; solid.vertices_m().len()];
    let zero = tetra_p2_hydrostatic::initialize(
        &interface,
        &reference_model,
        &body,
        0.,
        &zeros,
        options,
        || false,
    )
    .unwrap();
    assert_eq!(zero.iterations(), 1);
    assert_eq!(zero.maximum_free_force_residual_n(), 0.);
    assert!(
        zero.solid()
            .displacement_m()
            .iter()
            .flatten()
            .all(|v| *v == 0.)
    );
    assert!(zero.fluid_state(&reference_model).is_err());

    let mut external = zeros.clone();
    external[0] = [0.01, -0.006, -0.02];
    let equilibrium = tetra_p2_hydrostatic::initialize(
        &interface,
        &reference_model,
        &body,
        0.2,
        &external,
        options,
        || false,
    )
    .unwrap();
    assert!(equilibrium.iterations() > 1);
    assert!(equilibrium.minimum_fluid_jacobian_ratio() > 0.99);
    assert!(equilibrium.minimum_solid_jacobian_ratio() > 0.99);
    assert!(equilibrium.maximum_free_force_residual_n() < 1e-10);
    let evaluation = hemo_mechanics::evaluate(
        &solid,
        material,
        equilibrium.solid().displacement_m(),
        mechanical_options,
        || false,
    )
    .unwrap();
    let mut free_max = 0f64;
    for (vertex, ((internal, reaction), extra)) in evaluation
        .internal_force_n
        .iter()
        .zip(equilibrium.interface_force_n())
        .zip(&external)
        .enumerate()
    {
        for axis in 0..3 {
            if !fixed.iter().any(|f| f.vertex == vertex && f.axis == axis) {
                free_max = free_max.max((internal[axis] - reaction[axis] - extra[axis]).abs());
            }
        }
    }
    assert!(free_max < 1e-10, "free force residual {free_max}");
    let current_model = Model::new(
        equilibrium.fluid_mesh(),
        reference_model.gauge_vertex(),
        reference_model.options(),
        || false,
    )
    .unwrap()
    .with_traction_faces(&ports, || false)
    .unwrap();
    let state = equilibrium.fluid_state(&current_model).unwrap();
    assert!(state.pressure_pa().iter().all(|&p| p == 0.2));
    assert!(state.velocity_m_s().iter().flatten().all(|&u| u == 0.));
    let other = vec![[0.; 3]; fluid.vertices_m().len()];
    let no_body_force = vec![[0.; 3]; current_model.nodes_m().len()];
    let face_pressure = vec![0.2; ports.len()];
    let trial = tetra_p2_fsi::trial_step(
        &interface,
        &state,
        equilibrium.solid(),
        0.01,
        Inputs {
            fluid_mode: Mode::Stokes,
            other_fluid_increment_m: &other,
            fluid_body_force_n_m3: &no_body_force,
            port_pressure_pa: &face_pressure,
            old_port_pressure_pa: None,
            port_traction_offsets: None,
            old_external_solid_force_n: &external,
            new_external_solid_force_n: &external,
        },
        Options {
            maximum_iterations: 30,
            absolute_displacement_tolerance_m: 1e-10,
            maximum_sparse_work: 31_000_000_000,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    let displacement_change = trial
        .solid()
        .displacement_m()
        .iter()
        .zip(equilibrium.solid().displacement_m())
        .flat_map(|(a, b)| a.iter().zip(b).map(|(x, y)| (x - y).abs()))
        .fold(0f64, f64::max);
    assert!(
        displacement_change < 1e-8,
        "static restart displacement {displacement_change}"
    );

    let stiffer = DynamicBody::new(
        &solid,
        Material {
            young_modulus_pa: 2000.,
            ..material
        },
        1000.,
        &fixed,
        mechanical_options,
        || false,
    )
    .unwrap();
    let stiff_result = tetra_p2_hydrostatic::initialize(
        &interface,
        &reference_model,
        &stiffer,
        0.2,
        &external,
        options,
        || false,
    )
    .unwrap();
    let norm = |v: &[[f64; 3]]| v.iter().flatten().fold(0f64, |a, &b| a.max(b.abs()));
    assert!(
        norm(stiff_result.solid().displacement_m())
            < 0.6 * norm(equilibrium.solid().displacement_m())
    );

    let reversed = tetra_p2_hydrostatic::initialize(
        &interface,
        &reference_model,
        &body,
        -0.2,
        &zeros,
        options,
        || false,
    )
    .unwrap();
    assert!(
        reversed
            .solid()
            .displacement_m()
            .iter()
            .flatten()
            .any(|&x| x.abs() > 1e-6)
    );
    assert!(reversed.maximum_free_force_residual_n() < 1e-10);

    let wrong_solid = transform(&reference_solid);
    let wrong_body = DynamicBody::new(
        &wrong_solid,
        material,
        1000.,
        &fixed,
        mechanical_options,
        || false,
    )
    .unwrap();
    assert!(matches!(
        tetra_p2_hydrostatic::initialize(
            &interface,
            &reference_model,
            &wrong_body,
            0.2,
            &zeros,
            options,
            || false,
        ),
        Err(Error::InvalidInput(_))
    ));
    let wrong_fluid = transform(&reference_fluid);
    let wrong_model = Model::new(&wrong_fluid, 0, reference_model.options(), || false)
        .unwrap()
        .with_traction_faces(&ports, || false)
        .unwrap();
    assert!(matches!(
        tetra_p2_hydrostatic::initialize(
            &interface,
            &wrong_model,
            &body,
            0.2,
            &zeros,
            options,
            || false,
        ),
        Err(Error::InvalidInput(_))
    ));
    let free_body =
        DynamicBody::new(&solid, material, 1000., &[], mechanical_options, || false).unwrap();
    assert!(matches!(
        tetra_p2_hydrostatic::initialize(
            &interface,
            &reference_model,
            &free_body,
            0.2,
            &zeros,
            options,
            || false,
        ),
        Err(Error::InvalidInput(_))
    ));
    let mut overlap = ports.clone();
    overlap.push(mapping[0].fluid_face);
    let overlapping_model = Model::new(&fluid, 0, reference_model.options(), || false)
        .unwrap()
        .with_traction_faces(&overlap, || false)
        .unwrap();
    assert!(matches!(
        tetra_p2_hydrostatic::initialize(
            &interface,
            &overlapping_model,
            &body,
            0.2,
            &zeros,
            options,
            || false,
        ),
        Err(Error::InvalidInput(
            "hydrostatic interface overlaps traction"
        ))
    ));
    let wrong_faces_model = Model::new(
        equilibrium.fluid_mesh(),
        0,
        reference_model.options(),
        || false,
    )
    .unwrap()
    .with_traction_faces(&overlap, || false)
    .unwrap();
    assert!(equilibrium.fluid_state(&wrong_faces_model).is_err());

    assert!(matches!(
        tetra_p2_hydrostatic::initialize(
            &interface,
            &reference_model,
            &body,
            f64::NAN,
            &zeros,
            options,
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        tetra_p2_hydrostatic::initialize(
            &interface,
            &reference_model,
            &body,
            0.2,
            &zeros,
            HydrostaticOptions {
                maximum_total_structural_cell_applications: 1,
                ..options
            },
            || false,
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        tetra_p2_hydrostatic::initialize(
            &interface,
            &reference_model,
            &body,
            0.2,
            &zeros[..1],
            options,
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        tetra_p2_hydrostatic::initialize(
            &interface,
            &reference_model,
            &body,
            0.2,
            &zeros,
            HydrostaticOptions {
                maximum_total_harmonic_cell_applications: 1,
                ..options
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        tetra_p2_hydrostatic::initialize(
            &interface,
            &reference_model,
            &body,
            0.2,
            &zeros,
            HydrostaticOptions {
                maximum_iterations: 1,
                ..options
            },
            || false
        ),
        Err(Error::Numerical(
            "hydrostatic initialization did not converge"
        ))
    ));
    // A large force applied at a support is a reaction, not a free load.
    // It must not relax the relative tolerance for unbalanced free DOFs.
    let mut support_load = zeros.clone();
    support_load[fixed[0].vertex][fixed[0].axis] = 1e12;
    let loose_displacement = HydrostaticOptions {
        maximum_iterations: 1,
        absolute_displacement_tolerance_m: 1.,
        relative_force_tolerance: 1e-6,
        ..options
    };
    assert!(matches!(
        tetra_p2_hydrostatic::initialize(
            &interface,
            &reference_model,
            &body,
            0.2,
            &support_load,
            loose_displacement,
            || false,
        ),
        Err(Error::Numerical(
            "hydrostatic initialization did not converge"
        ))
    ));
    let supported = tetra_p2_hydrostatic::initialize(
        &interface,
        &reference_model,
        &body,
        0.,
        &support_load,
        loose_displacement,
        || false,
    )
    .unwrap();
    assert_eq!(supported.maximum_free_force_residual_n(), 0.);
    let polls = Cell::new(0usize);
    let interrupted = tetra_p2_hydrostatic::initialize(
        &interface,
        &reference_model,
        &body,
        0.2,
        &zeros,
        options,
        || {
            let n = polls.get() + 1;
            polls.set(n);
            n > 30
        },
    );
    assert!(matches!(interrupted, Err(Error::Cancelled)));
    assert!(polls.get() > 30);
}

#[test]
fn steady_stokes_fsi_initializer_starts_and_restarts_pressure_driven_flow() {
    use hemo_coupling::{tetra_p2_hydrostatic, tetra_p2_steady_fsi};
    use std::cell::Cell;
    let fluid = grid(2, 0., 1.);
    let solid = grid(1, 1., 0.5);
    let mapping = mappings(&fluid, &solid);
    let interface = SurfaceMotion::new(&fluid, &solid, &mapping, 1e-9, 0.99, || false).unwrap();
    let fixed: Vec<_> = solid
        .vertices_m()
        .iter()
        .enumerate()
        .filter(|(_, p)| p.z == 1.5)
        .flat_map(|(vertex, _)| (0..3).map(move |axis| FixedDof { vertex, axis }))
        .collect();
    let body = DynamicBody::new(
        &solid,
        Material {
            young_modulus_pa: 1000.,
            poisson_ratio: 0.3,
        },
        1000.,
        &fixed,
        hemo_mechanics::Options {
            absolute_tolerance_n: 1e-13,
            relative_tolerance: 1e-12,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    let faces: Vec<_> = fluid
        .boundary_faces()
        .iter()
        .enumerate()
        .filter_map(|(i, f)| (f.outward_normal()[0].abs() > 0.99).then_some(i))
        .collect();
    let fluid_options = FluidOptions {
        density_kg_m3: 1.,
        dynamic_viscosity_pa_s: 0.1,
        absolute_boundary_flux_tolerance_m3_s: 1e-10,
        ..Default::default()
    };
    let model = Model::new(&fluid, 0, fluid_options, || false)
        .unwrap()
        .with_traction_faces(&faces, || false)
        .unwrap();
    let pressures: Vec<_> = faces
        .iter()
        .map(|&i| {
            if fluid.boundary_faces()[i].outward_normal()[0] < 0. {
                0.2
            } else {
                0.
            }
        })
        .collect();
    let force = vec![[0.; 3]; model.nodes_m().len()];
    let external = vec![[0.; 3]; solid.vertices_m().len()];
    let inputs = tetra_p2_steady_fsi::Inputs {
        face_pressures_pa: &pressures,
        port_traction_offsets_pa: None,
        fluid_body_force_n_m3: &force,
        external_solid_force_n: &external,
    };
    let fixed_point = tetra_p2_hydrostatic::Options {
        relaxation: 1.,
        absolute_displacement_tolerance_m: 1e-11,
        relative_displacement_tolerance: 0.,
        absolute_force_tolerance_n: 1e-9,
        relative_force_tolerance: 0.,
        ..Default::default()
    };
    let opts = tetra_p2_steady_fsi::Options {
        fixed_point,
        ..Default::default()
    };
    let result =
        tetra_p2_steady_fsi::initialize(&interface, &model, &body, inputs, opts, || false).unwrap();
    assert!(result.iterations() > 1 && result.maximum_free_force_residual_n() < 1e-9);
    assert!(
        result.minimum_fluid_jacobian_ratio() > 0.99
            && result.minimum_solid_jacobian_ratio() > 0.99
    );
    assert!(
        result.sparse_work() > 0 && result.fluid_diagnostics().maximum_weak_divergence_m3_s < 1e-10
    );
    assert!(result.fluid_state(&model).is_err());
    let current = Model::new(result.fluid_mesh(), 0, fluid_options, || false)
        .unwrap()
        .with_traction_faces(&faces, || false)
        .unwrap();
    let state = result.fluid_state(&current).unwrap();
    let mut inlet = 0.;
    let mut outlet = 0.;
    for &f in &faces {
        let q = current.boundary_face_flux_m3_s(&state, f).unwrap();
        if fluid.boundary_faces()[f].outward_normal()[0] < 0. {
            inlet += q;
        } else {
            outlet += q;
        }
    }
    assert!(
        inlet < -0.06 && outlet > 0.06 && (inlet + outlet).abs() < 1e-10,
        "inlet={inlet}, outlet={outlet}"
    );
    let other = vec![[0.; 3]; fluid.vertices_m().len()];
    let next = tetra_p2_fsi::trial_step(
        &interface,
        &state,
        result.solid(),
        0.01,
        Inputs {
            fluid_mode: Mode::Stokes,
            other_fluid_increment_m: &other,
            fluid_body_force_n_m3: result.fluid_body_force_n_m3(),
            port_pressure_pa: result.face_pressures_pa(),
            old_port_pressure_pa: None,
            port_traction_offsets: None,
            old_external_solid_force_n: result.external_solid_force_n(),
            new_external_solid_force_n: result.external_solid_force_n(),
        },
        Options {
            maximum_iterations: 30,
            absolute_displacement_tolerance_m: 1e-10,
            maximum_sparse_work: 31_000_000_000,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    let velocity_error = next
        .velocity_m_s()
        .iter()
        .flatten()
        .zip(state.velocity_m_s().iter().flatten())
        .map(|(a, b)| (a - b).abs())
        .fold(0f64, f64::max);
    let displacement_error = next
        .solid()
        .displacement_m()
        .iter()
        .flatten()
        .zip(result.solid().displacement_m().iter().flatten())
        .map(|(a, b)| (a - b).abs())
        .fold(0f64, f64::max);
    assert!(
        velocity_error < 1e-7 && displacement_error < 1e-8,
        "velocity={velocity_error}, displacement={displacement_error}"
    );

    let offsets: Vec<_> = faces
        .iter()
        .map(|&face| {
            let nx = fluid.boundary_faces()[face].outward_normal()[0];
            model
                .boundary_face_velocity_nodes(face)
                .unwrap()
                .map(|node| [0., 0.02 * (1. - 2. * model.nodes_m()[node].y) * nx, 0.])
        })
        .collect();
    let loaded = tetra_p2_steady_fsi::initialize(
        &interface,
        &model,
        &body,
        tetra_p2_steady_fsi::Inputs {
            port_traction_offsets_pa: Some(&offsets),
            ..inputs
        },
        opts,
        || false,
    )
    .unwrap();
    assert_eq!(loaded.port_traction_offsets_pa().unwrap(), offsets);
    let loaded_model = Model::new(loaded.fluid_mesh(), 0, fluid_options, || false)
        .unwrap()
        .with_traction_faces(&faces, || false)
        .unwrap();
    let loaded_state = loaded.fluid_state(&loaded_model).unwrap();
    assert!(
        loaded_state
            .velocity_m_s()
            .iter()
            .flatten()
            .zip(state.velocity_m_s().iter().flatten())
            .any(|(a, b)| (a - b).abs() > 1e-6)
    );
    let held = tetra_p2_fsi::trial_step(
        &interface,
        &loaded_state,
        loaded.solid(),
        0.01,
        Inputs {
            fluid_mode: Mode::Stokes,
            other_fluid_increment_m: &other,
            fluid_body_force_n_m3: loaded.fluid_body_force_n_m3(),
            port_pressure_pa: loaded.face_pressures_pa(),
            old_port_pressure_pa: None,
            port_traction_offsets: Some(tetra_p2_fsi::PortTractionOffsets {
                old_pa: &offsets,
                endpoint_pa: &offsets,
            }),
            old_external_solid_force_n: loaded.external_solid_force_n(),
            new_external_solid_force_n: loaded.external_solid_force_n(),
        },
        Options {
            maximum_iterations: 30,
            absolute_displacement_tolerance_m: 1e-10,
            maximum_sparse_work: 31_000_000_000,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    assert_eq!(held.endpoint_port_traction_offsets_pa().unwrap(), offsets);
    assert!(
        held.velocity_m_s()
            .iter()
            .flatten()
            .zip(loaded_state.velocity_m_s().iter().flatten())
            .all(|(a, b)| (a - b).abs() < 1e-7)
    );
    assert!(
        held.solid()
            .displacement_m()
            .iter()
            .flatten()
            .zip(loaded.solid().displacement_m().iter().flatten())
            .all(|(a, b)| (a - b).abs() < 1e-8)
    );
    let midpoint_held = tetra_p2_fsi::trial_step(
        &interface,
        &loaded_state,
        loaded.solid(),
        0.01,
        Inputs {
            fluid_mode: Mode::Stokes,
            other_fluid_increment_m: &other,
            fluid_body_force_n_m3: loaded.fluid_body_force_n_m3(),
            port_pressure_pa: loaded.face_pressures_pa(),
            old_port_pressure_pa: Some(loaded.face_pressures_pa()),
            port_traction_offsets: Some(tetra_p2_fsi::PortTractionOffsets {
                old_pa: &offsets,
                endpoint_pa: &offsets,
            }),
            old_external_solid_force_n: loaded.external_solid_force_n(),
            new_external_solid_force_n: loaded.external_solid_force_n(),
        },
        Options {
            time_scheme: TimeScheme::Midpoint,
            maximum_iterations: 30,
            absolute_displacement_tolerance_m: 1e-10,
            maximum_sparse_work: 31_000_000_000,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    assert!(
        midpoint_held
            .velocity_m_s()
            .iter()
            .flatten()
            .zip(loaded_state.velocity_m_s().iter().flatten())
            .all(|(a, b)| (a - b).abs() < 1e-7)
    );
    let mut bad = offsets.clone();
    bad[0][0][0] = f64::NAN;
    for invalid in [&offsets[..1], &bad[..]] {
        assert!(matches!(
            tetra_p2_steady_fsi::initialize(
                &interface,
                &model,
                &body,
                tetra_p2_steady_fsi::Inputs {
                    port_traction_offsets_pa: Some(invalid),
                    ..inputs
                },
                opts,
                || false
            ),
            Err(Error::InvalidInput(_))
        ));
    }

    let nonlinear = hemo_solver_3d::tetra_stokes::NonlinearOptions {
        maximum_solves: 16,
        absolute_defect_n: 1e-12,
        relative_defect: 1e-10,
        ..Default::default()
    };
    let ns_options = tetra_p2_steady_fsi::Options {
        fluid_mode: tetra_p2_steady_fsi::FluidMode::NavierStokes(nonlinear),
        maximum_total_sparse_work: 500_000_000_000,
        ..opts
    };
    let ns =
        tetra_p2_steady_fsi::initialize(&interface, &model, &body, inputs, ns_options, || false)
            .unwrap();
    assert!(ns.fluid_diagnostics().solves > 1);
    assert!(
        ns.fluid_diagnostics().nonlinear_defect_n
            <= nonlinear.absolute_defect_n
                + nonlinear.relative_defect * ns.fluid_diagnostics().nonlinear_scale_n
    );
    assert!(ns.sparse_work() >= ns.fluid_diagnostics().sparse_work as u64);
    let ns_model = Model::new(ns.fluid_mesh(), 0, fluid_options, || false)
        .unwrap()
        .with_traction_faces(&faces, || false)
        .unwrap();
    let ns_state = ns.fluid_state(&ns_model).unwrap();
    let ns_delta = ns_state
        .velocity_m_s()
        .iter()
        .flatten()
        .zip(state.velocity_m_s().iter().flatten())
        .map(|(a, b)| (a - b).abs())
        .fold(0f64, f64::max);
    assert!(
        ns_delta > 1e-6,
        "convection should affect this fixture: {ns_delta}"
    );
    let changed_density = Model::new(
        ns.fluid_mesh(),
        0,
        FluidOptions {
            density_kg_m3: 2.,
            ..fluid_options
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(&faces, || false)
    .unwrap();
    assert!(ns.fluid_state(&changed_density).is_err());
    let changed_form = Model::new(
        ns.fluid_mesh(),
        0,
        FluidOptions {
            viscous_form: hemo_solver_3d::tetra_p2::ViscousForm::SymmetricGradient,
            ..fluid_options
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(&faces, || false)
    .unwrap();
    assert!(ns.fluid_state(&changed_form).is_err());
    let changed_pressure_model = Model::new(ns.fluid_mesh(), 0, fluid_options, || false)
        .unwrap()
        .with_traction_faces(&faces, || false)
        .unwrap()
        .with_kinetic_pressure_faces(&faces[..1], || false)
        .unwrap();
    assert!(ns.fluid_state(&changed_pressure_model).is_err());
    let ns_step = tetra_p2_fsi::trial_step(
        &interface,
        &ns_state,
        ns.solid(),
        0.01,
        Inputs {
            fluid_mode: Mode::Nonlinear(nonlinear),
            other_fluid_increment_m: &other,
            fluid_body_force_n_m3: ns.fluid_body_force_n_m3(),
            port_pressure_pa: ns.face_pressures_pa(),
            old_port_pressure_pa: None,
            port_traction_offsets: None,
            old_external_solid_force_n: ns.external_solid_force_n(),
            new_external_solid_force_n: ns.external_solid_force_n(),
        },
        Options {
            maximum_iterations: 30,
            absolute_displacement_tolerance_m: 1e-10,
            maximum_sparse_work: 500_000_000_000,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    let wrong_pressure_model = Model::new(ns_step.endpoint_mesh(), 0, fluid_options, || false)
        .unwrap()
        .with_traction_faces(&faces, || false)
        .unwrap()
        .with_kinetic_pressure_faces(&faces[..1], || false)
        .unwrap();
    assert!(ns_step.bind_fluid(&wrong_pressure_model).is_err());
    let restart_error = ns_step
        .velocity_m_s()
        .iter()
        .flatten()
        .zip(ns_state.velocity_m_s().iter().flatten())
        .map(|(a, b)| (a - b).abs())
        .fold(0f64, f64::max);
    assert!(
        restart_error < 1e-7,
        "nonlinear stationary restart error {restart_error}"
    );
    assert!(matches!(
        tetra_p2_steady_fsi::initialize(
            &interface,
            &model,
            &body,
            inputs,
            tetra_p2_steady_fsi::Options {
                maximum_total_sparse_work: 1,
                ..ns_options
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    // The Stokes budget admits one solve per outer iteration; nonlinear
    // admission must also account for the Picard solve limit.
    assert!(matches!(
        tetra_p2_steady_fsi::initialize(
            &interface,
            &model,
            &body,
            inputs,
            tetra_p2_steady_fsi::Options {
                maximum_total_sparse_work: 50_000_000_000,
                ..ns_options
            },
            || false,
        ),
        Err(Error::ResourceLimit(_))
    ));

    let uniform = vec![0.2; faces.len()];
    let uniform_result = tetra_p2_steady_fsi::initialize(
        &interface,
        &model,
        &body,
        tetra_p2_steady_fsi::Inputs {
            face_pressures_pa: &uniform,
            ..inputs
        },
        opts,
        || false,
    )
    .unwrap();
    let hydro = tetra_p2_hydrostatic::initialize(
        &interface,
        &model,
        &body,
        0.2,
        &external,
        fixed_point,
        || false,
    )
    .unwrap();
    let u_model = Model::new(uniform_result.fluid_mesh(), 0, fluid_options, || false)
        .unwrap()
        .with_traction_faces(&faces, || false)
        .unwrap();
    let u_state = uniform_result.fluid_state(&u_model).unwrap();
    assert!(
        u_state
            .velocity_m_s()
            .iter()
            .flatten()
            .all(|u| u.abs() < 1e-8)
    );
    assert!(
        uniform_result
            .solid()
            .displacement_m()
            .iter()
            .flatten()
            .zip(hydro.solid().displacement_m().iter().flatten())
            .all(|(a, b)| (a - b).abs() < 1e-10)
    );
    let driven_force = vec![[0.05, 0., 0.]; model.nodes_m().len()];
    let mut extra_load = external.clone();
    extra_load[0] = [0.01, -0.006, -0.02];
    let driven = tetra_p2_steady_fsi::initialize(
        &interface,
        &model,
        &body,
        tetra_p2_steady_fsi::Inputs {
            face_pressures_pa: &uniform,
            port_traction_offsets_pa: None,
            fluid_body_force_n_m3: &driven_force,
            external_solid_force_n: &extra_load,
        },
        opts,
        || false,
    )
    .unwrap();
    assert_eq!(driven.fluid_body_force_n_m3(), driven_force);
    assert_eq!(driven.external_solid_force_n(), extra_load);
    let driven_model = Model::new(driven.fluid_mesh(), 0, fluid_options, || false)
        .unwrap()
        .with_traction_faces(&faces, || false)
        .unwrap();
    let driven_state = driven.fluid_state(&driven_model).unwrap();
    let driven_out: f64 = faces
        .iter()
        .filter(|&&f| fluid.boundary_faces()[f].outward_normal()[0] > 0.99)
        .map(|&f| {
            driven_model
                .boundary_face_flux_m3_s(&driven_state, f)
                .unwrap()
        })
        .sum();
    assert!(driven_out > 0.005 && driven.maximum_free_force_residual_n() < 1e-9);

    let reversed: Vec<_> = pressures.iter().map(|&p| 0.2 - p).collect();
    let reverse = tetra_p2_steady_fsi::initialize(
        &interface,
        &model,
        &body,
        tetra_p2_steady_fsi::Inputs {
            face_pressures_pa: &reversed,
            ..inputs
        },
        opts,
        || false,
    )
    .unwrap();
    let r_model = Model::new(reverse.fluid_mesh(), 0, fluid_options, || false)
        .unwrap()
        .with_traction_faces(&faces, || false)
        .unwrap();
    let r_state = reverse.fluid_state(&r_model).unwrap();
    let reverse_out: f64 = faces
        .iter()
        .filter(|&&f| fluid.boundary_faces()[f].outward_normal()[0] > 0.99)
        .map(|&f| r_model.boundary_face_flux_m3_s(&r_state, f).unwrap())
        .sum();
    assert!(reverse_out < -0.06);
    let other_mu = Model::new(
        result.fluid_mesh(),
        0,
        FluidOptions {
            dynamic_viscosity_pa_s: 0.2,
            ..fluid_options
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(&faces, || false)
    .unwrap();
    assert!(result.fluid_state(&other_mu).is_err());
    let wrong_fluid = TetrahedralMesh::new(
        fluid.vertices_m().to_vec(),
        fluid.cells().to_vec(),
        Default::default(),
        || false,
    )
    .unwrap();
    let wrong_reference = Model::new(&wrong_fluid, 0, fluid_options, || false)
        .unwrap()
        .with_traction_faces(&faces, || false)
        .unwrap();
    assert!(matches!(
        tetra_p2_steady_fsi::initialize(&interface, &wrong_reference, &body, inputs, opts, || {
            false
        },),
        Err(Error::InvalidInput(_))
    ));
    let mut overlap = faces.clone();
    overlap.push(mapping[0].fluid_face);
    let overlap_model = Model::new(&fluid, 0, fluid_options, || false)
        .unwrap()
        .with_traction_faces(&overlap, || false)
        .unwrap();
    let overlap_pressures = vec![0.2; overlap.len()];
    assert!(matches!(
        tetra_p2_steady_fsi::initialize(
            &interface,
            &overlap_model,
            &body,
            tetra_p2_steady_fsi::Inputs {
                face_pressures_pa: &overlap_pressures,
                ..inputs
            },
            opts,
            || false,
        ),
        Err(Error::InvalidInput(
            "steady FSI interface overlaps traction"
        ))
    ));
    assert!(matches!(
        tetra_p2_steady_fsi::initialize(
            &interface,
            &model,
            &body,
            tetra_p2_steady_fsi::Inputs {
                fluid_body_force_n_m3: &force[..1],
                ..inputs
            },
            opts,
            || false,
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        tetra_p2_steady_fsi::initialize(
            &interface,
            &model,
            &body,
            tetra_p2_steady_fsi::Inputs {
                external_solid_force_n: &external[..1],
                ..inputs
            },
            opts,
            || false,
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        tetra_p2_steady_fsi::initialize(
            &interface,
            &model,
            &body,
            tetra_p2_steady_fsi::Inputs {
                face_pressures_pa: &pressures[..1],
                ..inputs
            },
            opts,
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        tetra_p2_steady_fsi::initialize(
            &interface,
            &model,
            &body,
            inputs,
            tetra_p2_steady_fsi::Options {
                maximum_total_sparse_work: 1,
                ..opts
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        tetra_p2_steady_fsi::initialize(
            &interface,
            &model,
            &body,
            inputs,
            tetra_p2_steady_fsi::Options {
                fixed_point: tetra_p2_hydrostatic::Options {
                    maximum_iterations: 1,
                    ..fixed_point
                },
                ..opts
            },
            || false
        ),
        Err(Error::Numerical(
            "steady FSI initialization did not converge"
        ))
    ));
    let mut support = external.clone();
    support[fixed[0].vertex][fixed[0].axis] = 1e12;
    let loose = tetra_p2_hydrostatic::Options {
        maximum_iterations: 1,
        absolute_displacement_tolerance_m: 1.,
        relative_force_tolerance: 1e-6,
        ..fixed_point
    };
    assert!(matches!(
        tetra_p2_steady_fsi::initialize(
            &interface,
            &model,
            &body,
            tetra_p2_steady_fsi::Inputs {
                external_solid_force_n: &support,
                ..inputs
            },
            tetra_p2_steady_fsi::Options {
                fixed_point: loose,
                ..opts
            },
            || false
        ),
        Err(Error::Numerical(
            "steady FSI initialization did not converge"
        ))
    ));
    let polls = Cell::new(0usize);
    let cancelled =
        tetra_p2_steady_fsi::initialize(&interface, &model, &body, inputs, opts, || {
            let n = polls.get() + 1;
            polls.set(n);
            n > 30
        });
    assert!(matches!(cancelled, Err(Error::Cancelled)) && polls.get() > 30);
}
