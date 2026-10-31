#![cfg(feature = "tetra-stokes")]
use hemo_core::Error;
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_solver_3d::tetra_stokes::{Model, Options};
fn grid(n: usize) -> TetrahedralMesh {
    let id = |x: usize, y: usize, z: usize| ((x * (n + 1) + y) * (n + 1) + z) as u32;
    let mut points = Vec::new();
    for x in 0..=n {
        for y in 0..=n {
            for z in 0..=n {
                points.push(Point3::new(
                    x as f64 / n as f64,
                    y as f64 / n as f64,
                    z as f64 / n as f64,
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
fn velocity(p: Point3<f64>, t: f64) -> [f64; 3] {
    [
        0.1 + 0.2 * p.y + 0.03 * t,
        -0.3 + 0.1 * p.z - 0.02 * t,
        0.2 - 0.1 * p.x + 0.01 * t,
    ]
}

fn outlet_faces(mesh: &TetrahedralMesh) -> Vec<usize> {
    mesh.boundary_faces()
        .iter()
        .enumerate()
        .filter_map(|(i, f)| {
            f.vertices()
                .iter()
                .all(|&v| (mesh.vertices_m()[v as usize].x - 1.).abs() < 1e-12)
                .then_some(i)
        })
        .collect()
}

#[test]
fn p2_larger_resource_bounds_are_explicit_and_bounded() {
    use hemo_solver_3d::{tetra_p2, tetra_stokes::SparseOptions};
    let mesh = grid(1);
    let options = tetra_p2::Options {
        maximum_velocity_nodes: 65_536,
        sparse: SparseOptions {
            maximum_nonzeros: 20_000_000,
            ..Default::default()
        },
        ..Default::default()
    };
    assert!(tetra_p2::Model::new(&mesh, 0, options, || false).is_ok());
    assert!(matches!(
        tetra_p2::Model::new(
            &mesh,
            0,
            tetra_p2::Options {
                maximum_velocity_nodes: 65_537,
                ..options
            },
            || false
        ),
        Err(Error::ResourceLimit("P2 mesh bounds"))
    ));
    assert!(matches!(
        tetra_p2::Model::new(
            &mesh,
            0,
            tetra_p2::Options {
                sparse: SparseOptions {
                    maximum_nonzeros: 20_000_001,
                    ..options.sparse
                },
                ..options
            },
            || false
        ),
        Err(Error::InvalidInput("tetra sparse limits"))
    ));
    assert_eq!(tetra_p2::Options::default().maximum_velocity_nodes, 40_000);
    assert_eq!(SparseOptions::default().maximum_nonzeros, 3_000_000);
}

#[test]
fn mixed_traction_preserves_absolute_pressure_and_affine_flow() {
    use hemo_solver_3d::tetra_stokes::SparseOptions;
    let mesh = grid(2);
    let options = Options {
        density_kg_m3: 2.,
        dynamic_viscosity_pa_s: 0.3,
        absolute_boundary_flux_tolerance_m3_s: 1e-11,
        ..Default::default()
    };
    let faces = outlet_faces(&mesh);
    for sparse in [false, true] {
        let model = if sparse {
            Model::new_sparse(&mesh, 0, options, SparseOptions::default(), || false)
        } else {
            Model::new(&mesh, 0, options, || false)
        }
        .unwrap()
        .with_mini()
        .with_traction_faces(&faces, || false)
        .unwrap();
        let zero = vec![[0.; 3]; mesh.vertices_m().len()];
        let old = model.initialize(&zero, 0.).unwrap();
        let wall = vec![[0.; 3]; model.boundary_vertices().len()];
        let traction = vec![[-2.3, 0., 0.]; faces.len()];
        let resting = model
            .trial_with_traction(&old, 0.1, &wall, &zero, &traction, || false)
            .unwrap();
        assert!(
            resting
                .state()
                .velocity_m_s()
                .iter()
                .flatten()
                .all(|v| v.abs() < 1e-9)
        );
        assert!(
            resting
                .state()
                .pressure_pa()
                .iter()
                .all(|p| (p - 2.3).abs() < 1e-8)
        );
        assert!(
            resting.diagnostics().boundary_flux_m3_s.abs()
                <= resting.diagnostics().boundary_flux_tolerance_m3_s
        );

        let initial = mesh
            .vertices_m()
            .iter()
            .map(|&p| velocity(p, 0.))
            .collect::<Vec<_>>();
        let old = model.initialize(&initial, 0.).unwrap();
        let boundary = model
            .boundary_vertices()
            .iter()
            .map(|&i| velocity(mesh.vertices_m()[i], 0.1))
            .collect::<Vec<_>>();
        let force = vec![[0.46, -0.04, 0.02]; initial.len()];
        let traction = vec![[-0.4, 0., -0.03]; faces.len()];
        let trial = model
            .trial_with_traction(&old, 0.1, &boundary, &force, &traction, || false)
            .unwrap();
        for (i, p) in mesh.vertices_m().iter().enumerate() {
            for (u, exact) in trial.state().velocity_m_s()[i]
                .iter()
                .zip(velocity(*p, 0.1))
            {
                assert!((u - exact).abs() < 1e-8, "node {i}: {u} vs {exact}");
            }
            assert!(
                (trial.state().pressure_pa()[i] - 0.4 * p.x).abs() < 1e-8,
                "pressure node {i}: {}",
                trial.state().pressure_pa()[i]
            );
        }
        assert!(trial.diagnostics().maximum_weak_divergence_m3_s < 1e-10);
        assert!(
            trial.diagnostics().boundary_flux_m3_s.abs()
                <= trial.diagnostics().boundary_flux_tolerance_m3_s
        );
        assert_eq!(old.time_s(), 0.);
    }
}

#[test]
fn mixed_traction_rejects_invalid_inputs_without_committing() {
    let mesh = grid(2);
    let faces = outlet_faces(&mesh);
    let build = || {
        Model::new(&mesh, 0, Options::default(), || false)
            .unwrap()
            .with_mini()
    };
    assert!(build().with_traction_faces(&[], || false).is_err());
    assert!(
        build()
            .with_traction_faces(&[faces[0], faces[0]], || false)
            .is_err()
    );
    assert!(
        build()
            .with_traction_faces(&[mesh.boundary_faces().len()], || false)
            .is_err()
    );
    assert!(build().with_traction_faces(&[faces[0]], || false).is_err());
    assert!(matches!(
        build().with_traction_faces(&faces, || true),
        Err(Error::Cancelled)
    ));
    let m = build().with_traction_faces(&faces, || false).unwrap();
    let zero = vec![[0.; 3]; mesh.vertices_m().len()];
    let old = m.initialize(&zero, 0.).unwrap();
    let wall = vec![[0.; 3]; m.boundary_vertices().len()];
    let traction = vec![[0.; 3]; faces.len()];
    assert!(m.trial(&old, 0.1, &wall, &zero, || false).is_err());
    assert!(
        m.trial_with_traction(
            &old,
            0.1,
            &wall,
            &zero,
            &traction[..traction.len() - 1],
            || false
        )
        .is_err()
    );
    let mut invalid = traction.clone();
    invalid[0][0] = f64::NAN;
    assert!(
        m.trial_with_traction(&old, 0.1, &wall, &zero, &invalid, || false)
            .is_err()
    );
    assert!(matches!(
        m.trial_with_traction(&old, 0.1, &wall, &zero, &traction, || true),
        Err(Error::Cancelled)
    ));
    let calls = std::cell::Cell::new(0);
    assert!(matches!(
        m.trial_with_traction(&old, 0.1, &wall, &zero, &traction, || {
            calls.set(calls.get() + 1);
            calls.get() >= 4
        }),
        Err(Error::Cancelled)
    ));
    assert_eq!(old.time_s(), 0.);
    assert_eq!(old.velocity_m_s(), zero);
}

#[test]
fn mixed_traction_uniform_pressure_across_element_modes() {
    let mesh = grid(2);
    let faces = outlet_faces(&mesh);
    for mode in 0..4 {
        let mut model = Model::new(&mesh, 0, Options::default(), || false).unwrap();
        if mode > 0 {
            model = model.with_mini();
        }
        if mode == 2 {
            model = model.with_lagged_convection().unwrap();
        }
        if mode == 3 {
            model = model.with_grad_div(0.01).unwrap();
        }
        let model = model.with_traction_faces(&faces, || false).unwrap();
        let zeros = vec![[0.; 3]; mesh.vertices_m().len()];
        let old = model.initialize(&zeros, 0.).unwrap();
        let boundary = vec![[0.; 3]; model.boundary_vertices().len()];
        let traction = vec![[-1.2, 0., 0.]; faces.len()];
        let trial = model
            .trial_with_traction(&old, 0.1, &boundary, &zeros, &traction, || false)
            .unwrap();
        assert!(
            trial
                .state()
                .pressure_pa()
                .iter()
                .all(|p| (p - 1.2).abs() < 1e-8)
        );
        assert!(
            trial
                .state()
                .velocity_m_s()
                .iter()
                .flatten()
                .all(|u| u.abs() < 1e-9)
        );
    }
}

#[test]
fn mixed_traction_pressure_driven_channel_refines() {
    use hemo_solver_3d::tetra_stokes::SparseOptions;
    let mut errors = Vec::new();
    let mut pressure_errors = Vec::new();
    let mut flow_errors = Vec::new();
    for n in [2, 4, 6] {
        let mesh = grid(n);
        let faces = mesh
            .boundary_faces()
            .iter()
            .enumerate()
            .filter_map(|(i, face)| {
                let xs = face.vertices().map(|v| mesh.vertices_m()[v as usize].x);
                (xs.iter().all(|x| x.abs() < 1e-12) || xs.iter().all(|x| (x - 1.).abs() < 1e-12))
                    .then_some(i)
            })
            .collect::<Vec<_>>();
        let opts = Options {
            density_kg_m3: 1.,
            dynamic_viscosity_pa_s: 0.1,
            maximum_vertices: 400,
            absolute_boundary_flux_tolerance_m3_s: 1e-10,
            ..Default::default()
        };
        let model = Model::new_sparse(&mesh, 0, opts, SparseOptions::default(), || false)
            .unwrap()
            .with_mini()
            .with_traction_faces(&faces, || false)
            .unwrap();
        let exact = |p: Point3<f64>| [p.y * (1. - p.y), 0., 0.];
        let initial = mesh
            .vertices_m()
            .iter()
            .map(|&p| exact(p))
            .collect::<Vec<_>>();
        let old = model.initialize(&initial, 0.).unwrap();
        let boundary = model
            .boundary_vertices()
            .iter()
            .map(|&v| exact(mesh.vertices_m()[v]))
            .collect::<Vec<_>>();
        let force = vec![[0.; 3]; initial.len()];
        let traction = faces
            .iter()
            .map(|&i| {
                if mesh.boundary_faces()[i].outward_normal()[0] < 0. {
                    [0.2, 0., 0.]
                } else {
                    [0.; 3]
                }
            })
            .collect::<Vec<_>>();
        let trial = model
            .trial_with_traction(&old, 1000., &boundary, &force, &traction, || false)
            .unwrap();
        let mut err = 0.;
        let mut scale = 0.;
        let mut pressure_err = 0.;
        let mut pressure_scale = 0.;
        for (i, p) in mesh.vertices_m().iter().enumerate() {
            let value = trial.state().velocity_m_s()[i][0];
            err += (value - exact(*p)[0]).powi(2);
            scale += exact(*p)[0].powi(2);
            let reference_p = 0.2 * (1. - p.x);
            pressure_err += (trial.state().pressure_pa()[i] - reference_p).powi(2);
            pressure_scale += reference_p.powi(2);
        }
        errors.push((err / scale).sqrt());
        pressure_errors.push((pressure_err / pressure_scale).sqrt());
        let flow: f64 = mesh
            .boundary_faces()
            .iter()
            .filter(|face| face.outward_normal()[0] > 0.99)
            .map(|face| {
                face.area_m2()
                    * face
                        .vertices()
                        .iter()
                        .map(|&v| trial.state().velocity_m_s()[v as usize][0])
                        .sum::<f64>()
                    / 3.
            })
            .sum();
        flow_errors.push((flow - 1. / 6.).abs() / (1. / 6.));
        assert!(
            trial.diagnostics().boundary_flux_m3_s.abs()
                <= trial.diagnostics().boundary_flux_tolerance_m3_s
        );
        assert!(trial.diagnostics().maximum_weak_divergence_m3_s < 1e-9);
    }
    eprintln!(
        "channel nodal relative velocity errors: {errors:?}; pressure: {pressure_errors:?}; outlet flow: {flow_errors:?}"
    );
    assert!(errors[2] < errors[1] && errors[1] < errors[0] && errors[2] < 0.1);
}

#[test]
fn nonlinear_affine_manufactured_flow_with_both_boundary_and_solver_modes() {
    use hemo_solver_3d::tetra_stokes::{NonlinearInputs, NonlinearOptions, SparseOptions};
    let mesh = grid(2);
    let opts = Options {
        density_kg_m3: 2.,
        dynamic_viscosity_pa_s: 0.3,
        absolute_boundary_flux_tolerance_m3_s: 1e-10,
        ..Default::default()
    };
    let dt = 0.1;
    for sparse in [false, true] {
        for traction_mode in [false, true] {
            let mut model = if sparse {
                Model::new_sparse(&mesh, 0, opts, SparseOptions::default(), || false)
            } else {
                Model::new(&mesh, 0, opts, || false)
            }
            .unwrap()
            .with_mini()
            .with_lagged_convection()
            .unwrap();
            if traction_mode {
                model = model
                    .with_traction_faces(&outlet_faces(&mesh), || false)
                    .unwrap();
            }
            let initial = mesh
                .vertices_m()
                .iter()
                .map(|&p| velocity(p, 0.))
                .collect::<Vec<_>>();
            let old = model.initialize(&initial, 0.).unwrap();
            let boundary = model
                .boundary_vertices()
                .iter()
                .map(|&i| velocity(mesh.vertices_m()[i], dt))
                .collect::<Vec<_>>();
            let force = mesh
                .vertices_m()
                .iter()
                .map(|&p| {
                    let u = velocity(p, dt);
                    [
                        2. * (0.03 + 0.2 * u[1]) + 0.4,
                        2. * (-0.02 + 0.1 * u[2]),
                        2. * (0.01 - 0.1 * u[0]),
                    ]
                })
                .collect::<Vec<_>>();
            let traction = if traction_mode {
                vec![[-0.4, 0., -0.03]; model.traction_faces().len()]
            } else {
                vec![]
            };
            let inputs = NonlinearInputs {
                boundary_velocity: &boundary,
                body_force: &force,
                traction: &traction,
            };
            let config = NonlinearOptions {
                absolute_defect_n: 1e-12,
                relative_defect: 1e-10,
                ..Default::default()
            };
            let trial = model
                .trial_nonlinear(&old, dt, inputs, config, || false)
                .unwrap();
            assert!(
                trial.convection_defect_n
                    <= config.absolute_defect_n + config.relative_defect * trial.convection_scale_n
            );
            for (i, p) in mesh.vertices_m().iter().enumerate() {
                for (actual, expected) in
                    trial.state().velocity_m_s()[i].iter().zip(velocity(*p, dt))
                {
                    assert!((actual - expected).abs() < 1e-8);
                }
                assert!(
                    (trial.state().pressure_pa()[i] - 0.4 * p.x).abs() < 1e-8,
                    "p node {i}: {}",
                    trial.state().pressure_pa()[i]
                );
            }
            let replay = model
                .trial_with_advector(&old, trial.state(), dt, inputs, || false)
                .unwrap();
            for (a, b) in trial
                .state()
                .velocity_m_s()
                .iter()
                .flatten()
                .zip(replay.state().velocity_m_s().iter().flatten())
            {
                assert!((a - b).abs() < 1e-8);
            }
        }
    }
}

#[test]
fn nonlinear_bubbles_multiple_steps_and_failed_trials_roll_back() {
    use hemo_solver_3d::tetra_stokes::{NonlinearInputs, NonlinearOptions};
    let mesh = grid(2);
    let opts = Options {
        density_kg_m3: 2.,
        dynamic_viscosity_pa_s: 0.3,
        ..Default::default()
    };
    let model = Model::new(&mesh, 0, opts, || false)
        .unwrap()
        .with_mini()
        .with_lagged_convection()
        .unwrap();
    let zero = vec![[0.; 3]; mesh.vertices_m().len()];
    let old = model.initialize(&zero, 0.).unwrap();
    let boundary = vec![[0.; 3]; model.boundary_vertices().len()];
    let force = mesh
        .vertices_m()
        .iter()
        .map(|p| [p.x * (1. - p.x) * 4., p.y * (1. - p.y), -p.z * (1. - p.z)])
        .collect::<Vec<_>>();
    let inputs = NonlinearInputs {
        boundary_velocity: &boundary,
        body_force: &force,
        traction: &[],
    };
    let limit = NonlinearOptions {
        maximum_solves: 1,
        absolute_defect_n: 1e-30,
        relative_defect: 0.,
        ..Default::default()
    };
    assert!(
        model
            .trial_nonlinear(&old, 0.1, inputs, limit, || false)
            .is_err()
    );
    assert!(matches!(
        model.trial_nonlinear(&old, 0.1, inputs, NonlinearOptions::default(), || true),
        Err(Error::Cancelled)
    ));
    assert!(
        model
            .trial_nonlinear(
                &old,
                0.1,
                inputs,
                NonlinearOptions {
                    relaxation: 0.,
                    ..Default::default()
                },
                || false
            )
            .is_err()
    );
    assert_eq!(old.time_s(), 0.);
    assert_eq!(old.velocity_m_s(), zero);
    let config = NonlinearOptions {
        absolute_defect_n: 1e-14,
        relative_defect: 1e-10,
        relaxation: 0.8,
        ..Default::default()
    };
    let first = model
        .trial_nonlinear(&old, 0.1, inputs, config, || false)
        .unwrap();
    assert!(first.solves > 1);
    assert!(
        first
            .state()
            .bubble_velocity_m_s()
            .iter()
            .flatten()
            .any(|b| b.abs() > 1e-8)
    );
    let replay = model
        .trial_with_advector(&old, first.state(), 0.1, inputs, || false)
        .unwrap();
    for (a, b) in first
        .state()
        .bubble_velocity_m_s()
        .iter()
        .flatten()
        .zip(replay.state().bubble_velocity_m_s().iter().flatten())
    {
        assert!((a - b).abs() < 1e-8);
    }
    let state = first.commit();
    let second = model
        .trial_nonlinear(&state, 0.1, inputs, config, || false)
        .unwrap();
    assert_eq!(second.state().time_s(), 0.2);
    assert_eq!(state.time_s(), 0.1);
}

#[test]
fn nonlinear_grad_div_retains_full_bubble_coupling() {
    use hemo_solver_3d::tetra_stokes::{NonlinearInputs, NonlinearOptions};
    let mesh = grid(2);
    let model = Model::new(
        &mesh,
        0,
        Options {
            density_kg_m3: 2.,
            dynamic_viscosity_pa_s: 0.3,
            ..Default::default()
        },
        || false,
    )
    .unwrap()
    .with_mini()
    .with_lagged_convection()
    .unwrap()
    .with_grad_div(0.02)
    .unwrap();
    let zero = vec![[0.; 3]; mesh.vertices_m().len()];
    let old = model.initialize(&zero, 0.).unwrap();
    let boundary = vec![[0.; 3]; model.boundary_vertices().len()];
    let force = mesh
        .vertices_m()
        .iter()
        .map(|p| [4. * p.x * (1. - p.x), p.y * (1. - p.y), -p.z * (1. - p.z)])
        .collect::<Vec<_>>();
    let inputs = NonlinearInputs {
        boundary_velocity: &boundary,
        body_force: &force,
        traction: &[],
    };
    let config = NonlinearOptions {
        absolute_defect_n: 1e-14,
        relative_defect: 1e-10,
        ..Default::default()
    };
    let result = model
        .trial_nonlinear(&old, 0.1, inputs, config, || false)
        .unwrap();
    assert!(result.solves > 1);
    assert!(
        result
            .state()
            .bubble_velocity_m_s()
            .iter()
            .flatten()
            .any(|b| b.abs() > 1e-8)
    );
    let replay = model
        .trial_with_advector(&old, result.state(), 0.1, inputs, || false)
        .unwrap();
    for (a, b) in result
        .state()
        .bubble_velocity_m_s()
        .iter()
        .flatten()
        .zip(replay.state().bubble_velocity_m_s().iter().flatten())
    {
        assert!((a - b).abs() < 1e-8);
    }
}

#[test]
fn p2_quadratic_stokes_manufactured_solution() {
    use hemo_solver_3d::tetra_p2::{Inputs, Mode, Model as P2, Options as P2Options};
    let mesh = grid(2);
    let m = P2::new(
        &mesh,
        0,
        P2Options {
            density_kg_m3: 2.,
            dynamic_viscosity_pa_s: 0.3,
            absolute_boundary_flux_tolerance_m3_s: 1e-10,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    let exact = |p: Point3<f64>, t: f64| {
        [
            p.y * p.y + 0.03 * t,
            p.z * p.z - 0.02 * t,
            p.x * p.x + 0.01 * t,
        ]
    };
    let initial = m
        .nodes_m()
        .iter()
        .map(|&p| exact(p, 0.))
        .collect::<Vec<_>>();
    let old = m.initialize(&initial, 0.).unwrap();
    let boundary = m
        .boundary_nodes()
        .iter()
        .map(|&i| exact(m.nodes_m()[i], 0.1))
        .collect::<Vec<_>>();
    let force = vec![[0.4 + 0.06 - 0.6, -0.2 - 0.04 - 0.6, 0.1 + 0.02 - 0.6]; m.nodes_m().len()];
    let trial = m
        .trial(
            &old,
            0.1,
            Inputs {
                boundary_velocity: &boundary,
                body_force: &force,
            },
            Mode::Stokes,
            || false,
        )
        .unwrap();
    for (i, &p) in m.nodes_m().iter().enumerate() {
        for (a, b) in trial.state().velocity_m_s()[i].iter().zip(exact(p, 0.1)) {
            assert!((a - b).abs() < 1e-8, "node {i} {a} {b}");
        }
    }
    for (i, p) in mesh.vertices_m().iter().enumerate() {
        let expected = 0.4 * p.x - 0.2 * p.y + 0.1 * p.z;
        assert!(
            (trial.state().pressure_pa()[i] - expected).abs() < 1e-8,
            "node {i}, {} vs {expected}",
            trial.state().pressure_pa()[i]
        );
    }
    assert!(trial.diagnostics().maximum_weak_divergence_m3_s < 1e-10);
    let energy = trial.energy_diagnostics();
    assert!(energy.new_kinetic_j > 0. && energy.viscous_power_w > 0.);
    assert!(energy.energy_residual_j.abs() < 1e-9);
    let lambda = [0.1, 0.2, 0.3, 0.4];
    let ids = mesh.cells()[0];
    let mut point = Point3::new(0., 0., 0.);
    for (i, &v) in ids.iter().enumerate() {
        point += mesh.vertices_m()[v as usize].coords * lambda[i];
    }
    for (a, b) in trial
        .state()
        .velocity_at_barycentric(0, lambda)
        .unwrap()
        .iter()
        .zip(exact(point, 0.1))
    {
        assert!((a - b).abs() < 1e-8);
    }
    let (gradient, pressure) = trial
        .state()
        .gradient_and_pressure_at_barycentric(0, lambda)
        .unwrap();
    let expected_gradient = [
        [0., 2. * point.y, 0.],
        [0., 0., 2. * point.z],
        [2. * point.x, 0., 0.],
    ];
    for (actual, expected) in gradient
        .iter()
        .flatten()
        .zip(expected_gradient.iter().flatten())
    {
        assert!((actual - expected).abs() < 1e-8);
    }
    assert!((pressure - (0.4 * point.x - 0.2 * point.y + 0.1 * point.z)).abs() < 1e-8);
    assert!(
        trial
            .state()
            .gradient_and_pressure_at_barycentric(0, [0.2; 4])
            .is_err()
    );
    assert!(
        trial
            .state()
            .gradient_and_pressure_at_barycentric(mesh.cells().len(), lambda)
            .is_err()
    );
    let restored = m
        .initialize_with_pressure(
            trial.state().velocity_m_s(),
            trial.state().pressure_pa(),
            0.1,
        )
        .unwrap();
    assert_eq!(restored.pressure_pa(), trial.state().pressure_pa());
    let mut invalid_pressure = trial.state().pressure_pa().to_vec();
    invalid_pressure[0] = 1.;
    assert!(
        m.initialize_with_pressure(trial.state().velocity_m_s(), &invalid_pressure, 0.1)
            .is_err()
    );
    let state = trial.commit();
    let next_boundary = m
        .boundary_nodes()
        .iter()
        .map(|&i| exact(m.nodes_m()[i], 0.2))
        .collect::<Vec<_>>();
    let next = m
        .trial(
            &state,
            0.1,
            Inputs {
                boundary_velocity: &next_boundary,
                body_force: &force,
            },
            Mode::Stokes,
            || false,
        )
        .unwrap();
    for (i, &p) in m.nodes_m().iter().enumerate() {
        for (a, b) in next.state().velocity_m_s()[i].iter().zip(exact(p, 0.2)) {
            assert!((a - b).abs() < 1e-8);
        }
    }
}

#[test]
fn p2_kinetic_energy_integrates_constant_velocity_and_checks_identity() {
    use hemo_solver_3d::tetra_p2::{Model as P2, Options as P2Options};
    let mesh = grid(1);
    let model = P2::new(
        &mesh,
        0,
        P2Options {
            density_kg_m3: 2.,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    let velocity = vec![[1., 2., 3.]; model.nodes_m().len()];
    let state = model.initialize(&velocity, 0.).unwrap();
    assert!((model.kinetic_energy_j(&state, || false).unwrap() - 14.).abs() < 1e-11);
    let other = P2::new(&mesh, 0, Default::default(), || false).unwrap();
    assert!(other.kinetic_energy_j(&state, || false).is_err());
    assert!(matches!(
        model.kinetic_energy_j(&state, || true),
        Err(Error::Cancelled)
    ));
}

#[test]
fn p2_midpoint_stokes_manufactured_endpoint_and_stage_are_consistent() {
    use hemo_solver_3d::tetra_p2::{AleInputs, Inputs, Mode, Model as P2, Options as P2Options};
    let mesh = grid(2);
    let model = P2::new(
        &mesh,
        0,
        P2Options {
            density_kg_m3: 2.,
            dynamic_viscosity_pa_s: 0.3,
            absolute_boundary_flux_tolerance_m3_s: 1e-10,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    let exact = |p: Point3<f64>, t: f64| {
        [
            p.y * p.y + 0.03 * t,
            p.z * p.z - 0.02 * t,
            p.x * p.x + 0.01 * t,
        ]
    };
    let v0: Vec<_> = model.nodes_m().iter().map(|&p| exact(p, 0.)).collect();
    let p0: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| 0.4 * p.x - 0.2 * p.y + 0.1 * p.z)
        .collect();
    let zero = vec![[0.; 3]; model.nodes_m().len()];
    let old = model
        .initialize_with_momentum_residual(&v0, &p0, &zero, 0.)
        .unwrap();
    let boundary: Vec<_> = model
        .boundary_nodes()
        .iter()
        .map(|&i| exact(model.nodes_m()[i], 0.1))
        .collect();
    let body = vec![[0.4 + 0.06 - 0.6, -0.2 - 0.04 - 0.6, 0.1 + 0.02 - 0.6]; model.nodes_m().len()];
    let trial = model
        .trial_ale_midpoint(
            &old,
            0.1,
            Inputs {
                boundary_velocity: &boundary,
                body_force: &body,
            },
            AleInputs {
                traction: &[],
                mesh_velocity: &zero,
            },
            Mode::Stokes,
            || false,
        )
        .unwrap();
    for (i, &p) in model.nodes_m().iter().enumerate() {
        for (a, b) in trial.state().velocity_m_s()[i].iter().zip(exact(p, 0.1)) {
            assert!((a - b).abs() < 1e-8);
        }
        for (a, b) in trial.stage_velocity_m_s()[i].iter().zip(exact(p, 0.05)) {
            assert!((a - b).abs() < 1e-8);
        }
        for (a, b) in trial.state().momentum_residual_n().unwrap()[i]
            .iter()
            .zip(trial.stage_momentum_residual_n()[i])
        {
            assert!((a - 2. * b).abs() < 1e-10);
        }
    }
    for (i, &p) in p0.iter().enumerate() {
        assert!((trial.stage_pressure_pa()[i] - p).abs() < 1e-8);
        assert!((trial.state().pressure_pa()[i] - p).abs() < 1e-8);
    }
    let energy = trial.energy_diagnostics();
    assert_eq!(energy.backward_euler_dissipation_j, 0.);
    assert!(energy.energy_residual_j.abs() < 1e-9);
    let without_reaction = model.initialize_with_pressure(&v0, &p0, 0.).unwrap();
    assert!(
        model
            .trial_ale_midpoint(
                &without_reaction,
                0.1,
                Inputs {
                    boundary_velocity: &boundary,
                    body_force: &body
                },
                AleInputs {
                    traction: &[],
                    mesh_velocity: &zero
                },
                Mode::Stokes,
                || false
            )
            .is_err()
    );
}

#[test]
fn midpoint_ale_enforces_endpoint_divergence_on_a_moving_mesh() {
    use hemo_solver_3d::{
        tetra_ale::{Kinematics, Limits},
        tetra_p2::{Inputs, Mode, Model as P2, Options as P2Options},
    };
    let mesh = grid(2);
    let dt = 0.1;
    let rate = 0.2;
    let old_rate = 0.3;
    let end_rate = 0.25;
    let stretch = 1. + rate * dt;
    let delta: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| [rate * dt * p.x, 0., 0.])
        .collect();
    let motion = Kinematics::new(&mesh, &delta, dt, Limits::default(), || false).unwrap();
    let opts = P2Options {
        density_kg_m3: 2.,
        dynamic_viscosity_pa_s: 0.3,
        absolute_boundary_flux_tolerance_m3_s: 1e-10,
        ..Default::default()
    };
    let old_model = P2::new(&mesh, 0, opts, || false).unwrap();
    let old_v: Vec<_> = old_model
        .nodes_m()
        .iter()
        .map(|p| [old_rate * p.x, -old_rate * p.y, 0.])
        .collect();
    let zeros = vec![[0.; 3]; old_model.nodes_m().len()];
    let old = old_model
        .initialize_with_momentum_residual(&old_v, &vec![0.; mesh.vertices_m().len()], &zeros, 0.)
        .unwrap();
    let model = P2::new(motion.endpoint_mesh(), 0, opts, || false).unwrap();
    let boundary: Vec<_> = model
        .boundary_nodes()
        .iter()
        .map(|&i| {
            let p = model.nodes_m()[i];
            [end_rate * p.x, -end_rate * p.y, 0.]
        })
        .collect();
    let gx = 0.5 * (end_rate + old_rate / stretch);
    let body: Vec<_> = model
        .nodes_m()
        .iter()
        .map(|p| {
            [
                2. * ((end_rate - old_rate / stretch) * p.x / dt - rate * p.x / stretch * gx),
                2. * (old_rate - end_rate) * p.y / dt,
                0.,
            ]
        })
        .collect();
    let trial = motion
        .trial_p2_midpoint(
            &model,
            &old,
            Inputs {
                boundary_velocity: &boundary,
                body_force: &body,
            },
            &[],
            Mode::Stokes,
            || false,
        )
        .unwrap();
    for (i, p) in model.nodes_m().iter().enumerate() {
        let exact = [end_rate * p.x, -end_rate * p.y, 0.];
        for (a, b) in trial.state().velocity_m_s()[i].iter().zip(exact) {
            assert!((a - b).abs() < 1e-8);
        }
        let stage = [
            0.5 * (end_rate + old_rate / stretch) * p.x,
            -0.5 * (end_rate + old_rate) * p.y,
            0.,
        ];
        for (a, b) in trial.stage_velocity_m_s()[i].iter().zip(stage) {
            assert!((a - b).abs() < 1e-8);
        }
    }
    assert!(trial.diagnostics().maximum_weak_divergence_m3_s < 1e-10);
    let stage_divergence = 0.5 * old_rate * (1. / stretch - 1.);
    assert!(stage_divergence.abs() > 1e-3);
    assert!(trial.energy_diagnostics().pressure_power_w.abs() < 1e-8);
}

#[test]
fn harmonic_mesh_extension_reproduces_affine_motion_and_checks_work() {
    use hemo_solver_3d::tetra_ale::{Kinematics, Limits};
    use hemo_solver_3d::tetra_harmonic::{Options, extend};
    let mesh = grid(3);
    let exact = |p: &Point3<f64>| {
        [
            0.02 + 0.01 * p.x - 0.005 * p.y,
            -0.003 * p.x + 0.02 * p.z,
            0.004 * p.y,
        ]
    };
    let mut fixed = vec![false; mesh.vertices_m().len()];
    for face in mesh.boundary_faces() {
        for v in face.vertices() {
            fixed[v as usize] = true;
        }
    }
    let prescribed: Vec<_> = mesh
        .vertices_m()
        .iter()
        .enumerate()
        .map(|(i, p)| {
            if fixed[i] {
                exact(p)
            } else {
                [123., 456., 789.]
            }
        })
        .collect();
    let result = extend(&mesh, &prescribed, Options::default(), || false).unwrap();
    for (p, actual) in mesh.vertices_m().iter().zip(&result.displacement_m) {
        for (a, b) in actual.iter().zip(exact(p)) {
            assert!((a - b).abs() < 1e-11, "{a} != {b}");
        }
    }
    assert!(result.iterations.iter().any(|n| *n > 0));
    assert!(result.residual_norm_m2.iter().all(|r| *r < 1e-12));
    Kinematics::new(
        &mesh,
        &result.displacement_m,
        0.1,
        Limits::default(),
        || false,
    )
    .unwrap();
    let nonlinear: Vec<_> = mesh
        .vertices_m()
        .iter()
        .map(|p| [p.x * p.y, p.y * p.z, p.z * p.x])
        .collect();
    let extended = extend(&mesh, &nonlinear, Options::default(), || false).unwrap();
    let mut residual = vec![[0.; 3]; mesh.vertices_m().len()];
    for (cell, geometry) in mesh.cells().iter().zip(mesh.cell_geometry()) {
        let gradients = geometry.basis_gradients_per_meter();
        for component in 0..3 {
            let mut grad = [0.; 3];
            for (&vertex, basis) in cell.iter().zip(gradients) {
                for k in 0..3 {
                    grad[k] += extended.displacement_m[vertex as usize][component] * basis[k];
                }
            }
            for (&vertex, basis) in cell.iter().zip(gradients) {
                residual[vertex as usize][component] +=
                    geometry.volume_m3() * basis.iter().zip(grad).map(|(a, b)| a * b).sum::<f64>();
            }
        }
    }
    for i in 0..fixed.len() {
        if fixed[i] {
            assert_eq!(extended.displacement_m[i], nonlinear[i]);
        } else {
            assert!(residual[i].iter().all(|v| v.abs() < 1e-11));
        }
    }
    assert!(
        extend(
            &mesh,
            &prescribed,
            Options {
                maximum_cell_applications: 1,
                ..Default::default()
            },
            || false
        )
        .is_err()
    );
    assert!(matches!(
        extend(&mesh, &prescribed, Options::default(), || true),
        Err(hemo_core::Error::Cancelled)
    ));
}

#[test]
fn quadratic_ale_matches_endpoint_velocity_and_rejects_hidden_inversion() {
    use hemo_solver_3d::tetra_ale::{Kinematics, Limits};
    let mesh = TetrahedralMesh::new(
        vec![
            Point3::new(0., 0., 0.),
            Point3::new(1., 0., 0.),
            Point3::new(0., 1., 0.),
            Point3::new(0., 0., 1.),
        ],
        vec![[0, 1, 2, 3]],
        Default::default(),
        || false,
    )
    .unwrap();
    let mut delta = vec![[0.; 3]; 4];
    delta[1][0] = 0.1;
    let initial = vec![[0.; 3]; 4];
    let motion =
        Kinematics::new_quadratic(&mesh, &delta, &initial, 1., Limits::default(), 1000, || {
            false
        })
        .unwrap();
    assert!((motion.vertex_velocity_m_s()[1][0] - 0.2).abs() < 1e-15);
    assert!((motion.swept_volume_m3() - 0.1 / 6.).abs() < 1e-14);
    assert!(
        (motion.boundary_face_swept_volume_m3().iter().sum::<f64>() - motion.swept_volume_m3())
            .abs()
            < 1e-14
    );
    for (face, &swept) in mesh
        .boundary_faces()
        .iter()
        .zip(motion.boundary_face_swept_volume_m3())
    {
        let expected = if face.vertices().contains(&1)
            && face.vertices().contains(&2)
            && face.vertices().contains(&3)
        {
            0.1 / 6.
        } else {
            0.
        };
        assert!((swept - expected).abs() < 1e-14);
    }
    assert!(
        (motion.final_volume_m3() - motion.initial_volume_m3() - motion.swept_volume_m3()).abs()
            < 1e-14
    );
    let mut initial_negative = vec![[0.; 3]; 4];
    initial_negative[1][0] = -8.;
    let no_net_motion = vec![[0.; 3]; 4];
    Kinematics::new(&mesh, &no_net_motion, 1., Limits::default(), || false).unwrap();
    assert!(
        Kinematics::new_quadratic(
            &mesh,
            &no_net_motion,
            &initial_negative,
            1.,
            Limits::default(),
            1000,
            || false
        )
        .is_err()
    );
    // x(t)=1-3.6t+3.6t² remains positive but needs subdivision to
    // improve the initial Bernstein lower bound near t=1/2.
    initial_negative[1][0] = -3.6;
    let curved = Kinematics::new_quadratic(
        &mesh,
        &no_net_motion,
        &initial_negative,
        1.,
        Limits::default(),
        1000,
        || false,
    )
    .unwrap();
    assert!(
        curved.minimum_jacobian_ratio() > 0.05 && curved.minimum_jacobian_ratio() <= 0.1 + 1e-12
    );
    assert!(
        Kinematics::new_quadratic(
            &mesh,
            &no_net_motion,
            &initial_negative,
            1.,
            Limits::default(),
            1,
            || false
        )
        .is_err()
    );
    assert!(matches!(
        Kinematics::new_quadratic(&mesh, &delta, &initial, 1., Limits::default(), 1000, || {
            true
        }),
        Err(Error::Cancelled)
    ));
}

#[test]
fn p2_nonlinear_affine_and_rejections() {
    use hemo_solver_3d::tetra_p2::{Inputs, Mode, Model as P2, Options as P2Options};
    use hemo_solver_3d::tetra_stokes::NonlinearOptions;
    let mesh = grid(2);
    let m = P2::new(
        &mesh,
        0,
        P2Options {
            density_kg_m3: 2.,
            dynamic_viscosity_pa_s: 0.3,
            absolute_boundary_flux_tolerance_m3_s: 1e-10,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    let initial = m
        .nodes_m()
        .iter()
        .map(|&p| velocity(p, 0.))
        .collect::<Vec<_>>();
    let old = m.initialize(&initial, 0.).unwrap();
    let boundary = m
        .boundary_nodes()
        .iter()
        .map(|&i| velocity(m.nodes_m()[i], 0.1))
        .collect::<Vec<_>>();
    let force = m
        .nodes_m()
        .iter()
        .map(|&p| {
            let u = velocity(p, 0.1);
            [
                2. * (0.03 + 0.2 * u[1]) + 0.4,
                2. * (-0.02 + 0.1 * u[2]) - 0.2,
                2. * (0.01 - 0.1 * u[0]) + 0.1,
            ]
        })
        .collect::<Vec<_>>();
    let inputs = Inputs {
        boundary_velocity: &boundary,
        body_force: &force,
    };
    let opts = NonlinearOptions {
        absolute_defect_n: 1e-12,
        relative_defect: 1e-10,
        ..Default::default()
    };
    let trial = m
        .trial(&old, 0.1, inputs, Mode::Nonlinear(opts), || false)
        .unwrap();
    for (i, &p) in m.nodes_m().iter().enumerate() {
        for (a, b) in trial.state().velocity_m_s()[i].iter().zip(velocity(p, 0.1)) {
            assert!((a - b).abs() < 1e-8, "node {i} {a} {b}");
        }
    }
    for (i, p) in mesh.vertices_m().iter().enumerate() {
        assert!(
            (trial.state().pressure_pa()[i] - (0.4 * p.x - 0.2 * p.y + 0.1 * p.z)).abs() < 1e-8
        );
    }
    assert!(
        trial.diagnostics().nonlinear_defect_n
            <= opts.absolute_defect_n
                + opts.relative_defect * trial.diagnostics().nonlinear_scale_n
    );
    let strict = NonlinearOptions {
        maximum_solves: 1,
        absolute_defect_n: 1e-30,
        relative_defect: 0.,
        ..Default::default()
    };
    assert!(
        m.trial(&old, 0.1, inputs, Mode::Nonlinear(strict), || false)
            .is_err()
    );
    assert!(matches!(
        m.trial(&old, 0.1, inputs, Mode::Nonlinear(opts), || true),
        Err(Error::Cancelled)
    ));
    assert_eq!(old.time_s(), 0.);
    assert_eq!(old.velocity_m_s(), initial);
}

#[test]
fn p2_rest_sparse_limit_and_late_cancel_are_transactional() {
    use hemo_solver_3d::tetra_p2::{Inputs, Mode, Model as P2, Options as P2Options};
    use hemo_solver_3d::tetra_stokes::SparseOptions;
    let mesh = grid(2);
    let limited = P2::new(
        &mesh,
        0,
        P2Options {
            sparse: SparseOptions {
                maximum_nonzeros: 100,
                ..Default::default()
            },
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    let zero = vec![[0.; 3]; limited.nodes_m().len()];
    let wall = vec![[0.; 3]; limited.boundary_nodes().len()];
    let old = limited.initialize(&zero, 0.).unwrap();
    assert!(matches!(
        limited.trial(
            &old,
            0.1,
            Inputs {
                boundary_velocity: &wall,
                body_force: &zero
            },
            Mode::Stokes,
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert_eq!(old.time_s(), 0.);
    assert_eq!(old.velocity_m_s(), zero);
    let model = P2::new(&mesh, 0, P2Options::default(), || false).unwrap();
    let old = model.initialize(&zero, 0.).unwrap();
    let rest = model
        .trial(
            &old,
            0.1,
            Inputs {
                boundary_velocity: &wall,
                body_force: &zero,
            },
            Mode::Stokes,
            || false,
        )
        .unwrap();
    assert!(
        rest.state()
            .velocity_m_s()
            .iter()
            .flatten()
            .all(|v| *v == 0.)
    );
    let calls = std::cell::Cell::new(0);
    assert!(matches!(
        model.trial(
            &old,
            0.1,
            Inputs {
                boundary_velocity: &wall,
                body_force: &zero
            },
            Mode::Stokes,
            || {
                calls.set(calls.get() + 1);
                calls.get() >= 4
            }
        ),
        Err(Error::Cancelled)
    ));
    assert_eq!(old.time_s(), 0.);
    assert_eq!(old.velocity_m_s(), zero);
}

#[test]
fn p2_mixed_traction_uniform_pressure_and_exact_quadratic_channel() {
    use hemo_solver_3d::tetra_p2::{Inputs, Mode, Model as P2, Options as P2Options};
    use hemo_solver_3d::tetra_stokes::NonlinearOptions;
    let mesh = grid(2);
    let opts = P2Options {
        density_kg_m3: 1.,
        dynamic_viscosity_pa_s: 0.1,
        absolute_boundary_flux_tolerance_m3_s: 1e-10,
        ..Default::default()
    };
    let outlet = outlet_faces(&mesh);
    let model = P2::new(&mesh, 0, opts, || false)
        .unwrap()
        .with_traction_faces(&outlet, || false)
        .unwrap();
    let zero = vec![[0.; 3]; model.nodes_m().len()];
    let old = model.initialize(&zero, 0.).unwrap();
    let wall = vec![[0.; 3]; model.boundary_nodes().len()];
    let traction = vec![[-2.3, 0., 0.]; outlet.len()];
    let rest = model
        .trial_with_traction(
            &old,
            0.1,
            Inputs {
                boundary_velocity: &wall,
                body_force: &zero,
            },
            &traction,
            Mode::Stokes,
            || false,
        )
        .unwrap();
    assert!(
        rest.state()
            .velocity_m_s()
            .iter()
            .flatten()
            .all(|u| u.abs() < 1e-8)
    );
    assert!(
        rest.state()
            .pressure_pa()
            .iter()
            .all(|p| (p - 2.3).abs() < 1e-7)
    );
    assert!(
        rest.diagnostics().boundary_flux_m3_s.abs()
            <= rest.diagnostics().boundary_flux_tolerance_m3_s
    );
    // The nonzero z traction checks the viscous tangential component.
    let initial = model
        .nodes_m()
        .iter()
        .map(|&p| velocity(p, 0.))
        .collect::<Vec<_>>();
    let affine_old = model.initialize(&initial, 0.).unwrap();
    let affine_boundary = model
        .boundary_nodes()
        .iter()
        .map(|&i| velocity(model.nodes_m()[i], 0.1))
        .collect::<Vec<_>>();
    let affine_force = model
        .nodes_m()
        .iter()
        .map(|&p| {
            let u = velocity(p, 0.1);
            [
                0.03 + 0.2 * u[1] + 0.4,
                -0.02 + 0.1 * u[2],
                0.01 - 0.1 * u[0],
            ]
        })
        .collect::<Vec<_>>();
    let affine_traction = vec![[-0.4, 0., -0.01]; outlet.len()];
    let affine = model
        .trial_with_traction(
            &affine_old,
            0.1,
            Inputs {
                boundary_velocity: &affine_boundary,
                body_force: &affine_force,
            },
            &affine_traction,
            Mode::Nonlinear(NonlinearOptions {
                absolute_defect_n: 1e-12,
                relative_defect: 1e-10,
                ..Default::default()
            }),
            || false,
        )
        .unwrap();
    for (i, &p) in model.nodes_m().iter().enumerate() {
        for (u, expected) in affine.state().velocity_m_s()[i]
            .iter()
            .zip(velocity(p, 0.1))
        {
            assert!((u - expected).abs() < 1e-8);
        }
    }
    for (i, p) in mesh.vertices_m().iter().enumerate() {
        assert!((affine.state().pressure_pa()[i] - 0.4 * p.x).abs() < 1e-8);
    }

    let ends = mesh
        .boundary_faces()
        .iter()
        .enumerate()
        .filter_map(|(i, f)| (f.outward_normal()[0].abs() > 0.99).then_some(i))
        .collect::<Vec<_>>();
    let channel = P2::new(&mesh, 0, opts, || false)
        .unwrap()
        .with_traction_faces(&ends, || false)
        .unwrap();
    let exact = |p: Point3<f64>| [p.y * (1. - p.y), 0., 0.];
    let initial = channel
        .nodes_m()
        .iter()
        .map(|&p| exact(p))
        .collect::<Vec<_>>();
    let old = channel.initialize(&initial, 0.).unwrap();
    let boundary = channel
        .boundary_nodes()
        .iter()
        .map(|&i| exact(channel.nodes_m()[i]))
        .collect::<Vec<_>>();
    let force = vec![[0.; 3]; initial.len()];
    let tr = ends
        .iter()
        .map(|&i| {
            if mesh.boundary_faces()[i].outward_normal()[0] < 0. {
                [0.2, 0., 0.]
            } else {
                [0.; 3]
            }
        })
        .collect::<Vec<_>>();
    let inputs = Inputs {
        boundary_velocity: &boundary,
        body_force: &force,
    };
    for mode in [
        Mode::Stokes,
        Mode::Nonlinear(NonlinearOptions {
            absolute_defect_n: 1e-12,
            relative_defect: 1e-10,
            ..Default::default()
        }),
    ] {
        let trial = channel
            .trial_with_traction(&old, 0.1, inputs, &tr, mode, || false)
            .unwrap();
        for (i, &p) in channel.nodes_m().iter().enumerate() {
            for (a, b) in trial.state().velocity_m_s()[i].iter().zip(exact(p)) {
                assert!((a - b).abs() < 1e-8, "node {i} {a} vs {b}");
            }
        }
        for (i, p) in mesh.vertices_m().iter().enumerate() {
            let expected = 0.2 * (1. - p.x);
            assert!(
                (trial.state().pressure_pa()[i] - expected).abs() < 1e-8,
                "node {i} {} vs {expected}",
                trial.state().pressure_pa()[i]
            );
        }
        let mut flow = 0.;
        for &i in &ends {
            let f = &mesh.boundary_faces()[i];
            if f.outward_normal()[0] > 0.99 {
                let v = f.vertices();
                for (a, b) in [(0, 1), (0, 2), (1, 2)] {
                    let p = (mesh.vertices_m()[v[a] as usize]
                        + mesh.vertices_m()[v[b] as usize].coords)
                        / 2.;
                    let node = channel
                        .nodes_m()
                        .iter()
                        .position(|x| (*x - p).norm() < 1e-12)
                        .unwrap();
                    flow += f.area_m2() * trial.state().velocity_m_s()[node][0] / 3.;
                }
            }
        }
        assert!((flow - 1. / 6.).abs() < 1e-9);
        assert!(
            trial.diagnostics().boundary_flux_m3_s.abs()
                <= trial.diagnostics().boundary_flux_tolerance_m3_s
        );
        assert!(trial.diagnostics().maximum_weak_divergence_m3_s < 1e-10);
    }
}

#[test]
fn p2_traction_selection_rejections_and_rollback() {
    use hemo_solver_3d::tetra_p2::{Inputs, Mode, Model as P2, Options as P2Options};
    let mesh = grid(2);
    let faces = outlet_faces(&mesh);
    let make = || P2::new(&mesh, 0, P2Options::default(), || false).unwrap();
    assert!(make().with_traction_faces(&[], || false).is_err());
    assert!(
        make()
            .with_traction_faces(&[faces[0], faces[0]], || false)
            .is_err()
    );
    assert!(
        make()
            .with_traction_faces(&[mesh.boundary_faces().len()], || false)
            .is_err()
    );
    // A single triangle's edges touch prescribed neighboring faces.
    assert!(make().with_traction_faces(&[faces[0]], || false).is_err());
    assert!(matches!(
        make().with_traction_faces(&faces, || true),
        Err(Error::Cancelled)
    ));
    let m = make().with_traction_faces(&faces, || false).unwrap();
    let zero = vec![[0.; 3]; m.nodes_m().len()];
    let old = m.initialize(&zero, 0.).unwrap();
    let wall = vec![[0.; 3]; m.boundary_nodes().len()];
    let traction = vec![[0.; 3]; faces.len()];
    let inputs = Inputs {
        boundary_velocity: &wall,
        body_force: &zero,
    };
    assert!(m.trial(&old, 0.1, inputs, Mode::Stokes, || false).is_err());
    assert!(
        m.trial_with_traction(
            &old,
            0.1,
            inputs,
            &traction[..traction.len() - 1],
            Mode::Stokes,
            || false
        )
        .is_err()
    );
    let mut invalid = traction.clone();
    invalid[0][0] = f64::NAN;
    assert!(
        m.trial_with_traction(&old, 0.1, inputs, &invalid, Mode::Stokes, || false)
            .is_err()
    );
    let calls = std::cell::Cell::new(0);
    assert!(matches!(
        m.trial_with_traction(&old, 0.1, inputs, &traction, Mode::Stokes, || {
            calls.set(calls.get() + 1);
            calls.get() >= 5
        }),
        Err(Error::Cancelled)
    ));
    assert_eq!(old.time_s(), 0.);
    assert_eq!(old.velocity_m_s(), zero);
}

#[test]
fn p2_mixed_traction_no_slip_square_duct_refines() {
    use hemo_solver_3d::tetra_p2::{Inputs, Mode, Model as P2, Options as P2Options};
    let pi = std::f64::consts::PI;
    let gradient = 0.2;
    let mu = 0.1;
    let exact = |p: Point3<f64>| {
        let series = (1..=81)
            .step_by(2)
            .map(|n| {
                let n = n as f64;
                (n * pi * p.y).sin() * (1. - (n * pi * (p.z - 0.5)).cosh() / (n * pi / 2.).cosh())
                    / n.powi(3)
            })
            .sum::<f64>();
        [4. * gradient / (mu * pi.powi(3)) * series, 0., 0.]
    };
    let exact_flow = 8. * gradient / (mu * pi.powi(4))
        * (1..=81)
            .step_by(2)
            .map(|n| {
                let n = n as f64;
                (1. - 2. * (n * pi / 2.).tanh() / (n * pi)) / n.powi(4)
            })
            .sum::<f64>();
    let mut flow_errors = Vec::new();
    let mut pressure_errors = Vec::new();
    for n in [2, 3, 4] {
        let mesh = grid(n);
        let ends = mesh
            .boundary_faces()
            .iter()
            .enumerate()
            .filter_map(|(i, f)| (f.outward_normal()[0].abs() > 0.99).then_some(i))
            .collect::<Vec<_>>();
        let model = P2::new(
            &mesh,
            0,
            P2Options {
                density_kg_m3: 1.,
                dynamic_viscosity_pa_s: mu,
                absolute_boundary_flux_tolerance_m3_s: 1e-10,
                ..Default::default()
            },
            || false,
        )
        .unwrap()
        .with_traction_faces(&ends, || false)
        .unwrap();
        let initial = model
            .nodes_m()
            .iter()
            .map(|&p| exact(p))
            .collect::<Vec<_>>();
        let old = model.initialize(&initial, 0.).unwrap();
        let wall = vec![[0.; 3]; model.boundary_nodes().len()];
        let force = vec![[0.; 3]; initial.len()];
        let traction = ends
            .iter()
            .map(|&i| {
                if mesh.boundary_faces()[i].outward_normal()[0] < 0. {
                    [gradient, 0., 0.]
                } else {
                    [0.; 3]
                }
            })
            .collect::<Vec<_>>();
        let t = model
            .trial_with_traction(
                &old,
                1000.,
                Inputs {
                    boundary_velocity: &wall,
                    body_force: &force,
                },
                &traction,
                Mode::Stokes,
                || false,
            )
            .unwrap();
        let mut q = 0.;
        for &i in &ends {
            let face = &mesh.boundary_faces()[i];
            if face.outward_normal()[0] > 0.99 {
                let v = face.vertices();
                for (a, b) in [(0, 1), (0, 2), (1, 2)] {
                    let p = (mesh.vertices_m()[v[a] as usize]
                        + mesh.vertices_m()[v[b] as usize].coords)
                        / 2.;
                    let node = model
                        .nodes_m()
                        .iter()
                        .position(|x| (*x - p).norm() < 1e-12)
                        .unwrap();
                    q += face.area_m2() * t.state().velocity_m_s()[node][0] / 3.;
                }
            }
        }
        let mut pe = 0.;
        let mut ps = 0.;
        for (i, p) in mesh.vertices_m().iter().enumerate() {
            let reference = gradient * (1. - p.x);
            pe += (t.state().pressure_pa()[i] - reference).powi(2);
            ps += reference.powi(2);
        }
        flow_errors.push((q - exact_flow).abs() / exact_flow);
        pressure_errors.push((pe / ps).sqrt());
        assert!(t.diagnostics().maximum_weak_divergence_m3_s < 1e-10);
        assert!(
            t.diagnostics().boundary_flux_m3_s.abs()
                <= t.diagnostics().boundary_flux_tolerance_m3_s
        );
    }
    eprintln!(
        "square duct flow errors {flow_errors:?}, pressure errors {pressure_errors:?}, exact Q {exact_flow}"
    );
    assert!(
        flow_errors[2] < flow_errors[1]
            && flow_errors[1] < flow_errors[0]
            && flow_errors[2] < 0.1
            && pressure_errors[2] < 0.1
    );
}

#[test]
fn ale_geometry_rejects_intermediate_inversion_and_certifies_swept_volume() {
    use hemo_solver_3d::tetra_ale::{Kinematics, Limits};
    let mesh = grid(2);
    let dt = 0.1;
    let expansion = mesh
        .vertices_m()
        .iter()
        .map(|p| [0.2 * p.x, 0.1 * p.y, -0.05 * p.z])
        .collect::<Vec<_>>();
    let step = Kinematics::new(&mesh, &expansion, dt, Limits::default(), || false).unwrap();
    let expected = 1.2 * 1.1 * 0.95;
    assert!((step.final_volume_m3() - expected).abs() < 1e-12);
    assert!(
        (step.final_volume_m3() - step.initial_volume_m3() - step.swept_volume_m3()).abs() < 1e-12
    );
    assert!((step.swept_volume_m3() - (expected - 1.)).abs() < 1e-12);
    assert!(step.minimum_jacobian_ratio() > 0.99);
    // Both endpoint determinants are positive, but the path crosses two zeroes.
    let inverted = mesh
        .vertices_m()
        .iter()
        .map(|p| [-4. * p.x, -2. * p.y, 0.])
        .collect::<Vec<_>>();
    assert!(Kinematics::new(&mesh, &inverted, dt, Limits::default(), || false).is_err());
    assert!(matches!(
        Kinematics::new(&mesh, &expansion, dt, Limits::default(), || true),
        Err(Error::Cancelled)
    ));
    assert!(
        (mesh
            .cell_geometry()
            .iter()
            .map(|g| g.volume_m3())
            .sum::<f64>()
            - 1.)
            .abs()
            < 1e-12
    );
}

#[test]
fn ale_translating_and_moving_shear_no_slip_fields() {
    use hemo_solver_3d::tetra_ale::{Kinematics, Limits};
    use hemo_solver_3d::tetra_p2::{Inputs, Mode, Model as P2, Options as P2Options};
    use hemo_solver_3d::tetra_stokes::NonlinearOptions;
    let mesh = grid(2);
    let dt = 0.1;
    for shear in [false, true] {
        let displacement = mesh
            .vertices_m()
            .iter()
            .map(|p| {
                if shear {
                    [0.02 * p.y, 0., 0.]
                } else {
                    [0.02, -0.01, 0.03]
                }
            })
            .collect::<Vec<_>>();
        let step = Kinematics::new(&mesh, &displacement, dt, Limits::default(), || false).unwrap();
        assert!(
            (step.final_volume_m3() - 1.).abs() < 1e-12 && step.swept_volume_m3().abs() < 1e-12
        );
        let model = P2::new(
            step.endpoint_mesh(),
            0,
            P2Options {
                density_kg_m3: 2.,
                dynamic_viscosity_pa_s: 0.3,
                absolute_boundary_flux_tolerance_m3_s: 1e-10,
                ..Default::default()
            },
            || false,
        )
        .unwrap();
        let w = step.p2_mesh_velocity(&model, || false).unwrap();
        let source_model = P2::new(
            &mesh,
            0,
            P2Options {
                density_kg_m3: 2.,
                dynamic_viscosity_pa_s: 0.3,
                ..Default::default()
            },
            || false,
        )
        .unwrap();
        let source_values = source_model
            .nodes_m()
            .iter()
            .map(|p| {
                if shear {
                    [0.2 * p.y, 0., 0.]
                } else {
                    [0.2, -0.1, 0.3]
                }
            })
            .collect::<Vec<_>>();
        let source = source_model.initialize(&source_values, 0.).unwrap();
        let mapped = step.map_old_p2_velocity(&source, &model, || false).unwrap();
        for (a, b) in mapped.iter().flatten().zip(w.iter().flatten()) {
            assert!((a - b).abs() < 1e-14);
        }
        assert!(
            step.map_old_p2_velocity(&source, &source_model, || false)
                .is_err()
        );
        let old = model.initialize(&mapped, 0.).unwrap();
        let boundary = model
            .boundary_nodes()
            .iter()
            .map(|&i| w[i])
            .collect::<Vec<_>>();
        let force = vec![[0.; 3]; w.len()];
        for mode in [
            Mode::Stokes,
            Mode::Lagged,
            Mode::Nonlinear(NonlinearOptions {
                absolute_defect_n: 1e-12,
                relative_defect: 1e-10,
                ..Default::default()
            }),
        ] {
            let t = step
                .trial_p2(
                    &model,
                    &source,
                    Inputs {
                        boundary_velocity: &boundary,
                        body_force: &force,
                    },
                    &[],
                    mode,
                    || false,
                )
                .unwrap();
            for (a, b) in t
                .state()
                .velocity_m_s()
                .iter()
                .flatten()
                .zip(w.iter().flatten())
            {
                assert!((a - b).abs() < 1e-8);
            }
            assert!(t.state().pressure_pa().iter().all(|p| p.abs() < 1e-8));
            assert!(t.diagnostics().maximum_weak_divergence_m3_s < 1e-10);
        }
        assert_eq!(old.time_s(), 0.);
    }
}

#[test]
fn p2_ale_stokes_warm_start_preserves_solution_and_rejects_bad_hints() {
    use hemo_solver_3d::{
        tetra_ale::{Kinematics, Limits},
        tetra_p2::{
            BoundaryTraction, Inputs, LinearGuess, Mode, Model as P2, Options as P2Options,
        },
    };
    let mesh = grid(2);
    let ports: Vec<_> = mesh
        .boundary_faces()
        .iter()
        .enumerate()
        .filter_map(|(i, f)| {
            [0., 1.]
                .into_iter()
                .any(|x| {
                    f.vertices()
                        .iter()
                        .all(|&v| mesh.vertices_m()[v as usize].x == x)
                })
                .then_some(i)
        })
        .collect();
    let options = P2Options {
        density_kg_m3: 1.,
        dynamic_viscosity_pa_s: 0.1,
        absolute_boundary_flux_tolerance_m3_s: 1e-9,
        ..Default::default()
    };
    let old_model = P2::new(&mesh, 0, options, || false)
        .unwrap()
        .with_traction_faces(&ports, || false)
        .unwrap();
    let zero = vec![[0.; 3]; old_model.nodes_m().len()];
    let old = old_model.initialize(&zero, 0.).unwrap();
    let make_motion = |amplitude: f64| {
        let displacement: Vec<_> = mesh
            .vertices_m()
            .iter()
            .map(|p| [amplitude * p.y, 0., 0.])
            .collect();
        Kinematics::new(&mesh, &displacement, 0.1, Limits::default(), || false).unwrap()
    };
    let first_motion = make_motion(0.01);
    let first_model = P2::new(first_motion.endpoint_mesh(), 0, options, || false)
        .unwrap()
        .with_traction_faces(&ports, || false)
        .unwrap();
    let first_mesh_velocity = first_motion
        .p2_mesh_velocity(&first_model, || false)
        .unwrap();
    let first_boundary: Vec<_> = first_model
        .boundary_nodes()
        .iter()
        .map(|&i| first_mesh_velocity[i])
        .collect();
    let first_traction: Vec<_> = ports
        .iter()
        .map(|&i| {
            let f = &first_motion.endpoint_mesh().boundary_faces()[i];
            let p = if f.outward_normal()[0] < 0. { 0.2 } else { 0. };
            f.outward_normal().map(|n| -p * n)
        })
        .collect();
    let first = first_motion
        .trial_p2(
            &first_model,
            &old,
            Inputs {
                boundary_velocity: &first_boundary,
                body_force: &zero,
            },
            &first_traction,
            Mode::Stokes,
            || false,
        )
        .unwrap();
    let second_motion = make_motion(0.011);
    let second_model = P2::new(second_motion.endpoint_mesh(), 0, options, || false)
        .unwrap()
        .with_traction_faces(&ports, || false)
        .unwrap();
    let second_mesh_velocity = second_motion
        .p2_mesh_velocity(&second_model, || false)
        .unwrap();
    let second_boundary: Vec<_> = second_model
        .boundary_nodes()
        .iter()
        .map(|&i| second_mesh_velocity[i])
        .collect();
    let second_traction: Vec<_> = ports
        .iter()
        .map(|&i| {
            let f = &second_motion.endpoint_mesh().boundary_faces()[i];
            let p = if f.outward_normal()[0] < 0. { 0.2 } else { 0. };
            f.outward_normal().map(|n| -p * n)
        })
        .collect();
    let inputs = Inputs {
        boundary_velocity: &second_boundary,
        body_force: &zero,
    };
    let cold = second_motion
        .trial_p2(
            &second_model,
            &old,
            inputs,
            &second_traction,
            Mode::Stokes,
            || false,
        )
        .unwrap();
    let warm = second_motion
        .trial_p2_stokes_with_initial_guess(
            &second_model,
            &old,
            inputs,
            BoundaryTraction::Constant(&second_traction),
            LinearGuess {
                velocity_m_s: first.state().velocity_m_s(),
                pressure_pa: first.state().pressure_pa(),
            },
            || false,
        )
        .unwrap();
    let exact = second_motion
        .trial_p2_stokes_with_initial_guess(
            &second_model,
            &old,
            inputs,
            BoundaryTraction::Constant(&second_traction),
            LinearGuess {
                velocity_m_s: cold.state().velocity_m_s(),
                pressure_pa: cold.state().pressure_pa(),
            },
            || false,
        )
        .unwrap();
    assert!(
        warm.state()
            .velocity_m_s()
            .iter()
            .flatten()
            .zip(cold.state().velocity_m_s().iter().flatten())
            .all(|(a, b)| (a - b).abs() < 1e-7)
    );
    assert!(
        warm.state()
            .pressure_pa()
            .iter()
            .zip(cold.state().pressure_pa())
            .all(|(a, b)| (a - b).abs() < 1e-7)
    );
    assert!(warm.diagnostics().relative_algebraic_residual < 1e-10);
    assert_eq!(exact.diagnostics().sparse_iterations, 0);
    println!(
        "cold_iterations={} warm_iterations={} exact_iterations={}",
        cold.diagnostics().sparse_iterations,
        warm.diagnostics().sparse_iterations,
        exact.diagnostics().sparse_iterations
    );
    assert!(matches!(
        second_motion.trial_p2_stokes_with_initial_guess(
            &second_model,
            &old,
            inputs,
            BoundaryTraction::Constant(&second_traction),
            LinearGuess {
                velocity_m_s: &zero[..1],
                pressure_pa: cold.state().pressure_pa()
            },
            || false
        ),
        Err(Error::InvalidInput("P2 trial inputs"))
    ));
    let mut invalid_pressure = cold.state().pressure_pa().to_vec();
    invalid_pressure[0] = f64::NAN;
    assert!(matches!(
        second_motion.trial_p2_stokes_with_initial_guess(
            &second_model,
            &old,
            inputs,
            BoundaryTraction::Constant(&second_traction),
            LinearGuess {
                velocity_m_s: &zero,
                pressure_pa: &invalid_pressure
            },
            || false
        ),
        Err(Error::InvalidInput("P2 trial inputs"))
    ));
    assert!(matches!(
        second_motion.trial_p2_stokes_with_initial_guess(
            &second_model,
            &old,
            inputs,
            BoundaryTraction::Constant(&second_traction),
            LinearGuess {
                velocity_m_s: &zero,
                pressure_pa: cold.state().pressure_pa()
            },
            || true
        ),
        Err(Error::Cancelled)
    ));
    assert_eq!(old.time_s(), 0.);
    assert!(old.velocity_m_s().iter().flatten().all(|v| *v == 0.));
}

#[test]
fn ale_expanding_open_domain_matches_affine_nonlinear_solution() {
    use hemo_solver_3d::tetra_ale::{Kinematics, Limits};
    use hemo_solver_3d::tetra_p2::{AleInputs, Inputs, Mode, Model as P2, Options as P2Options};
    use hemo_solver_3d::tetra_stokes::NonlinearOptions;
    let mesh = grid(2);
    let dt = 0.1;
    let rate = 0.2;
    let displacement = mesh
        .vertices_m()
        .iter()
        .map(|p| [rate * dt * p.x, 0., 0.])
        .collect::<Vec<_>>();
    let step = Kinematics::new(&mesh, &displacement, dt, Limits::default(), || false).unwrap();
    assert!(
        (step.final_volume_m3() - 1.02).abs() < 1e-12
            && (step.swept_volume_m3() - 0.02).abs() < 1e-12
    );
    let opts = P2Options {
        density_kg_m3: 2.,
        dynamic_viscosity_pa_s: 0.3,
        absolute_boundary_flux_tolerance_m3_s: 1e-10,
        ..Default::default()
    };
    let old_model = P2::new(&mesh, 0, opts, || false).unwrap();
    let all = (0..step.endpoint_mesh().boundary_faces().len()).collect::<Vec<_>>();
    let model = P2::new(step.endpoint_mesh(), 0, opts, || false)
        .unwrap()
        .with_traction_faces(&all, || false)
        .unwrap();
    let w = step.p2_mesh_velocity(&model, || false).unwrap();
    let alpha = rate / (1. + rate * dt);
    let old_values = old_model
        .nodes_m()
        .iter()
        .map(|p| [rate * p.x, -rate * p.y, 0.])
        .collect::<Vec<_>>();
    let source = old_model.initialize(&old_values, 0.).unwrap();
    let mapped = step.map_old_p2_velocity(&source, &model, || false).unwrap();
    let old = model.initialize(&mapped, 0.).unwrap();
    let force = model
        .nodes_m()
        .iter()
        .map(|p| {
            [
                0.,
                2. * ((rate - alpha) * p.y / dt + alpha * alpha * p.y),
                0.,
            ]
        })
        .collect::<Vec<_>>();
    let traction = all
        .iter()
        .map(|&i| {
            let n = step.endpoint_mesh().boundary_faces()[i].outward_normal();
            [0.3 * alpha * n[0], -0.3 * alpha * n[1], 0.]
        })
        .collect::<Vec<_>>();
    let config = NonlinearOptions {
        absolute_defect_n: 1e-12,
        relative_defect: 1e-10,
        ..Default::default()
    };
    let t = step
        .trial_p2(
            &model,
            &source,
            Inputs {
                boundary_velocity: &[],
                body_force: &force,
            },
            &traction,
            Mode::Nonlinear(config),
            || false,
        )
        .unwrap();
    for (i, p) in model.nodes_m().iter().enumerate() {
        let exact = [alpha * p.x, -alpha * p.y, 0.];
        for (a, b) in t.state().velocity_m_s()[i].iter().zip(exact) {
            assert!((a - b).abs() < 1e-8, "node {i}: {a} vs {b}");
        }
    }
    assert!(t.state().pressure_pa().iter().all(|p| p.abs() < 1e-8));
    assert!(t.diagnostics().maximum_weak_divergence_m3_s < 1e-10);
    assert!(
        t.diagnostics().boundary_flux_m3_s.abs() <= t.diagnostics().boundary_flux_tolerance_m3_s
    );
    let mesh_state = model.initialize(&w, 0.).unwrap();
    let fluid_flux = all
        .iter()
        .map(|&i| model.boundary_face_flux_m3_s(t.state(), i).unwrap())
        .sum::<f64>();
    let mesh_flux = all
        .iter()
        .map(|&i| model.boundary_face_flux_m3_s(&mesh_state, i).unwrap())
        .sum::<f64>();
    assert!(
        (step.final_volume_m3() - step.initial_volume_m3() + dt * (fluid_flux - mesh_flux)).abs()
            < 1e-10
    );
    let wrong_mesh_velocity = vec![[0.; 3]; w.len()];
    let without_ale = model
        .trial_ale(
            &old,
            dt,
            Inputs {
                boundary_velocity: &[],
                body_force: &force,
            },
            AleInputs {
                traction: &traction,
                mesh_velocity: &wrong_mesh_velocity,
            },
            Mode::Nonlinear(config),
            || false,
        )
        .unwrap();
    let error = without_ale
        .state()
        .velocity_m_s()
        .iter()
        .flatten()
        .zip(t.state().velocity_m_s().iter().flatten())
        .map(|(a, b)| (a - b).abs())
        .fold(0f64, f64::max);
    assert!(
        error > 1e-6,
        "ALE correction must affect the expanding case"
    );
    assert_eq!(old.time_s(), 0.);
}

#[test]
fn ale_zero_motion_matches_fixed_mesh_and_rejects_invalid_velocity() {
    use hemo_solver_3d::tetra_ale::{Kinematics, Limits};
    use hemo_solver_3d::tetra_p2::{AleInputs, Inputs, Mode, Model as P2, Options as P2Options};
    let mesh = grid(2);
    let displacement = vec![[0.; 3]; mesh.vertices_m().len()];
    let step = Kinematics::new(&mesh, &displacement, 0.1, Limits::default(), || false).unwrap();
    let model = P2::new(
        step.endpoint_mesh(),
        0,
        P2Options {
            density_kg_m3: 2.,
            dynamic_viscosity_pa_s: 0.3,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    let w = step.p2_mesh_velocity(&model, || false).unwrap();
    let initial = model
        .nodes_m()
        .iter()
        .map(|&p| velocity(p, 0.))
        .collect::<Vec<_>>();
    let old = model.initialize(&initial, 0.).unwrap();
    let boundary = model
        .boundary_nodes()
        .iter()
        .map(|&i| velocity(model.nodes_m()[i], 0.1))
        .collect::<Vec<_>>();
    let force = vec![[0.46, -0.24, 0.12]; initial.len()];
    let inputs = Inputs {
        boundary_velocity: &boundary,
        body_force: &force,
    };
    let a = model
        .trial(&old, 0.1, inputs, Mode::Stokes, || false)
        .unwrap();
    let b = model
        .trial_ale(
            &old,
            0.1,
            inputs,
            AleInputs {
                traction: &[],
                mesh_velocity: &w,
            },
            Mode::Stokes,
            || false,
        )
        .unwrap();
    assert_eq!(a.state().velocity_m_s(), b.state().velocity_m_s());
    assert_eq!(a.state().pressure_pa(), b.state().pressure_pa());
    assert!(
        model
            .trial_ale(
                &old,
                0.1,
                inputs,
                AleInputs {
                    traction: &[],
                    mesh_velocity: &w[..w.len() - 1]
                },
                Mode::Stokes,
                || false
            )
            .is_err()
    );
    assert!(matches!(
        model.trial_ale(
            &old,
            0.1,
            inputs,
            AleInputs {
                traction: &[],
                mesh_velocity: &w
            },
            Mode::Stokes,
            || true
        ),
        Err(Error::Cancelled)
    ));
    assert_eq!(old.time_s(), 0.);
    assert_eq!(old.velocity_m_s(), initial);
}
#[test]
fn affine_manufactured_transient_velocity_and_pressure() {
    let mesh = grid(2);
    let options = Options {
        density_kg_m3: 2.,
        dynamic_viscosity_pa_s: 0.3,
        stabilization_factor: 0.05,
        ..Default::default()
    };
    let model = Model::new(&mesh, 0, options, || false).unwrap();
    let old_v = mesh
        .vertices_m()
        .iter()
        .map(|&p| velocity(p, 0.))
        .collect::<Vec<_>>();
    let old = model.initialize(&old_v, 0.).unwrap();
    let dt = 0.1;
    let boundary = model
        .boundary_vertices()
        .iter()
        .map(|&i| velocity(mesh.vertices_m()[i], dt))
        .collect::<Vec<_>>();
    let force = vec![[0.4 + 2. * 0.03, -0.2 - 2. * 0.02, 0.1 + 2. * 0.01]; mesh.vertices_m().len()];
    let trial = model.trial(&old, dt, &boundary, &force, || false).unwrap();
    let d = trial.diagnostics();
    assert!(d.relative_algebraic_residual < 1e-11, "{d:?}");
    assert!(d.maximum_cell_divergence_per_s < 1e-10, "{d:?}");
    for (i, p) in mesh.vertices_m().iter().enumerate() {
        let u = trial.state().velocity_m_s()[i];
        let expected = velocity(*p, dt);
        for k in 0..3 {
            assert!(
                (u[k] - expected[k]).abs() < 1e-9,
                "velocity {i} {u:?} {expected:?}"
            );
        }
        let expected_p = 0.4 * p.x - 0.2 * p.y + 0.1 * p.z;
        assert!(
            (trial.state().pressure_pa()[i] - expected_p).abs() < 1e-8,
            "pressure {i}: {} vs {expected_p}",
            trial.state().pressure_pa()[i]
        );
    }
    let other = Model::new(&mesh, mesh.vertices_m().len() - 1, options, || false).unwrap();
    let other_old = other.initialize(&old_v, 0.).unwrap();
    let shifted = other
        .trial(&other_old, dt, &boundary, &force, || false)
        .unwrap();
    for (i, u) in shifted.state().velocity_m_s().iter().enumerate() {
        for (a, b) in u.iter().zip(trial.state().velocity_m_s()[i]) {
            assert!((a - b).abs() < 1e-9);
        }
        assert!(
            (shifted.state().pressure_pa()[i] - trial.state().pressure_pa()[i] + 0.3).abs() < 1e-8
        );
    }
    assert_eq!(old.time_s(), 0.);
    assert_eq!(trial.commit().time_s(), dt);
}
#[test]
fn rest_and_rejections_preserve_state() {
    let mesh = grid(2);
    let m = Model::new(&mesh, 0, Options::default(), || false).unwrap();
    let other = Model::new(&mesh, 0, Options::default(), || false).unwrap();
    let zero = vec![[0.; 3]; mesh.vertices_m().len()];
    let old = m.initialize(&zero, 0.).unwrap();
    let boundary = vec![[0.; 3]; m.boundary_vertices().len()];
    let trial = m.trial(&old, 0.1, &boundary, &zero, || false).unwrap();
    assert!(
        trial
            .state()
            .velocity_m_s()
            .iter()
            .flatten()
            .all(|v| *v == 0.)
    );
    assert!(trial.state().pressure_pa().iter().all(|v| *v == 0.));
    assert!(matches!(
        other.trial(&old, 0.1, &boundary, &zero, || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        m.trial(&old, 0.1, &boundary, &zero, || true),
        Err(Error::Cancelled)
    ));
    let mut bad = boundary.clone();
    for (i, &v) in m.boundary_vertices().iter().enumerate() {
        bad[i] = [mesh.vertices_m()[v].x, 0., 0.];
    }
    assert!(matches!(
        m.trial(&old, 0.1, &bad, &zero, || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(m.trial(&old, 0., &boundary, &zero, || false).is_err());
    assert_eq!(old.time_s(), 0.);
    assert_eq!(old.velocity_m_s(), zero);
}

#[test]
fn strict_residual_and_late_cancellation_do_not_commit() {
    use std::cell::Cell;
    let mesh = grid(2);
    let options = Options {
        density_kg_m3: 2.,
        dynamic_viscosity_pa_s: 0.3,
        maximum_relative_algebraic_residual: 1e-30,
        ..Default::default()
    };
    let model = Model::new(&mesh, 0, options, || false).unwrap();
    let u = mesh
        .vertices_m()
        .iter()
        .map(|&p| velocity(p, 0.))
        .collect::<Vec<_>>();
    let old = model.initialize(&u, 0.).unwrap();
    let bv = model
        .boundary_vertices()
        .iter()
        .map(|&i| velocity(mesh.vertices_m()[i], 0.1))
        .collect::<Vec<_>>();
    let force = vec![[0.46, -0.24, 0.12]; u.len()];
    assert!(matches!(
        model.trial(&old, 0.1, &bv, &force, || false),
        Err(Error::Numerical(_))
    ));
    let calls = Cell::new(0);
    let result = model.trial(&old, 0.1, &bv, &force, || {
        calls.set(calls.get() + 1);
        calls.get() >= 4
    });
    assert!(matches!(result, Err(Error::Cancelled)));
    assert_eq!(old.time_s(), 0.);
    assert_eq!(old.velocity_m_s(), u);
}

#[test]
fn grad_div_requires_mini_and_finite_positive_coefficient() {
    let mesh = grid(2);
    assert!(
        Model::new(&mesh, 0, Options::default(), || false)
            .unwrap()
            .with_grad_div(1.)
            .is_err()
    );
    for value in [0., -1., f64::NAN, f64::INFINITY] {
        assert!(
            Model::new(&mesh, 0, Options::default(), || false)
                .unwrap()
                .with_mini()
                .with_grad_div(value)
                .is_err()
        );
    }
}

#[test]
fn mini_affine_solution_and_bubble_state_survive_multiple_steps() {
    let mesh = grid(2);
    let opt = Options {
        density_kg_m3: 2.,
        dynamic_viscosity_pa_s: 0.3,
        ..Default::default()
    };
    let model = Model::new(&mesh, 0, opt, || false).unwrap().with_mini();
    let initial = mesh
        .vertices_m()
        .iter()
        .map(|&p| velocity(p, 0.))
        .collect::<Vec<_>>();
    let mut state = model.initialize(&initial, 0.).unwrap();
    let force = vec![[0.46, -0.24, 0.12]; initial.len()];
    for step in 1..=2 {
        let time = step as f64 * 0.1;
        let boundary = model
            .boundary_vertices()
            .iter()
            .map(|&i| velocity(mesh.vertices_m()[i], time))
            .collect::<Vec<_>>();
        let trial = model
            .trial(&state, 0.1, &boundary, &force, || false)
            .unwrap();
        assert!(trial.diagnostics().maximum_weak_divergence_m3_s < 1e-10);
        for (i, p) in mesh.vertices_m().iter().enumerate() {
            let u = trial.state().velocity_m_s()[i];
            let e = velocity(*p, time);
            for k in 0..3 {
                assert!((u[k] - e[k]).abs() < 1e-9);
            }
            assert!(
                (trial.state().pressure_pa()[i] - (0.4 * p.x - 0.2 * p.y + 0.1 * p.z)).abs() < 1e-8
            );
        }
        assert!(
            trial
                .state()
                .bubble_velocity_m_s()
                .iter()
                .flatten()
                .all(|v| v.abs() < 1e-9)
        );
        state = trial.commit();
    }
}

#[test]
fn mini_uses_recovered_bubbles_in_the_next_time_step() {
    for (convection, penalty) in [(false, false), (true, false), (true, true)] {
        let mesh = grid(2);
        let model = Model::new(
            &mesh,
            0,
            Options {
                density_kg_m3: 2.,
                dynamic_viscosity_pa_s: 0.3,
                ..Default::default()
            },
            || false,
        )
        .unwrap()
        .with_mini();
        let model = if convection {
            model.with_lagged_convection().unwrap()
        } else {
            model
        };
        let model = if penalty {
            model.with_grad_div(3.).unwrap()
        } else {
            model
        };
        let zeros = vec![[0.; 3]; mesh.vertices_m().len()];
        let old = model.initialize(&zeros, 0.).unwrap();
        let pi = std::f64::consts::PI;
        let exact = mesh
            .vertices_m()
            .iter()
            .map(|p| [0.1 * (pi * p.y).sin() * (pi * p.z).sin(), 0., 0.])
            .collect::<Vec<_>>();
        let boundary = model
            .boundary_vertices()
            .iter()
            .map(|&i| exact[i])
            .collect::<Vec<_>>();
        let force = mesh
            .vertices_m()
            .iter()
            .map(|p| [3. * (pi * p.y).sin() * (pi * p.z).sin(), 0., 0.])
            .collect::<Vec<_>>();
        let first = model
            .trial(&old, 0.1, &boundary, &force, || false)
            .unwrap()
            .commit();
        assert!(
            first
                .bubble_velocity_m_s()
                .iter()
                .flatten()
                .any(|v| v.abs() > 1e-7)
        );
        let cell = first
            .bubble_velocity_m_s()
            .iter()
            .position(|v| v[0].abs() > 1e-7)
            .unwrap();
        let sampled = first.velocity_at_barycentric(cell, [0.25; 4]).unwrap();
        let nodal_average = mesh.cells()[cell]
            .iter()
            .map(|&v| first.velocity_m_s()[v as usize][0] / 4.)
            .sum::<f64>();
        assert!((sampled[0] - nodal_average - first.bubble_velocity_m_s()[cell][0]).abs() < 1e-14);
        assert!(first.velocity_at_barycentric(cell, [0.; 4]).is_err());
        let reset = model
            .initialize(first.velocity_m_s(), first.time_s())
            .unwrap();
        let a = model
            .trial(&first, 0.1, &boundary, &force, || false)
            .unwrap();
        let b = model
            .trial(&reset, 0.1, &boundary, &force, || false)
            .unwrap();
        assert!(
            a.state()
                .velocity_m_s()
                .iter()
                .zip(b.state().velocity_m_s())
                .any(|(x, y)| (x[0] - y[0]).abs() > 1e-8)
        );
    }
}

#[test]
fn affine_lagged_convection_manufactured_solution() {
    for penalty in [false, true] {
        let mesh = grid(2);
        let opt = Options {
            density_kg_m3: 2.,
            dynamic_viscosity_pa_s: 0.3,
            ..Default::default()
        };
        assert!(
            Model::new(&mesh, 0, opt, || false)
                .unwrap()
                .with_lagged_convection()
                .is_err()
        );
        let model = Model::new(&mesh, 0, opt, || false)
            .unwrap()
            .with_mini()
            .with_lagged_convection()
            .unwrap();
        let model = if penalty {
            model.with_grad_div(3.).unwrap()
        } else {
            model
        };
        let old_v = mesh
            .vertices_m()
            .iter()
            .map(|&p| velocity(p, 0.))
            .collect::<Vec<_>>();
        let old = model.initialize(&old_v, 0.).unwrap();
        let bv = model
            .boundary_vertices()
            .iter()
            .map(|&i| velocity(mesh.vertices_m()[i], 0.1))
            .collect::<Vec<_>>();
        let force = old_v
            .iter()
            .map(|v| [0.46 + 0.4 * v[1], -0.24 + 0.2 * v[2], 0.12 - 0.2 * v[0]])
            .collect::<Vec<_>>();
        let result = model.trial(&old, 0.1, &bv, &force, || false).unwrap();
        for (i, p) in mesh.vertices_m().iter().enumerate() {
            for (u, v) in result.state().velocity_m_s()[i]
                .iter()
                .zip(velocity(*p, 0.1))
            {
                assert!((u - v).abs() < 1e-9);
            }
            assert!(
                (result.state().pressure_pa()[i] - (0.4 * p.x - 0.2 * p.y + 0.1 * p.z)).abs()
                    < 1e-8
            );
        }
        assert!(
            result
                .state()
                .bubble_velocity_m_s()
                .iter()
                .flatten()
                .all(|v| v.abs() < 1e-9)
        );
        assert!(result.diagnostics().maximum_weak_divergence_m3_s < 1e-10);
    }
}

#[test]
fn sparse_matches_dense_for_each_tetrahedral_mode() {
    use hemo_solver_3d::tetra_stokes::SparseOptions;
    let mesh = grid(2);
    let options = Options {
        density_kg_m3: 2.,
        dynamic_viscosity_pa_s: 0.3,
        ..Default::default()
    };
    for mode in 0..4 {
        let mut dense = Model::new(&mesh, 0, options, || false).unwrap();
        let mut sparse =
            Model::new_sparse(&mesh, 0, options, SparseOptions::default(), || false).unwrap();
        if mode >= 1 {
            dense = dense.with_mini();
            sparse = sparse.with_mini();
        }
        if mode >= 2 {
            dense = dense.with_lagged_convection().unwrap();
            sparse = sparse.with_lagged_convection().unwrap();
        }
        if mode == 3 {
            dense = dense.with_grad_div(3.).unwrap();
            sparse = sparse.with_grad_div(3.).unwrap();
        }
        let initial = mesh
            .vertices_m()
            .iter()
            .map(|&p| velocity(p, 0.))
            .collect::<Vec<_>>();
        let a = dense.initialize(&initial, 0.).unwrap();
        let b = sparse.initialize(&initial, 0.).unwrap();
        let boundary = dense
            .boundary_vertices()
            .iter()
            .map(|&i| velocity(mesh.vertices_m()[i], 0.1))
            .collect::<Vec<_>>();
        let force = initial
            .iter()
            .map(|v| [0.46 + 0.4 * v[1], -0.24 + 0.2 * v[2], 0.12 - 0.2 * v[0]])
            .collect::<Vec<_>>();
        let x = dense.trial(&a, 0.1, &boundary, &force, || false).unwrap();
        let y = sparse.trial(&b, 0.1, &boundary, &force, || false).unwrap();
        for (p, q) in x
            .state()
            .velocity_m_s()
            .iter()
            .flatten()
            .zip(y.state().velocity_m_s().iter().flatten())
        {
            assert!((p - q).abs() < 1e-8, "mode={mode}: {p} {q}");
        }
        for (p, q) in x.state().pressure_pa().iter().zip(y.state().pressure_pa()) {
            assert!((p - q).abs() < 1e-8, "mode={mode}: {p} {q}");
        }
        for (p, q) in x
            .state()
            .bubble_velocity_m_s()
            .iter()
            .flatten()
            .zip(y.state().bubble_velocity_m_s().iter().flatten())
        {
            assert!((p - q).abs() < 1e-8, "mode={mode}: {p} {q}");
        }
        assert!(y.diagnostics().relative_algebraic_residual < 1e-10);
    }
}

#[test]
fn sparse_limits_cancellation_and_rollback_are_enforced() {
    use hemo_solver_3d::tetra_stokes::SparseOptions;
    let mesh = grid(2);
    let options = Options {
        density_kg_m3: 2.,
        dynamic_viscosity_pa_s: 0.3,
        ..Default::default()
    };
    for sparse in [
        SparseOptions {
            maximum_nonzeros: 10,
            ..Default::default()
        },
        SparseOptions {
            maximum_work: 1,
            ..Default::default()
        },
    ] {
        let m = Model::new_sparse(&mesh, 0, options, sparse, || false)
            .unwrap()
            .with_mini();
        let initial = mesh
            .vertices_m()
            .iter()
            .map(|&p| velocity(p, 0.))
            .collect::<Vec<_>>();
        let old = m.initialize(&initial, 0.).unwrap();
        let boundary = m
            .boundary_vertices()
            .iter()
            .map(|&i| velocity(mesh.vertices_m()[i], 0.1))
            .collect::<Vec<_>>();
        let force = vec![[0.46, -0.24, 0.12]; initial.len()];
        assert!(matches!(
            m.trial(&old, 0.1, &boundary, &force, || false),
            Err(Error::ResourceLimit(_))
        ));
        assert_eq!(old.time_s(), 0.);
        assert_eq!(old.velocity_m_s(), initial);
        assert!(matches!(
            m.trial(&old, 0.1, &boundary, &force, || true),
            Err(Error::Cancelled)
        ));
    }
    assert!(
        Model::new_sparse(
            &mesh,
            0,
            options,
            SparseOptions {
                restart: 0,
                ..Default::default()
            },
            || false
        )
        .is_err()
    );
    assert!(
        Model::new_sparse(
            &mesh,
            0,
            options,
            SparseOptions {
                minimum_ilu_pivot: f64::NAN,
                ..Default::default()
            },
            || false
        )
        .is_err()
    );
}

#[test]
fn p2_dense_fallback_preserves_manufactured_steady_solution() {
    use hemo_solver_3d::tetra_p2::{Inputs, Model as P2, Options as P2Options};
    use hemo_solver_3d::tetra_stokes::SparseOptions;
    let mesh = grid(2);
    let ends: Vec<_> = mesh
        .boundary_faces()
        .iter()
        .enumerate()
        .filter_map(|(i, f)| (f.outward_normal()[0].abs() > 0.99).then_some(i))
        .collect();
    let options = P2Options {
        density_kg_m3: 1.,
        dynamic_viscosity_pa_s: 0.1,
        absolute_boundary_flux_tolerance_m3_s: 1e-10,
        sparse: SparseOptions {
            maximum_iterations: 1,
            maximum_dense_fallback_dimension: 512,
            ..Default::default()
        },
        ..Default::default()
    };
    let model = P2::new(&mesh, 0, options, || false)
        .unwrap()
        .with_traction_faces(&ends, || false)
        .unwrap();
    let exact = |p: Point3<f64>| [p.y * (1. - p.y), 0., 0.];
    let boundary: Vec<_> = model
        .boundary_nodes()
        .iter()
        .map(|&i| exact(model.nodes_m()[i]))
        .collect();
    let force = vec![[0.; 3]; model.nodes_m().len()];
    let traction: Vec<_> = ends
        .iter()
        .map(|&i| {
            if mesh.boundary_faces()[i].outward_normal()[0] < 0. {
                [0.2, 0., 0.]
            } else {
                [0.; 3]
            }
        })
        .collect();
    let result = model
        .steady_stokes(
            Inputs {
                boundary_velocity: &boundary,
                body_force: &force,
            },
            &traction,
            || false,
        )
        .unwrap();
    assert_eq!(result.diagnostics().dense_fallback_solves, 1);
    assert!(result.diagnostics().relative_algebraic_residual < 1e-10);
    assert!(result.diagnostics().maximum_weak_divergence_m3_s < 1e-10);
    for (node, &point) in model.nodes_m().iter().enumerate() {
        for (actual, expected) in result.state().velocity_m_s()[node].iter().zip(exact(point)) {
            assert!((actual - expected).abs() < 1e-8);
        }
    }
    for (i, p) in mesh.vertices_m().iter().enumerate() {
        assert!((result.state().pressure_pa()[i] - 0.2 * (1. - p.x)).abs() < 1e-8);
    }
}

#[test]
fn p2_steady_stokes_solves_pressure_driven_flow_without_inertia() {
    use hemo_solver_3d::tetra_p2::{Inputs, Mode, Model as P2, Options as P2Options};
    use std::cell::Cell;
    let mesh = grid(2);
    let ends: Vec<_> = mesh
        .boundary_faces()
        .iter()
        .enumerate()
        .filter_map(|(i, f)| (f.outward_normal()[0].abs() > 0.99).then_some(i))
        .collect();
    let options = P2Options {
        density_kg_m3: 1.,
        dynamic_viscosity_pa_s: 0.1,
        absolute_boundary_flux_tolerance_m3_s: 1e-10,
        ..Default::default()
    };
    let model = P2::new(&mesh, 0, options, || false)
        .unwrap()
        .with_traction_faces(&ends, || false)
        .unwrap();
    let exact = |p: Point3<f64>| [p.y * (1. - p.y), 0., 0.];
    let boundary: Vec<_> = model
        .boundary_nodes()
        .iter()
        .map(|&i| exact(model.nodes_m()[i]))
        .collect();
    let force = vec![[0.; 3]; model.nodes_m().len()];
    let traction: Vec<_> = ends
        .iter()
        .map(|&i| {
            if mesh.boundary_faces()[i].outward_normal()[0] < 0. {
                [0.2, 0., 0.]
            } else {
                [0.; 3]
            }
        })
        .collect();
    let inputs = Inputs {
        boundary_velocity: &boundary,
        body_force: &force,
    };
    let result = model.steady_stokes(inputs, &traction, || false).unwrap();
    assert_eq!(result.state().time_s(), 0.);
    for (node, &point) in model.nodes_m().iter().enumerate() {
        for (actual, expected) in result.state().velocity_m_s()[node].iter().zip(exact(point)) {
            assert!((actual - expected).abs() < 1e-8, "velocity at {node}");
        }
    }
    for (i, p) in mesh.vertices_m().iter().enumerate() {
        assert!((result.state().pressure_pa()[i] - 0.2 * (1. - p.x)).abs() < 1e-8);
    }
    let residual = result.state().momentum_residual_n().unwrap();
    let free: Vec<_> = (0..model.nodes_m().len())
        .filter(|n| !model.boundary_nodes().contains(n))
        .collect();
    assert!(
        free.iter()
            .flat_map(|&n| residual[n])
            .all(|v| v.abs() < 1e-10)
    );
    assert!(residual.iter().flatten().any(|v| v.abs() > 1e-5));
    assert!(result.diagnostics().maximum_weak_divergence_m3_s < 1e-10);
    assert!(
        result.diagnostics().boundary_flux_m3_s.abs()
            <= result.diagnostics().boundary_flux_tolerance_m3_s
    );

    let heavier = P2::new(
        &mesh,
        0,
        P2Options {
            density_kg_m3: 1000.,
            ..options
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(&ends, || false)
    .unwrap();
    let other = heavier.steady_stokes(inputs, &traction, || false).unwrap();
    for (a, b) in result
        .state()
        .velocity_m_s()
        .iter()
        .flatten()
        .zip(other.state().velocity_m_s().iter().flatten())
    {
        assert!((a - b).abs() < 1e-10);
    }
    for (a, b) in result
        .state()
        .pressure_pa()
        .iter()
        .zip(other.state().pressure_pa())
    {
        assert!((a - b).abs() < 1e-10);
    }
    let next = model
        .trial_with_traction(result.state(), 0.1, inputs, &traction, Mode::Stokes, || {
            false
        })
        .unwrap();
    for (a, b) in result
        .state()
        .velocity_m_s()
        .iter()
        .flatten()
        .zip(next.state().velocity_m_s().iter().flatten())
    {
        assert!((a - b).abs() < 1e-8);
    }
    assert_eq!(next.state().time_s(), 0.1);
    assert!(matches!(
        model.steady_stokes(inputs, &traction[..1], || false),
        Err(Error::InvalidInput(_))
    ));
    let limited = P2::new(
        &mesh,
        0,
        P2Options {
            sparse: hemo_solver_3d::tetra_stokes::SparseOptions {
                maximum_work: 1,
                ..options.sparse
            },
            ..options
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(&ends, || false)
    .unwrap();
    assert!(matches!(
        limited.steady_stokes(inputs, &traction, || false),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        model.steady_stokes(inputs, &traction, || true),
        Err(Error::Cancelled)
    ));
    let calls = Cell::new(0usize);
    let stopped = model.steady_stokes(inputs, &traction, || {
        let n = calls.get() + 1;
        calls.set(n);
        n > 30
    });
    assert!(matches!(stopped, Err(Error::Cancelled)));
    assert!(calls.get() > 30);

    // Fully prescribed velocity uses a pressure gauge instead of traction.
    let fixed = P2::new(&mesh, 0, options, || false).unwrap();
    let fixed_boundary: Vec<_> = fixed
        .boundary_nodes()
        .iter()
        .map(|&i| exact(fixed.nodes_m()[i]))
        .collect();
    let forcing = vec![[0.2, 0., 0.]; fixed.nodes_m().len()];
    let prescribed = fixed
        .steady_stokes(
            Inputs {
                boundary_velocity: &fixed_boundary,
                body_force: &forcing,
            },
            &[],
            || false,
        )
        .unwrap();
    assert!(
        prescribed
            .state()
            .pressure_pa()
            .iter()
            .all(|p| p.abs() < 1e-8)
    );
    for (node, &point) in fixed.nodes_m().iter().enumerate() {
        for (actual, expected) in prescribed.state().velocity_m_s()[node]
            .iter()
            .zip(exact(point))
        {
            assert!((actual - expected).abs() < 1e-8);
        }
    }
}

#[test]
fn p2_newton_matches_manufactured_moving_mesh_transients() {
    use hemo_solver_3d::tetra_p2::{
        AleBoundaryInputs, BoundaryTraction, Inputs, Mode, Model as P2, Options as P2Options,
    };
    use hemo_solver_3d::tetra_stokes::{NonlinearOptions, SparseOptions};
    let mesh = grid(2);
    let model = P2::new(
        &mesh,
        0,
        P2Options {
            density_kg_m3: 2.,
            dynamic_viscosity_pa_s: 0.3,
            absolute_boundary_flux_tolerance_m3_s: 1e-10,
            sparse: SparseOptions {
                relative_residual_tolerance: 1e-13,
                ..Default::default()
            },
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    let exact: Vec<_> = model.nodes_m().iter().map(|&p| velocity(p, 0.)).collect();
    let old_velocity: Vec<_> = exact.iter().map(|u| u.map(|v| 0.4 * v)).collect();
    let old = model
        .initialize_with_momentum_residual(
            &old_velocity,
            &vec![0.; mesh.vertices_m().len()],
            &vec![[0.; 3]; exact.len()],
            0.,
        )
        .unwrap();
    let boundary: Vec<_> = model.boundary_nodes().iter().map(|&i| exact[i]).collect();
    let mesh_velocity = vec![[0.03, -0.02, 0.01]; exact.len()];
    let options = NonlinearOptions {
        maximum_solves: 32,
        absolute_defect_n: 1e-12,
        relative_defect: 1e-10,
        relaxation: 1.,
    };
    for midpoint in [false, true] {
        let theta = if midpoint { 0.5 } else { 1. };
        let stage_factor = theta + (1. - theta) * 0.4;
        let force: Vec<_> = exact
            .iter()
            .map(|u| {
                let relative = [
                    stage_factor * u[0] - 0.03,
                    stage_factor * u[1] + 0.02,
                    stage_factor * u[2] - 0.01,
                ];
                [
                    2. * (0.6 * u[0] / 0.1 + stage_factor * 0.2 * relative[1]) + 0.4,
                    2. * (0.6 * u[1] / 0.1 + stage_factor * 0.1 * relative[2]) - 0.2,
                    2. * (0.6 * u[2] / 0.1 - stage_factor * 0.1 * relative[0]) + 0.1,
                ]
            })
            .collect();
        let inputs = Inputs {
            boundary_velocity: &boundary,
            body_force: &force,
        };
        let motion = AleBoundaryInputs {
            traction: BoundaryTraction::Constant(&[]),
            mesh_velocity: &mesh_velocity,
        };
        let solve = |mode| {
            if midpoint {
                model.trial_ale_midpoint_with_boundary_traction(
                    &old,
                    0.1,
                    inputs,
                    motion,
                    mode,
                    || false,
                )
            } else {
                model.trial_ale_with_boundary_traction(&old, 0.1, inputs, motion, mode, || false)
            }
        };
        let newton = solve(Mode::Newton(options)).unwrap();
        let searched = solve(Mode::NewtonLineSearch(options)).unwrap();
        let picard = solve(Mode::Nonlinear(options)).unwrap();
        assert!(newton.diagnostics().solves > 1);
        assert!(
            newton.diagnostics().nonlinear_defect_n
                <= options.absolute_defect_n
                    + options.relative_defect * newton.diagnostics().nonlinear_scale_n
        );
        for (node, expected) in exact.iter().enumerate() {
            for (actual, expected) in newton.state().velocity_m_s()[node].iter().zip(expected) {
                assert!(
                    (actual - expected).abs() < 1e-8,
                    "midpoint={midpoint} node={node}"
                );
            }
        }
        for (i, p) in mesh.vertices_m().iter().enumerate() {
            let expected = 0.4 * p.x - 0.2 * p.y + 0.1 * p.z;
            assert!((newton.stage_pressure_pa()[i] - expected).abs() < 1e-8);
            assert!(
                (newton.state().pressure_pa()[i] - if midpoint { 2. * expected } else { expected })
                    .abs()
                    < 1e-8
            );
        }
        assert!(
            newton
                .state()
                .velocity_m_s()
                .iter()
                .flatten()
                .zip(picard.state().velocity_m_s().iter().flatten())
                .all(|(a, b)| (a - b).abs() < 1e-8)
        );
        assert!(
            searched
                .state()
                .velocity_m_s()
                .iter()
                .flatten()
                .zip(newton.state().velocity_m_s().iter().flatten())
                .all(|(a, b)| (a - b).abs() < 1e-8)
        );
        assert!(
            searched
                .stage_pressure_pa()
                .iter()
                .zip(newton.stage_pressure_pa())
                .all(|(a, b)| (a - b).abs() < 1e-8)
        );
        assert!(
            searched.diagnostics().nonlinear_defect_n
                <= options.absolute_defect_n
                    + options.relative_defect * searched.diagnostics().nonlinear_scale_n
        );
        let actual_free_residual = (0..exact.len())
            .filter(|n| !model.boundary_nodes().contains(n))
            .flat_map(|n| newton.stage_momentum_residual_n()[n])
            .fold(0f64, |a, v| a.max(v.abs()));
        assert!((actual_free_residual - newton.diagnostics().nonlinear_defect_n).abs() < 1e-20);
        assert!(matches!(
            solve(Mode::Newton(NonlinearOptions {
                maximum_solves: 1,
                absolute_defect_n: 1e-30,
                relative_defect: 0.,
                ..options
            })),
            Err(Error::Numerical("P2 nonlinear iteration limit"))
        ));
        assert!(matches!(
            model.trial_ale_with_boundary_traction(
                &old,
                0.1,
                inputs,
                motion,
                Mode::Newton(options),
                || true
            ),
            Err(Error::Cancelled)
        ));
        assert_eq!(old.time_s(), 0.);
        assert_eq!(old.velocity_m_s(), old_velocity);
    }
}

#[test]
fn p2_steady_navier_stokes_matches_affine_convective_manufactured_solution() {
    use hemo_solver_3d::tetra_p2::{Inputs, Mode, Model as P2, Options as P2Options};
    use hemo_solver_3d::tetra_stokes::NonlinearOptions;
    let mesh = grid(2);
    let options = P2Options {
        density_kg_m3: 2.,
        dynamic_viscosity_pa_s: 0.3,
        absolute_boundary_flux_tolerance_m3_s: 1e-10,
        ..Default::default()
    };
    let model = P2::new(&mesh, 0, options, || false).unwrap();
    let boundary: Vec<_> = model
        .boundary_nodes()
        .iter()
        .map(|&i| velocity(model.nodes_m()[i], 0.))
        .collect();
    let force: Vec<_> = model
        .nodes_m()
        .iter()
        .map(|&p| {
            let u = velocity(p, 0.);
            [
                2. * 0.2 * u[1] + 0.4,
                2. * 0.1 * u[2] - 0.2,
                -2. * 0.1 * u[0] + 0.1,
            ]
        })
        .collect();
    let inputs = Inputs {
        boundary_velocity: &boundary,
        body_force: &force,
    };
    let nonlinear = NonlinearOptions {
        absolute_defect_n: 1e-12,
        relative_defect: 1e-10,
        ..Default::default()
    };
    let result = model
        .steady_navier_stokes(inputs, &[], nonlinear, || false)
        .unwrap();
    let first_picard = model.steady_stokes(inputs, &[], || false).unwrap();
    assert_eq!(result.state().time_s(), 0.);
    assert!(result.diagnostics().solves > 1 && result.diagnostics().sparse_work > 0);
    assert!(result.diagnostics().sparse_work > first_picard.diagnostics().sparse_work);
    assert!(
        result.diagnostics().nonlinear_defect_n
            <= nonlinear.absolute_defect_n
                + nonlinear.relative_defect * result.diagnostics().nonlinear_scale_n
    );
    for (i, &p) in model.nodes_m().iter().enumerate() {
        for (a, b) in result.state().velocity_m_s()[i].iter().zip(velocity(p, 0.)) {
            assert!((a - b).abs() < 1e-8, "velocity at {i}");
        }
    }
    for (i, p) in mesh.vertices_m().iter().enumerate() {
        assert!(
            (result.state().pressure_pa()[i] - (0.4 * p.x - 0.2 * p.y + 0.1 * p.z)).abs() < 1e-8
        );
    }
    let residual = result.state().momentum_residual_n().unwrap();
    assert!(
        (0..model.nodes_m().len())
            .filter(|n| !model.boundary_nodes().contains(n))
            .flat_map(|n| residual[n])
            .all(|v| v.abs() < 1e-10)
    );
    let next = model
        .trial(
            result.state(),
            0.1,
            inputs,
            Mode::Nonlinear(nonlinear),
            || false,
        )
        .unwrap();
    assert!(
        result
            .state()
            .velocity_m_s()
            .iter()
            .flatten()
            .zip(next.state().velocity_m_s().iter().flatten())
            .all(|(a, b)| (a - b).abs() < 1e-8)
    );
    let light = P2::new(
        &mesh,
        0,
        P2Options {
            density_kg_m3: 1.,
            ..options
        },
        || false,
    )
    .unwrap();
    let altered = light
        .steady_navier_stokes(inputs, &[], nonlinear, || false)
        .unwrap();
    let delta = result
        .state()
        .velocity_m_s()
        .iter()
        .flatten()
        .zip(altered.state().velocity_m_s().iter().flatten())
        .map(|(a, b)| (a - b).abs())
        .fold(0f64, f64::max);
    assert!(
        delta > 1e-5,
        "density must affect nonlinear equilibrium: {delta}"
    );
    assert!(matches!(
        model.steady_navier_stokes(
            inputs,
            &[],
            NonlinearOptions {
                maximum_solves: 1,
                absolute_defect_n: 1e-30,
                relative_defect: 0.,
                ..nonlinear
            },
            || false
        ),
        Err(Error::Numerical("P2 nonlinear iteration limit"))
    ));
    assert!(matches!(
        model.steady_navier_stokes(inputs, &[], nonlinear, || true),
        Err(Error::Cancelled)
    ));
}

#[test]
fn p2_symmetric_stress_supports_physical_traction_and_zero_rotation_dissipation() {
    use hemo_solver_3d::tetra_p2::{
        AleInputs, Inputs, Mode, Model as P2, Options as P2Options, ViscousForm,
    };
    let mesh = grid(2);
    let ends: Vec<_> = mesh
        .boundary_faces()
        .iter()
        .enumerate()
        .filter_map(|(i, f)| (f.outward_normal()[0].abs() > 0.99).then_some(i))
        .collect();
    let options = P2Options {
        dynamic_viscosity_pa_s: 0.3,
        density_kg_m3: 2.,
        viscous_form: ViscousForm::SymmetricGradient,
        absolute_boundary_flux_tolerance_m3_s: 1e-10,
        ..Default::default()
    };
    let model = P2::new(&mesh, 0, options, || false)
        .unwrap()
        .with_traction_faces(&ends, || false)
        .unwrap();
    for rotation in [false, true] {
        let exact = |p: Point3<f64>| {
            if rotation {
                [-p.y, p.x, 0.]
            } else {
                [p.y, 0., 0.]
            }
        };
        let boundary: Vec<_> = model
            .boundary_nodes()
            .iter()
            .map(|&i| exact(model.nodes_m()[i]))
            .collect();
        let force = vec![[0.; 3]; model.nodes_m().len()];
        let traction: Vec<_> = ends
            .iter()
            .map(|&i| {
                let n = mesh.boundary_faces()[i].outward_normal();
                if rotation {
                    n.map(|v| -0.7 * v)
                } else {
                    [
                        -0.7 * n[0] + 0.3 * n[1],
                        -0.7 * n[1] + 0.3 * n[0],
                        -0.7 * n[2],
                    ]
                }
            })
            .collect();
        let inputs = Inputs {
            boundary_velocity: &boundary,
            body_force: &force,
        };
        let steady = model.steady_stokes(inputs, &traction, || false).unwrap();
        for (i, p) in model.nodes_m().iter().enumerate() {
            for (a, b) in steady.state().velocity_m_s()[i].iter().zip(exact(*p)) {
                assert!(
                    (a - b).abs() < 1e-8,
                    "velocity node {i}, rotation {rotation}: {a} vs {b}"
                );
            }
        }
        assert!(
            steady
                .state()
                .pressure_pa()
                .iter()
                .all(|p| (p - 0.7).abs() < 1e-8)
        );
        let next = model
            .trial_with_traction(steady.state(), 0.1, inputs, &traction, Mode::Stokes, || {
                false
            })
            .unwrap();
        for (a, b) in next
            .state()
            .velocity_m_s()
            .iter()
            .flatten()
            .zip(steady.state().velocity_m_s().iter().flatten())
        {
            assert!((a - b).abs() < 1e-8);
        }
        let energy = next.energy_diagnostics();
        let expected = if rotation { 0. } else { 0.3 };
        assert!(
            (energy.viscous_power_w - expected).abs() < 1e-8,
            "viscous power {} expected {expected}",
            energy.viscous_power_w
        );
        assert!(energy.energy_residual_j.abs() < 1e-8);
        let mesh_velocity = vec![[0.; 3]; model.nodes_m().len()];
        let midpoint = model
            .trial_ale_midpoint(
                steady.state(),
                0.1,
                inputs,
                AleInputs {
                    traction: &traction,
                    mesh_velocity: &mesh_velocity,
                },
                Mode::Stokes,
                || false,
            )
            .unwrap();
        for (a, b) in midpoint
            .state()
            .velocity_m_s()
            .iter()
            .flatten()
            .zip(steady.state().velocity_m_s().iter().flatten())
        {
            assert!((a - b).abs() < 1e-8);
        }
        assert!((midpoint.energy_diagnostics().viscous_power_w - expected).abs() < 1e-8);
        assert!(midpoint.energy_diagnostics().energy_residual_j.abs() < 1e-8);
    }
}

#[test]
fn quadratic_open_traction_recovers_cauchy_poiseuille_and_stationary_restarts() {
    use hemo_solver_3d::tetra_p2::{
        AleBoundaryInputs, BoundaryTraction, Inputs, Mode, Model as P2, Options as P2Options,
        ViscousForm,
    };
    use hemo_solver_3d::tetra_stokes::NonlinearOptions;
    let mesh = grid(2);
    let faces: Vec<_> = mesh
        .boundary_faces()
        .iter()
        .enumerate()
        .filter_map(|(i, f)| (f.outward_normal()[0].abs() > 0.99).then_some(i))
        .collect();
    let model = P2::new(
        &mesh,
        0,
        P2Options {
            density_kg_m3: 1.,
            dynamic_viscosity_pa_s: 0.1,
            viscous_form: ViscousForm::SymmetricGradient,
            absolute_boundary_flux_tolerance_m3_s: 1e-10,
            ..Default::default()
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(&faces, || false)
    .unwrap();
    let exact = |p: Point3<f64>| [p.y * (1. - p.y), 0., 0.];
    let boundary: Vec<_> = model
        .boundary_nodes()
        .iter()
        .map(|&i| exact(model.nodes_m()[i]))
        .collect();
    let force = vec![[0.; 3]; model.nodes_m().len()];
    let traction: Vec<[[f64; 3]; 6]> = faces
        .iter()
        .map(|&i| {
            let n = mesh.boundary_faces()[i].outward_normal();
            let nodes = model.boundary_face_velocity_nodes(i).unwrap();
            nodes.map(|j| {
                let p = model.nodes_m()[j];
                let pressure = 0.2 * (1. - p.x);
                [-pressure * n[0], 0.1 * (1. - 2. * p.y) * n[0], 0.]
            })
        })
        .collect();
    let inputs = Inputs {
        boundary_velocity: &boundary,
        body_force: &force,
    };
    let steady = model
        .steady_stokes_with_boundary_traction(
            inputs,
            BoundaryTraction::Quadratic(&traction),
            || false,
        )
        .unwrap();
    for (i, p) in model.nodes_m().iter().enumerate() {
        for (a, b) in steady.state().velocity_m_s()[i].iter().zip(exact(*p)) {
            assert!((a - b).abs() < 1e-8, "velocity at {i}");
        }
    }
    for (i, p) in mesh.vertices_m().iter().enumerate() {
        assert!(
            (steady.state().pressure_pa()[i] - 0.2 * (1. - p.x)).abs() < 1e-8,
            "pressure at {i}"
        );
    }
    let zero = vec![[0.; 3]; model.nodes_m().len()];
    let motion = AleBoundaryInputs {
        traction: BoundaryTraction::Quadratic(&traction),
        mesh_velocity: &zero,
    };
    let backward = model
        .trial_ale_with_boundary_traction(steady.state(), 0.1, inputs, motion, Mode::Stokes, || {
            false
        })
        .unwrap();
    let direct = model
        .trial_with_boundary_traction(
            steady.state(),
            0.1,
            inputs,
            BoundaryTraction::Quadratic(&traction),
            Mode::Stokes,
            || false,
        )
        .unwrap();
    let midpoint = model
        .trial_ale_midpoint_with_boundary_traction(
            steady.state(),
            0.1,
            inputs,
            motion,
            Mode::Stokes,
            || false,
        )
        .unwrap();
    for trial in [&backward, &midpoint, &direct] {
        for (a, b) in trial
            .state()
            .velocity_m_s()
            .iter()
            .flatten()
            .zip(steady.state().velocity_m_s().iter().flatten())
        {
            assert!((a - b).abs() < 1e-8);
        }
        assert!(trial.energy_diagnostics().energy_residual_j.abs() < 1e-8);
        assert!(trial.energy_diagnostics().traction_power_w.abs() > 1e-4);
    }
    let nonlinear = model
        .steady_navier_stokes_with_boundary_traction(
            inputs,
            BoundaryTraction::Quadratic(&traction),
            NonlinearOptions {
                absolute_defect_n: 1e-12,
                relative_defect: 1e-10,
                ..Default::default()
            },
            || false,
        )
        .unwrap();
    for (a, b) in nonlinear
        .state()
        .velocity_m_s()
        .iter()
        .flatten()
        .zip(steady.state().velocity_m_s().iter().flatten())
    {
        assert!((a - b).abs() < 1e-8);
    }
    let constants: Vec<_> = faces
        .iter()
        .map(|&i| {
            let n = mesh.boundary_faces()[i].outward_normal();
            if n[0] < 0. {
                [0.2, 0., 0.]
            } else {
                [0., 0., 0.]
            }
        })
        .collect();
    let nodal_constants: Vec<_> = constants.iter().map(|&t| [t; 6]).collect();
    let old_constant = model.steady_stokes(inputs, &constants, || false).unwrap();
    let quadratic_constant = model
        .steady_stokes_with_boundary_traction(
            inputs,
            BoundaryTraction::Quadratic(&nodal_constants),
            || false,
        )
        .unwrap();
    for (a, b) in old_constant
        .state()
        .velocity_m_s()
        .iter()
        .flatten()
        .zip(quadratic_constant.state().velocity_m_s().iter().flatten())
    {
        assert!((a - b).abs() < 1e-8);
    }
    assert!(
        model
            .steady_stokes_with_boundary_traction(
                inputs,
                BoundaryTraction::Quadratic(&traction[..1]),
                || false
            )
            .is_err()
    );
    let mut invalid = traction.clone();
    invalid[0][0][0] = f64::NAN;
    assert!(
        model
            .steady_stokes_with_boundary_traction(
                inputs,
                BoundaryTraction::Quadratic(&invalid),
                || false
            )
            .is_err()
    );
    assert!(matches!(
        model.steady_stokes_with_boundary_traction(
            inputs,
            BoundaryTraction::Quadratic(&traction),
            || true
        ),
        Err(Error::Cancelled)
    ));
}

#[test]
fn p2_newton_picard_fallback_converges_with_bounded_work() {
    use hemo_solver_3d::tetra_p2::{Inputs, Mode, Model as P2, Options as P2Options};
    use hemo_solver_3d::tetra_stokes::{NonlinearOptions, SparseOptions};
    let mesh = grid(2);
    let model = P2::new(
        &mesh,
        0,
        P2Options {
            density_kg_m3: 1.,
            dynamic_viscosity_pa_s: 0.01,
            sparse: SparseOptions {
                maximum_dense_fallback_dimension: 512,
                ..Default::default()
            },
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    let zero = vec![[0.; 3]; model.nodes_m().len()];
    let old = model
        .initialize_with_momentum_residual(&zero, &vec![0.; mesh.vertices_m().len()], &zero, 0.)
        .unwrap();
    let boundary = vec![[0.; 3]; model.boundary_nodes().len()];
    let force: Vec<_> = model
        .nodes_m()
        .iter()
        .map(|p| {
            [
                700. * (p.y - 0.5),
                700. * (0.5 - p.x),
                700. * (p.x + p.y - 1.),
            ]
        })
        .collect();
    let inputs = Inputs {
        boundary_velocity: &boundary,
        body_force: &force,
    };
    let options = NonlinearOptions {
        maximum_solves: 64,
        absolute_defect_n: 1e-10,
        relative_defect: 1e-8,
        relaxation: 1.,
    };
    let result = model
        .trial(&old, 1., inputs, Mode::NewtonLineSearch(options), || false)
        .unwrap();
    let diagnostics = result.diagnostics();
    assert!(diagnostics.newton_picard_fallbacks > 0);
    assert!(diagnostics.newton_line_search_backtracks >= 16 * diagnostics.newton_picard_fallbacks);
    assert!(diagnostics.solves <= options.maximum_solves);
    let free_residual = (0..model.nodes_m().len())
        .filter(|node| !model.boundary_nodes().contains(node))
        .flat_map(|node| result.stage_momentum_residual_n()[node])
        .fold(0_f64, |maximum, value| maximum.max(value.abs()));
    assert!((free_residual - diagnostics.nonlinear_defect_n).abs() < 1e-20);
    assert!(
        free_residual
            <= options.absolute_defect_n + options.relative_defect * diagnostics.nonlinear_scale_n
    );
    assert!(diagnostics.maximum_weak_divergence_m3_s < 1e-11);
    assert!(old.velocity_m_s().iter().flatten().all(|v| *v == 0.));
    assert_eq!(old.time_s(), 0.);
    let limited = model.trial(
        &old,
        1.,
        inputs,
        Mode::NewtonLineSearch(NonlinearOptions {
            maximum_solves: 1,
            ..options
        }),
        || false,
    );
    assert!(matches!(
        limited,
        Err(Error::Numerical("P2 nonlinear iteration limit"))
    ));
    let just_short = model.trial(
        &old,
        1.,
        inputs,
        Mode::NewtonLineSearch(NonlinearOptions {
            maximum_solves: diagnostics.solves - 1,
            ..options
        }),
        || false,
    );
    assert!(matches!(
        just_short,
        Err(Error::Numerical(
            "P2 nonlinear iteration limit" | "P2 Newton line search"
        ))
    ));
    assert!(matches!(
        model.trial(&old, 1., inputs, Mode::NewtonLineSearch(options), || true),
        Err(Error::Cancelled)
    ));
}

#[test]
fn p2_kinetic_pressure_faces_match_uniform_flow_on_rotated_meshes() {
    use hemo_solver_3d::tetra_p2::{
        AleBoundaryInputs, BoundaryTraction, Inputs, Mode, Model as P2, Options as P2Options,
    };
    use hemo_solver_3d::tetra_stokes::{NonlinearOptions, SparseOptions};
    for rotated in [false, true] {
        let original = grid(2);
        let vertices = original
            .vertices_m()
            .iter()
            .map(|p| {
                if rotated {
                    Point3::new(-p.y, p.x, p.z)
                } else {
                    *p
                }
            })
            .collect();
        let mesh = TetrahedralMesh::new(
            vertices,
            original.cells().to_vec(),
            Default::default(),
            || false,
        )
        .unwrap();
        let direction = if rotated { [0., 1., 0.] } else { [1., 0., 0.] };
        let selected: Vec<_> = mesh
            .boundary_faces()
            .iter()
            .enumerate()
            .filter_map(|(i, f)| {
                let d: f64 = f
                    .outward_normal()
                    .iter()
                    .zip(direction)
                    .map(|(a, b)| a * b)
                    .sum();
                (d.abs() > 0.99).then_some(i)
            })
            .collect();
        let inlet: Vec<_> = selected
            .iter()
            .copied()
            .filter(|&i| {
                mesh.boundary_faces()[i]
                    .outward_normal()
                    .iter()
                    .zip(direction)
                    .map(|(a, b)| a * b)
                    .sum::<f64>()
                    < -0.99
            })
            .collect();
        assert!(!inlet.is_empty() && inlet.len() < selected.len());
        let options = P2Options {
            density_kg_m3: 2.,
            dynamic_viscosity_pa_s: 0.3,
            sparse: SparseOptions {
                maximum_dense_fallback_dimension: 512,
                relative_residual_tolerance: 1e-13,
                ..Default::default()
            },
            ..Default::default()
        };
        let model = P2::new(&mesh, 0, options, || false)
            .unwrap()
            .with_traction_faces(&selected, || false)
            .unwrap()
            .with_kinetic_pressure_faces(&inlet, || false)
            .unwrap();
        assert_eq!(model.kinetic_pressure_faces(), inlet.as_slice());
        let velocity = direction.map(|v| v * 0.2);
        let boundary = vec![velocity; model.boundary_nodes().len()];
        let force = vec![[0.; 3]; model.nodes_m().len()];
        let pressure = 2.;
        let dynamic = 0.5 * options.density_kg_m3 * 0.2_f64.powi(2);
        let traction: Vec<_> = selected
            .iter()
            .map(|&face| {
                let base = if inlet.contains(&face) {
                    pressure + dynamic
                } else {
                    pressure
                };
                mesh.boundary_faces()[face]
                    .outward_normal()
                    .map(|n| -base * n)
            })
            .collect();
        let inputs = Inputs {
            boundary_velocity: &boundary,
            body_force: &force,
        };
        let nonlinear = NonlinearOptions {
            maximum_solves: 64,
            absolute_defect_n: 1e-12,
            relative_defect: 1e-10,
            relaxation: 1.,
        };
        let steady = model
            .steady_navier_stokes(inputs, &traction, nonlinear, || false)
            .unwrap();
        for v in steady.state().velocity_m_s() {
            for k in 0..3 {
                assert!((v[k] - velocity[k]).abs() < 1e-8);
            }
        }
        for p in steady.state().pressure_pa() {
            assert!((p - pressure).abs() < 1e-8);
        }
        let transient = model
            .trial_with_boundary_traction(
                steady.state(),
                0.1,
                inputs,
                BoundaryTraction::Constant(&traction),
                Mode::NewtonLineSearch(nonlinear),
                || false,
            )
            .unwrap();
        for v in transient.state().velocity_m_s() {
            for k in 0..3 {
                assert!((v[k] - velocity[k]).abs() < 1e-8);
            }
        }
        assert!(
            transient.diagnostics().nonlinear_defect_n
                <= nonlinear.absolute_defect_n
                    + nonlinear.relative_defect * transient.diagnostics().nonlinear_scale_n
        );
        let mesh_velocity = vec![[0.; 3]; model.nodes_m().len()];
        let midpoint = model
            .trial_ale_midpoint_with_boundary_traction(
                steady.state(),
                0.1,
                inputs,
                AleBoundaryInputs {
                    traction: BoundaryTraction::Constant(&traction),
                    mesh_velocity: &mesh_velocity,
                },
                Mode::NewtonLineSearch(nonlinear),
                || false,
            )
            .unwrap();
        for v in midpoint.state().velocity_m_s() {
            for k in 0..3 {
                assert!((v[k] - velocity[k]).abs() < 1e-8);
            }
        }
        for p in midpoint.stage_pressure_pa() {
            assert!((p - pressure).abs() < 1e-8);
        }
        assert!(matches!(
            model.trial_with_boundary_traction(
                steady.state(),
                0.1,
                inputs,
                BoundaryTraction::Constant(&traction),
                Mode::Stokes,
                || false
            ),
            Err(Error::InvalidInput(
                "P2 kinetic pressure requires nonlinear mode"
            ))
        ));
        assert!(matches!(
            P2::new(&mesh, 0, options, || false)
                .unwrap()
                .with_traction_faces(&selected, || false)
                .unwrap()
                .with_kinetic_pressure_faces(&[inlet[0], inlet[0]], || false),
            Err(Error::InvalidInput("P2 kinetic pressure faces"))
        ));
        let wall = (0..mesh.boundary_faces().len())
            .find(|face| !selected.contains(face))
            .unwrap();
        assert!(matches!(
            P2::new(&mesh, 0, options, || false)
                .unwrap()
                .with_traction_faces(&selected, || false)
                .unwrap()
                .with_kinetic_pressure_faces(&[wall], || false),
            Err(Error::InvalidInput("P2 kinetic pressure faces"))
        ));
        assert!(matches!(
            P2::new(&mesh, 0, options, || false)
                .unwrap()
                .with_traction_faces(&selected, || false)
                .unwrap()
                .with_kinetic_pressure_faces(&inlet, || false)
                .unwrap()
                .with_traction_faces(&selected, || false),
            Err(Error::InvalidInput(
                "P2 set traction faces before kinetic pressure faces"
            ))
        ));
        assert!(matches!(
            P2::new(&mesh, 0, options, || false)
                .unwrap()
                .with_traction_faces(&selected, || false)
                .unwrap()
                .with_kinetic_pressure_faces(&inlet, || true),
            Err(Error::Cancelled)
        ));
    }
}
