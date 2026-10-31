#![cfg(feature = "p2-fsi")]
use hemo_core::Error;
use hemo_coupling::{
    surface_overlap::{CoplanarMortar, MortarOptions, OverlapOptions},
    tetra_p2_fsi::{self, Inputs as FsiInputs, MortarFsiOptions, MortarTrialOptions},
    tetra_p2_hydrostatic::{self, MortarInitializationOptions},
    tetra_p2_steady_fsi,
};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{
    Material,
    dynamics::{DynamicBody, FixedDof},
};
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

#[test]
fn crossing_mortar_initializes_hydrostatic_and_flowing_states_for_dynamic_steps() {
    let fluid = grid(3, 0., 1.);
    let solid = grid(2, -1., 1.);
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
        .filter(|(_, p)| p.z == -1.)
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
    let groups: Vec<Vec<usize>> = [0., 1.]
        .into_iter()
        .map(|x| {
            fluid
                .boundary_faces()
                .iter()
                .enumerate()
                .filter_map(|(i, f)| {
                    f.vertices()
                        .iter()
                        .all(|&v| fluid.vertices_m()[v as usize].x == x)
                        .then_some(i)
                })
                .collect()
        })
        .collect();
    let ports: Vec<_> = groups.iter().flatten().copied().collect();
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
    let zero_solid = vec![[0.; 3]; solid.vertices_m().len()];
    let zero_fluid = vec![[0.; 3]; model.nodes_m().len()];
    let delta = vec![[0.; 3]; fluid.vertices_m().len()];
    let fixed_point = tetra_p2_hydrostatic::Options {
        maximum_iterations: 40,
        relaxation: 0.7,
        absolute_displacement_tolerance_m: 1e-11,
        relative_displacement_tolerance: 0.,
        absolute_force_tolerance_n: 1e-9,
        relative_force_tolerance: 0.,
        ..Default::default()
    };
    let bound = tetra_p2_hydrostatic::mortar_work_bound(&interface, fixed_point.maximum_iterations)
        .unwrap();
    assert_eq!(bound, 160_000_000);
    let mortar = MortarInitializationOptions {
        maximum_gap_m: 1e-5,
        minimum_opposition_cos: 0.99,
        maximum_total_mortar_work: bound,
    };
    assert!(matches!(
        tetra_p2_hydrostatic::initialize_mortar(
            &interface,
            &model,
            &body,
            0.2,
            &zero_solid,
            fixed_point,
            MortarInitializationOptions {
                maximum_total_mortar_work: bound - 1,
                ..mortar
            },
            || false
        ),
        Err(Error::ResourceLimit("FSI initialization mortar work"))
    ));
    assert!(matches!(
        tetra_p2_hydrostatic::initialize_mortar(
            &interface,
            &model,
            &body,
            0.2,
            &zero_solid,
            fixed_point,
            MortarInitializationOptions {
                minimum_opposition_cos: 0.,
                ..mortar
            },
            || false
        ),
        Err(Error::InvalidInput("FSI initialization mortar options"))
    ));
    assert!(matches!(
        tetra_p2_hydrostatic::initialize_mortar(
            &interface,
            &model,
            &body,
            0.2,
            &zero_solid,
            fixed_point,
            mortar,
            || true
        ),
        Err(Error::Cancelled)
    ));
    let uniform = vec![0.2; ports.len()];
    assert!(matches!(
        tetra_p2_hydrostatic::initialize_mortar(
            &interface,
            &model,
            &body,
            0.2,
            &zero_solid,
            fixed_point,
            MortarInitializationOptions {
                maximum_gap_m: 1e-7,
                ..mortar
            },
            || false,
        ),
        Err(Error::InvalidInput("mortar current gap"))
    ));
    let steady_options = tetra_p2_steady_fsi::Options {
        fixed_point,
        ..Default::default()
    };
    let make_inputs = |pressures| tetra_p2_steady_fsi::Inputs {
        face_pressures_pa: pressures,
        port_traction_offsets_pa: None,
        fluid_body_force_n_m3: &zero_fluid,
        external_solid_force_n: &zero_solid,
    };
    assert!(matches!(
        tetra_p2_steady_fsi::initialize_mortar(
            &interface,
            &model,
            &body,
            make_inputs(&uniform),
            steady_options,
            MortarInitializationOptions {
                maximum_total_mortar_work: bound - 1,
                ..mortar
            },
            || false
        ),
        Err(Error::ResourceLimit("FSI initialization mortar work"))
    ));
    let hydro = tetra_p2_hydrostatic::initialize_mortar(
        &interface,
        &model,
        &body,
        0.2,
        &zero_solid,
        fixed_point,
        mortar,
        || false,
    )
    .unwrap();
    assert!(hydro.iterations() > 1);
    assert!(
        hydro
            .solid()
            .displacement_m()
            .iter()
            .flatten()
            .any(|x| x.abs() > 1e-8)
    );
    assert!(hydro.maximum_free_force_residual_n() <= fixed_point.absolute_force_tolerance_n);
    let hydro_geometry = interface
        .measure_configuration(
            hydro.fluid_mesh(),
            &hemo_solver_3d::tetra_ale::Kinematics::new(
                &solid,
                hydro.solid().displacement_m(),
                1.,
                fixed_point.ale,
                || false,
            )
            .unwrap()
            .into_endpoint_mesh(),
            || false,
        )
        .unwrap();
    hydro_geometry
        .admit(mortar.maximum_gap_m, mortar.minimum_opposition_cos)
        .unwrap();
    assert!(hydro_geometry.maximum_gap_m < 5e-6);
    eprintln!(
        "measured hydrostatic gap_m={:.17e}, force_residual_n={:.17e}",
        hydro_geometry.maximum_gap_m,
        hydro.maximum_free_force_residual_n()
    );
    let steady = tetra_p2_steady_fsi::initialize_mortar(
        &interface,
        &model,
        &body,
        make_inputs(&uniform),
        steady_options,
        mortar,
        || false,
    )
    .unwrap();
    let hydro_vs_steady = hydro
        .solid()
        .displacement_m()
        .iter()
        .flatten()
        .zip(steady.solid().displacement_m().iter().flatten())
        .map(|(a, b)| (a - b).abs())
        .fold(0., f64::max);
    assert!(
        hydro_vs_steady < 1e-9,
        "uniform displacement difference {hydro_vs_steady}"
    );
    let endpoint_model = Model::new(
        hydro.fluid_mesh(),
        model.gauge_vertex(),
        model.options(),
        || false,
    )
    .unwrap()
    .with_traction_faces(&ports, || false)
    .unwrap();
    let old_fluid = hydro.fluid_state(&endpoint_model).unwrap();
    let fsi_options = MortarTrialOptions {
        fsi: tetra_p2_fsi::Options {
            maximum_iterations: 30,
            relaxation: 0.7,
            absolute_displacement_tolerance_m: 1e-11,
            absolute_old_force_tolerance_n: 1e-8,
            maximum_sparse_work: 31_000_000_000,
            ..Default::default()
        },
        mortar: MortarFsiOptions {
            maximum_gap_m: 1e-5,
            minimum_opposition_cos: 0.99,
            absolute_interface_power_tolerance_w: 1e-12,
            relative_interface_power_tolerance: 1e-9,
            maximum_total_mortar_work: 214_000_000,
        },
    };
    let fsi_inputs = |pressures| FsiInputs {
        fluid_mode: Mode::Stokes,
        other_fluid_increment_m: &delta,
        fluid_body_force_n_m3: &zero_fluid,
        port_pressure_pa: pressures,
        old_port_pressure_pa: Some(pressures),
        port_traction_offsets: None,
        old_external_solid_force_n: &zero_solid,
        new_external_solid_force_n: &zero_solid,
    };
    let hydro_step = tetra_p2_fsi::trial_mortar(
        &interface,
        &old_fluid,
        hydro.solid(),
        0.01,
        fsi_inputs(&uniform),
        fsi_options,
        || false,
    )
    .unwrap();
    assert!(hydro_step.diagnostics.old_force_residual_n < 1e-8);
    let pressure: Vec<_> = ports
        .iter()
        .map(|f| if groups[0].contains(f) { 0.2 } else { 0.1 })
        .collect();
    let flowing = tetra_p2_steady_fsi::initialize_mortar(
        &interface,
        &model,
        &body,
        make_inputs(&pressure),
        steady_options,
        mortar,
        || false,
    )
    .unwrap();
    let flowing_model = Model::new(
        flowing.fluid_mesh(),
        model.gauge_vertex(),
        model.options(),
        || false,
    )
    .unwrap()
    .with_traction_faces(&ports, || false)
    .unwrap();
    let flowing_state = flowing.fluid_state(&flowing_model).unwrap();
    assert!(
        flowing_state
            .velocity_m_s()
            .iter()
            .flatten()
            .any(|x| x.abs() > 1e-5)
    );
    let flowing_step = tetra_p2_fsi::trial_mortar(
        &interface,
        &flowing_state,
        flowing.solid(),
        0.01,
        fsi_inputs(&pressure),
        fsi_options,
        || false,
    )
    .unwrap();
    assert!(flowing_step.diagnostics.old_force_residual_n < 1e-8);
    let nonlinear = hemo_solver_3d::tetra_stokes::NonlinearOptions {
        maximum_solves: 16,
        absolute_defect_n: 1e-12,
        relative_defect: 1e-10,
        ..Default::default()
    };
    let nonlinear_steady = tetra_p2_steady_fsi::initialize_mortar(
        &interface,
        &model,
        &body,
        make_inputs(&pressure),
        tetra_p2_steady_fsi::Options {
            fluid_mode: tetra_p2_steady_fsi::FluidMode::NavierStokes(nonlinear),
            maximum_total_sparse_work: 1_000_000_000_000,
            ..steady_options
        },
        mortar,
        || false,
    )
    .unwrap();
    assert!(nonlinear_steady.fluid_diagnostics().solves > 1);
    assert!(
        nonlinear_steady.fluid_diagnostics().nonlinear_defect_n
            <= nonlinear.absolute_defect_n
                + nonlinear.relative_defect
                    * nonlinear_steady.fluid_diagnostics().nonlinear_scale_n
    );
    let nonlinear_model = Model::new(
        nonlinear_steady.fluid_mesh(),
        model.gauge_vertex(),
        model.options(),
        || false,
    )
    .unwrap()
    .with_traction_faces(&ports, || false)
    .unwrap();
    let nonlinear_state = nonlinear_steady.fluid_state(&nonlinear_model).unwrap();
    let nonlinear_difference = nonlinear_state
        .velocity_m_s()
        .iter()
        .flatten()
        .zip(flowing_state.velocity_m_s().iter().flatten())
        .map(|(a, b)| (a - b).abs())
        .fold(0f64, f64::max);
    assert!(nonlinear_difference > 1e-8);
    let wrong_density_model = Model::new(
        nonlinear_steady.fluid_mesh(),
        model.gauge_vertex(),
        FluidOptions {
            density_kg_m3: 2.,
            ..model.options()
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(&ports, || false)
    .unwrap();
    assert!(matches!(
        nonlinear_steady.fluid_state(&wrong_density_model),
        Err(Error::InvalidInput("steady FSI fluid model mismatch"))
    ));
    let nonlinear_step = tetra_p2_fsi::trial_mortar(
        &interface,
        &nonlinear_state,
        nonlinear_steady.solid(),
        0.01,
        FsiInputs {
            fluid_mode: Mode::Nonlinear(nonlinear),
            ..fsi_inputs(&pressure)
        },
        MortarTrialOptions {
            fsi: tetra_p2_fsi::Options {
                maximum_sparse_work: 500_000_000_000,
                ..fsi_options.fsi
            },
            ..fsi_options
        },
        || false,
    )
    .unwrap();
    assert!(nonlinear_step.diagnostics.old_force_residual_n < 1e-8);
    eprintln!(
        "nonlinear_steady_solves={} defect_n={:.17e} velocity_difference_m_s={:.17e}",
        nonlinear_steady.fluid_diagnostics().solves,
        nonlinear_steady.fluid_diagnostics().nonlinear_defect_n,
        nonlinear_difference
    );
    assert_eq!(hydro.solid().time_s(), 0.);
    assert_eq!(flowing.solid().time_s(), 0.);
    eprintln!(
        "hydro_iters={} steady_iters={} flowing_iters={} hydro_gap_m={:.17e} uniform_solid_difference_m={:.17e} flowing_step_old_force_n={:.17e}",
        hydro.iterations(),
        steady.iterations(),
        flowing.iterations(),
        hydro_geometry.maximum_gap_m,
        hydro_vs_steady,
        flowing_step.diagnostics.old_force_residual_n
    );
}
