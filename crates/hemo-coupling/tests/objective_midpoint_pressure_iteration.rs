#![cfg(feature = "p2-fsi-circulation")]

use hemo_coupling::surface_overlap::{
    ChartPatch, CoplanarMortar, MortarOptions, ObjectiveMidpointForceLimits,
    ObjectiveMidpointOptions, ObjectiveMortar, ObjectiveOptions, ObjectiveSecantOptions,
    OverlapOptions,
};
use hemo_geom::{Point3, volume::TetrahedralMesh};

fn height(x: f64, y: f64) -> f64 {
    0.01 * (x * x + y * y)
}
fn grid(n: usize, solid: bool) -> TetrahedralMesh {
    let id = |x: usize, y: usize, z: usize| ((x * (n + 1) + y) * (n + 1) + z) as u32;
    let mut points = Vec::new();
    for x in 0..=n {
        for y in 0..=n {
            for z in 0..=n {
                let a = x as f64 / n as f64;
                let b = y as f64 / n as f64;
                points.push(Point3::new(
                    a,
                    b,
                    height(a, b) + z as f64 / n as f64 - if solid { 1. } else { 0. },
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
                    let mut p = [x, y, z];
                    let mut cell = [id(x, y, z); 4];
                    for (i, axis) in order.into_iter().enumerate() {
                        p[axis] += 1;
                        cell[i + 1] = id(p[0], p[1], p[2]);
                    }
                    cells.push(cell);
                }
            }
        }
    }
    TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap()
}
fn faces(mesh: &TetrahedralMesh) -> Vec<usize> {
    mesh.boundary_faces()
        .iter()
        .enumerate()
        .filter_map(|(i, f)| {
            f.vertices()
                .iter()
                .all(|&v| {
                    let p = mesh.vertices_m()[v as usize];
                    (p.z - height(p.x, p.y)).abs() < 1e-12
                })
                .then_some(i)
        })
        .collect()
}
fn uv(mesh: &TetrahedralMesh) -> Vec<[f64; 2]> {
    mesh.vertices_m().iter().map(|p| [p.x, p.y]).collect()
}
fn options(pair_checks: usize, gap: f64) -> OverlapOptions {
    OverlapOptions {
        distance_tolerance_m: gap,
        relative_area_tolerance: 1e-10,
        maximum_pair_checks: pair_checks,
    }
}
fn parameters() -> ObjectiveOptions {
    ObjectiveOptions {
        minimum_reference_span_m: 1e-6,
        minimum_current_edge_ratio: 0.01,
        maximum_current_edge_ratio: 10.,
        minimum_sine_angle: 0.01,
        maximum_relative_gap: 0.05,
    }
}
use hemo_coupling::tetra_p2_fsi::{
    self, Inputs, MortarFsiOptions, ObjectiveMidpointTrialOptions, Options,
};
use hemo_mechanics::{
    Material,
    dynamics::{DynamicBody, FixedDof},
};
use hemo_solver_3d::tetra_p2::{Mode, Model, Options as FluidOptions, TimeScheme};

#[test]
fn pressure_iteration_gate_checks_actual_iterates_and_rejects_exhaustion() {
    let fluid = grid(3, false);
    let solid = grid(2, true);
    let ff = faces(&fluid);
    let sf = faces(&solid);
    let fu = uv(&fluid);
    let su = uv(&solid);
    let chart = ChartPatch {
        fluid_faces: &ff,
        solid_faces: &sf,
        fluid_uv: &fu,
        solid_uv: &su,
    };
    let base = CoplanarMortar::build_charted(
        &fluid,
        &solid,
        &[chart],
        options(1000, 0.005),
        0.99,
        MortarOptions {
            maximum_work: 1_000_000,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    let mortar = ObjectiveMortar::new(base, parameters(), || false).unwrap();
    let fixed: Vec<_> = solid
        .vertices_m()
        .iter()
        .enumerate()
        .filter(|(_, p)| (p.z - height(p.x, p.y) + 1.).abs() < 1e-12)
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
    let zs = vec![[0.; 3]; solid.vertices_m().len()];
    let old_solid = body.initial_state(&zs, &zs, &zs, || false).unwrap();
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
                        .all(|&v| (fluid.vertices_m()[v as usize].x - x).abs() < 1e-12)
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
            sparse: hemo_solver_3d::tetra_stokes::SparseOptions {
                relative_residual_tolerance: 1e-13,
                ..Default::default()
            },
            ..Default::default()
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(&ports, || false)
    .unwrap();
    let zero = vec![[0.; 3]; model.nodes_m().len()];
    let old_fluid = model
        .initialize_with_momentum_residual(&zero, &vec![0.; fluid.vertices_m().len()], &zero, 0.)
        .unwrap();
    let boundary = vec![[0.; 3]; fluid.vertices_m().len()];
    let opts = ObjectiveMidpointTrialOptions {
        fsi: Options {
            time_scheme: TimeScheme::Midpoint,
            maximum_iterations: 30,
            relaxation: 0.7,
            absolute_displacement_tolerance_m: 1e-11,
            maximum_sparse_work: 31_000_000_000,
            ..Default::default()
        },
        mortar: MortarFsiOptions {
            maximum_gap_m: 0.005,
            minimum_opposition_cos: 0.99,
            absolute_interface_power_tolerance_w: 1e-12,
            relative_interface_power_tolerance: 1e-9,
            maximum_total_mortar_work: 7_000_000_000,
        },
        step: ObjectiveMidpointOptions {
            secant: ObjectiveSecantOptions {
                quadrature_panels: 4,
                absolute_displacement_tolerance_m: 1e-11,
                relative_displacement_tolerance: 1e-11,
                maximum_path_intervals: 128,
                maximum_total_work: 40_000_000,
            },
            absolute_stage_velocity_tolerance_m_s: 1e-9,
            relative_stage_velocity_tolerance: 0.,
            absolute_endpoint_velocity_tolerance_m_s: 1e-6,
            relative_endpoint_velocity_tolerance: 0.,
            maximum_total_work: 100_000_000,
        },
        force: ObjectiveMidpointForceLimits {
            absolute_power_tolerance_w: 1e-9,
            relative_power_tolerance: 0.,
            absolute_resultant_tolerance_n: 1e-9,
            relative_resultant_tolerance: 0.,
            absolute_moment_tolerance_nm: 1e-6,
            relative_moment_tolerance: 0.,
            maximum_total_work: 50_000_000,
        },
        history_displacement_tolerance_m: 1e-9,
        history_velocity_tolerance_m_s: 1e-7,
        old_fluid_geometry_tolerance_m: 1e-9,
    };

    let dt = 0.01;
    let old_pressure = vec![0.; ports.len()];
    let new_pressure = vec![0.2; ports.len()];
    let inputs = || Inputs {
        fluid_mode: Mode::Stokes,
        other_fluid_increment_m: &boundary,
        fluid_body_force_n_m3: &zero,
        port_pressure_pa: &new_pressure,
        old_port_pressure_pa: Some(&old_pressure),
        port_traction_offsets: None,
        old_external_solid_force_n: &zs,
        new_external_solid_force_n: &zs,
    };
    let mut test_opts = opts;
    test_opts.fsi.absolute_displacement_tolerance_m = 1.;
    test_opts.fsi.relative_displacement_tolerance = 0.;
    test_opts.fsi.absolute_interface_velocity_tolerance_m_s = 1.;
    test_opts.fsi.absolute_pressure_iteration_tolerance_pa = Some(1e-8);
    let mut previous: Option<Vec<f64>> = None;
    let mut seen = 0;
    let mut pressure_rejections = 0;
    let trial = tetra_p2_fsi::trial_objective_midpoint_diagnostic(
        &mortar,
        None,
        &old_fluid,
        &old_solid,
        dt,
        inputs(),
        test_opts,
        |observation| {
            let independently_computed = previous.as_ref().map(|old| {
                old.iter()
                    .zip(observation.pressure_pa)
                    .map(|(a, b)| (a - b).abs())
                    .fold(0f64, f64::max)
            });
            assert_eq!(
                observation.pressure_iteration_change_pa,
                independently_computed
            );
            if observation.check == tetra_p2_fsi::IterationCheck::PressureIteration {
                pressure_rejections += 1;
            }
            previous = Some(observation.pressure_pa.to_vec());
            seen += 1;
            Ok(())
        },
        || false,
    )
    .unwrap();
    assert!(seen >= 2 && pressure_rejections > 0);
    assert_eq!(seen, trial.physical.diagnostics.iterations);
    assert!(
        trial
            .physical
            .diagnostics
            .pressure_iteration_change_pa
            .unwrap()
            <= 1e-8
    );
    let encoded = serde_json::to_vec(&trial.physical.diagnostics).unwrap();
    let decoded: tetra_p2_fsi::Diagnostics = serde_json::from_slice(&encoded).unwrap();
    assert_eq!(
        decoded.pressure_iteration_change_pa,
        trial.physical.diagnostics.pressure_iteration_change_pa
    );
    let mut one = test_opts;
    one.fsi.maximum_iterations = 1;
    let mut observed_pressure_rejection = false;
    let error = tetra_p2_fsi::trial_objective_midpoint_diagnostic(
        &mortar,
        None,
        &old_fluid,
        &old_solid,
        dt,
        inputs(),
        one,
        |observation| {
            observed_pressure_rejection =
                observation.check == tetra_p2_fsi::IterationCheck::PressureIteration;
            Ok(())
        },
        || false,
    );
    assert!(observed_pressure_rejection);
    assert!(matches!(
        error,
        Err(hemo_core::Error::Numerical("FSI coupling did not converge"))
    ));
    let mut invalid = test_opts;
    invalid.fsi.absolute_pressure_iteration_tolerance_pa = Some(f64::NAN);
    assert!(matches!(
        tetra_p2_fsi::trial_objective_midpoint(
            &mortar,
            None,
            &old_fluid,
            &old_solid,
            dt,
            inputs(),
            invalid,
            || false
        ),
        Err(hemo_core::Error::InvalidInput("FSI options or timestep"))
    ));
    let mut disabled = test_opts;
    disabled.fsi.absolute_pressure_iteration_tolerance_pa = None;
    let result = tetra_p2_fsi::trial_objective_midpoint(
        &mortar,
        None,
        &old_fluid,
        &old_solid,
        dt,
        inputs(),
        disabled,
        || false,
    )
    .unwrap();
    assert!(
        result
            .physical
            .diagnostics
            .pressure_iteration_change_pa
            .is_none()
    );
    let legacy = serde_json::to_value(result.physical.diagnostics).unwrap();
    assert!(legacy.get("pressure_iteration_change_pa").is_none());
    let restored: tetra_p2_fsi::Diagnostics = serde_json::from_value(legacy).unwrap();
    assert!(restored.pressure_iteration_change_pa.is_none());
}
