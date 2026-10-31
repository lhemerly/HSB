#![cfg(feature = "p2-fsi-circulation")]
use hemo_core::Error;
use hemo_coupling::surface_overlap::{
    ChartPatch, CoplanarMortar, MortarOptions, ObjectiveMidpointForceLimits,
    ObjectiveMidpointOptions, ObjectiveMortar, ObjectiveOptions, ObjectiveSecantOptions,
    OverlapOptions,
};
use hemo_geom::{Point3, volume::TetrahedralMesh};

fn height(x: f64, y: f64) -> f64 {
    0.001 * (x * x + y * y)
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

mod common;
use hemo_coupling::{
    tetra_multiscale::{Limits, Port},
    tetra_p2_fsi,
    tetra_p2_fsi_circulation::{
        self as coupled, HyperelasticObjectiveMidpointOld, Inputs,
        ObjectiveMidpointCirculationOptions, Options,
    },
};
use hemo_mechanics::{
    dynamics::FixedDof,
    hyperelastic::{Material, dynamics::DynamicBody},
};
use hemo_solver_1d::network::AdvanceBudget;
use hemo_solver_3d::tetra_p2::{Mode, Model, Options as FluidOptions};

#[test]
fn finite_objective_midpoint_run_preserves_history_and_retry_work() {
    let f0 = grid(2, false);
    let s0 = grid(1, true);
    let ff = faces(&f0);
    let sf = faces(&s0);
    let fixed: Vec<_> = s0
        .vertices_m()
        .iter()
        .enumerate()
        .filter(|(_, p)| (p.z - height(p.x, p.y) + 1.).abs() < 1e-12)
        .flat_map(|(vertex, _)| (0..3).map(move |axis| FixedDof { vertex, axis }))
        .collect();
    let scale = |m: TetrahedralMesh| {
        TetrahedralMesh::new(
            m.vertices_m()
                .iter()
                .map(|p| Point3::new(0.001 * p.x, 0.001 * p.y, 0.001 * p.z))
                .collect(),
            m.cells().to_vec(),
            Default::default(),
            || false,
        )
        .unwrap()
    };
    let fluid = scale(f0);
    let solid = scale(s0);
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
        options(1000, 2e-6),
        0.99,
        MortarOptions {
            maximum_work: 1_000_000,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    let mortar = ObjectiveMortar::new(
        base,
        ObjectiveOptions {
            minimum_reference_span_m: 1e-9,
            ..parameters()
        },
        || false,
    )
    .unwrap();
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
    let zs = vec![[0.; 3]; solid.vertices_m().len()];
    let old_solid = body.initial_state(&zs, &zs, &zs, || false).unwrap();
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
    let circuit = common::passive([0., 0.], 0.0001, false);
    let pressure = vec![0.; selected.len()];
    let old = HyperelasticObjectiveMidpointOld {
        interface: &mortar,
        previous: None,
        fluid: &old_fluid,
        solid: &old_solid,
        circulation: &circuit,
        face_pressure_pa: &pressure,
    };
    let boundary = vec![[0.; 3]; fluid.vertices_m().len()];
    let inputs = Inputs {
        dt_s: 0.0001,
        fluid_mode: Mode::Stokes,
        other_fluid_increment_m: &boundary,
        fluid_body_force_n_m3: &zero,
        port_traction_offsets: None,
        old_external_solid_force_n: &zs,
        new_external_solid_force_n: &zs,
    };
    let opts = Options {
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
            time_scheme: hemo_solver_3d::tetra_p2::TimeScheme::Midpoint,
            maximum_iterations: 25,
            absolute_displacement_tolerance_m: 1e-14,
            absolute_interface_velocity_tolerance_m_s: 1e-9,
            ..Default::default()
        },
        maximum_fsi_evaluations: 16,
        ..Default::default()
    };

    let step = ObjectiveMidpointOptions {
        secant: ObjectiveSecantOptions {
            quadrature_panels: 4,
            absolute_displacement_tolerance_m: 1e-14,
            relative_displacement_tolerance: 1e-11,
            maximum_path_intervals: 128,
            maximum_total_work: 40_000_000,
        },
        absolute_stage_velocity_tolerance_m_s: 1e-9,
        relative_stage_velocity_tolerance: 0.,
        absolute_endpoint_velocity_tolerance_m_s: 1e-6,
        relative_endpoint_velocity_tolerance: 0.,
        maximum_total_work: 100_000_000,
    };
    let force = ObjectiveMidpointForceLimits {
        absolute_power_tolerance_w: 1e-14,
        relative_power_tolerance: 1e-9,
        absolute_resultant_tolerance_n: 1e-12,
        relative_resultant_tolerance: 1e-9,
        absolute_moment_tolerance_nm: 1e-12,
        relative_moment_tolerance: 1e-9,
        maximum_total_work: 50_000_000,
    };
    let per = tetra_p2_fsi::objective_midpoint_mortar_work_bound(
        &mortar,
        opts.fsi.maximum_iterations,
        step,
        force,
    )
    .unwrap();
    let total = coupled::objective_midpoint_mortar_work_bound(
        &mortar,
        opts.fsi.maximum_iterations,
        step,
        force,
        opts.maximum_fsi_evaluations,
    )
    .unwrap();
    let limits = ObjectiveMidpointCirculationOptions {
        fsi: tetra_p2_fsi::MortarFsiOptions {
            maximum_gap_m: 2e-6,
            minimum_opposition_cos: 0.99,
            absolute_interface_power_tolerance_w: 1e-14,
            relative_interface_power_tolerance: 1e-9,
            maximum_total_mortar_work: per,
        },
        step,
        force,
        history_displacement_tolerance_m: 1e-12,
        history_velocity_tolerance_m_s: 1e-8,
        old_fluid_geometry_tolerance_m: 1e-12,
        maximum_total_mortar_work: total,
    };
    let budget = AdvanceBudget {
        maximum_steps: 10000,
        maximum_attempts: 20000,
    };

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
    let cap = per * 64;
    assert!(matches!(
        coupled::run_hyperelastic_objective_midpoint(
            old,
            &[inputs],
            &opts,
            limits,
            budget,
            run_budget,
            per - 1,
            || false
        ),
        Err(Error::ResourceLimit("FSI circulation run budget"))
    ));
    let (first, observations) = coupled::run_hyperelastic_objective_midpoint_observed(
        old,
        &[inputs],
        &opts,
        limits,
        budget,
        run_budget,
        cap,
        |fsi, circuit, _, record| {
            assert_eq!(fsi.solid().time_s(), circuit.time_seconds());
            Ok(record.time_s)
        },
        || false,
    )
    .unwrap();
    assert_eq!(observations, vec![inputs.dt_s]);
    assert_eq!(first.steps().len(), 1);
    assert_eq!(
        first.mortar_usage().admitted_work,
        per * first.usage().fsi_evaluations as u64
    );
    let next_model = first.fsi().endpoint_model(|| false).unwrap();
    let next_fluid = first.fsi().bind_fluid(&next_model).unwrap();
    let manual = coupled::trial_hyperelastic_objective_midpoint(
        HyperelasticObjectiveMidpointOld {
            interface: &mortar,
            previous: Some(first.interface()),
            fluid: &next_fluid,
            solid: first.fsi().solid(),
            circulation: first.circulation(),
            face_pressure_pa: first.fsi().endpoint_port_pressure_pa(),
        },
        inputs,
        &opts,
        limits,
        budget,
        || false,
    )
    .unwrap();
    let continued = coupled::continue_hyperelastic_objective_midpoint_run(
        &first,
        &mortar,
        &[inputs],
        &opts,
        limits,
        budget,
        || false,
    )
    .unwrap();
    assert_eq!(continued.steps().len(), 2);
    assert_eq!(continued.initial_volumes_m3(), first.initial_volumes_m3());
    assert_eq!(
        continued.mortar_usage().admitted_work,
        per * continued.usage().fsi_evaluations as u64
    );
    assert_eq!(
        continued.fsi().velocity_m_s(),
        manual.trial.fsi().velocity_m_s()
    );
    assert_eq!(
        continued.interface().endpoint_structural_force_n(),
        manual.history.endpoint_structural_force_n()
    );
    assert_eq!(
        continued.interface().endpoint_fluid_residual_n(),
        manual.history.endpoint_fluid_residual_n()
    );
    assert_eq!(
        continued.circulation().volumes_m3(),
        manual.trial.circulation().volumes_m3()
    );
    let combined = coupled::run_hyperelastic_objective_midpoint(
        old,
        &[inputs, inputs],
        &opts,
        limits,
        budget,
        run_budget,
        cap,
        || false,
    )
    .unwrap();
    assert_eq!(combined.usage(), continued.usage());
    assert_eq!(combined.mortar_usage(), continued.mortar_usage());
    assert_eq!(
        combined.fsi().velocity_m_s(),
        continued.fsi().velocity_m_s()
    );
    let changed = Options {
        source_profile: coupled::SourceProfile::Constant,
        ..opts.clone()
    };
    assert!(matches!(
        coupled::continue_hyperelastic_objective_midpoint_run(
            &first,
            &mortar,
            &[inputs],
            &changed,
            limits,
            budget,
            || false
        ),
        Err(Error::InvalidInput(
            "FSI circulation continuation definition"
        ))
    ));
    use coupled::HyperelasticObjectiveMidpointContinuationObserved as Attempt;
    let first = match coupled::attempt_continue_hyperelastic_objective_midpoint_observed(
        first,
        &mortar,
        inputs,
        &opts,
        limits,
        budget,
        |_, _, _, _| Err::<(), _>(Error::Numerical("observer rejected")),
        || false,
    ) {
        Attempt::Rejected {
            run,
            error: Error::Numerical("observer rejected"),
            reservation_charged: true,
        } => run,
        _ => panic!("failed admitted attempt must retain work reservations"),
    };
    assert_eq!(first.steps().len(), 1);
    assert_eq!(first.mortar_usage().retry_reserved_work, total);
    assert_eq!(
        first.retry_reservations().fsi_evaluations,
        opts.maximum_fsi_evaluations
    );
    let advanced = match coupled::attempt_continue_hyperelastic_objective_midpoint(
        first,
        &mortar,
        inputs,
        &opts,
        limits,
        budget,
        || false,
    ) {
        coupled::HyperelasticObjectiveMidpointContinuationAttempt::Advanced(run) => run,
        _ => panic!("retry must succeed with remaining budget"),
    };
    assert_eq!(advanced.mortar_usage().retry_reserved_work, total);
    assert_eq!(advanced.usage(), continued.usage());
    assert_eq!(
        advanced.fsi().velocity_m_s(),
        continued.fsi().velocity_m_s()
    );
    assert_eq!(
        advanced.interface().endpoint_structural_force_n(),
        continued.interface().endpoint_structural_force_n()
    );
    assert_eq!(old_solid.time_s(), 0.);
    assert_eq!(old_fluid.time_s(), 0.);
}
