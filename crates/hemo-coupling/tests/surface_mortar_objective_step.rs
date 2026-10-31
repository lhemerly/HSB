#![cfg(feature = "surface-traction")]
use hemo_core::Error;
use hemo_coupling::surface_overlap::{
    ChartPatch, CoplanarMortar, MortarOptions, ObjectiveMortar, ObjectiveOptions,
    ObjectiveStepOptions, OverlapOptions,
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
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|i| a[i] * b[i]).sum()
}

fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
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
fn base<'a>(
    fluid: &'a TetrahedralMesh,
    solid: &'a TetrahedralMesh,
    ff: &[usize],
    sf: &[usize],
    fu: &[[f64; 2]],
    su: &[[f64; 2]],
) -> CoplanarMortar<'a> {
    let chart = ChartPatch {
        fluid_faces: ff,
        solid_faces: sf,
        fluid_uv: fu,
        solid_uv: su,
    };
    CoplanarMortar::build_charted(
        fluid,
        solid,
        &[chart],
        options(325, 0.005),
        0.99,
        MortarOptions::default(),
        || false,
    )
    .unwrap()
}

fn step_options() -> ObjectiveStepOptions {
    ObjectiveStepOptions {
        absolute_velocity_tolerance_m_s: 1e-12,
        relative_velocity_tolerance: 1e-12,
        minimum_deformation_fraction: 1e-8,
        minimum_normalized_pivot: 1e-10,
        maximum_correction_gain: 10.,
        maximum_rigid_leakage: 1e-8,
        maximum_total_work: 1_000_000_000,
    }
}

#[test]
fn newmark_endpoint_transfer_preserves_secant_work_and_current_wrench() {
    let fluid = grid(2, false);
    let solid = grid(3, true);
    let ff = faces(&fluid);
    let sf = faces(&solid);
    let fu = uv(&fluid);
    let su = uv(&solid);
    let mortar = ObjectiveMortar::new(
        base(&fluid, &solid, &ff, &sf, &fu, &su),
        parameters(),
        || false,
    )
    .unwrap();
    let u0: Vec<_> = solid
        .vertices_m()
        .iter()
        .map(|p| [0.002 * p.x * p.y, -0.001 * p.x * p.z, 0.001 * p.y * p.y])
        .collect();
    let u1: Vec<_> = solid
        .vertices_m()
        .iter()
        .map(|p| [0.01 * p.x * p.y, -0.02 * p.x * p.z, 0.015 * p.y * p.y])
        .collect();
    let v0: Vec<_> = solid
        .vertices_m()
        .iter()
        .map(|p| [0.01 * p.x, -0.01 * p.y, 0.005 * p.z])
        .collect();
    let dt = 0.1;
    let step = mortar
        .newmark_step(&u0, &u1, &v0, dt, step_options(), || false)
        .unwrap();
    let diag = step.diagnostics();
    assert!(diag.corrected && diag.mismatch_before_m_s > 1e-10 && diag.mismatch_after_m_s < 1e-12);
    assert_eq!(
        diag.construction_work_bound,
        mortar.newmark_work_bound().unwrap()
    );
    assert!(matches!(
        mortar.newmark_step(
            &u0,
            &u1,
            &v0,
            dt,
            ObjectiveStepOptions {
                maximum_correction_gain: 1e-12,
                ..step_options()
            },
            || false
        ),
        Err(Error::InvalidInput("objective step correction gain"))
    ));
    assert!(matches!(
        mortar.newmark_step(
            &u0,
            &u1,
            &v0,
            dt,
            ObjectiveStepOptions {
                minimum_deformation_fraction: 1.,
                ..step_options()
            },
            || false
        ),
        Err(Error::InvalidInput("objective step rigid secant mismatch"))
    ));
    if diag.rigid_leakage > 1e-18 {
        assert!(matches!(
            mortar.newmark_step(
                &u0,
                &u1,
                &v0,
                dt,
                ObjectiveStepOptions {
                    maximum_rigid_leakage: 1e-18,
                    ..step_options()
                },
                || false
            ),
            Err(Error::InvalidInput("objective step rigid leakage"))
        ));
    }
    assert!(matches!(
        mortar.newmark_step(
            &u0,
            &u1,
            &v0,
            dt,
            ObjectiveStepOptions {
                maximum_total_work: diag.construction_work_bound - 1,
                ..step_options()
            },
            || false
        ),
        Err(Error::ResourceLimit("objective step work"))
    ));
    let projected = step
        .velocity(step.structural_velocity_m_s(), || false)
        .unwrap();
    let mut velocity_error = 0f64;
    for (a, b) in projected.values.iter().zip(step.wall_velocity_m_s()) {
        for k in 0..3 {
            velocity_error = velocity_error.max((a[k] - b[k]).abs());
        }
    }
    assert!(velocity_error < 1e-10);
    let force: Vec<_> = mortar
        .fluid_vertices()
        .iter()
        .enumerate()
        .map(|(i, _)| [i as f64, -0.1 * i as f64, 1. - 0.2 * i as f64])
        .collect();
    let transferred = step.distribute_forces(&force, || false).unwrap();
    let arbitrary: Vec<_> = solid
        .vertices_m()
        .iter()
        .enumerate()
        .map(|(i, _)| {
            [
                (i % 17) as f64 / 11.,
                -((i % 11) as f64) / 9.,
                i as f64 / 90.,
            ]
        })
        .collect();
    let arb_fluid = step.velocity(&arbitrary, || false).unwrap();
    let fw: f64 = force
        .iter()
        .zip(&arb_fluid.values)
        .map(|(&f, &v)| dot(f, v))
        .sum();
    let sw: f64 = transferred
        .values
        .iter()
        .zip(&arbitrary)
        .map(|(&f, &v)| dot(f, v))
        .sum();
    assert!((fw - sw).abs() < 1e-9);
    let omega = [0.3, -0.2, 0.1];
    let translation = [0.4, -0.1, 0.5];
    let rigid: Vec<_> = solid
        .vertices_m()
        .iter()
        .zip(&u1)
        .map(|(p, u)| {
            let w = cross(omega, [p.x + u[0], p.y + u[1], p.z + u[2]]);
            std::array::from_fn(|k| translation[k] + w[k])
        })
        .collect();
    let rigid_fluid = step.velocity(&rigid, || false).unwrap();
    let mut rigid_error = 0f64;
    let mut moment_error = 0f64;
    for ((&i, u), v) in mortar
        .fluid_vertices()
        .iter()
        .zip(step.endpoint().displacement_m())
        .zip(&rigid_fluid.values)
    {
        let p = fluid.vertices_m()[i];
        let w = cross(omega, [p.x + u[0], p.y + u[1], p.z + u[2]]);
        for k in 0..3 {
            rigid_error = rigid_error.max((v[k] - translation[k] - w[k]).abs());
        }
    }
    for k in 0..3 {
        let fm: f64 = mortar
            .fluid_vertices()
            .iter()
            .zip(step.endpoint().displacement_m())
            .zip(&force)
            .map(|((&i, u), &f)| {
                let p = fluid.vertices_m()[i];
                cross([p.x + u[0], p.y + u[1], p.z + u[2]], f)[k]
            })
            .sum();
        let sm: f64 = solid
            .vertices_m()
            .iter()
            .zip(&u1)
            .zip(&transferred.values)
            .map(|((p, u), &f)| cross([p.x + u[0], p.y + u[1], p.z + u[2]], f)[k])
            .sum();
        moment_error = moment_error.max((fm - sm).abs());
        assert!(
            (force.iter().map(|f| f[k]).sum::<f64>()
                - transferred.values.iter().map(|f| f[k]).sum::<f64>())
            .abs()
                < 1e-10
        );
    }
    assert!(rigid_error < 1e-10 && moment_error < 1e-10);
    let uniform = vec![[1e8, -3e8, 5e8]; solid.vertices_m().len()];
    assert_eq!(
        step.velocity(&uniform, || false).unwrap().values,
        step.endpoint().velocity(&uniform, || false).unwrap().values
    );
    let u2: Vec<_> = solid
        .vertices_m()
        .iter()
        .map(|p| [0.012 * p.x * p.y, -0.018 * p.x * p.z, 0.016 * p.y * p.y])
        .collect();
    let next = mortar
        .continue_newmark_step(&step, &u2, dt, step_options(), || false)
        .unwrap();
    let second = next
        .velocity(next.structural_velocity_m_s(), || false)
        .unwrap();
    assert!(
        second
            .values
            .iter()
            .zip(next.wall_velocity_m_s())
            .flat_map(|(a, b)| (0..3).map(move |k| (a[k] - b[k]).abs()))
            .all(|x| x < 1e-10)
    );
    for (((u_next, u_old), &w_old), &w_next) in next
        .endpoint()
        .displacement_m()
        .iter()
        .zip(step.endpoint().displacement_m())
        .zip(step.wall_velocity_m_s())
        .zip(next.wall_velocity_m_s())
    {
        for k in 0..3 {
            assert!((w_next[k] + w_old[k] - 2. * (u_next[k] - u_old[k]) / dt).abs() < 1e-12);
        }
    }
    assert_eq!(next.structural_displacement_m(), u2);
    let other = ObjectiveMortar::new(
        base(&fluid, &solid, &ff, &sf, &fu, &su),
        parameters(),
        || false,
    )
    .unwrap();
    assert!(matches!(
        other.continue_newmark_step(&step, &u2, dt, step_options(), || false),
        Err(Error::InvalidInput("objective step operator changed"))
    ));
    #[cfg(feature = "p2-fsi-circulation")]
    if let Ok(path) = std::env::var("HEART_OBJECTIVE_STEP_TRACE") {
        let xyz = |m: &TetrahedralMesh| {
            m.vertices_m()
                .iter()
                .map(|p| [p.x, p.y, p.z])
                .collect::<Vec<_>>()
        };
        let samples:Vec<_>=mortar.base().overlap().transfer.samples().iter().map(|s|serde_json::json!({
            "face":s.face,"position":s.position_m,"bary":s.barycentric,"area":s.area_weight_m2,
        })).collect();
        let fluid_faces: Vec<_> = ff
            .iter()
            .map(|&i| (i, fluid.boundary_faces()[i].vertices()))
            .collect();
        let solid_faces: Vec<_> = sf
            .iter()
            .map(|&i| solid.boundary_faces()[i].vertices())
            .collect();
        let trace = serde_json::json!({"fluid_points":xyz(&fluid),"solid_points":xyz(&solid),
            "fluid_faces":fluid_faces,"solid_faces":solid_faces,"fluid_nodes":mortar.fluid_vertices(),"samples":samples,
            "anchors":mortar.anchors(),"u0":u0,"u1":u1,"u2":u2,"v0":v0,"dt":dt,
            "endpoint":step.endpoint().displacement_m(),"v1":step.structural_velocity_m_s(),
            "wall1":step.wall_velocity_m_s(),"wall2":next.wall_velocity_m_s(),
            "velocity_input":arbitrary,"mapped_velocity":arb_fluid.values,"fluid_forces":force,"solid_forces":transferred.values,
            "correction_gain":diag.correction_gain,"rigid_leakage":diag.rigid_leakage});
        let file = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)
            .unwrap();
        serde_json::to_writer_pretty(file, &trace).unwrap();
    }
    println!(
        "objective_step first_mismatch={} after={} gain={} leakage={} velocity_error={} moment_error={} work_error={} rigid_error={} next_mismatch={}",
        diag.mismatch_before_m_s,
        diag.mismatch_after_m_s,
        diag.correction_gain,
        diag.rigid_leakage,
        velocity_error,
        moment_error,
        (fw - sw).abs(),
        rigid_error,
        next.diagnostics().mismatch_after_m_s
    );
}

#[test]
fn step_rejects_incompatible_rigid_secants_and_work_exhaustion() {
    let fluid = grid(2, false);
    let solid = grid(3, true);
    let ff = faces(&fluid);
    let sf = faces(&solid);
    let fu = uv(&fluid);
    let su = uv(&solid);
    let mortar = ObjectiveMortar::new(
        base(&fluid, &solid, &ff, &sf, &fu, &su),
        parameters(),
        || false,
    )
    .unwrap();
    let u0 = vec![[0.; 3]; solid.vertices_m().len()];
    let u1: Vec<_> = solid
        .vertices_m()
        .iter()
        .map(|p| [0.01 * p.x * p.y, -0.02 * p.x * p.z, 0.015 * p.y * p.y])
        .collect();
    let v0: Vec<_> = u1.iter().map(|u| u.map(|x| 2. * x)).collect();
    assert!(matches!(
        mortar.newmark_step(&u0, &u1, &v0, 1., step_options(), || false),
        Err(Error::InvalidInput("objective step rigid secant mismatch"))
    ));
    assert!(matches!(
        mortar.newmark_step(
            &u0,
            &u1,
            &v0,
            1.,
            ObjectiveStepOptions {
                maximum_total_work: 1,
                ..step_options()
            },
            || false
        ),
        Err(Error::ResourceLimit("objective step work"))
    ));
    assert!(matches!(
        mortar.newmark_step(&u0, &u1, &v0, 1., step_options(), || true),
        Err(Error::Cancelled)
    ));
    assert!(matches!(
        mortar.newmark_step(&u0, &u1, &v0, 0., step_options(), || false),
        Err(Error::InvalidInput(_))
    ));
}

#[cfg(feature = "p2-fsi")]
#[test]
fn objective_newmark_fsi_trials_continue_with_retained_interface_history() {
    use hemo_coupling::tetra_p2_fsi::{
        self, Inputs, MortarFsiOptions, ObjectiveTrialOptions, Options,
    };
    use hemo_mechanics::{
        Material,
        dynamics::{DynamicBody, FixedDof},
    };
    use hemo_solver_3d::tetra_p2::{Mode, Model, Options as FluidOptions};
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
    let pressure = vec![0.2; ports.len()];
    let inputs = || Inputs {
        fluid_mode: Mode::Stokes,
        other_fluid_increment_m: &boundary,
        fluid_body_force_n_m3: &zero,
        port_pressure_pa: &pressure,
        old_port_pressure_pa: None,
        port_traction_offsets: None,
        old_external_solid_force_n: &zs,
        new_external_solid_force_n: &zs,
    };
    let opts = ObjectiveTrialOptions {
        fsi: Options {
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
            maximum_total_mortar_work: 400_000_000,
        },
        step: ObjectiveStepOptions {
            maximum_total_work: 5_000_000,
            ..step_options()
        },
        history_displacement_tolerance_m: 1e-9,
        history_velocity_tolerance_m_s: 1e-7,
        old_fluid_geometry_tolerance_m: 1e-9,
    };
    let midpoint = ObjectiveTrialOptions {
        fsi: Options {
            time_scheme: hemo_solver_3d::tetra_p2::TimeScheme::Midpoint,
            ..opts.fsi
        },
        ..opts
    };
    assert!(matches!(
        tetra_p2_fsi::trial_objective(
            &mortar,
            None,
            &old_fluid,
            &old_solid,
            0.01,
            inputs(),
            midpoint,
            || false
        ),
        Err(Error::Unsupported("objective FSI requires backward Euler"))
    ));
    let admitted = tetra_p2_fsi::objective_mortar_work_bound(
        &mortar,
        opts.fsi.maximum_iterations,
        opts.step.maximum_total_work,
    )
    .unwrap();
    assert_eq!(admitted, 365_000_000);
    let low_work = ObjectiveTrialOptions {
        mortar: MortarFsiOptions {
            maximum_total_mortar_work: admitted - 1,
            ..opts.mortar
        },
        ..opts
    };
    assert!(matches!(
        tetra_p2_fsi::trial_objective(
            &mortar,
            None,
            &old_fluid,
            &old_solid,
            0.01,
            inputs(),
            low_work,
            || false
        ),
        Err(Error::ResourceLimit("FSI mortar work"))
    ));
    assert!(matches!(
        tetra_p2_fsi::trial_objective(
            &mortar,
            None,
            &old_fluid,
            &old_solid,
            0.01,
            inputs(),
            opts,
            || true
        ),
        Err(Error::Cancelled)
    ));
    assert_eq!(old_solid.time_s(), 0.);
    let shifted = TetrahedralMesh::new(
        fluid
            .vertices_m()
            .iter()
            .map(|p| Point3::new(p.x + 1e-6, p.y, p.z))
            .collect(),
        fluid.cells().to_vec(),
        Default::default(),
        || false,
    )
    .unwrap();
    let shifted_model = Model::new(&shifted, 0, model.options(), || false)
        .unwrap()
        .with_traction_faces(&ports, || false)
        .unwrap();
    let shifted_fluid = shifted_model
        .initialize_with_momentum_residual(&zero, &vec![0.; shifted.vertices_m().len()], &zero, 0.)
        .unwrap();
    assert!(matches!(
        tetra_p2_fsi::trial_objective(
            &mortar,
            None,
            &shifted_fluid,
            &old_solid,
            0.01,
            inputs(),
            opts,
            || false
        ),
        Err(Error::InvalidInput("objective FSI old fluid geometry"))
    ));
    let first = tetra_p2_fsi::trial_objective(
        &mortar,
        None,
        &old_fluid,
        &old_solid,
        0.01,
        inputs(),
        opts,
        || false,
    )
    .unwrap();
    let mut iterations = Vec::new();
    let diagnosed = tetra_p2_fsi::trial_objective_diagnostic(
        &mortar,
        None,
        &old_fluid,
        &old_solid,
        0.01,
        inputs(),
        opts,
        |it| {
            assert_eq!(
                it.guess_displacement_m.len(),
                old_solid.displacement_m().len()
            );
            let measured = it
                .candidate_displacement_m
                .iter()
                .zip(it.guess_displacement_m)
                .flat_map(|(a, b)| a.iter().zip(b).map(|(x, y)| (x - y).abs()))
                .fold(0f64, f64::max);
            assert_eq!(measured, it.displacement_residual_m);
            iterations.push((it.iteration, it.check, it.wall_velocity_mismatch_m_s));
            Ok(())
        },
        || false,
    )
    .unwrap();
    assert_eq!(iterations.len(), first.physical.diagnostics.iterations);
    assert_eq!(
        iterations.last().unwrap().1,
        tetra_p2_fsi::IterationCheck::KinematicsPassed
    );
    assert_eq!(
        diagnosed.physical.velocity_m_s(),
        first.physical.velocity_m_s()
    );
    assert_eq!(
        diagnosed.physical.solid().displacement_m(),
        first.physical.solid().displacement_m()
    );
    assert_eq!(
        diagnosed.interface.wall_velocity_m_s(),
        first.interface.wall_velocity_m_s()
    );
    let mut observed = 0usize;
    assert!(matches!(
        tetra_p2_fsi::trial_objective_diagnostic(
            &mortar,
            None,
            &old_fluid,
            &old_solid,
            0.01,
            inputs(),
            opts,
            |_| {
                observed += 1;
                Err(Error::InvalidInput("diagnostic observer"))
            },
            || false
        ),
        Err(Error::InvalidInput("diagnostic observer"))
    ));
    assert_eq!(observed, 1);
    assert_eq!(old_solid.time_s(), 0.);
    let mut short = opts;
    short.fsi.maximum_iterations = 1;
    let mut attempted = 0;
    assert!(matches!(
        tetra_p2_fsi::trial_objective_diagnostic(
            &mortar,
            None,
            &old_fluid,
            &old_solid,
            0.01,
            inputs(),
            short,
            |_| {
                attempted += 1;
                Ok(())
            },
            || false
        ),
        Err(Error::Numerical("FSI coupling did not converge"))
    ));
    assert_eq!(attempted, 1);
    assert!(
        first
            .physical
            .solid()
            .displacement_m()
            .iter()
            .flatten()
            .any(|x| x.abs() > 1e-12)
    );
    assert!(first.physical.diagnostics.interface_power_residual_w.abs() < 1e-9);
    let strict_history = ObjectiveTrialOptions {
        history_displacement_tolerance_m: 0.,
        history_velocity_tolerance_m_s: 0.,
        ..opts
    };
    assert!(matches!(
        tetra_p2_fsi::trial_objective(
            &mortar,
            Some(&first.interface),
            &old_fluid,
            &old_solid,
            0.01,
            inputs(),
            strict_history,
            || false
        ),
        Err(Error::InvalidInput("objective step history mismatch"))
    ));
    let next_model = first.physical.endpoint_model(|| false).unwrap();
    let next_fluid = first.physical.bind_fluid(&next_model).unwrap();
    let next = tetra_p2_fsi::trial_objective(
        &mortar,
        Some(&first.interface),
        &next_fluid,
        first.physical.solid(),
        0.01,
        inputs(),
        opts,
        || false,
    )
    .unwrap();
    assert!((next.physical.solid().time_s() - 0.02).abs() < 1e-12);
    assert!(next.physical.diagnostics.interface_power_residual_w.abs() < 1e-9);
    let endpoint_model = next.physical.endpoint_model(|| false).unwrap();
    let reactions = mortar
        .base()
        .condense_p2_reactions(
            &endpoint_model,
            next.physical.stage_momentum_residual_n(),
            || false,
        )
        .unwrap();
    let solid_force = next
        .interface
        .distribute_forces(&reactions.vertex_forces_n, || false)
        .unwrap();
    let mut moment_error = 0f64;
    for k in 0..3 {
        let fm: f64 = mortar
            .fluid_vertices()
            .iter()
            .zip(&reactions.vertex_forces_n)
            .map(|(&i, &f)| {
                let p = next.physical.endpoint_mesh().vertices_m()[i];
                cross([p.x, p.y, p.z], f)[k]
            })
            .sum();
        let sm: f64 = solid
            .vertices_m()
            .iter()
            .zip(next.physical.solid().displacement_m())
            .zip(&solid_force.values)
            .map(|((p, u), &f)| cross([p.x + u[0], p.y + u[1], p.z + u[2]], f)[k])
            .sum();
        moment_error = moment_error.max((fm - sm).abs());
    }
    assert!(moment_error < 1e-8);
    #[cfg(feature = "p2-fsi-circulation")]
    if let Ok(path) = std::env::var("HEART_OBJECTIVE_FSI_TRACE") {
        let xyz = |m: &TetrahedralMesh| {
            m.vertices_m()
                .iter()
                .map(|p| [p.x, p.y, p.z])
                .collect::<Vec<_>>()
        };
        let samples:Vec<_>=mortar.base().overlap().transfer.samples().iter().map(|s|serde_json::json!({
            "face":s.face,"position":s.position_m,"bary":s.barycentric,"area":s.area_weight_m2,
        })).collect();
        let fluid_faces: Vec<_> = ff
            .iter()
            .map(|&i| (i, fluid.boundary_faces()[i].vertices()))
            .collect();
        let solid_faces: Vec<_> = sf
            .iter()
            .map(|&i| solid.boundary_faces()[i].vertices())
            .collect();
        let current_faces: Vec<_> = next
            .physical
            .endpoint_mesh()
            .boundary_faces()
            .iter()
            .map(|f| {
                serde_json::json!({
                    "vertices":f.vertices(),"normal":f.outward_normal(),"area":f.area_m2(),
                })
            })
            .collect();
        let cells: Vec<_> = (0..fluid.cells().len())
            .map(|i| endpoint_model.cell_velocity_nodes(i).unwrap())
            .collect();
        let interface_nodes: Vec<_> = ff
            .iter()
            .map(|&i| endpoint_model.boundary_face_velocity_nodes(i).unwrap())
            .collect();
        let mapped = next
            .interface
            .velocity(next.interface.structural_velocity_m_s(), || false)
            .unwrap();
        let trace = serde_json::json!({"fluid_points":xyz(&fluid),"solid_points":xyz(&solid),
            "fluid_faces":fluid_faces,"solid_faces":solid_faces,"fluid_nodes":mortar.fluid_vertices(),"samples":samples,
            "anchors":mortar.anchors(),"u0":first.physical.solid().displacement_m(),"v0":first.physical.solid().velocity_m_s(),
            "u1":next.interface.structural_displacement_m(),"actual_u1":next.physical.solid().displacement_m(),
            "dt":0.01,"prior_wall":first.interface.wall_velocity_m_s(),"v1":next.interface.structural_velocity_m_s(),
            "endpoint":next.interface.endpoint().displacement_m(),"wall1":next.interface.wall_velocity_m_s(),
            "velocity_input":next.interface.structural_velocity_m_s(),"mapped_velocity":mapped.values,
            "fluid_forces":reactions.vertex_forces_n,"solid_forces":solid_force.values,
            "corrected":next.interface.diagnostics().corrected,"correction_gain":next.interface.diagnostics().correction_gain,
            "current_fluid":xyz(next.physical.endpoint_mesh()),"fluid_cells":fluid.cells(),"fluid_cell_nodes":cells,
            "current_faces":current_faces,"interface_face_nodes":interface_nodes,"fluid_boundary_nodes":endpoint_model.boundary_nodes(),
            "traction_faces":ports,"pressure_pa":0.2,"rho":1.,"mu":0.1,
            "old_velocity":next_fluid.velocity_m_s(),"stage_velocity":next.physical.stage_velocity_m_s(),
            "stage_pressure":next.physical.stage_pressure_pa(),"stage_residual":next.physical.stage_momentum_residual_n(),
            "mesh_velocity":next.physical.endpoint_mesh_velocity_m_s(),"body_force":zero,
            "reported_power_error":next.physical.diagnostics.interface_power_residual_w,"reported_moment_error":moment_error});
        let file = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)
            .unwrap();
        serde_json::to_writer_pretty(file, &trace).unwrap();
    }
    println!(
        "objective_fsi steps=2 first_iterations={} second_iterations={} wall_error={} power_error={} moment_error={} secant_error={}",
        first.physical.diagnostics.iterations,
        next.physical.diagnostics.iterations,
        next.physical
            .diagnostics
            .endpoint_wall_velocity_mismatch_m_s,
        next.physical.diagnostics.interface_power_residual_w,
        moment_error,
        next.interface.diagnostics().mismatch_after_m_s
    );
}

#[test]
#[cfg(feature = "p2-fsi")]
fn objective_midpoint_fsi_retains_two_step_load_and_wall_history() {
    use hemo_coupling::tetra_p2_fsi::{
        self, Inputs, MortarFsiOptions, ObjectiveTrialOptions, Options,
    };
    use hemo_mechanics::{
        Material,
        dynamics::{DynamicBody, FixedDof},
    };
    use hemo_solver_3d::tetra_p2::{Mode, Model, Options as FluidOptions};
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
    let pressure = vec![0.2; ports.len()];
    let inputs = || Inputs {
        fluid_mode: Mode::Stokes,
        other_fluid_increment_m: &boundary,
        fluid_body_force_n_m3: &zero,
        port_pressure_pa: &pressure,
        old_port_pressure_pa: Some(&pressure),
        port_traction_offsets: None,
        old_external_solid_force_n: &zs,
        new_external_solid_force_n: &zs,
    };
    let opts = ObjectiveTrialOptions {
        fsi: Options {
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
            maximum_total_mortar_work: 400_000_000,
        },
        step: ObjectiveStepOptions {
            maximum_total_work: 5_000_000,
            ..step_options()
        },
        history_displacement_tolerance_m: 1e-9,
        history_velocity_tolerance_m_s: 1e-7,
        old_fluid_geometry_tolerance_m: 1e-9,
    };
    use hemo_coupling::surface_overlap::{
        ObjectiveMidpointForceLimits, ObjectiveMidpointOptions, ObjectiveSecantOptions,
    };
    use hemo_coupling::tetra_p2_fsi::ObjectiveMidpointTrialOptions;
    let midpoint = ObjectiveMidpointTrialOptions {
        fsi: Options {
            time_scheme: hemo_solver_3d::tetra_p2::TimeScheme::Midpoint,
            ..opts.fsi
        },
        mortar: MortarFsiOptions {
            maximum_total_mortar_work: 7_000_000_000,
            ..opts.mortar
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
    let bound = tetra_p2_fsi::objective_midpoint_mortar_work_bound(
        &mortar,
        midpoint.fsi.maximum_iterations,
        midpoint.step,
        midpoint.force,
    )
    .unwrap();
    assert!(matches!(
        tetra_p2_fsi::trial_objective_midpoint(
            &mortar,
            None,
            &old_fluid,
            &old_solid,
            0.01,
            inputs(),
            ObjectiveMidpointTrialOptions {
                mortar: MortarFsiOptions {
                    maximum_total_mortar_work: bound - 1,
                    ..midpoint.mortar
                },
                ..midpoint
            },
            || false,
        ),
        Err(Error::ResourceLimit("FSI mortar work"))
    ));
    assert!(matches!(
        tetra_p2_fsi::trial_objective_midpoint(
            &mortar,
            None,
            &old_fluid,
            &old_solid,
            0.01,
            inputs(),
            ObjectiveMidpointTrialOptions {
                fsi: Options {
                    time_scheme: hemo_solver_3d::tetra_p2::TimeScheme::BackwardEuler,
                    ..midpoint.fsi
                },
                ..midpoint
            },
            || false,
        ),
        Err(Error::Unsupported(
            "objective midpoint FSI requires midpoint"
        ))
    ));
    assert!(matches!(
        tetra_p2_fsi::trial_objective_midpoint(
            &mortar,
            None,
            &old_fluid,
            &old_solid,
            0.01,
            inputs(),
            midpoint,
            || true,
        ),
        Err(Error::Cancelled)
    ));
    let first = tetra_p2_fsi::trial_objective_midpoint(
        &mortar,
        None,
        &old_fluid,
        &old_solid,
        0.01,
        inputs(),
        midpoint,
        || false,
    )
    .unwrap();
    assert!(
        first
            .physical
            .solid()
            .displacement_m()
            .iter()
            .flatten()
            .any(|v| v.abs() > 1e-12)
    );
    assert!(first.physical.diagnostics.interface_power_residual_w.abs() < 1e-9);
    let model1 = first.physical.endpoint_model(|| false).unwrap();
    let fluid1 = first.physical.bind_fluid(&model1).unwrap();
    assert_eq!(first.history.endpoint_time_s(), 0.01);
    let mut shifted_time_bytes = first.physical.solid().checkpoint_state(|| false).unwrap();
    shifted_time_bytes[16..24].copy_from_slice(&0.02f64.to_le_bytes());
    let shifted_solid = body
        .checkpoint_restore(
            &body.checkpoint_layout(|| false).unwrap(),
            &shifted_time_bytes,
            hemo_mechanics::dynamics::checkpoint::RestoreTolerance {
                absolute_force_n: 1e-8,
                relative_force: 1e-6,
            },
            || false,
        )
        .unwrap();
    let shifted_fluid = model1
        .initialize_with_momentum_residual(
            fluid1.velocity_m_s(),
            fluid1.pressure_pa(),
            first.history.endpoint_fluid_residual_n(),
            0.02,
        )
        .unwrap();
    assert!(matches!(
        tetra_p2_fsi::trial_objective_midpoint(
            &mortar,
            Some(&first.history),
            &shifted_fluid,
            &shifted_solid,
            0.01,
            inputs(),
            midpoint,
            || false,
        ),
        Err(Error::InvalidInput(
            "objective midpoint FSI history mismatch"
        ))
    ));
    assert!(matches!(
        tetra_p2_fsi::trial_objective_midpoint(
            &mortar,
            Some(&first.history),
            &fluid1,
            first.physical.solid(),
            0.01,
            inputs(),
            ObjectiveMidpointTrialOptions {
                force: ObjectiveMidpointForceLimits {
                    absolute_moment_tolerance_nm: 1e-14,
                    ..midpoint.force
                },
                ..midpoint
            },
            || false,
        ),
        Err(Error::Numerical("objective midpoint solver moment"))
    ));
    let next = tetra_p2_fsi::trial_objective_midpoint(
        &mortar,
        Some(&first.history),
        &fluid1,
        first.physical.solid(),
        0.01,
        inputs(),
        midpoint,
        || false,
    )
    .unwrap();
    assert!((next.physical.solid().time_s() - 0.02).abs() < 1e-12);
    assert!(next.physical.diagnostics.interface_power_residual_w.abs() < 1e-9);
    let model2 = next.physical.endpoint_model(|| false).unwrap();
    let condensed = mortar
        .base()
        .condense_p2_reactions(&model2, next.physical.stage_momentum_residual_n(), || false)
        .unwrap();
    let stage_force = next
        .history
        .step()
        .secant()
        .distribute_forces(&condensed.vertex_forces_n, || false)
        .unwrap();
    for ((endpoint, stage), old) in next
        .history
        .endpoint_structural_force_n()
        .iter()
        .zip(&stage_force.values)
        .zip(first.history.endpoint_structural_force_n())
    {
        for k in 0..3 {
            assert!((endpoint[k] - (2. * stage[k] - old[k])).abs() < 1e-10);
        }
    }
    let endpoint_condensed = mortar
        .base()
        .condense_p2_reactions(&model2, next.history.endpoint_fluid_residual_n(), || false)
        .unwrap();
    let incorrectly_reconstructed = next
        .history
        .step()
        .secant()
        .distribute_forces(&endpoint_condensed.vertex_forces_n, || false)
        .unwrap();
    let reconstruction_error = incorrectly_reconstructed
        .values
        .iter()
        .zip(next.history.endpoint_structural_force_n())
        .flat_map(|(a, b)| (0..3).map(move |k| (a[k] - b[k]).abs()))
        .fold(0f64, f64::max);
    assert!(reconstruction_error > 1e-16);
    for ((next_wall, old_wall), stage) in next
        .history
        .step()
        .wall_endpoint_velocity_m_s()
        .iter()
        .zip(first.history.step().wall_endpoint_velocity_m_s())
        .zip(next.history.step().wall_stage_velocity_m_s())
    {
        for k in 0..3 {
            assert!((next_wall[k] + old_wall[k] - 2. * stage[k]).abs() < 1e-12);
        }
    }
    let mut wrong_residual = first.history.endpoint_fluid_residual_n().to_vec();
    wrong_residual[0][0] += 0.1;
    let wrong = model1
        .initialize_with_momentum_residual(
            fluid1.velocity_m_s(),
            fluid1.pressure_pa(),
            &wrong_residual,
            fluid1.time_s(),
        )
        .unwrap();
    assert!(matches!(
        tetra_p2_fsi::trial_objective_midpoint(
            &mortar,
            Some(&first.history),
            &wrong,
            first.physical.solid(),
            0.01,
            inputs(),
            midpoint,
            || false
        ),
        Err(Error::InvalidInput(
            "objective midpoint FSI fluid history mismatch"
        ))
    ));
    assert!(matches!(
        tetra_p2_fsi::trial_objective_midpoint(
            &mortar,
            Some(&first.history),
            &old_fluid,
            &old_solid,
            0.01,
            inputs(),
            midpoint,
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    #[cfg(feature = "p2-fsi-circulation")]
    if let Ok(path) = std::env::var("HEART_OBJECTIVE_MIDPOINT_FSI_TRACE") {
        let xyz = |m: &TetrahedralMesh| {
            m.vertices_m()
                .iter()
                .map(|p| [p.x, p.y, p.z])
                .collect::<Vec<_>>()
        };
        let samples: Vec<_> = mortar.base().overlap().transfer.samples().iter().map(|s| serde_json::json!({
            "face":s.face, "position":s.position_m, "bary":s.barycentric, "area":s.area_weight_m2,
        })).collect();
        let fluid_faces: Vec<_> = ff
            .iter()
            .map(|&i| (i, fluid.boundary_faces()[i].vertices()))
            .collect();
        let solid_faces: Vec<_> = sf
            .iter()
            .map(|&i| (i, solid.boundary_faces()[i].vertices()))
            .collect();
        let interface_face_nodes: Vec<_> = ff
            .iter()
            .map(|&i| model2.boundary_face_velocity_nodes(i).unwrap())
            .collect();
        let step = next.history.step();
        let trace = serde_json::json!({
            "fluid_points":xyz(&fluid), "solid_points":xyz(&solid), "fluid_faces":fluid_faces,
            "solid_faces":solid_faces, "fluid_nodes":mortar.fluid_vertices(), "samples":samples, "anchors":mortar.anchors(),
            "interface_face_nodes":interface_face_nodes,
            "old":first.physical.solid().displacement_m(), "new":step.structural_displacement_m(), "dt":0.01,
            "stage_s":step.structural_stage_velocity_m_s(), "stage_f":step.wall_stage_velocity_m_s(),
            "prior_wall":first.history.step().wall_endpoint_velocity_m_s(), "endpoint_wall":step.wall_endpoint_velocity_m_s(),
            "fluid_forces":condensed.vertex_forces_n, "solid_stage_forces":stage_force.values,
            "old_solid_force":first.history.endpoint_structural_force_n(), "endpoint_solid_force":next.history.endpoint_structural_force_n(),
            "old_fluid_residual":first.history.endpoint_fluid_residual_n(), "stage_fluid_residual":next.physical.stage_momentum_residual_n(),
            "endpoint_fluid_residual":next.history.endpoint_fluid_residual_n(), "assembly_fluid_points":xyz(next.physical.endpoint_mesh()),
            "power_residual":next.physical.diagnostics.interface_power_residual_w,
            "wall_mismatch":next.physical.diagnostics.endpoint_wall_velocity_mismatch_m_s,
            "reconstructed_load_error":reconstruction_error,
        });
        let file = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)
            .unwrap();
        serde_json::to_writer_pretty(file, &trace).unwrap();
    }
    println!(
        "midpoint FSI two steps iterations={}+{} power={} wall={} reconstructed_load_error={}",
        first.physical.diagnostics.iterations,
        next.physical.diagnostics.iterations,
        next.physical.diagnostics.interface_power_residual_w,
        next.physical
            .diagnostics
            .endpoint_wall_velocity_mismatch_m_s,
        reconstruction_error
    );
}
