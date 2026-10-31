#![cfg(feature = "surface-traction")]
use hemo_core::Error;
use hemo_coupling::surface_overlap::{
    ChartPatch, CoplanarMortar, MortarOptions, OverlapOptions, RigidCorrectionOptions,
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
fn rigid_options() -> RigidCorrectionOptions {
    RigidCorrectionOptions {
        minimum_normalized_pivot: 1e-10,
        maximum_relative_gap: 0.05,
    }
}
fn make<'a>(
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

#[test]
fn rigid_modes_and_reference_wrench_are_preserved_with_transpose_work() {
    let fluid = grid(2, false);
    let solid = grid(3, true);
    let ff = faces(&fluid);
    let sf = faces(&solid);
    let fu = uv(&fluid);
    let su = uv(&solid);
    let base = make(&fluid, &solid, &ff, &sf, &fu, &su);
    let corrected = make(&fluid, &solid, &ff, &sf, &fu, &su)
        .with_rigid_motion_correction(rigid_options(), || false)
        .unwrap();
    let omega = [0.3, -0.2, 0.1];
    let translation = [0.4, -0.1, 0.5];
    let motion = |p: Point3<f64>| {
        let r = cross(omega, [p.x, p.y, p.z]);
        std::array::from_fn(|k| translation[k] + r[k])
    };
    let solid_motion: Vec<_> = solid.vertices_m().iter().copied().map(motion).collect();
    let prior = base.interpolate(&solid_motion, || false).unwrap();
    let moved = corrected.interpolate(&solid_motion, || false).unwrap();
    let solid_nodes: std::collections::BTreeSet<_> = sf
        .iter()
        .flat_map(|&i| solid.boundary_faces()[i].vertices())
        .collect();
    let correction_work = solid_nodes.len() + corrected.fluid_vertices().len();
    assert_eq!(
        moved.diagnostics.work - prior.diagnostics.work,
        correction_work
    );
    let uniform = vec![[1e8, -3e8, 5e8]; solid.vertices_m().len()];
    assert_eq!(
        base.interpolate(&uniform, || false).unwrap().values,
        corrected.interpolate(&uniform, || false).unwrap().values
    );
    let mut prior_error = 0f64;
    for ((&node, a), b) in corrected
        .fluid_vertices()
        .iter()
        .zip(&prior.values)
        .zip(&moved.values)
    {
        let expected = motion(fluid.vertices_m()[node]);
        for k in 0..3 {
            prior_error = prior_error.max((a[k] - expected[k]).abs());
            assert!((b[k] - expected[k]).abs() < 1e-10);
        }
    }
    assert!(prior_error > 1e-6);
    let force: Vec<_> = corrected
        .fluid_vertices()
        .iter()
        .enumerate()
        .map(|(i, _)| [i as f64, -0.1 * i as f64, 1. - 0.2 * i as f64])
        .collect();
    let old_force = base.distribute_forces(&force, || false).unwrap();
    let mapped = corrected.distribute_forces(&force, || false).unwrap();
    assert_eq!(
        mapped.diagnostics.work - old_force.diagnostics.work,
        correction_work
    );
    let mut raw_moment = 0f64;
    let mut corrected_moment = 0f64;
    for axis in 0..3 {
        let fm: f64 = corrected
            .fluid_vertices()
            .iter()
            .zip(&force)
            .map(|(&i, &f)| {
                let p = fluid.vertices_m()[i];
                cross([p.x, p.y, p.z], f)[axis]
            })
            .sum();
        let sm = |forces: &[[f64; 3]]| {
            solid
                .vertices_m()
                .iter()
                .zip(forces)
                .map(|(p, &f)| cross([p.x, p.y, p.z], f)[axis])
                .sum::<f64>()
        };
        raw_moment = raw_moment.max((fm - sm(&old_force.values)).abs());
        corrected_moment = corrected_moment.max((fm - sm(&mapped.values)).abs());
        assert!(
            (force.iter().map(|f| f[axis]).sum::<f64>()
                - mapped.values.iter().map(|f| f[axis]).sum::<f64>())
            .abs()
                < 1e-10
        );
    }
    assert!(raw_moment > 1e-5);
    assert!(corrected_moment < 1e-10);
    let arbitrary: Vec<_> = solid
        .vertices_m()
        .iter()
        .enumerate()
        .map(|(i, _)| [(i % 17) as f64, -((i % 11) as f64), 0.2 * i as f64])
        .collect();
    let projection = corrected.interpolate(&arbitrary, || false).unwrap();
    let solid_displacement: Vec<_> = arbitrary.iter().map(|u| u.map(|v| v * 0.001)).collect();
    let fluid_displacement = corrected
        .interpolate(&solid_displacement, || false)
        .unwrap();
    let mut current_moment_error = 0f64;
    for axis in 0..3 {
        let fluid_moment: f64 = corrected
            .fluid_vertices()
            .iter()
            .zip(&fluid_displacement.values)
            .zip(&force)
            .map(|((&id, u), &f)| {
                let p = fluid.vertices_m()[id];
                cross([p.x + u[0], p.y + u[1], p.z + u[2]], f)[axis]
            })
            .sum();
        let solid_moment: f64 = solid
            .vertices_m()
            .iter()
            .zip(&solid_displacement)
            .zip(&mapped.values)
            .map(|((p, u), &f)| cross([p.x + u[0], p.y + u[1], p.z + u[2]], f)[axis])
            .sum();
        current_moment_error = current_moment_error.max((fluid_moment - solid_moment).abs());
    }
    assert!(current_moment_error > 1e-8);
    #[cfg(feature = "p2-fsi-circulation")]
    if let Ok(path) = std::env::var("HEART_RIGID_MORTAR_TRACE") {
        let xyz = |mesh: &TetrahedralMesh| {
            mesh.vertices_m()
                .iter()
                .map(|p| [p.x, p.y, p.z])
                .collect::<Vec<_>>()
        };
        let samples:Vec<_>=corrected.overlap().transfer.samples().iter().map(|s|serde_json::json!({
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
            "fluid_faces":fluid_faces,"solid_faces":solid_faces,"fluid_nodes":corrected.fluid_vertices(),
            "samples":samples,"solid_values":arbitrary,"projected":projection.values,
            "fluid_forces":force,"solid_forces":mapped.values,"rigid_input":solid_motion,
            "rigid_projected":moved.values,"raw_solid_forces":old_force.values,
            "current_moment_error":current_moment_error});
        let file = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)
            .unwrap();
        serde_json::to_writer_pretty(file, &trace).unwrap();
    }
    let fw: f64 = force
        .iter()
        .zip(&projection.values)
        .map(|(&f, &u)| dot(f, u))
        .sum();
    let sw: f64 = mapped
        .values
        .iter()
        .zip(&arbitrary)
        .map(|(&f, &u)| dot(f, u))
        .sum();
    assert!((fw - sw).abs() < 1e-9);
    assert!(projection.diagnostics.work > 0 && mapped.diagnostics.work > 0);
    println!(
        "rigid_reference raw_rotation_error={} raw_moment_error={} corrected_moment_error={} current_moment_error={} work_error={}",
        prior_error,
        raw_moment,
        corrected_moment,
        current_moment_error,
        (fw - sw).abs()
    );
}

#[test]
fn correction_rejects_bad_conditioning_gap_cancellation_and_duplicate_enable() {
    let fluid = grid(2, false);
    let solid = grid(3, true);
    let ff = faces(&fluid);
    let sf = faces(&solid);
    let fu = uv(&fluid);
    let su = uv(&solid);
    assert!(matches!(
        make(&fluid, &solid, &ff, &sf, &fu, &su).with_rigid_motion_correction(
            RigidCorrectionOptions {
                minimum_normalized_pivot: 0.,
                ..rigid_options()
            },
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        make(&fluid, &solid, &ff, &sf, &fu, &su).with_rigid_motion_correction(
            RigidCorrectionOptions {
                maximum_relative_gap: 0.,
                ..rigid_options()
            },
            || false
        ),
        Err(Error::InvalidInput("mortar rigid correction gap"))
    ));
    assert!(matches!(
        make(&fluid, &solid, &ff, &sf, &fu, &su).with_rigid_motion_correction(
            RigidCorrectionOptions {
                minimum_normalized_pivot: 1.,
                ..rigid_options()
            },
            || false
        ),
        Err(Error::InvalidInput("ill-conditioned mortar rigid fit"))
    ));
    assert!(matches!(
        make(&fluid, &solid, &ff, &sf, &fu, &su)
            .with_rigid_motion_correction(rigid_options(), || true),
        Err(Error::Cancelled)
    ));
    assert!(matches!(
        make(&fluid, &solid, &ff, &sf, &fu, &su)
            .with_rigid_motion_correction(rigid_options(), || false)
            .unwrap()
            .with_rigid_motion_correction(rigid_options(), || false),
        Err(Error::InvalidInput(_))
    ));
}

#[cfg(feature = "p2-fsi")]
#[test]
fn corrected_curved_surface_advances_moving_fsi() {
    use hemo_coupling::tetra_p2_fsi::{
        self, Inputs, MortarFsiOptions, MortarTrialOptions, Options,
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
    let mortar = CoplanarMortar::build_charted(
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
    .unwrap()
    .with_rigid_motion_correction(rigid_options(), || false)
    .unwrap();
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
    let opts = MortarTrialOptions {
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
            maximum_total_mortar_work: 214_000_000,
        },
    };
    let step = tetra_p2_fsi::trial_mortar(
        &mortar,
        &old_fluid,
        &old_solid,
        0.01,
        inputs(),
        opts,
        || false,
    )
    .unwrap();
    assert!(
        step.solid()
            .displacement_m()
            .iter()
            .flatten()
            .any(|x| x.abs() > 1e-12)
    );
    let moved = TetrahedralMesh::new(
        solid
            .vertices_m()
            .iter()
            .zip(step.solid().displacement_m())
            .map(|(p, u)| Point3::new(p.x + u[0], p.y + u[1], p.z + u[2]))
            .collect(),
        solid.cells().to_vec(),
        Default::default(),
        || false,
    )
    .unwrap();
    let geometry = mortar
        .measure_configuration(step.endpoint_mesh(), &moved, || false)
        .unwrap();
    geometry
        .admit(
            opts.mortar.maximum_gap_m,
            opts.mortar.minimum_opposition_cos,
        )
        .unwrap();
    let next_model = step.endpoint_model(|| false).unwrap();
    let next_fluid = step.bind_fluid(&next_model).unwrap();
    let next = tetra_p2_fsi::trial_mortar(
        &mortar,
        &next_fluid,
        step.solid(),
        0.01,
        inputs(),
        opts,
        || false,
    )
    .unwrap();
    assert!((next.solid().time_s() - 0.02).abs() < 1e-12);
    assert!(next.diagnostics.interface_power_residual_w.abs() < 1e-9);
    println!(
        "rigid_fsi next_time={} gap_m={} opposition={} power_error_w={}",
        next.solid().time_s(),
        geometry.maximum_gap_m,
        geometry.minimum_opposition_cos,
        step.diagnostics.interface_power_residual_w
    );
}

#[cfg(feature = "p2-fsi-circulation")]
mod common;

#[cfg(feature = "p2-fsi-circulation")]
#[test]
fn corrected_curved_circulation_checkpoint_continues_exactly() {
    use hemo_coupling::{
        tetra_multiscale::{Limits, Port},
        tetra_p2_fsi,
        tetra_p2_fsi_circulation::{
            self as coupled, Inputs, MortarCirculationOptions, MortarOld, Options, RunBudget,
            checkpoint::{
                CheckpointInterface, CheckpointLimits, RestorePolicy, RestoreTemplate,
                restore_checkpoint,
            },
        },
    };
    use hemo_mechanics::{
        Material,
        dynamics::{DynamicBody, FixedDof, checkpoint::RestoreTolerance},
    };
    use hemo_solver_1d::network::AdvanceBudget;
    use hemo_solver_3d::tetra_p2::{Mode, Model, Options as FluidOptions};
    let f0 = grid(3, false);
    let s0 = grid(2, true);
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
    let mortar = CoplanarMortar::build_charted(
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
    .unwrap()
    .with_rigid_motion_correction(rigid_options(), || false)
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
    let old = MortarOld {
        interface: &mortar,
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
            maximum_iterations: 25,
            absolute_displacement_tolerance_m: 1e-14,
            absolute_interface_velocity_tolerance_m_s: 1e-9,
            ..Default::default()
        },
        maximum_fsi_evaluations: 16,
        ..Default::default()
    };
    let per = tetra_p2_fsi::mortar_work_bound(&mortar, opts.fsi.maximum_iterations).unwrap();
    let step_work = coupled::mortar_work_bound(
        &mortar,
        opts.fsi.maximum_iterations,
        opts.maximum_fsi_evaluations,
    )
    .unwrap();
    let limits = MortarCirculationOptions {
        fsi: tetra_p2_fsi::MortarFsiOptions {
            maximum_gap_m: 2e-6,
            minimum_opposition_cos: 0.99,
            absolute_interface_power_tolerance_w: 1e-14,
            relative_interface_power_tolerance: 1e-9,
            maximum_total_mortar_work: per,
        },
        maximum_total_mortar_work: step_work,
    };
    let sb = AdvanceBudget {
        maximum_steps: 10000,
        maximum_attempts: 20000,
    };
    let rb = RunBudget {
        maximum_steps: 2,
        maximum_fsi_evaluations: 32,
        maximum_network_evaluations: 32,
        maximum_network_steps: 20000,
        maximum_network_attempts: 40000,
        maximum_sparse_work: 32 * opts.fsi.maximum_sparse_work,
        maximum_structural_cell_applications: 32 * opts.fsi.maximum_structural_cell_applications,
        maximum_harmonic_cell_applications: 32 * opts.fsi.maximum_harmonic_cell_applications,
        maximum_jacobian_subintervals: 32 * opts.fsi.maximum_total_jacobian_subintervals,
        maximum_cumulative_volume_error_m3: 1e-18,
    };
    let max_work = 2 * step_work;
    let first =
        coupled::run_mortar(old, &[inputs], &opts, limits, sb, rb, max_work, || false).unwrap();
    let ck = CheckpointLimits {
        maximum_bytes: 32 * 1024 * 1024,
        maximum_json_bytes: 16 * 1024 * 1024,
    };
    let bytes = first.to_checkpoint_bytes(ck, || false).unwrap();
    let policy = RestorePolicy {
        limits: ck,
        maximum_budget: rb,
        maximum_mortar_work: max_work,
        structural_tolerance: RestoreTolerance {
            absolute_force_n: 1e-9,
            relative_force: 1e-9,
        },
        geometry_limits: Default::default(),
    };
    let uncorrected = CoplanarMortar::build_charted(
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
    assert!(matches!(
        restore_checkpoint(
            &bytes,
            RestoreTemplate {
                interface: CheckpointInterface::Mortar(&uncorrected, limits.fsi),
                fluid_reference_model: &model,
                body: &body,
                circulation: &circuit,
                options: &opts,
                policy,
            },
            || false
        ),
        Err(Error::InvalidInput("FSI checkpoint interface"))
    ));
    let restored = restore_checkpoint(
        &bytes,
        RestoreTemplate {
            interface: CheckpointInterface::Mortar(&mortar, limits.fsi),
            fluid_reference_model: &model,
            body: &body,
            circulation: &circuit,
            options: &opts,
            policy,
        },
        || false,
    )
    .unwrap();
    let resumed =
        coupled::continue_mortar_run(&restored, &mortar, &[inputs], &opts, limits, sb, || false)
            .unwrap();
    let direct = coupled::run_mortar(
        old,
        &[inputs, inputs],
        &opts,
        limits,
        sb,
        rb,
        max_work,
        || false,
    )
    .unwrap();
    assert_eq!(
        resumed.to_checkpoint_bytes(ck, || false).unwrap(),
        direct.to_checkpoint_bytes(ck, || false).unwrap()
    );
    let last = direct.steps().last().unwrap();
    assert!(last.cumulative_volume_change_m3.abs() <= 1e-18);
    let moved = TetrahedralMesh::new(
        solid
            .vertices_m()
            .iter()
            .zip(direct.fsi().solid().displacement_m())
            .map(|(p, u)| Point3::new(p.x + u[0], p.y + u[1], p.z + u[2]))
            .collect(),
        solid.cells().to_vec(),
        Default::default(),
        || false,
    )
    .unwrap();
    let geometry = mortar
        .measure_configuration(direct.fsi().endpoint_mesh(), &moved, || false)
        .unwrap();
    geometry
        .admit(limits.fsi.maximum_gap_m, limits.fsi.minimum_opposition_cos)
        .unwrap();
    println!(
        "rigid_circulation steps={} fsi_evaluations={} volume_error_m3={} checkpoint_bytes={} gap_m={} opposition={}",
        direct.steps().len(),
        direct.usage().fsi_evaluations,
        last.cumulative_volume_change_m3,
        bytes.len(),
        geometry.maximum_gap_m,
        geometry.minimum_opposition_cos
    );
}

#[test]
fn corrected_rigid_modes_are_stable_after_rotation_scaling_and_translation() {
    let f0 = grid(2, false);
    let s0 = grid(3, true);
    let ff = faces(&f0);
    let sf = faces(&s0);
    let fu = uv(&f0);
    let su = uv(&s0);
    let shift = [100., -200., 300.];
    let scale = 0.001;
    let transform = |mesh: TetrahedralMesh| {
        TetrahedralMesh::new(
            mesh.vertices_m()
                .iter()
                .map(|p| {
                    Point3::new(
                        shift[0] + scale * p.z,
                        shift[1] + scale * p.x,
                        shift[2] + scale * p.y,
                    )
                })
                .collect(),
            mesh.cells().to_vec(),
            Default::default(),
            || false,
        )
        .unwrap()
    };
    let fluid = transform(f0);
    let solid = transform(s0);
    let chart = ChartPatch {
        fluid_faces: &ff,
        solid_faces: &sf,
        fluid_uv: &fu,
        solid_uv: &su,
    };
    let mortar = CoplanarMortar::build_charted(
        &fluid,
        &solid,
        &[chart],
        options(325, 0.005 * scale),
        0.99,
        MortarOptions::default(),
        || false,
    )
    .unwrap()
    .with_rigid_motion_correction(rigid_options(), || false)
    .unwrap();
    let omega = [0.3, -0.2, 0.1];
    let translation = [0.4, -0.1, 0.5];
    let motion = |p: Point3<f64>| {
        let r = cross(omega, [p.x - shift[0], p.y - shift[1], p.z - shift[2]]);
        std::array::from_fn(|k| translation[k] + r[k])
    };
    let values: Vec<_> = solid.vertices_m().iter().copied().map(motion).collect();
    let result = mortar.interpolate(&values, || false).unwrap();
    let mut error = 0f64;
    for (&id, u) in mortar.fluid_vertices().iter().zip(&result.values) {
        let expected = motion(fluid.vertices_m()[id]);
        for k in 0..3 {
            error = error.max((u[k] - expected[k]).abs());
        }
    }
    assert!(error < 1e-9);
    println!("rigid_scaled_translated_rotation_error={error}");
}
