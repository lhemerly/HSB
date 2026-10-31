#![cfg(feature = "surface-traction")]
use hemo_core::Error;
use hemo_coupling::surface_overlap::{CoplanarMortar, MortarOptions, OverlapOptions, SurfacePatch};
use hemo_geom::{Point3, volume::TetrahedralMesh};

fn volume(n: i32, solid: bool) -> TetrahedralMesh {
    use std::collections::BTreeMap;
    let mut ids = BTreeMap::new();
    let mut points = Vec::new();
    let mut cells = Vec::new();
    for x in -n..n {
        for z in -n..n {
            if solid == (x >= 0 && z >= 0) {
                continue;
            }
            for y in 0..n {
                for order in [
                    [0, 1, 2],
                    [0, 2, 1],
                    [1, 0, 2],
                    [1, 2, 0],
                    [2, 0, 1],
                    [2, 1, 0],
                ] {
                    let mut p = [x, y, z];
                    let mut cell = [0; 4];
                    for step in 0..4 {
                        let id = *ids.entry(p).or_insert_with(|| {
                            let id = points.len() as u32;
                            points.push(Point3::new(
                                p[0] as f64 / n as f64,
                                p[1] as f64 / n as f64,
                                p[2] as f64 / n as f64,
                            ));
                            id
                        });
                        cell[step] = id;
                        if step < 3 {
                            p[order[step]] += 1;
                        }
                    }
                    cells.push(cell);
                }
            }
        }
    }
    TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap()
}
fn meshes() -> (TetrahedralMesh, TetrahedralMesh) {
    (volume(1, false), volume(2, true))
}
fn faces(mesh: &TetrahedralMesh, axis: usize) -> Vec<usize> {
    mesh.boundary_faces()
        .iter()
        .enumerate()
        .filter_map(|(i, f)| {
            f.vertices()
                .iter()
                .all(|&v| mesh.vertices_m()[v as usize][axis] == 0.)
                .then_some(i)
        })
        .collect()
}
fn options(limit: usize) -> OverlapOptions {
    OverlapOptions {
        distance_tolerance_m: 1e-12,
        relative_area_tolerance: 1e-10,
        maximum_pair_checks: limit,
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

#[test]
fn faceted_nonmatching_projection_preserves_affine_fields_force_moment_and_work() {
    let (fluid, solid) = meshes();
    let (fx, fz, sx, sz) = (
        faces(&fluid, 0),
        faces(&fluid, 2),
        faces(&solid, 0),
        faces(&solid, 2),
    );
    assert_eq!((fx.len(), fz.len(), sx.len(), sz.len()), (2, 2, 8, 8));
    let patches = [
        SurfacePatch {
            fluid_faces: &fx,
            solid_faces: &sx,
        },
        SurfacePatch {
            fluid_faces: &fz,
            solid_faces: &sz,
        },
    ];
    let mortar = CoplanarMortar::build_faceted(
        &fluid,
        &solid,
        &patches,
        options(91),
        MortarOptions::default(),
        || false,
    )
    .unwrap();
    assert_eq!(mortar.overlap().pair_checks, 91);
    assert!((mortar.overlap().overlap_area_m2 - 2.).abs() < 1e-12);
    let geometry = mortar
        .measure_configuration(&fluid, &solid, || false)
        .unwrap();
    geometry.admit(1e-12, 1. - 1e-12).unwrap();
    let affine = |p: Point3<f64>| {
        [
            1. + p.x - 2. * p.y + 3. * p.z,
            -2. + p.x + p.y - p.z,
            p.x - 3. * p.z,
        ]
    };
    let solid_values: Vec<_> = solid.vertices_m().iter().copied().map(affine).collect();
    let mapped = mortar.interpolate(&solid_values, || false).unwrap();
    for (&i, value) in mortar.fluid_vertices().iter().zip(&mapped.values) {
        for (a, b) in value.iter().zip(affine(fluid.vertices_m()[i])) {
            assert!((a - b).abs() < 1e-11);
        }
    }
    let arbitrary: Vec<_> = solid
        .vertices_m()
        .iter()
        .enumerate()
        .map(|(i, _)| [(i * i) as f64, -(i as f64), 0.2 * (i as f64)])
        .collect();
    let projected = mortar.interpolate(&arbitrary, || false).unwrap();
    // Independently reconstruct the weak projection residual using the
    // overlap quadrature, including contributions at the shared crease.
    let samples = mortar.overlap().transfer.interpolate(&arbitrary).unwrap();
    let mut weak = vec![[0.; 3]; mortar.fluid_vertices().len()];
    for (sample, expected) in mortar.overlap().transfer.samples().iter().zip(samples) {
        let ids = fluid.boundary_faces()[sample.face].vertices().map(|v| {
            mortar
                .fluid_vertices()
                .binary_search(&(v as usize))
                .unwrap()
        });
        let got: [f64; 3] = std::array::from_fn(|axis| {
            (0..3)
                .map(|i| sample.barycentric[i] * projected.values[ids[i]][axis])
                .sum()
        });
        for (i, &id) in ids.iter().enumerate() {
            for axis in 0..3 {
                weak[id][axis] +=
                    sample.area_weight_m2 * sample.barycentric[i] * (got[axis] - expected[axis]);
            }
        }
    }
    assert!(weak.iter().flatten().all(|x| x.abs() < 1e-11));
    let force: Vec<_> = mortar
        .fluid_vertices()
        .iter()
        .enumerate()
        .map(|(i, _)| [0.4 + i as f64, -0.3 * i as f64, 0.7 - i as f64])
        .collect();
    let transferred = mortar.distribute_forces(&force, || false).unwrap();
    #[cfg(feature = "p2-fsi-circulation")]
    if let Ok(path) = std::env::var("HEART_FACETED_MORTAR_TRACE") {
        let xyz = |mesh: &TetrahedralMesh| {
            mesh.vertices_m()
                .iter()
                .map(|p| [p.x, p.y, p.z])
                .collect::<Vec<_>>()
        };
        let samples: Vec<_> = mortar.overlap().transfer.samples().iter().map(|s| serde_json::json!({
            "face":s.face, "position":s.position_m, "bary":s.barycentric, "area":s.area_weight_m2,
        })).collect();
        let fluid_faces: Vec<_> = fx
            .iter()
            .chain(&fz)
            .map(|&i| (i, fluid.boundary_faces()[i].vertices()))
            .collect();
        let solid_faces: Vec<_> = sx
            .iter()
            .chain(&sz)
            .map(|&i| solid.boundary_faces()[i].vertices())
            .collect();
        let trace = serde_json::json!({"fluid_points":xyz(&fluid),"solid_points":xyz(&solid),
            "fluid_faces":fluid_faces,"solid_faces":solid_faces,"fluid_nodes":mortar.fluid_vertices(),
            "samples":samples,"solid_values":arbitrary,"projected":projected.values,
            "fluid_forces":force,"solid_forces":transferred.values});
        let file = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)
            .unwrap();
        serde_json::to_writer_pretty(file, &trace).unwrap();
    }
    let fluid_work: f64 = force
        .iter()
        .zip(&projected.values)
        .map(|(&f, &u)| dot(f, u))
        .sum();
    let solid_work: f64 = transferred
        .values
        .iter()
        .zip(&arbitrary)
        .map(|(&f, &u)| dot(f, u))
        .sum();
    assert!((fluid_work - solid_work).abs() < 1e-10);
    for axis in 0..3 {
        assert!(
            (force.iter().map(|f| f[axis]).sum::<f64>()
                - transferred.values.iter().map(|f| f[axis]).sum::<f64>())
            .abs()
                < 1e-10
        );
        let fm: f64 = mortar
            .fluid_vertices()
            .iter()
            .zip(&force)
            .map(|(&i, &f)| {
                let p = fluid.vertices_m()[i];
                cross([p.x, p.y, p.z], f)[axis]
            })
            .sum();
        let sm: f64 = solid
            .vertices_m()
            .iter()
            .zip(&transferred.values)
            .map(|(p, &f)| cross([p.x, p.y, p.z], f)[axis])
            .sum();
        assert!((fm - sm).abs() < 1e-10);
    }
}

#[test]
fn faceted_assembly_rejects_duplicates_incomplete_coverage_and_exhausted_budget() {
    let (fluid, solid) = meshes();
    let (fx, fz, sx, sz) = (
        faces(&fluid, 0),
        faces(&fluid, 2),
        faces(&solid, 0),
        faces(&solid, 2),
    );
    let patches = [
        SurfacePatch {
            fluid_faces: &fx,
            solid_faces: &sx,
        },
        SurfacePatch {
            fluid_faces: &fz,
            solid_faces: &sz,
        },
    ];
    assert!(matches!(
        CoplanarMortar::build_faceted(
            &fluid,
            &solid,
            &patches,
            options(90),
            MortarOptions::default(),
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        CoplanarMortar::build_faceted(
            &fluid,
            &solid,
            &[patches[0], patches[0]],
            options(1000),
            MortarOptions::default(),
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    let incomplete = [
        SurfacePatch {
            fluid_faces: &fx,
            solid_faces: &sx[..1],
        },
        patches[1],
    ];
    let same_plane = [
        SurfacePatch {
            fluid_faces: &fx[..1],
            solid_faces: &sx[..4],
        },
        SurfacePatch {
            fluid_faces: &fx[1..],
            solid_faces: &sx[4..],
        },
    ];
    assert!(matches!(
        CoplanarMortar::build_faceted(
            &fluid,
            &solid,
            &same_plane,
            options(1000),
            MortarOptions::default(),
            || false
        ),
        Err(Error::InvalidInput(
            "faceted patches share a reference plane"
        ))
    ));
    assert!(matches!(
        CoplanarMortar::build_faceted(
            &fluid,
            &solid,
            &incomplete,
            options(1000),
            MortarOptions::default(),
            || false
        ),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        CoplanarMortar::build_faceted(
            &fluid,
            &solid,
            &patches,
            options(1000),
            MortarOptions::default(),
            || true
        ),
        Err(Error::Cancelled)
    ));
}

#[cfg(feature = "p2-fsi")]
#[test]
fn faceted_interface_advances_a_moving_fsi_trial() {
    use hemo_coupling::tetra_p2_fsi::{
        self, Inputs, MortarFsiOptions, MortarTrialOptions, Options,
    };
    use hemo_mechanics::{
        Material,
        dynamics::{DynamicBody, FixedDof},
    };
    use hemo_solver_3d::tetra_p2::{Mode, Model, Options as FluidOptions};
    let (fluid, solid) = (volume(2, false), volume(3, true));
    let (fx, fz, sx, sz) = (
        faces(&fluid, 0),
        faces(&fluid, 2),
        faces(&solid, 0),
        faces(&solid, 2),
    );
    let patches = [
        SurfacePatch {
            fluid_faces: &fx,
            solid_faces: &sx,
        },
        SurfacePatch {
            fluid_faces: &fz,
            solid_faces: &sz,
        },
    ];
    let mortar = CoplanarMortar::build_faceted(
        &fluid,
        &solid,
        &patches,
        options(1000),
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
        .filter(|(_, p)| p.x == -1. || p.z == -1.)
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
    let state = body.initial_state(&zs, &zs, &zs, || false).unwrap();
    let ports: Vec<_> = fluid
        .boundary_faces()
        .iter()
        .enumerate()
        .filter_map(|(i, f)| {
            [0., 1.]
                .into_iter()
                .any(|y| {
                    f.vertices()
                        .iter()
                        .all(|&v| fluid.vertices_m()[v as usize].y == y)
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
                maximum_dense_fallback_dimension: 512,
                ..Default::default()
            },
            ..Default::default()
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(&ports, || false)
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
    let boundary = vec![[0.; 3]; fluid.vertices_m().len()];
    let pressure = vec![0.2; ports.len()];
    let inputs = || Inputs {
        fluid_mode: Mode::Stokes,
        other_fluid_increment_m: &boundary,
        fluid_body_force_n_m3: &zero_fluid,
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
            maximum_gap_m: 1e-7,
            minimum_opposition_cos: 0.99,
            absolute_interface_power_tolerance_w: 1e-12,
            relative_interface_power_tolerance: 1e-9,
            maximum_total_mortar_work: 214_000_000,
        },
    };
    let step =
        tetra_p2_fsi::trial_mortar(&mortar, &old_fluid, &state, 0.01, inputs(), opts, || false)
            .unwrap();
    assert!(
        step.solid()
            .displacement_m()
            .iter()
            .flatten()
            .any(|x| x.abs() > 1e-12)
    );
    assert!(
        step.velocity_m_s()
            .iter()
            .flatten()
            .any(|x| x.abs() > 1e-12)
    );
    assert!(step.diagnostics.interface_power_residual_w.abs() < 1e-9);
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
        "faceted_step time_s={} power_residual_w={} max_displacement_m={} gap_m={} opposition={} next_time_s={}",
        step.solid().time_s(),
        step.diagnostics.interface_power_residual_w,
        step.solid()
            .displacement_m()
            .iter()
            .flatten()
            .fold(0f64, |a, &v| a.max(v.abs())),
        geometry.maximum_gap_m,
        geometry.minimum_opposition_cos,
        next.solid().time_s()
    );
}

#[cfg(feature = "p2-fsi-circulation")]
mod common;

#[cfg(feature = "p2-fsi-circulation")]
#[test]
fn faceted_circulation_restart_replays_two_steps() {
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
    let scale = |mesh: TetrahedralMesh| {
        TetrahedralMesh::new(
            mesh.vertices_m()
                .iter()
                .map(|p| Point3::new(p.x * 0.001, p.y * 0.001, p.z * 0.001))
                .collect(),
            mesh.cells().to_vec(),
            Default::default(),
            || false,
        )
        .unwrap()
    };
    let (fluid, solid) = (scale(volume(2, false)), scale(volume(3, true)));
    let (fx, fz, sx, sz) = (
        faces(&fluid, 0),
        faces(&fluid, 2),
        faces(&solid, 0),
        faces(&solid, 2),
    );
    let patches = [
        SurfacePatch {
            fluid_faces: &fx,
            solid_faces: &sx,
        },
        SurfacePatch {
            fluid_faces: &fz,
            solid_faces: &sz,
        },
    ];
    let interface = CoplanarMortar::build_faceted(
        &fluid,
        &solid,
        &patches,
        options(1000),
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
        .filter(|(_, p)| p.x == -0.001 || p.z == -0.001)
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
    let zs = vec![[0.; 3]; solid.vertices_m().len()];
    let old_solid = body.initial_state(&zs, &zs, &zs, || false).unwrap();
    let groups: Vec<Vec<usize>> = [0., 0.001]
        .into_iter()
        .map(|y| {
            fluid
                .boundary_faces()
                .iter()
                .enumerate()
                .filter_map(|(i, f)| {
                    f.vertices()
                        .iter()
                        .all(|&v| (fluid.vertices_m()[v as usize].y - y).abs() < 1e-15)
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
            sparse: hemo_solver_3d::tetra_stokes::SparseOptions {
                maximum_dense_fallback_dimension: 512,
                ..Default::default()
            },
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
        interface: &interface,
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
    let per = tetra_p2_fsi::mortar_work_bound(&interface, opts.fsi.maximum_iterations).unwrap();
    let step_work = coupled::mortar_work_bound(
        &interface,
        opts.fsi.maximum_iterations,
        opts.maximum_fsi_evaluations,
    )
    .unwrap();
    let limits = MortarCirculationOptions {
        fsi: tetra_p2_fsi::MortarFsiOptions {
            maximum_gap_m: 1e-8,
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
    let ck_limits = CheckpointLimits {
        maximum_bytes: 32 * 1024 * 1024,
        maximum_json_bytes: 16 * 1024 * 1024,
    };
    let bytes = first.to_checkpoint_bytes(ck_limits, || false).unwrap();
    let policy = RestorePolicy {
        limits: ck_limits,
        maximum_budget: rb,
        maximum_mortar_work: max_work,
        structural_tolerance: RestoreTolerance {
            absolute_force_n: 1e-9,
            relative_force: 1e-9,
        },
        geometry_limits: Default::default(),
    };
    let restored = restore_checkpoint(
        &bytes,
        RestoreTemplate {
            interface: CheckpointInterface::Mortar(&interface, limits.fsi),
            fluid_reference_model: &model,
            body: &body,
            circulation: &circuit,
            options: &opts,
            policy,
        },
        || false,
    )
    .unwrap();
    let partial_interface = CoplanarMortar::build_faceted(
        &fluid,
        &solid,
        &patches[..1],
        options(1000),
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
                interface: CheckpointInterface::Mortar(&partial_interface, limits.fsi),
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
    let resumed =
        coupled::continue_mortar_run(&restored, &interface, &[inputs], &opts, limits, sb, || {
            false
        })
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
        resumed.to_checkpoint_bytes(ck_limits, || false).unwrap(),
        direct.to_checkpoint_bytes(ck_limits, || false).unwrap()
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
    let geometry = interface
        .measure_configuration(direct.fsi().endpoint_mesh(), &moved, || false)
        .unwrap();
    geometry
        .admit(limits.fsi.maximum_gap_m, limits.fsi.minimum_opposition_cos)
        .unwrap();
    println!(
        "faceted_circulation steps={} fsi_evaluations={} volume_error_m3={} checkpoint_bytes={} gap_m={} opposition={}",
        direct.steps().len(),
        direct.usage().fsi_evaluations,
        last.cumulative_volume_change_m3,
        bytes.len(),
        geometry.maximum_gap_m,
        geometry.minimum_opposition_cos
    );
}
