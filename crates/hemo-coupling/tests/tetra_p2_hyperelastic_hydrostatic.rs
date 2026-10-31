#![cfg(feature = "p2-fsi")]
use hemo_core::Error;
use hemo_coupling::surface_overlap::{
    ChartPatch, CoplanarMortar, MortarOptions, ObjectiveMortar, ObjectiveOptions, OverlapOptions,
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
use hemo_coupling::surface_overlap::ObjectiveStepOptions;
use hemo_coupling::tetra_p2_fsi::{self, Inputs, MortarFsiOptions, ObjectiveTrialOptions, Options};
use hemo_mechanics::{
    dynamics::FixedDof,
    hyperelastic::{Material, dynamics::DynamicBody},
};
use hemo_solver_3d::tetra_p2::{Mode, Model, Options as FluidOptions};

#[test]
fn finite_hydrostatic_objective_initializes_a_balanced_fsi_step() {
    let fluid = grid(2, false);
    let solid = grid(1, true);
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
    let boundary = vec![[0.; 3]; fluid.vertices_m().len()];
    let pressure = vec![0.2; ports.len()];

    use hemo_coupling::tetra_p2_hydrostatic::{self, MortarInitializationOptions};
    let init_options = tetra_p2_hydrostatic::Options {
        maximum_iterations: 40,
        relaxation: 0.7,
        absolute_displacement_tolerance_m: 1e-11,
        relative_displacement_tolerance: 0.,
        absolute_force_tolerance_n: 1e-9,
        relative_force_tolerance: 0.,
        ..Default::default()
    };
    let work =
        tetra_p2_hydrostatic::objective_mortar_work_bound(&mortar, init_options.maximum_iterations)
            .unwrap();
    let limits = MortarInitializationOptions {
        maximum_gap_m: 0.005,
        minimum_opposition_cos: 0.99,
        maximum_total_mortar_work: work,
    };
    assert!(matches!(
        tetra_p2_hydrostatic::initialize_hyperelastic_objective(
            &mortar,
            &model,
            &body,
            0.2,
            &zs,
            init_options,
            MortarInitializationOptions {
                maximum_total_mortar_work: work - 1,
                ..limits
            },
            || false
        ),
        Err(Error::ResourceLimit("FSI initialization mortar work"))
    ));
    assert!(matches!(
        tetra_p2_hydrostatic::initialize_hyperelastic_objective(
            &mortar,
            &model,
            &body,
            0.2,
            &zs,
            tetra_p2_hydrostatic::Options {
                maximum_total_structural_cell_applications: 0,
                ..init_options
            },
            limits,
            || false
        ),
        Err(Error::ResourceLimit("hydrostatic admitted work"))
    ));
    assert!(matches!(
        tetra_p2_hydrostatic::initialize_hyperelastic_objective(
            &mortar,
            &model,
            &body,
            0.2,
            &zs,
            init_options,
            limits,
            || true
        ),
        Err(Error::Cancelled)
    ));
    let init = tetra_p2_hydrostatic::initialize_hyperelastic_objective(
        &mortar,
        &model,
        &body,
        0.2,
        &zs,
        init_options,
        limits,
        || false,
    )
    .unwrap();
    assert!(init.iterations() > 1);
    assert!(
        init.solid()
            .displacement_m()
            .iter()
            .flatten()
            .any(|v| v.abs() > 1e-12)
    );
    assert!(init.maximum_displacement_update_m() <= init_options.absolute_displacement_tolerance_m);
    assert!(init.maximum_free_force_residual_n() <= init_options.absolute_force_tolerance_n);
    assert!(
        init.solid()
            .velocity_m_s()
            .iter()
            .flatten()
            .all(|v| *v == 0.)
    );
    let current_model = Model::new(init.fluid_mesh(), 0, model.options(), || false)
        .unwrap()
        .with_traction_faces(&ports, || false)
        .unwrap();
    let current_fluid = init.fluid_state(&current_model).unwrap();
    assert!(matches!(
        init.fluid_state(&model),
        Err(Error::InvalidInput("hydrostatic fluid model mismatch"))
    ));
    assert!(current_fluid.pressure_pa().iter().all(|p| *p == 0.2));
    let reaction = mortar
        .base()
        .condense_p2_reactions(
            &current_model,
            current_fluid.momentum_residual_n().unwrap(),
            || false,
        )
        .unwrap();
    let mapped = mortar
        .state(init.solid().displacement_m(), || false)
        .unwrap()
        .distribute_forces(&reaction.vertex_forces_n, || false)
        .unwrap();
    assert_eq!(mapped.values, init.interface_force_n());
    assert_eq!(mapped.values, init.solid().force_n());
    let before = init.solid().displacement_m().to_vec();
    let opts = Options {
        maximum_iterations: 30,
        relaxation: 0.7,
        absolute_displacement_tolerance_m: 1e-11,
        maximum_sparse_work: 31_000_000_000,
        ..Default::default()
    };
    let step = ObjectiveStepOptions {
        absolute_velocity_tolerance_m_s: 1e-9,
        relative_velocity_tolerance: 1e-12,
        minimum_deformation_fraction: 1e-8,
        minimum_normalized_pivot: 1e-10,
        maximum_correction_gain: 10.,
        maximum_rigid_leakage: 1e-8,
        maximum_total_work: 5_000_000,
    };
    let bound = tetra_p2_fsi::objective_mortar_work_bound(
        &mortar,
        opts.maximum_iterations,
        step.maximum_total_work,
    )
    .unwrap();
    let fsi = tetra_p2_fsi::trial_hyperelastic_objective(
        &mortar,
        None,
        &current_fluid,
        init.solid(),
        0.01,
        Inputs {
            fluid_mode: Mode::Stokes,
            other_fluid_increment_m: &boundary,
            fluid_body_force_n_m3: &zero,
            port_pressure_pa: &pressure,
            old_port_pressure_pa: Some(&pressure),
            port_traction_offsets: None,
            old_external_solid_force_n: &zs,
            new_external_solid_force_n: &zs,
        },
        ObjectiveTrialOptions {
            fsi: opts,
            mortar: MortarFsiOptions {
                maximum_gap_m: 0.005,
                minimum_opposition_cos: 0.99,
                absolute_interface_power_tolerance_w: 1e-12,
                relative_interface_power_tolerance: 1e-9,
                maximum_total_mortar_work: bound,
            },
            step,
            history_displacement_tolerance_m: 1e-9,
            history_velocity_tolerance_m_s: 1e-7,
            old_fluid_geometry_tolerance_m: 1e-9,
        },
        || false,
    )
    .unwrap();
    let drift = fsi
        .physical
        .solid()
        .displacement_m()
        .iter()
        .flatten()
        .zip(before.iter().flatten())
        .fold(0_f64, |m, (a, b)| m.max((a - b).abs()));
    assert!(drift < 1e-10, "static displacement drift {drift}");
    assert!(
        fsi.physical
            .velocity_m_s()
            .iter()
            .flatten()
            .all(|v| v.abs() < 1e-8)
    );
    if let Some(path) = std::env::var_os("HEART_HYPERELASTIC_HYDROSTATIC_TRACE") {
        let data = serde_json::json!({"schema":"heart-finite-hydrostatic-objective-v1","pressure_pa":0.2,
          "young_pa":1000.,"poisson":0.3,"density_kg_m3":1000.,"solid_points":solid.vertices_m().iter().map(|p|[p.x,p.y,p.z]).collect::<Vec<_>>(),
          "solid_cells":solid.cells(),"fixed_dofs":fixed.iter().map(|d|[d.vertex,d.axis]).collect::<Vec<_>>(),
          "mass_kg":body.lumped_mass_kg(),"displacement_m":init.solid().displacement_m(),"acceleration_m_s2":init.solid().acceleration_m_s2(),
          "force_n":init.solid().force_n(),"maximum_free_force_residual_n":init.maximum_free_force_residual_n(),"maximum_displacement_update_m":init.maximum_displacement_update_m()});
        use std::io::Write;
        let mut f = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)
            .unwrap();
        serde_json::to_writer(&mut f, &data).unwrap();
        writeln!(f).unwrap();
    }
}

#[test]
fn finite_hydrostatic_matching_and_mortar_use_the_same_static_body() {
    use hemo_coupling::{
        surface_motion::{FaceMapping, SurfaceMotion},
        tetra_p2_hydrostatic::{self, MortarInitializationOptions},
    };
    let fluid = grid(1, false);
    let solid = grid(1, true);
    let fluid_faces = faces(&fluid);
    let solid_faces = faces(&solid);
    let same_point = |v: u32, w: u32| {
        let a = fluid.vertices_m()[v as usize];
        let b = solid.vertices_m()[w as usize];
        (a.x - b.x).abs() < 1e-12 && (a.y - b.y).abs() < 1e-12 && (a.z - b.z).abs() < 1e-12
    };
    let mut mappings = Vec::new();
    for &face in &fluid_faces {
        let fv = fluid.boundary_faces()[face].vertices();
        let solid_face = *solid_faces
            .iter()
            .find(|&&other| {
                let sv = solid.boundary_faces()[other].vertices();
                fv.iter().all(|&v| sv.iter().any(|&w| same_point(v, w)))
            })
            .unwrap();
        let sv = solid.boundary_faces()[solid_face].vertices();
        let weights = fv.map(|v| {
            let mut row = [0.; 3];
            let index = sv.iter().position(|&w| same_point(v, w)).unwrap();
            row[index] = 1.;
            row
        });
        mappings.push(FaceMapping {
            fluid_face: face,
            structural_face: solid_face,
            structural_weights_at_fluid_vertices: weights,
        });
    }
    let matching = SurfaceMotion::new(&fluid, &solid, &mappings, 1e-8, 0.99, || false).unwrap();
    let mortar = CoplanarMortar::build(
        &fluid,
        &solid,
        &fluid_faces,
        &solid_faces,
        OverlapOptions {
            distance_tolerance_m: 1e-8,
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
            ..Default::default()
        },
        || false,
    )
    .unwrap()
    .with_traction_faces(&ports, || false)
    .unwrap();
    let zero = vec![[0.; 3]; solid.vertices_m().len()];
    let options = tetra_p2_hydrostatic::Options {
        maximum_iterations: 40,
        relaxation: 0.7,
        absolute_displacement_tolerance_m: 1e-11,
        relative_displacement_tolerance: 0.,
        absolute_force_tolerance_n: 1e-9,
        relative_force_tolerance: 0.,
        ..Default::default()
    };
    let limits = MortarInitializationOptions {
        maximum_gap_m: 1e-8,
        minimum_opposition_cos: 0.99,
        maximum_total_mortar_work: tetra_p2_hydrostatic::mortar_work_bound(
            &mortar,
            options.maximum_iterations,
        )
        .unwrap(),
    };
    let a = tetra_p2_hydrostatic::initialize_hyperelastic(
        &matching,
        &model,
        &body,
        0.2,
        &zero,
        options,
        || false,
    )
    .unwrap();
    let b = tetra_p2_hydrostatic::initialize_hyperelastic_mortar(
        &mortar,
        &model,
        &body,
        0.2,
        &zero,
        options,
        limits,
        || false,
    )
    .unwrap();
    let difference = a
        .solid()
        .displacement_m()
        .iter()
        .flatten()
        .zip(b.solid().displacement_m().iter().flatten())
        .fold(0_f64, |m, (x, y)| m.max((x - y).abs()));
    assert!(
        difference < 1e-9,
        "matching/mortar equilibrium differs by {difference}"
    );
    assert!(a.maximum_free_force_residual_n() <= 1e-9 && b.maximum_free_force_residual_n() <= 1e-9);
    let mut external = zero.clone();
    external[fixed[0].vertex][fixed[0].axis] = 1e6;
    assert_eq!(body.maximum_free_force_n(&external, || false).unwrap(), 0.);
}
