#![cfg(feature = "p2-fsi-circulation")]
mod common;
use hemo_core::PA_PER_MMHG;
use hemo_coupling::{
    surface_overlap::{CoplanarMortar, MortarOptions, OverlapOptions},
    tetra_multiscale::{Limits, Port},
    tetra_p2_fsi,
    tetra_p2_fsi_circulation::{
        self as coupled, Inputs, MortarCirculationOptions, MortarOld, Options,
    },
    tetra_p2_hydrostatic::{self, MortarInitializationOptions},
    tetra_p2_steady_fsi,
};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::{
    Material,
    dynamics::{DynamicBody, FixedDof},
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
fn initialized_flowing_mortar_state_advances_with_circulation() {
    let fluid = scaled(&grid(3, 0., 1.), 0.001);
    let solid = scaled(&grid(2, -1., 1.), 0.001);
    let ff = patch(&fluid);
    let sf = patch(&solid);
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
        .filter(|(_, p)| p.z == -0.001)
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
        hemo_mechanics::Options {
            absolute_tolerance_n: 1e-14,
            relative_tolerance: 1e-10,
            ..Default::default()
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
    let solid_zero = vec![[0.; 3]; solid.vertices_m().len()];
    let fluid_zero = vec![[0.; 3]; model.nodes_m().len()];
    let delta = vec![[0.; 3]; fluid.vertices_m().len()];
    let circuit = common::passive([0.2 / PA_PER_MMHG, 0.1 / PA_PER_MMHG], 0.0001, false);
    let pressures = circuit.pressures().unwrap();
    let face_pressure: Vec<_> = selected
        .iter()
        .map(|f| {
            if groups[0].contains(f) {
                pressures[0].value
            } else {
                pressures[1].value
            }
        })
        .collect();
    let fixed_point = tetra_p2_hydrostatic::Options {
        maximum_iterations: 30,
        relaxation: 0.7,
        absolute_displacement_tolerance_m: 1e-15,
        relative_displacement_tolerance: 0.,
        absolute_force_tolerance_n: 1e-12,
        relative_force_tolerance: 0.,
        ..Default::default()
    };
    let init_mortar = MortarInitializationOptions {
        maximum_gap_m: 1e-9,
        minimum_opposition_cos: 0.99,
        maximum_total_mortar_work: tetra_p2_hydrostatic::mortar_work_bound(
            &interface,
            fixed_point.maximum_iterations,
        )
        .unwrap(),
    };
    let init = tetra_p2_steady_fsi::initialize_mortar(
        &interface,
        &model,
        &body,
        tetra_p2_steady_fsi::Inputs {
            face_pressures_pa: &face_pressure,
            port_traction_offsets_pa: None,
            fluid_body_force_n_m3: &fluid_zero,
            external_solid_force_n: &solid_zero,
        },
        tetra_p2_steady_fsi::Options {
            fixed_point,
            ..Default::default()
        },
        init_mortar,
        || false,
    )
    .unwrap();
    let current = Model::new(
        init.fluid_mesh(),
        model.gauge_vertex(),
        model.options(),
        || false,
    )
    .unwrap()
    .with_traction_faces(&selected, || false)
    .unwrap();
    let old_fluid = init.fluid_state(&current).unwrap();
    eprintln!(
        "steady_initialization update_m={:.17e} force_residual_n={:.17e} max_displacement_m={:.17e}",
        init.maximum_displacement_update_m(),
        init.maximum_free_force_residual_n(),
        init.solid()
            .displacement_m()
            .iter()
            .flatten()
            .fold(0f64, |m, x| m.max(x.abs()))
    );
    assert!(
        old_fluid
            .velocity_m_s()
            .iter()
            .flatten()
            .any(|x| x.abs() > 1e-7)
    );
    assert_eq!(init.face_pressures_pa(), face_pressure);
    let old = MortarOld {
        interface: &interface,
        fluid: &old_fluid,
        solid: init.solid(),
        circulation: &circuit,
        face_pressure_pa: init.face_pressures_pa(),
    };
    let inputs = Inputs {
        dt_s: 0.0001,
        fluid_mode: Mode::Stokes,
        other_fluid_increment_m: &delta,
        fluid_body_force_n_m3: &fluid_zero,
        port_traction_offsets: None,
        old_external_solid_force_n: &solid_zero,
        new_external_solid_force_n: &solid_zero,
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
    let per = tetra_p2_fsi::mortar_work_bound(&interface, options.fsi.maximum_iterations).unwrap();
    let mortar = MortarCirculationOptions {
        fsi: tetra_p2_fsi::MortarFsiOptions {
            maximum_gap_m: 1e-9,
            minimum_opposition_cos: 0.99,
            absolute_interface_power_tolerance_w: 1e-14,
            relative_interface_power_tolerance: 1e-9,
            maximum_total_mortar_work: per,
        },
        maximum_total_mortar_work: 16 * per,
    };
    let budget = AdvanceBudget {
        maximum_steps: 10000,
        maximum_attempts: 20000,
    };
    let run_budget = coupled::RunBudget {
        maximum_steps: 2,
        maximum_fsi_evaluations: 32,
        maximum_network_evaluations: 32,
        maximum_network_steps: 20000,
        maximum_network_attempts: 40000,
        maximum_sparse_work: 32 * options.fsi.maximum_sparse_work,
        maximum_structural_cell_applications: 32 * options.fsi.maximum_structural_cell_applications,
        maximum_harmonic_cell_applications: 32 * options.fsi.maximum_harmonic_cell_applications,
        maximum_jacobian_subintervals: 32 * options.fsi.maximum_total_jacobian_subintervals,
        maximum_cumulative_volume_error_m3: 1e-18,
    };
    let start_volumes = circuit.volumes_m3().to_vec();
    let run = coupled::run_mortar(
        old,
        &[inputs, inputs],
        &options,
        mortar,
        budget,
        run_budget,
        32 * per,
        || false,
    )
    .unwrap();
    assert_eq!(run.steps().len(), 2);
    assert!(
        run.steps()
            .iter()
            .all(|s| s.maximum_pressure_residual_pa <= options.coupling.pressure_tolerance_pa)
    );
    assert!(
        run.steps()
            .iter()
            .all(|s| s.cumulative_volume_change_m3.abs()
                <= run_budget.maximum_cumulative_volume_error_m3)
    );
    assert!(run.steps()[0].fsi.old_force_residual_n < 1e-9);
    assert_eq!(circuit.volumes_m3(), start_volumes);
    assert_eq!(init.solid().time_s(), 0.);
    assert_eq!(
        run.mortar_usage().unwrap().admitted_work,
        per * run.usage().fsi_evaluations as u64
    );
    use coupled::checkpoint::{
        CheckpointInterface, CheckpointLimits, RestorePolicy, RestoreTemplate, restore_checkpoint,
    };
    let checkpoint_limits = CheckpointLimits {
        maximum_bytes: 32 * 1024 * 1024,
        maximum_json_bytes: 16 * 1024 * 1024,
    };
    let bytes = run
        .to_checkpoint_bytes(checkpoint_limits, || false)
        .unwrap();
    let restored = restore_checkpoint(
        &bytes,
        RestoreTemplate {
            interface: CheckpointInterface::Mortar(&interface, mortar.fsi),
            fluid_reference_model: &model,
            body: &body,
            circulation: &circuit,
            options: &options,
            policy: RestorePolicy {
                limits: checkpoint_limits,
                maximum_budget: run_budget,
                maximum_mortar_work: 32 * per,
                structural_tolerance: hemo_mechanics::dynamics::checkpoint::RestoreTolerance {
                    absolute_force_n: 1e-9,
                    relative_force: 1e-9,
                },
                geometry_limits: Default::default(),
            },
        },
        || false,
    )
    .unwrap();
    assert_eq!(
        restored
            .to_checkpoint_bytes(checkpoint_limits, || false)
            .unwrap(),
        bytes
    );
    assert_eq!(restored.usage(), run.usage());
    assert_eq!(restored.fsi().velocity_m_s(), run.fsi().velocity_m_s());
    assert_eq!(
        restored.fsi().solid().displacement_m(),
        run.fsi().solid().displacement_m()
    );
    assert_eq!(
        restored.circulation().volumes_m3(),
        run.circulation().volumes_m3()
    );
    assert!(matches!(
        coupled::continue_mortar_run(
            &restored,
            &interface,
            &[inputs],
            &options,
            mortar,
            budget,
            || false
        ),
        Err(hemo_core::Error::ResourceLimit("FSI circulation run steps"))
    ));
    eprintln!(
        "init_iterations={} pressure_residual_pa={:.17e} steps={} evaluations={} cumulative_volume_m3={:.17e}",
        init.iterations(),
        run.steps()[0].maximum_pressure_residual_pa,
        run.steps().len(),
        run.usage().fsi_evaluations,
        run.steps()[1].cumulative_volume_change_m3
    );
}
