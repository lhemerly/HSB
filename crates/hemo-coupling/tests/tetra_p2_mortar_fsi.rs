#![cfg(feature = "p2-fsi")]
use hemo_core::Error;
use hemo_coupling::{
    surface_overlap::{CoplanarMortar, MortarOptions, OverlapOptions},
    tetra_p2_fsi::{self, Inputs, MortarFsiOptions, MortarTrialOptions, Options},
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
fn crossing_mortar_trial_moves_and_rejects_without_mutation() {
    let fluid = grid(3, 0., 1.);
    let solid = grid(2, -1., 1.);
    let ff = patch(&fluid);
    let sf = patch(&solid);
    assert_eq!((ff.len(), sf.len()), (18, 8));
    let mortar = CoplanarMortar::build(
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
    let zero_solid = vec![[0.; 3]; solid.vertices_m().len()];
    let old_solid = body
        .initial_state(&zero_solid, &zero_solid, &zero_solid, || false)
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
                        .all(|v| fluid.vertices_m()[*v as usize].x == x)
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
        old_external_solid_force_n: &zero_solid,
        new_external_solid_force_n: &zero_solid,
    };
    let fsi = Options {
        maximum_iterations: 30,
        relaxation: 0.7,
        absolute_displacement_tolerance_m: 1e-11,
        maximum_sparse_work: 31_000_000_000,
        ..Default::default()
    };
    let mortar_options = MortarFsiOptions {
        maximum_gap_m: 1e-7,
        minimum_opposition_cos: 0.99,
        absolute_interface_power_tolerance_w: 1e-12,
        relative_interface_power_tolerance: 1e-9,
        maximum_total_mortar_work: 214_000_000,
    };
    let options = MortarTrialOptions {
        fsi,
        mortar: mortar_options,
    };
    assert_eq!(
        tetra_p2_fsi::mortar_work_bound(&mortar, 30).unwrap(),
        214_000_000
    );
    let low = MortarTrialOptions {
        mortar: MortarFsiOptions {
            maximum_total_mortar_work: 213_999_999,
            ..mortar_options
        },
        ..options
    };
    assert!(matches!(
        tetra_p2_fsi::trial_mortar(&mortar, &old_fluid, &old_solid, 0.01, inputs(), low, || {
            false
        }),
        Err(Error::ResourceLimit("FSI mortar work"))
    ));
    assert!(matches!(
        tetra_p2_fsi::trial_mortar(
            &mortar,
            &old_fluid,
            &old_solid,
            0.01,
            inputs(),
            options,
            || true
        ),
        Err(Error::Cancelled)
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
    let mut displaced = zero_solid.clone();
    let center = solid
        .vertices_m()
        .iter()
        .position(|p| p.x == 0.5 && p.y == 0.5 && p.z == 0.)
        .unwrap();
    displaced[center][2] = 0.001;
    let mismatched_solid = body
        .initial_state(&displaced, &zero_solid, &zero_solid, || false)
        .unwrap();
    assert!(matches!(
        tetra_p2_fsi::trial_mortar(
            &mortar,
            &old_fluid,
            &mismatched_solid,
            0.01,
            inputs(),
            options,
            || false
        ),
        Err(Error::InvalidInput("mortar current gap"))
    ));
    assert_eq!(mismatched_solid.displacement_m(), displaced);
    assert_eq!(mismatched_solid.time_s(), 0.);
    let step = tetra_p2_fsi::trial_mortar(
        &mortar,
        &old_fluid,
        &old_solid,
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
            .any(|x| x.abs() > 1e-12)
    );
    assert!(
        step.velocity_m_s()
            .iter()
            .flatten()
            .any(|x| x.abs() > 1e-12)
    );
    assert!(step.diagnostics.interface_power_residual_w.abs() < 1e-9);
    let positions: Vec<_> = solid
        .vertices_m()
        .iter()
        .zip(step.solid().displacement_m())
        .map(|(p, u)| Point3::new(p.x + u[0], p.y + u[1], p.z + u[2]))
        .collect();
    let solid_current = TetrahedralMesh::new(
        positions,
        solid.cells().to_vec(),
        Default::default(),
        || false,
    )
    .unwrap();
    let geometry = mortar
        .measure_configuration(step.endpoint_mesh(), &solid_current, || false)
        .unwrap();
    geometry
        .admit(
            mortar_options.maximum_gap_m,
            mortar_options.minimum_opposition_cos,
        )
        .unwrap();
    eprintln!(
        "crossing trial: iterations={}, gap_m={:.17e}, opposition={:.17e}, power_residual_w={:.17e}, max_displacement_m={:.17e}",
        step.diagnostics.iterations,
        geometry.maximum_gap_m,
        geometry.minimum_opposition_cos,
        step.diagnostics.interface_power_residual_w,
        step.solid()
            .displacement_m()
            .iter()
            .flatten()
            .fold(0f64, |a, x| a.max(x.abs()))
    );
    let next_model = step.endpoint_model(|| false).unwrap();
    let next_fluid = step.bind_fluid(&next_model).unwrap();
    if let Ok(path) = std::env::var("HEART_MORTAR_FSI_TRACE") {
        let xyz = |mesh: &TetrahedralMesh| {
            mesh.vertices_m()
                .iter()
                .map(|p| [p.x, p.y, p.z])
                .collect::<Vec<_>>()
        };
        let faces =
            |mesh: &TetrahedralMesh| {
                mesh.boundary_faces().iter().map(|f| serde_json::json!({
                "vertices": f.vertices(), "normal": f.outward_normal(), "area": f.area_m2()
            })).collect::<Vec<_>>()
            };
        let cells: Vec<_> = (0..fluid.cells().len())
            .map(|i| next_model.cell_velocity_nodes(i).unwrap())
            .collect();
        let interface_nodes: Vec<_> = ff
            .iter()
            .map(|&i| next_model.boundary_face_velocity_nodes(i).unwrap())
            .collect();
        let trace = serde_json::json!({
            "fluid_reference_vertices": xyz(&fluid), "fluid_current_vertices": xyz(step.endpoint_mesh()),
            "fluid_cells": fluid.cells(), "fluid_cell_nodes": cells,
            "fluid_reference_faces": faces(&fluid), "fluid_current_faces": faces(step.endpoint_mesh()),
            "fluid_interface_faces": ff, "fluid_interface_face_nodes": interface_nodes,
            "fluid_boundary_nodes": next_model.boundary_nodes(), "port_faces": ports,
            "solid_reference_vertices": xyz(&solid), "solid_current_vertices": xyz(&solid_current),
            "solid_reference_faces": faces(&solid), "solid_interface_faces": sf,
            "solid_displacement_m": step.solid().displacement_m(), "solid_velocity_m_s": step.solid().velocity_m_s(),
            "solid_force_n": step.solid().force_n(), "external_solid_force_n": zero_solid,
            "old_fluid_velocity_m_s": old_fluid.velocity_m_s(), "fluid_body_force_n_m3": zero_fluid,
            "fluid_velocity_m_s": step.velocity_m_s(), "fluid_mode": "stokes", "time_scheme": "backward_euler",
            "viscous_form": "vector_laplacian",
            "stage_velocity_m_s": step.stage_velocity_m_s(), "stage_pressure_pa": step.stage_pressure_pa(),
            "stage_momentum_residual_n": step.stage_momentum_residual_n(),
            "mesh_vertex_velocity_m_s": step.endpoint_mesh_velocity_m_s(),
            "port_pressure_pa": 0.2, "rho": 1.0, "mu": 0.1, "dt_s": 0.01,
            "geometry_gap_m": geometry.maximum_gap_m, "interface_power_residual_w": step.diagnostics.interface_power_residual_w,
        });
        let file = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(path)
            .unwrap();
        serde_json::to_writer_pretty(file, &trace).unwrap();
    }
    let next = tetra_p2_fsi::trial_mortar(
        &mortar,
        &next_fluid,
        step.solid(),
        0.01,
        inputs(),
        options,
        || false,
    )
    .unwrap();
    assert!((next.solid().time_s() - 0.02).abs() < 1e-12);
    assert!(next.diagnostics.interface_power_residual_w.abs() < 1e-9);
    let layout = body.checkpoint_layout(|| false).unwrap();
    let encoded = step.solid().checkpoint_state(|| false).unwrap();
    let restored_solid = body
        .checkpoint_restore(
            &layout,
            &encoded,
            hemo_mechanics::dynamics::checkpoint::RestoreTolerance {
                absolute_force_n: 1e-9,
                relative_force: 1e-9,
            },
            || false,
        )
        .unwrap();
    assert_eq!(
        restored_solid.acceleration_m_s2(),
        step.solid().acceleration_m_s2()
    );
    assert_eq!(restored_solid.force_n(), step.solid().force_n());
    let replay = tetra_p2_fsi::trial_mortar(
        &mortar,
        &next_fluid,
        &restored_solid,
        0.01,
        inputs(),
        options,
        || false,
    )
    .unwrap();
    assert_eq!(replay.velocity_m_s(), next.velocity_m_s());
    assert_eq!(replay.pressure_pa(), next.pressure_pa());
    assert_eq!(
        replay.solid().displacement_m(),
        next.solid().displacement_m()
    );
    assert_eq!(replay.solid().velocity_m_s(), next.solid().velocity_m_s());
    assert_eq!(
        replay.solid().acceleration_m_s2(),
        next.solid().acceleration_m_s2()
    );
    assert_eq!(replay.solid().force_n(), next.solid().force_n());
    let old_pressure = vec![0.; ports.len()];
    let mut midpoint_inputs = inputs();
    midpoint_inputs.old_port_pressure_pa = Some(&old_pressure);
    let midpoint_options = MortarTrialOptions {
        fsi: Options {
            time_scheme: hemo_solver_3d::tetra_p2::TimeScheme::Midpoint,
            ..fsi
        },
        ..options
    };
    let midpoint = tetra_p2_fsi::trial_mortar(
        &mortar,
        &old_fluid,
        &old_solid,
        0.01,
        midpoint_inputs,
        midpoint_options,
        || false,
    )
    .unwrap();
    assert!(
        midpoint
            .solid()
            .displacement_m()
            .iter()
            .flatten()
            .any(|x| x.abs() > 1e-12)
    );
    assert!(midpoint.diagnostics.interface_power_residual_w.abs() < 1e-9);
    assert_eq!(old_solid.time_s(), 0.);
    assert_eq!(old_fluid.time_s(), 0.);
}
