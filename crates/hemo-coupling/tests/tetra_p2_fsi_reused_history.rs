#![cfg(feature = "p2-fsi")]
use hemo_core::Error;
use hemo_coupling::{
    surface_motion::{FaceMapping, SurfaceMotion},
    tetra_p2_fsi::{self, Inputs, Options},
};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_mechanics::dynamics::FixedDof;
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
fn bary(p: Point3<f64>, a: Point3<f64>, b: Point3<f64>, c: Point3<f64>) -> [f64; 3] {
    let det = (b.y - c.y) * (a.x - c.x) + (c.x - b.x) * (a.y - c.y);
    let x = ((b.y - c.y) * (p.x - c.x) + (c.x - b.x) * (p.y - c.y)) / det;
    let y = ((c.y - a.y) * (p.x - c.x) + (a.x - c.x) * (p.y - c.y)) / det;
    [x, y, 1. - x - y].map(|x| {
        if x.abs() < 1e-14 {
            0.
        } else if (x - 1.).abs() < 1e-14 {
            1.
        } else {
            x
        }
    })
}
fn mappings(fluid: &TetrahedralMesh, solid: &TetrahedralMesh) -> Vec<FaceMapping> {
    let solid_faces: Vec<_> = solid
        .boundary_faces()
        .iter()
        .enumerate()
        .filter(|(_, f)| {
            f.vertices()
                .iter()
                .all(|&v| solid.vertices_m()[v as usize].z == 1.)
        })
        .collect();
    let mut result = Vec::new();
    for (fi, face) in fluid.boundary_faces().iter().enumerate() {
        if !face
            .vertices()
            .iter()
            .all(|&v| fluid.vertices_m()[v as usize].z == 1.)
        {
            continue;
        }
        let points = face.vertices().map(|v| fluid.vertices_m()[v as usize]);
        let found = solid_faces
            .iter()
            .find_map(|(si, sf)| {
                let p = sf.vertices().map(|v| solid.vertices_m()[v as usize]);
                let rows = points.map(|q| bary(q, p[0], p[1], p[2]));
                rows.iter()
                    .flatten()
                    .all(|w| *w >= -1e-12 && *w <= 1. + 1e-12)
                    .then_some((*si, rows))
            })
            .unwrap();
        result.push(FaceMapping {
            fluid_face: fi,
            structural_face: found.0,
            structural_weights_at_fluid_vertices: found.1,
        });
    }
    result
}

#[test]
fn reused_filtered_sequence_matches_independent_steps_and_rejects_invalid_options() {
    use hemo_mechanics::hyperelastic::{
        Material as FiniteMaterial, dynamics::DynamicBody as FiniteBody,
    };
    let fluid = grid(2, 0., 1.);
    let solid = grid(1, 1., 0.5);
    let mapping = mappings(&fluid, &solid);
    let interface = SurfaceMotion::new(&fluid, &solid, &mapping, 1e-7, 0.99, || false).unwrap();
    let fixed: Vec<_> = solid
        .vertices_m()
        .iter()
        .enumerate()
        .filter(|(_, p)| p.z == 1.5)
        .flat_map(|(vertex, _)| (0..3).map(move |axis| FixedDof { vertex, axis }))
        .collect();
    let body = FiniteBody::new(
        &solid,
        FiniteMaterial {
            young_modulus_pa: 1000.,
            poisson_ratio: 0.3,
        },
        1000.,
        &fixed,
        Default::default(),
        || false,
    )
    .unwrap();
    let zeros = vec![[0.; 3]; solid.vertices_m().len()];
    let old_solid = body
        .initial_state(&zeros, &zeros, &zeros, || false)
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
                        .all(|&v| fluid.vertices_m()[v as usize].x == x)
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
    let old_velocity = vec![[0.; 3]; model.nodes_m().len()];
    let old_fluid = model
        .initialize_with_momentum_residual(
            &old_velocity,
            &vec![0.; fluid.vertices_m().len()],
            &old_velocity,
            0.,
        )
        .unwrap();
    let other = vec![[0.; 3]; fluid.vertices_m().len()];
    let body_force = vec![[0.; 3]; model.nodes_m().len()];
    let pressure = vec![0.2; ports.len()];
    let options = Options {
        maximum_iterations: 30,
        relaxation: 0.7,
        absolute_displacement_tolerance_m: 1e-11,
        maximum_sparse_work: 31_000_000_000,
        absolute_energy_balance_tolerance_j: 1e-10,
        relative_energy_balance_tolerance: 1e-4,
        structural_acceptance: hemo_mechanics::dynamics::Acceptance {
            relative_energy_residual: 1e-4,
            absolute_energy_residual_j: 1e-10,
        },
        ..Default::default()
    };
    let inputs = || Inputs {
        fluid_mode: Mode::Stokes,
        other_fluid_increment_m: &other,
        fluid_body_force_n_m3: &body_force,
        port_pressure_pa: &pressure,
        old_port_pressure_pa: None,
        port_traction_offsets: None,
        old_external_solid_force_n: &zeros,
        new_external_solid_force_n: &zeros,
    };

    let filtered = Options {
        relaxation_strategy: tetra_p2_fsi::RelaxationStrategy::FilteredMultisecant {
            depth: 4,
            filter: 1e-3,
            step_limit: 5.0,
        },
        ..options
    };
    let mut reference = Vec::new();
    tetra_p2_fsi::trial_hyperelastic_sequence_full_inspected(
        &interface,
        &old_fluid,
        &old_solid,
        0.01,
        inputs(),
        filtered,
        3,
        |_, _| Ok(()),
        |_, _| Ok(()),
        |_, _, _, step, _| {
            reference.push((
                step.solid().displacement_m().to_vec(),
                step.velocity_m_s().to_vec(),
            ));
            Ok(())
        },
        || false,
    )
    .unwrap();
    let mut accepted = 0;
    tetra_p2_fsi::trial_hyperelastic_sequence_reused_filtered_full_inspected(
        &interface,
        &old_fluid,
        &old_solid,
        0.01,
        inputs(),
        filtered,
        3,
        |_, _| Ok(()),
        |_, _| Ok(()),
        |index, _, previous, step, endpoint| {
            assert_eq!(index, accepted + 1);
            assert!((previous.time_s() - (index - 1) as f64 * 0.01).abs() < 1e-14);
            assert!((endpoint.time_s() - index as f64 * 0.01).abs() < 1e-14);
            assert!(step.diagnostics().displacement_residual_m <= 1e-9);
            for (a, b) in step
                .solid()
                .displacement_m()
                .iter()
                .flatten()
                .zip(reference[index - 1].0.iter().flatten())
            {
                assert!((a - b).abs() < 1e-8);
            }
            for (a, b) in step
                .velocity_m_s()
                .iter()
                .flatten()
                .zip(reference[index - 1].1.iter().flatten())
            {
                assert!((a - b).abs() < 1e-6);
            }
            accepted += 1;
            Ok(())
        },
        || false,
    )
    .unwrap();
    assert_eq!(accepted, 3);
    assert!(matches!(
        tetra_p2_fsi::trial_hyperelastic_sequence_reused_filtered_full_inspected(
            &interface,
            &old_fluid,
            &old_solid,
            0.01,
            inputs(),
            options,
            2,
            |_, _| Ok(()),
            |_, _| Ok(()),
            |_, _, _, _, _| Ok(()),
            || false,
        ),
        Err(Error::InvalidInput("FSI sequence options or varying loads"))
    ));
    let mut seen = 0;
    let failure = tetra_p2_fsi::trial_hyperelastic_sequence_reused_filtered_full_inspected(
        &interface,
        &old_fluid,
        &old_solid,
        0.01,
        inputs(),
        filtered,
        3,
        |_, _| Ok(()),
        |_, _| Ok(()),
        |index, _, _, _, _| {
            seen = index;
            if index == 2 {
                Err(Error::Cancelled)
            } else {
                Ok(())
            }
        },
        || false,
    );
    assert!(matches!(failure, Err(Error::Cancelled)));
    assert_eq!(seen, 2);
    assert_eq!(old_solid.time_s(), 0.);
    assert_eq!(old_fluid.time_s(), 0.);
}
