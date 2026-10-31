#![cfg(feature = "surface-traction")]
use hemo_core::Error;
use hemo_coupling::surface_overlap::{
    CoplanarMortar, MortarGeometryDiagnostics, MortarOptions, OverlapOptions, build,
};
use hemo_geom::{Point3, volume::TetrahedralMesh};

fn mesh(solid: bool, variant: bool) -> TetrahedralMesh {
    let mut points = [
        [0., 0., 0.],
        [1., 0., 0.],
        [1., 1., 0.],
        [0., 1., 0.],
        [0.5, 0.5, if solid { -1. } else { 1. }],
    ];
    let mut cells = if solid {
        vec![[0, 1, 3, 4], [1, 2, 3, 4]]
    } else {
        vec![[0, 1, 2, 4], [0, 2, 3, 4]]
    };
    if variant {
        points.swap(1, 3);
        for cell in &mut cells {
            for id in cell.iter_mut() {
                if *id == 1 {
                    *id = 3;
                } else if *id == 3 {
                    *id = 1;
                }
            }
            cell.reverse();
        }
        cells.reverse();
    }
    TetrahedralMesh::new(
        points
            .iter()
            .map(|p| Point3::new(p[0], p[1], p[2]))
            .collect(),
        cells,
        Default::default(),
        || false,
    )
    .unwrap()
}

fn patch(mesh: &TetrahedralMesh) -> Vec<usize> {
    mesh.boundary_faces()
        .iter()
        .enumerate()
        .filter(|(_, f)| {
            f.vertices()
                .iter()
                .all(|v| mesh.vertices_m()[*v as usize].z == 0.)
        })
        .map(|(i, _)| i)
        .collect()
}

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

fn overlap_options() -> OverlapOptions {
    OverlapOptions {
        distance_tolerance_m: 1e-12,
        relative_area_tolerance: 1e-10,
        maximum_pair_checks: 100,
    }
}

fn close(a: f64, b: f64, tolerance: f64) {
    assert!((a - b).abs() <= tolerance, "{a} != {b}");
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
fn crossing_projection_is_consistent_and_work_conjugate() {
    for variant in [false, true] {
        let fluid = mesh(false, variant);
        let solid = mesh(true, variant);
        let ff = patch(&fluid);
        let sf = patch(&solid);
        let mortar = CoplanarMortar::build(
            &fluid,
            &solid,
            &ff,
            &sf,
            overlap_options(),
            MortarOptions::default(),
            || false,
        )
        .unwrap();
        close(mortar.overlap().overlap_area_m2, 1., 1e-12);
        let affine = |p: Point3<f64>| [1. + 2. * p.x - p.y, -3. + p.x + 4. * p.y, p.x - 2. * p.y];
        let solid_affine: Vec<_> = solid.vertices_m().iter().copied().map(affine).collect();
        let projected = mortar.interpolate(&solid_affine, || false).unwrap();
        assert!(projected.diagnostics.maximum_relative_true_residual <= 1e-12);
        for (&node, actual) in mortar.fluid_vertices().iter().zip(&projected.values) {
            for (got, expected) in actual.iter().zip(affine(fluid.vertices_m()[node])) {
                close(*got, expected, 1e-11);
            }
        }

        // A kink across the solid diagonal is not representable on the fluid
        // triangulation. Check the consistent projection's weak residual.
        let solid_values: Vec<_> = solid
            .vertices_m()
            .iter()
            .map(|p| [p.x * p.y, p.x, -p.y])
            .collect();
        let projected = mortar.interpolate(&solid_values, || false).unwrap();
        let overlap = build(&fluid, &solid, &ff, &sf, overlap_options(), || false).unwrap();
        let solid_samples = overlap.transfer.interpolate(&solid_values).unwrap();
        let mut weak = vec![[0.; 3]; mortar.fluid_vertices().len()];
        for (sample, expected) in overlap.transfer.samples().iter().zip(solid_samples) {
            let ids = fluid.boundary_faces()[sample.face].vertices();
            let local: Vec<_> = ids
                .iter()
                .map(|v| {
                    mortar
                        .fluid_vertices()
                        .binary_search(&(*v as usize))
                        .unwrap()
                })
                .collect();
            let mut got = [0.; 3];
            for (&node, weight) in local.iter().zip(sample.barycentric) {
                for (value, component) in got.iter_mut().zip(projected.values[node]) {
                    *value += weight * component;
                }
            }
            for (&node, weight) in local.iter().zip(sample.barycentric) {
                for axis in 0..3 {
                    weak[node][axis] +=
                        sample.area_weight_m2 * weight * (got[axis] - expected[axis]);
                }
            }
        }
        assert!(weak.iter().flatten().all(|x| x.abs() < 1e-12));
        let forces: Vec<_> = mortar
            .fluid_vertices()
            .iter()
            .enumerate()
            .map(|(i, _)| [0.3 + i as f64, -0.4 * i as f64, 1.2 - 0.2 * i as f64])
            .collect();
        let mapped = mortar.distribute_forces(&forces, || false).unwrap();
        assert!(mapped.diagnostics.maximum_relative_true_residual <= 1e-12);
        let fluid_work: f64 = projected
            .values
            .iter()
            .zip(&forces)
            .map(|(&u, &f)| dot(u, f))
            .sum();
        let solid_work: f64 = solid_values
            .iter()
            .zip(&mapped.values)
            .map(|(&u, &f)| dot(u, f))
            .sum();
        close(fluid_work, solid_work, 1e-10);
        for axis in 0..3 {
            close(
                forces.iter().map(|f| f[axis]).sum(),
                mapped.values.iter().map(|f| f[axis]).sum(),
                1e-10,
            );
            let fluid_moment: f64 = mortar
                .fluid_vertices()
                .iter()
                .zip(&forces)
                .map(|(&i, &f)| {
                    let p = fluid.vertices_m()[i];
                    cross([p.x, p.y, p.z], f)[axis]
                })
                .sum();
            let solid_moment: f64 = solid
                .vertices_m()
                .iter()
                .zip(&mapped.values)
                .map(|(p, &f)| cross([p.x, p.y, p.z], f)[axis])
                .sum();
            close(fluid_moment, solid_moment, 1e-10);
        }
    }
}

#[test]
fn crossing_kink_has_the_exact_consistent_projection() {
    let fluid = mesh(false, false);
    let solid = mesh(true, false);
    let mortar = CoplanarMortar::build(
        &fluid,
        &solid,
        &patch(&fluid),
        &patch(&solid),
        overlap_options(),
        MortarOptions::default(),
        || false,
    )
    .unwrap();
    // On the solid triangulation this is the P1 hat at (1,1). Exact
    // integration over the four quarter-square overlap triangles gives the
    // fluid nodal values (-1/4, 0, 3/4, 0). The negative coefficient is a
    // genuine consistent-L2 overshoot, not a positivity-preserving scheme.
    let values: Vec<_> = solid
        .vertices_m()
        .iter()
        .map(|p| {
            [
                if p.x == 1. && p.y == 1. && p.z == 0. {
                    1.
                } else {
                    0.
                },
                0.,
                0.,
            ]
        })
        .collect();
    let projected = mortar.interpolate(&values, || false).unwrap();
    for (&node, value) in mortar.fluid_vertices().iter().zip(projected.values) {
        let p = fluid.vertices_m()[node];
        let expected = if p.x == 0. && p.y == 0. {
            -0.25
        } else if p.x == 1. && p.y == 1. {
            0.75
        } else {
            0.
        };
        close(value[0], expected, 1e-12);
    }
    let origin = mortar.fluid_vertices().binary_search(&0).unwrap();
    let mut force = vec![[0.; 3]; mortar.fluid_vertices().len()];
    force[origin][0] = 1.;
    let transferred = mortar.distribute_forces(&force, || false).unwrap();
    for (value, expected) in transferred.values.iter().zip([0.75, 0.25, -0.25, 0.25, 0.]) {
        close(value[0], expected, 1e-12);
    }
}

#[test]
fn nonnested_three_by_two_patch_preserves_projection_and_work() {
    let fluid = grid(3, 0., 1.);
    let solid = grid(2, -1., 1.);
    let ff = patch(&fluid);
    let sf = patch(&solid);
    assert_eq!((ff.len(), sf.len()), (18, 8));
    let options = OverlapOptions {
        maximum_pair_checks: 1000,
        ..overlap_options()
    };
    let mortar = CoplanarMortar::build(
        &fluid,
        &solid,
        &ff,
        &sf,
        options,
        MortarOptions::default(),
        || false,
    )
    .unwrap();
    let values: Vec<_> = solid
        .vertices_m()
        .iter()
        .map(|p| [p.x * p.y, p.x * p.x, p.y * p.y])
        .collect();
    let projected = mortar.interpolate(&values, || false).unwrap();
    let overlap = build(&fluid, &solid, &ff, &sf, options, || false).unwrap();
    let solid_samples = overlap.transfer.interpolate(&values).unwrap();
    let mut weak = vec![[0.; 3]; mortar.fluid_vertices().len()];
    for (sample, target) in overlap.transfer.samples().iter().zip(solid_samples) {
        let face = fluid.boundary_faces()[sample.face];
        let nodes = face.vertices().map(|v| {
            mortar
                .fluid_vertices()
                .binary_search(&(v as usize))
                .unwrap()
        });
        let mut value = [0.; 3];
        for (node, w) in nodes.into_iter().zip(sample.barycentric) {
            for (out, component) in value.iter_mut().zip(projected.values[node]) {
                *out += w * component;
            }
        }
        for (node, w) in nodes.into_iter().zip(sample.barycentric) {
            for k in 0..3 {
                weak[node][k] += sample.area_weight_m2 * w * (value[k] - target[k]);
            }
        }
    }
    assert!(weak.iter().flatten().all(|x| x.abs() < 1e-12));
    let forces: Vec<_> = mortar
        .fluid_vertices()
        .iter()
        .enumerate()
        .map(|(i, _)| [0.1 * i as f64, 0.3, 1. - 0.02 * i as f64])
        .collect();
    let mapped = mortar.distribute_forces(&forces, || false).unwrap();
    let fluid_work: f64 = projected
        .values
        .iter()
        .zip(&forces)
        .map(|(&u, &f)| dot(u, f))
        .sum();
    let solid_work: f64 = values
        .iter()
        .zip(&mapped.values)
        .map(|(&u, &f)| dot(u, f))
        .sum();
    close(fluid_work, solid_work, 1e-9);
}

#[cfg(feature = "p2-surface-traction")]
#[test]
fn p2_reaction_condensation_preserves_crossing_interface_work() {
    use hemo_solver_3d::tetra_p2::{Model, Options};
    let fluid = grid(3, 0., 1.);
    let solid = grid(2, -1., 1.);
    let ff = patch(&fluid);
    let sf = patch(&solid);
    let options = OverlapOptions {
        maximum_pair_checks: 1000,
        ..overlap_options()
    };
    let mortar = CoplanarMortar::build(
        &fluid,
        &solid,
        &ff,
        &sf,
        options,
        MortarOptions::default(),
        || false,
    )
    .unwrap();
    mortar
        .measure_configuration(&fluid, &solid, || false)
        .unwrap()
        .admit(1e-12, 0.999)
        .unwrap();
    let model = Model::new(&fluid, 0, Options::default(), || false).unwrap();
    let residual: Vec<_> = model
        .nodes_m()
        .iter()
        .enumerate()
        .map(|(i, _)| [0.001 * i as f64, 0.3 - 0.002 * i as f64, -0.1])
        .collect();
    let reactions = mortar
        .condense_p2_reactions(&model, &residual, || false)
        .unwrap();
    let solid_velocity: Vec<_> = solid
        .vertices_m()
        .iter()
        .map(|p| [p.x * p.y, p.x - p.y, 0.3 * p.y])
        .collect();
    let projected = mortar.interpolate(&solid_velocity, || false).unwrap();
    let mut p2_velocity = vec![[0.; 3]; model.nodes_m().len()];
    for (&node, &value) in mortar.fluid_vertices().iter().zip(&projected.values) {
        p2_velocity[node] = value;
    }
    for face in &ff {
        let nodes = model.boundary_face_velocity_nodes(*face).unwrap();
        for (edge, (a, b)) in nodes[3..].iter().zip([(0, 1), (0, 2), (1, 2)]) {
            p2_velocity[*edge] = std::array::from_fn(|k| {
                0.5 * (p2_velocity[nodes[a]][k] + p2_velocity[nodes[b]][k])
            });
        }
    }
    let structural_forces = mortar
        .distribute_forces(&reactions.vertex_forces_n, || false)
        .unwrap();
    let fluid_work: f64 = reactions
        .nodes
        .iter()
        .zip(&reactions.fluid_on_structure_n)
        .map(|(&node, &force)| dot(p2_velocity[node], force))
        .sum();
    let solid_work: f64 = solid_velocity
        .iter()
        .zip(&structural_forces.values)
        .map(|(&velocity, &force)| dot(velocity, force))
        .sum();
    close(fluid_work, solid_work, 1e-9);
    for k in 0..3 {
        close(
            reactions.fluid_on_structure_n.iter().map(|f| f[k]).sum(),
            structural_forces.values.iter().map(|f| f[k]).sum(),
            1e-9,
        );
    }
    assert!(matches!(
        mortar.condense_p2_reactions(&model, &[], || false),
        Err(Error::InvalidInput("mortar P2 residual"))
    ));
    assert!(matches!(
        mortar.condense_p2_reactions(&model, &residual, || true),
        Err(Error::Cancelled)
    ));
    let mut nonfinite = residual.clone();
    nonfinite[0][0] = f64::NAN;
    assert!(matches!(
        mortar.condense_p2_reactions(&model, &nonfinite, || false),
        Err(Error::InvalidInput("mortar P2 residual"))
    ));
    let limited = CoplanarMortar::build(
        &fluid,
        &solid,
        &ff,
        &sf,
        options,
        MortarOptions {
            maximum_work: 1,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    assert!(matches!(
        limited.condense_p2_reactions(&model, &residual, || false),
        Err(Error::ResourceLimit("mortar work"))
    ));
    let traction_model = Model::new(&fluid, 0, Options::default(), || false)
        .unwrap()
        .with_traction_faces(&ff, || false)
        .unwrap();
    assert!(matches!(
        mortar.condense_p2_reactions(&traction_model, &residual, || false),
        Err(Error::InvalidInput("unconstrained mortar P2 node"))
    ));
}

#[test]
fn projection_is_independent_of_plane_orientation_and_scale() {
    let transform = |mesh: &TetrahedralMesh| {
        TetrahedralMesh::new(
            mesh.vertices_m()
                .iter()
                .map(|p| Point3::new(0.2 + 0.001 * p.z, -0.1 + 0.001 * p.x, 0.3 + 0.001 * p.y))
                .collect(),
            mesh.cells().to_vec(),
            Default::default(),
            || false,
        )
        .unwrap()
    };
    let fluid = transform(&mesh(false, false));
    let solid = transform(&mesh(true, false));
    let patch = |mesh: &TetrahedralMesh| {
        mesh.boundary_faces()
            .iter()
            .enumerate()
            .filter(|(_, face)| face.vertices().iter().all(|id| *id < 4))
            .map(|(i, _)| i)
            .collect::<Vec<_>>()
    };
    let mortar = CoplanarMortar::build(
        &fluid,
        &solid,
        &patch(&fluid),
        &patch(&solid),
        overlap_options(),
        MortarOptions::default(),
        || false,
    )
    .unwrap();
    let value = |p: Point3<f64>| [1. + 2. * p.x - p.z, p.y + 3. * p.z, p.x - p.y];
    let solid_values: Vec<_> = solid.vertices_m().iter().copied().map(value).collect();
    let projected = mortar.interpolate(&solid_values, || false).unwrap();
    for (&node, result) in mortar.fluid_vertices().iter().zip(projected.values) {
        for (actual, expected) in result.into_iter().zip(value(fluid.vertices_m()[node])) {
            close(actual, expected, 1e-11);
        }
    }
}

#[test]
fn current_geometry_bounds_gap_and_checks_normals() {
    let fluid = mesh(false, false);
    let solid = mesh(true, false);
    let mortar = CoplanarMortar::build(
        &fluid,
        &solid,
        &patch(&fluid),
        &patch(&solid),
        overlap_options(),
        MortarOptions::default(),
        || false,
    )
    .unwrap();
    let moved = |mesh: &TetrahedralMesh, transform: &dyn Fn(usize, Point3<f64>) -> Point3<f64>| {
        TetrahedralMesh::new(
            mesh.vertices_m()
                .iter()
                .copied()
                .enumerate()
                .map(|(i, p)| transform(i, p))
                .collect(),
            mesh.cells().to_vec(),
            Default::default(),
            || false,
        )
        .unwrap()
    };
    let translate = |_: usize, p: Point3<f64>| Point3::new(p.x + 0.3, p.y - 0.2, p.z + 0.4);
    let shifted_fluid = moved(&fluid, &translate);
    let shifted_solid = moved(&solid, &translate);
    let equal = mortar
        .measure_configuration(&shifted_fluid, &shifted_solid, || false)
        .unwrap();
    assert!(equal.maximum_gap_m < 1e-12);
    equal.admit(1e-12, 0.999).unwrap();
    let affine = |_: usize, p: Point3<f64>| {
        Point3::new(
            1.1 * p.x + 0.1 * p.y,
            0.9 * p.y,
            p.z + 0.04 * p.x - 0.02 * p.y,
        )
    };
    let affine_fluid = moved(&fluid, &affine);
    let affine_solid = moved(&solid, &affine);
    let affine_geometry = mortar
        .measure_configuration(&affine_fluid, &affine_solid, || false)
        .unwrap();
    affine_geometry.admit(1e-12, 0.999).unwrap();

    let bent = moved(&solid, &|i, p| {
        Point3::new(p.x, p.y, p.z + if i == 2 { 0.1 } else { 0. })
    });
    let measured = mortar
        .measure_configuration(&fluid, &bent, || false)
        .unwrap();
    // The extremum occurs at an overlap vertex, not at a quadrature sample.
    close(measured.maximum_gap_m, 0.1, 1e-12);
    assert!(measured.minimum_opposition_cos < 0.999);
    assert!(matches!(
        measured.admit(0.01, 0.9),
        Err(Error::InvalidInput("mortar current gap"))
    ));
    assert!(matches!(
        measured.admit(0.11, 0.999),
        Err(Error::InvalidInput("mortar current normals"))
    ));
    measured.admit(0.11, 0.99).unwrap();
    let far = |_: usize, p: Point3<f64>| Point3::new(p.x + 1e5, p.y - 1e5, p.z + 1e5);
    let far_fluid = moved(&fluid, &far);
    let far_bent = moved(&bent, &far);
    let far_gap = mortar
        .measure_configuration(&far_fluid, &far_bent, || false)
        .unwrap();
    close(far_gap.maximum_gap_m, 0.1, 1e-9);
    assert!(matches!(
        mortar.measure_configuration(&fluid, &mesh(true, true), || false),
        Err(Error::InvalidInput("mortar topology changed"))
    ));
    assert!(matches!(
        mortar.measure_configuration(&fluid, &solid, || true),
        Err(Error::Cancelled)
    ));
    let invalid = MortarGeometryDiagnostics {
        maximum_gap_m: f64::NAN,
        minimum_opposition_cos: 1.,
        work: 0,
    };
    assert!(matches!(
        invalid.admit(1., 0.9),
        Err(Error::Numerical("mortar geometry measurements"))
    ));
}

#[test]
fn projected_crossing_motion_exposes_the_unresolved_geometric_gap() {
    let fluid = mesh(false, false);
    let solid = mesh(true, false);
    let mortar = CoplanarMortar::build(
        &fluid,
        &solid,
        &patch(&fluid),
        &patch(&solid),
        overlap_options(),
        MortarOptions::default(),
        || false,
    )
    .unwrap();
    let mut solid_motion = vec![[0.; 3]; solid.vertices_m().len()];
    solid_motion[2][2] = 0.1;
    let projected = mortar.interpolate(&solid_motion, || false).unwrap();
    let mut fluid_motion = vec![[0.; 3]; fluid.vertices_m().len()];
    for (&node, &motion) in mortar.fluid_vertices().iter().zip(&projected.values) {
        fluid_motion[node] = motion;
    }
    let displaced = |mesh: &TetrahedralMesh, motion: &[[f64; 3]]| {
        TetrahedralMesh::new(
            mesh.vertices_m()
                .iter()
                .zip(motion)
                .map(|(p, u)| Point3::new(p.x + u[0], p.y + u[1], p.z + u[2]))
                .collect(),
            mesh.cells().to_vec(),
            Default::default(),
            || false,
        )
        .unwrap()
    };
    let fluid_current = displaced(&fluid, &fluid_motion);
    let solid_current = displaced(&solid, &solid_motion);
    let measured = mortar
        .measure_configuration(&fluid_current, &solid_current, || false)
        .unwrap();
    // On the crossed diagonals, the projected corner displacement is 0.075,
    // while the structural value is 0.1; the largest gap is 0.025.
    close(measured.maximum_gap_m, 0.025, 1e-12);
    assert!(measured.admit(0.024, 0.9).is_err());
    measured.admit(0.026, 0.9).unwrap();
}

#[test]
fn limits_cancellation_and_invalid_inputs_are_errors() {
    use std::cell::Cell;
    let fluid = mesh(false, false);
    let solid = mesh(true, false);
    let ff = patch(&fluid);
    let sf = patch(&solid);
    assert!(matches!(
        CoplanarMortar::build(
            &fluid,
            &solid,
            &ff,
            &sf,
            overlap_options(),
            MortarOptions::default(),
            || true
        ),
        Err(Error::Cancelled)
    ));
    assert!(
        CoplanarMortar::build(
            &fluid,
            &solid,
            &ff,
            &sf[..1],
            overlap_options(),
            MortarOptions::default(),
            || false
        )
        .is_err()
    );
    let invalid = MortarOptions {
        relative_residual_tolerance: 0.,
        ..Default::default()
    };
    assert!(matches!(
        CoplanarMortar::build(&fluid, &solid, &ff, &sf, overlap_options(), invalid, || {
            false
        }),
        Err(Error::InvalidInput(_))
    ));
    let limited = CoplanarMortar::build(
        &fluid,
        &solid,
        &ff,
        &sf,
        overlap_options(),
        MortarOptions {
            maximum_work: 1,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    assert!(matches!(
        limited.measure_configuration(&fluid, &solid, || false),
        Err(Error::ResourceLimit("mortar work"))
    ));
    assert!(matches!(
        limited.interpolate(&vec![[1.; 3]; solid.vertices_m().len()], || false),
        Err(Error::ResourceLimit("mortar work"))
    ));
    let mortar = CoplanarMortar::build(
        &fluid,
        &solid,
        &ff,
        &sf,
        overlap_options(),
        MortarOptions::default(),
        || false,
    )
    .unwrap();
    assert!(matches!(
        mortar.interpolate(&[], || false),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        mortar.interpolate(&vec![[0.; 3]; solid.vertices_m().len()], || true),
        Err(Error::Cancelled)
    ));
    let calls = Cell::new(0usize);
    assert!(matches!(
        mortar.interpolate(&vec![[1.; 3]; solid.vertices_m().len()], || {
            calls.set(calls.get() + 1);
            calls.get() >= 3
        }),
        Err(Error::Cancelled)
    ));
    assert!(matches!(
        mortar.distribute_forces(&[], || false),
        Err(Error::InvalidInput(_))
    ));
    let mut values = vec![[0.; 3]; solid.vertices_m().len()];
    values[0][0] = f64::NAN;
    assert!(matches!(
        mortar.interpolate(&values, || false),
        Err(Error::InvalidInput(_))
    ));
    let short = CoplanarMortar::build(
        &fluid,
        &solid,
        &ff,
        &sf,
        overlap_options(),
        MortarOptions {
            maximum_iterations: 1,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    let forces: Vec<_> = short
        .fluid_vertices()
        .iter()
        .enumerate()
        .map(|(i, _)| [i as f64 + 1., 0., 0.])
        .collect();
    assert!(matches!(
        short.distribute_forces(&forces, || false),
        Err(Error::Numerical("mortar iteration limit"))
    ));
}
