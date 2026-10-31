#![cfg(feature = "p2-surface-traction")]

use hemo_core::Error;
use hemo_coupling::surface_motion::{FaceMapping, SurfaceMotion};
use hemo_geom::{Point3, volume::TetrahedralMesh};
use hemo_solver_3d::tetra_p2::{Model, Options};

fn mesh(points: &[[f64; 3]], cells: Vec<[u32; 4]>) -> TetrahedralMesh {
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
fn fixture() -> (TetrahedralMesh, TetrahedralMesh, Vec<FaceMapping>) {
    let fluid = mesh(
        &[
            [0., 0., 0.],
            [1., 0., 0.],
            [0., 1., 0.],
            [0., 0., 1.],
            [0.5, 0., 0.],
        ],
        vec![[0, 4, 2, 3], [4, 1, 2, 3]],
    );
    let solid = mesh(
        &[[0., 0., 0.], [1., 0., 0.], [0., 1., 0.], [0., 0., -1.]],
        vec![[0, 1, 2, 3]],
    );
    let sf = solid
        .boundary_faces()
        .iter()
        .position(|f| {
            f.vertices()
                .iter()
                .all(|&v| solid.vertices_m()[v as usize].z == 0.)
        })
        .unwrap();
    let sv = solid.boundary_faces()[sf].vertices();
    let mut maps = Vec::new();
    for (fi, face) in fluid.boundary_faces().iter().enumerate() {
        if face
            .vertices()
            .iter()
            .all(|&v| fluid.vertices_m()[v as usize].z == 0.)
        {
            let weights = face.vertices().map(|v| {
                let p = fluid.vertices_m()[v as usize];
                sv.map(|s| match s {
                    0 => 1. - p.x - p.y,
                    1 => p.x,
                    2 => p.y,
                    _ => unreachable!(),
                })
            });
            maps.push(FaceMapping {
                fluid_face: fi,
                structural_face: sf,
                structural_weights_at_fluid_vertices: weights,
            });
        }
    }
    assert_eq!(maps.len(), 2);
    (fluid, solid, maps)
}

fn close(a: f64, b: f64) {
    assert!((a - b).abs() < 1e-11, "{a} != {b}");
}
fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

#[test]
fn refined_fluid_interface_uses_one_work_conjugate_operator() {
    let (fluid, solid, faces) = fixture();
    let map = SurfaceMotion::new(&fluid, &solid, &faces, 1e-12, 0.999, || false).unwrap();
    assert_eq!(map.fluid_vertices(), &[0, 1, 2, 4]);
    let solid_velocity = [
        [0.4, -0.2, 0.1],
        [0.7, 0.3, -0.4],
        [-0.1, 0.8, 0.2],
        [0., 0., 0.],
    ];
    let mapped = map.interpolate(&solid_velocity).unwrap();
    for k in 0..3 {
        close(
            mapped[3][k],
            (solid_velocity[0][k] + solid_velocity[1][k]) / 2.,
        );
    }

    let model = Model::new(
        &fluid,
        0,
        Options {
            dynamic_viscosity_pa_s: 2.,
            ..Default::default()
        },
        || false,
    )
    .unwrap();
    let velocities: Vec<_> = model
        .nodes_m()
        .iter()
        .map(|p| [p.x * p.z, p.y * p.z, 0.])
        .collect();
    let state = model.initialize(&velocities, 0.).unwrap();
    let transfer = map.traction_transfer(&fluid, &solid, || false).unwrap();
    let force = transfer.forces_p2(&state, || false).unwrap();
    // Independently project each quadrature force to fluid P1 vertices, then
    // use the nodal transpose. It must match the direct structural transfer.
    let mut vertex_forces = vec![[0.; 3]; map.fluid_vertices().len()];
    for (sample, f) in transfer.samples().iter().zip(&force.sample_force_n) {
        for (vertex, weight) in fluid.boundary_faces()[sample.face]
            .vertices()
            .iter()
            .zip(sample.barycentric)
        {
            let i = map
                .fluid_vertices()
                .iter()
                .position(|v| *v == *vertex as usize)
                .unwrap();
            for (k, &component) in f.iter().enumerate() {
                vertex_forces[i][k] += weight * component;
            }
        }
    }
    let projected = map.distribute_vertex_forces(&vertex_forces).unwrap();
    for (a, b) in projected.iter().zip(&force.structural_force_n) {
        for k in 0..3 {
            close(a[k], b[k]);
        }
    }
    let solid_power: f64 = projected
        .iter()
        .zip(solid_velocity)
        .map(|(&f, v)| dot(f, v))
        .sum();
    let fluid_power: f64 = vertex_forces
        .iter()
        .zip(mapped)
        .map(|(&f, v)| dot(f, v))
        .sum();
    close(solid_power, fluid_power);
    for k in 0..3 {
        close(
            projected.iter().map(|f| f[k]).sum(),
            force.sample_force_n.iter().map(|f| f[k]).sum(),
        );
    }
}

#[test]
fn moving_configuration_is_rechecked_and_interface_increments_override_ports() {
    let (fluid, solid, faces) = fixture();
    let map = SurfaceMotion::new(&fluid, &solid, &faces, 1e-12, 0.999, || false).unwrap();
    let old = vec![[0.; 3]; 4];
    let displacement: Vec<_> = solid
        .vertices_m()
        .iter()
        .map(|p| [0.01 * p.x, 0.02 * p.y, 0.005 * p.x])
        .collect();
    let other = vec![[0.004, 0., 0.]; fluid.vertices_m().len()];
    let delta = map.boundary_increment(&old, &displacement, &other).unwrap();
    assert_eq!(delta[3], other[3]);
    for (i, p) in fluid
        .vertices_m()
        .iter()
        .enumerate()
        .filter(|(i, _)| *i != 3)
    {
        for (a, b) in delta[i].iter().zip([0.01 * p.x, 0.02 * p.y, 0.005 * p.x]) {
            close(*a, b);
        }
    }
    let move_mesh = |m: &TetrahedralMesh, d: &[[f64; 3]]| {
        let points: Vec<_> = m
            .vertices_m()
            .iter()
            .zip(d)
            .map(|(p, v)| [p.x + v[0], p.y + v[1], p.z + v[2]])
            .collect();
        mesh(&points, m.cells().to_vec())
    };
    let fluid_now = move_mesh(&fluid, &delta);
    let solid_now = move_mesh(&solid, &displacement);
    map.traction_transfer(&fluid_now, &solid_now, || false)
        .unwrap();
    let mut bad = delta.clone();
    bad[4][2] += 0.01;
    let fluid_bad = move_mesh(&fluid, &bad);
    assert!(
        map.traction_transfer(&fluid_bad, &solid_now, || false)
            .is_err()
    );
    assert!(matches!(
        map.traction_transfer(&fluid_now, &solid_now, || true),
        Err(Error::Cancelled)
    ));
    assert!(
        map.boundary_increment(&old, &displacement, &other[..4])
            .is_err()
    );
}

#[test]
fn inconsistent_or_unsupported_interface_mappings_are_rejected() {
    let (fluid, solid, mut faces) = fixture();
    let duplicate = [faces[0], faces[0]];
    assert!(SurfaceMotion::new(&fluid, &solid, &duplicate, 1e-12, 0.999, || false).is_err());
    // Make a shared vertex use a different structural interpolant. A generous
    // geometric tolerance must not hide the inconsistent operator.
    let first = fluid.boundary_faces()[faces[0].fluid_face].vertices();
    let second = fluid.boundary_faces()[faces[1].fluid_face].vertices();
    let shared = second.iter().position(|v| first.contains(v)).unwrap();
    faces[1].structural_weights_at_fluid_vertices[shared] = [1., 0., 0.];
    if faces[0]
        .structural_weights_at_fluid_vertices
        .contains(&[1., 0., 0.])
    {
        faces[1].structural_weights_at_fluid_vertices[shared] = [0., 1., 0.];
    }
    assert!(SurfaceMotion::new(&fluid, &solid, &faces, 10., 0.999, || false).is_err());
    assert!(matches!(
        SurfaceMotion::new(&fluid, &solid, &faces, 1e-12, 0.999, || true),
        Err(Error::Cancelled)
    ));
}

#[test]
fn p2_discrete_reaction_transfer_preserves_force_and_virtual_work() {
    let (fluid, solid, faces) = fixture();
    let map = SurfaceMotion::new(&fluid, &solid, &faces, 1e-12, 0.999, || false).unwrap();
    let model = Model::new(&fluid, 0, Options::default(), || false).unwrap();
    let velocity = vec![[0.; 3]; model.nodes_m().len()];
    let pressure = vec![0.; fluid.vertices_m().len()];
    let uninitialized = model.initialize(&velocity, 0.).unwrap();
    assert!(map.p2_reactions(&uninitialized, || false).is_err());
    let residual: Vec<_> = (0..model.nodes_m().len())
        .map(|i| [i as f64 + 0.3, -0.7 * i as f64, 0.1 * i as f64])
        .collect();
    let state = model
        .initialize_with_momentum_residual(&velocity, &pressure, &residual, 0.)
        .unwrap();
    let reaction = map.p2_reactions(&state, || false).unwrap();
    let mut expected_nodes = std::collections::BTreeSet::new();
    for face in &faces {
        expected_nodes.extend(model.boundary_face_velocity_nodes(face.fluid_face).unwrap());
    }
    assert_eq!(
        reaction.fluid_nodes,
        expected_nodes.into_iter().collect::<Vec<_>>()
    );
    for (node, force) in reaction
        .fluid_nodes
        .iter()
        .zip(&reaction.fluid_on_structure_n)
    {
        for (component, &residual) in force.iter().zip(&residual[*node]) {
            close(*component, -residual);
        }
    }
    let solid_displacement = [
        [0.4, -0.2, 0.1],
        [0.7, 0.3, -0.4],
        [-0.1, 0.8, 0.2],
        [0., 0., 0.],
    ];
    let mapped = map.interpolate(&solid_displacement).unwrap();
    let mut p2_motion = vec![[f64::NAN; 3]; model.nodes_m().len()];
    for (i, &v) in map.fluid_vertices().iter().enumerate() {
        p2_motion[v] = mapped[i];
    }
    for face in &faces {
        let nodes = model.boundary_face_velocity_nodes(face.fluid_face).unwrap();
        for (j, (a, b)) in [(0, 1), (0, 2), (1, 2)].into_iter().enumerate() {
            p2_motion[nodes[3 + j]] =
                std::array::from_fn(|k| (p2_motion[nodes[a]][k] + p2_motion[nodes[b]][k]) / 2.);
        }
    }
    let fluid_work: f64 = reaction
        .fluid_nodes
        .iter()
        .zip(&reaction.fluid_on_structure_n)
        .map(|(&i, &f)| dot(f, p2_motion[i]))
        .sum();
    let solid_work: f64 = reaction
        .structural_force_n
        .iter()
        .zip(solid_displacement)
        .map(|(&f, u)| dot(f, u))
        .sum();
    close(fluid_work, solid_work);
    for k in 0..3 {
        close(
            reaction.fluid_on_structure_n.iter().map(|f| f[k]).sum(),
            reaction.structural_force_n.iter().map(|f| f[k]).sum(),
        );
    }
    assert!(matches!(
        map.p2_reactions(&state, || true),
        Err(Error::Cancelled)
    ));
}
