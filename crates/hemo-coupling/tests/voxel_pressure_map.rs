#![cfg(feature = "voxel-geometry")]
use hemo_coupling::voxel_pressure_map::{
    ClassifiedLinks, MappingOptions, Rejection, map_pressure_nodes as map_nodes,
};
use hemo_geom::{
    Point3,
    volume::TetrahedralMesh,
    voxel_links::{self, FaceLabel},
    voxel_map::{Grid, Options, VoxelMap},
    voxel_port_graph,
};
use hemo_solver_3d::{
    Config,
    voxel::sparse::{
        SparseState,
        pressure::{Acceptance, PortPressure, PressureState},
    },
};

#[allow(clippy::too_many_arguments)]
fn map_pressure_nodes(
    config: Config,
    mask: &[u8],
    boundary: &[voxel_links::BoundaryLink],
    fluid: &[voxel_links::FluidLink],
    face_labels: &[FaceLabel],
    port_ids: &[u32],
    minimum_nodes_per_port: usize,
    limits: voxel_port_graph::Limits,
    cancelled: impl Fn() -> bool,
) -> hemo_core::Result<hemo_coupling::voxel_pressure_map::Mapping> {
    map_nodes(
        config,
        mask,
        ClassifiedLinks {
            boundary,
            fluid,
            face_labels,
        },
        MappingOptions {
            port_ids,
            minimum_nodes_per_port,
            limits,
        },
        cancelled,
    )
}
fn cube() -> TetrahedralMesh {
    let idx = |p: [usize; 3]| (p[2] * 4 + p[1] * 2 + p[0]) as u32;
    let mut points = Vec::new();
    for z in 0..=1 {
        for y in 0..=1 {
            for x in 0..=1 {
                points.push(Point3::new(x as f64, y as f64, z as f64));
            }
        }
    }
    let mut cells = Vec::new();
    for order in [
        [0, 1, 2],
        [0, 2, 1],
        [1, 0, 2],
        [1, 2, 0],
        [2, 0, 1],
        [2, 1, 0],
    ] {
        let mut p = [0; 3];
        let a = idx(p);
        p[order[0]] += 1;
        let b = idx(p);
        p[order[1]] += 1;
        let c = idx(p);
        p[order[2]] += 1;
        cells.push([a, b, c, idx(p)]);
    }
    TetrahedralMesh::new(points, cells, Default::default(), || false).unwrap()
}
fn grid() -> Grid {
    Grid {
        origin_m: [-0.5; 3],
        spacing_m: 0.25,
        dimensions: [8; 3],
    }
}
fn config() -> Config {
    Config {
        dimensions: [8; 3],
        spacing_m: 0.25,
        timestep_s: 0.02,
        density_kg_m3: 1000.,
        dynamic_viscosity_pa_s: 1.,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    }
}
fn labels(mesh: &TetrahedralMesh) -> Vec<FaceLabel> {
    mesh.boundary_faces()
        .iter()
        .map(|f| {
            let p = f.vertices().map(|i| mesh.vertices_m()[i as usize]);
            if p.iter().all(|v| v.x == 0.) {
                FaceLabel::Port(2)
            } else if p.iter().all(|v| v.x == 1.) {
                FaceLabel::Port(3)
            } else {
                FaceLabel::Wall
            }
        })
        .collect()
}
fn fixture(minimum: usize) -> hemo_coupling::voxel_pressure_map::Mapping {
    let mesh = cube();
    let map = VoxelMap::build(&mesh, grid(), Options::default(), || false).unwrap();
    let faces = labels(&mesh);
    let b = voxel_links::trace_links(&map, &faces, Default::default(), || false).unwrap();
    let f = voxel_links::trace_fluid_links(&map, Default::default(), || false).unwrap();
    map_pressure_nodes(
        config(),
        map.mask(),
        &b.links,
        &f.links,
        &faces,
        &[2, 3],
        minimum,
        voxel_port_graph::Limits::default(),
        || false,
    )
    .unwrap()
}
#[test]
fn classified_fluid_hit_becomes_a_reciprocal_barrier() {
    let mesh = cube();
    let map = VoxelMap::build(&mesh, grid(), Options::default(), || false).unwrap();
    let faces = labels(&mesh);
    let boundary = voxel_links::trace_links(&map, &faces, Default::default(), || false).unwrap();
    let mut fluid = voxel_links::trace_fluid_links(&map, Default::default(), || false).unwrap();
    // A synthetic classification control, not an asserted geometric intersection.
    let link = &mut fluid.links[0];
    link.classification = voxel_links::FluidLinkClassification::BoundaryHit;
    let origin = link.voxel_index;
    let d = link.direction;
    let neighbor =
        (origin as isize + d[0] as isize + 8 * d[1] as isize + 64 * d[2] as isize) as usize;
    let q = hemo_solver_3d::DIRECTIONS
        .iter()
        .position(|v| *v == d.map(i32::from))
        .unwrap();
    let result = map_pressure_nodes(
        config(),
        map.mask(),
        &boundary.links,
        &fluid.links,
        &faces,
        &[2, 3],
        16,
        Default::default(),
        || false,
    )
    .unwrap();
    assert_eq!(result.original_blocked_pairs, 1);
    assert_eq!(result.blocked_links[origin], 1 << q);
    assert_eq!(
        result.blocked_links[neighbor],
        1 << hemo_solver_3d::OPPOSITE[q]
    );
    assert_eq!(result.blocked_links.iter().filter(|v| **v != 0).count(), 2);
}
fn accept() -> Acceptance {
    Acceptance {
        maximum_mach: 0.15,
        maximum_relative_mass_balance_residual: 1e-8,
    }
}
#[test]
fn cube_mapping_has_exact_interior_port_nodes_and_preserves_walls() {
    let x = fixture(16);
    let mut got = x
        .nodes
        .iter()
        .map(|v| (v.dense_index, v.adjacent_interior_dense_index, v.port_id))
        .collect::<Vec<_>>();
    got.sort();
    let at = |x, y, z| ((z * 8 + y) * 8 + x) as u32;
    let mut expected = Vec::new();
    for z in 2..=5 {
        for y in 2..=5 {
            expected.push((at(1, y, z), at(2, y, z), 2));
            expected.push((at(6, y, z), at(5, y, z), 3));
        }
    }
    expected.sort();
    assert_eq!(got, expected);
    assert!(x.pressure_domain.is_some());
    assert_eq!(x.original_blocked_pairs, 0);
    assert!(x.blocked_links.iter().all(|&v| v == 0));
    assert_eq!(
        x.ports.iter().map(|p| p.admitted_nodes).collect::<Vec<_>>(),
        vec![16, 16]
    );
    assert!(fixture(17).pressure_domain.is_none());
    let domain = x.pressure_domain.unwrap();
    let state = PressureState::new(
        domain.clone(),
        SparseState::at_rest(domain.base().clone()).unwrap(),
    )
    .unwrap();
    let row = vec![
        PortPressure {
            port_id: 2,
            gauge_pa: 100.,
        },
        PortPressure {
            port_id: 3,
            gauge_pa: -100.,
        },
    ];
    let trial = state.trial_cpu(&vec![row; 8], || false).unwrap();
    let exchange = &trial.diagnostics().exchanges[1];
    assert!(exchange.ports[0].outward_mass_kg < 0.);
    assert!(exchange.ports[1].outward_mass_kg > 0.);
    assert!(
        trial.diagnostics().mass_balance_residual_kg.abs()
            / trial.diagnostics().initial_interior_mass_kg
            < 1e-8
    );
    trial.commit(accept()).unwrap();
    assert_eq!(state.sparse().steps(), 0);
}
#[test]
fn rejects_incomplete_duplicate_and_mismatched_face_records() {
    let mesh = cube();
    let map = VoxelMap::build(&mesh, grid(), Options::default(), || false).unwrap();
    let face = labels(&mesh);
    let b = voxel_links::trace_links(&map, &face, Default::default(), || false).unwrap();
    let f = voxel_links::trace_fluid_links(&map, Default::default(), || false).unwrap();
    let original = map.mask().to_vec();
    assert!(
        map_pressure_nodes(
            config(),
            map.mask(),
            &b.links[..b.links.len() - 1],
            &f.links,
            &face,
            &[2, 3],
            1,
            Default::default(),
            || false
        )
        .is_err()
    );
    let mut duplicate = b.links.clone();
    duplicate.push(b.links[0]);
    assert!(
        map_pressure_nodes(
            config(),
            map.mask(),
            &duplicate,
            &f.links,
            &face,
            &[2, 3],
            1,
            Default::default(),
            || false
        )
        .is_err()
    );
    let at = |x: usize, y: usize, z: usize| (z * 8 + y) * 8 + x;
    let mut mixed = b.links.clone();
    let link = mixed
        .iter_mut()
        .find(|l| l.voxel_index == at(2, 2, 3) && l.direction == [-1, 1, 0])
        .unwrap();
    link.classification = voxel_links::Classification::Label(FaceLabel::Wall);
    link.face = Some(face.iter().position(|&f| f == FaceLabel::Wall).unwrap());
    let candidate = map_pressure_nodes(
        config(),
        map.mask(),
        &mixed,
        &f.links,
        &face,
        &[2, 3],
        16,
        Default::default(),
        || false,
    )
    .unwrap();
    assert!(candidate.pressure_domain.is_none());
    assert!(
        candidate
            .candidates
            .iter()
            .any(|c| c.dense_index as usize == at(1, 3, 3)
                && c.reason == Some(Rejection::MixedOrUnresolved))
    );
    let mut wrong = face.clone();
    let first = b.links.iter().find_map(|l| l.face).unwrap();
    wrong[first] = FaceLabel::Unspecified;
    assert!(
        map_pressure_nodes(
            config(),
            map.mask(),
            &b.links,
            &f.links,
            &wrong,
            &[2, 3],
            1,
            Default::default(),
            || false
        )
        .is_err()
    );
    assert!(
        map_pressure_nodes(
            config(),
            map.mask(),
            &b.links,
            &f.links,
            &face,
            &[2, 3],
            0,
            Default::default(),
            || false
        )
        .is_err()
    );
    assert!(
        map_pressure_nodes(
            config(),
            map.mask(),
            &b.links,
            &f.links,
            &face,
            &[2, 3],
            1,
            Default::default(),
            || true
        )
        .is_err()
    );
    assert_eq!(map.mask(), original);
}
#[test]
#[cfg(feature = "pressure-channel-gpu")]
#[ignore = "requires actual hardware Vulkan"]
fn mapped_cube_cpu_vulkan_pressure_agree() {
    use hemo_solver_3d::voxel::{CollisionMode, sparse::pressure::gpu::PressureGpu};
    let x = fixture(16);
    let domain = x.pressure_domain.unwrap();
    let gpu = PressureGpu::new_vulkan().unwrap();
    for mode in [CollisionMode::Legacy, CollisionMode::RestMassCorrection] {
        let base = SparseState::at_rest(domain.base().clone())
            .unwrap()
            .with_collision_mode(mode);
        let state = PressureState::new(domain.clone(), base).unwrap();
        let row = vec![
            PortPressure {
                port_id: 2,
                gauge_pa: 100.,
            },
            PortPressure {
                port_id: 3,
                gauge_pa: -100.,
            },
        ];
        let schedule = vec![row; 8];
        let cpu = state.trial_cpu(&schedule, || false).unwrap();
        let (gpu_trial, timing) = gpu.trial(&state, &schedule, || false).unwrap();
        assert!(timing.allocated_buffer_bytes <= 128 * 1024 * 1024);
        assert!(
            gpu_trial.diagnostics().mass_balance_residual_kg.abs()
                / gpu_trial.diagnostics().initial_interior_mass_kg
                < 1e-8
        );
        let max = cpu
            .state()
            .sparse()
            .shifted_populations()
            .iter()
            .zip(gpu_trial.state().sparse().shifted_populations())
            .map(|(a, b)| (a - b).abs())
            .fold(0f32, f32::max);
        assert!(max <= 2e-7);
        let cfg = state.sparse().domain().config();
        let scale = (cfg.spacing_m / cfg.timestep_s).powi(2) / 3.;
        for (a, b) in cpu
            .state()
            .sparse()
            .fields()
            .unwrap()
            .iter()
            .zip(gpu_trial.state().sparse().fields().unwrap())
        {
            for (u, v) in a.velocity_m_s.iter().zip(b.velocity_m_s) {
                assert!((u - v).abs() <= 1e-4);
            }
            assert!((a.density_kg_m3 - b.density_kg_m3).abs() * scale <= 0.001);
        }
        for (a, b) in cpu
            .diagnostics()
            .exchanges
            .iter()
            .zip(&gpu_trial.diagnostics().exchanges)
        {
            for (u, v) in a.ports.iter().zip(&b.ports) {
                let error = (u.outward_mass_kg - v.outward_mass_kg).abs();
                println!(
                    "port {} cpu {:.17e} gpu {:.17e} absolute_error {:.17e}",
                    u.port_id, u.outward_mass_kg, v.outward_mass_kg, error
                );
                assert!(error <= 1e-11)
            }
            assert!((a.collision_mass_change_kg - b.collision_mass_change_kg).abs() <= 1e-11);
        }
        cpu.commit(accept()).unwrap();
        gpu_trial.commit(accept()).unwrap();
    }
}
