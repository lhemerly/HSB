#![cfg(feature = "voxel-geometry")]
use hemo_core::Error;
use hemo_coupling::voxel_barriers::from_tetrahedral_map;
use hemo_geom::{
    Point3,
    volume::TetrahedralMesh,
    voxel_links,
    voxel_map::{Grid, Options, VoxelMap},
};
use hemo_solver_3d::{
    Config, Q, WEIGHTS,
    voxel::{
        Domain, VoxelState,
        observe::{Axis, Normal},
    },
};
fn mesh() -> TetrahedralMesh {
    let idx = |p: [usize; 3]| (p[2] * 4 + p[1] * 2 + p[0]) as u32;
    let mut p = Vec::new();
    for x0 in [0., 0.55] {
        for z in 0..=1 {
            for y in 0..=1 {
                for x in 0..=1 {
                    p.push(Point3::new(x0 + 0.45 * x as f64, y as f64, z as f64));
                }
            }
        }
    }
    let mut cells = Vec::new();
    for off in [0, 8] {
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
            let d = idx(p);
            cells.push([a + off, b + off, c + off, d + off]);
        }
    }
    TetrahedralMesh::new(p, cells, Default::default(), || false).unwrap()
}
fn grid() -> Grid {
    Grid {
        origin_m: [-0.25; 3],
        spacing_m: 0.25,
        dimensions: [6; 3],
    }
}
fn config() -> Config {
    Config {
        dimensions: [6; 3],
        spacing_m: 0.25,
        timestep_s: 0.02,
        density_kg_m3: 1000.,
        dynamic_viscosity_pa_s: 1.,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    }
}
fn states() -> (VoxelState, VoxelState, [usize; 4]) {
    let m = mesh();
    let map = VoxelMap::build(&m, grid(), Options::default(), || false).unwrap();
    let mapped = from_tetrahedral_map(&map, config(), Default::default(), || false).unwrap();
    let vanilla = Domain::new(config(), map.mask().to_vec()).unwrap();
    let density: Vec<_> = (0..216)
        .map(|i| if i % 6 <= 2 { 1.02 } else { 0.98 })
        .collect();
    let velocity = vec![[0.; 3]; 216];
    (
        VoxelState::initialize(mapped.domain, &density, &velocity).unwrap(),
        VoxelState::initialize(vanilla, &density, &velocity).unwrap(),
        mapped.link_counts,
    )
}
fn component_mass(s: &VoxelState, left: bool) -> f64 {
    s.shifted_populations()
        .chunks_exact(Q)
        .enumerate()
        .filter(|(i, _)| s.domain().mask()[*i] == 1 && (*i % 6 <= 2) == left)
        .flat_map(|(_, g)| g.iter().zip(WEIGHTS))
        .map(|(&g, w)| f64::from(g) + f64::from(w))
        .sum()
}
#[test]
fn traced_gap_blocks_transfer_and_keeps_components_isolated() {
    let (barrier, vanilla, counts) = states();
    assert!(counts[1] > 0);
    assert_eq!(counts[2..], [0, 0]);
    let p = barrier
        .plane_transfer(Axis::X, 2, Normal::Positive)
        .unwrap();
    let q = vanilla
        .plane_transfer(Axis::X, 2, Normal::Positive)
        .unwrap();
    println!(
        "link_counts={counts:?}, blocked_plane_mass={}, mask_only_plane_mass={}",
        p.mass_kg, q.mass_kg
    );
    assert_eq!(p.forward_open_links, 0);
    assert_eq!(p.reverse_open_links, 0);
    assert_eq!(p.mass_kg, 0.);
    assert!(q.forward_open_links > 0 && q.reverse_open_links > 0 && q.mass_kg.abs() > 1e-6);
    let original = barrier.shifted_populations().to_vec();
    let a = barrier.trial_cpu(20, || false).unwrap();
    let b = vanilla.trial_cpu(20, || false).unwrap();
    for left in [true, false] {
        let start = component_mass(&barrier, left);
        let end = component_mass(a.state(), left);
        assert!(
            ((end - start) / start).abs() < 1e-5,
            "isolated relative mass error {}",
            (end - start) / start
        );
        let change = (component_mass(b.state(), left) - start) / start;
        println!(
            "left={left} isolated_relative_mass_change={} mask_only_relative_mass_change={change}",
            (end - start) / start
        );
        assert!(
            change.abs() > 1e-4,
            "baseline relative mass change {change}"
        );
    }
    assert_eq!(barrier.shifted_populations(), original);
    assert_eq!(barrier.steps(), 0);
    assert!(matches!(barrier.trial_cpu(1,||true),Err(e) if e.cause==Error::Cancelled));
}
#[test]
fn adapter_checks_grid_budget_and_periodic_ambiguity() {
    let m = mesh();
    let map = VoxelMap::build(&m, grid(), Options::default(), || false).unwrap();
    let mut bad = config();
    bad.spacing_m = 0.5;
    assert!(from_tetrahedral_map(&map, bad, Default::default(), || false).is_err());
    assert!(matches!(
        from_tetrahedral_map(
            &map,
            config(),
            voxel_links::Options {
                maximum_links: 1,
                ..Default::default()
            },
            || false
        ),
        Err(Error::ResourceLimit(_))
    ));
    assert!(matches!(
        from_tetrahedral_map(&map, config(), Default::default(), || true),
        Err(Error::Cancelled)
    ));
    let g = Grid {
        origin_m: [0.; 3],
        spacing_m: 0.25,
        dimensions: [4; 3],
    };
    let p = VoxelMap::build(&m, g, Options::default(), || false).unwrap();
    let mut c = config();
    c.dimensions = [4; 3];
    assert!(matches!(
        from_tetrahedral_map(&p, c, Default::default(), || false),
        Err(Error::Unsupported(_))
    ));
}
#[test]
#[cfg(feature = "pressure-channel-gpu")]
#[ignore = "requires actual hardware Vulkan"]
fn gpu_barrier_matches_cpu_on_synthetic_two_box_case() {
    use hemo_solver_3d::voxel::gpu::VoxelGpu;
    let (state, _, _) = states();
    let gpu = VoxelGpu::new_vulkan().unwrap();
    println!("hardware {:?}", gpu.identity());
    let cpu = state.trial_cpu(20, || false).unwrap();
    let (vulkan, timing) = gpu.trial(&state, 20, || false).unwrap();
    let max = cpu
        .state()
        .shifted_populations()
        .iter()
        .zip(vulkan.state().shifted_populations())
        .map(|(&a, &b)| (a - b).abs())
        .fold(0f32, f32::max);
    println!("max_population_difference={max} timing={timing:?}");
    assert!(max < 1e-5);
    for left in [true, false] {
        let before = component_mass(&state, left);
        let after = component_mass(vulkan.state(), left);
        assert!(((after - before) / before).abs() < 1e-5);
    }
    assert_eq!(
        vulkan
            .state()
            .plane_transfer(Axis::X, 2, Normal::Positive)
            .unwrap()
            .mass_kg,
        0.
    );
}
