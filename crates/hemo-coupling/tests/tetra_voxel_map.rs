#![cfg(feature = "pressure-channel")]
use hemo_geom::{
    Point3,
    volume::TetrahedralMesh,
    voxel_map::{Grid, Options, VoxelMap},
};
use hemo_solver_3d::{
    Acceptance, Config,
    voxel::{Domain, VoxelState},
};
#[test]
fn mapped_cube_enters_real_voxel_cpu_trial_as_closed_static_mask() {
    let idx = |x: usize, y: usize, z: usize| (z * 4 + y * 2 + x) as u32;
    let mut p = Vec::new();
    for z in 0..=1 {
        for y in 0..=1 {
            for x in 0..=1 {
                p.push(Point3::new(x as f64, y as f64, z as f64));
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
        let mut t = [0; 3];
        let a = idx(t[0], t[1], t[2]);
        t[order[0]] += 1;
        let b = idx(t[0], t[1], t[2]);
        t[order[1]] += 1;
        let c = idx(t[0], t[1], t[2]);
        t[order[2]] += 1;
        let d = idx(t[0], t[1], t[2]);
        cells.push([a, b, c, d]);
    }
    let mesh = TetrahedralMesh::new(p, cells, Default::default(), || false).unwrap();
    let grid = Grid {
        origin_m: [-0.25; 3],
        spacing_m: 0.25,
        dimensions: [6, 6, 6],
    };
    let map = VoxelMap::build(&mesh, grid, Options::default(), || false).unwrap();
    assert_eq!(map.outer_face_fluid_counts, [0; 6]);
    let config = Config {
        dimensions: grid.dimensions,
        spacing_m: grid.spacing_m,
        timestep_s: 0.02,
        density_kg_m3: 1000.,
        dynamic_viscosity_pa_s: 1.,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let domain = Domain::new(config, map.mask().to_vec()).unwrap();
    assert_eq!(domain.fluid_cells(), 64);
    let state = VoxelState::initialize(domain, &vec![1.; 216], &vec![[0.; 3]; 216]).unwrap();
    let trial = state.trial_cpu(2, || false).unwrap();
    let accepted = trial
        .commit(Acceptance {
            maximum_mach: 0.15,
            maximum_relative_mass_drift: 0.001,
        })
        .unwrap();
    assert_eq!(state.steps(), 0);
    assert_eq!(accepted.steps(), 2);
    for field in accepted.fields().unwrap().into_iter().flatten() {
        assert!(field.velocity_m_s.iter().all(|v| v.abs() < 1e-8));
        assert!((field.density_kg_m3 - 1000.).abs() < 0.01);
    }
}

#[test]
fn geometric_link_offsets_are_opposite_solver_pull_directions() {
    use hemo_geom::voxel_links::{NEIGHBORS, UNDIRECTED_NEIGHBORS};
    use hemo_solver_3d::DIRECTIONS;
    let mut geometric: Vec<_> = NEIGHBORS.iter().map(|d| d.map(i32::from)).collect();
    let mut pulls: Vec<_> = DIRECTIONS.iter().skip(1).map(|d| d.map(|v| -v)).collect();
    geometric.sort_unstable();
    pulls.sort_unstable();
    assert_eq!(geometric, pulls);
    let mut paired: Vec<_> = UNDIRECTED_NEIGHBORS
        .iter()
        .flat_map(|d| [d.map(i32::from), d.map(|v| -i32::from(v))])
        .collect();
    paired.sort_unstable();
    assert_eq!(paired, pulls);
}
