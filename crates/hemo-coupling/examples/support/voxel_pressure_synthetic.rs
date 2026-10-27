//! Fixed scaled-cube source mesh and strict port-node mapping fixture.
use hemo_coupling::voxel_pressure_map::{
    ClassifiedLinks, Mapping, MappingOptions, map_pressure_nodes,
};
use hemo_geom::{
    Point3,
    volume::TetrahedralMesh,
    voxel_links::{self, FaceLabel},
    voxel_map::{Grid, Options, VoxelMap},
};
use hemo_solver_3d::Config;
pub fn fixture() -> hemo_core::Result<(Mapping, Config)> {
    let id = |p: [usize; 3]| (p[2] * 4 + p[1] * 2 + p[0]) as u32;
    let mut points = Vec::new();
    for z in 0..=1 {
        for y in 0..=1 {
            for x in 0..=1 {
                points.push(Point3::new(
                    x as f64 * 0.004,
                    y as f64 * 0.004,
                    z as f64 * 0.004,
                ));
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
        let a = id(p);
        p[order[0]] += 1;
        let b = id(p);
        p[order[1]] += 1;
        let c = id(p);
        p[order[2]] += 1;
        cells.push([a, b, c, id(p)]);
    }
    let mesh = TetrahedralMesh::new(points, cells, Default::default(), || false)?;
    let grid = Grid {
        origin_m: [-0.002; 3],
        spacing_m: 0.001,
        dimensions: [8; 3],
    };
    let map = VoxelMap::build(&mesh, grid, Options::default(), || false)?;
    let face: Vec<_> = mesh
        .boundary_faces()
        .iter()
        .map(|f| {
            let p = f.vertices().map(|i| mesh.vertices_m()[i as usize]);
            if p.iter().all(|v| v.x == 0.) {
                FaceLabel::Port(2)
            } else if p.iter().all(|v| v.x == 0.004) {
                FaceLabel::Port(3)
            } else {
                FaceLabel::Wall
            }
        })
        .collect();
    let b = voxel_links::trace_links(&map, &face, Default::default(), || false)?;
    let f = voxel_links::trace_fluid_links(&map, Default::default(), || false)?;
    let cfg = Config {
        dimensions: [8; 3],
        spacing_m: 0.001,
        timestep_s: 0.0088,
        density_kg_m3: 1060.,
        dynamic_viscosity_pa_s: 0.004,
        acceleration_x_m_s2: 0.,
        wall_y: false,
    };
    let result = map_pressure_nodes(
        cfg.clone(),
        map.mask(),
        ClassifiedLinks {
            boundary: &b.links,
            fluid: &f.links,
            face_labels: &face,
        },
        MappingOptions {
            port_ids: &[2, 3],
            minimum_nodes_per_port: 4,
            limits: Default::default(),
        },
        || false,
    )?;
    Ok((result, cfg))
}
