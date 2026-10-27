//! Axis-aligned channel fixture: outer pressure nodes, halfway y walls, periodic z.
use hemo_solver_3d::{
    Config, DIRECTIONS, OPPOSITE, Q,
    voxel::{
        CollisionMode,
        sparse::{
            SparseDomain, SparseState,
            pressure::{BoundaryNode, PressureDomain, PressureState},
        },
    },
};
pub fn build(
    config: Config,
    shifted: Vec<f32>,
    steps: usize,
    mode: CollisionMode,
) -> hemo_core::Result<PressureState> {
    let [nx, ny, nz] = config.dimensions;
    if nx < 4 {
        return Err(hemo_core::Error::InvalidInput("fixture channel width"));
    }
    let count = nx * ny * nz;
    let mask = vec![1u8; count];
    let mut barriers = vec![0u32; count];
    for z in 0..nz {
        for y in 0..ny {
            for x in 0..nx {
                let i = (z * ny + y) * nx + x;
                for q in 1..Q {
                    let c = DIRECTIONS[q];
                    let dy = y as isize + c[1] as isize;
                    if dy < 0 || dy >= ny as isize {
                        let xx = (x as isize + c[0] as isize).rem_euclid(nx as isize) as usize;
                        let yy = dy.rem_euclid(ny as isize) as usize;
                        let zz = (z as isize + c[2] as isize).rem_euclid(nz as isize) as usize;
                        let j = (zz * ny + yy) * nx + xx;
                        barriers[i] |= 1 << q;
                        barriers[j] |= 1 << OPPOSITE[q];
                    }
                }
            }
        }
    }
    let mut cfg = config;
    cfg.wall_y = false;
    let base = SparseDomain::new(cfg, &mask, Some(&barriers), || false)?;
    let mut nodes = Vec::with_capacity(2 * ny * nz);
    for z in 0..nz {
        for y in 0..ny {
            let offset = (z * ny + y) * nx;
            nodes.push(BoundaryNode {
                dense_index: offset as u32,
                adjacent_interior_dense_index: (offset + 1) as u32,
                port_id: 1,
            });
            nodes.push(BoundaryNode {
                dense_index: (offset + nx - 1) as u32,
                adjacent_interior_dense_index: (offset + nx - 2) as u32,
                port_id: 2,
            });
        }
    }
    let domain = PressureDomain::new(base.clone(), &nodes, &[1, 2], || false)?;
    let state = SparseState::from_shifted(base, shifted, steps)?.with_collision_mode(mode);
    PressureState::new(domain, state)
}
