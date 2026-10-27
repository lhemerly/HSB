//! Experimental stationary halfway barriers derived from source geometry.
//! Not anatomical ports, cut-cell accuracy, or clinical flow validation.
use hemo_core::{Error, Result};
use hemo_geom::voxel_links::{self, FluidLinkClassification};
use hemo_geom::voxel_map::VoxelMap;
use hemo_solver_3d::{Config, DIRECTIONS, OPPOSITE, voxel::Domain};

#[derive(Debug)]
pub struct MappedBarriers {
    pub domain: Domain,
    /// Clear, detected boundary hit, endpoint, possible parallel overlap.
    pub link_counts: [usize; 4],
    pub traversal_work: usize,
}
/// Reject untraceable periodic fluid links; all other unresolved intersections
/// are conservatively treated as blocked. Fluid-solid links remain bounce-back.
pub fn from_tetrahedral_map(
    map: &VoxelMap<'_>,
    config: Config,
    options: voxel_links::Options,
    cancelled: impl Fn() -> bool,
) -> Result<MappedBarriers> {
    let grid = map.grid();
    if config.dimensions != grid.dimensions || config.spacing_m != grid.spacing_m {
        return Err(Error::InvalidInput("voxel geometry grid mismatch"));
    }
    let cells = config.cells()?;
    let trace = voxel_links::trace_fluid_links(map, options, &cancelled)?;
    let [nx, ny, nz] = grid.dimensions;
    let mut bits = vec![0u32; cells];
    let mut counts = [0usize; 4];
    for (j, link) in trace.links.iter().enumerate() {
        if j & 4095 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let class = match link.classification {
            FluidLinkClassification::Clear => 0,
            FluidLinkClassification::BoundaryHit => 1,
            FluidLinkClassification::Endpoint => 2,
            FluidLinkClassification::Parallel => 3,
            FluidLinkClassification::PeriodicWrap => {
                return Err(Error::Unsupported("voxel geometry periodic fluid link"));
            }
        };
        counts[class] += 1;
        if class == 0 {
            continue;
        }
        let i = link.voxel_index;
        let pos = [i % nx, i / nx % ny, i / (nx * ny)];
        let target = std::array::from_fn::<_, 3, _>(|k| {
            (pos[k] as isize + isize::from(link.direction[k])) as usize
        });
        let [x, y, z] = target;
        if x >= nx || y >= ny || z >= nz {
            return Err(Error::InvalidInput("voxel geometry link target"));
        }
        let dest = (z * ny + y) * nx + x;
        let q = DIRECTIONS
            .iter()
            .position(|d| *d == link.direction.map(i32::from))
            .filter(|&q| q != 0)
            .ok_or(Error::InvalidInput("voxel geometry link direction"))?;
        bits[i] |= 1 << q;
        bits[dest] |= 1 << OPPOSITE[q];
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(MappedBarriers {
        domain: Domain::new_with_blocked_links(config, map.mask().to_vec(), bits)?,
        link_counts: counts,
        traversal_work: trace.traversal_work,
    })
}
