//! Geometric provenance for fluid-to-solid voxel links. This module does not
//! impose physical boundary conditions or certify anatomical connectivity.
use crate::{
    spatial::{SegmentOptions, SurfaceIndex},
    voxel_map::VoxelMap,
};
use hemo_core::{Error, Result};

/// Nonzero D3Q19 offsets, pointing from the fluid center toward its neighbor.
/// A pull-streaming solver's direction is the opposite of this vector.
pub const NEIGHBORS: [[i8; 3]; 18] = [
    [1, 0, 0],
    [-1, 0, 0],
    [0, 1, 0],
    [0, -1, 0],
    [0, 0, 1],
    [0, 0, -1],
    [1, 1, 0],
    [-1, -1, 0],
    [1, -1, 0],
    [-1, 1, 0],
    [1, 0, 1],
    [-1, 0, -1],
    [1, 0, -1],
    [-1, 0, 1],
    [0, 1, 1],
    [0, -1, -1],
    [0, 1, -1],
    [0, -1, 1],
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FaceLabel {
    Wall,
    Port(u32),
    Unspecified,
}
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum Classification {
    Label(FaceLabel),
    NoHit,
    Parallel,
    Endpoint,
    ConflictingLabels,
    MultipleCrossings,
    Unspecified,
    OuterGrid,
}
#[derive(Debug, Clone, Copy)]
pub struct BoundaryLink {
    pub voxel_index: usize,
    pub direction: [i8; 3],
    pub classification: Classification,
    /// Available only for an unambiguous, labeled crossing.
    pub face: Option<usize>,
    pub fraction: Option<f64>,
}
#[derive(Debug, Clone, Copy)]
pub struct Options {
    pub relative_tolerance: f64,
    pub maximum_surface_faces: usize,
    pub maximum_links: usize,
    pub maximum_work_per_link: usize,
    pub maximum_total_work: usize,
    pub maximum_hits_per_link: usize,
}
impl Default for Options {
    fn default() -> Self {
        Self {
            relative_tolerance: 1e-10,
            maximum_surface_faces: 1_000_000,
            maximum_links: 2_000_000,
            maximum_work_per_link: 100_000,
            maximum_total_work: 100_000_000,
            maximum_hits_per_link: 64,
        }
    }
}
#[derive(Debug)]
pub struct LinkMap {
    pub links: Vec<BoundaryLink>,
    pub traversal_work: usize,
}

/// Labels correspond exactly to the order of `mesh.boundary_faces()`. The BVH
/// construction and boundary-surface compaction are bounded by the face and
/// admitted-mesh size but are not interruptible; cancellation is checked on
/// either side. Traversal has separate per-link and cumulative work limits.
pub fn trace_links(
    map: &VoxelMap<'_>,
    labels: &[FaceLabel],
    options: Options,
    cancelled: impl Fn() -> bool,
) -> Result<LinkMap> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if labels.len() != map.mesh().boundary_faces().len()
        || !options.relative_tolerance.is_finite()
        || !(1e-14..=1e-6).contains(&options.relative_tolerance)
        || options.maximum_surface_faces == 0
        || options.maximum_links == 0
        || options.maximum_work_per_link == 0
        || options.maximum_total_work == 0
        || options.maximum_hits_per_link == 0
    {
        return Err(Error::InvalidInput("voxel link labels or limits"));
    }
    if labels.len() > options.maximum_surface_faces || labels.len() > 1_000_000 {
        return Err(Error::ResourceLimit("voxel link surface faces"));
    }
    let surface = map.mesh().boundary_surface()?;
    let index = SurfaceIndex::new(&surface.mesh);
    if cancelled() {
        return Err(Error::Cancelled);
    }
    let grid = map.grid();
    let [nx, ny, nz] = grid.dimensions;
    let mut output = LinkMap {
        links: Vec::new(),
        traversal_work: 0,
    };
    for (i, &fluid) in map.mask().iter().enumerate() {
        if i & 4095 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        if fluid == 0 {
            continue;
        }
        let xyz = [i % nx, i / nx % ny, i / (nx * ny)];
        for direction in NEIGHBORS {
            let neighbor =
                std::array::from_fn::<_, 3, _>(|j| xyz[j] as isize + direction[j] as isize);
            let outer = neighbor
                .iter()
                .zip([nx, ny, nz])
                .any(|(&x, n)| x < 0 || x >= n as isize);
            if !outer {
                let [x, y, z] = neighbor.map(|v| v as usize);
                if map.mask()[(z * ny + y) * nx + x] != 0 {
                    continue;
                }
            }
            if output.links.len() >= options.maximum_links || output.links.len() >= 10_000_000 {
                return Err(Error::ResourceLimit("voxel boundary links"));
            }
            let mut link = BoundaryLink {
                voxel_index: i,
                direction,
                classification: Classification::OuterGrid,
                face: None,
                fraction: None,
            };
            if !outer {
                let start = grid.center(xyz)?;
                let end = grid.center(neighbor.map(|x| x as usize))?;
                let remaining = options
                    .maximum_total_work
                    .checked_sub(output.traversal_work)
                    .filter(|&x| x > 0)
                    .ok_or(Error::ResourceLimit("voxel link total work"))?;
                let hits = index.segment_hits(
                    start,
                    end,
                    SegmentOptions {
                        relative_tolerance: options.relative_tolerance,
                        maximum_work: remaining.min(options.maximum_work_per_link),
                        maximum_hits: options.maximum_hits_per_link,
                    },
                    &cancelled,
                )?;
                output.traversal_work = output
                    .traversal_work
                    .checked_add(hits.work)
                    .ok_or(Error::ResourceLimit("voxel link total work"))?;
                let eps = options.relative_tolerance;
                link.classification = if hits.uncertain_parallel {
                    Classification::Parallel
                } else if hits.hits.is_empty() {
                    Classification::NoHit
                } else if hits
                    .hits
                    .iter()
                    .any(|h| h.fraction <= eps || h.fraction >= 1.0 - eps)
                {
                    Classification::Endpoint
                } else if hits
                    .hits
                    .iter()
                    .any(|h| (h.fraction - hits.hits[0].fraction).abs() > eps)
                {
                    Classification::MultipleCrossings
                } else if hits
                    .hits
                    .iter()
                    .any(|h| labels[h.face] == FaceLabel::Unspecified)
                {
                    Classification::Unspecified
                } else if hits
                    .hits
                    .iter()
                    .any(|h| labels[h.face] != labels[hits.hits[0].face])
                {
                    Classification::ConflictingLabels
                } else {
                    let first = hits
                        .hits
                        .iter()
                        .min_by_key(|h| h.face)
                        .expect("nonempty hits");
                    link.face = Some(first.face);
                    link.fraction = Some(first.fraction);
                    Classification::Label(labels[first.face])
                };
            }
            output.links.push(link);
        }
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(output)
}

/// One of each pair of opposite D3Q19 directions. On a very small periodic
/// grid, different directions can address the same cell but remain distinct
/// solver links; the direction is retained.
pub const UNDIRECTED_NEIGHBORS: [[i8; 3]; 9] = [
    [1, 0, 0],
    [0, 1, 0],
    [0, 0, 1],
    [1, 1, 0],
    [1, -1, 0],
    [1, 0, 1],
    [1, 0, -1],
    [0, 1, 1],
    [0, 1, -1],
];

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum FluidLinkClassification {
    /// No source boundary hit was found within the chosen floating tolerance.
    Clear,
    /// At least one non-endpoint source boundary hit was found, including
    /// tangential contact; this is not necessarily a transverse crossing.
    BoundaryHit,
    Endpoint,
    Parallel,
    /// This solver link crosses the periodic grid edge; its source geometry
    /// cannot be inferred from a straight, unwrapped segment.
    PeriodicWrap,
}
#[derive(Debug, Clone, Copy)]
pub struct FluidLink {
    pub voxel_index: usize,
    pub direction: [i8; 3],
    pub classification: FluidLinkClassification,
}
#[derive(Debug)]
pub struct FluidLinkMap {
    pub links: Vec<FluidLink>,
    pub traversal_work: usize,
}

/// Trace each pair of adjacent fluid centers once for each D3Q19 direction
/// pair. The result is a geometry diagnostic, not an alternative solver mask.
/// BVH construction is bounded but not interruptible, as in `trace_links`.
pub fn trace_fluid_links(
    map: &VoxelMap<'_>,
    options: Options,
    cancelled: impl Fn() -> bool,
) -> Result<FluidLinkMap> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if !options.relative_tolerance.is_finite()
        || !(1e-14..=1e-6).contains(&options.relative_tolerance)
        || options.maximum_surface_faces == 0
        || options.maximum_links == 0
        || options.maximum_work_per_link == 0
        || options.maximum_total_work == 0
        || options.maximum_hits_per_link == 0
    {
        return Err(Error::InvalidInput("fluid link limits"));
    }
    let face_count = map.mesh().boundary_faces().len();
    if face_count > options.maximum_surface_faces || face_count > 1_000_000 {
        return Err(Error::ResourceLimit("fluid link surface faces"));
    }
    let surface = map.mesh().boundary_surface()?;
    let index = SurfaceIndex::new(&surface.mesh);
    if cancelled() {
        return Err(Error::Cancelled);
    }
    let grid = map.grid();
    let [nx, ny, nz] = grid.dimensions;
    let mut out = FluidLinkMap {
        links: Vec::new(),
        traversal_work: 0,
    };
    for (i, &fluid) in map.mask().iter().enumerate() {
        if i & 4095 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        if fluid == 0 {
            continue;
        }
        let xyz = [i % nx, i / nx % ny, i / (nx * ny)];
        for direction in UNDIRECTED_NEIGHBORS {
            let target =
                std::array::from_fn::<_, 3, _>(|j| xyz[j] as isize + direction[j] as isize);
            let wrap = target
                .iter()
                .zip([nx, ny, nz])
                .any(|(&x, n)| x < 0 || x >= n as isize);
            let wrapped = std::array::from_fn::<_, 3, _>(|j| {
                target[j].rem_euclid(grid.dimensions[j] as isize) as usize
            });
            let [x, y, z] = wrapped;
            if map.mask()[(z * ny + y) * nx + x] == 0 {
                continue;
            }
            if out.links.len() >= options.maximum_links || out.links.len() >= 10_000_000 {
                return Err(Error::ResourceLimit("fluid links"));
            }
            let classification = if wrap {
                FluidLinkClassification::PeriodicWrap
            } else {
                let remaining = options
                    .maximum_total_work
                    .checked_sub(out.traversal_work)
                    .filter(|&x| x > 0)
                    .ok_or(Error::ResourceLimit("fluid link total work"))?;
                let hits = index.segment_hits(
                    grid.center(xyz)?,
                    grid.center(wrapped)?,
                    SegmentOptions {
                        relative_tolerance: options.relative_tolerance,
                        maximum_work: remaining.min(options.maximum_work_per_link),
                        maximum_hits: options.maximum_hits_per_link,
                    },
                    &cancelled,
                )?;
                out.traversal_work = out
                    .traversal_work
                    .checked_add(hits.work)
                    .ok_or(Error::ResourceLimit("fluid link total work"))?;
                if hits.uncertain_parallel {
                    FluidLinkClassification::Parallel
                } else if hits.hits.is_empty() {
                    FluidLinkClassification::Clear
                } else if hits.hits.iter().any(|h| {
                    h.fraction <= options.relative_tolerance
                        || h.fraction >= 1.0 - options.relative_tolerance
                }) {
                    FluidLinkClassification::Endpoint
                } else {
                    FluidLinkClassification::BoundaryHit
                }
            };
            out.links.push(FluidLink {
                voxel_index: i,
                direction,
                classification,
            });
        }
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(out)
}
