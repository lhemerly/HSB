//! Conservative connectivity of already-classified voxel links. This checks the
//! completeness and consistency of records, not the source geometry predicates.
use crate::voxel_links::{
    BoundaryLink, Classification, FaceLabel, FluidLink, FluidLinkClassification, NEIGHBORS,
    UNDIRECTED_NEIGHBORS,
};
use hemo_core::{Error, Result};
use std::collections::{BTreeMap, BTreeSet};

/// Admission limits include solid cells and all supplied records.
#[derive(Debug, Clone, Copy)]
pub struct Limits {
    pub maximum_voxels: usize,
    pub maximum_links: usize,
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            maximum_voxels: 10_000_000,
            maximum_links: 10_000_000,
        }
    }
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PortTouch {
    pub port_id: u32,
    pub links: usize,
    pub centers: usize,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Component {
    pub first_voxel: usize,
    pub centers: usize,
    pub unresolved_boundary_links: usize,
    pub ports: Vec<PortTouch>,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Port {
    pub port_id: u32,
    pub components: Vec<usize>,
    pub links: usize,
    pub centers: usize,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PortGraph {
    pub component_by_voxel: Vec<Option<usize>>,
    pub components: Vec<Component>,
    pub ports: Vec<Port>,
}

fn neighbor(i: usize, d: [i8; 3], dims: [usize; 3]) -> (usize, bool) {
    let [nx, ny, _] = dims;
    let p = [i % nx, i / nx % ny, i / (nx * ny)];
    let mut q = [0; 3];
    let mut wrap = false;
    for j in 0..3 {
        let x = p[j] as isize + d[j] as isize;
        wrap |= x < 0 || x >= dims[j] as isize;
        q[j] = x.rem_euclid(dims[j] as isize) as usize;
    }
    ((q[2] * ny + q[1]) * nx + q[0], wrap)
}
fn root(parent: &mut [usize], mut x: usize) -> usize {
    while parent[x] != x {
        parent[x] = parent[parent[x]];
        x = parent[x];
    }
    x
}
fn unite(parent: &mut [usize], size: &mut [usize], a: usize, b: usize) {
    let (mut a, mut b) = (root(parent, a), root(parent, b));
    if a == b {
        return;
    }
    if size[a] < size[b] {
        std::mem::swap(&mut a, &mut b);
    }
    parent[b] = a;
    size[a] += size[b];
}

/// Build components using only `Clear` in-grid links, retaining every declared
/// port even if absent. Inputs must be complete results for this exact mask;
/// face IDs and crossing fractions are checked structurally, not against mesh.
/// Cancellation cannot mutate the supplied records or return a partial graph.
pub fn analyze(
    mask: &[u8],
    dims: [usize; 3],
    fluid: &[FluidLink],
    boundary: &[BoundaryLink],
    port_ids: &[u32],
    limits: Limits,
    cancelled: impl Fn() -> bool,
) -> Result<PortGraph> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if dims.contains(&0)
        || dims.iter().any(|&x| x > isize::MAX as usize)
        || limits.maximum_voxels == 0
        || limits.maximum_links == 0
    {
        return Err(Error::InvalidInput("voxel graph dimensions or limits"));
    }
    let n = dims[0]
        .checked_mul(dims[1])
        .and_then(|x| x.checked_mul(dims[2]))
        .ok_or(Error::ResourceLimit("voxel graph size"))?;
    if n > limits.maximum_voxels
        || n > 10_000_000
        || fluid
            .len()
            .checked_add(boundary.len())
            .filter(|&x| x <= limits.maximum_links && x <= 10_000_000)
            .is_none()
    {
        return Err(Error::ResourceLimit("voxel graph work"));
    }
    if mask.len() != n || mask.iter().any(|&x| x > 1) {
        return Err(Error::InvalidInput("voxel graph mask"));
    }
    if port_ids.len() > limits.maximum_links || port_ids.len() > 100_000 {
        return Err(Error::ResourceLimit("voxel graph ports"));
    }
    let declared: BTreeSet<u32> = port_ids.iter().copied().collect();
    if declared.len() != port_ids.len() {
        return Err(Error::InvalidInput("duplicate port id"));
    }
    let mut seen_fluid = vec![0u16; n];
    let mut seen_boundary = vec![0u32; n];
    let mut parent: Vec<usize> = (0..n).collect();
    let mut size = vec![1usize; n];
    for (k, l) in fluid.iter().enumerate() {
        if k & 4095 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let j = UNDIRECTED_NEIGHBORS
            .iter()
            .position(|&d| d == l.direction)
            .ok_or(Error::InvalidInput("fluid link direction"))?;
        if l.voxel_index >= n || mask[l.voxel_index] != 1 {
            return Err(Error::InvalidInput("fluid link origin"));
        }
        let (target, wrapped) = neighbor(l.voxel_index, l.direction, dims);
        if mask[target] != 1
            || wrapped != (l.classification == FluidLinkClassification::PeriodicWrap)
            || seen_fluid[l.voxel_index] & (1 << j) != 0
        {
            return Err(Error::InvalidInput("fluid link target, wrap or duplicate"));
        }
        seen_fluid[l.voxel_index] |= 1 << j;
        if l.classification == FluidLinkClassification::Clear {
            unite(&mut parent, &mut size, l.voxel_index, target);
        }
    }
    for (k, l) in boundary.iter().enumerate() {
        if k & 4095 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let j = NEIGHBORS
            .iter()
            .position(|&d| d == l.direction)
            .ok_or(Error::InvalidInput("boundary link direction"))?;
        if l.voxel_index >= n || mask[l.voxel_index] != 1 {
            return Err(Error::InvalidInput("boundary link origin"));
        }
        let (target, wrapped) = neighbor(l.voxel_index, l.direction, dims);
        if (!wrapped && mask[target] != 0)
            || wrapped != (l.classification == Classification::OuterGrid)
            || seen_boundary[l.voxel_index] & (1 << j) != 0
        {
            return Err(Error::InvalidInput(
                "boundary link target, wrap or duplicate",
            ));
        }
        match l.classification {
            Classification::Label(FaceLabel::Wall) | Classification::Label(FaceLabel::Port(_)) => {
                if l.face.is_none()
                    || !matches!(l.fraction,Some(x) if x.is_finite() && x>0. && x<1.)
                {
                    return Err(Error::InvalidInput("boundary crossing details"));
                }
                if matches!(l.classification, Classification::Label(FaceLabel::Port(p)) if !declared.contains(&p))
                {
                    return Err(Error::InvalidInput("undeclared port"));
                }
            }
            Classification::Label(FaceLabel::Unspecified) => {
                return Err(Error::InvalidInput("unspecified label class"));
            }
            _ => {
                if l.face.is_some() || l.fraction.is_some() {
                    return Err(Error::InvalidInput("unresolved boundary details"));
                }
            }
        }
        seen_boundary[l.voxel_index] |= 1 << j;
    }
    for (i, &v) in mask.iter().enumerate() {
        if i & 4095 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        if v == 0 {
            continue;
        }
        for (j, &d) in UNDIRECTED_NEIGHBORS.iter().enumerate() {
            let (target, _) = neighbor(i, d, dims);
            if (mask[target] == 1) != (seen_fluid[i] & (1 << j) != 0) {
                return Err(Error::InvalidInput("incomplete fluid links"));
            }
        }
        for (j, &d) in NEIGHBORS.iter().enumerate() {
            let (target, wrap) = neighbor(i, d, dims);
            if (wrap || mask[target] == 0) != (seen_boundary[i] & (1 << j) != 0) {
                return Err(Error::InvalidInput("incomplete boundary links"));
            }
        }
    }
    let mut roots = BTreeMap::new();
    let mut mapping = vec![None; n];
    let mut components = Vec::<Component>::new();
    for (i, &v) in mask.iter().enumerate() {
        if i & 4095 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        if v == 0 {
            continue;
        }
        let r = root(&mut parent, i);
        let id = *roots.entry(r).or_insert_with(|| {
            let id = components.len();
            components.push(Component {
                first_voxel: i,
                centers: 0,
                unresolved_boundary_links: 0,
                ports: vec![],
            });
            id
        });
        mapping[i] = Some(id);
        components[id].centers += 1;
    }
    let mut touches = BTreeMap::<(usize, u32), (usize, BTreeSet<usize>)>::new();
    for (k, l) in boundary.iter().enumerate() {
        if k & 4095 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let id = mapping[l.voxel_index].expect("fluid origin validated");
        match l.classification {
            Classification::Label(FaceLabel::Port(p)) => {
                let e = touches.entry((id, p)).or_default();
                e.0 += 1;
                e.1.insert(l.voxel_index);
            }
            Classification::Label(FaceLabel::Wall) => {}
            _ => components[id].unresolved_boundary_links += 1,
        }
    }
    let mut ports: BTreeMap<u32, Port> = declared
        .into_iter()
        .map(|p| {
            (
                p,
                Port {
                    port_id: p,
                    components: vec![],
                    links: 0,
                    centers: 0,
                },
            )
        })
        .collect();
    for ((id, p), (links, centers)) in touches {
        let count = centers.len();
        components[id].ports.push(PortTouch {
            port_id: p,
            links,
            centers: count,
        });
        let port = ports.get_mut(&p).expect("port validated");
        port.components.push(id);
        port.links += links;
        port.centers += count;
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(PortGraph {
        component_by_voxel: mapping,
        components,
        ports: ports.into_values().collect(),
    })
}
