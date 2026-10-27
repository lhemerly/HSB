//! Shared-face connectivity of an already-admitted tetrahedral mesh. This does
//! not check nonadjacent geometric overlaps or establish physical port quality.
use crate::{volume::TetrahedralMesh, voxel_links::FaceLabel};
use hemo_core::{Error, Result};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug, Clone, Copy)]
pub struct Limits {
    pub maximum_cells: usize,
    pub maximum_face_records: usize,
    pub maximum_ports: usize,
}
impl Default for Limits {
    fn default() -> Self {
        Self {
            maximum_cells: 5_000_000,
            maximum_face_records: 20_000_000,
            maximum_ports: 100_000,
        }
    }
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PortTouch {
    pub port_id: u32,
    pub faces: usize,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Component {
    pub first_cell: usize,
    pub cells: usize,
    pub ports: Vec<PortTouch>,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct Port {
    pub port_id: u32,
    pub components: Vec<usize>,
    pub faces: usize,
}
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct PortGraph {
    pub component_by_cell: Vec<usize>,
    pub components: Vec<Component>,
    pub ports: Vec<Port>,
    /// Actual neighboring cell pairs selected as a spanning forest.
    pub witness_edges: Vec<[u32; 2]>,
}
#[derive(Clone, Copy)]
struct Face {
    vertices: [u32; 3],
    cell: u32,
}
fn root(parent: &mut [u32], mut x: u32) -> u32 {
    while parent[x as usize] != x {
        parent[x as usize] = parent[parent[x as usize] as usize];
        x = parent[x as usize];
    }
    x
}

/// `labels` follows the exact boundary-face order. Sorting at most the declared
/// face-record limit is non-interruptible; cancellation is checked before and
/// after sorting and during scans. Inputs and mesh are never mutated.
pub fn analyze(
    mesh: &TetrahedralMesh,
    labels: &[FaceLabel],
    port_ids: &[u32],
    limits: Limits,
    cancelled: impl Fn() -> bool,
) -> Result<PortGraph> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if limits.maximum_cells == 0 || limits.maximum_face_records == 0 || limits.maximum_ports == 0 {
        return Err(Error::InvalidInput("tetra graph limits"));
    }
    let count = mesh.cells().len();
    let faces_count = count
        .checked_mul(4)
        .ok_or(Error::ResourceLimit("tetra graph faces"))?;
    if count > limits.maximum_cells
        || count > 5_000_000
        || faces_count > limits.maximum_face_records
        || faces_count > 20_000_000
        || port_ids.len() > limits.maximum_ports
        || port_ids.len() > 100_000
    {
        return Err(Error::ResourceLimit("tetra graph size"));
    }
    if labels.len() != mesh.boundary_faces().len() {
        return Err(Error::InvalidInput("tetra graph labels"));
    }
    let declared: BTreeSet<u32> = port_ids.iter().copied().collect();
    if declared.len() != port_ids.len() {
        return Err(Error::InvalidInput("duplicate port id"));
    }
    for label in labels {
        match label {
            FaceLabel::Wall => {}
            FaceLabel::Port(p) if declared.contains(p) => {}
            _ => return Err(Error::InvalidInput("unspecified or undeclared port")),
        }
    }
    let mut faces = Vec::with_capacity(faces_count);
    for (cell, ids) in mesh.cells().iter().enumerate() {
        if cell & 4095 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        for omitted in 0..4 {
            let mut v = [0; 3];
            let mut j = 0;
            for (i, &id) in ids.iter().enumerate() {
                if i != omitted {
                    v[j] = id;
                    j += 1;
                }
            }
            v.sort_unstable();
            faces.push(Face {
                vertices: v,
                cell: cell as u32,
            });
        }
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    faces.sort_unstable_by_key(|f| f.vertices);
    if cancelled() {
        return Err(Error::Cancelled);
    }
    let mut parent: Vec<u32> = (0..count as u32).collect();
    let mut sizes = vec![1u32; count];
    let mut witness = Vec::new();
    let mut start = 0;
    while start < faces.len() {
        if start & 4095 < 4 && cancelled() {
            return Err(Error::Cancelled);
        }
        let mut end = start + 1;
        while end < faces.len() && faces[end].vertices == faces[start].vertices {
            end += 1;
        }
        if end - start == 2 {
            let (a, b) = (faces[start].cell, faces[start + 1].cell);
            let (mut ra, mut rb) = (root(&mut parent, a), root(&mut parent, b));
            if ra != rb {
                if sizes[ra as usize] < sizes[rb as usize] {
                    std::mem::swap(&mut ra, &mut rb);
                }
                parent[rb as usize] = ra;
                sizes[ra as usize] += sizes[rb as usize];
                witness.push([a, b]);
            }
        } else if end - start != 1 {
            return Err(Error::InvalidInput("nonmanifold tetra graph"));
        }
        start = end;
    }
    drop(faces);
    let mut roots = BTreeMap::new();
    let mut components = Vec::<Component>::new();
    let mut mapping = vec![0usize; count];
    for (i, slot) in mapping.iter_mut().enumerate() {
        if i & 4095 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let r = root(&mut parent, i as u32);
        let id = *roots.entry(r).or_insert_with(|| {
            let id = components.len();
            components.push(Component {
                first_cell: i,
                cells: 0,
                ports: vec![],
            });
            id
        });
        *slot = id;
        components[id].cells += 1;
    }
    let mut touches = BTreeMap::<(usize, u32), usize>::new();
    for (i, (face, label)) in mesh.boundary_faces().iter().zip(labels).enumerate() {
        if i & 4095 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        if let FaceLabel::Port(p) = label {
            *touches
                .entry((mapping[face.cell() as usize], *p))
                .or_default() += 1;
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
                    faces: 0,
                },
            )
        })
        .collect();
    for ((id, p), faces) in touches {
        components[id].ports.push(PortTouch { port_id: p, faces });
        let port = ports.get_mut(&p).expect("port checked");
        port.components.push(id);
        port.faces += faces;
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(PortGraph {
        component_by_cell: mapping,
        components,
        ports: ports.into_values().collect(),
        witness_edges: witness,
    })
}
