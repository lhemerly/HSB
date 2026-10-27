//! Face-connected components after explicitly excluding whole tetrahedra.
//! Exposed interfaces are cell-layer faces, not exact geometrical cuts.
use std::collections::{BTreeMap, BTreeSet};

use hemo_core::{Error, Result};

use crate::{
    tetra_port_graph::{Component, Limits, Port, PortTouch},
    volume::TetrahedralMesh,
    voxel_links::FaceLabel,
};

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct ExposedFace {
    /// Sorted original mesh vertex indices.
    pub vertices: [u32; 3],
    pub active_cell: u32,
    pub excluded_cell: u32,
}

#[derive(Debug)]
pub struct ExclusionGraph {
    /// `None` denotes an explicitly excluded original cell.
    pub component_by_cell: Vec<Option<usize>>,
    pub components: Vec<Component>,
    pub ports: Vec<Port>,
    pub exposed_faces: Vec<ExposedFace>,
    pub excluded_boundary_faces: usize,
    pub excluded_port_faces: BTreeMap<u32, usize>,
    /// Original cell pairs joined by a shared face form a spanning forest.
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

/// Sorts bounded face records non-interruptibly; cancellation is checked
/// before and after the sort and during other scans. The mesh is unchanged.
pub fn analyze_excluding(
    mesh: &TetrahedralMesh,
    labels: &[FaceLabel],
    port_ids: &[u32],
    excluded_cells: &[u32],
    limits: Limits,
    maximum_exposed_faces: usize,
    cancelled: impl Fn() -> bool,
) -> Result<ExclusionGraph> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if limits.maximum_cells == 0
        || limits.maximum_face_records == 0
        || limits.maximum_ports == 0
        || maximum_exposed_faces == 0
    {
        return Err(Error::InvalidInput("exclusion graph limits"));
    }
    let count = mesh.cells().len();
    let face_count = count
        .checked_mul(4)
        .ok_or(Error::ResourceLimit("exclusion graph faces"))?;
    if count > limits.maximum_cells
        || count > 5_000_000
        || face_count > limits.maximum_face_records
        || face_count > 20_000_000
        || port_ids.len() > limits.maximum_ports
        || port_ids.len() > 100_000
    {
        return Err(Error::ResourceLimit("exclusion graph size"));
    }
    if labels.len() != mesh.boundary_faces().len() {
        return Err(Error::InvalidInput("exclusion graph labels"));
    }
    let declared: BTreeSet<u32> = port_ids.iter().copied().collect();
    if declared.len() != port_ids.len() {
        return Err(Error::InvalidInput("duplicate port id"));
    }
    for label in labels {
        match label {
            FaceLabel::Wall => {}
            FaceLabel::Port(id) if declared.contains(id) => {}
            _ => return Err(Error::InvalidInput("unspecified or undeclared port")),
        }
    }
    let mut excluded = vec![false; count];
    for &id in excluded_cells {
        let slot = excluded
            .get_mut(id as usize)
            .ok_or(Error::InvalidInput("excluded cell index"))?;
        if *slot {
            return Err(Error::InvalidInput("duplicate excluded cell"));
        }
        *slot = true;
    }
    if excluded_cells.len() == count {
        return Err(Error::InvalidInput("all cells excluded"));
    }
    let mut faces = Vec::with_capacity(face_count);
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
    let mut exposed = Vec::new();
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
            match (excluded[a as usize], excluded[b as usize]) {
                (false, false) => {
                    let (mut ra, mut rb) = (root(&mut parent, a), root(&mut parent, b));
                    if ra != rb {
                        if sizes[ra as usize] < sizes[rb as usize] {
                            std::mem::swap(&mut ra, &mut rb);
                        }
                        parent[rb as usize] = ra;
                        sizes[ra as usize] += sizes[rb as usize];
                        witness.push([a, b]);
                    }
                }
                (false, true) | (true, false) => {
                    if exposed.len() >= maximum_exposed_faces {
                        return Err(Error::ResourceLimit("exclusion exposed faces"));
                    }
                    let (active_cell, excluded_cell) =
                        if excluded[a as usize] { (b, a) } else { (a, b) };
                    exposed.push(ExposedFace {
                        vertices: faces[start].vertices,
                        active_cell,
                        excluded_cell,
                    });
                }
                (true, true) => {}
            }
        } else if end - start != 1 {
            return Err(Error::InvalidInput("nonmanifold exclusion graph"));
        }
        start = end;
    }
    drop(faces);
    let mut roots = BTreeMap::new();
    let mut components = Vec::<Component>::new();
    let mut mapping = vec![None; count];
    for (i, slot) in mapping.iter_mut().enumerate() {
        if i & 4095 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        if excluded[i] {
            continue;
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
        *slot = Some(id);
        components[id].cells += 1;
    }
    let mut touches = BTreeMap::<(usize, u32), usize>::new();
    let mut lost = BTreeMap::<u32, usize>::new();
    let mut excluded_boundary_faces = 0;
    for (i, (face, label)) in mesh.boundary_faces().iter().zip(labels).enumerate() {
        if i & 4095 == 0 && cancelled() {
            return Err(Error::Cancelled);
        }
        let owner = face.cell() as usize;
        if excluded[owner] {
            excluded_boundary_faces += 1;
            if let FaceLabel::Port(id) = label {
                *lost.entry(*id).or_default() += 1;
            }
        } else if let FaceLabel::Port(id) = label {
            *touches
                .entry((mapping[owner].expect("active owner"), *id))
                .or_default() += 1;
        }
    }
    let mut ports: BTreeMap<u32, Port> = declared
        .into_iter()
        .map(|id| {
            (
                id,
                Port {
                    port_id: id,
                    components: vec![],
                    faces: 0,
                },
            )
        })
        .collect();
    for ((component, id), faces) in touches {
        components[component]
            .ports
            .push(PortTouch { port_id: id, faces });
        let p = ports.get_mut(&id).expect("declared port");
        p.components.push(component);
        p.faces += faces;
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    Ok(ExclusionGraph {
        component_by_cell: mapping,
        components,
        ports: ports.into_values().collect(),
        exposed_faces: exposed,
        excluded_boundary_faces,
        excluded_port_faces: lost,
        witness_edges: witness,
    })
}
