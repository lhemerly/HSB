//! Match artificial boundary patches to graph terminals and closed shells to
//! graph components/cycles. Separate from clipping, grafting and revision state.
//! Callers must first validate the lumen embedding and graph containment (for
//! example with `refit_lumen`); this module checks their correspondence.
use crate::graph_topology::components;
use hemo_core::{Error, Result, error::positive};
use hemo_geom::{
    SurfaceIndex,
    centerline::CenterlineGraph,
    lumen::{BoundaryPatch, LumenSurface},
    surface_ops::connected_components,
};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug, Clone, Copy)]
pub struct LumenBindingOptions {
    pub matching_tolerance_m: f64,
    pub maximum_boundary_patches: usize,
    /// Four units per face, graph memberships, indexed queries and rim tests.
    /// This is a work score, not a time bound.
    pub maximum_correspondence_work: usize,
}
impl Default for LumenBindingOptions {
    fn default() -> Self {
        Self {
            matching_tolerance_m: 1e-8,
            maximum_boundary_patches: 100_000,
            maximum_correspondence_work: 20_000_000,
        }
    }
}

pub struct LumenBinding {
    pub patches: Vec<BoundaryPatch>,
    pub terminals: Vec<TerminalBinding>,
    pub correspondence_work: usize,
}

/// Each cap must have exactly one graph terminal, each closed shell exactly
/// one graph component, and each shell handle exactly one graph cycle.
pub fn bind_lumen(
    lumen: &LumenSurface,
    graph: &CenterlineGraph,
    options: LumenBindingOptions,
) -> Result<LumenBinding> {
    positive(options.matching_tolerance_m, "lumen matching tolerance")?;
    if !(1..=100_000).contains(&options.maximum_boundary_patches)
        || options.maximum_correspondence_work == 0
    {
        return Err(Error::InvalidInput("invalid lumen correspondence options"));
    }
    let mut work = Budget {
        used: 0,
        maximum: options.maximum_correspondence_work,
    };
    let (patches, terminals) = bind_boundaries(lumen, graph, options, &mut work)?;
    Ok(LumenBinding {
        patches,
        terminals,
        correspondence_work: work.used,
    })
}

#[derive(Debug, Clone, serde::Serialize)]
pub struct TerminalBinding {
    pub branch_id: u32,
    pub at_end: bool,
    pub node: usize,
    pub patch: usize,
}
pub(crate) struct Budget {
    pub(crate) used: usize,
    pub(crate) maximum: usize,
}
impl Budget {
    fn charge(&mut self, amount: usize) -> Result<()> {
        self.used = self
            .used
            .checked_add(amount)
            .ok_or(Error::ResourceLimit("lumen correspondence work"))?;
        if self.used > self.maximum {
            return Err(Error::ResourceLimit("lumen correspondence work"));
        }
        Ok(())
    }
}

pub(crate) fn bind_boundaries(
    lumen: &LumenSurface,
    graph: &CenterlineGraph,
    options: LumenBindingOptions,
    work: &mut Budget,
) -> Result<(Vec<BoundaryPatch>, Vec<TerminalBinding>)> {
    let solid = lumen.solid();
    let mesh = solid.mesh();
    work.charge(mesh.triangles().len().saturating_mul(4))?;
    let patches = lumen.boundary_patches();
    if patches.is_empty() {
        return Err(Error::InvalidInput(
            "lumen has no terminal boundary patches",
        ));
    }
    if patches.len() > options.maximum_boundary_patches {
        return Err(Error::ResourceLimit("lumen boundary patches"));
    }
    let mut face_patch = vec![None; mesh.triangles().len()];
    for (i, p) in patches.iter().enumerate() {
        for &face in &p.faces {
            face_patch[face] = Some(i);
        }
    }
    let cap_faces: Vec<_> = face_patch
        .iter()
        .enumerate()
        .filter_map(|(f, p)| p.map(|_| f))
        .collect();
    let cap_mesh = lumen.select_faces(&cap_faces)?;
    let caps = SurfaceIndex::new(&cap_mesh);
    let shell_components = connected_components(solid);
    let mut face_component = vec![usize::MAX; mesh.triangles().len()];
    let mut handles = Vec::new();
    for (i, faces) in shell_components.iter().enumerate() {
        let origin = mesh.triangle_points(faces[0]).expect("component")[0];
        let mut volume = 0.0;
        let mut vertices = BTreeSet::new();
        for &f in faces {
            vertices.extend(mesh.triangles()[f]);
            face_component[f] = i;
            let [a, b, c] = mesh.triangle_points(f).expect("face").map(|p| p - origin);
            volume += a.dot(&b.cross(&c)) / 6.0;
        }
        if volume <= 0.0 {
            return Err(Error::Unsupported(
                "lumen graph cannot represent nested cavity shells",
            ));
        }
        let euler = vertices.len() as i64 - faces.len() as i64 / 2;
        if euler > 2 || (2 - euler) % 2 != 0 {
            return Err(Error::InvalidInput(
                "invalid closed lumen Euler characteristic",
            ));
        }
        handles.push(((2 - euler) / 2) as usize);
    }
    let edge_count: usize = graph.branches().iter().map(|b| b.nodes.len() - 1).sum();
    work.charge(
        graph
            .nodes()
            .len()
            .saturating_add(edge_count.saturating_mul(2)),
    )?;
    let (graph_components, degree) = components(graph);
    if graph_components.len() != shell_components.len() {
        return Err(Error::InvalidInput(
            "retained mesh and graph component counts disagree",
        ));
    }
    let mut branch_component = BTreeMap::new();
    for (i, ids) in graph_components.iter().enumerate() {
        for id in ids {
            branch_component.insert(id, i);
        }
    }
    let mut node_component = vec![usize::MAX; graph.nodes().len()];
    for b in graph.branches() {
        for &n in &b.nodes {
            node_component[n] = branch_component[&b.id];
        }
    }
    let index = SurfaceIndex::new(mesh);
    let mut forward = BTreeMap::new();
    let mut reverse = BTreeMap::new();
    for (i, node) in graph.nodes().iter().enumerate() {
        work.charge(1)?;
        let surface_component = face_component[index.closest_point(node.position_m)?.face];
        let graph_component = node_component[i];
        if forward
            .insert(graph_component, surface_component)
            .is_some_and(|old| old != surface_component)
            || reverse
                .insert(surface_component, graph_component)
                .is_some_and(|old| old != graph_component)
        {
            return Err(Error::InvalidInput(
                "mesh and graph components lack one-to-one correspondence",
            ));
        }
    }
    let mut nodes_per_component = vec![0usize; graph_components.len()];
    let mut edges_per_component = vec![0usize; graph_components.len()];
    for &c in &node_component {
        nodes_per_component[c] += 1;
    }
    for b in graph.branches() {
        edges_per_component[branch_component[&b.id]] += b.nodes.len() - 1;
    }
    for (&g, &s) in &forward {
        let cycles = edges_per_component[g] + 1 - nodes_per_component[g];
        if cycles != handles[s] {
            return Err(Error::InvalidInput(
                "mesh handle count and graph cycle rank disagree",
            ));
        }
    }
    let mut bindings = Vec::new();
    let mut used = BTreeSet::new();
    for b in graph.branches() {
        for (at_end, node) in [
            (false, b.nodes[0]),
            (true, *b.nodes.last().expect("branch")),
        ] {
            if degree[node] != 1 {
                continue;
            }
            work.charge(1)?;
            let position = graph.nodes()[node].position_m;
            let closest = caps.closest_point(position)?;
            if closest.distance_m > options.matching_tolerance_m {
                return Err(Error::InvalidInput(
                    "graph terminal misses every boundary cap",
                ));
            }
            let patch = face_patch[cap_faces[closest.face]].expect("cap face");
            for edge in &patches[patch].rim_edges {
                work.charge(1)?;
                let [a, b] = edge.map(|n| mesh.vertices()[n as usize]);
                let delta = b - a;
                let s = ((position - a).dot(&delta) / delta.norm_squared()).clamp(0.0, 1.0);
                if (position - (a + delta * s)).norm() <= options.matching_tolerance_m {
                    return Err(Error::InvalidInput(
                        "graph terminal touches a boundary patch rim",
                    ));
                }
            }
            if !used.insert(patch) {
                return Err(Error::InvalidInput(
                    "multiple terminals share a boundary cap",
                ));
            }
            bindings.push(TerminalBinding {
                branch_id: b.id,
                at_end,
                node,
                patch,
            });
        }
    }
    if used.len() != patches.len() {
        return Err(Error::InvalidInput("boundary cap has no graph terminal"));
    }
    bindings.sort_by_key(|b| (b.branch_id, b.at_end));
    Ok((patches, bindings))
}
