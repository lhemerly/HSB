//! Explicit branch splitting and path insertion for a prescribed graft.
//! This module handles graph correspondence only; lumen containment, radius
//! measurement, wall assignment and revision publication belong to its caller.
use crate::graft::LandingSite;
use hemo_core::{Error, Result, error::positive};
use hemo_geom::centerline::{Branch, CenterlineGraph, CenterlineNode};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug, Clone, Copy)]
pub struct GraftTopologyOptions {
    /// Snap a landing to an existing host sample within this physical distance.
    /// Effective coordinates are returned explicitly; supplied path endpoints
    /// must also match their final attachment positions within this tolerance.
    pub endpoint_tolerance_m: f64,
    pub minimum_piece_length_m: f64,
    pub maximum_nodes: usize,
    pub maximum_branches: usize,
}
impl Default for GraftTopologyOptions {
    fn default() -> Self {
        Self {
            endpoint_tolerance_m: 1e-9,
            minimum_piece_length_m: 1e-6,
            maximum_nodes: 1_000_000,
            maximum_branches: 100_000,
        }
    }
}

pub use crate::correspondence::{BranchCorrespondence, BranchPiece, MappedInterval};

pub struct GraftTopology {
    pub graph: CenterlineGraph,
    pub graft_branch_id: u32,
    pub correspondence: BranchCorrespondence,
    /// Host node indices, in proximal/distal input order.
    pub attachment_nodes: [usize; 2],
    /// Coordinates after any explicitly tolerance-bounded sample snapping.
    pub effective_sites: [LandingSite; 2],
    /// True joins two components; false adds a cycle within one component.
    pub joins_components: bool,
}

/// Add a path between distinct nonterminal sites, retaining all host components.
/// Existing host nodes and radii remain intact. Each split branch's first piece
/// keeps its ID; subsequent pieces and the graft use the lowest unused IDs in
/// source-ID order. Thus vector ordering does not determine branch identity.
///
/// Path endpoints are replaced by the shared host nodes, including their host
/// radii. Interior path radii are supplied explicitly. This is a graph operation,
/// not a claim that the path lies inside a surface or is a medial centerline.
pub fn attach_graft(
    host: &CenterlineGraph,
    sites: [LandingSite; 2],
    path: &[CenterlineNode],
    options: GraftTopologyOptions,
) -> Result<GraftTopology> {
    positive(options.endpoint_tolerance_m, "graft endpoint tolerance")?;
    positive(
        options.minimum_piece_length_m,
        "minimum split branch length",
    )?;
    if options.minimum_piece_length_m <= 2.0 * options.endpoint_tolerance_m
        || !(2..=1_000_000).contains(&options.maximum_nodes)
        || !(1..=100_000).contains(&options.maximum_branches)
    {
        return Err(Error::InvalidInput("invalid graft topology options"));
    }
    if path.len() < 2 {
        return Err(Error::InvalidInput("graft path needs two endpoints"));
    }
    // Admission before copying graph/path data. At most two new host samples
    // are needed; the exact output sizes are checked below instead of rejecting
    // cases whose landings reuse existing samples.
    if host.nodes().len().saturating_add(path.len() - 2) > options.maximum_nodes
        || host.branches().len().saturating_add(1) > options.maximum_branches
    {
        return Err(Error::ResourceLimit("graft topology size"));
    }
    for node in path {
        positive(node.radius_m, "graft path radius")?;
        if node
            .position_m
            .iter()
            .any(|x| !x.is_finite() || x.abs() > 1e6)
        {
            return Err(Error::InvalidInput("invalid graft path coordinate"));
        }
    }
    let (degree, component) = component_degrees(host);
    let mut nodes = host.nodes().to_vec();
    let mut effective_sites = sites;
    let mut attachment_nodes = [usize::MAX; 2];
    let mut used_ids = host
        .branches()
        .iter()
        .map(|b| b.id)
        .collect::<BTreeSet<_>>();
    let mut next_id = 0;
    let mut branches = Vec::new();
    let mut pieces = BTreeMap::new();
    let ordered = host
        .branches()
        .iter()
        .map(|b| (b.id, b))
        .collect::<BTreeMap<_, _>>();
    for site in sites {
        host.sample(site.branch_id, site.normalized_s)?;
    }
    for (&id, branch) in &ordered {
        let length = host.branch_length_m(id)?;
        let mut distances = vec![0.0];
        for pair in branch.nodes.windows(2) {
            distances.push(
                distances.last().expect("initial distance")
                    + (nodes[pair[1]].position_m - nodes[pair[0]].position_m).norm(),
            );
        }
        let mut cuts = Vec::new();
        for i in 0..2 {
            if sites[i].branch_id != id {
                continue;
            }
            let distance = sites[i].normalized_s * length;
            let nearest = distances
                .iter()
                .enumerate()
                .min_by(|a, b| (a.1 - distance).abs().total_cmp(&(b.1 - distance).abs()))
                .expect("nonempty branch");
            let (s, node) = if (*nearest.1 - distance).abs() <= options.endpoint_tolerance_m {
                (*nearest.1 / length, branch.nodes[nearest.0])
            } else {
                let node = nodes.len();
                if node >= options.maximum_nodes {
                    return Err(Error::ResourceLimit("graft topology nodes"));
                }
                nodes.push(host.sample(id, sites[i].normalized_s)?);
                (sites[i].normalized_s, node)
            };
            if node < degree.len() && degree[node] == 1 {
                return Err(Error::InvalidInput(
                    "graft cannot consume an external terminal",
                ));
            }
            attachment_nodes[i] = node;
            effective_sites[i].normalized_s = s;
            if s > 0.0 && s < 1.0 {
                cuts.push((s, node));
            }
        }
        cuts.sort_by(|a, b| a.0.total_cmp(&b.0));
        if cuts
            .windows(2)
            .any(|p| (p[1].0 - p[0].0) * length < options.minimum_piece_length_m)
        {
            return Err(Error::InvalidInput("graft landing sites are too close"));
        }
        let mut boundaries = vec![(0.0, branch.nodes[0])];
        boundaries.extend(cuts);
        boundaries.push((1.0, *branch.nodes.last().expect("branch endpoints")));
        let mut ancestry = Vec::new();
        for (index, pair) in boundaries.windows(2).enumerate() {
            if boundaries.len() > 2
                && (pair[1].0 - pair[0].0) * length < options.minimum_piece_length_m
            {
                return Err(Error::InvalidInput("split branch is too short"));
            }
            let new_id = if index == 0 {
                id
            } else {
                allocate_id(&mut used_ids, &mut next_id)?
            };
            let mut members = vec![pair[0].1];
            for (&node, &distance) in branch.nodes.iter().zip(&distances) {
                let s = distance / length;
                if s > pair[0].0 && s < pair[1].0 {
                    members.push(node);
                }
            }
            members.push(pair[1].1);
            branches.push(Branch {
                id: new_id,
                nodes: members,
            });
            ancestry.push(BranchPiece {
                source_branch_id: id,
                source_start_s: pair[0].0,
                source_end_s: pair[1].0,
                branch_id: new_id,
            });
        }
        pieces.insert(id, ancestry);
    }
    if attachment_nodes[0] == attachment_nodes[1]
        || (nodes[attachment_nodes[0]].position_m - nodes[attachment_nodes[1]].position_m).norm()
            <= options.endpoint_tolerance_m
    {
        return Err(Error::InvalidInput("graft needs distinct attachment nodes"));
    }
    for (node, endpoint) in attachment_nodes
        .iter()
        .zip([&path[0], path.last().expect("path endpoint")])
    {
        if (nodes[*node].position_m - endpoint.position_m).norm() > options.endpoint_tolerance_m {
            return Err(Error::InvalidInput(
                "graft path endpoint does not match landing site",
            ));
        }
    }
    if nodes.len().saturating_add(path.len() - 2) > options.maximum_nodes
        || branches.len().saturating_add(1) > options.maximum_branches
    {
        return Err(Error::ResourceLimit("graft topology size"));
    }
    let mut graft_nodes = vec![attachment_nodes[0]];
    for &node in &path[1..path.len() - 1] {
        graft_nodes.push(nodes.len());
        nodes.push(node);
    }
    graft_nodes.push(attachment_nodes[1]);
    let graft_branch_id = allocate_id(&mut used_ids, &mut next_id)?;
    branches.push(Branch {
        id: graft_branch_id,
        nodes: graft_nodes,
    });
    let graph = CenterlineGraph::new(nodes, branches)?;
    let site_components = sites.map(|site| {
        component[host
            .branches()
            .iter()
            .find(|b| b.id == site.branch_id)
            .expect("validated site")
            .nodes[0]]
    });
    let joins_components = site_components[0] != site_components[1];
    Ok(GraftTopology {
        graph,
        graft_branch_id,
        correspondence: BranchCorrespondence { pieces },
        attachment_nodes,
        effective_sites,
        joins_components,
    })
}

fn allocate_id(used: &mut BTreeSet<u32>, next: &mut u32) -> Result<u32> {
    while used.contains(next) {
        *next = next
            .checked_add(1)
            .ok_or(Error::ResourceLimit("branch IDs exhausted"))?;
    }
    let id = *next;
    used.insert(id);
    Ok(id)
}

fn component_degrees(graph: &CenterlineGraph) -> (Vec<usize>, Vec<usize>) {
    let mut neighbors = vec![Vec::new(); graph.nodes().len()];
    for branch in graph.branches() {
        for pair in branch.nodes.windows(2) {
            neighbors[pair[0]].push(pair[1]);
            neighbors[pair[1]].push(pair[0]);
        }
    }
    let mut component = vec![usize::MAX; neighbors.len()];
    for start in 0..neighbors.len() {
        if component[start] != usize::MAX {
            continue;
        }
        let mut pending = vec![start];
        while let Some(node) = pending.pop() {
            if component[node] == usize::MAX {
                component[node] = start;
                pending.extend(neighbors[node].iter().copied());
            }
        }
    }
    (neighbors.iter().map(Vec::len).collect(), component)
}
