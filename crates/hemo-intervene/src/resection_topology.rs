//! Clip known branch paths by a set of halfspaces, retaining explicit ancestry.
//! Mesh clipping/capping, wall clearance, boundary conditions and publication
//! are separate operations. Interpolated radii are not new wall measurements.
use crate::correspondence::{BranchCorrespondence, BranchPiece};
use crate::graph_topology::components;
use hemo_core::{Error, Result, error::positive};
use hemo_geom::{
    centerline::{Branch, CenterlineGraph, CenterlineNode},
    surface_ops::ClipPlane,
};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug, Clone, Copy)]
pub struct ResectionTopologyOptions {
    /// Ambiguity/contact tolerance; does not expand the retained halfspace.
    pub tolerance_m: f64,
    pub minimum_piece_length_m: f64,
    /// Bounds both the input and output graph sizes.
    pub maximum_nodes: usize,
    pub maximum_branches: usize,
    pub maximum_planes: usize,
    /// Number of signed plane-distance evaluations, not a time bound.
    pub maximum_plane_tests: usize,
}
impl Default for ResectionTopologyOptions {
    fn default() -> Self {
        Self {
            tolerance_m: 1e-9,
            minimum_piece_length_m: 1e-6,
            maximum_nodes: 1_000_000,
            maximum_branches: 100_000,
            maximum_planes: 64,
            maximum_plane_tests: 20_000_000,
        }
    }
}
#[derive(Debug, Clone, serde::Serialize)]
pub struct CutTerminal {
    pub branch_id: u32,
    pub at_end: bool,
    pub node: usize,
    pub source_branch_id: u32,
    pub source_normalized_s: f64,
    /// Indices in the supplied plane array. More than one means an intersection
    /// of cut planes; the geometry caller must resolve its cap correspondence.
    pub planes: Vec<usize>,
}
#[derive(Debug, Clone, serde::Serialize)]
pub struct ResectionTopologyDiagnostics {
    pub plane_tests: usize,
    pub removed_branches: usize,
    pub retained_pieces: usize,
    pub cut_terminals: usize,
    pub components: usize,
    pub source_length_m: f64,
    pub retained_length_m: f64,
}
pub struct ResectionTopology {
    pub graph: CenterlineGraph,
    pub correspondence: BranchCorrespondence,
    pub cut_terminals: Vec<CutTerminal>,
    /// Every retained component, with sorted branch IDs. No implicit choice of
    /// a largest/inflow component and no automatic new boundary conditions.
    pub components: Vec<Vec<u32>>,
    pub diagnostics: ResectionTopologyDiagnostics,
}
struct Budget {
    used: usize,
    maximum: usize,
}
impl Budget {
    fn distance(&mut self, plane: ClipPlane, node: CenterlineNode) -> Result<f64> {
        if self.used >= self.maximum {
            return Err(Error::ResourceLimit("resection plane tests"));
        }
        self.used += 1;
        Ok(plane.signed_distance_m(node.position_m))
    }
}
#[derive(Clone, Copy)]
struct Sample {
    value: CenterlineNode,
    original: Option<usize>,
}
struct Piece {
    start: f64,
    end: f64,
    samples: Vec<Sample>,
}

/// Retain the intersection of the planes' nonpositive halfspaces. A branch can
/// disappear or produce several disjoint pieces. The first retained piece keeps
/// its ID; further pieces use lowest unused IDs in source-ID/arc order. Even
/// removed source IDs remain reserved. Original junctions are shared exactly.
///
/// Cuts through existing branch endpoints, retained coplanar edges, interior
/// tangencies and undersized pieces are rejected. Empty output is an error.
/// This operates on prescribed paths; it neither extracts new centerlines nor
/// proves that the graph and a separately clipped surface have matching topology.
pub fn clip_topology(
    source: &CenterlineGraph,
    planes: &[ClipPlane],
    options: ResectionTopologyOptions,
) -> Result<ResectionTopology> {
    positive(options.tolerance_m, "resection tolerance")?;
    positive(options.minimum_piece_length_m, "minimum resection piece")?;
    if options.minimum_piece_length_m <= 2.0 * options.tolerance_m
        || !(2..=1_000_000).contains(&options.maximum_nodes)
        || !(1..=100_000).contains(&options.maximum_branches)
        || !(1..=64).contains(&options.maximum_planes)
        || options.maximum_plane_tests == 0
    {
        return Err(Error::InvalidInput("invalid resection topology options"));
    }
    if planes.is_empty() {
        return Err(Error::InvalidInput("resection requires a cut plane"));
    }
    if planes.len() > options.maximum_planes
        || source.nodes().len() > options.maximum_nodes
        || source.branches().len() > options.maximum_branches
    {
        return Err(Error::ResourceLimit("resection topology size"));
    }
    let mut budget = Budget {
        used: 0,
        maximum: options.maximum_plane_tests,
    };
    let endpoints: BTreeSet<_> = source
        .branches()
        .iter()
        .flat_map(|b| [b.nodes[0], *b.nodes.last().expect("branch")])
        .collect();
    for node in endpoints {
        let mut inside = true;
        let mut touches = false;
        for &plane in planes {
            let d = budget.distance(plane, source.nodes()[node])?;
            inside &= d <= options.tolerance_m;
            touches |= d.abs() <= options.tolerance_m;
        }
        if inside && touches {
            return Err(Error::InvalidInput(
                "cut plane meets an existing branch endpoint",
            ));
        }
    }
    let mut used_ids: BTreeSet<_> = source.branches().iter().map(|b| b.id).collect();
    let mut next_id = 0u32;
    let mut original_nodes = BTreeMap::new();
    let mut nodes = Vec::new();
    let mut branches = Vec::new();
    let mut ancestry = BTreeMap::new();
    let mut terminals = Vec::new();
    let mut source_length_m = 0.0;
    let ordered: BTreeMap<_, _> = source.branches().iter().map(|b| (b.id, b)).collect();
    for (&id, branch) in &ordered {
        let length: f64 = branch
            .nodes
            .windows(2)
            .map(|e| (source.nodes()[e[1]].position_m - source.nodes()[e[0]].position_m).norm())
            .sum();
        source_length_m += length;
        let pieces = clip_branch(source, branch, planes, options, &mut budget)?;
        let mut mapping = Vec::new();
        for (i, piece) in pieces.into_iter().enumerate() {
            if piece.end - piece.start < options.minimum_piece_length_m {
                return Err(Error::InvalidInput("retained branch piece is too short"));
            }
            if branches.len() >= options.maximum_branches {
                return Err(Error::ResourceLimit("resection branch count"));
            }
            let branch_id = if i == 0 {
                id
            } else {
                while used_ids.contains(&next_id) {
                    next_id = next_id
                        .checked_add(1)
                        .ok_or(Error::ResourceLimit("resection branch IDs exhausted"))?;
                }
                used_ids.insert(next_id);
                next_id
            };
            let mut members = Vec::new();
            for sample in piece.samples {
                let node = if let Some(existing) = sample
                    .original
                    .and_then(|n| original_nodes.get(&n).copied())
                {
                    existing
                } else {
                    if nodes.len() >= options.maximum_nodes {
                        return Err(Error::ResourceLimit("resection node count"));
                    }
                    let n = nodes.len();
                    nodes.push(sample.value);
                    if let Some(old) = sample.original {
                        original_nodes.insert(old, n);
                    }
                    n
                };
                members.push(node);
            }
            for (at_end, distance, node) in [
                (false, piece.start, members[0]),
                (true, piece.end, *members.last().expect("piece")),
            ] {
                if (at_end && distance < length) || (!at_end && distance > 0.0) {
                    let mut cuts = Vec::new();
                    for (index, &plane) in planes.iter().enumerate() {
                        if budget.distance(plane, nodes[node])?.abs() <= options.tolerance_m {
                            cuts.push(index);
                        }
                    }
                    if cuts.is_empty() {
                        return Err(Error::Numerical("cut terminal misses its plane"));
                    }
                    terminals.push(CutTerminal {
                        branch_id,
                        at_end,
                        node,
                        source_branch_id: id,
                        source_normalized_s: distance / length,
                        planes: cuts,
                    });
                }
            }
            mapping.push(BranchPiece {
                source_branch_id: id,
                source_start_s: piece.start / length,
                source_end_s: piece.end / length,
                branch_id,
            });
            branches.push(Branch {
                id: branch_id,
                nodes: members,
            });
        }
        ancestry.insert(id, mapping);
    }
    let graph = CenterlineGraph::new(nodes, branches)?;
    let (components, degree) = components(&graph);
    for (node, &d) in graph.nodes().iter().zip(&degree) {
        for &plane in planes {
            let distance = budget.distance(plane, *node)?;
            if distance > options.tolerance_m {
                return Err(Error::Numerical("retained node outside cut halfspaces"));
            }
            if d != 1 && distance.abs() <= options.tolerance_m {
                return Err(Error::InvalidInput(
                    "retained centerline touches a cut internally",
                ));
            }
        }
    }
    let retained_length_m = graph
        .branches()
        .iter()
        .flat_map(|b| b.nodes.windows(2))
        .map(|e| (graph.nodes()[e[1]].position_m - graph.nodes()[e[0]].position_m).norm())
        .sum();
    let diagnostics = ResectionTopologyDiagnostics {
        plane_tests: budget.used,
        removed_branches: ancestry.values().filter(|p| p.is_empty()).count(),
        retained_pieces: graph.branches().len(),
        cut_terminals: terminals.len(),
        components: components.len(),
        source_length_m,
        retained_length_m,
    };
    Ok(ResectionTopology {
        graph,
        correspondence: BranchCorrespondence { pieces: ancestry },
        cut_terminals: terminals,
        components,
        diagnostics,
    })
}

fn clip_branch(
    source: &CenterlineGraph,
    branch: &Branch,
    planes: &[ClipPlane],
    options: ResectionTopologyOptions,
    budget: &mut Budget,
) -> Result<Vec<Piece>> {
    let mut pieces: Vec<Piece> = Vec::new();
    let mut arc = 0.0;
    let mut sample_count = 0usize;
    for edge in branch.nodes.windows(2) {
        let a = source.nodes()[edge[0]];
        let b = source.nodes()[edge[1]];
        let length = (b.position_m - a.position_m).norm();
        let end_arc = arc + length;
        let (mut low, mut high): (f64, f64) = (0.0, 1.0);
        let mut coplanar = false;
        for &plane in planes {
            let da = budget.distance(plane, a)?;
            let db = budget.distance(plane, b)?;
            coplanar |= da.abs() <= options.tolerance_m && db.abs() <= options.tolerance_m;
            if da > 0.0 && db > 0.0 {
                high = -1.0;
                break;
            }
            if (da > 0.0) != (db > 0.0) {
                let t = (da / (da - db)).clamp(0.0, 1.0);
                if da > 0.0 {
                    low = low.max(t);
                } else {
                    high = high.min(t);
                }
            }
        }
        if low < high {
            if coplanar {
                return Err(Error::InvalidInput(
                    "retained branch segment lies on a cut plane",
                ));
            }
            let sample = |t| {
                if t == 0.0 {
                    Sample {
                        value: a,
                        original: Some(edge[0]),
                    }
                } else if t == 1.0 {
                    Sample {
                        value: b,
                        original: Some(edge[1]),
                    }
                } else {
                    Sample {
                        value: CenterlineNode {
                            position_m: a.position_m + (b.position_m - a.position_m) * t,
                            radius_m: a.radius_m * (1.0 - t) + b.radius_m * t,
                        },
                        original: None,
                    }
                }
            };
            let start = if low == 0.0 { arc } else { arc + length * low };
            let end = if high == 1.0 {
                end_arc
            } else {
                arc + length * high
            };
            // Only an unchanged shared source vertex can join consecutive edges.
            let joins = low == 0.0
                && pieces.last().is_some_and(|p| {
                    p.end == arc
                        && p.samples
                            .last()
                            .is_some_and(|s| s.original == Some(edge[0]))
                });
            sample_count = sample_count
                .checked_add(if joins { 1 } else { 2 })
                .ok_or(Error::ResourceLimit("resection temporary samples"))?;
            if sample_count > options.maximum_nodes {
                return Err(Error::ResourceLimit("resection temporary samples"));
            }
            if joins {
                let p = pieces.last_mut().expect("joined piece");
                p.end = end;
                p.samples.push(sample(high));
            } else {
                if pieces.len() >= options.maximum_branches {
                    return Err(Error::ResourceLimit("resection pieces"));
                }
                pieces.push(Piece {
                    start,
                    end,
                    samples: vec![sample(low), sample(high)],
                });
            }
        }
        arc = end_arc;
    }
    Ok(pieces)
}
