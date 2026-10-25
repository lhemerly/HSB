//! Refresh supplied branch topology on a newly constructed interior Voronoi
//! diagram. Junction positions are fixed physical anchors. Branch interiors
//! use disjoint nearest-reference-branch regions; this is guided extraction,
//! not discovery of anatomical labels or previously unknown connections.
use super::{
    CenterlineOptions, Edge, ExtractionStats, Lumen, TerminalSeed, VoronoiDiagram, delaunay,
    interior_diagram, paths, seed_node,
};
use crate::{
    HalfEdgeMesh, Point3, PointIndex, SurfaceIndex, TriangleMesh,
    centerline::{Branch, CenterlineGraph, CenterlineNode},
    centerline_index::CenterlineIndex,
    centerline_refit::{
        RefitDiagnostics, RefitOptions, RefitResult, refit_clearances, refit_lumen,
    },
    lumen::LumenSurface,
    surface_ops::{cap_boundaries, connected_components},
};
use hemo_core::{Error, Result, error::positive};
use std::collections::{BTreeMap, BTreeSet, BinaryHeap};

#[derive(Debug, Clone, Copy)]
pub struct TopologyRefreshOptions {
    /// Maximum node-to-reference-branch distance, including seed connectors.
    /// This is a search corridor, not a claimed whole-curve Hausdorff bound.
    pub maximum_deviation_m: f64,
    pub maximum_branches: usize,
    /// Conservative reference-segment/query score, not wall time.
    pub maximum_projection_work: u64,
    /// Candidate scans and traversed adjacency entries across all branches.
    pub maximum_search_work: usize,
    /// Segment pairs visited by the final embedding sweep.
    pub maximum_embedding_work: usize,
    pub validation: RefitOptions,
}
impl Default for TopologyRefreshOptions {
    fn default() -> Self {
        Self {
            maximum_deviation_m: 0.005,
            maximum_branches: 4096,
            maximum_projection_work: 2_000_000_000,
            maximum_search_work: 20_000_000,
            maximum_embedding_work: 20_000_000,
            validation: Default::default(),
        }
    }
}
#[derive(Debug, Clone, serde::Serialize)]
pub struct TopologyRefreshDiagnostics {
    pub extraction: ExtractionStats,
    pub branches: usize,
    pub anchored_junctions: usize,
    pub maximum_sample_deviation_m: f64,
    /// Reverse sampled coverage, so a path cannot omit distant guide samples.
    pub maximum_guide_sample_distance_m: f64,
    pub projection_work: u64,
    pub search_work: usize,
    pub embedding_work: usize,
    pub validation: RefitDiagnostics,
}
pub struct TopologyRefresh {
    pub graph: CenterlineGraph,
    /// Old endpoint-node index -> new endpoint-node index. Branch IDs and their
    /// start/end orientation are unchanged; interior sample indices may change.
    pub junctions: BTreeMap<usize, usize>,
    pub voronoi: VoronoiDiagram,
    pub diagnostics: TopologyRefreshDiagnostics,
}

struct Budget {
    used: usize,
    limit: usize,
    name: &'static str,
}
impl Budget {
    fn charge(&mut self, n: usize) -> Result<()> {
        self.used = self
            .used
            .checked_add(n)
            .ok_or(Error::ResourceLimit(self.name))?;
        if self.used > self.limit {
            return Err(Error::ResourceLimit(self.name));
        }
        Ok(())
    }
}

pub(super) fn refresh(
    surface: &HalfEdgeMesh,
    reference: &CenterlineGraph,
    extraction: CenterlineOptions,
    options: TopologyRefreshOptions,
) -> Result<TopologyRefresh> {
    validate(
        surface.mesh().vertices().len(),
        reference,
        extraction,
        options,
    )?;
    if connected_components(surface).len() != 1 {
        return Err(Error::InvalidInput(
            "centerline refresh requires a connected surface",
        ));
    }
    let capped = cap_boundaries(surface, extraction.caps)?;
    refresh_parts(
        surface.mesh().vertices(),
        &capped,
        surface.mesh(),
        reference,
        extraction,
        options,
        |graph, controls| refit_clearances(surface, graph, controls),
    )
}

pub(super) fn refresh_lumen(
    tagged: &LumenSurface,
    reference: &CenterlineGraph,
    extraction: CenterlineOptions,
    options: TopologyRefreshOptions,
) -> Result<TopologyRefresh> {
    validate(
        tagged.solid().mesh().vertices().len(),
        reference,
        extraction,
        options,
    )?;
    let wall = tagged.wall_mesh()?;
    refresh_parts(
        wall.vertices(),
        tagged.solid(),
        &wall,
        reference,
        extraction,
        options,
        |graph, controls| refit_lumen(tagged, graph, controls),
    )
}

fn validate(
    point_count: usize,
    reference: &CenterlineGraph,
    extraction: CenterlineOptions,
    options: TopologyRefreshOptions,
) -> Result<()> {
    extraction.validate()?;
    positive(
        options.maximum_deviation_m,
        "topology refresh search corridor",
    )?;
    if reference.branches().len() > options.maximum_branches.min(100_000)
        || options.maximum_projection_work == 0
        || options.maximum_search_work == 0
        || options.maximum_embedding_work == 0
    {
        return Err(Error::ResourceLimit("topology refresh limits"));
    }
    if point_count > extraction.limits.surface_points.min(100_000) {
        return Err(Error::ResourceLimit("centerline surface points"));
    }
    Ok(())
}

fn refresh_parts(
    points: &[Point3<f64>],
    closed: &HalfEdgeMesh,
    wall: &TriangleMesh,
    reference: &CenterlineGraph,
    extraction: CenterlineOptions,
    options: TopologyRefreshOptions,
    check: impl FnOnce(&CenterlineGraph, RefitOptions) -> Result<RefitResult>,
) -> Result<TopologyRefresh> {
    let mut stats = ExtractionStats::default();
    let cells = delaunay::tetrahedralize(points, extraction.limits, &mut stats)?;
    let epsilon = (cells.scale * extraction.merge_relative_tolerance).max(1e-12);
    let lumen = Lumen {
        topology: closed,
        closed: SurfaceIndex::new(closed.mesh()),
        wall: SurfaceIndex::new(wall),
        minimum_radius: extraction.minimum_radius_m,
        epsilon,
    };
    let endpoints: BTreeSet<_> = reference
        .branches()
        .iter()
        .flat_map(|b| [b.nodes[0], *b.nodes.last().expect("validated branch")])
        .collect();
    let mut anchors = BTreeMap::new();
    for old in endpoints {
        anchors.insert(
            old,
            seed_node(
                closed,
                TerminalSeed::Interior(reference.nodes()[old].position_m),
                &lumen,
                extraction.caps.tolerance_m,
            )?,
        );
    }
    let (voronoi, adjacency) = interior_diagram(&cells, &lumen, extraction, &mut stats)?;
    let segments = reference
        .branches()
        .iter()
        .map(|b| (b.nodes.len() - 1) as u64)
        .sum::<u64>();
    let mut projection_work = 0u64;
    let mut project = || -> Result<()> {
        projection_work = projection_work
            .checked_add(segments.saturating_mul(2))
            .ok_or(Error::ResourceLimit("topology refresh projection work"))?;
        if projection_work > options.maximum_projection_work {
            return Err(Error::ResourceLimit("topology refresh projection work"));
        }
        Ok(())
    };
    let index = CenterlineIndex::new(reference);
    let mut owners = Vec::with_capacity(voronoi.nodes.len());
    for node in &voronoi.nodes {
        project()?;
        let (nearest, _) = index.nearest_branches(node.position_m)?;
        owners
            .push((nearest.distance_m <= options.maximum_deviation_m).then_some(nearest.branch_id));
    }
    let mut search = Budget {
        used: 0,
        limit: options.maximum_search_work,
        name: "topology refresh search work",
    };
    let mut output = Vec::new();
    let mut branches = Vec::new();
    let mut junctions = BTreeMap::new();
    let mut maximum_deviation: f64 = 0.0;
    // Stable IDs, rather than caller branch ordering, determine the output.
    let mut order: Vec<_> = reference.branches().iter().collect();
    order.sort_by_key(|b| b.id);
    for branch in order {
        let start = branch.nodes[0];
        let end = *branch.nodes.last().expect("validated branch");
        let path = branch_path(
            &voronoi.nodes,
            &adjacency,
            &owners,
            branch.id,
            [anchors[&start], anchors[&end]],
            &lumen,
            extraction,
            &mut search,
        )?;
        let samples = paths::resample(&path, &lumen, extraction)?;
        let count = samples.len();
        let mut ids = Vec::with_capacity(count);
        for (i, sample) in samples.into_iter().enumerate() {
            project()?;
            let deviation = index
                .project_on_branch(branch.id, sample.position_m)?
                .distance_m;
            if deviation > options.maximum_deviation_m {
                return Err(Error::Numerical(
                    "refreshed path leaves reference branch corridor",
                ));
            }
            maximum_deviation = maximum_deviation.max(deviation);
            let anchor = if i == 0 {
                Some(start)
            } else if i + 1 == count {
                Some(end)
            } else {
                None
            };
            if let Some(existing) = anchor.and_then(|old| junctions.get(&old).copied()) {
                ids.push(existing);
                continue;
            }
            if output.len() >= extraction.limits.output_nodes.min(1_000_000) {
                return Err(Error::ResourceLimit("centerline output nodes"));
            }
            let id = output.len();
            output.push(sample);
            ids.push(id);
            if let Some(old) = anchor {
                junctions.insert(old, id);
            }
        }
        branches.push(Branch {
            id: branch.id,
            nodes: ids,
        });
    }
    let graph = CenterlineGraph::new(output, branches)?;
    let refreshed_index = CenterlineIndex::new(&graph);
    let refreshed_segments = graph
        .branches()
        .iter()
        .map(|b| (b.nodes.len() - 1) as u64)
        .sum::<u64>();
    let mut maximum_guide_distance: f64 = 0.0;
    for branch in reference.branches() {
        for &node in &branch.nodes {
            projection_work = projection_work
                .checked_add(refreshed_segments.saturating_mul(2))
                .ok_or(Error::ResourceLimit("topology refresh projection work"))?;
            if projection_work > options.maximum_projection_work {
                return Err(Error::ResourceLimit("topology refresh projection work"));
            }
            let distance = refreshed_index
                .project_on_branch(branch.id, reference.nodes()[node].position_m)?
                .distance_m;
            if distance > options.maximum_deviation_m {
                return Err(Error::Numerical(
                    "refreshed path omits reference branch samples",
                ));
            }
            maximum_guide_distance = maximum_guide_distance.max(distance);
        }
    }
    let embedding_work = check_embedding(&graph, epsilon, options.maximum_embedding_work)?;
    let checked = check(
        &graph,
        RefitOptions {
            minimum_radius_m: extraction
                .minimum_radius_m
                .max(options.validation.minimum_radius_m),
            ..options.validation
        },
    )?;
    Ok(TopologyRefresh {
        graph: checked.graph,
        junctions,
        voronoi,
        diagnostics: TopologyRefreshDiagnostics {
            extraction: stats,
            branches: reference.branches().len(),
            anchored_junctions: anchors.len(),
            maximum_sample_deviation_m: maximum_deviation,
            maximum_guide_sample_distance_m: maximum_guide_distance,
            projection_work,
            search_work: search.used,
            embedding_work,
            validation: checked.diagnostics,
        },
    })
}

#[allow(clippy::too_many_arguments)]
fn branch_path(
    nodes: &[CenterlineNode],
    adjacency: &[Vec<Edge>],
    owners: &[Option<u32>],
    branch: u32,
    anchors: [CenterlineNode; 2],
    lumen: &Lumen<'_>,
    options: CenterlineOptions,
    work: &mut Budget,
) -> Result<Vec<CenterlineNode>> {
    work.charge(nodes.len())?;
    let candidates: Vec<_> = (0..nodes.len())
        .filter(|&i| owners[i] == Some(branch))
        .collect();
    if candidates.is_empty() {
        return Err(Error::Numerical("reference branch has no Voronoi region"));
    }
    let positions: Vec<_> = candidates.iter().map(|&i| nodes[i].position_m).collect();
    let index = PointIndex::new(&positions)?;
    let mut links = [Vec::new(), Vec::new()];
    for (end, anchor) in anchors.iter().enumerate() {
        let mut reach = f64::INFINITY;
        for near in index.nearest_k(anchor.position_m, options.terminal_neighbors)? {
            work.charge(1)?;
            if near.distance_m > reach {
                break;
            }
            let id = candidates[near.index];
            if let Some(cost) = lumen.segment(*anchor, nodes[id])? {
                if links[end].is_empty() {
                    reach = near.distance_m * 2.0 + anchor.radius_m * 0.5;
                }
                links[end].push(Edge { to: id, cost });
            }
        }
        if links[end].is_empty() {
            return Err(Error::Numerical(
                "junction cannot reach its branch Voronoi region",
            ));
        }
    }
    let mut distance = vec![f64::INFINITY; nodes.len()];
    let mut parent = vec![None; nodes.len()];
    let mut queue = BinaryHeap::new();
    for link in &links[0] {
        distance[link.to] = link.cost;
        queue.push(paths::Visit {
            node: link.to,
            cost: link.cost,
        });
    }
    while let Some(paths::Visit { node, cost }) = queue.pop() {
        work.charge(1)?;
        if cost > distance[node] {
            continue;
        }
        for edge in &adjacency[node] {
            work.charge(1)?;
            if owners[edge.to] != Some(branch) {
                continue;
            }
            let next = cost + edge.cost;
            if next < distance[edge.to] {
                distance[edge.to] = next;
                parent[edge.to] = Some(node);
                queue.push(paths::Visit {
                    node: edge.to,
                    cost: next,
                });
            }
        }
    }
    let target = links[1]
        .iter()
        .filter(|e| distance[e.to].is_finite())
        .min_by(|a, b| {
            (distance[a.to] + a.cost)
                .total_cmp(&(distance[b.to] + b.cost))
                .then(a.to.cmp(&b.to))
        })
        .ok_or(Error::Numerical(
            "Voronoi region cannot recover reference branch",
        ))?;
    let mut reverse = vec![target.to];
    while let Some(previous) = parent[*reverse.last().expect("target")] {
        work.charge(1)?;
        reverse.push(previous);
        if reverse.len() > nodes.len() {
            return Err(Error::Numerical("cyclic branch predecessor chain"));
        }
    }
    reverse.reverse();
    let mut path = vec![anchors[0]];
    for id in reverse {
        if (nodes[id].position_m - path.last().expect("anchor").position_m).norm() > lumen.epsilon {
            path.push(nodes[id]);
        }
    }
    if (anchors[1].position_m - path.last().expect("anchor").position_m).norm() <= lumen.epsilon {
        *path.last_mut().expect("anchor") = anchors[1];
    } else {
        path.push(anchors[1]);
    }
    if path.len() < 2 {
        return Err(Error::Numerical("reference branch collapsed"));
    }
    Ok(path)
}

fn point_segment(p: Point3<f64>, a: Point3<f64>, b: Point3<f64>) -> f64 {
    let edge = b - a;
    let t = ((p - a).dot(&edge) / edge.norm_squared()).clamp(0.0, 1.0);
    (p - (a + edge * t)).norm()
}
fn segment_distance(a: Point3<f64>, b: Point3<f64>, c: Point3<f64>, d: Point3<f64>) -> f64 {
    let mut best = point_segment(a, c, d)
        .min(point_segment(b, c, d))
        .min(point_segment(c, a, b))
        .min(point_segment(d, a, b));
    let u = b - a;
    let v = d - c;
    let w = a - c;
    // Cross products avoid cancellation in |u|²|v|²-(u·v)² for nearly
    // parallel crossing segments. Boundary minima were checked above.
    let cross = u.cross(&v);
    let denominator = cross.norm_squared();
    if denominator > 0.0 {
        let s = (-w).cross(&v).dot(&cross) / denominator;
        let t = (-w).cross(&u).dot(&cross) / denominator;
        if (0.0..=1.0).contains(&s) && (0.0..=1.0).contains(&t) {
            best = best.min((w + u * s - v * t).norm());
        }
    }
    best
}
fn check_embedding(graph: &CenterlineGraph, tolerance: f64, limit: usize) -> Result<usize> {
    let points = graph.nodes();
    let mut segments: Vec<_> = graph
        .branches()
        .iter()
        .flat_map(|b| b.nodes.windows(2).map(|e| [e[0], e[1]]))
        .collect();
    let low = |e: &[usize; 2]| points[e[0]].position_m.x.min(points[e[1]].position_m.x);
    segments.sort_by(|a, b| low(a).total_cmp(&low(b)).then(a.cmp(b)));
    let mut work = Budget {
        used: 0,
        limit,
        name: "centerline embedding work",
    };
    for (i, &a) in segments.iter().enumerate() {
        let pa = a.map(|n| points[n].position_m);
        for &b in &segments[i + 1..] {
            if low(&b) > pa[0].x.max(pa[1].x) + tolerance {
                break;
            }
            work.charge(1)?;
            let pb = b.map(|n| points[n].position_m);
            if (1..3).any(|k| {
                pa[0][k].max(pa[1][k]) + tolerance < pb[0][k].min(pb[1][k])
                    || pb[0][k].max(pb[1][k]) + tolerance < pa[0][k].min(pa[1][k])
            }) {
                continue;
            }
            if let Some(shared) = a.into_iter().find(|n| b.contains(n)) {
                let other_a = a[usize::from(a[0] == shared)];
                let other_b = b[usize::from(b[0] == shared)];
                let u = points[other_a].position_m - points[shared].position_m;
                let v = points[other_b].position_m - points[shared].position_m;
                if u.dot(&v) > 0.0 && u.cross(&v).norm() / u.norm().max(v.norm()) <= tolerance {
                    return Err(Error::Numerical(
                        "refreshed centerline edges overlap at a junction",
                    ));
                }
            } else if segment_distance(pa[0], pa[1], pb[0], pb[1]) <= tolerance {
                return Err(Error::Numerical(
                    "refreshed centerlines have an unindexed contact",
                ));
            }
        }
    }
    Ok(work.used)
}

#[cfg(test)]
mod tests {
    use super::*;
    #[test]
    fn embedding_rejects_crossings_nearly_parallel_contacts_and_overlapping_rays() {
        let a = Point3::new(-1.0, 0.0, 0.0);
        let b = Point3::new(1.0, 0.0, 0.0);
        for (c, d) in [
            (Point3::new(0.0, -1.0, 0.0), Point3::new(0.0, 1.0, 0.0)),
            (Point3::new(-1.0, -1e-8, 0.0), Point3::new(1.0, 1e-8, 0.0)),
        ] {
            assert!(segment_distance(a, b, c, d) < 1e-12);
            let graph = CenterlineGraph::new(
                [a, b, c, d]
                    .into_iter()
                    .map(|position_m| CenterlineNode {
                        position_m,
                        radius_m: 0.1,
                    })
                    .collect(),
                vec![
                    Branch {
                        id: 0,
                        nodes: vec![0, 1],
                    },
                    Branch {
                        id: 1,
                        nodes: vec![2, 3],
                    },
                ],
            )
            .unwrap();
            assert!(check_embedding(&graph, 1e-10, 100).is_err());
        }
        let graph = CenterlineGraph::new(
            [a, b, Point3::origin()]
                .into_iter()
                .map(|position_m| CenterlineNode {
                    position_m,
                    radius_m: 0.1,
                })
                .collect(),
            vec![
                Branch {
                    id: 0,
                    nodes: vec![0, 1],
                },
                Branch {
                    id: 1,
                    nodes: vec![0, 2],
                },
            ],
        )
        .unwrap();
        assert!(check_embedding(&graph, 1e-10, 100).is_err());
        assert!(
            (segment_distance(
                a,
                b,
                Point3::new(0.0, -1.0, 0.2),
                Point3::new(0.0, 1.0, 0.2)
            ) - 0.2)
                .abs()
                < 1e-15
        );
    }
}
