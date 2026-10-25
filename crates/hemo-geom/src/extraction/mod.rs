//! Surface-point Delaunay/Voronoi centerlines with explicit terminal selection.
//! Paths minimize an inverse-wall-clearance metric on interior Voronoi edges.
//! This is an independent graph implementation, not VMTK numerical parity.
mod degeneracy;
mod delaunay;
mod paths;
mod topology;
pub use topology::{TopologyRefresh, TopologyRefreshDiagnostics, TopologyRefreshOptions};

use crate::{
    HalfEdgeMesh, Point3, PointIndex, SurfaceIndex, Vector3,
    centerline::{CenterlineGraph, CenterlineNode},
    surface_ops::{SurfaceOptions, cap_boundaries, connected_components},
};
use hemo_core::{Error, Result};
use std::collections::{HashMap, HashSet};

#[derive(Debug, Clone, Copy)]
pub enum TerminalSeed {
    /// Index in the input half-edge mesh's deterministic boundary-loop order.
    BoundaryLoop(usize),
    /// Explicit interior point, useful for closed segmented surfaces.
    Interior(Point3<f64>),
}
#[derive(Debug, Clone)]
pub struct CenterlineRequest {
    pub source: TerminalSeed,
    pub targets: Vec<TerminalSeed>,
}
impl CenterlineRequest {
    /// Connect one selected inlet to every other open port. This does not infer
    /// physiological flow direction or assign anatomical names.
    pub fn from_inlet_boundary(surface: &HalfEdgeMesh, inlet: usize) -> Result<Self> {
        if inlet >= surface.boundary_loops().len() || surface.boundary_loops().len() < 2 {
            return Err(Error::InvalidInput("centerline inlet or outlet boundaries"));
        }
        Ok(Self {
            source: TerminalSeed::BoundaryLoop(inlet),
            targets: (0..surface.boundary_loops().len())
                .filter(|&i| i != inlet)
                .map(TerminalSeed::BoundaryLoop)
                .collect(),
        })
    }
}

#[derive(Debug, Clone, Copy)]
pub struct ExtractionLimits {
    pub surface_points: usize,
    pub tetrahedra: usize,
    /// Sum of pre-batch tetrahedra times inserted points. This size-based budget
    /// score is not an instruction count, guaranteed work bound or wall timeout.
    pub insertion_work: usize,
    pub voronoi_edges: usize,
    /// Candidate-pair and support-site comparisons across flat cells.
    pub degeneracy_work: usize,
    pub output_nodes: usize,
}
impl Default for ExtractionLimits {
    fn default() -> Self {
        Self {
            surface_points: 50_000,
            tetrahedra: 500_000,
            insertion_work: 2_000_000_000,
            voronoi_edges: 1_000_000,
            degeneracy_work: 10_000_000,
            output_nodes: 1_000_000,
        }
    }
}
#[derive(Debug, Clone, Copy)]
pub struct CenterlineOptions {
    pub minimum_radius_m: f64,
    /// Desired arc spacing. Original corners are retained if replacing them by
    /// a chord would leave the lumen or violate minimum clearance.
    pub sample_spacing_m: f64,
    /// Coincident circumcenters of cospherical tetrahedra are merged relative
    /// to the largest surface extent. Coordinates are never randomly jittered.
    pub merge_relative_tolerance: f64,
    pub terminal_neighbors: usize,
    pub caps: SurfaceOptions,
    pub limits: ExtractionLimits,
}
impl Default for CenterlineOptions {
    fn default() -> Self {
        Self {
            minimum_radius_m: 1e-6,
            sample_spacing_m: 0.0005,
            merge_relative_tolerance: 1e-9,
            terminal_neighbors: 32,
            caps: SurfaceOptions::default(),
            limits: ExtractionLimits::default(),
        }
    }
}
impl CenterlineOptions {
    fn validate(self) -> Result<()> {
        if !self.minimum_radius_m.is_finite()
            || self.minimum_radius_m <= 0.0
            || !self.sample_spacing_m.is_finite()
            || self.sample_spacing_m <= 0.0
            || !(1e-12..=1e-5).contains(&self.merge_relative_tolerance)
            || !(1..=256).contains(&self.terminal_neighbors)
        {
            return Err(Error::InvalidInput("invalid centerline extraction options"));
        }
        Ok(())
    }
}

#[derive(Debug, Default, Clone, serde::Serialize)]
pub struct ExtractionStats {
    pub surface_points: usize,
    pub delaunay_tetrahedra: usize,
    pub flat_tetrahedra: usize,
    pub interior_voronoi_nodes: usize,
    pub voronoi_edges: usize,
    pub rejected_voronoi_edges: usize,
    pub recovered_voronoi_edges: usize,
    pub degeneracy_work: usize,
    pub insertion_work_score: usize,
}

pub struct VoronoiDiagram {
    nodes: Vec<CenterlineNode>,
    edges: Vec<[u32; 2]>,
}
impl VoronoiDiagram {
    pub fn nodes(&self) -> &[CenterlineNode] {
        &self.nodes
    }
    pub fn edges(&self) -> &[[u32; 2]] {
        &self.edges
    }
}
/// Original request order is preserved. Every terminal maps to an endpoint in
/// `graph`, including source and targets supplied as interior positions.
#[derive(serde::Serialize)]
pub struct TerminalNodes {
    pub source: usize,
    pub targets: Vec<usize>,
}
pub struct CenterlineExtraction {
    pub graph: CenterlineGraph,
    pub terminals: TerminalNodes,
    pub voronoi: VoronoiDiagram,
    pub stats: ExtractionStats,
}
pub trait CenterlineExtractor: Send + Sync {
    fn extract(
        &self,
        surface: &HalfEdgeMesh,
        request: &CenterlineRequest,
        options: CenterlineOptions,
    ) -> Result<CenterlineExtraction>;
    /// Rebuild paths while retaining the supplied branch endpoint identities.
    /// Backends must opt in; tree extraction is not a fallback for a cycle.
    fn refresh_topology(
        &self,
        _surface: &HalfEdgeMesh,
        _reference: &CenterlineGraph,
        _extraction: CenterlineOptions,
        _options: TopologyRefreshOptions,
    ) -> Result<TopologyRefresh> {
        Err(Error::Unsupported(
            "topology-preserving centerline refresh backend",
        ))
    }
    /// Guided refresh in a tagged lumen, including disconnected components and
    /// nonplanar cut closures. Artificial caps contribute only to containment.
    /// This never falls back to treating the display surface as physical wall.
    fn refresh_lumen(
        &self,
        _lumen: &crate::lumen::LumenSurface,
        _reference: &CenterlineGraph,
        _extraction: CenterlineOptions,
        _options: TopologyRefreshOptions,
    ) -> Result<TopologyRefresh> {
        Err(Error::Unsupported(
            "tagged-lumen centerline refresh backend",
        ))
    }
}
pub struct VoronoiCenterlines;

#[derive(Clone, Copy)]
struct Edge {
    to: usize,
    cost: f64,
}

struct Lumen<'a> {
    topology: &'a HalfEdgeMesh,
    closed: SurfaceIndex<'a>,
    wall: SurfaceIndex<'a>,
    minimum_radius: f64,
    epsilon: f64,
}
impl Lumen<'_> {
    fn node(&self, p: Point3<f64>) -> Result<Option<CenterlineNode>> {
        if !self.closed.contains(self.topology, p)? {
            return Ok(None);
        }
        let radius_m = self.wall.closest_point(p)?.distance_m;
        Ok((radius_m >= self.minimum_radius).then_some(CenterlineNode {
            position_m: p,
            radius_m,
        }))
    }
    fn segment(&self, a: CenterlineNode, b: CenterlineNode) -> Result<Option<f64>> {
        let delta = b.position_m - a.position_m;
        let length = delta.norm();
        if length <= self.epsilon {
            return Ok(Some(0.0));
        }
        if self
            .closed
            .ray_distances(a.position_m, delta / length)?
            .iter()
            .any(|&t| t > self.epsilon && t < length - self.epsilon)
        {
            return Ok(None);
        }
        let Some(middle) = self.node(a.position_m + delta * 0.5)? else {
            return Ok(None);
        };
        // Wall distance is 1-Lipschitz. Certify clearance on the entire segment
        // by recursively covering it with distance lower bounds, rather than
        // assuming a midpoint sample rules out a narrow waist elsewhere.
        let mut intervals = vec![(a, b)];
        let mut checks = 0;
        while let Some((left, right)) = intervals.pop() {
            let span = (right.position_m - left.position_m).norm();
            if left.radius_m.max(right.radius_m) - span >= self.minimum_radius {
                continue;
            }
            checks += 1;
            if checks > 4096 {
                return Ok(None);
            }
            let p = left.position_m + (right.position_m - left.position_m) * 0.5;
            let radius_m = self.wall.closest_point(p)?.distance_m;
            if radius_m < self.minimum_radius {
                return Ok(None);
            }
            if radius_m - span * 0.5 >= self.minimum_radius {
                continue;
            }
            if span <= self.epsilon {
                return Ok(None);
            }
            let mid = CenterlineNode {
                position_m: p,
                radius_m,
            };
            intervals.extend([(left, mid), (mid, right)]);
        }
        let cost = length
            * (a.radius_m.recip() + 4.0 * middle.radius_m.recip() + b.radius_m.recip())
            / 6.0;
        if !cost.is_finite() {
            return Err(Error::Numerical("centerline edge cost"));
        }
        Ok(Some(cost))
    }
}

impl CenterlineExtractor for VoronoiCenterlines {
    fn extract(
        &self,
        surface: &HalfEdgeMesh,
        request: &CenterlineRequest,
        options: CenterlineOptions,
    ) -> Result<CenterlineExtraction> {
        options.validate()?;
        if request.targets.is_empty() {
            return Err(Error::InvalidInput("centerline requires outlet seeds"));
        }
        if request.targets.len() > 256 {
            return Err(Error::ResourceLimit("centerline terminal count"));
        }
        if surface.mesh().vertices().len() > options.limits.surface_points.min(100_000) {
            return Err(Error::ResourceLimit("centerline surface points"));
        }
        if connected_components(surface).len() != 1 {
            return Err(Error::InvalidInput(
                "centerlines require one connected surface component",
            ));
        }
        // Caps are used only for containment. Distance/radius always uses the
        // supplied wall surface, which excludes these artificial end faces.
        let capped = cap_boundaries(surface, options.caps)?;
        if !capped.is_closed() {
            return Err(Error::InvalidInput("centerline surface cannot be closed"));
        }
        let mut stats = ExtractionStats::default();
        let cells =
            delaunay::tetrahedralize(surface.mesh().vertices(), options.limits, &mut stats)?;
        let epsilon = (cells.scale * options.merge_relative_tolerance).max(1e-12);
        let lumen = Lumen {
            topology: &capped,
            closed: SurfaceIndex::new(capped.mesh()),
            wall: SurfaceIndex::new(surface.mesh()),
            minimum_radius: options.minimum_radius_m,
            epsilon,
        };
        let seeds: Vec<_> = std::iter::once(request.source)
            .chain(request.targets.iter().copied())
            .map(|s| seed_node(surface, s, &lumen, options.caps.tolerance_m))
            .collect::<Result<_>>()?;
        for i in 0..seeds.len() {
            for j in 0..i {
                if (seeds[i].position_m - seeds[j].position_m).norm() <= epsilon {
                    return Err(Error::InvalidInput("centerline terminal seeds coincide"));
                }
            }
        }
        let (voronoi, mut adjacency) = interior_diagram(&cells, &lumen, options, &mut stats)?;
        let mut nodes = voronoi.nodes.clone();
        let terminal_ids = attach_seeds(&mut nodes, &mut adjacency, &seeds, &lumen, options)?;
        let (graph, terminals) = paths::trace(&nodes, &adjacency, &terminal_ids, &lumen, options)?;
        Ok(CenterlineExtraction {
            graph,
            terminals,
            voronoi,
            stats,
        })
    }
    fn refresh_topology(
        &self,
        surface: &HalfEdgeMesh,
        reference: &CenterlineGraph,
        extraction: CenterlineOptions,
        options: TopologyRefreshOptions,
    ) -> Result<TopologyRefresh> {
        topology::refresh(surface, reference, extraction, options)
    }
    fn refresh_lumen(
        &self,
        lumen: &crate::lumen::LumenSurface,
        reference: &CenterlineGraph,
        extraction: CenterlineOptions,
        options: TopologyRefreshOptions,
    ) -> Result<TopologyRefresh> {
        topology::refresh_lumen(lumen, reference, extraction, options)
    }
}

fn seed_node(
    surface: &HalfEdgeMesh,
    seed: TerminalSeed,
    lumen: &Lumen<'_>,
    port_tolerance_m: f64,
) -> Result<CenterlineNode> {
    let p = match seed {
        TerminalSeed::Interior(p) => p,
        TerminalSeed::BoundaryLoop(i) => {
            let ring = surface
                .boundary_loops()
                .get(i)
                .ok_or(Error::InvalidInput("unknown centerline boundary loop"))?;
            let vertices = surface.mesh().vertices();
            let origin = vertices[ring[0] as usize];
            let normal = (1..ring.len() - 1)
                .map(|i| {
                    (vertices[ring[i] as usize] - origin)
                        .cross(&(vertices[ring[i + 1] as usize] - origin))
                })
                .sum::<Vector3<f64>>()
                .try_normalize(1e-30)
                .ok_or(Error::InvalidInput("degenerate centerline port"))?;
            let mut weighted = Vector3::zeros();
            let mut area = 0.0;
            for i in 1..ring.len() - 1 {
                let a = vertices[ring[i] as usize] - origin;
                let b = vertices[ring[i + 1] as usize] - origin;
                let w = a.cross(&b).dot(&normal);
                weighted += (a + b) * (w / 3.0);
                area += w;
            }
            if area <= 0.0 {
                return Err(Error::InvalidInput("degenerate centerline port area"));
            }
            let centroid = origin + weighted / area;
            // A float32 input port can be planar only to its coordinate
            // precision. Place its centroid on the actual triangulated cap,
            // within the declared planarity tolerance, instead of classifying
            // a few nanometres of cap roundoff as an exterior seed.
            let on_cap = lumen.closed.closest_point(centroid)?;
            if on_cap.distance_m > port_tolerance_m {
                return Err(Error::InvalidInput(
                    "port centroid is outside the cap contour",
                ));
            }
            on_cap.point
        }
    };
    lumen.node(p)?.ok_or(Error::InvalidInput(
        "centerline seed is outside lumen or too close to wall",
    ))
}

fn attach_seeds(
    nodes: &mut Vec<CenterlineNode>,
    adjacency: &mut Vec<Vec<Edge>>,
    seeds: &[CenterlineNode],
    lumen: &Lumen<'_>,
    options: CenterlineOptions,
) -> Result<Vec<usize>> {
    let positions: Vec<_> = nodes.iter().map(|n| n.position_m).collect();
    let index = PointIndex::new(&positions)?;
    let mut terminals = Vec::new();
    for &seed in seeds {
        let candidates = index.nearest_k(seed.position_m, options.terminal_neighbors)?;
        if let Some(exact) = candidates.iter().find(|n| {
            n.distance_m <= lumen.epsilon
                && (!adjacency[n.index].is_empty() || positions.len() == 1)
        }) {
            if terminals.contains(&exact.index) {
                return Err(Error::InvalidInput(
                    "terminal seeds resolve to one Voronoi node",
                ));
            }
            terminals.push(exact.index);
            continue;
        }
        let id = nodes.len();
        let mut links = Vec::new();
        let mut reach = f64::INFINITY;
        for candidate in candidates {
            if candidate.distance_m > reach {
                break;
            }
            if adjacency[candidate.index].is_empty() && positions.len() != 1 {
                continue;
            }
            if let Some(cost) = lumen.segment(seed, nodes[candidate.index])? {
                // Restrict seed connectors to the local end neighborhood so
                // long visible chords cannot bypass the Voronoi path graph.
                if links.is_empty() {
                    reach = candidate.distance_m * 2.0 + seed.radius_m * 0.5;
                }
                links.push(Edge {
                    to: candidate.index,
                    cost,
                });
            }
        }
        if links.is_empty() {
            return Err(Error::Numerical(
                "terminal cannot reach interior Voronoi graph",
            ));
        }
        for link in &links {
            adjacency[link.to].push(Edge {
                to: id,
                cost: link.cost,
            });
        }
        adjacency.push(links);
        nodes.push(seed);
        terminals.push(id);
    }
    Ok(terminals)
}

// Shared interior diagram construction. Tree extraction and topology-guided
// refresh use exactly the same surface Delaunay cells and checked dual edges.
fn interior_diagram(
    cells: &delaunay::Tetrahedra,
    lumen: &Lumen<'_>,
    options: CenterlineOptions,
    stats: &mut ExtractionStats,
) -> Result<(VoronoiDiagram, Vec<Vec<Edge>>)> {
    let epsilon = lumen.epsilon;
    let mut nodes = Vec::<CenterlineNode>::new();
    let mut buckets: HashMap<[i64; 3], Vec<usize>> = HashMap::new();
    let mut cell_nodes = vec![None; cells.cells.len()];
    let mut flat = vec![false; cells.cells.len()];
    for (i, &cell) in cells.cells.iter().enumerate() {
        let Some(center) = delaunay::circumcenter(cell.map(|i| cells.points[i])) else {
            stats.flat_tetrahedra += 1;
            flat[i] = true;
            continue;
        };
        if center.iter().any(|v| *v < -1e-10 || *v > 1.0 + 1e-10) {
            continue;
        }
        let p = cells.origin + center.coords * cells.scale;
        let Some(node) = lumen.node(p)? else {
            continue;
        };
        let key =
            [center.x, center.y, center.z].map(|v| (v * cells.scale / epsilon).floor() as i64);
        let mut same = None;
        for z in -1..=1 {
            for y in -1..=1 {
                for x in -1..=1 {
                    if let Some(candidates) = buckets.get(&[key[0] + x, key[1] + y, key[2] + z]) {
                        for &id in candidates {
                            if (nodes[id].position_m - p).norm() <= epsilon {
                                same = Some(same.map_or(id, |old: usize| old.min(id)));
                            }
                        }
                    }
                }
            }
        }
        let id = if let Some(id) = same {
            id
        } else {
            let id = nodes.len();
            nodes.push(node);
            buckets.entry(key).or_default().push(id);
            id
        };
        cell_nodes[i] = Some(id);
    }
    if nodes.is_empty() {
        return Err(Error::Numerical("insufficient interior Voronoi nodes"));
    }
    stats.interior_voronoi_nodes = nodes.len();
    let mut adjacency = vec![Vec::new(); nodes.len()];
    let mut seen = HashSet::new();
    let mut edges = Vec::new();
    for (i, neighbors) in cells.adjacent.iter().enumerate() {
        let Some(a) = cell_nodes[i] else {
            continue;
        };
        for &j in neighbors.iter().flatten() {
            let Some(b) = cell_nodes[j] else {
                continue;
            };
            if a == b || !seen.insert((a.min(b), a.max(b))) {
                continue;
            }
            if seen.len() > options.limits.voronoi_edges.min(4_000_000) {
                return Err(Error::ResourceLimit("Voronoi edge count"));
            }
            if let Some(cost) = lumen.segment(nodes[a], nodes[b])? {
                adjacency[a].push(Edge { to: b, cost });
                adjacency[b].push(Edge { to: a, cost });
                edges.push([a.min(b) as u32, a.max(b) as u32]);
            } else {
                stats.rejected_voronoi_edges += 1;
            }
        }
    }
    for (a, b) in degeneracy::recover_edges(cells, &cell_nodes, &flat, &nodes, options, stats)? {
        if !seen.insert((a, b)) {
            continue;
        }
        if seen.len() > options.limits.voronoi_edges.min(4_000_000) {
            return Err(Error::ResourceLimit("Voronoi edge count"));
        }
        if let Some(cost) = lumen.segment(nodes[a], nodes[b])? {
            adjacency[a].push(Edge { to: b, cost });
            adjacency[b].push(Edge { to: a, cost });
            edges.push([a as u32, b as u32]);
            stats.recovered_voronoi_edges += 1;
        } else {
            stats.rejected_voronoi_edges += 1;
        }
    }
    edges.sort_unstable();
    stats.voronoi_edges = edges.len();
    Ok((VoronoiDiagram { nodes, edges }, adjacency))
}
