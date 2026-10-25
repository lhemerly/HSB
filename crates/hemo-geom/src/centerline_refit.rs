//! Validate a prescribed graph in a lumen and remeasure its node clearances.
//! Connectivity and sample positions are preserved; this is not medial-axis
//! extraction or an independent cross-sectional area measurement.
use crate::{
    HalfEdgeMesh, SurfaceIndex, TriangleMesh,
    centerline::CenterlineGraph,
    csg::validate_solid,
    lumen::{LumenFace, LumenSurface},
    surface_ops::{SurfaceOptions, cap_boundaries},
};
use hemo_core::{Error, Result, error::positive};

#[derive(Debug, Clone, Copy)]
pub struct RefitOptions {
    pub minimum_radius_m: f64,
    pub tolerance_m: f64,
    pub maximum_queries: usize,
    pub maximum_validation_work: usize,
    pub capping: SurfaceOptions,
}
impl Default for RefitOptions {
    fn default() -> Self {
        Self {
            minimum_radius_m: 1e-6,
            tolerance_m: 1e-9,
            maximum_queries: 2_000_000,
            maximum_validation_work: 20_000_000,
            capping: Default::default(),
        }
    }
}
#[derive(Debug, Clone, serde::Serialize)]
pub struct RefitDiagnostics {
    pub nodes: usize,
    pub segments: usize,
    /// Public BVH queries (contains counts as one), not internal node visits.
    pub queries: usize,
    pub validation_work: usize,
    pub minimum_node_radius_m: f64,
    pub maximum_node_radius_change_m: f64,
}
pub struct RefitResult {
    pub graph: CenterlineGraph,
    pub diagnostics: RefitDiagnostics,
}
pub fn refit_clearances(
    surface: &HalfEdgeMesh,
    graph: &CenterlineGraph,
    options: RefitOptions,
) -> Result<RefitResult> {
    validate_options(options)?;
    let closed = cap_boundaries(surface, options.capping)?;
    refit_parts(
        &closed,
        surface.mesh(),
        |face| face >= surface.mesh().triangles().len(),
        graph,
        options,
    )
}

/// Validate in an explicitly capped lumen while measuring only physical-wall
/// faces. This supports intersecting cut planes whose wall openings are nonplanar.
pub fn refit_lumen(
    lumen: &LumenSurface,
    graph: &CenterlineGraph,
    options: RefitOptions,
) -> Result<RefitResult> {
    validate_options(options)?;
    let wall = lumen.wall_mesh()?;
    refit_parts(
        lumen.solid(),
        &wall,
        |face| !matches!(lumen.face_roles()[face], LumenFace::Wall { .. }),
        graph,
        options,
    )
}
fn validate_options(options: RefitOptions) -> Result<()> {
    positive(options.minimum_radius_m, "minimum graph clearance")?;
    positive(options.tolerance_m, "graph clearance tolerance")?;
    if options.minimum_radius_m <= options.tolerance_m || options.maximum_queries == 0 {
        return Err(Error::InvalidInput("invalid graph refit options"));
    }
    Ok(())
}
fn refit_parts(
    closed: &HalfEdgeMesh,
    wall_mesh: &TriangleMesh,
    is_cap: impl Fn(usize) -> bool,
    graph: &CenterlineGraph,
    options: RefitOptions,
) -> Result<RefitResult> {
    let validation_work =
        validate_solid(closed, options.tolerance_m, options.maximum_validation_work)?;
    let solid = SurfaceIndex::new(closed.mesh());
    let wall = SurfaceIndex::new(wall_mesh);
    let mut queries = 0usize;
    let mut charge = |n: usize| -> Result<()> {
        queries = queries
            .checked_add(n)
            .ok_or(Error::ResourceLimit("graph refit queries"))?;
        if queries > options.maximum_queries {
            return Err(Error::ResourceLimit("graph refit queries"));
        }
        Ok(())
    };
    let mut degree = vec![0; graph.nodes().len()];
    for branch in graph.branches() {
        for edge in branch.nodes.windows(2) {
            degree[edge[0]] += 1;
            degree[edge[1]] += 1;
        }
    }
    let mut nodes = graph.nodes().to_vec();
    let mut minimum = f64::INFINITY;
    let mut maximum_change: f64 = 0.0;
    for (i, node) in nodes.iter_mut().enumerate() {
        charge(3)?;
        let boundary = solid.closest_point(node.position_m)?;
        if !solid.contains(closed, node.position_m)?
            || (degree[i] != 1
                && is_cap(boundary.face)
                && boundary.distance_m <= options.tolerance_m)
        {
            return Err(Error::InvalidInput(
                "centerline node is outside the lumen or on an internal cap",
            ));
        }
        let radius = wall.closest_point(node.position_m)?.distance_m;
        if radius < options.minimum_radius_m {
            return Err(Error::InvalidInput("centerline node lacks wall clearance"));
        }
        maximum_change = maximum_change.max((radius - node.radius_m).abs());
        minimum = minimum.min(radius);
        node.radius_m = radius;
    }
    let mut segments = 0;
    for branch in graph.branches() {
        for edge in branch.nodes.windows(2) {
            segments += 1;
            let a = nodes[edge[0]];
            let b = nodes[edge[1]];
            let delta = b.position_m - a.position_m;
            let length = delta.norm();
            charge(1)?;
            if solid
                .ray_distances(a.position_m, delta / length)?
                .iter()
                .any(|&t| t > options.tolerance_m && t < length - options.tolerance_m)
            {
                return Err(Error::InvalidInput(
                    "centerline segment crosses lumen boundary",
                ));
            }
            // Distance to the wall is 1-Lipschitz. Cover the complete segment
            // with certified lower bounds, including narrow unsampled waists.
            let mut pending = vec![(a, b, 0u8)];
            while let Some((left, right, depth)) = pending.pop() {
                let span = (right.position_m - left.position_m).norm();
                if left.radius_m.max(right.radius_m) - span >= options.minimum_radius_m {
                    continue;
                }
                charge(1)?;
                let point = left.position_m + (right.position_m - left.position_m) * 0.5;
                let radius = wall.closest_point(point)?.distance_m;
                if radius < options.minimum_radius_m {
                    return Err(Error::InvalidInput(
                        "centerline segment lacks wall clearance",
                    ));
                }
                if radius - span * 0.5 >= options.minimum_radius_m {
                    continue;
                }
                if depth >= 32 || span <= options.tolerance_m {
                    return Err(Error::Numerical("unresolved centerline clearance"));
                }
                let middle = crate::centerline::CenterlineNode {
                    position_m: point,
                    radius_m: radius,
                };
                pending.extend([(left, middle, depth + 1), (middle, right, depth + 1)]);
            }
        }
    }
    Ok(RefitResult {
        graph: CenterlineGraph::new(nodes, graph.branches().to_vec())?,
        diagnostics: RefitDiagnostics {
            nodes: graph.nodes().len(),
            segments,
            queries,
            validation_work,
            minimum_node_radius_m: minimum,
            maximum_node_radius_change_m: maximum_change,
        },
    })
}
