//! Spline graft geometry and local junction smoothing, independent of revisions.
mod lumen;
use hemo_core::{Error, Length, Result, error::positive};
use hemo_geom::{
    HalfEdgeMesh, Point3, PointIndex, SurfaceIndex, TriangleMesh,
    centerline::CenterlineGraph,
    csg::{
        BooleanDiagnostics, BooleanOperation, BooleanOptions, MeshBoolean, Operand, SourceFace,
        validate_solid,
    },
    embedding::validate_embedding,
    spline::{CubicBezier, CurveSample, SplineTube, TubeOptions, spline_tube},
    surface_ops::{SurfaceOptions, cap_boundaries, connected_components},
};
pub use lumen::{LumenBypassGeometry, LumenBypassOptions, construct_lumen_bypass};
use std::collections::BTreeSet;

#[derive(Debug, Clone, Copy, serde::Serialize)]
pub struct LandingSite {
    pub branch_id: u32,
    pub normalized_s: f64,
}
#[derive(Debug, Clone, Copy, serde::Serialize)]
pub struct BypassPlan {
    pub proximal: LandingSite,
    pub distal: LandingSite,
    /// Inner Bézier controls; endpoints are sampled from the selected branches.
    pub control_points_m: [Point3<f64>; 2],
    pub lumen_radius: Length,
}
#[derive(Debug, Clone, Copy)]
pub struct JunctionSmoothing {
    pub neighbor_rings: usize,
    pub iterations: usize,
    pub relaxation: f64,
    pub maximum_displacement_m: f64,
}
impl Default for JunctionSmoothing {
    fn default() -> Self {
        Self {
            neighbor_rings: 1,
            iterations: 2,
            relaxation: 0.1,
            maximum_displacement_m: 0.0001,
        }
    }
}
#[derive(Debug, Clone, Copy, Default)]
pub struct BypassOptions {
    pub tube: TubeOptions,
    pub boolean: BooleanOptions,
    pub capping: SurfaceOptions,
    pub smoothing: JunctionSmoothing,
}
#[derive(Debug, Clone, serde::Serialize)]
pub struct SmoothingDiagnostics {
    pub selected_vertices: usize,
    pub moved_vertices: usize,
    pub completed_iterations: usize,
    pub attempted_steps: usize,
    pub maximum_displacement_m: f64,
}
pub struct BypassGeometry {
    pub surface: HalfEdgeMesh,
    pub graft_samples: Vec<CurveSample>,
    pub lumen_radius: Length,
    /// Geometric source support before smoothing, not unique material ancestry.
    /// Smoothing subsequently moves coordinates off those supporting planes.
    pub face_sources: Vec<SourceFace>,
    /// Original host boundary index -> resulting boundary index.
    pub boundary_mapping: Vec<usize>,
    pub junction_vertices: Vec<u32>,
    pub boolean: BooleanDiagnostics,
    pub smoothing: SmoothingDiagnostics,
}
/// Make one added handle in a single connected host lumen. Original open ports
/// must survive exactly; extra accidental graft/host contacts are rejected by
/// topology, embedding and boundary checks. No physiological routing is inferred.
pub fn construct_bypass(
    host: &HalfEdgeMesh,
    graph: &CenterlineGraph,
    plan: BypassPlan,
    backend: &(impl MeshBoolean + ?Sized),
    options: BypassOptions,
) -> Result<BypassGeometry> {
    positive(plan.lumen_radius.value, "graft lumen radius")?;
    validate_smoothing(options.smoothing)?;
    if connected_components(host).len() != 1 {
        return Err(Error::Unsupported(
            "bypass requires one connected host surface",
        ));
    }
    let (tube, landings) = graft_tube(graph, plan, options)?;
    let capped = cap_boundaries(host, options.capping)?;
    check_end_disks(&capped, &tube, landings, options)?;
    let result = backend.compute(
        &capped,
        &tube.surface,
        BooleanOperation::Union,
        options.boolean,
    )?;
    let united = result
        .surface
        .ok_or(Error::Numerical("empty bypass union"))?;
    if result.sources.len() != united.mesh().triangles().len()
        || !united.is_closed()
        || connected_components(&united).len() != 1
        || euler(&united) != euler(&capped) - 2
    {
        return Err(Error::InvalidInput(
            "graft must create exactly one connected bypass loop",
        ));
    }
    let graft_side_faces = 2 * (tube.samples.len() - 1) * options.tube.radial_segments;
    if result
        .sources
        .iter()
        .any(|s| s.operand == Operand::Right && s.triangle >= graft_side_faces)
    {
        return Err(Error::InvalidInput("graft cap remains outside host lumen"));
    }
    let mut vertices = Vec::new();
    let mut triangles = Vec::new();
    let mut sources = Vec::new();
    let mut remap = vec![None; united.mesh().vertices().len()];
    for (&triangle, &source) in united.mesh().triangles().iter().zip(&result.sources) {
        if source.operand == Operand::Left && source.triangle >= host.mesh().triangles().len() {
            continue;
        }
        let mut mapped = [0; 3];
        for i in 0..3 {
            mapped[i] = *remap[triangle[i] as usize].get_or_insert_with(|| {
                let index = vertices.len() as u32;
                vertices.push(united.mesh().vertices()[triangle[i] as usize]);
                index
            });
        }
        triangles.push(mapped);
        sources.push(source);
    }
    let reopened = HalfEdgeMesh::new(TriangleMesh::new(vertices, triangles)?)?;
    let (surface, boundary_mapping) =
        restore_boundaries(host, &reopened, options.boolean.tolerance_m)?;
    let junction_vertices = junction_seams(&surface, &sources)?;
    let (surface, smoothing) = smooth_junctions(&surface, &junction_vertices, options)?;
    let recapped = cap_boundaries(&surface, options.capping)?;
    validate_solid(
        &recapped,
        options.boolean.tolerance_m,
        options.boolean.maximum_validation_work,
    )?;
    if euler(&recapped) != euler(&capped) - 2 {
        return Err(Error::Numerical("smoothed bypass changed topology"));
    }
    Ok(BypassGeometry {
        surface,
        graft_samples: tube.samples,
        lumen_radius: plan.lumen_radius,
        face_sources: sources,
        boundary_mapping,
        junction_vertices,
        boolean: result.diagnostics,
        smoothing,
    })
}
fn graft_tube(
    graph: &CenterlineGraph,
    plan: BypassPlan,
    options: BypassOptions,
) -> Result<(SplineTube, [Point3<f64>; 2])> {
    let proximal = graph.sample(plan.proximal.branch_id, plan.proximal.normalized_s)?;
    let distal = graph.sample(plan.distal.branch_id, plan.distal.normalized_s)?;
    if (distal.position_m - proximal.position_m).norm() <= 2.0 * plan.lumen_radius.value {
        return Err(Error::InvalidInput("graft landing sites overlap"));
    }
    let curve = CubicBezier::new([
        proximal.position_m,
        plan.control_points_m[0],
        plan.control_points_m[1],
        distal.position_m,
    ])?;
    let tube = spline_tube(curve, plan.lumen_radius.value, options.tube)?;
    Ok((tube, [proximal.position_m, distal.position_m]))
}
fn check_end_disks(
    capped: &HalfEdgeMesh,
    tube: &SplineTube,
    landings: [Point3<f64>; 2],
    options: BypassOptions,
) -> Result<()> {
    let host_index = SurfaceIndex::new(capped.mesh());
    // Both graft end disks must be strictly inside the host, so no artificial
    // end-cap can survive the lumen union. Checking their vertices and centers
    // is supplemented by the union's source support and handle-count checks.
    let radial = options.tube.radial_segments;
    let last = (tube.samples.len() - 1) * radial;
    for p in tube.surface.mesh().vertices()[..radial]
        .iter()
        .chain(&tube.surface.mesh().vertices()[last..last + radial])
        .chain([&landings[0], &landings[1]])
    {
        if !host_index.contains(capped, *p)?
            || host_index.closest_point(*p)?.distance_m <= options.boolean.tolerance_m
        {
            return Err(Error::InvalidInput(
                "graft end disks are not inside the host lumen",
            ));
        }
    }
    Ok(())
}
fn junction_seams(surface: &HalfEdgeMesh, sources: &[SourceFace]) -> Result<Vec<u32>> {
    let mut seams = std::collections::BTreeMap::<u32, BTreeSet<u32>>::new();
    for edge in surface.half_edges() {
        if let Some(twin) = edge.twin
            && sources[edge.face].operand != sources[surface.half_edges()[twin].face].operand
        {
            let a = edge.origin;
            let b = surface.half_edges()[edge.next].origin;
            seams.entry(a).or_default().insert(b);
            seams.entry(b).or_default().insert(a);
        }
    }
    if seams.values().any(|neighbors| neighbors.len() != 2) {
        return Err(Error::InvalidInput(
            "graft junction seams must be simple closed loops",
        ));
    }
    let mut unseen = seams.keys().copied().collect::<BTreeSet<_>>();
    let mut components = 0;
    while let Some(&start) = unseen.first() {
        components += 1;
        let mut pending = vec![start];
        while let Some(v) = pending.pop() {
            if unseen.remove(&v) {
                pending.extend(seams[&v].iter().copied());
            }
        }
    }
    if components != 2 {
        return Err(Error::InvalidInput(
            "graft must have exactly two junction seams",
        ));
    }
    Ok(seams.into_keys().collect())
}
fn euler(s: &HalfEdgeMesh) -> i64 {
    s.mesh().vertices().len() as i64 - s.half_edges().len() as i64 / 2
        + s.mesh().triangles().len() as i64
}
fn validate_smoothing(s: JunctionSmoothing) -> Result<()> {
    if s.neighbor_rings > 8
        || s.iterations > 32
        || !s.relaxation.is_finite()
        || !(0.0..=0.5).contains(&s.relaxation)
        || (s.iterations > 0 && s.relaxation == 0.0)
        || !s.maximum_displacement_m.is_finite()
        || s.maximum_displacement_m <= 0.0
    {
        return Err(Error::InvalidInput("junction smoothing controls"));
    }
    Ok(())
}
fn restore_boundaries(
    host: &HalfEdgeMesh,
    result: &HalfEdgeMesh,
    tolerance: f64,
) -> Result<(HalfEdgeMesh, Vec<usize>)> {
    if host.boundary_loops().len() != result.boundary_loops().len() {
        return Err(Error::InvalidInput("bypass changed host ports"));
    }
    if host.boundary_loops().is_empty() {
        return Ok((result.clone(), vec![]));
    }
    let ids = host
        .boundary_loops()
        .iter()
        .flatten()
        .copied()
        .collect::<Vec<_>>();
    let points = ids
        .iter()
        .map(|&i| host.mesh().vertices()[i as usize])
        .collect::<Vec<_>>();
    let index = PointIndex::new(&points)?;
    let mut vertices = result.mesh().vertices().to_vec();
    let mut mapping = vec![usize::MAX; host.boundary_loops().len()];
    for (i, ring) in result.boundary_loops().iter().enumerate() {
        let mut original = Vec::new();
        for &v in ring {
            let nearest = index.nearest(vertices[v as usize])?;
            if nearest.distance_m > tolerance {
                return Err(Error::InvalidInput(
                    "bypass moved or subdivided a host port",
                ));
            }
            original.push(ids[nearest.index]);
            vertices[v as usize] = points[nearest.index];
        }
        let Some(j) = host
            .boundary_loops()
            .iter()
            .position(|r| cyclic_equal(r, &original))
        else {
            return Err(Error::InvalidInput("bypass changed port connectivity"));
        };
        if mapping[j] != usize::MAX {
            return Err(Error::Numerical("duplicate bypass port mapping"));
        }
        mapping[j] = i;
    }
    if mapping.contains(&usize::MAX) {
        return Err(Error::Numerical("missing bypass port mapping"));
    }
    Ok((result.with_vertices(vertices)?, mapping))
}
fn cyclic_equal(a: &[u32], b: &[u32]) -> bool {
    a.len() == b.len()
        && a.iter()
            .position(|&v| v == b[0])
            .is_some_and(|start| (0..a.len()).all(|i| a[(start + i) % a.len()] == b[i]))
}
fn smooth_junctions(
    surface: &HalfEdgeMesh,
    seam: &[u32],
    options: BypassOptions,
) -> Result<(HalfEdgeMesh, SmoothingDiagnostics)> {
    smooth_junctions_fixed(surface, seam, options, None)
}
fn smooth_junctions_fixed(
    surface: &HalfEdgeMesh,
    seam: &[u32],
    options: BypassOptions,
    fixed: Option<&[bool]>,
) -> Result<(HalfEdgeMesh, SmoothingDiagnostics)> {
    if fixed.is_some_and(|v| v.len() != surface.mesh().vertices().len()) {
        return Err(Error::InvalidInput("junction protection vertex count"));
    }
    let smooth = options.smoothing;
    let mut adjacency = vec![BTreeSet::new(); surface.mesh().vertices().len()];
    for t in surface.mesh().triangles() {
        for i in 0..3 {
            let a = t[i] as usize;
            let b = t[(i + 1) % 3] as usize;
            adjacency[a].insert(b);
            adjacency[b].insert(a);
        }
    }
    let mut selected = seam.iter().map(|&v| v as usize).collect::<BTreeSet<_>>();
    for _ in 0..smooth.neighbor_rings {
        selected.extend(
            selected
                .clone()
                .into_iter()
                .flat_map(|v| adjacency[v].iter().copied()),
        );
    }
    for &v in surface.boundary_loops().iter().flatten() {
        selected.remove(&(v as usize));
    }
    if let Some(fixed) = fixed {
        selected.retain(|&v| !fixed[v]);
    }
    let mut current = surface.clone();
    let mut attempts = 0;
    for _ in 0..smooth.iterations {
        let points = current.mesh().vertices();
        let mut delta = vec![hemo_geom::Vector3::zeros(); points.len()];
        for &v in &selected {
            delta[v] = adjacency[v]
                .iter()
                .map(|&j| points[j] - points[v])
                .sum::<hemo_geom::Vector3<f64>>()
                / adjacency[v].len() as f64;
        }
        let mut step = smooth.relaxation;
        let mut accepted = None;
        for _ in 0..20 {
            attempts += 1;
            let mut positions = points.to_vec();
            for &v in &selected {
                positions[v] += delta[v] * step;
            }
            let bounded = selected.iter().all(|&v| {
                (positions[v] - surface.mesh().vertices()[v]).norm()
                    <= smooth.maximum_displacement_m
            });
            let oriented = current.mesh().triangles().iter().all(|t| {
                let [a, b, c] = t.map(|v| points[v as usize]);
                let [x, y, z] = t.map(|v| positions[v as usize]);
                (b - a).cross(&(c - a)).dot(&(y - x).cross(&(z - x))) > 0.0
            });
            if bounded
                && oriented
                && let Ok(candidate) = current.with_vertices(positions)
            {
                match validate_embedding(
                    &candidate,
                    options.boolean.tolerance_m,
                    options.boolean.maximum_validation_work,
                ) {
                    Ok(_) => {
                        accepted = Some(candidate);
                        break;
                    }
                    Err(error @ Error::ResourceLimit(_)) => return Err(error),
                    Err(_) => {}
                }
            }
            step *= 0.5;
        }
        current = accepted.ok_or(Error::Numerical(
            "junction smoothing could not preserve valid geometry",
        ))?;
    }
    let displacements = current
        .mesh()
        .vertices()
        .iter()
        .zip(surface.mesh().vertices())
        .map(|(a, b)| (a - b).norm())
        .collect::<Vec<_>>();
    let diagnostics = SmoothingDiagnostics {
        selected_vertices: selected.len(),
        moved_vertices: displacements.iter().filter(|&&v| v > 0.0).count(),
        completed_iterations: smooth.iterations,
        attempted_steps: attempts,
        maximum_displacement_m: displacements.into_iter().fold(0.0, f64::max),
    };
    Ok((current, diagnostics))
}
