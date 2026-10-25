//! Bypass union in a domain with persistent artificial boundary identities.
use super::*;
use hemo_geom::{
    lumen::LumenSurface,
    lumen_union::{BoundaryPreservation, LumenUnionOptions, union_wall},
};

#[derive(Debug, Clone, Copy)]
pub struct LumenBypassOptions {
    pub graft: BypassOptions,
    pub maximum_boundary_work: usize,
}
impl Default for LumenBypassOptions {
    fn default() -> Self {
        Self {
            graft: Default::default(),
            maximum_boundary_work: 20_000_000,
        }
    }
}
pub struct LumenBypassGeometry {
    pub lumen: LumenSurface,
    pub graft_samples: Vec<CurveSample>,
    pub lumen_radius: Length,
    /// Support before smoothing, in the final closed solid's face order.
    pub face_sources: Vec<SourceFace>,
    pub boundaries: BoundaryPreservation,
    pub junction_vertices: Vec<u32>,
    pub boolean: BooleanDiagnostics,
    pub smoothing: SmoothingDiagnostics,
    pub input_components: usize,
    pub output_components: usize,
    /// True joins two host components. False adds a handle within one component.
    pub joins_components: bool,
}

/// Join two distinct interior sites while retaining every existing cap and
/// host component. A same-component graft adds one handle; a cross-component
/// graft joins those components without creating a cycle. Exactly two simple
/// junction seams are required. Graph/terminal correspondence is checked by
/// the caller after attaching the returned sampled graft path.
pub fn construct_lumen_bypass(
    host: &LumenSurface,
    graph: &CenterlineGraph,
    plan: BypassPlan,
    backend: &(impl MeshBoolean + ?Sized),
    options: LumenBypassOptions,
) -> Result<LumenBypassGeometry> {
    let graft = options.graft;
    positive(plan.lumen_radius.value, "graft lumen radius")?;
    validate_smoothing(graft.smoothing)?;
    let (tube, landings) = graft_tube(graph, plan, graft)?;
    check_end_disks(host.solid(), &tube, landings, graft)?;
    let components = connected_components(host.solid());
    let mut face_component = vec![usize::MAX; host.face_roles().len()];
    for (i, faces) in components.iter().enumerate() {
        for &face in faces {
            face_component[face] = i;
        }
    }
    let index = SurfaceIndex::new(host.solid().mesh());
    let a = face_component[index.closest_point(landings[0])?.face];
    let b = face_component[index.closest_point(landings[1])?.face];
    let joins_components = a != b;
    let expected = components.len() - usize::from(joins_components);
    let union = union_wall(
        host,
        &tube.surface,
        backend,
        LumenUnionOptions {
            boolean: graft.boolean,
            maximum_boundary_work: options.maximum_boundary_work,
        },
    )?;
    let actual = connected_components(union.lumen.solid()).len();
    if actual != expected || euler(union.lumen.solid()) != euler(host.solid()) - 2 {
        return Err(Error::InvalidInput(
            "graft changed unexpected lumen components or handles",
        ));
    }
    let side_faces = 2 * (tube.samples.len() - 1) * graft.tube.radial_segments;
    if union
        .sources
        .iter()
        .any(|s| s.operand == Operand::Right && s.triangle >= side_faces)
    {
        return Err(Error::InvalidInput("graft cap remains outside host lumen"));
    }
    let junction_vertices = junction_seams(union.lumen.solid(), &union.sources)?;
    let fixed = union.lumen.fixed_boundary_vertices();
    if junction_vertices.iter().any(|&i| fixed[i as usize]) {
        return Err(Error::InvalidInput(
            "graft junction touches an artificial boundary",
        ));
    }
    let (smoothed, smoothing) =
        smooth_junctions_fixed(union.lumen.solid(), &junction_vertices, graft, Some(&fixed))?;
    let lumen = union
        .lumen
        .with_wall_vertices(smoothed.mesh().vertices().to_vec())?;
    validate_solid(
        lumen.solid(),
        graft.boolean.tolerance_m,
        graft.boolean.maximum_validation_work,
    )?;
    Ok(LumenBypassGeometry {
        lumen,
        graft_samples: tube.samples,
        lumen_radius: plan.lumen_radius,
        face_sources: union.sources,
        boundaries: union.boundaries,
        junction_vertices,
        boolean: union.boolean,
        smoothing,
        input_components: components.len(),
        output_components: actual,
        joins_components,
    })
}
