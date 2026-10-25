//! Plane resection with retained wall/cap provenance and explicit terminal binding.
//! This layer does not assign flow laws or publish a twin revision.
use crate::lumen_binding::{Budget, LumenBindingOptions, bind_boundaries};
use crate::resection_topology::{ResectionTopology, ResectionTopologyOptions, clip_topology};
use hemo_core::{Error, Result, error::positive};
use hemo_geom::{
    HalfEdgeMesh,
    centerline::CenterlineGraph,
    centerline_refit::{RefitDiagnostics, RefitOptions, refit_lumen},
    lumen::{BoundaryKind, BoundaryPatch, LumenFace, LumenSurface},
    surface_ops::{ClipPlane, SurfaceOptions},
};
use std::collections::{BTreeMap, BTreeSet};

#[derive(Debug, Clone, Copy)]
pub struct ResectionOptions {
    pub surface: SurfaceOptions,
    pub topology: ResectionTopologyOptions,
    pub refit: RefitOptions,
    pub matching_tolerance_m: f64,
    pub maximum_boundary_patches: usize,
    /// Four units per solid face, graph membership units, indexed queries and
    /// perimeter-edge tests. A work score, not an instruction or time bound.
    pub maximum_correspondence_work: usize,
}
impl Default for ResectionOptions {
    fn default() -> Self {
        Self {
            surface: Default::default(),
            topology: Default::default(),
            refit: Default::default(),
            matching_tolerance_m: 1e-8,
            maximum_boundary_patches: 100_000,
            maximum_correspondence_work: 20_000_000,
        }
    }
}
pub use crate::lumen_binding::TerminalBinding;
#[derive(Debug, Clone, serde::Serialize)]
pub struct ResectionDiagnostics {
    pub input_refit: RefitDiagnostics,
    pub output_refit: RefitDiagnostics,
    pub correspondence_work: usize,
    pub input_boundary_patches: usize,
    pub output_boundary_patches: usize,
    pub retained_terminals: usize,
    pub removed_terminals: usize,
}
pub struct ResectionGeometry {
    pub lumen: LumenSurface,
    /// Graph radii have been remeasured against retained physical wall faces.
    pub topology: ResectionTopology,
    pub patches: Vec<BoundaryPatch>,
    pub terminals: Vec<TerminalBinding>,
    /// Local plan index -> persistent face-provenance plane ID.
    pub plane_ids: Vec<usize>,
    pub diagnostics: ResectionDiagnostics,
}
/// Convenience entry point for a physical wall with open original ports.
pub fn construct_resection(
    surface: &HalfEdgeMesh,
    graph: &CenterlineGraph,
    planes: &[ClipPlane],
    options: ResectionOptions,
) -> Result<ResectionGeometry> {
    let lumen = LumenSurface::from_surface(surface, options.surface)?;
    resect_lumen(&lumen, graph, planes, options)
}

/// Resection can follow another resection without turning its artificial caps
/// into physical wall. All retained mesh and graph components must correspond
/// one-to-one, as must terminal nodes and boundary patches. Nonplanar closures
/// from intersecting cut planes are supported. Unmatched caps, ambiguous rims,
/// missing branches and nested cavity shells fail before producing a result.
pub fn resect_lumen(
    host: &LumenSurface,
    graph: &CenterlineGraph,
    planes: &[ClipPlane],
    options: ResectionOptions,
) -> Result<ResectionGeometry> {
    positive(options.matching_tolerance_m, "resection matching tolerance")?;
    if options.matching_tolerance_m < options.surface.tolerance_m
        || options.matching_tolerance_m < options.topology.tolerance_m
        || options.matching_tolerance_m >= options.refit.minimum_radius_m
        || !(1..=100_000).contains(&options.maximum_boundary_patches)
        || options.maximum_correspondence_work == 0
    {
        return Err(Error::InvalidInput(
            "invalid resection correspondence options",
        ));
    }
    let mut topology = clip_topology(graph, planes, options.topology)?;
    let binding_options = LumenBindingOptions {
        matching_tolerance_m: options.matching_tolerance_m,
        maximum_boundary_patches: options.maximum_boundary_patches,
        maximum_correspondence_work: options.maximum_correspondence_work,
    };
    let mut work = Budget {
        used: 0,
        maximum: options.maximum_correspondence_work,
    };
    let input_refit = refit_lumen(host, graph, options.refit)?.diagnostics;
    let (old_patches, old_terminals) = bind_boundaries(host, graph, binding_options, &mut work)?;
    let first_id = host
        .face_roles()
        .iter()
        .filter_map(|role| match role {
            LumenFace::CutPlane { plane } => Some(*plane),
            _ => None,
        })
        .max()
        .map_or(Ok(0), |id| {
            id.checked_add(1)
                .ok_or(Error::ResourceLimit("cut plane IDs exhausted"))
        })?;
    let mut plane_ids = Vec::new();
    let mut lumen = host.clone();
    for (i, &plane) in planes.iter().enumerate() {
        let id = first_id
            .checked_add(i)
            .ok_or(Error::ResourceLimit("cut plane IDs exhausted"))?;
        lumen = lumen.clip(plane, id, options.surface)?;
        plane_ids.push(id);
    }
    let output = refit_lumen(&lumen, &topology.graph, options.refit)?;
    topology.graph = output.graph;
    let (patches, terminals) =
        bind_boundaries(&lumen, &topology.graph, binding_options, &mut work)?;
    let by_port: BTreeMap<_, _> = terminals
        .iter()
        .map(|t| ((t.branch_id, t.at_end), t))
        .collect();
    let mut matched = BTreeSet::new();
    let mut retained_terminals = 0;
    let mut removed_terminals = 0;
    for old in &old_terminals {
        if let Some(id) = topology
            .correspondence
            .retained_port(old.branch_id, old.at_end)?
        {
            let new = by_port
                .get(&(id, old.at_end))
                .ok_or(Error::Numerical("retained terminal is no longer external"))?;
            let compatible = match (&old_patches[old.patch].kind, &patches[new.patch].kind) {
                (
                    BoundaryKind::OriginalPort { boundary: a },
                    BoundaryKind::OriginalPort { boundary: b },
                ) => a == b,
                (BoundaryKind::Cut { planes: a }, BoundaryKind::Cut { planes: b }) => {
                    a.iter().any(|p| b.contains(p))
                }
                _ => false,
            };
            if !compatible {
                return Err(Error::InvalidInput(
                    "retained terminal changed boundary identity",
                ));
            }
            matched.insert(new.node);
            retained_terminals += 1;
        } else {
            removed_terminals += 1;
        }
    }
    for cut in &topology.cut_terminals {
        let binding = by_port
            .get(&(cut.branch_id, cut.at_end))
            .ok_or(Error::Numerical("missing cut terminal binding"))?;
        let BoundaryKind::Cut {
            planes: patch_planes,
        } = &patches[binding.patch].kind
        else {
            return Err(Error::InvalidInput(
                "new cut terminal reached an original port",
            ));
        };
        if !cut
            .planes
            .iter()
            .any(|&p| patch_planes.contains(&plane_ids[p]))
            || !matched.insert(binding.node)
        {
            return Err(Error::InvalidInput(
                "cut terminal has incompatible cap provenance",
            ));
        }
    }
    if matched.len() != terminals.len() {
        return Err(Error::Numerical("terminal ancestry is incomplete"));
    }
    let diagnostics = ResectionDiagnostics {
        input_refit,
        output_refit: output.diagnostics,
        correspondence_work: work.used,
        input_boundary_patches: old_patches.len(),
        output_boundary_patches: patches.len(),
        retained_terminals,
        removed_terminals,
    };
    Ok(ResectionGeometry {
        lumen,
        topology,
        patches,
        terminals,
        plane_ids,
        diagnostics,
    })
}
