//! Immutable anatomical revisions and atomic intervention batches.
//! Simulation state is deliberately absent: callers must invalidate or rebuild
//! their solver state when committing a different revision ID.
mod annotations;
mod bypass;
mod fingerprint;
mod resection;
mod terminals;
use crate::{
    DeformationOptions, ExpansionField, MeshDeformer, VertexWeights,
    deform::DeformationStats,
    graft::{BypassOptions, BypassPlan},
    graft_topology::GraftTopologyOptions,
    topology::BranchLayout,
};
pub use bypass::{BypassDiagnostics, TaggedBypassDiagnostics};
use hemo_core::uom::si::length::meter;
use hemo_core::{Error, Length, Result, error::positive, wall::ElasticWall};
use hemo_geom::{
    HalfEdgeMesh, Point3,
    centerline::CenterlineGraph,
    centerline_index::CenterlineIndex,
    centerline_refit::RefitOptions,
    csg::{Boolmesh, MeshBoolean},
    extraction::{
        CenterlineExtractor, CenterlineOptions, CenterlineRequest, ExtractionStats,
        TopologyRefreshDiagnostics, TopologyRefreshOptions, VoronoiCenterlines,
    },
    lumen::LumenSurface,
    surface_ops::ClipPlane,
};
use rayon::prelude::*;
pub use resection::ResectionRevisionDiagnostics;
use serde::Serialize;
use std::{collections::BTreeMap, sync::Arc, time::Instant};
pub use terminals::{AnatomicalTerminal, TerminalId};
use uuid::Uuid;

#[derive(Debug, Clone, Copy, PartialEq, Eq, Hash, Serialize)]
pub struct RevisionId(Uuid);
impl RevisionId {
    pub fn as_uuid(self) -> Uuid {
        self.0
    }
}

#[derive(Debug, Clone, Copy, Serialize)]
pub struct BranchInterval {
    branch_id: u32,
    start_s: f64,
    end_s: f64,
}
impl BranchInterval {
    pub fn new(branch_id: u32, start_s: f64, end_s: f64) -> Result<Self> {
        if !start_s.is_finite()
            || !end_s.is_finite()
            || start_s < 0.0
            || end_s > 1.0
            || start_s >= end_s
        {
            return Err(Error::InvalidInput("invalid intervention branch interval"));
        }
        Ok(Self {
            branch_id,
            start_s,
            end_s,
        })
    }
    pub fn branch_id(self) -> u32 {
        self.branch_id
    }
    pub fn start_s(self) -> f64 {
        self.start_s
    }
    pub fn end_s(self) -> f64 {
        self.end_s
    }
}

pub use hemo_core::boundary::FlowRestriction;

#[derive(Debug, Clone, Serialize)]
pub enum Intervention {
    /// Retain the intersection of these halfspaces and seal every new cut
    /// terminal. All surviving components remain in the revision.
    Resection { planes: Vec<ClipPlane> },
    BypassGraft {
        plan: BypassPlan,
        effective_wall: ElasticWall,
    },
    Stent {
        interval: BranchInterval,
        target_radius: Length,
        blend: Length,
        effective_wall: ElasticWall,
    },
    Angioplasty {
        branch_id: u32,
        center_s: f64,
        balloon_length: Length,
        nominal_radius: Length,
        blend: Length,
        retained_fraction: f64,
    },
    Occlude {
        branch_id: u32,
        restriction: FlowRestriction,
    },
}

#[derive(Debug, Clone)]
pub struct WallPatch {
    interval: BranchInterval,
    // Anchors stay in the original physical frame to avoid accumulated drift
    // from repeatedly preserving normalized arc coordinates after refresh.
    start_anchor: Point3<f64>,
    end_anchor: Point3<f64>,
    wall: ElasticWall,
}
impl WallPatch {
    pub fn interval(&self) -> BranchInterval {
        self.interval
    }
    pub fn wall(&self) -> ElasticWall {
        self.wall
    }
}
#[derive(Debug, Clone, Serialize)]
pub struct CenterlineRefreshDiagnostics {
    pub elapsed_seconds: f64,
    pub extraction: ExtractionStats,
    /// Present for guided, topology-preserving refresh after a bypass. Tree
    /// refresh continues to use terminal-descendant correspondence.
    pub topology: Option<TopologyRefreshDiagnostics>,
}
#[derive(Debug, Clone, Serialize)]
pub struct AppliedIntervention {
    pub action: Intervention,
    /// Executed interval in the action's anatomy; for bypass, the newly added
    /// graft. Resection has no single executed interval and uses None.
    /// Use current_intervals() for retained locations in the current revision.
    pub applied_interval: Option<BranchInterval>,
    pub deformation: Option<DeformationStats>,
    /// Present only when vertices actually changed; this is full Delaunay/
    /// Voronoi extraction, not a radius update on the previous fixed path.
    pub centerline_refresh: Option<CenterlineRefreshDiagnostics>,
    pub bypass: Option<BypassDiagnostics>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub resection: Option<ResectionRevisionDiagnostics>,
    locations: Vec<HistoryLocation>,
}
#[derive(Debug, Clone, Serialize)]
struct HistoryLocation {
    interval: BranchInterval,
    #[serde(skip)]
    anchors: [Point3<f64>; 2],
}
#[derive(Debug, Clone, Copy)]
pub struct SectionProperties {
    pub position_m: Point3<f64>,
    /// Nearest-wall clearance. Circular area approximation is a separate
    /// modeling choice; this is not an independently measured section area.
    pub radius: Length,
    pub wall: ElasticWall,
    pub restriction: FlowRestriction,
}

#[derive(Clone)]
pub struct AnatomyRevision {
    id: RevisionId,
    root_id: RevisionId,
    parent_id: Option<RevisionId>,
    generation: u64,
    surface: Arc<HalfEdgeMesh>,
    // Preserve physical wall separately from artificial cut closures.
    lumen: Option<Arc<LumenSurface>>,
    centerlines: Arc<CenterlineGraph>,
    request: CenterlineRequest,
    layout: Option<BranchLayout>,
    terminals: BTreeMap<(u32, bool), AnatomicalTerminal>,
    baseline_wall: ElasticWall,
    wall_patches: Vec<WallPatch>,
    restrictions: BTreeMap<u32, FlowRestriction>,
    history: Vec<AppliedIntervention>,
}
impl AnatomyRevision {
    /// Initialize from a real extraction of the supplied surface. A root is a
    /// directed terminal tree; topology-changing bypasses require another
    /// correspondence strategy and are not silently forced into this tree.
    pub fn extract(
        surface: HalfEdgeMesh,
        request: CenterlineRequest,
        wall: ElasticWall,
        options: CenterlineOptions,
    ) -> Result<Self> {
        let extracted = VoronoiCenterlines.extract(&surface, &request, options)?;
        let layout = BranchLayout::new(&extracted.graph, &extracted.terminals)?;
        let id = RevisionId(Uuid::new_v4());
        let terminals = terminals::root_terminals(&extracted.graph);
        Ok(Self {
            id,
            root_id: id,
            parent_id: None,
            generation: 0,
            surface: Arc::new(surface),
            lumen: None,
            centerlines: Arc::new(extracted.graph),
            request,
            layout: Some(layout),
            terminals,
            baseline_wall: wall,
            wall_patches: Vec::new(),
            restrictions: BTreeMap::new(),
            history: Vec::new(),
        })
    }
    pub fn id(&self) -> RevisionId {
        self.id
    }
    pub fn root_id(&self) -> RevisionId {
        self.root_id
    }
    pub fn parent_id(&self) -> Option<RevisionId> {
        self.parent_id
    }
    pub fn generation(&self) -> u64 {
        self.generation
    }
    pub fn surface(&self) -> &HalfEdgeMesh {
        &self.surface
    }
    /// Present after resection; surface() is then the display view, including
    /// sealed cuts. Clearance queries must use this tagged physical-wall view.
    pub fn lumen(&self) -> Option<&LumenSurface> {
        self.lumen.as_deref()
    }
    pub fn centerlines(&self) -> &CenterlineGraph {
        &self.centerlines
    }
    pub fn wall_patches(&self) -> &[WallPatch] {
        &self.wall_patches
    }
    pub fn history(&self) -> &[AppliedIntervention] {
        &self.history
    }
    /// Follow the same external terminal across revisions of this root.
    /// Splits preserve branch orientation, including start/end identity.
    pub fn map_terminal_from(&self, source: &Self, branch_id: u32, at_end: bool) -> Result<u32> {
        self.retained_terminal_from(source, branch_id, at_end)?
            .ok_or(Error::InvalidInput(
                "terminal was removed in target revision",
            ))
    }
    pub fn section(&self, branch_id: u32, normalized_s: f64) -> Result<SectionProperties> {
        let node = self.centerlines.sample(branch_id, normalized_s)?;
        let wall = self
            .wall_patches
            .iter()
            .rev()
            .find(|p| {
                p.interval.branch_id == branch_id
                    && normalized_s >= p.interval.start_s
                    && normalized_s <= p.interval.end_s
            })
            .map_or(self.baseline_wall, |p| p.wall);
        Ok(SectionProperties {
            position_m: node.position_m,
            radius: Length::new::<meter>(node.radius_m),
            wall,
            restriction: self
                .restrictions
                .get(&branch_id)
                .copied()
                .unwrap_or(FlowRestriction::ResistanceMultiplier(1.0)),
        })
    }
}

#[derive(Debug, Clone, Copy)]
pub struct RevisionOptions {
    /// retained_fraction must be one here; the action supplies it explicitly.
    pub deformation: DeformationOptions,
    pub centerlines: CenterlineOptions,
    pub feather_length: Length,
    /// Points whose nearest two branches differ by no more than this distance
    /// are protected, including ambiguous bifurcation ownership.
    pub ownership_margin: Length,
    pub maximum_anchor_shift: Length,
    pub maximum_actions: usize,
    pub maximum_history: usize,
    /// Conservative segment-query score for branch ownership and wall anchors.
    pub maximum_ownership_work: u64,
    pub bypass: BypassOptions,
    pub graft_topology: GraftTopologyOptions,
    /// Cap coverage checks for graft union after resection.
    pub maximum_graft_boundary_work: usize,
    pub lumen_binding: crate::lumen_binding::LumenBindingOptions,
    pub radius_refit: RefitOptions,
    pub topology_refresh: TopologyRefreshOptions,
    pub resection: crate::resection::ResectionOptions,
    /// Includes split history locations and wall patches, not just actions.
    pub maximum_annotations: usize,
}
impl Default for RevisionOptions {
    fn default() -> Self {
        Self {
            deformation: Default::default(),
            centerlines: Default::default(),
            feather_length: Length::new::<meter>(0.001),
            ownership_margin: Length::new::<meter>(1e-9),
            maximum_anchor_shift: Length::new::<meter>(0.005),
            maximum_actions: 64,
            maximum_history: 1024,
            maximum_ownership_work: 2_000_000_000,
            bypass: Default::default(),
            graft_topology: Default::default(),
            maximum_graft_boundary_work: 20_000_000,
            lumen_binding: Default::default(),
            radius_refit: Default::default(),
            topology_refresh: Default::default(),
            resection: Default::default(),
            maximum_annotations: 4096,
        }
    }
}
pub struct InterventionEngine<'a> {
    deformer: &'a dyn MeshDeformer,
    extractor: &'a dyn CenterlineExtractor,
    options: RevisionOptions,
    boolean: &'a dyn MeshBoolean,
}
struct ExpansionPlan {
    interval: BranchInterval,
    radius: Length,
    blend: Length,
    fraction: f64,
    wall: Option<ElasticWall>,
}
impl<'a> InterventionEngine<'a> {
    pub fn new(
        deformer: &'a dyn MeshDeformer,
        extractor: &'a dyn CenterlineExtractor,
        options: RevisionOptions,
    ) -> Result<Self> {
        positive(
            options.feather_length.value,
            "intervention feather length must be positive",
        )?;
        positive(
            options.maximum_anchor_shift.value,
            "maximum anchor shift must be positive",
        )?;
        if !options.ownership_margin.value.is_finite()
            || options.ownership_margin.value < 0.0
            || options.deformation.retained_fraction != 1.0
            || !(1..=64).contains(&options.maximum_actions)
            || !(1..=4096).contains(&options.maximum_history)
            || !(1..=65536).contains(&options.maximum_annotations)
        {
            return Err(Error::InvalidInput("invalid revision options"));
        }
        Ok(Self {
            deformer,
            extractor,
            options,
            boolean: &Boolmesh,
        })
    }
    pub fn with_boolean_backend(mut self, backend: &'a dyn MeshBoolean) -> Self {
        self.boolean = backend;
        self
    }
    /// Every action is relative to the current intermediate revision, in the
    /// supplied order. Publication of the new ID occurs only after all actions,
    /// geometry checks, centerline correspondence and wall remapping succeed.
    pub fn apply_batch(
        &self,
        baseline: &AnatomyRevision,
        actions: &[Intervention],
    ) -> Result<AnatomyRevision> {
        if actions.is_empty() {
            return Err(Error::InvalidInput("empty intervention batch"));
        }
        if actions.len() > self.options.maximum_actions
            || baseline.history.len().saturating_add(actions.len()) > self.options.maximum_history
        {
            return Err(Error::ResourceLimit(
                "intervention batch or revision history",
            ));
        }
        let generation = baseline
            .generation
            .checked_add(1)
            .ok_or(Error::ResourceLimit("revision generation"))?;
        let mut working = baseline.clone();
        for action in actions {
            let applied = match action {
                Intervention::Resection { planes } => self.resect(&mut working, planes, action)?,
                Intervention::BypassGraft {
                    plan,
                    effective_wall,
                } => self.bypass(&mut working, *plan, *effective_wall, action)?,
                Intervention::Stent {
                    interval,
                    target_radius,
                    blend,
                    effective_wall,
                } => self.expand(
                    &mut working,
                    ExpansionPlan {
                        interval: *interval,
                        radius: *target_radius,
                        blend: *blend,
                        fraction: 1.0,
                        wall: Some(*effective_wall),
                    },
                    action,
                )?,
                Intervention::Angioplasty {
                    branch_id,
                    center_s,
                    balloon_length,
                    nominal_radius,
                    blend,
                    retained_fraction,
                } => {
                    positive(balloon_length.value, "balloon length must be positive")?;
                    let length = working.centerlines.branch_length_m(*branch_id)?;
                    let half = balloon_length.value / length * 0.5;
                    let interval =
                        BranchInterval::new(*branch_id, center_s - half, center_s + half)?;
                    self.expand(
                        &mut working,
                        ExpansionPlan {
                            interval,
                            radius: *nominal_radius,
                            blend: *blend,
                            fraction: *retained_fraction,
                            wall: None,
                        },
                        action,
                    )?
                }
                Intervention::Occlude {
                    branch_id,
                    restriction,
                } => {
                    working.centerlines.branch_length_m(*branch_id)?;
                    restriction.validate()?;
                    let old = working
                        .restrictions
                        .get(branch_id)
                        .copied()
                        .unwrap_or(FlowRestriction::ResistanceMultiplier(1.0));
                    let combined = match (old, *restriction) {
                        (_, FlowRestriction::Closed) => FlowRestriction::Closed,
                        (FlowRestriction::Closed, _) => {
                            return Err(Error::InvalidInput("closed branch cannot be rescaled"));
                        }
                        (
                            FlowRestriction::ResistanceMultiplier(a),
                            FlowRestriction::ResistanceMultiplier(b),
                        ) => FlowRestriction::ResistanceMultiplier(a * b),
                    };
                    combined.validate()?;
                    working.restrictions.insert(*branch_id, combined);
                    AppliedIntervention::new(
                        action.clone(),
                        BranchInterval::new(*branch_id, 0.0, 1.0)?,
                        &working.centerlines,
                    )?
                }
            };
            working.history.push(applied);
            working.check_annotations(self.options.maximum_annotations)?;
        }
        working.id = RevisionId(Uuid::new_v4());
        working.parent_id = Some(baseline.id);
        working.generation = generation;
        Ok(working)
    }
    fn expand(
        &self,
        working: &mut AnatomyRevision,
        plan: ExpansionPlan,
        action: &Intervention,
    ) -> Result<AppliedIntervention> {
        let ExpansionPlan {
            interval,
            radius,
            blend,
            fraction,
            wall,
        } = plan;
        let mut applied = AppliedIntervention::new(action.clone(), interval, &working.centerlines)?;
        if !fraction.is_finite() || !(0.0..=1.0).contains(&fraction) {
            return Err(Error::InvalidInput("invalid permanent expansion fraction"));
        }
        let field = ExpansionField::from_branch(
            &working.centerlines,
            interval.branch_id,
            interval.start_s,
            interval.end_s,
            radius.value,
            blend.value,
        )?;
        let deformation_surface = working
            .lumen
            .as_ref()
            .map_or(working.surface.as_ref(), |l| l.solid());
        let mut weights = branch_influence(
            deformation_surface,
            &working.centerlines,
            &field,
            interval,
            self.options.feather_length,
            self.options.ownership_margin,
            self.options.maximum_ownership_work,
        )?;
        if let Some(lumen) = &working.lumen {
            weights = VertexWeights::new(
                weights
                    .values()
                    .iter()
                    .zip(lumen.fixed_boundary_vertices())
                    .map(|(&w, fixed)| if fixed { 0.0 } else { w })
                    .collect(),
            )?;
        }
        let anchors = [
            working
                .centerlines
                .sample(interval.branch_id, interval.start_s)?
                .position_m,
            working
                .centerlines
                .sample(interval.branch_id, interval.end_s)?
                .position_m,
        ];
        let controls = DeformationOptions {
            retained_fraction: fraction,
            ..self.options.deformation
        };
        let deformed = self
            .deformer
            .deform(deformation_surface, &field, &weights, controls)?;
        let mut patches = working.wall_patches.clone();
        if let Some(wall) = wall {
            patches.push(WallPatch {
                interval,
                start_anchor: anchors[0],
                end_anchor: anchors[1],
                wall,
            });
        }
        let refresh = if deformed.stats.moved_vertices > 0 {
            let started = Instant::now();
            let tagged = working
                .lumen
                .as_ref()
                .map(|lumen| lumen.with_wall_vertices(deformed.surface.mesh().vertices().to_vec()))
                .transpose()?;
            let (graph, extraction, topology) = if let Some(lumen) = &tagged {
                let refreshed = self.extractor.refresh_lumen(
                    lumen,
                    &working.centerlines,
                    self.options.centerlines,
                    self.options.topology_refresh,
                )?;
                (
                    refreshed.graph,
                    refreshed.diagnostics.extraction.clone(),
                    Some(refreshed.diagnostics),
                )
            } else if let Some(layout) = &working.layout {
                let extracted = self.extractor.extract(
                    &deformed.surface,
                    &working.request,
                    self.options.centerlines,
                )?;
                (
                    layout.remap(&extracted.graph, &extracted.terminals)?,
                    extracted.stats,
                    None,
                )
            } else {
                let refreshed = self.extractor.refresh_topology(
                    &deformed.surface,
                    &working.centerlines,
                    self.options.centerlines,
                    self.options.topology_refresh,
                )?;
                (
                    refreshed.graph,
                    refreshed.diagnostics.extraction.clone(),
                    Some(refreshed.diagnostics),
                )
            };
            query_budget(
                &graph,
                patches
                    .len()
                    .saturating_add(
                        working
                            .history
                            .iter()
                            .map(|h| h.locations.len())
                            .sum::<usize>(),
                    )
                    .saturating_add(1)
                    .saturating_mul(2),
                self.options.maximum_ownership_work,
            )?;
            let index = CenterlineIndex::new(&graph);
            for patch in &mut patches {
                let a = index.project_on_branch(patch.interval.branch_id, patch.start_anchor)?;
                let b = index.project_on_branch(patch.interval.branch_id, patch.end_anchor)?;
                if a.distance_m > self.options.maximum_anchor_shift.value
                    || b.distance_m > self.options.maximum_anchor_shift.value
                {
                    return Err(Error::Numerical(
                        "wall annotation moved too far from its branch",
                    ));
                }
                patch.interval =
                    BranchInterval::new(patch.interval.branch_id, a.normalized_s, b.normalized_s)?;
            }
            for record in working
                .history
                .iter_mut()
                .chain(std::iter::once(&mut applied))
            {
                record.refresh_locations(&index, self.options.maximum_anchor_shift.value)?;
            }
            working.surface = Arc::new(match &tagged {
                Some(lumen) => lumen.display_surface()?,
                None => deformed.surface,
            });
            working.lumen = tagged.map(Arc::new);
            working.centerlines = Arc::new(graph);
            Some(CenterlineRefreshDiagnostics {
                elapsed_seconds: started.elapsed().as_secs_f64(),
                extraction,
                topology,
            })
        } else {
            None
        };
        working.wall_patches = patches;
        applied.deformation = Some(deformed.stats);
        applied.centerline_refresh = refresh;
        Ok(applied)
    }
}

/// Geometric branch ownership with a smooth longitudinal taper. Open boundary
/// vertices and ambiguous nearest-branch ties are always protected. This does
/// not infer anatomical labels or repair a wrong input centerline graph.
pub fn branch_influence(
    surface: &HalfEdgeMesh,
    graph: &CenterlineGraph,
    field: &ExpansionField,
    interval: BranchInterval,
    feather_length: Length,
    ownership_margin: Length,
    maximum_work: u64,
) -> Result<VertexWeights> {
    query_budget(graph, surface.mesh().vertices().len(), maximum_work)?;
    let length = graph.branch_length_m(interval.branch_id)?;
    positive(
        feather_length.value,
        "intervention feather length must be positive",
    )?;
    if feather_length.value * 2.0 > (interval.end_s - interval.start_s) * length
        || !ownership_margin.value.is_finite()
        || ownership_margin.value < 0.0
    {
        return Err(Error::InvalidInput(
            "intervention taper or ownership margin",
        ));
    }
    let index = CenterlineIndex::new(graph);
    let mut protected = vec![false; surface.mesh().vertices().len()];
    for ring in surface.boundary_loops() {
        for &v in ring {
            protected[v as usize] = true;
        }
    }
    let weights = surface
        .mesh()
        .vertices()
        .par_iter()
        .zip(&protected)
        .map(|(&p, &fixed)| {
            if fixed || field.outside_bounds(p) {
                return Ok(0.0);
            }
            let (nearest, second) = index.nearest_branches(p)?;
            if nearest.branch_id != interval.branch_id
                || nearest.normalized_s <= interval.start_s + 32.0 * f64::EPSILON
                || nearest.normalized_s >= interval.end_s - 32.0 * f64::EPSILON
                || second
                    .is_some_and(|s| s.distance_m - nearest.distance_m <= ownership_margin.value)
            {
                return Ok(0.0);
            }
            let t = ((nearest.normalized_s - interval.start_s)
                .min(interval.end_s - nearest.normalized_s)
                * length
                / feather_length.value)
                .clamp(0.0, 1.0);
            Ok(t * t * (3.0 - 2.0 * t))
        })
        .collect::<Result<Vec<_>>>()?;
    VertexWeights::new(weights)
}

fn query_budget(graph: &CenterlineGraph, queries: usize, maximum_work: u64) -> Result<()> {
    let segments = graph
        .branches()
        .iter()
        .map(|b| (b.nodes.len() - 1) as u64)
        .sum::<u64>();
    if (queries as u64).saturating_mul(segments).saturating_mul(2) > maximum_work {
        return Err(Error::ResourceLimit("intervention centerline query work"));
    }
    Ok(())
}
