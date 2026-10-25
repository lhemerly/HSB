use super::*;
use crate::{
    graft::{LumenBypassOptions, SmoothingDiagnostics, construct_bypass, construct_lumen_bypass},
    graft_topology::{BranchCorrespondence, attach_graft},
    lumen_binding::{TerminalBinding, bind_lumen},
};
use hemo_geom::{
    centerline::CenterlineNode,
    centerline_refit::{RefitDiagnostics, refit_clearances, refit_lumen},
    csg::BooleanDiagnostics,
    lumen_union::BoundaryPreservation,
};

#[derive(Debug, Clone, Serialize)]
pub struct BypassDiagnostics {
    pub graft_branch_id: u32,
    pub branch_correspondence: BranchCorrespondence,
    /// Original open boundary-loop mapping; empty for tagged lumen bypass.
    /// Tagged cap mapping is stored in `tagged.boundaries.patch_mapping`.
    pub boundary_mapping: Vec<usize>,
    #[serde(skip_serializing_if = "Option::is_none")]
    pub tagged: Option<TaggedBypassDiagnostics>,
    pub radius_refit: RefitDiagnostics,
    pub boolean: BooleanDiagnostics,
    pub smoothing: SmoothingDiagnostics,
    pub elapsed_seconds: f64,
}
#[derive(Debug, Clone, Serialize)]
pub struct TaggedBypassDiagnostics {
    pub boundaries: BoundaryPreservation,
    pub terminal_bindings: Vec<TerminalBinding>,
    pub correspondence_work: usize,
    pub input_components: usize,
    pub output_components: usize,
    pub joins_components: bool,
}
impl InterventionEngine<'_> {
    pub(super) fn bypass(
        &self,
        working: &mut AnatomyRevision,
        plan: BypassPlan,
        wall: ElasticWall,
        action: &Intervention,
    ) -> Result<AppliedIntervention> {
        if working.lumen.is_some() {
            return self.bypass_lumen(working, plan, wall, action);
        }
        let start = Instant::now();
        let geometry = construct_bypass(
            &working.surface,
            &working.centerlines,
            plan,
            self.boolean,
            self.options.bypass,
        )?;
        let path = geometry
            .graft_samples
            .iter()
            .map(|s| CenterlineNode {
                position_m: s.position_m,
                radius_m: plan.lumen_radius.value,
            })
            .collect::<Vec<_>>();
        let topology = attach_graft(
            &working.centerlines,
            [plan.proximal, plan.distal],
            &path,
            self.options.graft_topology,
        )?;
        let fitted = refit_clearances(
            &geometry.surface,
            &topology.graph,
            self.options.radius_refit,
        )?;
        // Splits leave coordinates and orientation unchanged; anchors and port
        // ancestry use exact branch intervals, independent of CSG face support.
        working.split_annotations(&topology.correspondence, self.options.maximum_annotations)?;
        let interval = BranchInterval::new(topology.graft_branch_id, 0.0, 1.0)?;
        working.wall_patches.push(WallPatch {
            interval,
            start_anchor: fitted.graph.sample(interval.branch_id, 0.0)?.position_m,
            end_anchor: fitted.graph.sample(interval.branch_id, 1.0)?.position_m,
            wall,
        });
        let remap_seed = |seed: hemo_geom::extraction::TerminalSeed| -> Result<_> {
            use hemo_geom::extraction::TerminalSeed;
            match seed {
                TerminalSeed::BoundaryLoop(i) => Ok(TerminalSeed::BoundaryLoop(
                    *geometry
                        .boundary_mapping
                        .get(i)
                        .ok_or(Error::InvalidInput("missing graft boundary mapping"))?,
                )),
                TerminalSeed::Interior(p) => Ok(TerminalSeed::Interior(p)),
            }
        };
        working.request = CenterlineRequest {
            source: remap_seed(working.request.source)?,
            targets: working
                .request
                .targets
                .iter()
                .copied()
                .map(remap_seed)
                .collect::<Result<_>>()?,
        };
        working.surface = Arc::new(geometry.surface);
        working.centerlines = Arc::new(fitted.graph);
        working.layout = None;
        let mut applied = AppliedIntervention::new(action.clone(), interval, &working.centerlines)?;
        applied.bypass = Some(BypassDiagnostics {
            graft_branch_id: topology.graft_branch_id,
            branch_correspondence: topology.correspondence,
            boundary_mapping: geometry.boundary_mapping,
            tagged: None,
            radius_refit: fitted.diagnostics,
            boolean: geometry.boolean,
            smoothing: geometry.smoothing,
            elapsed_seconds: start.elapsed().as_secs_f64(),
        });
        Ok(applied)
    }

    fn bypass_lumen(
        &self,
        working: &mut AnatomyRevision,
        plan: BypassPlan,
        wall: ElasticWall,
        action: &Intervention,
    ) -> Result<AppliedIntervention> {
        let start = Instant::now();
        let host = working.lumen.as_ref().expect("tagged bypass dispatch");
        if self.options.lumen_binding.matching_tolerance_m < self.options.bypass.boolean.tolerance_m
            || self.options.lumen_binding.matching_tolerance_m
                >= self.options.radius_refit.minimum_radius_m
        {
            return Err(Error::InvalidInput("incompatible graft binding tolerance"));
        }
        let input = bind_lumen(host, &working.centerlines, self.options.lumen_binding)?;
        let geometry = construct_lumen_bypass(
            host,
            &working.centerlines,
            plan,
            self.boolean,
            LumenBypassOptions {
                graft: self.options.bypass,
                maximum_boundary_work: self.options.maximum_graft_boundary_work,
            },
        )?;
        let path = geometry
            .graft_samples
            .iter()
            .map(|s| CenterlineNode {
                position_m: s.position_m,
                radius_m: plan.lumen_radius.value,
            })
            .collect::<Vec<_>>();
        let topology = attach_graft(
            &working.centerlines,
            [plan.proximal, plan.distal],
            &path,
            self.options.graft_topology,
        )?;
        if geometry.joins_components != topology.joins_components {
            return Err(Error::InvalidInput(
                "graft mesh and graph component joins disagree",
            ));
        }
        let fitted = refit_lumen(&geometry.lumen, &topology.graph, self.options.radius_refit)?;
        let output = bind_lumen(&geometry.lumen, &fitted.graph, self.options.lumen_binding)?;
        let by_port: BTreeMap<_, _> = output
            .terminals
            .iter()
            .map(|t| ((t.branch_id, t.at_end), t.patch))
            .collect();
        if input.terminals.len() != output.terminals.len() {
            return Err(Error::Numerical("graft changed terminal count"));
        }
        for old in &input.terminals {
            let new_id = topology
                .correspondence
                .map_port(old.branch_id, old.at_end)?;
            if by_port.get(&(new_id, old.at_end))
                != geometry.boundaries.patch_mapping.get(old.patch)
            {
                return Err(Error::InvalidInput(
                    "graft changed terminal boundary identity",
                ));
            }
        }
        let surface = geometry.lumen.display_surface()?;
        working.split_annotations(&topology.correspondence, self.options.maximum_annotations)?;
        if working.terminals.len() != by_port.len()
            || working
                .terminals
                .keys()
                .any(|port| !by_port.contains_key(port))
        {
            return Err(Error::Numerical("incomplete graft terminal ancestry"));
        }
        let interval = BranchInterval::new(topology.graft_branch_id, 0.0, 1.0)?;
        working.wall_patches.push(WallPatch {
            interval,
            start_anchor: fitted.graph.sample(interval.branch_id, 0.0)?.position_m,
            end_anchor: fitted.graph.sample(interval.branch_id, 1.0)?.position_m,
            wall,
        });
        working.surface = Arc::new(surface);
        working.lumen = Some(Arc::new(geometry.lumen));
        working.centerlines = Arc::new(fitted.graph);
        working.layout = None;
        // The original extraction request refers to pre-cut open port loops.
        // Tagged revisions use their retained graph/caps; do not reinterpret
        // those old loop indices as current boundary-patch indices.
        let mut applied = AppliedIntervention::new(action.clone(), interval, &working.centerlines)?;
        applied.bypass = Some(BypassDiagnostics {
            graft_branch_id: topology.graft_branch_id,
            branch_correspondence: topology.correspondence,
            boundary_mapping: Vec::new(),
            tagged: Some(TaggedBypassDiagnostics {
                boundaries: geometry.boundaries,
                terminal_bindings: output.terminals,
                correspondence_work: input
                    .correspondence_work
                    .checked_add(output.correspondence_work)
                    .ok_or(Error::ResourceLimit("graft correspondence work"))?,
                input_components: geometry.input_components,
                output_components: geometry.output_components,
                joins_components: geometry.joins_components,
            }),
            radius_refit: fitted.diagnostics,
            boolean: geometry.boolean,
            smoothing: geometry.smoothing,
            elapsed_seconds: start.elapsed().as_secs_f64(),
        });
        Ok(applied)
    }
}
