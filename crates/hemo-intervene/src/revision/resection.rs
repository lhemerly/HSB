use super::*;
use crate::{
    correspondence::BranchCorrespondence,
    resection::{ResectionDiagnostics, TerminalBinding, construct_resection, resect_lumen},
    resection_topology::{CutTerminal, ResectionTopologyDiagnostics},
};
use hemo_geom::lumen::BoundaryPatch;

#[derive(Debug, Clone, Serialize)]
pub struct ResectionRevisionDiagnostics {
    pub branch_correspondence: BranchCorrespondence,
    pub topology: ResectionTopologyDiagnostics,
    pub geometry: ResectionDiagnostics,
    pub components: Vec<Vec<u32>>,
    pub cut_terminals: Vec<CutTerminal>,
    pub boundary_patches: Vec<BoundaryPatch>,
    pub terminal_bindings: Vec<TerminalBinding>,
    pub plane_ids: Vec<usize>,
    pub elapsed_seconds: f64,
}
impl InterventionEngine<'_> {
    pub(super) fn resect(
        &self,
        working: &mut AnatomyRevision,
        planes: &[ClipPlane],
        action: &Intervention,
    ) -> Result<AppliedIntervention> {
        let started = Instant::now();
        let geometry = if let Some(lumen) = &working.lumen {
            resect_lumen(lumen, &working.centerlines, planes, self.options.resection)?
        } else {
            construct_resection(
                &working.surface,
                &working.centerlines,
                planes,
                self.options.resection,
            )?
        };
        // Locate the retained portions of source branches changed by this cut.
        // Fully removed anatomy has no current interval; the action and its
        // complete correspondence still remain in the private revision history.
        let mut locations = Vec::new();
        for branch in working.centerlines.branches() {
            let pieces = geometry.topology.correspondence.pieces(branch.id)?;
            let unchanged = pieces.len() == 1
                && pieces[0].source_start_s == 0.0
                && pieces[0].source_end_s == 1.0;
            if !unchanged {
                for piece in pieces {
                    if locations.len() >= self.options.maximum_annotations {
                        return Err(Error::ResourceLimit("revision annotations"));
                    }
                    let interval = BranchInterval::new(piece.branch_id, 0.0, 1.0)?;
                    locations.push(HistoryLocation {
                        interval,
                        anchors: annotations::anchors(&geometry.topology.graph, interval)?,
                    });
                }
            }
        }
        working.split_annotations(
            &geometry.topology.correspondence,
            self.options.maximum_annotations,
        )?;
        for cut in &geometry.topology.cut_terminals {
            let terminal = AnatomicalTerminal::new(cut.branch_id, cut.at_end, true);
            if working
                .terminals
                .insert((terminal.branch_id, terminal.at_end), terminal)
                .is_some()
            {
                return Err(Error::Numerical("duplicate resection terminal ancestry"));
            }
        }
        // The geometry layer proved complete graph/cap correspondence. Check
        // that identity transfer has exactly that same set of branch ports.
        let mut ports = BTreeMap::new();
        for terminal in working.terminals.values() {
            if ports
                .insert((terminal.branch_id, terminal.at_end), ())
                .is_some()
            {
                return Err(Error::Numerical("duplicate resection terminal ancestry"));
            }
        }
        if ports.len() != geometry.terminals.len()
            || geometry
                .terminals
                .iter()
                .any(|t| !ports.contains_key(&(t.branch_id, t.at_end)))
        {
            return Err(Error::Numerical("incomplete resection terminal ancestry"));
        }
        working.surface = Arc::new(geometry.lumen.display_surface()?);
        working.lumen = Some(Arc::new(geometry.lumen));
        working.centerlines = Arc::new(geometry.topology.graph);
        working.layout = None;
        Ok(AppliedIntervention {
            action: action.clone(),
            applied_interval: None,
            deformation: None,
            centerline_refresh: None,
            bypass: None,
            resection: Some(ResectionRevisionDiagnostics {
                branch_correspondence: geometry.topology.correspondence,
                topology: geometry.topology.diagnostics,
                geometry: geometry.diagnostics,
                components: geometry.topology.components,
                cut_terminals: geometry.topology.cut_terminals,
                boundary_patches: geometry.patches,
                terminal_bindings: geometry.terminals,
                plane_ids: geometry.plane_ids,
                elapsed_seconds: started.elapsed().as_secs_f64(),
            }),
            locations,
        })
    }
}
