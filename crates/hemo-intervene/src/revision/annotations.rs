use super::*;
use crate::graft_topology::BranchCorrespondence;

pub(super) fn anchors(
    graph: &CenterlineGraph,
    interval: BranchInterval,
) -> Result<[Point3<f64>; 2]> {
    Ok([
        graph
            .sample(interval.branch_id, interval.start_s)?
            .position_m,
        graph.sample(interval.branch_id, interval.end_s)?.position_m,
    ])
}
impl AppliedIntervention {
    pub fn current_intervals(&self) -> impl ExactSizeIterator<Item = BranchInterval> + '_ {
        self.locations.iter().map(|l| l.interval)
    }
    pub(super) fn new(
        action: Intervention,
        interval: BranchInterval,
        graph: &CenterlineGraph,
    ) -> Result<Self> {
        Ok(Self {
            action,
            applied_interval: Some(interval),
            deformation: None,
            centerline_refresh: None,
            bypass: None,
            resection: None,
            locations: vec![HistoryLocation {
                interval,
                anchors: anchors(graph, interval)?,
            }],
        })
    }
    pub(super) fn refresh_locations(
        &mut self,
        index: &CenterlineIndex<'_>,
        maximum_shift: f64,
    ) -> Result<()> {
        for l in &mut self.locations {
            let a = index.project_on_branch(l.interval.branch_id, l.anchors[0])?;
            let b = index.project_on_branch(l.interval.branch_id, l.anchors[1])?;
            if a.distance_m > maximum_shift || b.distance_m > maximum_shift {
                return Err(Error::Numerical(
                    "historical annotation moved too far from its branch",
                ));
            }
            l.interval = BranchInterval::new(l.interval.branch_id, a.normalized_s, b.normalized_s)?;
        }
        Ok(())
    }
}
impl AnatomyRevision {
    pub(super) fn check_annotations(&self, maximum: usize) -> Result<()> {
        let count = self.history.iter().fold(self.wall_patches.len(), |n, h| {
            n.saturating_add(h.locations.len())
        });
        if count > maximum {
            return Err(Error::ResourceLimit("revision annotations"));
        }
        Ok(())
    }
    pub(super) fn split_annotations(
        &mut self,
        map: &BranchCorrespondence,
        maximum: usize,
    ) -> Result<()> {
        let mut count = 0usize;
        let mut patches = Vec::new();
        for patch in &self.wall_patches {
            for part in map.map_interval(
                patch.interval.branch_id,
                patch.interval.start_s,
                patch.interval.end_s,
            )? {
                count += 1;
                if count > maximum {
                    return Err(Error::ResourceLimit("revision annotations"));
                }
                let source = BranchInterval::new(
                    patch.interval.branch_id,
                    part.source_start_s,
                    part.source_end_s,
                )?;
                let mut physical = anchors(&self.centerlines, source)?;
                if part.source_start_s == patch.interval.start_s {
                    physical[0] = patch.start_anchor;
                }
                if part.source_end_s == patch.interval.end_s {
                    physical[1] = patch.end_anchor;
                }
                patches.push(WallPatch {
                    interval: BranchInterval::new(part.branch_id, part.start_s, part.end_s)?,
                    start_anchor: physical[0],
                    end_anchor: physical[1],
                    wall: patch.wall,
                });
            }
        }
        for record in &mut self.history {
            let mut locations = Vec::new();
            for l in &record.locations {
                for part in
                    map.map_interval(l.interval.branch_id, l.interval.start_s, l.interval.end_s)?
                {
                    count += 1;
                    if count > maximum {
                        return Err(Error::ResourceLimit("revision annotations"));
                    }
                    let source = BranchInterval::new(
                        l.interval.branch_id,
                        part.source_start_s,
                        part.source_end_s,
                    )?;
                    let mut physical = anchors(&self.centerlines, source)?;
                    if part.source_start_s == l.interval.start_s {
                        physical[0] = l.anchors[0];
                    }
                    if part.source_end_s == l.interval.end_s {
                        physical[1] = l.anchors[1];
                    }
                    locations.push(HistoryLocation {
                        interval: BranchInterval::new(part.branch_id, part.start_s, part.end_s)?,
                        anchors: physical,
                    });
                }
            }
            record.locations = locations;
        }
        let mut restrictions = BTreeMap::new();
        for (&branch, &restriction) in &self.restrictions {
            match restriction {
                FlowRestriction::Closed => {
                    if let Some(retained) = map.retained_port(branch, true)? {
                        restrictions.insert(retained, restriction);
                    }
                }
                FlowRestriction::ResistanceMultiplier(_) => {
                    for part in map.pieces(branch)? {
                        restrictions.insert(part.branch_id, restriction);
                    }
                }
            }
        }
        let mut terminals = BTreeMap::new();
        for terminal in self.terminals.values() {
            if let Some(branch_id) = map.retained_port(terminal.branch_id, terminal.at_end)? {
                terminals.insert(
                    (branch_id, terminal.at_end),
                    AnatomicalTerminal {
                        branch_id,
                        ..*terminal
                    },
                );
            }
        }
        self.terminals = terminals;
        self.wall_patches = patches;
        self.restrictions = restrictions;
        Ok(())
    }
}
