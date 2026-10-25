//! Shared branch-interval ancestry for topology-changing interventions.
use hemo_core::{Error, Result};
use std::collections::BTreeMap;

/// An original branch interval represented by one output branch, with its
/// orientation preserved. Removed portions and newly added branches are absent.
#[derive(Debug, Clone, Copy, serde::Serialize)]
pub struct BranchPiece {
    pub source_branch_id: u32,
    pub source_start_s: f64,
    pub source_end_s: f64,
    pub branch_id: u32,
}
#[derive(Debug, Clone, Copy, serde::Serialize)]
pub struct MappedInterval {
    pub branch_id: u32,
    pub start_s: f64,
    pub end_s: f64,
    /// Portion of the requested interval on the original branch.
    pub source_start_s: f64,
    pub source_end_s: f64,
}
#[derive(Debug, Clone, serde::Serialize)]
pub struct BranchCorrespondence {
    pub(crate) pieces: BTreeMap<u32, Vec<BranchPiece>>,
}
impl BranchCorrespondence {
    pub fn pieces(&self, source_branch_id: u32) -> Result<&[BranchPiece]> {
        self.pieces
            .get(&source_branch_id)
            .map(Vec::as_slice)
            .ok_or(Error::InvalidInput("unknown source branch correspondence"))
    }
    /// Split an annotation/ROI interval into every positive-length descendant.
    /// A boundary exactly at a split is not duplicated as a zero-length patch.
    pub fn map_interval(
        &self,
        branch: u32,
        start_s: f64,
        end_s: f64,
    ) -> Result<Vec<MappedInterval>> {
        if !start_s.is_finite()
            || !end_s.is_finite()
            || start_s < 0.0
            || end_s > 1.0
            || start_s >= end_s
        {
            return Err(Error::InvalidInput("invalid correspondence interval"));
        }
        Ok(self
            .pieces(branch)?
            .iter()
            .filter_map(|p| {
                let start = start_s.max(p.source_start_s);
                let end = end_s.min(p.source_end_s);
                (start < end).then(|| {
                    let length = p.source_end_s - p.source_start_s;
                    MappedInterval {
                        branch_id: p.branch_id,
                        start_s: (start - p.source_start_s) / length,
                        end_s: (end - p.source_start_s) / length,
                        source_start_s: start,
                        source_end_s: end,
                    }
                })
            })
            .collect())
    }
    /// Map an original branch's start/end port only if that exact endpoint
    /// survives. A newly cut terminal never inherits a removed external port.
    pub fn retained_port(&self, branch: u32, at_end: bool) -> Result<Option<u32>> {
        let pieces = self.pieces(branch)?;
        Ok(if at_end {
            pieces.last().filter(|p| p.source_end_s == 1.0)
        } else {
            pieces.first().filter(|p| p.source_start_s == 0.0)
        }
        .map(|p| p.branch_id))
    }
    /// Require an original port to survive. Only callers that know it was a
    /// terminal should attach an external boundary condition.
    pub fn map_port(&self, branch: u32, at_end: bool) -> Result<u32> {
        self.retained_port(branch, at_end)?
            .ok_or(Error::InvalidInput("source port was removed"))
    }
}
