use super::{
    contract::{self, GraphRecord, Matrix},
    reduction::ReductionPlan,
};
use hemo_core::{Error, Result};
use serde::Serialize;

#[derive(Debug, Clone, Copy)]
pub struct GraphLimits {
    pub maximum_nodes: usize,
    pub maximum_edges: usize,
    pub maximum_degree: usize,
    /// Padded incoming message indices plus node restoration permutations.
    pub maximum_reduction_indices: usize,
    pub maximum_feature_elements: usize,
}
impl Default for GraphLimits {
    fn default() -> Self {
        Self {
            maximum_nodes: 500_000,
            maximum_edges: 4_000_000,
            maximum_degree: 1024,
            maximum_reduction_indices: 32_000_000,
            maximum_feature_elements: 64_000_000,
        }
    }
}
#[derive(Debug)]
pub struct PreparedGraph {
    pub(super) nodes: Matrix,
    pub(super) sets: Vec<Set>,
}
#[derive(Debug)]
pub(super) struct Set {
    pub name: String,
    pub features: Matrix,
    pub senders: Vec<i32>,
    pub receivers: Vec<i32>,
    pub reduction: ReductionPlan,
}
impl PreparedGraph {
    pub fn new(
        record: GraphRecord,
        limits: GraphLimits,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        check(&cancelled)?;
        if record.schema != contract::SCHEMA {
            return Err(Error::Unsupported("MGN graph schema"));
        }
        if [
            limits.maximum_nodes,
            limits.maximum_edges,
            limits.maximum_degree,
            limits.maximum_reduction_indices,
            limits.maximum_feature_elements,
        ]
        .contains(&0)
        {
            return Err(Error::InvalidInput("MGN graph limits"));
        }
        contract::names(
            &record
                .edge_sets
                .iter()
                .map(|e| e.name.clone())
                .collect::<Vec<_>>(),
        )?;
        let n = record.nodes.rows;
        if n > limits.maximum_nodes || n > i32::MAX as usize {
            return Err(Error::ResourceLimit("MGN nodes"));
        }
        record.nodes.validate(limits.maximum_feature_elements)?;
        let mut total_edges = 0usize;
        let mut feature_budget = limits.maximum_feature_elements - record.nodes.values.len();
        // Validate every record before allocating index expansions.
        for set in &record.edge_sets {
            check(&cancelled)?;
            let e = set.edges.len();
            total_edges = total_edges
                .checked_add(e)
                .ok_or(Error::ResourceLimit("MGN edges"))?;
            if total_edges > limits.maximum_edges || e >= i32::MAX as usize {
                return Err(Error::ResourceLimit("MGN edges"));
            }
            set.features.validate(feature_budget)?;
            feature_budget -= set.features.values.len();
            if set.features.rows != e
                || set
                    .edges
                    .iter()
                    .any(|[a, b]| *a as usize >= n || *b as usize >= n)
            {
                return Err(Error::InvalidInput("MGN edges or feature rows"));
            }
        }
        let mut budget = limits.maximum_reduction_indices;
        let mut sets = Vec::with_capacity(record.edge_sets.len());
        for set in record.edge_sets {
            let e = set.edges.len();
            let reduction = ReductionPlan::new(
                n,
                &set.edges,
                limits.maximum_degree,
                &mut budget,
                &cancelled,
            )?;
            let mut senders = Vec::with_capacity(e);
            let mut receivers = Vec::with_capacity(e);
            for (i, [a, b]) in set.edges.into_iter().enumerate() {
                if i % 4096 == 0 {
                    check(&cancelled)?;
                }
                senders.push(a as i32);
                receivers.push(b as i32);
            }
            sets.push(Set {
                name: set.name,
                features: set.features,
                senders,
                receivers,
                reduction,
            });
        }
        check(&cancelled)?;
        Ok(Self {
            nodes: record.nodes,
            sets,
        })
    }
    pub fn reduction_statistics(&self) -> ReductionStatistics {
        let padded_message_indices = self.sets.iter().map(|s| s.reduction.incoming.len()).sum();
        let node_restore_indices = self.sets.iter().map(|s| s.reduction.restore.len()).sum();
        ReductionStatistics {
            groups: self.sets.iter().map(|s| s.reduction.groups.len()).sum(),
            padded_message_indices,
            node_restore_indices,
            total_indices: padded_message_indices + node_restore_indices,
            maximum_degree: self
                .sets
                .iter()
                .map(|s| s.reduction.maximum_degree)
                .max()
                .unwrap_or(0),
            legacy_padded_message_indices: self.sets.iter().try_fold(0usize, |sum, s| {
                self.node_count()
                    .checked_mul(s.reduction.maximum_degree)
                    .and_then(|x| sum.checked_add(x))
            }),
        }
    }
    pub fn node_count(&self) -> usize {
        self.nodes.rows
    }
    pub fn edge_set_count(&self) -> usize {
        self.sets.len()
    }
    pub fn node_feature_width(&self) -> usize {
        self.nodes.columns
    }
}
pub(super) fn check(cancelled: &impl Fn() -> bool) -> Result<()> {
    if cancelled() {
        Err(Error::Cancelled)
    } else {
        Ok(())
    }
}

/// Logical host index counts, independent of backend allocation/caching.
#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize)]
pub struct ReductionStatistics {
    pub groups: usize,
    pub padded_message_indices: usize,
    pub node_restore_indices: usize,
    pub total_indices: usize,
    pub maximum_degree: usize,
    /// Previous rectangular-layout count; None means it would overflow usize.
    pub legacy_padded_message_indices: Option<usize>,
}
