use hemo_core::{Error, Result};
use hemo_geom::{centerline::CenterlineGraph, extraction::TerminalNodes};
use std::collections::{BTreeMap, HashMap, HashSet, VecDeque};

/// A branch is identified by the requested terminals downstream of it. This is
/// independent of extraction's node order and temporary sequential branch IDs.
#[derive(Clone)]
pub(crate) struct BranchLayout(BTreeMap<Vec<usize>, u32>);
impl BranchLayout {
    pub(crate) fn new(graph: &CenterlineGraph, terminals: &TerminalNodes) -> Result<Self> {
        if terminals.targets.is_empty() || terminals.targets.len() > 4096 {
            return Err(Error::ResourceLimit("revision terminal count"));
        }
        let leaves = terminals.targets.iter().copied().collect::<HashSet<_>>();
        if leaves.len() != terminals.targets.len() || leaves.contains(&terminals.source) {
            return Err(Error::InvalidInput("revision terminal identities"));
        }
        let mut outgoing: HashMap<usize, Vec<usize>> = HashMap::new();
        let mut incoming: HashMap<usize, usize> = HashMap::new();
        let mut endpoints = HashSet::new();
        for (i, branch) in graph.branches().iter().enumerate() {
            let a = branch.nodes[0];
            let b = *branch.nodes.last().expect("branch points");
            outgoing.entry(a).or_default().push(i);
            *incoming.entry(b).or_default() += 1;
            endpoints.extend([a, b]);
        }
        if !endpoints.contains(&terminals.source) {
            return Err(Error::InvalidInput(
                "revision source is not a branch endpoint",
            ));
        }
        for &node in &endpoints {
            let degree_in = incoming.get(&node).copied().unwrap_or(0);
            let degree_out = outgoing.get(&node).map_or(0, Vec::len);
            if degree_in != usize::from(node != terminals.source)
                || (degree_out == 0) != leaves.contains(&node)
                || (node != terminals.source && degree_out == 1)
            {
                return Err(Error::Unsupported(
                    "revision refresh requires a compressed directed tree",
                ));
            }
        }
        if !leaves.is_subset(&endpoints) {
            return Err(Error::InvalidInput(
                "revision target is not a branch endpoint",
            ));
        }
        let mut queue = VecDeque::from([terminals.source]);
        let mut order = Vec::new();
        while let Some(node) = queue.pop_front() {
            if let Some(children) = outgoing.get(&node) {
                for &b in children {
                    order.push(b);
                    queue.push_back(*graph.branches()[b].nodes.last().expect("branch points"));
                }
            }
        }
        if order.len() != graph.branches().len() {
            return Err(Error::Unsupported(
                "revision centerline tree is disconnected",
            ));
        }
        let mut descendants = terminals
            .targets
            .iter()
            .enumerate()
            .map(|(i, &n)| (n, vec![i]))
            .collect::<HashMap<_, _>>();
        let mut keys = BTreeMap::new();
        let mut members = 0usize;
        for &i in order.iter().rev() {
            let branch = &graph.branches()[i];
            let a = branch.nodes[0];
            let b = *branch.nodes.last().expect("branch points");
            let mut key = descendants
                .get(&b)
                .ok_or(Error::InvalidInput("missing descendant terminal"))?
                .clone();
            key.sort_unstable();
            members = members.saturating_add(key.len());
            if members > 1_000_000 {
                return Err(Error::ResourceLimit("branch correspondence size"));
            }
            descendants.entry(a).or_default().extend_from_slice(&key);
            if keys.insert(key, branch.id).is_some() {
                return Err(Error::Unsupported("ambiguous branch correspondence"));
            }
        }
        Ok(Self(keys))
    }
    pub(crate) fn remap(
        &self,
        graph: &CenterlineGraph,
        terminals: &TerminalNodes,
    ) -> Result<CenterlineGraph> {
        let new = Self::new(graph, terminals)?;
        if self.0.len() != new.0.len() || self.0.keys().ne(new.0.keys()) {
            return Err(Error::Numerical(
                "intervention changed centerline branch topology",
            ));
        }
        let mapping = new
            .0
            .iter()
            .map(|(key, &id)| (id, self.0[key]))
            .collect::<HashMap<_, _>>();
        let mut branches = graph.branches().to_vec();
        for branch in &mut branches {
            branch.id = mapping[&branch.id];
        }
        CenterlineGraph::new(graph.nodes().to_vec(), branches)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use hemo_geom::{
        Point3,
        centerline::{Branch, CenterlineNode},
    };
    fn graph(ids: [u32; 3], swapped: bool) -> CenterlineGraph {
        let nodes = [
            Point3::origin(),
            Point3::new(0.0, 0.0, 0.01),
            Point3::new(0.01, 0.0, 0.02),
            Point3::new(-0.01, 0.0, 0.02),
        ]
        .into_iter()
        .map(|position_m| CenterlineNode {
            position_m,
            radius_m: 0.001,
        })
        .collect();
        let mut branches = vec![
            Branch {
                id: ids[0],
                nodes: vec![0, 1],
            },
            Branch {
                id: ids[1],
                nodes: vec![1, 2],
            },
            Branch {
                id: ids[2],
                nodes: vec![1, 3],
            },
        ];
        if swapped {
            branches.swap(1, 2);
        }
        CenterlineGraph::new(nodes, branches).unwrap()
    }
    #[test]
    fn stable_branch_ids_follow_terminal_topology_not_extraction_order() {
        let terminals = TerminalNodes {
            source: 0,
            targets: vec![2, 3],
        };
        let old = graph([42, 99, 7], false);
        let layout = BranchLayout::new(&old, &terminals).unwrap();
        let mapped = layout.remap(&graph([0, 1, 2], true), &terminals).unwrap();
        for branch in mapped.branches() {
            assert_eq!(
                branch.id,
                old.branches()
                    .iter()
                    .find(|b| b.nodes == branch.nodes)
                    .unwrap()
                    .id
            );
        }
        let wrong = TerminalNodes {
            source: 2,
            targets: vec![0, 3],
        };
        assert!(layout.remap(&mapped, &wrong).is_err());
    }
}
