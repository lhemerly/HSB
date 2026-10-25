//! Shared, deterministic graph component and endpoint-degree queries.
use hemo_geom::centerline::CenterlineGraph;
use std::collections::BTreeSet;

pub(crate) fn components(graph: &CenterlineGraph) -> (Vec<Vec<u32>>, Vec<usize>) {
    let mut neighbors = vec![Vec::new(); graph.nodes().len()];
    let mut node_branches = vec![Vec::new(); graph.nodes().len()];
    for branch in graph.branches() {
        for &node in &branch.nodes {
            node_branches[node].push(branch.id);
        }
        for edge in branch.nodes.windows(2) {
            neighbors[edge[0]].push(edge[1]);
            neighbors[edge[1]].push(edge[0]);
        }
    }
    let mut seen = vec![false; neighbors.len()];
    let mut output = Vec::new();
    for start in 0..neighbors.len() {
        if seen[start] {
            continue;
        }
        let mut ids = BTreeSet::new();
        let mut pending = vec![start];
        seen[start] = true;
        while let Some(node) = pending.pop() {
            ids.extend(node_branches[node].iter().copied());
            for &other in &neighbors[node] {
                if !seen[other] {
                    seen[other] = true;
                    pending.push(other);
                }
            }
        }
        output.push(ids.into_iter().collect());
    }
    output.sort();
    (output, neighbors.iter().map(Vec::len).collect())
}
