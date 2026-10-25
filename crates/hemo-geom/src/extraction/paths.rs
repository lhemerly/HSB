use super::{CenterlineOptions, Edge, Lumen, TerminalNodes};
use crate::centerline::{Branch, CenterlineGraph, CenterlineNode};
use hemo_core::{Error, Result};
use std::{
    cmp::Ordering,
    collections::{BinaryHeap, HashMap, HashSet},
};

#[derive(Clone, Copy)]
pub(super) struct Visit {
    pub(super) node: usize,
    pub(super) cost: f64,
}
impl PartialEq for Visit {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Visit {}
impl PartialOrd for Visit {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Visit {
    fn cmp(&self, other: &Self) -> Ordering {
        other
            .cost
            .total_cmp(&self.cost)
            .then(other.node.cmp(&self.node))
    }
}

pub(super) fn trace(
    nodes: &[CenterlineNode],
    adjacency: &[Vec<Edge>],
    terminals: &[usize],
    lumen: &Lumen<'_>,
    options: CenterlineOptions,
) -> Result<(CenterlineGraph, TerminalNodes)> {
    let root = terminals[0];
    let terminal_set: HashSet<_> = terminals.iter().copied().collect();
    let mut distance = vec![f64::INFINITY; nodes.len()];
    let mut parent = vec![None; nodes.len()];
    let mut queue = BinaryHeap::new();
    distance[root] = 0.0;
    queue.push(Visit {
        node: root,
        cost: 0.0,
    });
    while let Some(Visit { node, cost }) = queue.pop() {
        if cost > distance[node] {
            continue;
        }
        // Outlets cannot serve as shortcuts into other outlet branches.
        if node != root && terminal_set.contains(&node) {
            continue;
        }
        for edge in &adjacency[node] {
            let next = cost + edge.cost;
            if next < distance[edge.to] {
                distance[edge.to] = next;
                parent[edge.to] = Some(node);
                queue.push(Visit {
                    node: edge.to,
                    cost: next,
                });
            }
        }
    }
    let mut used = vec![false; nodes.len()];
    used[root] = true;
    for &target in &terminals[1..] {
        if !distance[target].is_finite() {
            return Err(Error::Numerical(
                "Voronoi graph does not connect all requested terminals",
            ));
        }
        let mut current = target;
        while !used[current] {
            used[current] = true;
            current = parent[current].ok_or(Error::Numerical("centerline predecessor chain"))?;
        }
    }
    let mut children = vec![Vec::new(); nodes.len()];
    for (i, &selected) in used.iter().enumerate() {
        if selected && i != root {
            children[parent[i].ok_or(Error::Numerical("centerline predecessor chain"))?].push(i);
        }
    }
    let mut chains = Vec::new();
    let mut starts = vec![root];
    while let Some(start) = starts.pop() {
        for &child in &children[start] {
            let mut chain = vec![start, child];
            let mut current = child;
            while children[current].len() == 1 && !terminal_set.contains(&current) {
                current = children[current][0];
                chain.push(current);
            }
            chains.push(chain);
            starts.push(current);
        }
    }
    let mut result_nodes = Vec::new();
    let mut anchors = HashMap::new();
    let mut branches = Vec::new();
    for chain in chains {
        let samples = resample(
            &chain.iter().map(|&i| nodes[i]).collect::<Vec<_>>(),
            lumen,
            options,
        )?;
        let sample_count = samples.len();
        let mut indices = Vec::with_capacity(sample_count);
        for (i, node) in samples.into_iter().enumerate() {
            let anchor = if i == 0 {
                Some(chain[0])
            } else if i + 1 == sample_count {
                Some(*chain.last().expect("branch endpoints"))
            } else {
                None
            };
            if let Some(id) = anchor.and_then(|old| anchors.get(&old).copied()) {
                indices.push(id);
                continue;
            }
            if result_nodes.len() >= options.limits.output_nodes.min(1_000_000) {
                return Err(Error::ResourceLimit("centerline output nodes"));
            }
            let id = result_nodes.len();
            result_nodes.push(node);
            indices.push(id);
            if let Some(old) = anchor {
                anchors.insert(old, id);
            }
        }
        branches.push(Branch {
            id: branches.len() as u32,
            nodes: indices,
        });
    }
    let graph = CenterlineGraph::new(result_nodes, branches)?;
    let target_nodes = terminals[1..]
        .iter()
        .map(|id| {
            anchors
                .get(id)
                .copied()
                .ok_or(Error::Numerical("centerline target correspondence"))
        })
        .collect::<Result<_>>()?;
    let source = *anchors
        .get(&root)
        .ok_or(Error::Numerical("centerline source correspondence"))?;
    Ok((
        graph,
        TerminalNodes {
            source,
            targets: target_nodes,
        },
    ))
}

pub(super) fn resample(
    path: &[CenterlineNode],
    lumen: &Lumen<'_>,
    options: CenterlineOptions,
) -> Result<Vec<CenterlineNode>> {
    let mut arc = vec![0.0];
    for pair in path.windows(2) {
        arc.push(
            arc.last().expect("initial arc") + (pair[1].position_m - pair[0].position_m).norm(),
        );
    }
    let length = *arc.last().expect("path endpoints");
    let steps = (length / options.sample_spacing_m).ceil().max(1.0);
    if !steps.is_finite() || steps + 1.0 > options.limits.output_nodes.min(1_000_000) as f64 {
        return Err(Error::ResourceLimit("centerline resampling size"));
    }
    let mut result = vec![path[0]];
    let mut previous_arc = 0.0;
    for i in 1..=steps as usize {
        let s = (i as f64 * options.sample_spacing_m).min(length);
        let node = if i == steps as usize {
            *path.last().expect("path endpoints")
        } else {
            let j = arc.partition_point(|&v| v < s).clamp(1, arc.len() - 1);
            let fraction = (s - arc[j - 1]) / (arc[j] - arc[j - 1]);
            let p =
                path[j - 1].position_m + (path[j].position_m - path[j - 1].position_m) * fraction;
            lumen
                .node(p)?
                .ok_or(Error::Numerical("centerline interpolation left the lumen"))?
        };
        let last = *result.last().expect("source sample");
        if lumen.segment(last, node)?.is_none() {
            for (&s_corner, &corner) in arc.iter().zip(path) {
                if s_corner > previous_arc + lumen.epsilon && s_corner < s - lumen.epsilon {
                    push_distinct(&mut result, corner, lumen.epsilon, options)?;
                }
            }
        }
        if i == steps as usize
            && (result.last().expect("source sample").position_m - node.position_m).norm()
                <= lumen.epsilon
        {
            *result.last_mut().expect("source sample") = node;
        } else {
            push_distinct(&mut result, node, lumen.epsilon, options)?;
        }
        previous_arc = s;
    }
    for pair in result.windows(2) {
        if lumen.segment(pair[0], pair[1])?.is_none() {
            return Err(Error::Numerical(
                "centerline resampling cannot preserve lumen containment",
            ));
        }
    }
    if result.len() < 2 {
        return Err(Error::Numerical(
            "centerline branch collapses at numerical tolerance",
        ));
    }
    Ok(result)
}
fn push_distinct(
    nodes: &mut Vec<CenterlineNode>,
    node: CenterlineNode,
    epsilon: f64,
    options: CenterlineOptions,
) -> Result<()> {
    if (nodes.last().expect("source sample").position_m - node.position_m).norm() <= epsilon {
        return Ok(());
    }
    if nodes.len() >= options.limits.output_nodes.min(1_000_000) {
        return Err(Error::ResourceLimit("centerline resampling size"));
    }
    nodes.push(node);
    Ok(())
}
