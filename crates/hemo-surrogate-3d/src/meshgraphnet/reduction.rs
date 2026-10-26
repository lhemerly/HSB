//! Deterministic incoming-edge layout. Grouping changes only zero padding;
//! original edge order within each receiver and original node order survive.
use super::graph::check;
use hemo_core::{Error, Result};

#[derive(Debug)]
pub(super) struct ReductionGroup {
    pub rows: usize,
    pub width: usize,
    pub offset: usize,
}

#[derive(Debug)]
pub(super) struct ReductionPlan {
    pub incoming: Vec<i32>,
    pub groups: Vec<ReductionGroup>,
    /// Gather from concatenated group rows back to the original node order.
    /// Empty means the rectangular plan already uses original node order.
    pub restore: Vec<i32>,
    pub maximum_degree: usize,
}

fn bucket(degree: usize) -> usize {
    if degree == 0 {
        0
    } else {
        // 0, 1, 2, 3..4, 5..8, ... . The admitted edge count fits i32.
        (usize::BITS - (degree - 1).leading_zeros()) as usize + 1
    }
}

impl ReductionPlan {
    /// Endpoints and nonempty dimensions have already passed graph admission.
    /// The budget counts padded messages AND the restoration permutation.
    pub fn new(
        nodes: usize,
        edges: &[[u32; 2]],
        maximum_degree: usize,
        budget: &mut usize,
        cancelled: &impl Fn() -> bool,
    ) -> Result<Self> {
        check(cancelled)?;
        let mut counts = vec![0usize; nodes];
        for (i, edge) in edges.iter().enumerate() {
            if i % 4096 == 0 {
                check(cancelled)?;
            }
            let count = &mut counts[edge[1] as usize];
            *count += 1;
            if *count > maximum_degree {
                return Err(Error::ResourceLimit("MGN incoming degree"));
            }
        }
        let mut sizes = vec![(0usize, 0usize); usize::BITS as usize + 1];
        for (i, &count) in counts.iter().enumerate() {
            if i % 4096 == 0 {
                check(cancelled)?;
            }
            let (rows, width) = &mut sizes[bucket(count)];
            *rows += 1;
            *width = (*width).max(count);
        }
        let mut lookup = vec![0usize; sizes.len()];
        let mut groups = Vec::new();
        let mut size = 0usize;
        let mut row_starts = Vec::new();
        let mut rows_before = 0usize;
        for (b, &(rows, width)) in sizes.iter().enumerate() {
            if rows == 0 {
                continue;
            }
            lookup[b] = groups.len();
            row_starts.push(rows_before);
            rows_before += rows;
            groups.push(ReductionGroup {
                rows,
                width,
                offset: size,
            });
            size = rows
                .checked_mul(width)
                .and_then(|v| size.checked_add(v))
                .ok_or(Error::ResourceLimit("MGN reduction size"))?;
        }
        let compact_total = size
            .checked_add(nodes)
            .ok_or(Error::ResourceLimit("MGN reduction size"))?;
        let degree = groups.iter().map(|g| g.width).max().unwrap_or(0);
        // A regular/low-degree graph can cost less without a permutation. Choose
        // by actual total index storage, before either expansion is allocated.
        let rectangular = nodes.checked_mul(degree).filter(|&v| v <= compact_total);
        if let Some(size) = rectangular {
            if size > *budget {
                return Err(Error::ResourceLimit("MGN reduction size"));
            }
            check(cancelled)?;
            let mut incoming = vec![edges.len() as i32; size];
            counts.fill(0);
            for (i, edge) in edges.iter().enumerate() {
                if i % 4096 == 0 {
                    check(cancelled)?;
                }
                let node = edge[1] as usize;
                incoming[node * degree + counts[node]] = i as i32;
                counts[node] += 1;
            }
            check(cancelled)?;
            *budget -= size;
            return Ok(Self {
                incoming,
                groups: vec![ReductionGroup {
                    rows: nodes,
                    width: degree,
                    offset: 0,
                }],
                restore: Vec::new(),
                maximum_degree: degree,
            });
        }
        let total = compact_total;
        if total > *budget {
            return Err(Error::ResourceLimit("MGN reduction size"));
        }
        check(cancelled)?;
        let mut incoming = vec![edges.len() as i32; size];
        let mut restore = vec![0i32; nodes];
        let mut cursors = vec![0usize; nodes];
        let mut used_rows = vec![0usize; groups.len()];
        for (i, &count) in counts.iter().enumerate() {
            if i % 4096 == 0 {
                check(cancelled)?;
            }
            let g = lookup[bucket(count)];
            let row = used_rows[g];
            used_rows[g] += 1;
            restore[i] = (row_starts[g] + row) as i32;
            cursors[i] = groups[g].offset + row * groups[g].width;
        }
        for (i, edge) in edges.iter().enumerate() {
            if i % 4096 == 0 {
                check(cancelled)?;
            }
            let cursor = &mut cursors[edge[1] as usize];
            incoming[*cursor] = i as i32;
            *cursor += 1;
        }
        check(cancelled)?;
        *budget -= total;
        Ok(Self {
            incoming,
            maximum_degree: groups.iter().map(|g| g.width).max().unwrap_or(0),
            groups,
            restore,
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn regular_graph_keeps_identity_layout_when_it_uses_fewer_indices() {
        let edges = [[0, 2], [2, 0], [1, 1]];
        let mut budget = 3;
        let plan = ReductionPlan::new(3, &edges, 1, &mut budget, &|| false).unwrap();
        assert_eq!(budget, 0);
        assert_eq!(plan.incoming, [1, 2, 0]);
        assert!(plan.restore.is_empty());
        assert_eq!(plan.groups.len(), 1);
        assert_eq!((plan.groups[0].rows, plan.groups[0].width), (3, 1));
    }

    #[test]
    fn groups_preserve_every_message_in_order_and_restore_isolated_nodes() {
        // Include every bucket boundary, a zero row, repeated edges and self edges.
        let degrees = [0, 1, 2, 3, 4, 5, 8, 9, 16, 17, 31, 32, 33, 1024];
        let mut edges = Vec::new();
        for k in 0..1024 {
            for (node, &degree) in degrees.iter().enumerate().rev() {
                if k < degree {
                    edges.push([((node + k) % degrees.len()) as u32, node as u32]);
                }
            }
        }
        let mut budget = 10_000;
        let p = ReductionPlan::new(degrees.len(), &edges, 1024, &mut budget, &|| false).unwrap();
        assert!(p.incoming.len() <= 2 * edges.len());
        assert_eq!(10_000 - budget, p.incoming.len() + degrees.len());
        let mut rows = Vec::new();
        for group in &p.groups {
            for row in 0..group.rows {
                let start = group.offset + row * group.width;
                rows.push(p.incoming[start..start + group.width].to_vec());
            }
        }
        let mut permutation = p.restore.clone();
        permutation.sort_unstable();
        assert_eq!(permutation, (0..degrees.len() as i32).collect::<Vec<_>>());
        for node in 0..degrees.len() {
            let actual = rows[p.restore[node] as usize]
                .iter()
                .copied()
                .filter(|&i| i != edges.len() as i32)
                .collect::<Vec<_>>();
            let expected = edges
                .iter()
                .enumerate()
                .filter(|(_, e)| e[1] as usize == node)
                .map(|(i, _)| i as i32)
                .collect::<Vec<_>>();
            assert_eq!(actual, expected);
        }
        let mut exact = p.incoming.len() + p.restore.len();
        ReductionPlan::new(degrees.len(), &edges, 1024, &mut exact, &|| false).unwrap();
        assert_eq!(exact, 0);
        for (limit, mut available) in [
            (1023, 10_000),
            (1024, p.incoming.len() + p.restore.len() - 1),
        ] {
            let before = available;
            assert!(
                ReductionPlan::new(degrees.len(), &edges, limit, &mut available, &|| false)
                    .is_err()
            );
            assert_eq!(before, available);
        }
    }
}
