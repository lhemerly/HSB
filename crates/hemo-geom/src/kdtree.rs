//! Immutable, balanced three-dimensional point queries in SI coordinates.
use crate::Point3;
use hemo_core::{Error, Result};
use std::{cmp::Ordering, collections::BinaryHeap};

#[derive(Debug, Clone, Copy)]
pub struct Neighbor {
    pub index: usize,
    pub point: Point3<f64>,
    pub distance_m: f64,
}

struct Node {
    point: usize,
    axis: usize,
    children: [Option<usize>; 2],
}

#[derive(Clone, Copy, Debug)]
struct Candidate {
    index: usize,
    squared: f64,
}
impl PartialEq for Candidate {
    fn eq(&self, other: &Self) -> bool {
        self.cmp(other) == Ordering::Equal
    }
}
impl Eq for Candidate {}
impl PartialOrd for Candidate {
    fn partial_cmp(&self, other: &Self) -> Option<Ordering> {
        Some(self.cmp(other))
    }
}
impl Ord for Candidate {
    fn cmp(&self, other: &Self) -> Ordering {
        self.squared
            .total_cmp(&other.squared)
            .then(self.index.cmp(&other.index))
    }
}

/// Borrows the points, preventing stale indices after deformation. Duplicates
/// retain their original indices. Equal-distance results are ordered by index.
pub struct PointIndex<'a> {
    points: &'a [Point3<f64>],
    nodes: Vec<Node>,
}
impl<'a> PointIndex<'a> {
    pub fn new(points: &'a [Point3<f64>]) -> Result<Self> {
        if points.is_empty() {
            return Err(Error::InvalidInput("point index is empty"));
        }
        if points.len() > 5_000_000 {
            return Err(Error::ResourceLimit("point index size"));
        }
        for &p in points {
            validate(p)?;
        }
        let mut result = Self {
            points,
            nodes: Vec::with_capacity(points.len()),
        };
        result.build(&mut (0..points.len()).collect::<Vec<_>>());
        Ok(result)
    }
    fn build(&mut self, indices: &mut [usize]) -> Option<usize> {
        if indices.is_empty() {
            return None;
        }
        let mut min = self.points[indices[0]];
        let mut max = min;
        for &i in indices.iter() {
            for a in 0..3 {
                min[a] = min[a].min(self.points[i][a]);
                max[a] = max[a].max(self.points[i][a]);
            }
        }
        let axis = (0..3)
            .max_by(|&a, &b| (max[a] - min[a]).total_cmp(&(max[b] - min[b])))
            .expect("three axes");
        let middle = indices.len() / 2;
        indices.select_nth_unstable_by(middle, |&a, &b| {
            self.points[a][axis]
                .total_cmp(&self.points[b][axis])
                .then(a.cmp(&b))
        });
        let id = self.nodes.len();
        self.nodes.push(Node {
            point: indices[middle],
            axis,
            children: [None, None],
        });
        let (left, right) = indices.split_at_mut(middle);
        let children = [self.build(left), self.build(&mut right[1..])];
        self.nodes[id].children = children;
        Some(id)
    }
    pub fn nearest(&self, point: Point3<f64>) -> Result<Neighbor> {
        Ok(self.nearest_k(point, 1)?[0])
    }
    /// Returns min(k, point_count) neighbors. The requested allocation is bounded
    /// by the index size; zero is invalid.
    pub fn nearest_k(&self, point: Point3<f64>, k: usize) -> Result<Vec<Neighbor>> {
        validate(point)?;
        if k == 0 {
            return Err(Error::InvalidInput("neighbor count must be positive"));
        }
        let k = k.min(self.points.len());
        let mut heap = BinaryHeap::<Candidate>::new();
        let mut stack = vec![(0, 0.0)];
        while let Some((id, lower_squared)) = stack.pop() {
            if heap.len() == k && lower_squared > heap.peek().expect("nonempty heap").squared {
                continue;
            }
            let node = &self.nodes[id];
            let delta = self.points[node.point] - point;
            let candidate = Candidate {
                index: node.point,
                squared: delta.norm_squared(),
            };
            if heap.len() < k {
                heap.push(candidate);
            } else if candidate < *heap.peek().expect("nonempty heap") {
                heap.pop();
                heap.push(candidate);
            }
            let near = usize::from(delta[node.axis] < 0.0);
            // Split-plane distance is a valid (possibly loose) lower bound.
            if let Some(far) = node.children[1 - near] {
                stack.push((far, delta[node.axis].powi(2)));
            }
            if let Some(near) = node.children[near] {
                stack.push((near, lower_squared));
            }
        }
        Ok(heap
            .into_sorted_vec()
            .into_iter()
            .map(|c| self.neighbor(c))
            .collect())
    }
    /// All points in the closed ball, sorted by distance/index. Exceeding the
    /// caller's result bound is an error, never silent truncation.
    pub fn within_radius(
        &self,
        point: Point3<f64>,
        radius_m: f64,
        max_results: usize,
    ) -> Result<Vec<Neighbor>> {
        validate(point)?;
        if !radius_m.is_finite() || !(0.0..=4e6).contains(&radius_m) {
            return Err(Error::InvalidInput("invalid point query radius"));
        }
        let mut found = Vec::new();
        let mut stack = vec![(0, 0.0)];
        let squared = radius_m.powi(2);
        while let Some((id, lower)) = stack.pop() {
            if lower > squared {
                continue;
            }
            let node = &self.nodes[id];
            let delta = self.points[node.point] - point;
            if delta.norm_squared() <= squared {
                if found.len() == max_results {
                    return Err(Error::ResourceLimit("point query results"));
                }
                found.push(Candidate {
                    index: node.point,
                    squared: delta.norm_squared(),
                });
            }
            let near = usize::from(delta[node.axis] < 0.0);
            if let Some(far) = node.children[1 - near] {
                stack.push((far, delta[node.axis].powi(2)));
            }
            if let Some(near) = node.children[near] {
                stack.push((near, lower));
            }
        }
        found.sort_unstable();
        Ok(found.into_iter().map(|c| self.neighbor(c)).collect())
    }
    fn neighbor(&self, c: Candidate) -> Neighbor {
        Neighbor {
            index: c.index,
            point: self.points[c.index],
            distance_m: c.squared.sqrt(),
        }
    }
}

fn validate(p: Point3<f64>) -> Result<()> {
    if p.iter().any(|v| !v.is_finite() || v.abs() > 1e6) {
        return Err(Error::InvalidInput("invalid point query coordinates"));
    }
    Ok(())
}
