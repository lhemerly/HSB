//! f32 tree semantics compatible with the inspected torch-cluster CPU adapter:
//! nanoflann 1.3.2, leaf size 10, unsorted radius traversal and first-visited ties.
//! Adapted from nanoflann; see LICENSE-nanoflann.txt for its BSD notice.
use super::{Work, distance_squared};
use hemo_core::{Error, Result};

#[derive(Clone, Copy)]
struct Bounds {
    low: [f32; 3],
    high: [f32; 3],
}

#[derive(Clone, Copy)]
enum Node {
    Leaf {
        start: usize,
        end: usize,
    },
    Split {
        axis: usize,
        low: f32,
        high: f32,
        left: usize,
        right: usize,
    },
}

pub(super) struct Tree<'a> {
    points: &'a [[f32; 3]],
    order: Vec<usize>,
    nodes: Vec<Node>,
    bounds: Bounds,
}

impl<'a> Tree<'a> {
    pub fn new(points: &'a [[f32; 3]], work: &mut Work<'_>) -> Result<Self> {
        if points.is_empty() {
            return Err(Error::InvalidInput("empty SEGNN spatial index"));
        }
        let mut tree = Self {
            points,
            order: (0..points.len()).collect(),
            nodes: Vec::new(),
            bounds: Bounds {
                low: points[0],
                high: points[0],
            },
        };
        let mut bounds = tree.extent(0, points.len(), work)?;
        tree.build(0, points.len(), &mut bounds, 0, work)?;
        tree.bounds = bounds;
        Ok(tree)
    }

    fn extent(&self, start: usize, end: usize, work: &mut Work<'_>) -> Result<Bounds> {
        work.spatial((end - start) as u64)?;
        let mut bounds = Bounds {
            low: self.points[self.order[start]],
            high: self.points[self.order[start]],
        };
        for &i in &self.order[start + 1..end] {
            for axis in 0..3 {
                bounds.low[axis] = bounds.low[axis].min(self.points[i][axis]);
                bounds.high[axis] = bounds.high[axis].max(self.points[i][axis]);
            }
        }
        Ok(bounds)
    }

    fn build(
        &mut self,
        start: usize,
        end: usize,
        bounds: &mut Bounds,
        depth: usize,
        work: &mut Work<'_>,
    ) -> Result<usize> {
        if depth > 128 {
            return Err(Error::ResourceLimit("SEGNN spatial tree depth"));
        }
        work.spatial(1)?;
        let node = self.nodes.len();
        self.nodes.push(Node::Leaf { start, end });
        if end - start <= 10 {
            *bounds = self.extent(start, end, work)?;
        } else {
            let actual = self.extent(start, end, work)?;
            let max_span = (0..3)
                .map(|a| bounds.high[a] - bounds.low[a])
                .fold(0.0f32, f32::max);
            let mut axis = 0;
            let mut spread = -1.0f32;
            for a in 0..3 {
                if bounds.high[a] - bounds.low[a] > (1.0f32 - 0.00001f32) * max_span
                    && actual.high[a] - actual.low[a] > spread
                {
                    axis = a;
                    spread = actual.high[a] - actual.low[a];
                }
            }
            let cut = ((bounds.low[axis] + bounds.high[axis]) / 2.0)
                .clamp(actual.low[axis], actual.high[axis]);
            let count = end - start;
            let mut left = 0usize;
            let mut right = count - 1;
            loop {
                while left <= right && self.points[self.order[start + left]][axis] < cut {
                    left += 1;
                }
                while right > 0
                    && left <= right
                    && self.points[self.order[start + right]][axis] >= cut
                {
                    right -= 1;
                }
                if left > right || right == 0 {
                    break;
                }
                self.order.swap(start + left, start + right);
                left += 1;
                right -= 1;
            }
            let lower = left;
            right = count - 1;
            loop {
                while left <= right && self.points[self.order[start + left]][axis] <= cut {
                    left += 1;
                }
                while right > 0
                    && left <= right
                    && self.points[self.order[start + right]][axis] > cut
                {
                    right -= 1;
                }
                if left > right || right == 0 {
                    break;
                }
                self.order.swap(start + left, start + right);
                left += 1;
                right -= 1;
            }
            let split = if lower > count / 2 {
                lower
            } else if left < count / 2 {
                left
            } else {
                count / 2
            };
            if split == 0 || split == count {
                return Err(Error::Numerical("SEGNN spatial partition"));
            }
            let mut a = *bounds;
            a.high[axis] = cut;
            let child_a = self.build(start, start + split, &mut a, depth + 1, work)?;
            let mut b = *bounds;
            b.low[axis] = cut;
            let child_b = self.build(start + split, end, &mut b, depth + 1, work)?;
            self.nodes[node] = Node::Split {
                axis,
                low: a.high[axis],
                high: b.low[axis],
                left: child_a,
                right: child_b,
            };
            for a_axis in 0..3 {
                bounds.low[a_axis] = a.low[a_axis].min(b.low[a_axis]);
                bounds.high[a_axis] = a.high[a_axis].max(b.high[a_axis]);
            }
        }
        Ok(node)
    }

    pub fn nearest(&self, point: [f32; 3], work: &mut Work<'_>) -> Result<usize> {
        let mut query = Query::Nearest {
            index: None,
            distance: f32::MAX,
        };
        self.search(point, &mut query, work)?;
        match query {
            Query::Nearest {
                index: Some(index), ..
            } => Ok(index),
            _ => Err(Error::Numerical("SEGNN nearest vertex")),
        }
    }

    pub fn radius(
        &self,
        vertex: usize,
        radius_squared: f32,
        maximum: usize,
        work: &mut Work<'_>,
    ) -> Result<Vec<u32>> {
        let mut query = Query::Radius {
            radius_squared,
            excluded: vertex,
            maximum,
            indices: Vec::new(),
        };
        self.search(self.points[vertex], &mut query, work)?;
        match query {
            Query::Radius { indices, .. } => Ok(indices),
            _ => unreachable!(),
        }
    }

    fn search(&self, point: [f32; 3], query: &mut Query, work: &mut Work<'_>) -> Result<()> {
        let mut distances = [0.0f32; 3];
        let mut minimum = 0.0f32;
        for axis in 0..3 {
            if point[axis] < self.bounds.low[axis] {
                distances[axis] = (point[axis] - self.bounds.low[axis]).powi(2);
                minimum += distances[axis];
            }
            if point[axis] > self.bounds.high[axis] {
                distances[axis] = (point[axis] - self.bounds.high[axis]).powi(2);
                minimum += distances[axis];
            }
        }
        self.visit(0, point, minimum, distances, query, work)
    }

    fn visit(
        &self,
        node: usize,
        point: [f32; 3],
        minimum: f32,
        mut distances: [f32; 3],
        query: &mut Query,
        work: &mut Work<'_>,
    ) -> Result<()> {
        work.spatial(1)?;
        if query.sufficient() {
            return Ok(());
        }
        match self.nodes[node] {
            Node::Leaf { start, end } => {
                work.spatial((end - start) as u64)?;
                for &index in &self.order[start..end] {
                    query.add(index, distance_squared(point, self.points[index]));
                    if query.sufficient() {
                        break;
                    }
                }
            }
            Node::Split {
                axis,
                low,
                high,
                left,
                right,
            } => {
                let (near, far, cut_distance) = if (point[axis] - low) + (point[axis] - high) < 0.0
                {
                    (left, right, (point[axis] - high).powi(2))
                } else {
                    (right, left, (point[axis] - low).powi(2))
                };
                self.visit(near, point, minimum, distances, query, work)?;
                let other_minimum = minimum + cut_distance - distances[axis];
                distances[axis] = cut_distance;
                if !query.sufficient() && other_minimum <= query.worst() {
                    self.visit(far, point, other_minimum, distances, query, work)?;
                }
            }
        }
        Ok(())
    }
}

enum Query {
    Nearest {
        index: Option<usize>,
        distance: f32,
    },
    Radius {
        radius_squared: f32,
        excluded: usize,
        maximum: usize,
        indices: Vec<u32>,
    },
}
impl Query {
    fn add(&mut self, index: usize, distance: f32) {
        match self {
            Self::Nearest {
                index: best,
                distance: best_distance,
            } if distance < *best_distance => {
                *best = Some(index);
                *best_distance = distance;
            }
            Self::Radius {
                radius_squared,
                excluded,
                maximum,
                indices,
            } if distance < *radius_squared && index != *excluded && indices.len() < *maximum => {
                indices.push(index as u32)
            }
            _ => (),
        }
    }
    fn worst(&self) -> f32 {
        match self {
            Self::Nearest { distance, .. } => *distance,
            Self::Radius { radius_squared, .. } => *radius_squared,
        }
    }
    fn sufficient(&self) -> bool {
        matches!(self, Self::Radius { maximum, indices, .. } if indices.len() == *maximum)
    }
}
