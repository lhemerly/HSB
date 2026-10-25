//! Exact closest-polyline queries, with a BVH over finite segments.
use crate::{Point3, centerline::CenterlineGraph};
use hemo_core::{Error, Result};
use std::cmp::Ordering;

#[derive(Debug, Clone, Copy)]
pub struct CenterlineProjection {
    pub branch_id: u32,
    pub normalized_s: f64,
    pub position_m: Point3<f64>,
    pub distance_m: f64,
}
#[derive(Clone, Copy)]
struct Segment {
    a: usize,
    b: usize,
    branch: u32,
    s0: f64,
    s1: f64,
}
struct Node {
    lower: Point3<f64>,
    upper: Point3<f64>,
    start: usize,
    end: usize,
    children: Option<(usize, usize)>,
}
pub struct CenterlineIndex<'a> {
    graph: &'a CenterlineGraph,
    segments: Vec<Segment>,
    nodes: Vec<Node>,
}
impl<'a> CenterlineIndex<'a> {
    pub fn new(graph: &'a CenterlineGraph) -> Self {
        let mut segments = Vec::new();
        for branch in graph.branches() {
            let length = graph.branch_length_m(branch.id).expect("validated branch");
            let mut arc = 0.0;
            for pair in branch.nodes.windows(2) {
                let next = arc
                    + (graph.nodes()[pair[1]].position_m - graph.nodes()[pair[0]].position_m)
                        .norm();
                segments.push(Segment {
                    a: pair[0],
                    b: pair[1],
                    branch: branch.id,
                    s0: arc / length,
                    s1: next / length,
                });
                arc = next;
            }
        }
        let mut result = Self {
            graph,
            segments,
            nodes: Vec::new(),
        };
        result.build(0, result.segments.len());
        result
    }
    fn build(&mut self, start: usize, end: usize) -> usize {
        let mut lower = Point3::new(f64::INFINITY, f64::INFINITY, f64::INFINITY);
        let mut upper = Point3::new(f64::NEG_INFINITY, f64::NEG_INFINITY, f64::NEG_INFINITY);
        for segment in &self.segments[start..end] {
            for i in [segment.a, segment.b] {
                let p = self.graph.nodes()[i].position_m;
                for a in 0..3 {
                    lower[a] = lower[a].min(p[a]);
                    upper[a] = upper[a].max(p[a]);
                }
            }
        }
        let index = self.nodes.len();
        self.nodes.push(Node {
            lower,
            upper,
            start,
            end,
            children: None,
        });
        if end - start > 8 {
            let axis = (0..3)
                .max_by(|&a, &b| (upper[a] - lower[a]).total_cmp(&(upper[b] - lower[b])))
                .expect("three axes");
            let middle = (start + end) / 2;
            let points = self.graph.nodes();
            let midpoint =
                |s: &Segment| (points[s.a].position_m[axis] + points[s.b].position_m[axis]) * 0.5;
            self.segments[start..end].select_nth_unstable_by(middle - start, |a, b| {
                midpoint(a)
                    .total_cmp(&midpoint(b))
                    .then(a.branch.cmp(&b.branch))
                    .then(a.s0.total_cmp(&b.s0))
            });
            let left = self.build(start, middle);
            let right = self.build(middle, end);
            self.nodes[index].children = Some((left, right));
        }
        index
    }
    /// The nearest projections on two distinct branches. Equal distances are
    /// ordered by branch ID, then arc coordinate. A single-branch graph returns
    /// no runner-up. This is geometric ownership, not anatomical labeling.
    pub fn nearest_branches(
        &self,
        p: Point3<f64>,
    ) -> Result<(CenterlineProjection, Option<CenterlineProjection>)> {
        validate(p)?;
        let mut best: [Option<CenterlineProjection>; 2] = [None, None];
        let mut stack = vec![0];
        while let Some(i) = stack.pop() {
            let node = &self.nodes[i];
            let cutoff = if self.graph.branches().len() == 1 {
                best[0]
            } else {
                best[1]
            }
            .map_or(f64::INFINITY, |h| h.distance_m.powi(2));
            if distance_squared(node, p) > cutoff {
                continue;
            }
            if let Some((a, b)) = node.children {
                if distance_squared(&self.nodes[a], p) < distance_squared(&self.nodes[b], p) {
                    stack.extend([b, a]);
                } else {
                    stack.extend([a, b]);
                }
            } else {
                for segment in &self.segments[node.start..node.end] {
                    let hit = self.project(*segment, p);
                    let slot = if best[0].is_none_or(|h| h.branch_id == hit.branch_id) {
                        0
                    } else {
                        1
                    };
                    if best[slot].is_none_or(|h| compare(&hit, &h).is_lt()) {
                        best[slot] = Some(hit);
                    }
                    if let (Some(a), Some(b)) = (best[0], best[1])
                        && compare(&b, &a).is_lt()
                    {
                        best.swap(0, 1);
                    }
                }
            }
        }
        Ok((best[0].expect("nonempty validated graph"), best[1]))
    }
    /// Exact projection onto a named branch, useful for remapping physical
    /// annotation anchors after a centerline refresh.
    pub fn project_on_branch(
        &self,
        branch_id: u32,
        p: Point3<f64>,
    ) -> Result<CenterlineProjection> {
        validate(p)?;
        self.segments
            .iter()
            .filter(|s| s.branch == branch_id)
            .map(|s| self.project(*s, p))
            .min_by(compare)
            .ok_or(Error::InvalidInput("unknown projection branch"))
    }
    fn project(&self, s: Segment, p: Point3<f64>) -> CenterlineProjection {
        let a = self.graph.nodes()[s.a].position_m;
        let direction = self.graph.nodes()[s.b].position_m - a;
        let h = ((p - a).dot(&direction) / direction.norm_squared()).clamp(0.0, 1.0);
        let position_m = a + direction * h;
        CenterlineProjection {
            branch_id: s.branch,
            normalized_s: s.s0 + (s.s1 - s.s0) * h,
            position_m,
            distance_m: (p - position_m).norm(),
        }
    }
}
fn compare(a: &CenterlineProjection, b: &CenterlineProjection) -> Ordering {
    a.distance_m
        .total_cmp(&b.distance_m)
        .then(a.branch_id.cmp(&b.branch_id))
        .then(a.normalized_s.total_cmp(&b.normalized_s))
}
fn distance_squared(node: &Node, p: Point3<f64>) -> f64 {
    (0..3)
        .map(|a| {
            (node.lower[a] - p[a])
                .max(0.0)
                .max(p[a] - node.upper[a])
                .powi(2)
        })
        .sum()
}
fn validate(p: Point3<f64>) -> Result<()> {
    if p.iter().any(|v| !v.is_finite() || v.abs() > 1e6) {
        return Err(Error::InvalidInput("invalid centerline query coordinate"));
    }
    Ok(())
}
