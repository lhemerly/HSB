use crate::{Point3, Vector3};
use hemo_core::{Error, Result, error::positive};
use serde::{Deserialize, Serialize};
use std::collections::{HashMap, HashSet};

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct CenterlineNode {
    pub position_m: Point3<f64>,
    pub radius_m: f64,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
pub struct Branch {
    pub id: u32,
    pub nodes: Vec<usize>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(try_from = "GraphInput")]
pub struct CenterlineGraph {
    nodes: Vec<CenterlineNode>,
    branches: Vec<Branch>,
    #[serde(skip)]
    arc_lengths: Vec<Vec<f64>>,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct GraphInput {
    nodes: Vec<CenterlineNode>,
    branches: Vec<Branch>,
}
impl TryFrom<GraphInput> for CenterlineGraph {
    type Error = Error;
    fn try_from(input: GraphInput) -> Result<Self> {
        Self::new(input.nodes, input.branches)
    }
}

#[derive(Debug, Clone, Copy)]
pub struct Frame {
    pub tangent: Vector3<f64>,
    pub normal: Vector3<f64>,
    pub binormal: Vector3<f64>,
    pub curvature_per_m: f64,
}

impl CenterlineGraph {
    pub fn new(nodes: Vec<CenterlineNode>, branches: Vec<Branch>) -> Result<Self> {
        if nodes.len() < 2 || branches.is_empty() {
            return Err(Error::InvalidInput("centerline graph is empty"));
        }
        if nodes.len() > 1_000_000 || branches.len() > 100_000 {
            return Err(Error::ResourceLimit("centerline size"));
        }
        for node in &nodes {
            positive(node.radius_m, "centerline radius must be positive")?;
            if node
                .position_m
                .iter()
                .any(|x| !x.is_finite() || x.abs() > 1e6)
            {
                return Err(Error::InvalidInput("centerline coordinates are invalid"));
            }
        }
        let mut ids = HashSet::new();
        let mut usage: HashMap<usize, Vec<bool>> = HashMap::new();
        let mut arc_lengths = Vec::new();
        for branch in &branches {
            if !ids.insert(branch.id) || branch.nodes.len() < 2 || branch.nodes.len() > nodes.len()
            {
                return Err(Error::InvalidInput("invalid centerline branch"));
            }
            let mut unique = HashSet::new();
            for (i, &node) in branch.nodes.iter().enumerate() {
                if node >= nodes.len() || !unique.insert(node) {
                    return Err(Error::InvalidInput("invalid or repeated centerline node"));
                }
                usage
                    .entry(node)
                    .or_default()
                    .push(i == 0 || i + 1 == branch.nodes.len());
            }
            let mut lengths = vec![0.0];
            for pair in branch.nodes.windows(2) {
                let length = (nodes[pair[1]].position_m - nodes[pair[0]].position_m).norm();
                positive(length, "coincident centerline samples")?;
                lengths.push(lengths.last().expect("initial arc length") + length);
            }
            arc_lengths.push(lengths);
        }
        if usage.len() != nodes.len() || usage.values().any(|u| u.len() > 1 && u.contains(&false)) {
            return Err(Error::InvalidInput(
                "branches must meet at endpoints and use every node",
            ));
        }
        Ok(Self {
            nodes,
            branches,
            arc_lengths,
        })
    }
    pub fn nodes(&self) -> &[CenterlineNode] {
        &self.nodes
    }
    pub fn branches(&self) -> &[Branch] {
        &self.branches
    }
    fn branch_index(&self, id: u32) -> Result<usize> {
        self.branches
            .iter()
            .position(|b| b.id == id)
            .ok_or(Error::InvalidInput("unknown centerline branch"))
    }
    pub fn branch_length_m(&self, id: u32) -> Result<f64> {
        Ok(*self.arc_lengths[self.branch_index(id)?]
            .last()
            .expect("valid branch"))
    }
    pub fn sample(&self, id: u32, normalized_s: f64) -> Result<CenterlineNode> {
        if !normalized_s.is_finite() || !(0.0..=1.0).contains(&normalized_s) {
            return Err(Error::InvalidInput(
                "normalized arc coordinate must lie in [0,1]",
            ));
        }
        let b = self.branch_index(id)?;
        let lengths = &self.arc_lengths[b];
        let distance = normalized_s * lengths[lengths.len() - 1];
        let i = lengths
            .partition_point(|s| *s < distance)
            .clamp(1, lengths.len() - 1);
        let fraction = (distance - lengths[i - 1]) / (lengths[i] - lengths[i - 1]);
        let a = self.nodes[self.branches[b].nodes[i - 1]];
        let z = self.nodes[self.branches[b].nodes[i]];
        Ok(CenterlineNode {
            position_m: a.position_m + (z.position_m - a.position_m) * fraction,
            radius_m: a.radius_m * (1.0 - fraction) + z.radius_m * fraction,
        })
    }
    pub fn bifurcations(&self) -> Vec<usize> {
        let mut degree = vec![0; self.nodes.len()];
        for branch in &self.branches {
            degree[branch.nodes[0]] += 1;
            degree[*branch.nodes.last().expect("valid branch")] += 1;
        }
        degree
            .into_iter()
            .enumerate()
            .filter_map(|(i, degree)| (degree >= 3).then_some(i))
            .collect()
    }
    /// Discrete Frenet frames where curvature is defined; at straight segments
    /// the previous normal is projected onto the normal plane for continuity.
    pub fn frames(&self, id: u32) -> Result<Vec<Frame>> {
        let b = self.branch_index(id)?;
        let indices = &self.branches[b].nodes;
        let lengths = &self.arc_lengths[b];
        let tangents: Vec<_> = (0..indices.len())
            .map(|i| {
                (self.nodes[indices[(i + 1).min(indices.len() - 1)]].position_m
                    - self.nodes[indices[i.saturating_sub(1)]].position_m)
                    .try_normalize(1e-20)
                    .ok_or(Error::InvalidInput(
                        "centerline reverses direction at a sample",
                    ))
            })
            .collect::<Result<_>>()?;
        let mut frames: Vec<Frame> = Vec::with_capacity(indices.len());
        for i in 0..indices.len() {
            let t = tangents[i];
            let lo = i.saturating_sub(1);
            let hi = (i + 1).min(indices.len() - 1);
            let derivative = (tangents[hi] - tangents[lo]) / (lengths[hi] - lengths[lo]);
            let orthogonal = derivative - t * derivative.dot(&t);
            let curvature = orthogonal.norm();
            let previous = frames.last().map(|f| f.normal).unwrap_or_else(|| {
                let axis = (0..3)
                    .min_by(|&a, &b| t[a].abs().total_cmp(&t[b].abs()))
                    .expect("3 dimensions");
                let mut n = Vector3::zeros();
                n[axis] = 1.0;
                n
            });
            let candidate = if curvature > 1e-10 {
                orthogonal
            } else {
                previous - t * previous.dot(&t)
            };
            let normal = candidate
                .try_normalize(1e-20)
                .ok_or(Error::Numerical("undefined centerline frame"))?;
            frames.push(Frame {
                tangent: t,
                normal,
                binormal: t.cross(&normal),
                curvature_per_m: curvature,
            });
        }
        Ok(frames)
    }
}
