//! Source-unit tetrahedral volume to the released SEGNN's three graph scales.
//!
//! Sampling starts are explicit, never process-global random state. This is a
//! model-specific preprocessing contract, not an SI mesh or clinical admission.
mod kdtree;
mod volume;

use crate::{
    PreparationLimits, PreparedGraph,
    contract::{GraphRecord, SCHEMA, ScaleRecord, SourceUnits},
};
use hemo_core::{Error, Result};
use serde::{Deserialize, Serialize};

pub const VOLUME_SCHEMA: &str = "segnn-tetrahedral-source-volume-v1";
pub const PROFILE: &str = "segnn-cpu-f32-nanoflann132-explicit-fps-v1";

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct BoundaryVertices {
    pub inlet: Vec<u32>,
    pub wall: Vec<u32>,
    pub outlets: Vec<u32>,
}

#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct VolumeRecord {
    pub schema: String,
    pub units: SourceUnits,
    pub positions: Vec<[f32; 3]>,
    /// Cell order is significant: the released model uses each tetrahedron's
    /// four-cycle edges. Admission must not reorder or reorient these cells.
    pub tetrahedra: Vec<[u32; 4]>,
    pub boundaries: BoundaryVertices,
}

#[derive(Debug, Default, Clone, Copy, Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
pub struct PreprocessingOptions {
    /// Indices into the previous scale, before sampling. [0,0] corresponds to
    /// the reference FPS operator's random_start=False at both levels.
    pub first_samples: [u32; 2],
}

#[derive(Debug, Clone, Copy)]
pub struct PreprocessingLimits {
    pub maximum_nodes: usize,
    pub maximum_tetrahedra: usize,
    pub maximum_face_records: usize,
    pub maximum_edge_candidates: usize,
    pub maximum_fps_distances: u64,
    pub maximum_spatial_work: u64,
    pub graph: PreparationLimits,
}
impl Default for PreprocessingLimits {
    fn default() -> Self {
        Self {
            maximum_nodes: 250_000,
            maximum_tetrahedra: 1_500_000,
            maximum_face_records: 6_000_000,
            maximum_edge_candidates: 12_000_000,
            maximum_fps_distances: 2_000_000_000,
            maximum_spatial_work: 200_000_000,
            graph: Default::default(),
        }
    }
}

#[derive(Debug, Default, Clone, Serialize)]
pub struct PreprocessingDiagnostics {
    pub input_nodes: usize,
    pub tetrahedra: usize,
    pub boundary_faces: usize,
    pub boundary_vertices: usize,
    pub minimum_absolute_six_volume_source_units: f64,
    pub fps_distance_evaluations: u64,
    /// Tree construction visits, query node visits and candidate distances.
    pub spatial_work: u64,
}

#[derive(Debug, Serialize)]
pub struct PreprocessingOutput {
    pub profile: &'static str,
    pub options: PreprocessingOptions,
    pub graph: GraphRecord,
    /// Sorted indices into each previous scale; preserve every original vertex
    /// at scale zero, with its output correspondence unchanged.
    pub sample_indices: [Vec<u32>; 2],
    pub diagnostics: PreprocessingDiagnostics,
}

pub(super) struct Work<'a> {
    limits: PreprocessingLimits,
    diagnostics: PreprocessingDiagnostics,
    cancelled: &'a dyn Fn() -> bool,
}
impl Work<'_> {
    fn check(&self) -> Result<()> {
        if (self.cancelled)() {
            Err(Error::Cancelled)
        } else {
            Ok(())
        }
    }
    fn spatial(&mut self, count: u64) -> Result<()> {
        self.check()?;
        self.diagnostics.spatial_work = self
            .diagnostics
            .spatial_work
            .checked_add(count)
            .ok_or(Error::ResourceLimit("SEGNN spatial work"))?;
        if self.diagnostics.spatial_work > self.limits.maximum_spatial_work {
            return Err(Error::ResourceLimit("SEGNN spatial work"));
        }
        Ok(())
    }
}

pub(super) fn distance_squared(a: [f32; 3], b: [f32; 3]) -> f32 {
    let d = [a[0] - b[0], a[1] - b[1], a[2] - b[2]];
    (d[0] * d[0] + d[1] * d[1]) + d[2] * d[2]
}

/// Validate the supplied element complex and boundary labels, construct features,
/// perform FPS/nearest clustering/radius graphs, and admit the resulting tensor
/// graph. No partial result is returned on invalid input, cancellation or limits.
/// Full tetrahedral self-intersection and scientific domain validity are outside
/// this admission contract. Sorting is bounded but cannot be interrupted midway.
pub fn preprocess(
    record: VolumeRecord,
    options: PreprocessingOptions,
    limits: PreprocessingLimits,
    cancelled: impl Fn() -> bool,
) -> Result<PreprocessingOutput> {
    let mut work = Work {
        limits,
        diagnostics: Default::default(),
        cancelled: &cancelled,
    };
    work.check()?;
    volume::validate(&record, &mut work)?;
    let counts = [
        sample_count(record.positions.len(), 0.04),
        sample_count(sample_count(record.positions.len(), 0.04), 0.1),
    ];
    if counts[1] < 2
        || options.first_samples[0] as usize >= record.positions.len()
        || options.first_samples[1] as usize >= counts[0]
    {
        return Err(Error::InvalidInput("SEGNN sampling size or initial vertex"));
    }
    if record
        .positions
        .len()
        .checked_add(counts[0])
        .and_then(|n| n.checked_add(counts[1]))
        .is_none_or(|n| n > limits.graph.maximum_nodes)
    {
        return Err(Error::ResourceLimit("SEGNN hierarchy nodes"));
    }
    let fps_work = (record.positions.len() as u64)
        .checked_mul(counts[0] as u64)
        .and_then(|a| {
            (counts[0] as u64)
                .checked_mul(counts[1] as u64)
                .and_then(|b| a.checked_add(b))
        })
        .ok_or(Error::ResourceLimit("SEGNN FPS work"))?;
    if fps_work > limits.maximum_fps_distances {
        return Err(Error::ResourceLimit("SEGNN FPS work"));
    }

    let mut features = vec![[0.0; 9]; record.positions.len()];
    for (boundary, ids) in [
        &record.boundaries.inlet,
        &record.boundaries.wall,
        &record.boundaries.outlets,
    ]
    .into_iter()
    .enumerate()
    {
        let points: Vec<_> = ids
            .iter()
            .map(|&id| record.positions[id as usize])
            .collect();
        let tree = kdtree::Tree::new(&points, &mut work)?;
        for (row, &point) in record.positions.iter().enumerate() {
            let nearest = points[tree.nearest(point, &mut work)?];
            for axis in 0..3 {
                features[row][3 * boundary + axis] = nearest[axis] - point[axis];
            }
        }
    }
    let candidate_count = record
        .tetrahedra
        .len()
        .checked_mul(8)
        .ok_or(Error::ResourceLimit("SEGNN edge candidates"))?;
    if candidate_count > limits.maximum_edge_candidates {
        return Err(Error::ResourceLimit("SEGNN edge candidates"));
    }
    let mut edges = Vec::with_capacity(candidate_count);
    for (i, t) in record.tetrahedra.iter().enumerate() {
        if i % 4096 == 0 {
            work.check()?;
        }
        for [a, b] in [[t[0], t[1]], [t[1], t[2]], [t[2], t[3]], [t[0], t[3]]] {
            edges.push([a, b]);
            edges.push([b, a]);
        }
    }
    // PyG to_undirected coalesces by sender, then receiver.
    edges.sort_unstable();
    edges.dedup();
    if edges.len() > limits.graph.maximum_edges {
        return Err(Error::ResourceLimit("SEGNN hierarchy edges"));
    }
    let mut scales = vec![ScaleRecord {
        positions: record.positions,
        edges,
        cluster: None,
    }];
    let mut sampled = Vec::with_capacity(2);
    for (level, &radius) in [0.0568_f64, 0.1372_f64].iter().enumerate() {
        work.check()?;
        let previous = &scales[level].positions;
        let ids = farthest_points(
            previous,
            counts[level],
            options.first_samples[level] as usize,
            &mut work,
        )?;
        let points: Vec<_> = ids.iter().map(|&id| previous[id as usize]).collect();
        let tree = kdtree::Tree::new(&points, &mut work)?;
        let mut cluster = Vec::with_capacity(previous.len());
        for &point in previous {
            cluster.push(tree.nearest(point, &mut work)? as u32);
        }
        let mut scale_edges = Vec::new();
        // Upstream converts double r*r to the f32 distance type, and emits
        // receiver-major edges in unsorted tree traversal order, excluding self.
        for receiver in 0..points.len() {
            let neighbors = tree.radius(receiver, (radius * radius) as f32, 32, &mut work)?;
            if neighbors.is_empty() {
                return Err(Error::InvalidInput("SEGNN isolated radius vertex"));
            }
            scale_edges.extend(
                neighbors
                    .into_iter()
                    .map(|sender| [sender, receiver as u32]),
            );
        }
        sampled.push(ids);
        scales.push(ScaleRecord {
            positions: points,
            edges: scale_edges,
            cluster: Some(cluster),
        });
    }
    let graph = GraphRecord {
        schema: SCHEMA.into(),
        units: record.units,
        features,
        scales: scales.try_into().expect("three fixed scales"),
    };
    // The public output is serializable. The same admission as direct inference
    // checks its derived attributes and padded-reduction budget before return.
    let _admitted = PreparedGraph::new(graph.clone(), limits.graph)?;
    work.check()?;
    Ok(PreprocessingOutput {
        profile: PROFILE,
        options,
        graph,
        sample_indices: sampled.try_into().expect("two sampling levels"),
        diagnostics: work.diagnostics,
    })
}

fn sample_count(nodes: usize, ratio: f32) -> usize {
    ((nodes as f32) * ratio).ceil() as usize
}

fn farthest_points(
    points: &[[f32; 3]],
    count: usize,
    first: usize,
    work: &mut Work<'_>,
) -> Result<Vec<u32>> {
    let mut distances = vec![f32::MAX; points.len()];
    let mut selected = vec![false; points.len()];
    let mut indices = Vec::with_capacity(count);
    let mut next = first;
    for _ in 0..count {
        work.check()?;
        if selected[next] {
            return Err(Error::Numerical("SEGNN FPS indistinguishable vertices"));
        }
        selected[next] = true;
        indices.push(next as u32);
        let chosen = points[next];
        let mut farthest = -1.0f32;
        for (i, (&point, distance)) in points.iter().zip(&mut distances).enumerate() {
            if i % 4096 == 0 {
                work.check()?;
            }
            *distance = distance.min(distance_squared(point, chosen));
            if *distance > farthest {
                farthest = *distance;
                next = i;
            }
        }
        work.diagnostics.fps_distance_evaluations += points.len() as u64;
    }
    indices.sort_unstable();
    Ok(indices)
}
