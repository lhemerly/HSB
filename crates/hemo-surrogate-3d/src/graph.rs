use crate::contract::{GraphRecord, SCHEMA};
use hemo_core::{Error, Result};

/// Admission limits are checked before index construction or backend allocation.
#[derive(Debug, Clone, Copy)]
pub struct PreparationLimits {
    pub maximum_nodes: usize,
    pub maximum_edges: usize,
    pub maximum_degree: usize,
    pub maximum_reduction_indices: usize,
}

impl Default for PreparationLimits {
    fn default() -> Self {
        Self {
            maximum_nodes: 250_000,
            maximum_edges: 4_000_000,
            maximum_degree: 512,
            maximum_reduction_indices: 32_000_000,
        }
    }
}

/// Immutable model-space graph. This validates tensor/index admissibility, not
/// tetrahedral embedding, boundary labels, clinical domain, or preprocessing fidelity.
#[derive(Debug)]
pub struct PreparedGraph {
    pub(crate) features: Vec<f32>,
    pub(crate) scales: Vec<Scale>,
}

#[derive(Debug)]
pub(crate) struct Scale {
    pub nodes: usize,
    pub senders: Vec<i32>,
    pub receivers: Vec<i32>,
    pub edge_attr: Vec<f32>,
    pub node_attr: Vec<f32>,
    pub lengths: Vec<f32>,
    pub incoming: Reduction,
    pub pooling: Option<Reduction>,
    pub cluster: Option<Vec<i32>>,
}

#[derive(Debug)]
pub(crate) struct Reduction {
    pub indices: Vec<i32>,
    pub width: usize,
    pub rows: usize,
    pub counts: Vec<f32>,
}

impl PreparedGraph {
    pub fn new(record: GraphRecord, limits: PreparationLimits) -> Result<Self> {
        if record.schema != SCHEMA {
            return Err(Error::Unsupported("SEGNN graph schema"));
        }
        if limits.maximum_nodes == 0
            || limits.maximum_edges == 0
            || limits.maximum_degree == 0
            || limits.maximum_reduction_indices == 0
        {
            return Err(Error::InvalidInput("SEGNN preparation limits"));
        }
        let mut total_nodes = 0usize;
        let mut total_edges = 0usize;
        let mut previous = 0;
        for (i, scale) in record.scales.iter().enumerate() {
            let n = scale.positions.len();
            total_nodes = total_nodes
                .checked_add(n)
                .ok_or(Error::ResourceLimit("SEGNN nodes"))?;
            total_edges = total_edges
                .checked_add(scale.edges.len())
                .ok_or(Error::ResourceLimit("SEGNN edges"))?;
            if total_nodes > limits.maximum_nodes
                || total_edges > limits.maximum_edges
                || n > i32::MAX as usize
                || scale.edges.len() >= i32::MAX as usize
            {
                return Err(Error::ResourceLimit("SEGNN graph size"));
            }
            if n < 2
                || scale.edges.is_empty()
                || scale.positions.iter().flatten().any(|v| !v.is_finite())
            {
                return Err(Error::InvalidInput("SEGNN positions or empty scale"));
            }
            if scale
                .edges
                .iter()
                .any(|[a, b]| *a as usize >= n || *b as usize >= n || a == b)
            {
                return Err(Error::InvalidInput("SEGNN edge indices or self edge"));
            }
            match (i, &scale.cluster) {
                (0, None) => (),
                (1 | 2, Some(cluster))
                    if cluster.len() == previous
                        && n <= previous
                        && cluster.iter().all(|v| (*v as usize) < n) => {}
                _ => return Err(Error::InvalidInput("SEGNN pooling map")),
            }
            previous = n;
        }
        if record.features.len() != record.scales[0].positions.len()
            || record.features.iter().flatten().any(|v| !v.is_finite())
        {
            return Err(Error::InvalidInput("SEGNN input features"));
        }
        let mut budget = limits.maximum_reduction_indices;
        let mut scales = Vec::with_capacity(3);
        for scale in &record.scales {
            let n = scale.positions.len();
            let receivers: Vec<_> = scale.edges.iter().map(|e| e[1] as i32).collect();
            let incoming = Reduction::new(&receivers, n, limits.maximum_degree, &mut budget)?;
            let cluster = scale
                .cluster
                .as_ref()
                .map(|c| c.iter().map(|v| *v as i32).collect::<Vec<_>>());
            let pooling = cluster
                .as_ref()
                .map(|c| Reduction::new(c, n, limits.maximum_degree, &mut budget))
                .transpose()?;
            let mut edge_attr = Vec::with_capacity(4 * scale.edges.len());
            let mut node_attr = vec![0.0; 4 * n];
            let mut lengths = Vec::with_capacity(scale.edges.len());
            // Match e3nn's operation order: normalize, multiply by sqrt(3),
            // then divide every harmonic by sqrt(4*pi). Combining constants
            // changes f32 rounding, which this checkpoint can amplify strongly.
            let integral = (4.0 * std::f64::consts::PI).sqrt() as f32;
            let scalar = 1.0 / integral;
            let vector = 3.0_f64.sqrt() as f32;
            for [a, b] in &scale.edges {
                let d: [f32; 3] = std::array::from_fn(|j| {
                    scale.positions[*a as usize][j] - scale.positions[*b as usize][j]
                });
                let length = d.iter().map(|v| v * v).sum::<f32>().sqrt();
                if !length.is_finite() || length <= 0.0 {
                    return Err(Error::InvalidInput("SEGNN coincident or overflowing edge"));
                }
                // e3nn normalize=True uses normalize(..., eps=1e-12).
                let attr = [
                    scalar,
                    (d[0] / length.max(1e-12)) * vector / integral,
                    (d[1] / length.max(1e-12)) * vector / integral,
                    (d[2] / length.max(1e-12)) * vector / integral,
                ];
                edge_attr.extend(attr);
                for j in 0..4 {
                    node_attr[4 * *b as usize + j] += attr[j];
                }
                lengths.push(length);
            }
            for (row, count) in node_attr
                .as_chunks_mut::<4>()
                .0
                .iter_mut()
                .zip(&incoming.counts)
            {
                for value in row {
                    *value /= count;
                }
            }
            scales.push(Scale {
                nodes: n,
                senders: scale.edges.iter().map(|e| e[0] as i32).collect(),
                receivers,
                edge_attr,
                node_attr,
                lengths,
                incoming,
                pooling,
                cluster,
            });
        }
        Ok(Self {
            features: record.features.into_iter().flatten().collect(),
            scales,
        })
    }

    pub fn node_count(&self) -> usize {
        self.scales[0].nodes
    }
    pub fn scale_sizes(&self) -> Vec<(usize, usize)> {
        self.scales
            .iter()
            .map(|s| (s.nodes, s.senders.len()))
            .collect()
    }
}

impl Reduction {
    fn new(
        destinations: &[i32],
        rows: usize,
        max_degree: usize,
        budget: &mut usize,
    ) -> Result<Self> {
        let mut counts = vec![0usize; rows];
        for dst in destinations {
            counts[*dst as usize] += 1;
        }
        if counts.contains(&0) {
            return Err(Error::InvalidInput("SEGNN isolated node or empty cluster"));
        }
        let width = counts.iter().copied().max().unwrap_or(0);
        let size = rows
            .checked_mul(width)
            .ok_or(Error::ResourceLimit("SEGNN reduction size"))?;
        if width > max_degree || size > *budget {
            return Err(Error::ResourceLimit("SEGNN reduction size"));
        }
        *budget -= size;
        let mut indices = vec![destinations.len() as i32; size];
        let mut offsets = vec![0usize; rows];
        for (index, dst) in destinations.iter().enumerate() {
            let row = *dst as usize;
            indices[row * width + offsets[row]] = index as i32;
            offsets[row] += 1;
        }
        Ok(Self {
            indices,
            width,
            rows,
            counts: counts.into_iter().map(|v| v as f32).collect(),
        })
    }
}
