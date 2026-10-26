use super::{
    PreparedGraph,
    contract::{self, Matrix, ModelLimits, ModelRecord},
    graph::check,
};
use burn::tensor::{Int, Tensor, TensorData, activation, backend::Backend};
use hemo_core::{Error, Result};
use serde::{Deserialize, Serialize};

/// Logical tensor/work budgets, not a guarantee about backend allocator caches.
/// Cancellation is cooperative between batches; submitted kernels cannot be stopped.
#[derive(Debug, Clone, Copy)]
pub struct InferenceLimits {
    pub maximum_batch_rows: usize,
    pub maximum_gather_elements: usize,
    pub maximum_resident_elements: usize,
    pub maximum_multiply_adds: u64,
}
impl Default for InferenceLimits {
    fn default() -> Self {
        Self {
            maximum_batch_rows: 2048,
            maximum_gather_elements: 8_388_608,
            maximum_resident_elements: 67_108_864,
            maximum_multiply_adds: 50_000_000_000,
        }
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq, Serialize, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum Stage {
    NodeEncoding,
    EdgeEncoding { set: usize },
    EdgeDelta { step: usize, set: usize },
    NodeDelta { step: usize },
    ProcessedNodes { step: usize },
    ProcessedEdges { step: usize, set: usize },
    Decoded,
}
/// Optional diagnostic readbacks. A failed/cancelled call can leave partial traces.
pub trait TraceSink {
    fn record(&mut self, stage: Stage, values: &Matrix) -> Result<()>;
}

/// Model-space tensors bound to their exact admitted graph. No SI units, physical
/// channel meanings, pressure reference or time integration are implied.
#[derive(Debug)]
pub struct Prediction<'g> {
    graph: &'g PreparedGraph,
    output: Matrix,
}
impl<'g> Prediction<'g> {
    pub fn graph(&self) -> &'g PreparedGraph {
        self.graph
    }
    pub fn normalized_output(&self) -> &Matrix {
        &self.output
    }
}

pub struct MeshGraphNet<B: Backend<FloatElem = f32, IntElem = i32>> {
    device: B::Device,
    hidden: usize,
    edge_names: Vec<String>,
    node_encoder: Mlp<B>,
    edge_encoders: Vec<Mlp<B>>,
    processors: Vec<Processor<B>>,
    decoder: Mlp<B>,
}
struct Mlp<B: Backend> {
    layers: Vec<(Tensor<B, 2>, Tensor<B, 2>)>,
    normalization: Option<(Tensor<B, 2>, Tensor<B, 2>, f32)>,
    input: usize,
    output: usize,
    maximum_width: usize,
    multiply_adds: u64,
}
struct Processor<B: Backend> {
    edges: Vec<Mlp<B>>,
    nodes: Mlp<B>,
}

fn matrix<B: Backend<FloatElem = f32>>(m: &Matrix, device: &B::Device) -> Tensor<B, 2> {
    Tensor::from_data(
        TensorData::new(m.values.clone(), [m.rows, m.columns]),
        device,
    )
}
fn indices<B: Backend<IntElem = i32>>(values: &[i32], device: &B::Device) -> Tensor<B, 1, Int> {
    Tensor::from_data(TensorData::new(values.to_vec(), [values.len()]), device)
}
fn read<B: Backend<FloatElem = f32>>(tensor: Tensor<B, 2>) -> Result<Matrix> {
    let [rows, columns] = tensor.dims();
    let values = tensor
        .into_data()
        .to_vec::<f32>()
        .map_err(|_| Error::Numerical("MGN tensor readback"))?;
    if values.iter().any(|x| !x.is_finite()) {
        return Err(Error::Numerical("MGN nonfinite result"));
    }
    Ok(Matrix {
        rows,
        columns,
        values,
    })
}
fn trace<B: Backend<FloatElem = f32>>(
    stage: Stage,
    value: &Tensor<B, 2>,
    sink: &mut Option<&mut dyn TraceSink>,
) -> Result<()> {
    if let Some(sink) = sink.as_deref_mut() {
        sink.record(stage, &read(value.clone())?)?;
    }
    Ok(())
}

impl<B: Backend<FloatElem = f32, IntElem = i32>> MeshGraphNet<B> {
    /// Validate the entire record before backend allocation. Provenance, training
    /// membership and normalization statistics must be authenticated by the caller.
    pub fn new(record: ModelRecord, limits: ModelLimits, device: B::Device) -> Result<Self> {
        record.validate(limits)?;
        Ok(Self {
            hidden: record.latent_width,
            edge_names: record.edge_names,
            node_encoder: Mlp::new(record.node_encoder, &device),
            edge_encoders: record
                .edge_encoders
                .into_iter()
                .map(|m| Mlp::new(m, &device))
                .collect(),
            processors: record
                .processors
                .into_iter()
                .map(|p| Processor {
                    edges: p.edges.into_iter().map(|m| Mlp::new(m, &device)).collect(),
                    nodes: Mlp::new(p.nodes, &device),
                })
                .collect(),
            decoder: Mlp::new(record.decoder, &device),
            device,
        })
    }

    fn admit(&self, graph: &PreparedGraph, limits: InferenceLimits) -> Result<usize> {
        if limits.maximum_batch_rows == 0
            || limits.maximum_batch_rows > 65_535
            || limits.maximum_gather_elements == 0
            || limits.maximum_gather_elements > 67_108_864
            || limits.maximum_resident_elements == 0
            || limits.maximum_resident_elements > 134_217_728
            || limits.maximum_multiply_adds == 0
            || limits.maximum_multiply_adds > 1_000_000_000_000
        {
            return Err(Error::InvalidInput("MGN inference limits"));
        }
        if graph.nodes.columns != self.node_encoder.input
            || graph.sets.len() != self.edge_names.len()
            || graph.sets.iter().enumerate().any(|(i, s)| {
                s.name != self.edge_names[i] || s.features.columns != self.edge_encoders[i].input
            })
        {
            return Err(Error::InvalidInput("MGN model and graph correspondence"));
        }
        let n = graph.node_count();
        let total_edges = graph
            .sets
            .iter()
            .try_fold(0usize, |sum, s| sum.checked_add(s.features.rows))
            .ok_or(Error::ResourceLimit("MGN latent size"))?;
        // Conservative logical full-tensor estimate includes input records, latent
        // residuals/deltas and concatenation copies. Batch work has its own budget.
        let inputs = graph
            .sets
            .iter()
            .try_fold(graph.nodes.values.len(), |sum, s| {
                sum.checked_add(s.features.values.len())
            })
            .ok_or(Error::ResourceLimit("MGN resident size"))?;
        let resident = n
            .checked_add(total_edges)
            .and_then(|x| x.checked_mul(self.hidden))
            .and_then(|x| x.checked_mul(6))
            .and_then(|x| x.checked_add(inputs))
            .and_then(|x| {
                // Full node aggregates and their group-order restoration copy.
                n.checked_mul(self.hidden)?
                    .checked_mul(graph.sets.len())?
                    .checked_mul(2)?
                    .checked_add(x)
            })
            .and_then(|x| {
                n.checked_mul(self.decoder.output)
                    .and_then(|out| x.checked_add(out.checked_mul(2)?))
            })
            .ok_or(Error::ResourceLimit("MGN resident size"))?;
        if resident > limits.maximum_resident_elements {
            return Err(Error::ResourceLimit("MGN resident size"));
        }
        let mut work = 0u64;
        let mut max_width = self.hidden * (1 + graph.sets.len()).max(3);
        let mut account = |mlp: &Mlp<B>, rows: usize| -> Result<()> {
            max_width = max_width.max(mlp.maximum_width);
            work = (rows as u64)
                .checked_mul(mlp.multiply_adds)
                .and_then(|v| work.checked_add(v))
                .ok_or(Error::ResourceLimit("MGN work"))?;
            if work > limits.maximum_multiply_adds {
                return Err(Error::ResourceLimit("MGN work"));
            }
            Ok(())
        };
        account(&self.node_encoder, n)?;
        account(&self.decoder, n)?;
        for (s, mlp) in graph.sets.iter().zip(&self.edge_encoders) {
            account(mlp, s.features.rows)?;
        }
        for p in &self.processors {
            account(&p.nodes, n)?;
            for (s, mlp) in graph.sets.iter().zip(&p.edges) {
                account(mlp, s.features.rows)?;
            }
        }
        // MLP batching is independent of the largest graph degree. Reduction
        // batches separately respect gather size and the Vulkan output bound.
        let batch = limits
            .maximum_batch_rows
            .min(limits.maximum_gather_elements / max_width);
        for s in &graph.sets {
            let width = s
                .reduction
                .maximum_degree
                .checked_mul(self.hidden)
                .ok_or(Error::ResourceLimit("MGN gather size"))?;
            if width > limits.maximum_gather_elements {
                return Err(Error::ResourceLimit("MGN batch or gather size"));
            }
        }
        if batch == 0 {
            return Err(Error::ResourceLimit("MGN batch or gather size"));
        }
        Ok(batch)
    }

    pub fn predict<'g>(
        &self,
        graph: &'g PreparedGraph,
        limits: InferenceLimits,
        cancelled: impl Fn() -> bool,
        mut sink: Option<&mut dyn TraceSink>,
    ) -> Result<Prediction<'g>> {
        check(&cancelled)?;
        let batch = self.admit(graph, limits)?;
        let n = graph.node_count();
        let h = self.hidden;
        let mut nodes =
            self.node_encoder
                .apply(matrix(&graph.nodes, &self.device), batch, &cancelled)?;
        trace(Stage::NodeEncoding, &nodes, &mut sink)?;
        let mut edges = Vec::with_capacity(graph.sets.len());
        for (i, (set, encoder)) in graph.sets.iter().zip(&self.edge_encoders).enumerate() {
            check(&cancelled)?;
            let encoded = encoder.apply(matrix(&set.features, &self.device), batch, &cancelled)?;
            trace(Stage::EdgeEncoding { set: i }, &encoded, &mut sink)?;
            edges.push(encoded);
        }
        for (step, processor) in self.processors.iter().enumerate() {
            check(&cancelled)?;
            let mut deltas = Vec::with_capacity(edges.len());
            for (i, ((set, edge), mlp)) in graph
                .sets
                .iter()
                .zip(&edges)
                .zip(&processor.edges)
                .enumerate()
            {
                let mut parts = Vec::new();
                for start in (0..set.features.rows).step_by(batch) {
                    check(&cancelled)?;
                    let end = (start + batch).min(set.features.rows);
                    let sender = nodes
                        .clone()
                        .select(0, indices(&set.senders[start..end], &self.device));
                    let receiver = nodes
                        .clone()
                        .select(0, indices(&set.receivers[start..end], &self.device));
                    parts.push(mlp.apply_batch(Tensor::cat(
                        vec![sender, receiver, edge.clone().slice([start..end, 0..h])],
                        1,
                    )));
                }
                let delta = Tensor::cat(parts, 0);
                trace(Stage::EdgeDelta { step, set: i }, &delta, &mut sink)?;
                deltas.push(delta);
            }
            // DeepMind ordering: incoming sums use edge DELTAS, before residual.
            let padded: Vec<_> = deltas
                .iter()
                .map(|delta| {
                    Tensor::cat(vec![delta.clone(), Tensor::zeros([1, h], &self.device)], 0)
                })
                .collect();
            let mut aggregates = Vec::with_capacity(graph.sets.len());
            for (set, delta) in graph.sets.iter().zip(&padded) {
                let mut group_parts = Vec::new();
                for group in &set.reduction.groups {
                    let reduction_batch = batch
                        .min(65_535 / h)
                        .min(limits.maximum_gather_elements / (group.width.max(1) * h));
                    for start in (0..group.rows).step_by(reduction_batch) {
                        check(&cancelled)?;
                        let end = (start + reduction_batch).min(group.rows);
                        let values = if group.width == 0 {
                            Tensor::zeros([end - start, h], &self.device)
                        } else {
                            let selected = delta.clone().select(
                                0,
                                indices(
                                    &set.reduction.incoming[group.offset + start * group.width
                                        ..group.offset + end * group.width],
                                    &self.device,
                                ),
                            );
                            if group.width == 1 {
                                selected
                            } else {
                                selected
                                    .reshape([end - start, group.width, h])
                                    .sum_dim(1)
                                    .reshape([end - start, h])
                            }
                        };
                        group_parts.push(values);
                    }
                }
                check(&cancelled)?;
                let summed = Tensor::cat(group_parts, 0);
                aggregates.push(if set.reduction.restore.is_empty() {
                    summed
                } else {
                    summed.select(0, indices(&set.reduction.restore, &self.device))
                });
            }
            let mut parts = Vec::new();
            for start in (0..n).step_by(batch) {
                check(&cancelled)?;
                let end = (start + batch).min(n);
                let mut input = vec![nodes.clone().slice([start..end, 0..h])];
                input.extend(
                    aggregates
                        .iter()
                        .map(|a| a.clone().slice([start..end, 0..h])),
                );
                parts.push(processor.nodes.apply_batch(Tensor::cat(input, 1)));
            }
            let node_delta = Tensor::cat(parts, 0);
            trace(Stage::NodeDelta { step }, &node_delta, &mut sink)?;
            nodes = nodes + node_delta;
            trace(Stage::ProcessedNodes { step }, &nodes, &mut sink)?;
            for (i, (edge, delta)) in edges.iter_mut().zip(deltas).enumerate() {
                *edge = edge.clone() + delta;
                trace(Stage::ProcessedEdges { step, set: i }, edge, &mut sink)?;
            }
        }
        check(&cancelled)?;
        let decoded = self.decoder.apply(nodes, batch, &cancelled)?;
        let output = read(decoded)?;
        check(&cancelled)?;
        if let Some(sink) = sink {
            sink.record(Stage::Decoded, &output)?;
        }
        check(&cancelled)?;
        Ok(Prediction { graph, output })
    }
}

impl<B: Backend<FloatElem = f32>> Mlp<B> {
    fn new(record: contract::Mlp, device: &B::Device) -> Self {
        let input = record.layers[0].weight.rows;
        let output = record
            .layers
            .last()
            .expect("validated layers")
            .weight
            .columns;
        let maximum_width = record
            .layers
            .iter()
            .fold(input, |width, l| width.max(l.weight.columns));
        let multiply_adds = record
            .layers
            .iter()
            .map(|l| l.weight.values.len() as u64)
            .sum();
        Self {
            layers: record
                .layers
                .into_iter()
                .map(|l| {
                    let width = l.bias.len();
                    (
                        matrix(&l.weight, device),
                        Tensor::from_data(TensorData::new(l.bias, [1, width]), device),
                    )
                })
                .collect(),
            normalization: record.normalization.map(|norm| {
                (
                    Tensor::from_data(TensorData::new(norm.weight, [1, output]), device),
                    Tensor::from_data(TensorData::new(norm.bias, [1, output]), device),
                    norm.epsilon,
                )
            }),
            input,
            output,
            maximum_width,
            multiply_adds,
        }
    }
    fn apply_batch(&self, mut x: Tensor<B, 2>) -> Tensor<B, 2> {
        for (i, (weight, bias)) in self.layers.iter().enumerate() {
            x = x.matmul(weight.clone()) + bias.clone();
            if i + 1 < self.layers.len() {
                x = activation::relu(x);
            }
        }
        if let Some((weight, bias, epsilon)) = &self.normalization {
            let centered = x.clone() - x.mean_dim(1);
            let variance = (centered.clone() * centered.clone()).mean_dim(1);
            x = centered / (variance + *epsilon).sqrt() * weight.clone() + bias.clone();
        }
        x
    }
    fn apply(
        &self,
        x: Tensor<B, 2>,
        batch: usize,
        cancelled: &impl Fn() -> bool,
    ) -> Result<Tensor<B, 2>> {
        let [rows, columns] = x.dims();
        let mut parts = Vec::new();
        for start in (0..rows).step_by(batch) {
            check(cancelled)?;
            parts.push(
                self.apply_batch(
                    x.clone()
                        .slice([start..(start + batch).min(rows), 0..columns]),
                ),
            );
        }
        check(cancelled)?;
        Ok(Tensor::cat(parts, 0))
    }
}
