use crate::{
    PreparedGraph,
    contract::{self, ModelRecord},
    graph::Reduction,
};
use burn::tensor::{Int, Tensor, TensorData, activation, backend::Backend};
use hemo_core::{Error, Result};

/// Bounded edge batches and gather reductions. Cancellation is checked between
/// batches and stages; an already submitted backend kernel cannot be interrupted.
#[derive(Debug, Clone, Copy)]
pub struct InferenceOptions {
    pub maximum_batch_rows: usize,
    pub maximum_gather_elements: usize,
}

impl Default for InferenceOptions {
    fn default() -> Self {
        Self {
            maximum_batch_rows: 32_768,
            maximum_gather_elements: 8_388_608,
        }
    }
}

pub trait TraceSink {
    fn record(
        &mut self,
        stage: &'static str,
        rows: usize,
        columns: usize,
        values: &[f32],
    ) -> Result<()>;
}

/// Explicit source-unit experimental result; no pressure, WSS, SI conversion,
/// time/cardiac phase, or boundary condition support is implied.
#[derive(Debug)]
pub struct VelocityPrediction {
    pub source_units: contract::SourceUnits,
    pub vectors: Vec<[f32; 3]>,
}

pub struct Segnn<B: Backend<FloatElem = f32, IntElem = i32>> {
    device: B::Device,
    embedding: Product<B>,
    layers: Vec<Layer<B>>,
    ambient: Vec<Product<B>>,
}

struct Product<B: Backend> {
    weights: [Tensor<B, 2>; 4],
    bias: Tensor<B, 2>,
    gate: Option<contract::Gate>,
}

struct Norm<B: Backend> {
    weight: Tensor<B, 2>,
    bias: Tensor<B, 2>,
    epsilon: f32,
}

struct Layer<B: Backend> {
    message1: Product<B>,
    message2: Product<B>,
    update1: Product<B>,
    update2: Product<B>,
    residual: Product<B>,
    message_norm: Option<Norm<B>>,
    feature_norm: Option<Norm<B>>,
}

struct DeviceScale<B: Backend> {
    nodes: usize,
    edges: usize,
    senders: Tensor<B, 1, Int>,
    receivers: Tensor<B, 1, Int>,
    edge_attr: Tensor<B, 2>,
    node_attr: Tensor<B, 2>,
    lengths: Tensor<B, 2>,
    cluster: Option<Tensor<B, 1, Int>>,
}

fn matrix<B: Backend<FloatElem = f32>>(
    values: Vec<f32>,
    rows: usize,
    cols: usize,
    device: &B::Device,
) -> Tensor<B, 2> {
    Tensor::from_data(TensorData::new(values, [rows, cols]), device)
}

fn indices<B: Backend<IntElem = i32>>(values: Vec<i32>, device: &B::Device) -> Tensor<B, 1, Int> {
    let n = values.len();
    Tensor::from_data(TensorData::new(values, [n]), device)
}

fn check_cancel(cancelled: &impl Fn() -> bool) -> Result<()> {
    if cancelled() {
        Err(Error::Cancelled)
    } else {
        Ok(())
    }
}

impl<B: Backend<FloatElem = f32, IntElem = i32>> Segnn<B> {
    /// Admission verifies schema, fixed architecture, shapes and finite numbers.
    /// Hash provenance in a record is an assertion: the caller must authenticate
    /// its externally supplied artifact before this method.
    pub fn new(record: ModelRecord, device: B::Device) -> Result<Self> {
        record.validate()?;
        let embedding = Product::new(record.embedding, &device);
        let layers = record
            .layers
            .into_iter()
            .map(|l| Layer::new(l, &device))
            .collect();
        let ambient = record
            .ambient
            .into_iter()
            .map(|l| Product::new(l, &device))
            .collect();
        Ok(Self {
            device,
            embedding,
            layers,
            ambient,
        })
    }

    pub fn predict(
        &self,
        graph: &PreparedGraph,
        options: InferenceOptions,
        cancelled: impl Fn() -> bool,
        mut trace: Option<&mut dyn TraceSink>,
    ) -> Result<VelocityPrediction> {
        if options.maximum_batch_rows == 0
            || options.maximum_batch_rows > 65_536
            || options.maximum_gather_elements < 24
            || options.maximum_gather_elements > 67_108_864
        {
            return Err(Error::InvalidInput("SEGNN inference limits"));
        }
        check_cancel(&cancelled)?;
        let scales: Vec<DeviceScale<B>> = graph
            .scales
            .iter()
            .map(|s| DeviceScale {
                nodes: s.nodes,
                edges: s.senders.len(),
                senders: indices(s.senders.clone(), &self.device),
                receivers: indices(s.receivers.clone(), &self.device),
                edge_attr: matrix(s.edge_attr.clone(), s.senders.len(), 4, &self.device),
                node_attr: matrix(s.node_attr.clone(), s.nodes, 4, &self.device),
                lengths: matrix(s.lengths.clone(), s.senders.len(), 1, &self.device),
                cluster: s.cluster.as_ref().map(|c| indices(c.clone(), &self.device)),
            })
            .collect();
        let mut x = matrix(graph.features.clone(), graph.node_count(), 9, &self.device);
        x = self.embedding.apply(x, scales[0].node_attr.clone());
        record_trace("embedding", &x, &mut trace)?;
        let mut saved = Vec::with_capacity(2);
        const NAMES: [&str; 8] = [
            "layer0", "layer1", "layer2", "layer3", "layer4", "layer5", "layer6", "layer7",
        ];
        for (i, layer) in self.layers.iter().enumerate() {
            check_cancel(&cancelled)?;
            let scale = match i {
                0 | 6 | 7 => 0,
                1 | 5 => 1,
                _ => 2,
            };
            if i == 1 || i == 2 {
                x = self.reduce(
                    x,
                    graph.scales[scale]
                        .pooling
                        .as_ref()
                        .expect("validated pooling"),
                    true,
                    options,
                    &cancelled,
                )?;
            } else if i == 5 || i == 6 {
                x = x.select(
                    0,
                    scales[scale + 1]
                        .cluster
                        .as_ref()
                        .expect("validated cluster")
                        .clone(),
                );
                x = Tensor::cat(vec![x, saved.pop().expect("fixed skip schedule")], 1);
            }
            x = self.apply_layer(
                layer,
                x,
                &scales[scale],
                &graph.scales[scale].incoming,
                options,
                &cancelled,
            )?;
            record_trace(NAMES[i], &x, &mut trace)?;
            if i < 2 {
                saved.push(x.clone());
            }
        }
        for (i, layer) in self.ambient.iter().enumerate() {
            check_cancel(&cancelled)?;
            x = layer.apply(x, scales[0].node_attr.clone());
            record_trace(if i == 0 { "ambient0" } else { "ambient1" }, &x, &mut trace)?;
        }
        let values = read_finite(x)?;
        check_cancel(&cancelled)?;
        Ok(VelocityPrediction {
            source_units: contract::SourceUnits::UnspecifiedSourceUnits,
            vectors: values
                .as_chunks::<3>()
                .0
                .iter()
                .map(|v| [v[0], v[1], v[2]])
                .collect(),
        })
    }

    fn apply_layer(
        &self,
        layer: &Layer<B>,
        x: Tensor<B, 2>,
        scale: &DeviceScale<B>,
        reduction: &Reduction,
        options: InferenceOptions,
        cancelled: &impl Fn() -> bool,
    ) -> Result<Tensor<B, 2>> {
        let mut batches = Vec::new();
        for start in (0..scale.edges).step_by(options.maximum_batch_rows) {
            check_cancel(cancelled)?;
            let end = (start + options.maximum_batch_rows).min(scale.edges);
            let input = Tensor::cat(
                vec![
                    x.clone()
                        .select(0, scale.receivers.clone().slice_dim(0, start..end)),
                    x.clone()
                        .select(0, scale.senders.clone().slice_dim(0, start..end)),
                    scale.lengths.clone().slice([start..end, 0..1]),
                ],
                1,
            );
            let attr = scale.edge_attr.clone().slice([start..end, 0..4]);
            let message = layer
                .message2
                .apply(layer.message1.apply(input, attr.clone()), attr);
            batches.push(message);
        }
        // Upstream single-case assessment uses statistics over ALL messages,
        // independent of the bounded execution batches and request history.
        let mut messages = Tensor::cat(batches, 0);
        if let Some(norm) = &layer.message_norm {
            check_cancel(cancelled)?;
            messages = norm.apply(messages);
        }
        let message = self.reduce(messages, reduction, false, options, cancelled)?;
        let input = Tensor::cat(vec![x.clone(), message], 1);
        let update = layer.update2.apply(
            layer.update1.apply(input, scale.node_attr.clone()),
            scale.node_attr.clone(),
        );
        let mut output = layer.residual.apply(x, scale.node_attr.clone()) + update;
        if let Some(norm) = &layer.feature_norm {
            output = norm.apply(output);
        }
        debug_assert_eq!(output.dims(), [scale.nodes, 24]);
        Ok(output)
    }

    fn reduce(
        &self,
        values: Tensor<B, 2>,
        reduction: &Reduction,
        mean: bool,
        options: InferenceOptions,
        cancelled: &impl Fn() -> bool,
    ) -> Result<Tensor<B, 2>> {
        let columns = values.dims()[1];
        let batch = options
            .maximum_batch_rows
            .min(options.maximum_gather_elements / (reduction.width * columns));
        if batch == 0 {
            return Err(Error::ResourceLimit("SEGNN gather batch"));
        }
        // Padding indexes one appended zero row. Padded gather + row reduction
        // parallelizes over nodes without float atomics or a serial GPU scatter.
        let values = Tensor::cat(vec![values, Tensor::zeros([1, columns], &self.device)], 0);
        let mut result = Vec::new();
        for start in (0..reduction.rows).step_by(batch) {
            check_cancel(cancelled)?;
            let end = (start + batch).min(reduction.rows);
            let ids = indices(
                reduction.indices[start * reduction.width..end * reduction.width].to_vec(),
                &self.device,
            );
            let selected: Tensor<B, 3> =
                values
                    .clone()
                    .select(0, ids)
                    .reshape([end - start, reduction.width, columns]);
            let mut summed = sum_middle_axis(selected);
            if mean {
                summed = summed
                    / matrix(
                        reduction.counts[start..end].to_vec(),
                        end - start,
                        1,
                        &self.device,
                    );
            }
            result.push(summed);
        }
        Ok(Tensor::cat(result, 0))
    }
}

impl<B: Backend<FloatElem = f32>> Product<B> {
    fn new(record: contract::TensorProduct, device: &B::Device) -> Self {
        Self {
            weights: record
                .matrices
                .map(|m| matrix(m, record.input, record.output, device)),
            bias: matrix(record.bias, 1, record.output, device),
            gate: record.gate,
        }
    }

    fn apply(&self, x: Tensor<B, 2>, attr: Tensor<B, 2>) -> Tensor<B, 2> {
        let rows = x.dims()[0];
        let mut y = x.clone().matmul(self.weights[0].clone()) * attr.clone().slice([0..rows, 0..1]);
        for i in 1..4 {
            y = y + x.clone().matmul(self.weights[i].clone())
                * attr.clone().slice([0..rows, i..i + 1]);
        }
        y = y + self.bias.clone();
        if let Some(gate) = &self.gate {
            let scalars = y.clone().slice([0..rows, 0..12]);
            let scalars = scalars.clone() * activation::sigmoid(scalars) * gate.scalar_factor;
            let gates: Tensor<B, 3> = (activation::sigmoid(y.clone().slice([0..rows, 12..16]))
                * gate.gate_factor)
                .reshape([rows, 4, 1]);
            let vectors: Tensor<B, 3> = y.slice([0..rows, 16..28]).reshape([rows, 4, 3]);
            y = Tensor::cat(vec![scalars, (vectors * gates).reshape([rows, 12])], 1);
        }
        y
    }
}

impl<B: Backend<FloatElem = f32>> Norm<B> {
    fn new(record: contract::Normalization, device: &B::Device) -> Self {
        Self {
            weight: matrix(record.weight, 1, 24, device),
            bias: matrix(record.bias, 1, 24, device),
            epsilon: record.epsilon,
        }
    }
    fn apply(&self, x: Tensor<B, 2>) -> Tensor<B, 2> {
        let rows = x.dims()[0];
        let scalars = x.clone().slice([0..rows, 0..12]);
        let scalars = scalars.clone() - mean_rows(scalars);
        let scalar_variance = mean_rows(scalars.clone() * scalars.clone());
        let vectors: Tensor<B, 3> = x.slice([0..rows, 12..24]).reshape([rows, 4, 3]);
        let vector_variance = component_mean(vectors.clone() * vectors.clone());
        let vector_variance: Tensor<B, 3> = mean_rows(vector_variance).reshape([1, 4, 1]);
        let variance = Tensor::cat(
            vec![
                scalar_variance,
                vector_variance.repeat_dim(2, 3).reshape([1, 12]),
            ],
            1,
        );
        let centered = Tensor::cat(vec![scalars, vectors.reshape([rows, 12])], 1);
        let scale = (variance + self.epsilon).powf_scalar(-0.5) * self.weight.clone();
        centered * scale + self.bias.clone()
    }
}

fn component_mean<B: Backend<FloatElem = f32>>(x: Tensor<B, 3>) -> Tensor<B, 2> {
    let [rows, channels, components] = x.dims();
    debug_assert_eq!(components, 3);
    // Avoid one reduction workgroup per vector. CubeCL 0.6 floors the grid
    // dimensions when splitting a large dispatch, leaving some tail outputs
    // unwritten. Three component-wise additions need no reduction dispatch.
    let sum = x.clone().slice([0..rows, 0..channels, 0..1])
        + x.clone().slice([0..rows, 0..channels, 1..2])
        + x.slice([0..rows, 0..channels, 2..3]);
    sum.reshape([rows, channels]) / 3.0
}

/// Keep every reduction within the smallest supported one-dimensional Vulkan
/// dispatch limit, even if the backend chooses one workgroup per scalar output.
/// This also avoids CubeCL 0.6's truncated multidimensional dispatch tails.
fn sum_middle_axis<B: Backend<FloatElem = f32>>(x: Tensor<B, 3>) -> Tensor<B, 2> {
    let [rows, width, columns] = x.dims();
    let batch = 65_535 / columns;
    debug_assert!(batch > 0);
    let mut sums = Vec::new();
    for start in (0..rows).step_by(batch) {
        let end = (start + batch).min(rows);
        sums.push(
            x.clone()
                .slice([start..end, 0..width, 0..columns])
                .sum_dim(1)
                .reshape([end - start, columns]),
        );
    }
    Tensor::cat(sums, 0)
}

/// Hierarchical sums bound f32 accumulation length on both backends. Padding is
/// zero and division uses the original row count, including a short final group.
fn mean_rows<B: Backend<FloatElem = f32>>(mut x: Tensor<B, 2>) -> Tensor<B, 2> {
    let [original, columns] = x.dims();
    loop {
        let rows = x.dims()[0];
        if rows <= 256 {
            return x.sum_dim(0) / original as f32;
        }
        let groups = rows.div_ceil(256);
        let padding = groups * 256 - rows;
        if padding > 0 {
            let zeros = Tensor::zeros([padding, columns], &x.device());
            x = Tensor::cat(vec![x, zeros], 0);
        }
        let grouped: Tensor<B, 3> = x.reshape([groups, 256, columns]);
        x = sum_middle_axis(grouped);
    }
}

impl<B: Backend<FloatElem = f32>> Layer<B> {
    fn new(l: contract::MessageLayer, device: &B::Device) -> Self {
        Self {
            message1: Product::new(l.message_layer_1, device),
            message2: Product::new(l.message_layer_2, device),
            update1: Product::new(l.update_layer_1, device),
            update2: Product::new(l.update_layer_2, device),
            residual: Product::new(l.dim_adapt_layer, device),
            message_norm: l.message_norm.map(|n| Norm::new(n, device)),
            feature_norm: l.feature_norm.map(|n| Norm::new(n, device)),
        }
    }
}

fn read_finite<B: Backend<FloatElem = f32>>(x: Tensor<B, 2>) -> Result<Vec<f32>> {
    let values = x
        .into_data()
        .to_vec::<f32>()
        .map_err(|_| Error::Numerical("SEGNN backend data conversion"))?;
    if values.iter().any(|v| !v.is_finite()) {
        return Err(Error::Numerical("nonfinite SEGNN output"));
    }
    Ok(values)
}

fn record_trace<B: Backend<FloatElem = f32>>(
    name: &'static str,
    x: &Tensor<B, 2>,
    trace: &mut Option<&mut dyn TraceSink>,
) -> Result<()> {
    if let Some(sink) = trace {
        let [rows, cols] = x.dims();
        sink.record(name, rows, cols, &read_finite(x.clone())?)?;
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::CpuBackend;

    #[test]
    fn per_case_normalization_centers_scalars_but_preserves_vector_direction() {
        let device = Default::default();
        let norm = Norm::<CpuBackend>::new(
            contract::Normalization {
                weight: (0..24).map(|j| if j < 12 { 2.0 } else { 3.0 }).collect(),
                bias: (0..24).map(|j| if j < 12 { 0.5 } else { 0.0 }).collect(),
                epsilon: 1e-5,
            },
            &device,
        );
        let mut values = vec![0.0; 48];
        values[0] = 1.0;
        values[24] = 3.0;
        values[1] = 4.0;
        values[25] = 4.0;
        values[12] = 1.0;
        values[37] = 2.0;
        for row in 0..2 {
            for col in 15..18 {
                values[row * 24 + col] = 2.0;
            }
        }
        let actual = read_finite(norm.apply(matrix(values, 2, 24, &device))).unwrap();
        let scale = 2.0_f32 / (1.0_f32 + 1e-5).sqrt();
        assert!((actual[0] - (0.5 - scale)).abs() < 1e-6);
        assert!((actual[24] - (0.5 + scale)).abs() < 1e-6);
        assert_eq!(actual[1], 0.5);
        assert_eq!(actual[25], 0.5);
        let vector_scale = 3.0_f32 / (5.0_f32 / 6.0 + 1e-5).sqrt();
        assert!((actual[12] - vector_scale).abs() < 1e-6);
        assert!((actual[37] - 2.0 * vector_scale).abs() < 1e-6);
        // A constant vector is not centered to zero, unlike a constant scalar.
        assert!((actual[15] - 6.0_f32 / (4.0_f32 + 1e-5).sqrt()).abs() < 1e-6);
        assert_eq!(actual[13], 0.0);
    }

    #[cfg(feature = "gpu")]
    #[test]
    #[ignore = "requires a discrete Vulkan GPU; exercises large reduction dispatch tails"]
    fn gpu_reductions_write_every_row_and_repeat() {
        use crate::{Wgpu, wgpu};
        let device = wgpu::WgpuDevice::DiscreteGpu(0);
        let setup = wgpu::init_setup::<wgpu::graphics::Vulkan>(&device, Default::default());
        println!("adapter: {:?}", setup.adapter.get_info());
        for rows in [3, 65_537, 139_063, 1_822_168] {
            for _ in 0..2 {
                let x: Tensor<Wgpu<f32, i32>, 3> = Tensor::from_data(
                    TensorData::new(vec![1.0f32; rows * 4 * 3], [rows, 4, 3]),
                    &device,
                );
                let values = read_finite(component_mean(x)).unwrap();
                assert_eq!(values.len(), rows * 4);
                for (i, value) in values.into_iter().enumerate() {
                    assert!(
                        (value - 1.0).abs() <= 1e-6,
                        "unwritten or incorrect component mean {value} at {i}, rows={rows}"
                    );
                }
            }
        }
        for columns in [4, 12, 24] {
            let rows = 65_537;
            let values = (0..rows)
                .flat_map(|row| {
                    (0..3)
                        .flat_map(move |_| (0..columns).map(move |col| (1 + row % 13 + col) as f32))
                })
                .collect::<Vec<_>>();
            let input: Tensor<Wgpu<f32, i32>, 3> =
                Tensor::from_data(TensorData::new(values, [rows, 3, columns]), &device);
            let actual = read_finite(sum_middle_axis(input)).unwrap();
            for (i, value) in actual.into_iter().enumerate() {
                let expected = (3 * (1 + (i / columns) % 13 + i % columns)) as f32;
                assert_eq!(value, expected, "incorrect sum at {i}, columns={columns}");
            }
        }
    }

    #[test]
    fn hierarchical_mean_counts_partial_groups_without_padding_bias() {
        for rows in [1, 255, 256, 257, 65_537] {
            let values = (0..rows)
                .flat_map(|i| [1.0, if i % 2 == 0 { 1.0 } else { -1.0 }])
                .collect();
            let actual = read_finite(mean_rows(matrix::<CpuBackend>(
                values,
                rows,
                2,
                &Default::default(),
            )))
            .unwrap();
            assert_eq!(actual[0], 1.0);
            assert!((actual[1] - (rows % 2) as f32 / rows as f32).abs() < 1e-7);
        }
    }
}
