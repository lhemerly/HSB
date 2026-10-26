//! Research validation driver for source-unit, ordinal pressure/velocity forecasts.
//! No physical timestamps, boundary conditions or SI conversion are supplied.
use burn::tensor::backend::Backend;
use hemo_surrogate_3d::{
    CpuBackend,
    meshgraphnet::{
        GraphLimits, InferenceLimits, MeshGraphNet, PreparedGraph,
        contract::{EdgeSet, GraphRecord, Matrix, ModelLimits, ModelRecord, SCHEMA},
    },
};
use serde::Deserialize;
use serde_json::json;
use std::{
    fs::{self, File, OpenOptions},
    io::{Read, Write},
    path::PathBuf,
    time::Instant,
};

type Result<T> = std::result::Result<T, Box<dyn std::error::Error>>;
#[derive(Clone, Copy, Deserialize)]
#[serde(rename_all = "snake_case")]
enum Formulation {
    Increment,
    SecondDifference,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Normalization {
    state_mean: [f64; 4],
    state_std: [f64; 4],
    increment_mean: [f64; 4],
    increment_std: [f64; 4],
    output_mean: [f64; 4],
    output_std: [f64; 4],
    position_center: [f64; 3],
    position_scale: f64,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Input {
    schema: String,
    source_units: String,
    formulation: Formulation,
    normalization: Normalization,
    positions: Vec<[f64; 3]>,
    directed_edges: Vec<[u32; 2]>,
    previous: Vec<[f64; 4]>,
    current: Vec<[f64; 4]>,
    initial_snapshot_index: usize,
    steps: usize,
}

impl Input {
    fn validate(&self) -> Result<()> {
        let n = self.positions.len();
        let s = &self.normalization;
        if self.schema != "hemo-mgn-source-ordinal-rollout-v1"
            || self.source_units != "unverified_publisher_units"
            || n == 0
            || n > 100_000
            || self.current.len() != n
            || self.previous.len() != n
            || self.steps == 0
            || self.steps > 79
            || self.initial_snapshot_index > 78
            || self.initial_snapshot_index + self.steps > 79
            || self.steps * n * 4 > 16_000_000
            || self.directed_edges.is_empty()
            || self.directed_edges.len() > 4_000_000
        {
            return Err("unsupported rollout contract or resource limit".into());
        }
        if matches!(self.formulation, Formulation::SecondDifference)
            && self.initial_snapshot_index == 0
        {
            return Err("second difference requires a preceding frame".into());
        }
        if self
            .positions
            .iter()
            .flatten()
            .chain(self.current.iter().flatten())
            .chain(self.previous.iter().flatten())
            .any(|x| !x.is_finite())
            || self
                .directed_edges
                .iter()
                .flatten()
                .any(|&i| i as usize >= n)
            || s.state_mean
                .iter()
                .chain(&s.increment_mean)
                .chain(&s.output_mean)
                .chain(&s.position_center)
                .any(|x| !x.is_finite())
            || s.state_std
                .iter()
                .chain(&s.increment_std)
                .chain(&s.output_std)
                .chain([&s.position_scale])
                .any(|x| !x.is_finite() || *x <= 0.)
        {
            return Err("invalid source tensor, index or normalization".into());
        }
        Ok(())
    }
    fn edges(&self) -> Result<Matrix> {
        let mut values = Vec::with_capacity(self.directed_edges.len() * 4);
        for &[a, b] in &self.directed_edges {
            let delta: [f64; 3] = std::array::from_fn(|k| {
                (self.positions[a as usize][k] - self.positions[b as usize][k])
                    / self.normalization.position_scale
            });
            values.extend(delta.map(|x| x as f32));
            values.push(delta.iter().map(|x| x * x).sum::<f64>().sqrt() as f32);
        }
        if values.iter().any(|x| !x.is_finite()) {
            return Err("edge normalization overflow".into());
        }
        Ok(Matrix {
            rows: self.directed_edges.len(),
            columns: 4,
            values,
        })
    }
    fn nodes(&self, current: &[[f64; 4]], previous: &[[f64; 4]], index: usize) -> Result<Matrix> {
        let columns = match self.formulation {
            Formulation::Increment => 10,
            Formulation::SecondDifference => 14,
        };
        let mut values = Vec::with_capacity(current.len() * columns);
        let s = &self.normalization;
        let angle = std::f64::consts::TAU * index as f64 / 80.;
        for (i, (current, previous)) in current.iter().zip(previous).enumerate() {
            for (k, value) in current.iter().enumerate() {
                values.push(((value - s.state_mean[k]) / s.state_std[k]) as f32);
            }
            for k in 0..3 {
                values.push(
                    ((self.positions[i][k] - s.position_center[k]) / s.position_scale) as f32,
                );
            }
            values.extend([
                (index as f64 / 79.) as f32,
                angle.sin() as f32,
                angle.cos() as f32,
            ]);
            if matches!(self.formulation, Formulation::SecondDifference) {
                for k in 0..4 {
                    values.push(
                        ((current[k] - previous[k] - s.increment_mean[k]) / s.increment_std[k])
                            as f32,
                    );
                }
            }
        }
        if values.iter().any(|x| !x.is_finite()) {
            return Err("node normalization overflow".into());
        }
        Ok(Matrix {
            rows: current.len(),
            columns,
            values,
        })
    }
}

fn read<T: serde::de::DeserializeOwned>(path: &str) -> Result<T> {
    let mut bytes = Vec::new();
    File::open(path)?
        .take(256_000_001)
        .read_to_end(&mut bytes)?;
    if bytes.len() > 256_000_000 {
        return Err("record byte limit exceeded".into());
    }
    Ok(serde_json::from_slice(&bytes)?)
}
fn forecast<B: Backend<FloatElem = f32, IntElem = i32>>(
    model: &MeshGraphNet<B>,
    input: &Input,
    edge_features: &Matrix,
) -> Result<(Vec<[f64; 4]>, Vec<f64>)> {
    let mut current = input.current.clone();
    let mut previous = input.previous.clone();
    let mut result = Vec::with_capacity(input.steps * current.len());
    let mut seconds = Vec::with_capacity(input.steps);
    for index in input.initial_snapshot_index..input.initial_snapshot_index + input.steps {
        let start = Instant::now();
        let graph = PreparedGraph::new(
            GraphRecord {
                schema: SCHEMA.into(),
                nodes: input.nodes(&current, &previous, index)?,
                edge_sets: vec![EdgeSet {
                    name: "proximity".into(),
                    edges: input.directed_edges.clone(),
                    features: edge_features.clone(),
                }],
            },
            GraphLimits::default(),
            || false,
        )?;
        let prediction = model.predict(&graph, InferenceLimits::default(), || false, None)?;
        let normalized = prediction.normalized_output();
        if normalized.columns != 4 {
            return Err("research output must have four source channels".into());
        }
        let mut next = Vec::with_capacity(current.len());
        for (i, row) in normalized.values.as_chunks::<4>().0.iter().enumerate() {
            let value = std::array::from_fn(|k| {
                let base = match input.formulation {
                    Formulation::Increment => current[i][k],
                    Formulation::SecondDifference => 2. * current[i][k] - previous[i][k],
                };
                base + (f64::from(row[k]) * input.normalization.output_std[k]
                    + input.normalization.output_mean[k])
            });
            if value.iter().any(|x| !x.is_finite()) {
                return Err("nonfinite source-unit forecast".into());
            }
            next.push(value);
        }
        previous = current;
        current = next;
        result.extend_from_slice(&current);
        seconds.push(start.elapsed().as_secs_f64());
    }
    Ok((result, seconds))
}
fn run<B: Backend<FloatElem = f32, IntElem = i32>>(
    record: ModelRecord,
    input: Input,
    device: B::Device,
    root: PathBuf,
    backend: serde_json::Value,
) -> Result<()> {
    let model = MeshGraphNet::<B>::new(record, ModelLimits::default(), device)?;
    let edges = input.edges()?;
    let (first, times) = forecast(&model, &input, &edges)?;
    let (second, repeat_times) = forecast(&model, &input, &edges)?;
    let maximum_repeat_difference = first
        .iter()
        .flatten()
        .zip(second.iter().flatten())
        .map(|(a, b)| (a - b).abs())
        .fold(0., f64::max);
    let mut stream = std::io::BufWriter::new(
        OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(root.join("frames.f64"))?,
    );
    for value in first.iter().flatten() {
        stream.write_all(&value.to_le_bytes())?;
    }
    stream.flush()?;
    let report = json!({"schema":"hemo-mgn-source-ordinal-rollout-v1","source_units":input.source_units,
        "channels":["x_velocity","y_velocity","z_velocity","absolute_pressure"],"physical_time_resolved":false,
        "backend":backend,"shape":[input.steps,input.current.len(),4],
        "initial_snapshot_index":input.initial_snapshot_index,"final_snapshot_index":input.initial_snapshot_index+input.steps,
        "per_step_including_graph_preparation_and_readback_seconds":times,"repeat_per_step_seconds":repeat_times,
        "maximum_repeat_difference":maximum_repeat_difference,"full_system_complete":false});
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(root.join("native.json"))?;
    serde_json::to_writer_pretty(&mut file, &report)?;
    file.write_all(b"\n")?;
    println!("{}", serde_json::to_string(&report)?);
    Ok(())
}
fn main() -> Result<()> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 5 {
        return Err(
            "usage: mgn_pulsatile_rollout MODEL.json INPUT.json NEW_OUTPUT_DIR cpu|gpu".into(),
        );
    }
    let record: ModelRecord = read(&args[1])?;
    let input: Input = read(&args[2])?;
    input.validate()?;
    let root = PathBuf::from(&args[3]);
    fs::create_dir(&root)?;
    match args[4].as_str() {
        "cpu" => run::<CpuBackend>(
            record,
            input,
            Default::default(),
            root,
            json!({"kind":"Burn NdArray CPU f32"}),
        ),
        #[cfg(feature = "gpu")]
        "gpu" => {
            use hemo_surrogate_3d::{Wgpu, wgpu};
            let device = wgpu::WgpuDevice::DiscreteGpu(0);
            let setup = wgpu::init_setup::<wgpu::graphics::Vulkan>(&device, Default::default());
            let info = setup.adapter.get_info();
            let metadata = json!({"kind":"Burn Wgpu f32","name":info.name,"api":format!("{:?}",info.backend),
                "device_type":format!("{:?}",info.device_type),"driver":info.driver,"driver_info":info.driver_info});
            run::<Wgpu<f32, i32>>(record, input, device, root, metadata)
        }
        _ => Err("backend unavailable; use cpu or build with --features gpu".into()),
    }
}
