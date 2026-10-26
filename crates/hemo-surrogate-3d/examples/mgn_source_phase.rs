//! Direct source-unit geometry/ordinal inference. No flow-field initialization.
//! Physical time, SI units and variable boundary conditions remain unvalidated.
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

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Normalization {
    output_mean: [f64; 4],
    output_std: [f64; 4],
    position_scale: f64,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Input {
    schema: String,
    source_units: String,
    normalization: Normalization,
    positions: Vec<[f64; 3]>,
    directed_edges: Vec<[u32; 2]>,
    snapshot_indices: Vec<usize>,
}

impl Input {
    fn validate(&self) -> Result<()> {
        let n = self.positions.len();
        if self.schema != "hemo-mgn-source-phase-v1"
            || self.source_units != "unverified_publisher_units"
            || n == 0
            || n > 500_000
            || self.snapshot_indices.is_empty()
            || self.snapshot_indices.len() > 80
            || self.snapshot_indices.iter().any(|&i| i >= 80)
            || self.snapshot_indices.len() * n * 4 > 16_000_000
            || self.directed_edges.is_empty()
            || self.directed_edges.len() > 4_000_000
        {
            return Err("unsupported direct-phase contract or resource limit".into());
        }
        let s = &self.normalization;
        if self
            .positions
            .iter()
            .flatten()
            .chain(&s.output_mean)
            .any(|x| !x.is_finite())
            || s.output_std
                .iter()
                .chain([&s.position_scale])
                .any(|x| !x.is_finite() || *x <= 0.)
            || self
                .directed_edges
                .iter()
                .flatten()
                .any(|&i| i as usize >= n)
        {
            return Err("invalid geometry, edge or normalization".into());
        }
        Ok(())
    }

    fn spatial(&self) -> Result<Matrix> {
        let mut center = [0.; 3];
        let mut low = [f64::INFINITY; 3];
        let mut high = [f64::NEG_INFINITY; 3];
        for p in &self.positions {
            for k in 0..3 {
                center[k] += p[k];
                low[k] = low[k].min(p[k]);
                high[k] = high[k].max(p[k]);
            }
        }
        let n = self.positions.len();
        center.iter_mut().for_each(|x| *x /= n as f64);
        let scale = self.normalization.position_scale;
        let extent: [f32; 3] = std::array::from_fn(|k| ((high[k] - low[k]) / scale) as f32);
        let mut values = Vec::with_capacity(n * 6);
        for p in &self.positions {
            values.extend((0..3).map(|k| ((p[k] - center[k]) / scale) as f32));
            values.extend(extent);
        }
        if values.iter().any(|x| !x.is_finite()) {
            return Err("geometry normalization overflow".into());
        }
        Ok(Matrix {
            rows: n,
            columns: 6,
            values,
        })
    }

    fn nodes(&self, spatial: &Matrix, index: usize) -> Matrix {
        let mut ordinal = Vec::with_capacity(9);
        ordinal.push((index as f64 / 79.) as f32);
        for frequency in 1..=4 {
            let angle = std::f64::consts::TAU * f64::from(frequency) * index as f64 / 80.;
            ordinal.extend([angle.sin() as f32, angle.cos() as f32]);
        }
        let mut values = Vec::with_capacity(spatial.rows * 15);
        for row in spatial.values.as_chunks::<6>().0 {
            values.extend_from_slice(row);
            values.extend_from_slice(&ordinal);
        }
        Matrix {
            rows: spatial.rows,
            columns: 15,
            values,
        }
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

fn infer<B: Backend<FloatElem = f32, IntElem = i32>>(
    model: &MeshGraphNet<B>,
    input: &Input,
    spatial: &Matrix,
    edges: &Matrix,
) -> Result<(Vec<[f64; 4]>, Vec<f64>)> {
    let mut result = Vec::with_capacity(input.snapshot_indices.len() * input.positions.len());
    let mut seconds = Vec::with_capacity(input.snapshot_indices.len());
    for &index in &input.snapshot_indices {
        let start = Instant::now();
        let graph = PreparedGraph::new(
            GraphRecord {
                schema: SCHEMA.into(),
                nodes: input.nodes(spatial, index),
                edge_sets: vec![EdgeSet {
                    name: "proximity".into(),
                    edges: input.directed_edges.clone(),
                    features: edges.clone(),
                }],
            },
            GraphLimits::default(),
            || false,
        )?;
        let prediction = model.predict(&graph, InferenceLimits::default(), || false, None)?;
        let normalized = prediction.normalized_output();
        if normalized.columns != 4 {
            return Err("direct-phase output must have four source channels".into());
        }
        for row in normalized.values.as_chunks::<4>().0 {
            let value: [f64; 4] = std::array::from_fn(|k| {
                f64::from(row[k]) * input.normalization.output_std[k]
                    + input.normalization.output_mean[k]
            });
            if value.iter().any(|x| !x.is_finite()) {
                return Err("nonfinite source-unit field".into());
            }
            result.push(value);
        }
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
    let spatial = input.spatial()?;
    let edges = input.edges()?;
    let (first, times) = infer(&model, &input, &spatial, &edges)?;
    let (second, repeat_times) = infer(&model, &input, &spatial, &edges)?;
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
    let report = json!({"schema":"hemo-mgn-source-phase-v1","source_units":input.source_units,
        "channels":["x_velocity","y_velocity","z_velocity","absolute_pressure"],"physical_time_resolved":false,
        "field_inputs":false,"variable_boundary_conditions_validated":false,"backend":backend,
        "shape":[input.snapshot_indices.len(),input.positions.len(),4],"snapshot_indices":input.snapshot_indices,
        "per_phase_including_graph_preparation_and_readback_seconds":times,"repeat_per_phase_seconds":repeat_times,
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
        return Err("usage: mgn_source_phase MODEL.json INPUT.json NEW_OUTPUT_DIR cpu|gpu".into());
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
