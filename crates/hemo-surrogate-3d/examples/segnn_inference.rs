//! Opt-in evaluation driver; assets are fetched and exported by validation tooling.
use burn::tensor::backend::Backend;
use hemo_surrogate_3d::{
    CpuBackend, InferenceOptions, PreparationLimits, PreparedGraph, Segnn, TraceSink,
    contract::{GraphRecord, ModelRecord},
};
use serde_json::json;
use std::{
    fs::{self, File, OpenOptions},
    io::{Read, Write},
    path::{Path, PathBuf},
    time::Instant,
};

struct Trace {
    root: PathBuf,
    stages: Vec<serde_json::Value>,
}
impl TraceSink for Trace {
    fn record(
        &mut self,
        stage: &'static str,
        rows: usize,
        columns: usize,
        values: &[f32],
    ) -> hemo_core::Result<()> {
        write_floats(&self.root.join(format!("{stage}.f32")), values)
            .map_err(|_| hemo_core::Error::InvalidInput("cannot write inference trace"))?;
        self.stages
            .push(json!({"name":stage,"shape":[rows,columns]}));
        Ok(())
    }
}

fn read_record<T: serde::de::DeserializeOwned>(
    path: &str,
    maximum: u64,
) -> Result<T, Box<dyn std::error::Error>> {
    let mut bytes = Vec::new();
    File::open(path)?
        .take(maximum + 1)
        .read_to_end(&mut bytes)?;
    if bytes.len() as u64 > maximum {
        return Err("record size limit exceeded".into());
    }
    Ok(serde_json::from_slice(&bytes)?)
}

fn write_floats(path: &Path, values: &[f32]) -> std::io::Result<()> {
    let file = OpenOptions::new().write(true).create_new(true).open(path)?;
    let mut stream = std::io::BufWriter::new(file);
    for value in values {
        stream.write_all(&value.to_le_bytes())?;
    }
    stream.flush()
}

fn run<B: Backend<FloatElem = f32, IntElem = i32>>(
    model: ModelRecord,
    graph: PreparedGraph,
    device: B::Device,
    root: PathBuf,
    backend: serde_json::Value,
    preparation: f64,
    repeats: usize,
) -> Result<(), Box<dyn std::error::Error>> {
    let start = Instant::now();
    let model = Segnn::<B>::new(model, device)?;
    let model_load = start.elapsed().as_secs_f64();
    let mut trace = Trace {
        root: root.clone(),
        stages: Vec::new(),
    };
    let start = Instant::now();
    let first = model.predict(
        &graph,
        InferenceOptions::default(),
        || false,
        Some(&mut trace),
    )?;
    let traced = start.elapsed().as_secs_f64();
    let mut times = Vec::new();
    let mut max_repeat_difference = 0.0f32;
    for _ in 0..repeats {
        let start = Instant::now();
        let prediction = model.predict(&graph, InferenceOptions::default(), || false, None)?;
        times.push(start.elapsed().as_secs_f64());
        for (a, b) in first
            .vectors
            .iter()
            .flatten()
            .zip(prediction.vectors.iter().flatten())
        {
            max_repeat_difference = max_repeat_difference.max((a - b).abs());
        }
    }
    let report = json!({"schema":hemo_surrogate_3d::contract::SCHEMA,
        "normalization":"per_case_statistics_with_frozen_affine_parameters",
        "backend":backend,"graph_preparation_seconds":preparation,
        "model_upload_seconds":model_load,"traced_inference_including_io_seconds":traced,
        "inference_including_graph_upload_and_readback_seconds":times,
        "maximum_repeat_difference":max_repeat_difference,"scales":graph.scale_sizes(),
        "source_units":first.source_units,"trace":trace.stages});
    let mut file = OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(root.join("native.json"))?;
    serde_json::to_writer_pretty(&mut file, &report)?;
    file.write_all(b"\n")?;
    println!("{}", serde_json::to_string(&report)?);
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 6 {
        return Err(
            "usage: segnn_inference MODEL.json GRAPH.json NEW_OUTPUT_DIR cpu|gpu REPEATS".into(),
        );
    }
    let repeats: usize = args[5].parse()?;
    if !(1..=10).contains(&repeats) {
        return Err("repeats must be between 1 and 10".into());
    }
    let model: ModelRecord = read_record(&args[1], 4_000_000)?;
    let record: GraphRecord = read_record(&args[2], 128_000_000)?;
    let start = Instant::now();
    let graph = PreparedGraph::new(record, PreparationLimits::default())?;
    let preparation = start.elapsed().as_secs_f64();
    let root = PathBuf::from(&args[3]);
    fs::create_dir(&root)?;
    match args[4].as_str() {
        "cpu" => run::<CpuBackend>(
            model,
            graph,
            Default::default(),
            root,
            json!({"kind":"Burn NdArray CPU f32"}),
            preparation,
            repeats,
        ),
        #[cfg(feature = "gpu")]
        "gpu" => {
            use hemo_surrogate_3d::{Wgpu, wgpu};
            let start = Instant::now();
            let device = wgpu::WgpuDevice::DiscreteGpu(0);
            let setup = wgpu::init_setup::<wgpu::graphics::Vulkan>(&device, Default::default());
            let info = setup.adapter.get_info();
            let metadata = json!({"kind":"Burn Wgpu f32", "name":info.name,
                "device_type":format!("{:?}",info.device_type),"api":format!("{:?}",info.backend),
                "driver":info.driver,"driver_info":info.driver_info,
                "initialization_seconds":start.elapsed().as_secs_f64()});
            run::<Wgpu<f32, i32>>(model, graph, device, root, metadata, preparation, repeats)
        }
        _ => Err("backend unavailable; use cpu or build with --features gpu".into()),
    }
}
