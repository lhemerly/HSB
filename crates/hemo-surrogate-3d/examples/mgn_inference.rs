//! Opt-in normalized MGN operator evaluation; no physical channel interpretation.
use burn::tensor::backend::Backend;
use hemo_surrogate_3d::{
    CpuBackend,
    meshgraphnet::{
        GraphLimits, InferenceLimits, MeshGraphNet, PreparedGraph, Stage, TraceSink,
        contract::{GraphRecord, Matrix, ModelLimits, ModelRecord, SCHEMA},
    },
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
    fn record(&mut self, stage: Stage, values: &Matrix) -> hemo_core::Result<()> {
        let name = format!("stage-{:02}.f32", self.stages.len());
        write_floats(&self.root.join(&name), &values.values)
            .map_err(|_| hemo_core::Error::InvalidInput("cannot write MGN trace"))?;
        self.stages
            .push(json!({"stage":stage,"file":name,"shape":[values.rows,values.columns]}));
        Ok(())
    }
}
fn write_floats(path: &Path, values: &[f32]) -> std::io::Result<()> {
    let mut stream =
        std::io::BufWriter::new(OpenOptions::new().write(true).create_new(true).open(path)?);
    for value in values {
        stream.write_all(&value.to_le_bytes())?;
    }
    stream.flush()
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
fn run<B: Backend<FloatElem = f32, IntElem = i32>>(
    record: ModelRecord,
    graph: PreparedGraph,
    device: B::Device,
    root: PathBuf,
    backend: serde_json::Value,
    repeats: usize,
) -> Result<(), Box<dyn std::error::Error>> {
    let model = MeshGraphNet::<B>::new(record, ModelLimits::default(), device)?;
    let mut trace = Trace {
        root: root.clone(),
        stages: Vec::new(),
    };
    let start = Instant::now();
    let first = model.predict(
        &graph,
        InferenceLimits::default(),
        || false,
        Some(&mut trace),
    )?;
    let traced_seconds = start.elapsed().as_secs_f64();
    let mut times = Vec::new();
    let mut maximum_repeat_difference = 0f32;
    for _ in 0..repeats {
        let start = Instant::now();
        let repeated = model.predict(&graph, InferenceLimits::default(), || false, None)?;
        times.push(start.elapsed().as_secs_f64());
        for (a, b) in first
            .normalized_output()
            .values
            .iter()
            .zip(&repeated.normalized_output().values)
        {
            maximum_repeat_difference = maximum_repeat_difference.max((a - b).abs());
        }
    }
    let report = json!({"schema":SCHEMA,"kind":"normalized_model_space_tensors","backend":backend,
        "nodes":graph.node_count(),"reduction":graph.reduction_statistics(),"output_columns":first.normalized_output().columns,
        "traced_inference_including_io_seconds":traced_seconds,
        "inference_including_graph_upload_readback_seconds":times,
        "maximum_repeat_difference":maximum_repeat_difference,"trace":trace.stages});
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
            "usage: mgn_inference MODEL.json GRAPH.json NEW_OUTPUT_DIR cpu|gpu REPEATS".into(),
        );
    }
    let repeats: usize = args[5].parse()?;
    if !(1..=10).contains(&repeats) {
        return Err("repeats must be 1..10".into());
    }
    let record: ModelRecord = read_record(&args[1], 256_000_000)?;
    let graph = PreparedGraph::new(
        read_record::<GraphRecord>(&args[2], 256_000_000)?,
        GraphLimits::default(),
        || false,
    )?;
    let root = PathBuf::from(&args[3]);
    fs::create_dir(&root)?;
    match args[4].as_str() {
        "cpu" => run::<CpuBackend>(
            record,
            graph,
            Default::default(),
            root,
            json!({"kind":"Burn NdArray CPU f32"}),
            repeats,
        ),
        #[cfg(feature = "gpu")]
        "gpu" => {
            use hemo_surrogate_3d::{Wgpu, wgpu};
            let device = wgpu::WgpuDevice::DiscreteGpu(0);
            let setup = wgpu::init_setup::<wgpu::graphics::Vulkan>(&device, Default::default());
            let info = setup.adapter.get_info();
            let metadata = json!({"kind":"Burn Wgpu f32","name":info.name,
                "device_type":format!("{:?}",info.device_type),"api":format!("{:?}",info.backend),
                "driver":info.driver,"driver_info":info.driver_info});
            run::<Wgpu<f32, i32>>(record, graph, device, root, metadata, repeats)
        }
        _ => Err("backend unavailable; use cpu or build with --features gpu".into()),
    }
}
