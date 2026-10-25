//! Native source-unit volume preprocessing; external assets are opt-in.
use hemo_surrogate_3d::preprocess::{PreprocessingOptions, VolumeRecord, preprocess};
use serde_json::json;
use std::{
    fs::{self, File, OpenOptions},
    io::{Read, Write},
    path::Path,
    time::Instant,
};

fn write_json(
    path: &Path,
    value: &impl serde::Serialize,
) -> Result<(), Box<dyn std::error::Error>> {
    let mut file =
        std::io::BufWriter::new(OpenOptions::new().write(true).create_new(true).open(path)?);
    serde_json::to_writer(&mut file, value)?;
    file.write_all(b"\n")?;
    file.flush()?;
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<_> = std::env::args().collect();
    if args.len() != 3 && args.len() != 5 {
        return Err(
            "usage: segnn_preprocess VOLUME.json NEW_OUTPUT_DIR [FIRST_SCALE1 FIRST_SCALE2]".into(),
        );
    }
    let options = if args.len() == 5 {
        PreprocessingOptions {
            first_samples: [args[3].parse()?, args[4].parse()?],
        }
    } else {
        Default::default()
    };
    let mut bytes = Vec::new();
    File::open(&args[1])?
        .take(256_000_001)
        .read_to_end(&mut bytes)?;
    if bytes.len() > 256_000_000 {
        return Err("volume record size limit exceeded".into());
    }
    let record: VolumeRecord = serde_json::from_slice(&bytes)?;
    drop(bytes);
    let started = Instant::now();
    let output = preprocess(record, options, Default::default(), || false)?;
    let seconds = started.elapsed().as_secs_f64();
    let root = Path::new(&args[2]);
    fs::create_dir(root)?;
    write_json(&root.join("graph.json"), &output.graph)?;
    let report = json!({"profile":output.profile,"options":output.options,
        "source_units":output.graph.units,"diagnostics":output.diagnostics,
        "sample_indices":output.sample_indices,"native_preprocessing_seconds":seconds,
        "timing_scope":"Includes volume validation, feature and hierarchy construction and derived graph admission; excludes JSON IO and inference.",
        "scale_sizes":output.graph.scales.iter().map(|s| [s.positions.len(),s.edges.len()]).collect::<Vec<_>>()});
    write_json(&root.join("preprocessing.json"), &report)?;
    println!(
        "{}",
        json!({"seconds":seconds,"scale_sizes":report["scale_sizes"],"diagnostics":report["diagnostics"]})
    );
    Ok(())
}
