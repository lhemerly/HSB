use hemo_exams::reconstruction::{Device, Runtime, RuntimeConfig};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, fs, path::Path};
pub fn runtime(directory: &Path, mode: &str) -> Runtime {
    fs::create_dir_all(directory).unwrap();
    let worker = directory.join("worker.py");
    let weights = directory.join("fixture.weights");
    fs::write(
        &worker,
        include_str!("../fixtures/reconstruction_worker.py"),
    )
    .unwrap();
    fs::write(&weights, mode).unwrap();
    Runtime::new(RuntimeConfig {
        python: "/usr/bin/python3".into(),
        worker,
        weights: directory.into(),
        device: Device::Cpu,
        threads: 1,
        model: "synthetic-five-box-fixture".into(),
        model_files_sha256: BTreeMap::from([(
            "fixture.weights".into(),
            format!("{:x}", Sha256::digest(mode.as_bytes())),
        )]),
    })
    .unwrap()
}
