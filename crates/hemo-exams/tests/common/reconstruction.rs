use hemo_exams::reconstruction::{Device, Runtime, RuntimeConfig};
use sha2::{Digest, Sha256};
use std::{collections::BTreeMap, fs, path::Path};
pub fn runtime(directory: &Path, mode: &str) -> Runtime {
    runtime_profile(directory, mode, Default::default())
}
pub fn runtime_profile(
    directory: &Path,
    mode: &str,
    profile: hemo_exams::reconstruction::Profile,
) -> Runtime {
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
        profile,
        model: "synthetic-five-box-fixture".into(),
        model_files_sha256: BTreeMap::from([(
            "fixture.weights".into(),
            format!("{:x}", Sha256::digest(mode.as_bytes())),
        )]),
    })
    .unwrap()
}

pub fn mr_images() -> Vec<Vec<u8>> {
    hemo_viewer::demo::demo_images()
        .into_iter()
        .map(|mut b| {
            for at in [b"1.2.840.10008.5.1.4.1.1.2".as_slice()] {
                let positions: Vec<_> = b
                    .windows(at.len())
                    .enumerate()
                    .filter_map(|(i, w)| (w == at).then_some(i))
                    .collect();
                for i in positions {
                    b[i + at.len() - 1] = b'4';
                }
            }
            let at = b
                .windows(10)
                .position(|w| w == b"\x08\x00\x60\x00CS\x02\x00CT")
                .unwrap();
            b[at + 8..at + 10].copy_from_slice(b"MR");
            b
        })
        .collect()
}
