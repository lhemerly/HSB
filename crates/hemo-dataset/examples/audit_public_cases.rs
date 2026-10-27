//! Read-only compatibility audit of explicitly supplied, generalized records.
use hemo_dataset::{DatasetRepository, FileDataset, StoreError};
use serde::Serialize;
use sha2::{Digest, Sha256};
use std::{collections::HashSet, path::Path, process::ExitCode};
use uuid::Uuid;

const MAX_INPUTS: usize = 10_000;

#[derive(Serialize)]
struct Record {
    path_sha256: String,
    status: &'static str,
    bytes: Option<usize>,
    sha256: Option<String>,
}

fn hash(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}

fn inspect(path: &Path) -> Record {
    let path_sha256 = hash(path.as_os_str().as_encoded_bytes());
    let fail = |status| Record {
        path_sha256: path_sha256.clone(),
        status,
        bytes: None,
        sha256: None,
    };
    let Some(parent) = path.parent() else {
        return fail("invalid_path");
    };
    let Some(name) = path.file_name().and_then(|x| x.to_str()) else {
        return fail("invalid_path");
    };
    let Some(stem) = name.strip_suffix(".json") else {
        return fail("invalid_path");
    };
    let Ok(id) = Uuid::parse_str(stem) else {
        return fail("invalid_path");
    };
    if name != format!("{id}.json") || !parent.is_dir() {
        return fail("invalid_path");
    }
    let repository = match FileDataset::open_existing(parent) {
        Ok(value) => value,
        Err(_) => return fail("repository_error"),
    };
    let bytes = match repository.get_json(id) {
        Ok(value) => value,
        Err(StoreError::InvalidRecord) => return fail("invalid_record"),
        Err(StoreError::SizeLimit) => return fail("size_limit"),
        Err(_) => return fail("repository_error"),
    };
    let parsed: serde_json::Value = match serde_json::from_slice(&bytes) {
        Ok(value) => value,
        Err(_) => return fail("invalid_record"),
    };
    if parsed.get("origin").and_then(|x| x.as_str()) != Some("synthetic_fixture") {
        return fail("non_synthetic_origin");
    }
    Record {
        path_sha256,
        status: "passed",
        bytes: Some(bytes.len()),
        sha256: Some(hash(&bytes)),
    }
}

fn main() -> ExitCode {
    let args: Vec<_> = std::env::args_os().skip(1).collect();
    if args.is_empty() || args.len() > MAX_INPUTS {
        eprintln!("provide 1 to {MAX_INPUTS} explicitly selected case paths");
        return ExitCode::from(2);
    }
    let mut seen = HashSet::new();
    if args.iter().any(|path| !seen.insert(path.clone())) {
        eprintln!("duplicate case path");
        return ExitCode::from(2);
    }
    let records: Vec<_> = args.iter().map(|x| inspect(Path::new(x))).collect();
    let passed = records.iter().filter(|x| x.status == "passed").count();
    let result = serde_json::json!({"schema":"synthetic-public-read-audit-v1", "checked":records.len(), "passed":passed, "failed":records.len()-passed, "records":records});
    println!(
        "{}",
        serde_json::to_string_pretty(&result).expect("finite report")
    );
    if passed == records.len() {
        ExitCode::SUCCESS
    } else {
        ExitCode::from(1)
    }
}
