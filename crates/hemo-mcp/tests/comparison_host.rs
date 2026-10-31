#![cfg(unix)]
#[path = "../../hemo-api/tests/common/comparison_host.rs"]
mod common;
use hemo_dataset::{DatasetRepository, FileDataset};
use std::{
    io::{BufRead, BufReader, Write},
    process::{Child, Command, Stdio},
    sync::mpsc,
    time::{Duration, Instant},
};
fn host(root: &std::path::Path) -> Command {
    let mut command = Command::new(env!("CARGO_BIN_EXE_hemo-mcp"));
    command
        .env("HEMO_DATA_DIRECTORY", root)
        .env("HEMO_OWNER_ID", "00000000-0000-4000-8000-000000000001")
        .env_remove("HEMO_COMPARISON_RECOVERY")
        .env_remove("HEMO_STUDY_RECOVERY")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::null());
    command
}

#[test]
fn mcp_host_recovers_study_before_initialization() {
    let root = tempfile::tempdir().unwrap();
    let ids = common::stage_study(root.path());
    let repo = FileDataset::open(root.path().join("dataset")).unwrap();
    assert_eq!(repo.list(None, 10).unwrap().len(), 2);
    let mut no_study_opt_in = host(root.path())
        .env("HEMO_COMPARISON_RECOVERY", "1")
        .spawn()
        .unwrap();
    assert!(!wait_exit(&mut no_study_opt_in).success());
    let mut invalid = host(root.path())
        .env("HEMO_COMPARISON_RECOVERY", "1")
        .env("HEMO_STUDY_RECOVERY", "yes")
        .spawn()
        .unwrap();
    assert!(!wait_exit(&mut invalid).success());
    let mut child = host(root.path())
        .env("HEMO_COMPARISON_RECOVERY", "1")
        .env("HEMO_STUDY_RECOVERY", "1")
        .spawn()
        .unwrap();
    let stdout = child.stdout.take().unwrap();
    let (send, recv) = mpsc::channel();
    std::thread::spawn(move || {
        let mut line = String::new();
        if BufReader::new(stdout).read_line(&mut line).is_ok() {
            let _ = send.send(line);
        }
    });
    child.stdin.as_mut().unwrap().write_all(b"{\"jsonrpc\":\"2.0\",\"id\":1,\"method\":\"initialize\",\"params\":{\"protocolVersion\":\"2025-06-18\",\"capabilities\":{},\"clientInfo\":{\"name\":\"test\",\"version\":\"1\"}}}\n").unwrap();
    let line = recv
        .recv_timeout(Duration::from_secs(20))
        .unwrap_or_else(|_| {
            let _ = child.kill();
            let _ = child.wait();
            panic!("MCP host did not initialize");
        });
    let response: serde_json::Value = serde_json::from_str(&line).unwrap();
    assert_eq!(response["result"]["protocolVersion"], "2025-06-18");
    for id in ids {
        assert!(repo.get_json(id).is_ok());
    }
    assert_eq!(repo.list(None, 10).unwrap().len(), 4);
    drop(child.stdin.take());
    assert!(wait_exit(&mut child).success());
}
fn wait_exit(child: &mut Child) -> std::process::ExitStatus {
    let until = Instant::now() + Duration::from_secs(20);
    loop {
        if let Some(status) = child.try_wait().unwrap() {
            return status;
        }
        if Instant::now() >= until {
            child.kill().unwrap();
            let _ = child.wait();
            panic!("host did not exit");
        }
        std::thread::sleep(Duration::from_millis(20));
    }
}
#[test]
fn mcp_host_requires_opt_in_then_recovers_pair_before_initialization() {
    let root = tempfile::tempdir().unwrap();
    let (baseline, candidate) = common::stage(root.path());
    let mut disabled = host(root.path()).spawn().unwrap();
    assert!(!wait_exit(&mut disabled).success());
    let repo = FileDataset::open(root.path().join("dataset")).unwrap();
    assert_eq!(repo.list(None, 10).unwrap(), vec![baseline]);
    let mut child = host(root.path())
        .env("HEMO_COMPARISON_RECOVERY", "1")
        .spawn()
        .unwrap();
    let stdout = child.stdout.take().unwrap();
    let (send, recv) = mpsc::channel();
    std::thread::spawn(move || {
        let mut line = String::new();
        if BufReader::new(stdout).read_line(&mut line).is_ok() {
            let _ = send.send(line);
        }
    });
    child.stdin.as_mut().unwrap().write_all(b"{\"jsonrpc\":\"2.0\",\"id\":1,\"method\":\"initialize\",\"params\":{\"protocolVersion\":\"2025-06-18\",\"capabilities\":{},\"clientInfo\":{\"name\":\"test\",\"version\":\"1\"}}}\n").unwrap();
    let line = match recv.recv_timeout(Duration::from_secs(20)) {
        Ok(line) => line,
        Err(_) => {
            let _ = child.kill();
            let _ = child.wait();
            panic!("MCP host did not initialize");
        }
    };
    let response: serde_json::Value = serde_json::from_str(&line).unwrap();
    assert_eq!(response["id"], 1);
    assert_eq!(response["result"]["protocolVersion"], "2025-06-18");
    assert!(repo.get_json(baseline).is_ok());
    assert!(repo.get_json(candidate).is_ok());
    assert_eq!(repo.list(None, 10).unwrap().len(), 2);
    drop(child.stdin.take());
    assert!(wait_exit(&mut child).success());
}

#[test]
fn mcp_host_rejects_corrupt_pair_before_accepting_protocol_requests() {
    let root = tempfile::tempdir().unwrap();
    let (baseline, candidate) = common::stage(root.path());
    let directory = root.path().join("comparison-pairs");
    let record = std::fs::read_dir(&directory)
        .unwrap()
        .map(|e| e.unwrap().path())
        .find(|p| p.extension().is_some_and(|e| e == "json"))
        .unwrap();
    std::fs::write(record, b"{}\n").unwrap();
    let mut child = host(root.path())
        .env("HEMO_COMPARISON_RECOVERY", "1")
        .spawn()
        .unwrap();
    assert!(!wait_exit(&mut child).success());
    let repo = FileDataset::open(root.path().join("dataset")).unwrap();
    assert!(repo.get_json(baseline).is_ok());
    assert!(matches!(
        repo.get_json(candidate),
        Err(hemo_dataset::StoreError::NotFound)
    ));
}
