#![cfg(unix)]
use base64::{Engine, engine::general_purpose::STANDARD};
use hemo_dataset::{
    DatasetRepository, FileDataset,
    comparison::{FilePairJournal, PairJournal},
    policy::{COMPARISON_POLICY_VERSION, POLICY_VERSION},
};
use serde_json::{Value, json};
use std::{
    io::{BufRead, BufReader, Write},
    process::{Child, Command, Stdio},
    sync::mpsc,
    time::{Duration, Instant},
};
use uuid::Uuid;

struct Host(Child);
impl Drop for Host {
    fn drop(&mut self) {
        let _ = self.0.kill();
        let _ = self.0.wait();
    }
}
fn send(host: &mut Host, value: Value) {
    writeln!(host.0.stdin.as_mut().unwrap(), "{value}").unwrap();
}
fn reply(receiver: &mpsc::Receiver<String>, id: u64) -> Value {
    let line = receiver
        .recv_timeout(Duration::from_secs(60))
        .expect("MCP response deadline");
    let value: Value = serde_json::from_str(&line).unwrap();
    assert_eq!(value["id"], id, "{value}");
    value
}
fn call(
    host: &mut Host,
    receiver: &mpsc::Receiver<String>,
    id: u64,
    name: &str,
    args: Value,
) -> Value {
    send(
        host,
        json!({"jsonrpc":"2.0","id":id,"method":"tools/call","params":{"name":name,"arguments":args}}),
    );
    let result = reply(receiver, id)["result"].clone();
    assert_eq!(result["isError"], false, "{result}");
    assert_eq!(
        serde_json::from_str::<Value>(result["content"][0]["text"].as_str().unwrap()).unwrap(),
        result["structuredContent"]
    );
    result["structuredContent"]["data"].clone()
}

#[test]
fn standalone_host_runs_and_retains_a_managed_comparison() {
    let root = tempfile::tempdir().unwrap();
    let child = Command::new(env!("CARGO_BIN_EXE_hemo-mcp"))
        .env("HEMO_DATA_DIRECTORY", root.path())
        .env("HEMO_OWNER_ID", "00000000-0000-4000-8000-000000000001")
        .env("HEMO_COMPARISON_RECOVERY", "1")
        .stdin(Stdio::piped())
        .stdout(Stdio::piped())
        .stderr(Stdio::null())
        .spawn()
        .unwrap();
    let mut host = Host(child);
    let stdout = host.0.stdout.take().unwrap();
    let (tx, rx) = mpsc::channel();
    std::thread::spawn(move || {
        for line in BufReader::new(stdout).lines() {
            match line {
                Ok(line) => {
                    if tx.send(line).is_err() {
                        break;
                    }
                }
                Err(_) => break,
            }
        }
    });
    send(
        &mut host,
        json!({"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2025-06-18","capabilities":{},"clientInfo":{"name":"test","version":"1"}}}),
    );
    assert_eq!(reply(&rx, 1)["result"]["protocolVersion"], "2025-06-18");
    send(
        &mut host,
        json!({"jsonrpc":"2.0","method":"notifications/initialized"}),
    );
    send(
        &mut host,
        json!({"jsonrpc":"2.0","id":2,"method":"resources/read","params":{"uri":"hemo://comparison-policy"}}),
    );
    let policy = reply(&rx, 2);
    let disclosure: Value =
        serde_json::from_str(policy["result"]["contents"][0]["text"].as_str().unwrap()).unwrap();
    assert_eq!(disclosure["enabled"], true);
    assert_eq!(disclosure["version"], COMPARISON_POLICY_VERSION);
    let created = call(
        &mut host,
        &rx,
        3,
        "create_twin_from_mesh",
        json!({"policy_ack":POLICY_VERSION,"mesh_format":"stl","mesh_base64":STANDARD.encode(include_bytes!("fixtures/stenosed-tube.stl")),"geometry_units":"metres","data_origin":"synthetic_fixture","wall":{"young_modulus_pa":300000,"thickness_mm":0.2,"poisson_ratio":0.5},"inflow":{"kind":"constant_cardiac_output"},"cardiac_output_l_min":0.5,"cardiac_output_origin":"estimated","venous_pressure_mmhg":5,"proximal_resistance_fraction":0.1}),
    );
    let id = Uuid::parse_str(created["twin_id"].as_str().unwrap()).unwrap();
    let published = call(
        &mut host,
        &rx,
        4,
        "start_repair_comparison",
        json!({"twin_id":id,"policy_ack":COMPARISON_POLICY_VERSION,"interventions":[],"duration_seconds":0.01,"sample_interval_seconds":0.002}),
    );
    assert_eq!(published["state"], "published");
    let pair = Uuid::parse_str(published["pair_id"].as_str().unwrap()).unwrap();
    let status = call(
        &mut host,
        &rx,
        5,
        "get_repair_comparison_status",
        json!({"twin_id":id}),
    );
    assert_eq!(status, published);
    let page = call(
        &mut host,
        &rx,
        6,
        "get_repair_comparison_result",
        json!({"twin_id":id,"pair_id":pair,"limit":1}),
    );
    assert_eq!(page["pair_id"], pair.to_string());
    assert_eq!(page["source_twin_id"], id.to_string());
    assert_eq!(page["terminals"].as_array().unwrap().len(), 1);
    let baseline = Uuid::parse_str(page["baseline_case_id"].as_str().unwrap()).unwrap();
    let candidate = Uuid::parse_str(page["candidate_case_id"].as_str().unwrap()).unwrap();
    assert_ne!(baseline, candidate);
    let frame = call(
        &mut host,
        &rx,
        7,
        "get_repair_comparison_frame",
        json!({"twin_id":id,"pair_id":pair,"scenario":"candidate","frame_index":0,"section":"branches","limit":1}),
    );
    assert_eq!(frame["pair_id"], pair.to_string());
    assert_eq!(frame["scenario"], "candidate");
    assert_eq!(frame["branches"].as_array().unwrap().len(), 1);
    let released = call(
        &mut host,
        &rx,
        8,
        "release_repair_comparison_result",
        json!({"twin_id":id,"pair_id":pair}),
    );
    assert_eq!(released["state"], "idle");
    let closed = call(&mut host, &rx, 9, "destroy_twin", json!({"twin_id":id}));
    assert_eq!(closed["state"]["kind"], "published");
    drop(host.0.stdin.take());
    let until = Instant::now() + Duration::from_secs(20);
    loop {
        if let Some(status) = host.0.try_wait().unwrap() {
            assert!(status.success());
            break;
        }
        assert!(Instant::now() < until, "host shutdown deadline");
        std::thread::sleep(Duration::from_millis(20));
    }
    let repo = FileDataset::open(root.path().join("dataset")).unwrap();
    assert!(repo.get_json(baseline).is_ok());
    assert!(repo.get_json(candidate).is_ok());
    assert_eq!(repo.list(None, 10).unwrap().len(), 3);
    let journal = FilePairJournal::open(root.path().join("comparison-pairs")).unwrap();
    assert_eq!(journal.list(None, 10).unwrap(), vec![pair]);
}
