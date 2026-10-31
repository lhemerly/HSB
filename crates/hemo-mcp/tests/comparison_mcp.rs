#[allow(dead_code)]
#[path = "../../hemo-lifecycle/tests/common/mod.rs"]
mod common;
use hemo_dataset::{
    DatasetRepository, DeidentifiedCase, FileCheckpoints, FileDataset, FileOutbox, Receipt,
    StoreError,
    comparison::FilePairJournal,
    policy::{COMPARISON_DISCLOSURE, COMPARISON_POLICY_VERSION},
};
use hemo_lifecycle::{
    ManagedComparisonStatus, OwnerId, SessionOptions, SessionRegistry,
    comparison_recovery::ComparisonPublisher,
};
use hemo_mcp::{
    catalog, protocol,
    service::{Cancellation, Service, ServiceOptions},
    stdio,
};
use serde_json::{Value, json};
use std::{
    sync::{
        Arc,
        atomic::{AtomicBool, AtomicUsize, Ordering},
    },
    time::Duration,
};
use tokio::io::{AsyncBufReadExt, AsyncWriteExt, BufReader};
use uuid::Uuid;

struct FaultRepository {
    inner: FileDataset,
    fail_candidate: AtomicBool,
    calls: AtomicUsize,
}
impl DatasetRepository for FaultRepository {
    fn put(&self, case: &DeidentifiedCase) -> std::result::Result<Receipt, StoreError> {
        let n = self.calls.fetch_add(1, Ordering::SeqCst);
        if n == 1 && self.fail_candidate.swap(false, Ordering::SeqCst) {
            return Err(std::io::Error::from(std::io::ErrorKind::Interrupted).into());
        }
        self.inner.put(case)
    }
    fn get_json(&self, id: Uuid) -> std::result::Result<Vec<u8>, StoreError> {
        self.inner.get_json(id)
    }
    fn list(
        &self,
        after: Option<Uuid>,
        limit: usize,
    ) -> std::result::Result<Vec<Uuid>, StoreError> {
        self.inner.list(after, limit)
    }
}
struct Harness {
    _dir: tempfile::TempDir,
    service: Arc<Service>,
    repo: Arc<FaultRepository>,
    clock: Arc<common::ManualClock>,
}
impl Harness {
    fn new(enabled: bool, fail: bool) -> Self {
        let dir = tempfile::tempdir().unwrap();
        let repo = Arc::new(FaultRepository {
            inner: FileDataset::open(dir.path().join("dataset")).unwrap(),
            fail_candidate: AtomicBool::new(fail),
            calls: AtomicUsize::new(0),
        });
        let repository: Arc<dyn DatasetRepository> = repo.clone();
        let outbox = Arc::new(FileOutbox::open(dir.path().join("outbox")).unwrap());
        let checkpoints = Arc::new(FileCheckpoints::open(dir.path().join("checkpoints")).unwrap());
        let clock = Arc::new(common::ManualClock::default());
        let registry = if enabled {
            let publisher = Arc::new(
                ComparisonPublisher::new(
                    Arc::new(FilePairJournal::open(dir.path().join("pairs")).unwrap()),
                    repository.clone(),
                )
                .unwrap(),
            );
            SessionRegistry::new_with_comparisons(
                repository,
                outbox,
                checkpoints,
                clock.clone(),
                SessionOptions::default(),
                publisher,
            )
            .unwrap()
        } else {
            SessionRegistry::new(
                repository,
                outbox,
                checkpoints,
                clock.clone(),
                SessionOptions::default(),
            )
            .unwrap()
        };
        let service = Arc::new(
            Service::new(
                Arc::new(registry),
                OwnerId::default(),
                clock.clone(),
                ServiceOptions::default(),
            )
            .unwrap(),
        );
        Self {
            _dir: dir,
            service,
            repo,
            clock,
        }
    }
    fn insert(&self) -> Uuid {
        self.service
            .registry
            .insert(self.service.owner, common::twin(), common::context())
            .unwrap()
    }
    fn call(&self, name: &str, args: Value) -> Value {
        let tool = catalog::tools()
            .into_iter()
            .find(|t| t["name"] == name)
            .unwrap();
        assert!(
            jsonschema::is_valid(&tool["inputSchema"], &args),
            "invalid fixture {args}"
        );
        let result =
            catalog::tool_result(self.service.execute(name, args, &Cancellation::default()));
        let validator = jsonschema::validator_for(&tool["outputSchema"]).unwrap();
        let errors = validator
            .iter_errors(&result["structuredContent"])
            .map(|e| e.to_string())
            .collect::<Vec<_>>();
        assert!(errors.is_empty(), "{}", errors.join("\n"));
        assert_eq!(
            serde_json::from_str::<Value>(result["content"][0]["text"].as_str().unwrap()).unwrap(),
            result["structuredContent"]
        );
        result["structuredContent"].clone()
    }
}
fn start(id: Uuid) -> Value {
    json!({"twin_id":id,"policy_ack":COMPARISON_POLICY_VERSION,"interventions":[],"duration_seconds":0.01,"sample_interval_seconds":0.002})
}

#[test]
fn disclosure_is_separate_and_disabled_hosts_fail_closed() {
    let h = Harness::new(false, false);
    let resource = protocol::read_resource(&h.service, "hemo://comparison-policy").unwrap();
    let disclosure: Value =
        serde_json::from_str(resource["contents"][0]["text"].as_str().unwrap()).unwrap();
    assert_eq!(disclosure["version"], COMPARISON_POLICY_VERSION);
    assert_eq!(disclosure["disclosure"], COMPARISON_DISCLOSURE);
    assert_eq!(disclosure["enabled"], false);
    let id = h.insert();
    let mut input = start(id);
    input["policy_ack"] = json!("wrong");
    input["interventions"] = json!([{"invalid":"not parsed before the policy gate"}]);
    assert_eq!(
        h.service
            .execute("start_repair_comparison", input, &Cancellation::default())
            .unwrap_err()
            .code,
        "comparison_policy_ack_required"
    );
    assert_eq!(
        h.call("start_repair_comparison", start(id))["error"]["code"],
        "comparison_unavailable"
    );
    assert_eq!(
        h.call("get_repair_comparison_status", json!({"twin_id":id}))["error"]["code"],
        "comparison_unavailable"
    );
    assert!(h.repo.list(None, 10).unwrap().is_empty());
}

#[test]
fn pair_retry_and_paginated_results_are_owned_repeatable_and_bounded() {
    let h = Harness::new(true, true);
    let id = h.insert();
    let mut input = start(id);
    input["interventions"] = json!([{"kind":"occlude","branch_id":0,"restriction":{"kind":"resistance_multiplier","multiplier":10.0}}]);
    let pending = h.call("start_repair_comparison", input);
    assert_eq!(pending["data"]["state"], "pending");
    let pair = Uuid::parse_str(pending["data"]["pair_id"].as_str().unwrap()).unwrap();
    let args = json!({"twin_id":id,"pair_id":pair,"limit":1});
    let calls = h.repo.calls.load(Ordering::SeqCst);
    assert_eq!(
        h.call("get_repair_comparison_result", args.clone())["error"]["code"],
        "comparison_retention_pending"
    );
    assert_eq!(h.repo.calls.load(Ordering::SeqCst), calls);
    let frame_args = json!({"twin_id":id,"pair_id":pair,"scenario":"baseline","frame_index":0,"section":"branches","limit":1});
    assert_eq!(
        h.call("get_repair_comparison_frame", frame_args.clone())["error"]["code"],
        "comparison_retention_pending"
    );
    assert_eq!(h.repo.calls.load(Ordering::SeqCst), calls);
    assert_eq!(
        h.call(
            "retry_repair_comparison",
            json!({"twin_id":id,"pair_id":Uuid::new_v4()})
        )["error"]["code"],
        "not_found"
    );
    assert_eq!(h.repo.calls.load(Ordering::SeqCst), calls);
    assert_eq!(
        h.call(
            "release_repair_comparison_result",
            json!({"twin_id":id,"pair_id":pair})
        )["error"]["code"],
        "comparison_retention_pending"
    );
    let other = Service::new(
        h.service.registry.clone(),
        OwnerId::default(),
        h.clock.clone(),
        ServiceOptions::default(),
    )
    .unwrap();
    for (name, args) in [
        ("get_repair_comparison_status", json!({"twin_id":id})),
        (
            "retry_repair_comparison",
            json!({"twin_id":id,"pair_id":pair}),
        ),
        ("get_repair_comparison_result", args.clone()),
        ("get_repair_comparison_frame", frame_args.clone()),
        (
            "release_repair_comparison_result",
            json!({"twin_id":id,"pair_id":pair}),
        ),
    ] {
        assert_eq!(
            other
                .execute(name, args, &Cancellation::default())
                .unwrap_err()
                .code,
            "not_found"
        );
    }
    assert_eq!(
        h.call(
            "retry_repair_comparison",
            json!({"twin_id":id,"pair_id":pair})
        )["data"],
        json!({"state":"published","pair_id":pair})
    );
    let first = h.call("get_repair_comparison_result", args.clone())["data"].clone();
    assert_eq!(first, h.call("get_repair_comparison_result", args)["data"]);
    let (result, receipt) = h
        .service
        .registry
        .read_comparison(id, h.service.owner, pair)
        .unwrap();
    assert_eq!(
        first,
        serde_json::to_value(
            hemo_service::comparison::ComparisonPage::new(&result, &receipt, 0, 1).unwrap()
        )
        .unwrap()
    );
    assert_ne!(first["source_revision_id"], first["candidate_revision_id"]);
    let frame = h.call("get_repair_comparison_frame", frame_args.clone())["data"].clone();
    let expected = serde_json::to_value(hemo_service::records::frame_info(
        &result.baseline.frames[0],
    ))
    .unwrap();
    assert_eq!(frame["branches"][0], expected["branches"][0]);
    assert_eq!(frame["run_id"], result.baseline.run_id.to_string());
    assert_eq!(
        frame,
        h.call("get_repair_comparison_frame", frame_args)["data"]
    );
    assert_eq!(h.repo.list(None, 10).unwrap().len(), 2);
    let tiny = Service::new(
        h.service.registry.clone(),
        h.service.owner,
        h.clock.clone(),
        ServiceOptions {
            export_bytes: 50,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(
        tiny.execute(
            "get_repair_comparison_result",
            json!({"twin_id":id,"pair_id":pair,"limit":1}),
            &Cancellation::default()
        )
        .unwrap_err()
        .code,
        "model_limit"
    );
    assert_eq!(tiny.execute("get_repair_comparison_frame",json!({"twin_id":id,"pair_id":pair,"scenario":"baseline","frame_index":0,"section":"branches","limit":1}),&Cancellation::default()).unwrap_err().code,"model_limit");
    assert_eq!(h.service.execute("get_repair_comparison_frame",json!({"twin_id":id,"pair_id":pair,"scenario":"baseline","frame_index":9999,"section":"branches"}),&Cancellation::default()).unwrap_err().code,"invalid_arguments");
    assert_eq!(
        h.call("get_repair_comparison_status", json!({"twin_id":id}))["data"],
        json!({"state":"published","pair_id":pair})
    );
    h.call(
        "release_repair_comparison_result",
        json!({"twin_id":id,"pair_id":pair}),
    );
    let second = h.call("start_repair_comparison", start(id));
    let next = Uuid::parse_str(second["data"]["pair_id"].as_str().unwrap()).unwrap();
    assert_ne!(next, pair);
    assert_eq!(h.call("get_repair_comparison_frame",json!({"twin_id":id,"pair_id":pair,"scenario":"baseline","frame_index":0,"section":"branches"}))["error"]["code"],"not_found");
    assert_eq!(
        h.call(
            "retry_repair_comparison",
            json!({"twin_id":id,"pair_id":pair})
        )["error"]["code"],
        "not_found"
    );
    assert_eq!(
        h.call(
            "release_repair_comparison_result",
            json!({"twin_id":id,"pair_id":pair})
        )["error"]["code"],
        "not_found"
    );
    assert_eq!(
        h.call("get_repair_comparison_status", json!({"twin_id":id}))["data"],
        json!({"state":"published","pair_id":next})
    );
}

#[test]
fn closed_frame_compartments_match_each_scenario_sample() {
    let h = Harness::new(true, false);
    let circuit: Value = serde_json::from_str(include_str!(
        "../../hemo-service/tests/fixtures/closed-circuit.json"
    ))
    .unwrap();
    let options = serde_json::from_value(json!({"mesh_format":"stl","geometry_units":"metres","inlet_boundary":0,"data_origin":"synthetic_fixture","wall":{"young_modulus_pa":300000,"thickness_mm":0.2,"poisson_ratio":0.5},"inflow":{"kind":"closed_circulation","circuit":circuit}})).unwrap();
    let clinical = json!({"systolic_bp_mmhg":120,"diastolic_bp_mmhg":80,"heart_rate_bpm":75,"cardiac_output_l_min":0.5,"cardiac_output_origin":"estimated"}).to_string();
    let (twin, context) = hemo_service::inputs::create(
        options,
        include_bytes!("fixtures/stenosed-tube.stl"),
        clinical.as_bytes(),
        None,
        Default::default(),
        Default::default(),
        Default::default(),
    )
    .unwrap();
    let id = h
        .service
        .registry
        .insert(h.service.owner, twin, context)
        .unwrap();
    let mut input = start(id);
    input["interventions"] = json!([{"kind":"occlude","branch_id":0,"restriction":{"kind":"resistance_multiplier","multiplier":2.0}}]);
    let state = h.call("start_repair_comparison", input);
    let pair = Uuid::parse_str(state["data"]["pair_id"].as_str().unwrap()).unwrap();
    let (result, _) = h
        .service
        .registry
        .read_comparison(id, h.service.owner, pair)
        .unwrap();
    for (scenario, run) in [
        ("baseline", &result.baseline),
        ("candidate", &result.candidate),
    ] {
        for (index, frame) in run.frames.iter().enumerate() {
            let native = serde_json::to_value(hemo_service::records::frame_info(frame)).unwrap();
            let mut offset = 0;
            let mut pressures = Vec::new();
            let mut volumes = Vec::new();
            loop {
                let args = json!({"twin_id":id,"pair_id":pair,"scenario":scenario,"frame_index":index,"section":"compartments","offset":offset,"limit":1});
                let page = h.call("get_repair_comparison_frame", args)["data"].clone();
                assert_eq!(page["run_id"], run.run_id.to_string());
                assert_eq!(
                    page["scenario_revision_id"],
                    run.anatomy_revision.as_uuid().to_string()
                );
                assert_eq!(
                    page["source_revision_id"],
                    result.source_revision.as_uuid().to_string()
                );
                assert_eq!(page["frame_index"], index);
                assert_eq!(page["time_seconds"], frame.time_seconds);
                assert_eq!(
                    page["total_circulation_volume_m3"],
                    native["circuit"]["total_circulation_volume_m3"]
                );
                for c in page["compartments"].as_array().unwrap() {
                    assert_eq!(c["compartment_index"], pressures.len());
                    pressures.push(c["pressure_pa"].clone());
                    volumes.push(c["volume_m3"].clone());
                }
                match page["next_offset"].as_u64() {
                    Some(next) => offset = next as usize,
                    None => break,
                }
            }
            assert_eq!(Value::Array(pressures), native["circuit"]["pressures_pa"]);
            assert_eq!(Value::Array(volumes), native["circuit"]["volumes_m3"]);
        }
    }
}

#[tokio::test(flavor = "multi_thread", worker_threads = 2)]
async fn stdio_notification_cancels_its_job_and_control_remains_responsive() {
    let h = Harness::new(true, false);
    let id = h.insert();
    let (client, server) = tokio::io::duplex(1_000_000);
    let (client_read, mut client_write) = tokio::io::split(client);
    let (server_read, server_write) = tokio::io::split(server);
    let service = h.service.clone();
    let task = tokio::spawn(stdio::serve(
        server_read,
        server_write,
        service,
        stdio::Options {
            compute_parallelism: 1,
            control_parallelism: 1,
            ..Default::default()
        },
        std::future::pending(),
    ));
    let mut reader = BufReader::new(client_read);
    async fn send(w: &mut tokio::io::WriteHalf<tokio::io::DuplexStream>, v: Value) {
        w.write_all(format!("{v}\n").as_bytes()).await.unwrap();
    }
    async fn recv(r: &mut BufReader<tokio::io::ReadHalf<tokio::io::DuplexStream>>) -> Value {
        let mut line = String::new();
        tokio::time::timeout(Duration::from_secs(10), r.read_line(&mut line))
            .await
            .unwrap()
            .unwrap();
        serde_json::from_str(&line).unwrap()
    }
    send(&mut client_write,json!({"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2025-06-18","capabilities":{},"clientInfo":{"name":"test","version":"1"}}})).await;
    assert!(
        recv(&mut reader).await["result"]["instructions"]
            .as_str()
            .unwrap()
            .contains("hemo://comparison-policy")
    );
    send(
        &mut client_write,
        json!({"jsonrpc":"2.0","method":"notifications/initialized"}),
    )
    .await;
    send(&mut client_write,json!({"jsonrpc":"2.0","id":2,"method":"resources/read","params":{"uri":"hemo://comparison-policy"}})).await;
    let resource = recv(&mut reader).await;
    let disclosure: Value =
        serde_json::from_str(resource["result"]["contents"][0]["text"].as_str().unwrap()).unwrap();
    assert_eq!(disclosure["enabled"], true);
    let mut args = start(id);
    args["duration_seconds"] = json!(50.0);
    args["sample_interval_seconds"] = json!(0.1);
    send(&mut client_write,json!({"jsonrpc":"2.0","id":3,"method":"tools/call","params":{"name":"start_repair_comparison","arguments":args}})).await;
    let job_id = tokio::time::timeout(Duration::from_secs(10), async {
        loop {
            if let ManagedComparisonStatus::Running { job_id } = h
                .service
                .registry
                .comparison_status(id, h.service.owner)
                .unwrap()
            {
                break job_id;
            }
            tokio::time::sleep(Duration::from_millis(1)).await;
        }
    })
    .await
    .unwrap();
    send(&mut client_write,json!({"jsonrpc":"2.0","id":4,"method":"tools/call","params":{"name":"get_repair_comparison_status","arguments":{"twin_id":id}}})).await;
    let state = recv(&mut reader).await;
    assert_eq!(state["id"], 4);
    assert_eq!(
        state["result"]["structuredContent"]["data"]["job_id"],
        job_id.to_string()
    );
    send(
        &mut client_write,
        json!({"jsonrpc":"2.0","method":"notifications/cancelled","params":{"requestId":3}}),
    )
    .await;
    send(
        &mut client_write,
        json!({"jsonrpc":"2.0","id":5,"method":"ping","params":{}}),
    )
    .await;
    assert_eq!(recv(&mut reader).await["id"], 5);
    tokio::time::timeout(Duration::from_secs(10), async {
        loop {
            if h.service
                .registry
                .comparison_status(id, h.service.owner)
                .unwrap()
                == ManagedComparisonStatus::Idle
            {
                break;
            }
            tokio::time::sleep(Duration::from_millis(1)).await;
        }
    })
    .await
    .unwrap();
    assert!(h.repo.list(None, 10).unwrap().is_empty());
    let engine = hemo_intervene::revision::InterventionEngine::new(
        &hemo_intervene::CpuDeformer,
        &hemo_geom::extraction::VoronoiCenterlines,
        hemo_intervene::revision::RevisionOptions::default(),
    )
    .unwrap();
    let replacement = h
        .service
        .registry
        .prepare_comparison(id, h.service.owner, &engine, &[], COMPARISON_POLICY_VERSION)
        .unwrap();
    let replacement_handle = replacement.cancellation_handle();
    let new_job = match h
        .service
        .registry
        .comparison_status(id, h.service.owner)
        .unwrap()
    {
        ManagedComparisonStatus::Running { job_id } => job_id,
        _ => panic!("expected replacement job"),
    };
    assert_ne!(job_id, new_job);
    send(&mut client_write,json!({"jsonrpc":"2.0","id":6,"method":"tools/call","params":{"name":"cancel_repair_comparison","arguments":{"twin_id":id,"job_id":job_id}}})).await;
    assert_eq!(
        recv(&mut reader).await["result"]["structuredContent"]["error"]["code"],
        "not_found"
    );
    assert!(!replacement_handle.is_cancelled());
    send(&mut client_write,json!({"jsonrpc":"2.0","id":7,"method":"tools/call","params":{"name":"cancel_repair_comparison","arguments":{"twin_id":id,"job_id":new_job}}})).await;
    assert_eq!(
        recv(&mut reader).await["result"]["structuredContent"]["data"]["cancel_requested"],
        true
    );
    assert!(replacement_handle.is_cancelled());
    drop(replacement);
    client_write.shutdown().await.unwrap();
    tokio::time::timeout(Duration::from_secs(10), task)
        .await
        .unwrap()
        .unwrap()
        .unwrap();
}

#[tokio::test(flavor = "multi_thread", worker_threads = 2)]
async fn stdio_comparison_round_trip_obeys_discovered_schemas() {
    let h = Harness::new(true, false);
    let id = h.insert();
    let (client, server) = tokio::io::duplex(1_000_000);
    let (client_read, mut client_write) = tokio::io::split(client);
    let (server_read, server_write) = tokio::io::split(server);
    let task = tokio::spawn(stdio::serve(
        server_read,
        server_write,
        h.service.clone(),
        stdio::Options::default(),
        std::future::pending(),
    ));
    let mut reader = BufReader::new(client_read);
    async fn send(w: &mut tokio::io::WriteHalf<tokio::io::DuplexStream>, v: Value) {
        w.write_all(format!("{v}\n").as_bytes()).await.unwrap();
    }
    async fn recv(r: &mut BufReader<tokio::io::ReadHalf<tokio::io::DuplexStream>>) -> Value {
        let mut line = String::new();
        tokio::time::timeout(Duration::from_secs(10), r.read_line(&mut line))
            .await
            .unwrap()
            .unwrap();
        serde_json::from_str(&line).unwrap()
    }
    send(&mut client_write,json!({"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2025-06-18","capabilities":{},"clientInfo":{"name":"test","version":"1"}}})).await;
    assert_eq!(recv(&mut reader).await["id"], 1);
    send(
        &mut client_write,
        json!({"jsonrpc":"2.0","method":"notifications/initialized"}),
    )
    .await;
    let calls = [
        ("start_repair_comparison", start(id)),
        ("get_repair_comparison_status", json!({"twin_id":id})),
    ];
    let mut pair = None;
    for (index, (name, args)) in calls.into_iter().enumerate() {
        let tool = catalog::tools()
            .into_iter()
            .find(|v| v["name"] == name)
            .unwrap();
        assert!(jsonschema::is_valid(&tool["inputSchema"], &args));
        send(&mut client_write,json!({"jsonrpc":"2.0","id":index+2,"method":"tools/call","params":{"name":name,"arguments":args}})).await;
        let response = recv(&mut reader).await;
        assert_eq!(response["result"]["isError"], false);
        let structured = &response["result"]["structuredContent"];
        assert!(jsonschema::is_valid(&tool["outputSchema"], structured));
        assert_eq!(
            serde_json::from_str::<Value>(
                response["result"]["content"][0]["text"].as_str().unwrap()
            )
            .unwrap(),
            *structured
        );
        assert_eq!(structured["data"]["state"], "published");
        if let Some(ref p) = pair {
            assert_eq!(&structured["data"]["pair_id"], p);
        } else {
            pair = Some(structured["data"]["pair_id"].clone());
        }
    }
    let pair = pair.unwrap();
    let args = json!({"twin_id":id,"pair_id":pair,"limit":1});
    send(&mut client_write,json!({"jsonrpc":"2.0","id":4,"method":"tools/call","params":{"name":"get_repair_comparison_result","arguments":args}})).await;
    let response = recv(&mut reader).await;
    let tool = catalog::tools()
        .into_iter()
        .find(|v| v["name"] == "get_repair_comparison_result")
        .unwrap();
    assert!(jsonschema::is_valid(
        &tool["outputSchema"],
        &response["result"]["structuredContent"]
    ));
    assert_eq!(
        response["result"]["structuredContent"]["data"]["pair_id"],
        pair
    );
    let frame_args = json!({"twin_id":id,"pair_id":pair,"scenario":"baseline","frame_index":0,"section":"branches","limit":1});
    let frame_tool = catalog::tools()
        .into_iter()
        .find(|v| v["name"] == "get_repair_comparison_frame")
        .unwrap();
    assert!(jsonschema::is_valid(
        &frame_tool["inputSchema"],
        &frame_args
    ));
    send(&mut client_write,json!({"jsonrpc":"2.0","id":5,"method":"tools/call","params":{"name":"get_repair_comparison_frame","arguments":frame_args}})).await;
    let frame = recv(&mut reader).await;
    assert!(jsonschema::is_valid(
        &frame_tool["outputSchema"],
        &frame["result"]["structuredContent"]
    ));
    assert_eq!(
        frame["result"]["structuredContent"]["data"]["pair_id"],
        pair
    );
    assert_eq!(
        frame["result"]["structuredContent"]["data"]["branches"]
            .as_array()
            .unwrap()
            .len(),
        1
    );
    send(&mut client_write,json!({"jsonrpc":"2.0","id":6,"method":"tools/call","params":{"name":"release_repair_comparison_result","arguments":{"twin_id":id,"pair_id":pair}}})).await;
    assert_eq!(
        recv(&mut reader).await["result"]["structuredContent"]["data"]["state"],
        "idle"
    );
    assert_eq!(h.repo.list(None, 10).unwrap().len(), 2);
    client_write.shutdown().await.unwrap();
    tokio::time::timeout(Duration::from_secs(10), task)
        .await
        .unwrap()
        .unwrap()
        .unwrap();
}
