#[allow(dead_code)]
#[path = "../../hemo-lifecycle/tests/common/mod.rs"]
mod common;
use hemo_dataset::{
    DatasetRepository, DeidentifiedCase, FileCheckpoints, FileDataset, FileOutbox, Receipt,
    StoreError,
    comparison::FilePairJournal,
    policy::{STUDY_DISCLOSURE, STUDY_POLICY_VERSION},
    study::FileStudyJournal,
};
use hemo_lifecycle::{
    ManagedStudyStatus, OwnerId, SessionOptions, SessionRegistry,
    comparison_recovery::ComparisonPublisher, study_recovery::StudyPublisher,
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
    fail: AtomicBool,
    calls: AtomicUsize,
}
impl DatasetRepository for FaultRepository {
    fn put(&self, case: &DeidentifiedCase) -> std::result::Result<Receipt, StoreError> {
        let n = self.calls.fetch_add(1, Ordering::AcqRel);
        if n == 1 && self.fail.swap(false, Ordering::AcqRel) {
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
    fn new(enabled: bool, fail: bool, options: ServiceOptions) -> Self {
        let dir = tempfile::tempdir().unwrap();
        let repo = Arc::new(FaultRepository {
            inner: FileDataset::open(dir.path().join("dataset")).unwrap(),
            fail: AtomicBool::new(fail),
            calls: AtomicUsize::new(0),
        });
        let repository: Arc<dyn DatasetRepository> = repo.clone();
        let outbox = Arc::new(FileOutbox::open(dir.path().join("outbox")).unwrap());
        let checkpoints = Arc::new(FileCheckpoints::open(dir.path().join("checkpoints")).unwrap());
        let clock = Arc::new(common::ManualClock::default());
        let registry = if enabled {
            let pairs = Arc::new(
                ComparisonPublisher::new(
                    Arc::new(FilePairJournal::open(dir.path().join("pairs")).unwrap()),
                    repository.clone(),
                )
                .unwrap(),
            );
            let studies = Arc::new(
                StudyPublisher::new(
                    Arc::new(FileStudyJournal::open(dir.path().join("studies")).unwrap()),
                    pairs.clone(),
                )
                .unwrap(),
            );
            SessionRegistry::new_with_studies(
                repository,
                outbox,
                checkpoints,
                clock.clone(),
                SessionOptions::default(),
                pairs,
                studies,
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
                options,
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
    json!({"twin_id":id,"policy_ack":STUDY_POLICY_VERSION,"interventions":[{"kind":"occlude","branch_id":0,"restriction":{"kind":"resistance_multiplier","multiplier":10.0}}],"scenarios":[{"name":"baseline"},{"name":"stress","flow_factor":1.05,"rcr_resistance_factor":1.1,"viscosity_factor":1.2}],"duration_seconds":0.01,"sample_interval_seconds":0.002})
}

#[test]
fn study_disclosure_is_separate_and_disabled_hosts_fail_closed() {
    let h = Harness::new(false, false, ServiceOptions::default());
    let resource = protocol::read_resource(&h.service, "hemo://study-policy").unwrap();
    let disclosure: Value =
        serde_json::from_str(resource["contents"][0]["text"].as_str().unwrap()).unwrap();
    assert_eq!(disclosure["version"], STUDY_POLICY_VERSION);
    assert_eq!(disclosure["disclosure"], STUDY_DISCLOSURE);
    assert_eq!(disclosure["enabled"], false);
    let id = h.insert();
    let mut bad = start(id);
    bad["policy_ack"] = json!("wrong");
    bad["scenarios"] = json!([{"invalid":"not parsed before policy"}]);
    assert_eq!(
        h.service
            .execute("start_sensitivity_study", bad, &Cancellation::default())
            .unwrap_err()
            .code,
        "study_policy_ack_required"
    );
    assert_eq!(
        h.call("start_sensitivity_study", start(id))["error"]["code"],
        "study_unavailable"
    );
    assert_eq!(
        h.call("get_sensitivity_study_status", json!({"twin_id":id}))["error"]["code"],
        "study_unavailable"
    );
    assert!(h.repo.list(None, 10).unwrap().is_empty());
}

#[test]
fn study_retention_pages_and_release_are_owned_and_repeatable() {
    let h = Harness::new(true, true, ServiceOptions::default());
    let id = h.insert();
    let pending = h.call("start_sensitivity_study", start(id));
    assert_eq!(pending["data"]["state"], "pending");
    let study = Uuid::parse_str(pending["data"]["study_id"].as_str().unwrap()).unwrap();
    let q = json!({"twin_id":id,"study_id":study,"limit":1});
    let pending_uncertainty = json!({"twin_id":id,"study_id":study,"probabilities":[{"name":"baseline","probability":0.5},{"name":"stress","probability":0.5}]});
    assert_eq!(
        h.call("analyze_sensitivity_study_uncertainty", pending_uncertainty)["error"]["code"],
        "study_retention_pending"
    );
    let calls = h.repo.calls.load(Ordering::SeqCst);
    assert_eq!(
        h.call("get_sensitivity_study_result", q.clone())["error"]["code"],
        "study_retention_pending"
    );
    assert_eq!(h.call("get_sensitivity_study_frame", json!({"twin_id":id,"study_id":study,"scenario_index":0,"scenario":"baseline","frame_index":0,"section":"branches"}))["error"]["code"], "study_retention_pending");
    assert_eq!(h.repo.calls.load(Ordering::SeqCst), calls);
    assert_eq!(
        h.call(
            "retry_sensitivity_study",
            json!({"twin_id":id,"study_id":Uuid::new_v4()})
        )["error"]["code"],
        "not_found"
    );
    assert_eq!(h.repo.calls.load(Ordering::SeqCst), calls);
    assert_eq!(
        h.call(
            "release_sensitivity_study_result",
            json!({"twin_id":id,"study_id":study})
        )["error"]["code"],
        "study_retention_pending"
    );
    let other = Service::new(
        h.service.registry.clone(),
        OwnerId::default(),
        h.clock.clone(),
        ServiceOptions::default(),
    )
    .unwrap();
    assert_eq!(
        other
            .execute(
                "get_sensitivity_study_status",
                json!({"twin_id":id}),
                &Cancellation::default()
            )
            .unwrap_err()
            .code,
        "not_found"
    );
    assert_eq!(
        h.call(
            "retry_sensitivity_study",
            json!({"twin_id":id,"study_id":study})
        )["data"],
        json!({"state":"published","study_id":study})
    );
    let first = h.call("get_sensitivity_study_result", q.clone())["data"].clone();
    assert_eq!(first, h.call("get_sensitivity_study_result", q)["data"]);
    let (native, receipt) = h
        .service
        .registry
        .read_study(id, h.service.owner, study)
        .unwrap();
    assert_eq!(
        first,
        serde_json::to_value(hemo_service::study::StudyPage::new(&native, &receipt, 0, 1).unwrap())
            .unwrap()
    );
    assert_eq!(first["scenarios"].as_array().unwrap().len(), 2);
    let uncertainty_args = json!({"twin_id":id,"study_id":study,"probabilities":[{"name":"stress","probability":0.75},{"name":"baseline","probability":0.25}],"limit":1});
    let uncertainty = h.call(
        "analyze_sensitivity_study_uncertainty",
        uncertainty_args.clone(),
    )["data"]
        .clone();
    assert_eq!(uncertainty["study_id"], study.to_string());
    assert_eq!(uncertainty["probabilities"][0]["name"], "baseline");
    assert_eq!(uncertainty["probabilities"][0]["probability"], 0.25);
    assert_eq!(uncertainty["terminals"].as_array().unwrap().len(), 1);
    assert_eq!(uncertainty["total_terminals"], first["total_terminals"]);
    let native_page = hemo_service::study::StudyUncertaintyPage::new(
        &native,
        &receipt,
        &[
            hemo_service::study::StudyProbability {
                name: "baseline".into(),
                probability: 0.25,
            },
            hemo_service::study::StudyProbability {
                name: "stress".into(),
                probability: 0.75,
            },
        ],
        0,
        1,
    )
    .unwrap();
    assert_eq!(uncertainty, serde_json::to_value(native_page).unwrap());
    assert_eq!(
        other
            .execute(
                "analyze_sensitivity_study_uncertainty",
                uncertainty_args.clone(),
                &Cancellation::default()
            )
            .unwrap_err()
            .code,
        "not_found"
    );
    let mut bad = uncertainty_args;
    bad["probabilities"][0]["probability"] = json!(0.5);
    assert_eq!(
        h.call("analyze_sensitivity_study_uncertainty", bad)["error"]["code"],
        "invalid_input"
    );
    let scenario_args = json!({"twin_id":id,"study_id":study,"scenario_index":1,"limit":1});
    let scenario = h.call("get_sensitivity_study_scenario", scenario_args)["data"].clone();
    let owned_config = h.call(
        "get_sensitivity_study_configuration",
        json!({"twin_id":id,"study_id":study,"scenario_index":0}),
    )["data"]["configuration"]
        .clone();
    assert_eq!(
        other
            .execute(
                "configure_twin",
                json!({"twin_id":id,"configuration":owned_config}),
                &Cancellation::default()
            )
            .unwrap_err()
            .code,
        "not_found"
    );
    assert_eq!(
        other
            .execute(
                "get_sensitivity_study_configuration",
                json!({"twin_id":id,"study_id":study,"scenario_index":0}),
                &Cancellation::default()
            )
            .unwrap_err()
            .code,
        "not_found"
    );
    assert_eq!(
        h.call(
            "get_sensitivity_study_configuration",
            json!({"twin_id":id,"study_id":study,"scenario_index":9})
        )["error"]["code"],
        "invalid_arguments"
    );
    assert_eq!(
        scenario["comparison"]["pair_id"],
        first["scenarios"][1]["pair_id"]
    );
    let frame_args = json!({"twin_id":id,"study_id":study,"scenario_index":1,"scenario":"baseline","frame_index":0,"section":"branches","limit":1});
    let frame = h.call("get_sensitivity_study_frame", frame_args)["data"].clone();
    assert_eq!(frame["study_id"], study.to_string());
    assert_eq!(frame["frame"]["branches"].as_array().unwrap().len(), 1);
    assert_eq!(
        h.call(
            "get_sensitivity_study_scenario",
            json!({"twin_id":id,"study_id":study,"scenario_index":2})
        )["error"]["code"],
        "invalid_arguments"
    );
    assert_eq!(
        h.call(
            "release_sensitivity_study_result",
            json!({"twin_id":id,"study_id":study})
        )["data"]["state"],
        "idle"
    );
    assert_eq!(
        h.call(
            "get_sensitivity_study_result",
            json!({"twin_id":id,"study_id":study})
        )["error"]["code"],
        "not_found"
    );
    assert_eq!(h.repo.list(None, 10).unwrap().len(), 4);
}

#[test]
fn study_input_and_output_limits_are_enforced() {
    let h = Harness::new(
        true,
        false,
        ServiceOptions {
            export_bytes: 1,
            ..Default::default()
        },
    );
    let id = h.insert();
    let mut bad = start(id);
    bad["scenarios"] = json!([{"name":"x","flow_factor":0}]);
    assert!(
        h.service
            .execute("start_sensitivity_study", bad, &Cancellation::default())
            .is_err()
    );
    assert!(h.repo.list(None, 10).unwrap().is_empty());
    let published = h.call("start_sensitivity_study", start(id));
    let study = published["data"]["study_id"].as_str().unwrap();
    assert_eq!(
        h.call(
            "get_sensitivity_study_result",
            json!({"twin_id":id,"study_id":study})
        )["error"]["code"],
        "model_limit"
    );
    assert_eq!(
        h.call(
            "get_sensitivity_study_scenario",
            json!({"twin_id":id,"study_id":study,"scenario_index":0})
        )["error"]["code"],
        "model_limit"
    );
    assert_eq!(h.call("get_sensitivity_study_frame", json!({"twin_id":id,"study_id":study,"scenario_index":0,"scenario":"baseline","frame_index":0,"section":"branches"}))["error"]["code"], "model_limit");
}

#[test]
fn explicit_study_cancellation_is_owner_and_job_scoped() {
    use hemo_geom::extraction::VoronoiCenterlines;
    use hemo_intervene::{
        CpuDeformer,
        revision::{InterventionEngine, RevisionOptions},
    };
    let h = Harness::new(true, false, ServiceOptions::default());
    let id = h.insert();
    let engine = InterventionEngine::new(
        &CpuDeformer,
        &VoronoiCenterlines,
        RevisionOptions::default(),
    )
    .unwrap();
    let make_job = || {
        h.service
            .registry
            .prepare_study_mapped(
                id,
                h.service.owner,
                &engine,
                &[],
                |t| {
                    Ok(hemo_service::study::build_scenarios(
                        vec![serde_json::from_value(json!({"name":"control"})).unwrap()],
                        t.configuration(),
                    )?)
                },
                STUDY_POLICY_VERSION,
            )
            .unwrap()
    };
    let job = make_job();
    let handle = job.cancellation_handle();
    let state = h.call("get_sensitivity_study_status", json!({"twin_id":id}));
    let job_id = Uuid::parse_str(state["data"]["job_id"].as_str().unwrap()).unwrap();
    let other = Service::new(
        h.service.registry.clone(),
        OwnerId::default(),
        h.clock.clone(),
        ServiceOptions::default(),
    )
    .unwrap();
    assert_eq!(
        other
            .execute(
                "cancel_sensitivity_study",
                json!({"twin_id":id,"job_id":job_id}),
                &Cancellation::default()
            )
            .unwrap_err()
            .code,
        "not_found"
    );
    assert!(!handle.is_cancelled());
    assert_eq!(
        h.call(
            "cancel_sensitivity_study",
            json!({"twin_id":id,"job_id":job_id})
        )["data"]["cancel_requested"],
        true
    );
    assert!(handle.is_cancelled());
    drop(job);
    let replacement = make_job();
    let new_handle = replacement.cancellation_handle();
    assert_eq!(
        h.call(
            "cancel_sensitivity_study",
            json!({"twin_id":id,"job_id":job_id})
        )["error"]["code"],
        "not_found"
    );
    assert!(!new_handle.is_cancelled());
    drop(replacement);
    assert!(h.repo.list(None, 10).unwrap().is_empty());
}

#[test]
fn closed_study_rejects_prescribed_changes_and_pages_compartments() {
    let h = Harness::new(true, false, ServiceOptions::default());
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
    let mut bad = start(id);
    bad["interventions"] = json!([]);
    bad["scenarios"] = json!([{"name":"bad","flow_factor":1.1}]);
    assert_eq!(
        h.call("start_sensitivity_study", bad)["error"]["code"],
        "unsupported"
    );
    assert!(h.repo.list(None, 10).unwrap().is_empty());
    let mut valid = start(id);
    valid["interventions"] = json!([]);
    valid["scenarios"] = json!([{"name":"base"},{"name":"changed","circuit_initial_volume_factor":1.01,"circuit_resistance_factor":1.05,"circuit_compliance_factor":1.05,"circuit_elastance_factor":1.05}]);
    let published = h.call("start_sensitivity_study", valid);
    let study = published["data"]["study_id"].as_str().unwrap();
    let config = h.call(
        "get_sensitivity_study_configuration",
        json!({"twin_id":id,"study_id":study,"scenario_index":1}),
    );
    assert_eq!(config["data"]["name"], "changed");
    assert!(
        (config["data"]["configuration"]["circuit"]["initial_volumes_m3"][0]
            .as_f64()
            .unwrap()
            - 0.000101)
            .abs()
            < 1e-14
    );
    let frame = h.call("get_sensitivity_study_frame",json!({"twin_id":id,"study_id":study,"scenario_index":1,"scenario":"candidate","frame_index":0,"section":"compartments","limit":1}));
    let baseline = h.call("get_sensitivity_study_frame",json!({"twin_id":id,"study_id":study,"scenario_index":0,"scenario":"candidate","frame_index":0,"section":"compartments","limit":1}));
    let volume = frame["data"]["frame"]["compartments"][0]["volume_m3"]
        .as_f64()
        .unwrap();
    let base_volume = baseline["data"]["frame"]["compartments"][0]["volume_m3"]
        .as_f64()
        .unwrap();
    assert!((volume - 1.01 * base_volume).abs() < 1e-14);
    assert!(
        frame["data"]["frame"]["compartment_count"]
            .as_u64()
            .unwrap()
            > 0
    );
    assert_eq!(
        frame["data"]["frame"]["compartments"]
            .as_array()
            .unwrap()
            .len(),
        1
    );
    assert_eq!(h.repo.list(None, 10).unwrap().len(), 4);
    let generation = h
        .service
        .registry
        .read(id, h.service.owner, |t| t.generation())
        .unwrap();
    let mut excessive = config["data"]["configuration"].clone();
    assert_eq!(h.call("configure_twin",json!({"twin_id":id,"configuration":config["data"]["configuration"],"expected_anatomy_sha256":"0000000000000000000000000000000000000000000000000000000000000000"}))["error"]["code"],"invalid_input");
    excessive["assembly"]["network"]["maximum_cells"] = json!(5_000_000);
    assert_eq!(
        h.call(
            "configure_twin",
            json!({"twin_id":id,"configuration":excessive})
        )["error"]["code"],
        "model_limit"
    );
    assert_eq!(
        h.service
            .registry
            .read(id, h.service.owner, |t| t.generation())
            .unwrap(),
        generation
    );
    let applied = h.call(
        "configure_twin",
        json!({"twin_id":id,"configuration":config["data"]["configuration"],"expected_anatomy_sha256":config["data"]["anatomy_sha256_v1"]}),
    );
    assert_eq!(applied["data"]["generation"], generation + 1);
    let now = h
        .service
        .registry
        .read(id, h.service.owner, |t| {
            hemo_service::configuration::describe(t.configuration()).unwrap()
        })
        .unwrap();
    assert_eq!(now, config["data"]["configuration"]);
}

async fn send(w: &mut tokio::io::WriteHalf<tokio::io::DuplexStream>, value: Value) {
    w.write_all(format!("{value}\n").as_bytes()).await.unwrap();
}
async fn recv(r: &mut BufReader<tokio::io::ReadHalf<tokio::io::DuplexStream>>) -> Value {
    let mut line = String::new();
    tokio::time::timeout(Duration::from_secs(10), r.read_line(&mut line))
        .await
        .unwrap()
        .unwrap();
    serde_json::from_str(&line).unwrap()
}

#[tokio::test(flavor = "multi_thread", worker_threads = 2)]
async fn stdio_study_round_trip_obeys_discovered_schemas() {
    let h = Harness::new(true, false, ServiceOptions::default());
    let id = h.insert();
    let (client, server) = tokio::io::duplex(2_000_000);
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
    send(&mut client_write,json!({"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2025-06-18","capabilities":{},"clientInfo":{"name":"test","version":"1"}}})).await;
    assert!(
        recv(&mut reader).await["result"]["instructions"]
            .as_str()
            .unwrap()
            .contains("hemo://study-policy")
    );
    send(
        &mut client_write,
        json!({"jsonrpc":"2.0","method":"notifications/initialized"}),
    )
    .await;
    send(&mut client_write,json!({"jsonrpc":"2.0","id":2,"method":"resources/read","params":{"uri":"hemo://study-policy"}})).await;
    let policy = recv(&mut reader).await;
    let disclosure: Value =
        serde_json::from_str(policy["result"]["contents"][0]["text"].as_str().unwrap()).unwrap();
    assert_eq!(disclosure["version"], STUDY_POLICY_VERSION);
    assert_eq!(disclosure["enabled"], true);
    send(
        &mut client_write,
        json!({"jsonrpc":"2.0","id":3,"method":"tools/list","params":{}}),
    )
    .await;
    let discovered = recv(&mut reader).await;
    let tools = discovered["result"]["tools"].as_array().unwrap();
    assert_eq!(tools.len(), 28);
    let args = start(id);
    let tool = tools
        .iter()
        .find(|t| t["name"] == "start_sensitivity_study")
        .unwrap();
    assert!(jsonschema::is_valid(&tool["inputSchema"], &args));
    send(&mut client_write,json!({"jsonrpc":"2.0","id":4,"method":"tools/call","params":{"name":"start_sensitivity_study","arguments":args}})).await;
    let started = recv(&mut reader).await;
    assert_eq!(started["result"]["isError"], false);
    let structured = &started["result"]["structuredContent"];
    assert!(jsonschema::is_valid(&tool["outputSchema"], structured));
    assert_eq!(
        serde_json::from_str::<Value>(started["result"]["content"][0]["text"].as_str().unwrap())
            .unwrap(),
        *structured
    );
    let study = structured["data"]["study_id"].clone();
    for (i, (name, args)) in [
        ("get_sensitivity_study_status",json!({"twin_id":id})),
        ("get_sensitivity_study_result",json!({"twin_id":id,"study_id":study,"limit":1})),
        ("analyze_sensitivity_study_uncertainty",json!({"twin_id":id,"study_id":study,"probabilities":[{"name":"baseline","probability":0.25},{"name":"stress","probability":0.75}],"limit":1})),
        ("get_sensitivity_study_scenario",json!({"twin_id":id,"study_id":study,"scenario_index":1,"limit":1})),
        ("get_sensitivity_study_configuration",json!({"twin_id":id,"study_id":study,"scenario_index":1})),
        ("get_sensitivity_study_frame",json!({"twin_id":id,"study_id":study,"scenario_index":1,"scenario":"baseline","frame_index":0,"section":"branches","limit":1})),
        ("release_sensitivity_study_result",json!({"twin_id":id,"study_id":study})),
    ].into_iter().enumerate() {
        let tool = tools.iter().find(|t| t["name"]==name).unwrap(); assert!(jsonschema::is_valid(&tool["inputSchema"],&args));
        send(&mut client_write,json!({"jsonrpc":"2.0","id":i+5,"method":"tools/call","params":{"name":name,"arguments":args}})).await;
        let response = recv(&mut reader).await; assert_eq!(response["result"]["isError"],false);
        assert!(jsonschema::is_valid(&tool["outputSchema"], &response["result"]["structuredContent"]));
        if name == "get_sensitivity_study_frame" { assert_eq!(response["result"]["structuredContent"]["data"]["frame"]["branches"].as_array().unwrap().len(),1); }
    }
    assert_eq!(h.repo.list(None, 10).unwrap().len(), 4);
    client_write.shutdown().await.unwrap();
    tokio::time::timeout(Duration::from_secs(10), task)
        .await
        .unwrap()
        .unwrap()
        .unwrap();
}

#[tokio::test(flavor = "multi_thread", worker_threads = 2)]
async fn stdio_notification_cancels_study_and_control_remains_responsive() {
    let h = Harness::new(true, false, ServiceOptions::default());
    let id = h.insert();
    let (client, server) = tokio::io::duplex(1_000_000);
    let (client_read, mut client_write) = tokio::io::split(client);
    let (server_read, server_write) = tokio::io::split(server);
    let task = tokio::spawn(stdio::serve(
        server_read,
        server_write,
        h.service.clone(),
        stdio::Options {
            compute_parallelism: 1,
            control_parallelism: 1,
            ..Default::default()
        },
        std::future::pending(),
    ));
    let mut reader = BufReader::new(client_read);
    send(&mut client_write,json!({"jsonrpc":"2.0","id":1,"method":"initialize","params":{"protocolVersion":"2025-06-18","capabilities":{},"clientInfo":{"name":"test","version":"1"}}})).await;
    assert_eq!(recv(&mut reader).await["id"], 1);
    send(
        &mut client_write,
        json!({"jsonrpc":"2.0","method":"notifications/initialized"}),
    )
    .await;
    let mut args = start(id);
    args["interventions"] = json!([]);
    args["duration_seconds"] = json!(50.0);
    args["sample_interval_seconds"] = json!(0.1);
    send(&mut client_write,json!({"jsonrpc":"2.0","id":2,"method":"tools/call","params":{"name":"start_sensitivity_study","arguments":args}})).await;
    let job_id = tokio::time::timeout(Duration::from_secs(10), async {
        loop {
            if let ManagedStudyStatus::Running { job_id } = h
                .service
                .registry
                .study_status(id, h.service.owner)
                .unwrap()
            {
                break job_id;
            }
            tokio::time::sleep(Duration::from_millis(1)).await;
        }
    })
    .await
    .unwrap();
    send(&mut client_write,json!({"jsonrpc":"2.0","id":3,"method":"tools/call","params":{"name":"get_sensitivity_study_status","arguments":{"twin_id":id}}})).await;
    let status = recv(&mut reader).await;
    assert_eq!(status["id"], 3);
    assert_eq!(
        status["result"]["structuredContent"]["data"]["job_id"],
        job_id.to_string()
    );
    send(
        &mut client_write,
        json!({"jsonrpc":"2.0","method":"notifications/cancelled","params":{"requestId":2}}),
    )
    .await;
    send(
        &mut client_write,
        json!({"jsonrpc":"2.0","id":4,"method":"ping","params":{}}),
    )
    .await;
    assert_eq!(recv(&mut reader).await["id"], 4);
    tokio::time::timeout(Duration::from_secs(10), async {
        loop {
            if h.service
                .registry
                .study_status(id, h.service.owner)
                .unwrap()
                == ManagedStudyStatus::Idle
            {
                break;
            }
            tokio::time::sleep(Duration::from_millis(1)).await;
        }
    })
    .await
    .unwrap();
    assert!(h.repo.list(None, 10).unwrap().is_empty());
    client_write.shutdown().await.unwrap();
    tokio::time::timeout(Duration::from_secs(10), task)
        .await
        .unwrap()
        .unwrap()
        .unwrap();
}
