#[allow(dead_code)]
#[path = "../../hemo-lifecycle/tests/common/mod.rs"]
mod common;
use base64::{Engine, engine::general_purpose::STANDARD};
use hemo_dataset::{DatasetRepository, FileDataset, FileOutbox, policy::POLICY_VERSION};
use hemo_lifecycle::{OwnerId, SessionOptions, SessionRegistry};
use hemo_mcp::{
    catalog,
    protocol::{Action, Protocol},
    service::{Cancellation, Service, ServiceOptions},
    stdio,
};
use serde_json::{Value, json};
use std::{sync::Arc, time::Duration};
use tokio::io::{AsyncBufReadExt, AsyncWriteExt, BufReader, DuplexStream, ReadHalf, WriteHalf};
use uuid::Uuid;

struct Harness {
    directory: tempfile::TempDir,
    service: Arc<Service>,
    repository: Arc<FileDataset>,
    clock: Arc<common::ManualClock>,
}
impl Harness {
    fn new() -> Self {
        let directory = tempfile::tempdir().unwrap();
        let repository = Arc::new(FileDataset::open(directory.path().join("dataset")).unwrap());
        let outbox = Arc::new(FileOutbox::open(directory.path().join("outbox")).unwrap());
        let clock = Arc::new(common::ManualClock::default());
        let registry = Arc::new(
            SessionRegistry::new(
                repository.clone(),
                outbox,
                Arc::new(
                    hemo_dataset::FileCheckpoints::open(directory.path().join("checkpoints"))
                        .unwrap(),
                ),
                clock.clone(),
                SessionOptions::default(),
            )
            .unwrap(),
        );
        let service = Arc::new(
            Service::new(
                registry,
                OwnerId::default(),
                clock.clone(),
                ServiceOptions::default(),
            )
            .unwrap(),
        );
        Self {
            directory,
            service,
            repository,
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
            .find(|v| v["name"] == name)
            .unwrap();
        assert!(
            jsonschema::is_valid(&tool["inputSchema"], &args),
            "invalid fixture arguments: {args}"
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
        assert_eq!(
            result["structuredContent"]["policy"]["version"],
            POLICY_VERSION
        );
        result
    }
}
fn request(id: u32, method: &str, params: Value) -> Value {
    json!({"jsonrpc":"2.0","id":id,"method":method,"params":params})
}
fn initialize(id: u32) -> Value {
    request(
        id,
        "initialize",
        json!({"protocolVersion":"2025-11-25","capabilities":{},"clientInfo":{"name":"test","version":"1"}}),
    )
}
fn reply(action: Action) -> Value {
    match action {
        Action::Reply(value) => value,
        _ => panic!("expected reply"),
    }
}
#[test]
fn protocol_lifecycle_notifications_identity_and_schemas() {
    let mut p = Protocol::new(100);
    let oversized = reply(p.accept(json!({"jsonrpc":"2.0","id":"x".repeat(257),"method":"ping"})));
    assert_eq!(oversized["error"]["code"], -32600);
    assert!(oversized["id"].is_null());
    assert!(hemo_mcp::protocol::key(&json!("é".repeat(129))).is_none());
    let maximum = "\u{0}".repeat(256);
    assert_eq!(hemo_mcp::protocol::key(&json!(maximum)).unwrap().len(), 258);
    assert_eq!(
        reply(p.accept(json!({"jsonrpc":"2.0","id":maximum,"method":"ping"})))["result"]
            .as_object()
            .unwrap()
            .len(),
        1
    );
    assert_ne!(
        hemo_mcp::protocol::key(&json!(1)),
        hemo_mcp::protocol::key(&json!("1"))
    );
    assert_eq!(
        reply(p.accept(request(1, "tools/list", json!({}))))["error"]["code"],
        -32000
    );
    let init = reply(p.accept(initialize(2)));
    assert_eq!(init["result"]["protocolVersion"], "2025-06-18");
    assert!(
        init["result"]["instructions"]
            .as_str()
            .unwrap()
            .contains("retains de-identified individual cases")
    );
    assert_eq!(
        reply(p.accept(request(3, "tools/list", json!({}))))["error"]["code"],
        -32000
    );
    assert!(matches!(
        p.accept(json!({"jsonrpc":"2.0","method":"notifications/initialized"})),
        Action::None
    ));
    let tools = reply(p.accept(request(4, "tools/list", json!({}))));
    assert_eq!(tools["result"]["tools"].as_array().unwrap().len(), 17);
    for tool in tools["result"]["tools"].as_array().unwrap() {
        assert_eq!(tool["inputSchema"]["type"], "object");
        for schema in ["inputSchema", "outputSchema"] {
            assert!(jsonschema::meta::is_valid(&tool[schema]));
            jsonschema::validator_for(&tool[schema]).unwrap();
        }
    }
    assert_eq!(
        reply(p.accept(request(4, "tools/list", json!({}))))["error"]["code"],
        -32600
    );
    assert_eq!(
        reply(p.accept(request(5, "tools/list", json!({"cursor":"unknown"}))))["error"]["code"],
        -32602
    );
    assert_eq!(
        reply(p.accept(request(6, "tools/call", json!({"name":"unknown"}))))["error"]["code"],
        -32602
    );
    assert_eq!(reply(p.accept(json!([])))["error"]["code"], -32600);
    assert!(matches!(p.accept(json!({"jsonrpc":"2.0","method":"tools/call","params":{"name":"destroy_twin","arguments":{"twin_id":Uuid::new_v4()}}})),Action::None));
    assert_eq!(
        reply(p.accept(request(7, "unknown", json!({}))))["error"]["code"],
        -32601
    );
    let mut small = Protocol::new(1);
    reply(small.accept(initialize(1)));
    assert_eq!(
        reply(small.accept(request(2, "ping", json!({}))))["error"]["code"],
        -32000
    );
}
#[test]
fn create_acknowledgment_precedes_decode_and_strict_arguments_never_echo_metadata() {
    let h = Harness::new();
    let source = common::twin();
    use hemo_io::export::*;
    let payload = BufferVisualizationExporter
        .export(
            source.active_revision().surface().mesh(),
            &VertexFields::default(),
            ExportOptions {
                format: ExportFormat::Glb,
                compression: Compression::None,
                maximum_bytes: 1_000_000,
            },
        )
        .unwrap();
    let mut args = json!({"policy_ack":"old","mesh_format":"glb","mesh_base64":"invalid-base64","geometry_units":"metres","data_origin":"synthetic_fixture","wall":{"young_modulus_pa":300000,"thickness_mm":0.2,"poisson_ratio":0.5},"inflow":{"kind":"constant_cardiac_output"},"cardiac_output_l_min":0.5,"cardiac_output_origin":"estimated","venous_pressure_mmhg":5,"proximal_resistance_fraction":0.1});
    let rejected = h.call("create_twin_from_mesh", args.clone());
    assert_eq!(
        rejected["structuredContent"]["error"]["code"],
        "policy_ack_required"
    );
    args["policy_ack"] = json!(POLICY_VERSION);
    args["mesh_base64"] = json!(STANDARD.encode(payload.bytes));
    let created = h.call("create_twin_from_mesh", args.clone());
    assert_eq!(created["isError"], false, "{created}");
    let id = created["structuredContent"]["data"]["twin_id"].clone();
    assert_eq!(created["structuredContent"]["data"]["lease_seconds"], 900.0);
    args["patient_name"] = json!("SECRET-SENTINEL");
    let rejected = catalog::tool_result(h.service.execute(
        "create_twin_from_mesh",
        args,
        &Cancellation::default(),
    ));
    assert_eq!(rejected["isError"], true);
    assert!(!rejected.to_string().contains("SECRET-SENTINEL"));
    let closed = h.call("destroy_twin", json!({"twin_id":id}));
    assert_eq!(
        closed["structuredContent"]["data"]["state"]["kind"],
        "published"
    );
    assert_eq!(h.repository.list(None, 10).unwrap().len(), 1);
}
#[test]
fn simulation_metrics_export_and_idempotent_retention_preserve_provenance() {
    let h = Harness::new();
    let id = h.insert();
    let args = json!({"twin_id":id,"cardiac_cycles":1,"compute_3d_fields":false,"sample_interval_seconds":0.3});
    let mut unsupported = args.clone();
    unsupported
        .as_object_mut()
        .unwrap()
        .remove("compute_3d_fields");
    assert_eq!(
        h.call("run_simulation", unsupported)["structuredContent"]["error"]["code"],
        "unsupported"
    );
    let run = h.call("run_simulation", args);
    assert_eq!(run["isError"], false, "{run}");
    let run_id = run["structuredContent"]["data"]["run"]["run_id"].clone();
    let metrics=h.call("query_clinical_metrics",json!({"twin_id":id,"metric_types":["pressure_drop"],"target_locations":["branch:0"],"run_id":run_id}));
    assert_eq!(metrics["isError"], false, "{metrics}");
    let canonical = h
        .service
        .registry
        .read(id, h.service.owner, |t| t.latest_result().unwrap().clone())
        .unwrap();
    let first = canonical.frames[0].time_seconds;
    let last = canonical.frames.last().unwrap().time_seconds;
    let integral: f64 = canonical
        .frames
        .windows(2)
        .map(|p| {
            let drop = |i: usize| {
                p[i].branches[0].inlet_pressure.value - p[i].branches[0].outlet_pressure.value
            };
            (p[1].time_seconds - p[0].time_seconds) * (drop(0) + drop(1)) * 0.5
        })
        .sum();
    let value = metrics["structuredContent"]["data"]["pressure_drop"][0]["mean_pressure_drop_pa"]
        .as_f64()
        .unwrap();
    assert!((value - integral / (last - first)).abs() < 1e-10);
    assert!((last - first - 60.0 / 73.0).abs() < 1e-12);
    for metric in ["ffr", "wss_peak", "wss_average"] {
        assert_eq!(
            h.call(
                "query_clinical_metrics",
                json!({"twin_id":id,"metric_types":[metric]})
            )["isError"],
            true
        );
    }
    let export = h.call(
        "export_visualization_payload",
        json!({"twin_id":id,"output_format":"glb","gzip":false}),
    );
    let bytes = STANDARD
        .decode(
            export["structuredContent"]["data"]["payload_base64"]
                .as_str()
                .unwrap(),
        )
        .unwrap();
    assert_eq!(&bytes[..4], b"glTF");
    assert_eq!(
        export["structuredContent"]["data"]["revision_id"],
        run["structuredContent"]["data"]["run"]["revision_id"]
    );
    let closed = h.call("destroy_twin", json!({"twin_id":id}));
    assert_eq!(closed, h.call("destroy_twin", json!({"twin_id":id})));
    let receipt = &closed["structuredContent"]["data"]["state"]["receipt"];
    let case_id = Uuid::parse_str(receipt["case_id"].as_str().unwrap()).unwrap();
    assert_ne!(case_id, id);
    let retained = h.repository.get_json(case_id).unwrap();
    assert!(!String::from_utf8_lossy(&retained).contains(&id.to_string()));
    assert_eq!(json!(retained.len()), receipt["bytes"]);
    assert_eq!(
        std::fs::read_dir(h.directory.path().join("outbox"))
            .unwrap()
            .count(),
        0
    );
}
#[test]
fn material_relative_interventions_are_atomic_and_owner_context_is_private() {
    let h = Harness::new();
    let id = h.insert();
    let original = h
        .service
        .registry
        .read(id, h.service.owner, |t| t.active_revision().id())
        .unwrap();
    let mut invalid_plan: Value = serde_json::from_str(include_str!(
        "../../hemo-service/tests/fixtures/bypass-parameters.json"
    ))
    .unwrap();
    invalid_plan["proximal"]["branch_id"] = json!(999);
    let failed = h.call(
        "apply_intervention",
        json!({"twin_id":id,"intervention_type":"bypass_graft","parameters":invalid_plan}),
    );
    assert_eq!(failed["isError"], true);
    assert_eq!(
        h.service
            .registry
            .read(id, h.service.owner, |t| t.active_revision().id())
            .unwrap(),
        original
    );
    let revised=h.call("apply_intervention",json!({"twin_id":id,"intervention_type":"occlude","parameters":{"centerline_branch_id":0,"restriction":{"kind":"resistance_multiplier","multiplier":4}}}));
    assert_eq!(revised["isError"], false);
    assert_ne!(
        revised["structuredContent"]["data"]["revision_id"],
        json!(original.as_uuid())
    );
    let other = Service::new(
        h.service.registry.clone(),
        OwnerId::default(),
        h.clock.clone(),
        Default::default(),
    )
    .unwrap();
    assert_eq!(
        other
            .execute(
                "destroy_twin",
                json!({"twin_id":id}),
                &Cancellation::default()
            )
            .unwrap_err()
            .code,
        "not_found"
    );
    assert!(
        h.service
            .registry
            .read_with_context(id, other.owner, |_, c| c)
            .is_err()
    );
    h.clock.set_ms(900_000);
    let expired = h.service.status(id).unwrap();
    assert!(matches!(
        expired.session.state,
        hemo_service::records::LifecycleState::Published { .. }
    ));
}
#[test]
fn bypass_contract_revision_simulation_export_and_individual_retention() {
    let h = Harness::new();
    let id = h.insert();
    let original = serde_json::to_value(h.service.status(id).unwrap()).unwrap();
    let parameters: Value = serde_json::from_str(include_str!(
        "../../hemo-service/tests/fixtures/bypass-parameters.json"
    ))
    .unwrap();
    let args = json!({"twin_id":id,"intervention_type":"bypass_graft","parameters":parameters});
    let schema = catalog::tools()
        .into_iter()
        .find(|t| t["name"] == "apply_intervention")
        .unwrap();
    for path in [
        "/parameters",
        "/parameters/proximal",
        "/parameters/effective_wall",
    ] {
        let mut bad = args.clone();
        bad.pointer_mut(path).unwrap()["patient_name"] = json!("SECRET-SENTINEL");
        assert!(!jsonschema::is_valid(&schema["inputSchema"], &bad));
        let error = catalog::tool_result(h.service.execute(
            "apply_intervention",
            bad,
            &Cancellation::default(),
        ));
        assert_eq!(error["isError"], true);
        assert!(!error.to_string().contains("SECRET-SENTINEL"));
    }
    assert_eq!(
        serde_json::to_value(h.service.status(id).unwrap()).unwrap(),
        original
    );
    let revised = h.call("apply_intervention", args);
    assert_eq!(revised["isError"], false, "{revised}");
    let revision = &revised["structuredContent"]["data"]["revision_id"];
    assert_ne!(revision, &original["twin"]["revision_id"]);
    let current = serde_json::to_value(h.service.status(id).unwrap()).unwrap();
    assert_eq!(current["twin"]["branches"].as_array().unwrap().len(), 4);
    let expanded = h.call("apply_intervention", json!({"twin_id":id,"intervention_type":"stent","parameters":{"centerline_branch_id":3,"start_s":0.2,"end_s":0.8,"target_radius_mm":0.8,"blend_mm":0}}));
    assert_eq!(expanded["isError"], false, "{expanded}");
    assert_ne!(
        &expanded["structuredContent"]["data"]["revision_id"],
        revision
    );
    let revision = &expanded["structuredContent"]["data"]["revision_id"];
    assert_eq!(
        serde_json::to_value(h.service.status(id).unwrap()).unwrap()["twin"]["branches"]
            .as_array()
            .unwrap()
            .len(),
        4
    );
    let run = h.call("run_simulation", json!({"twin_id":id,"cardiac_cycles":1,"compute_3d_fields":false,"sample_interval_seconds":0.02}));
    assert_eq!(run["isError"], false, "{run}");
    assert_eq!(
        &run["structuredContent"]["data"]["run"]["revision_id"],
        revision
    );
    let export = h.call(
        "export_visualization_payload",
        json!({"twin_id":id,"output_format":"glb","gzip":false}),
    );
    assert_eq!(export["isError"], false, "{export}");
    assert_eq!(
        &export["structuredContent"]["data"]["revision_id"],
        revision
    );
    let bytes = STANDARD
        .decode(
            export["structuredContent"]["data"]["payload_base64"]
                .as_str()
                .unwrap(),
        )
        .unwrap();
    assert_eq!(&bytes[..4], b"glTF");
    let closed = h.call("destroy_twin", json!({"twin_id":id}));
    assert_eq!(closed, h.call("destroy_twin", json!({"twin_id":id})));
    let case_id = Uuid::parse_str(
        closed["structuredContent"]["data"]["state"]["receipt"]["case_id"]
            .as_str()
            .unwrap(),
    )
    .unwrap();
    let bytes = h.repository.get_json(case_id).unwrap();
    let retained: Value = serde_json::from_slice(&bytes).unwrap();
    assert_eq!(retained["vessels"].as_array().unwrap().len(), 4);
    assert_eq!(retained["interventions"].as_array().unwrap().len(), 2);
    assert_eq!(retained["interventions"][0]["kind"], "bypass_graft");
    assert_eq!(
        retained["simulations"][0]["branch_results"]
            .as_array()
            .unwrap()
            .len(),
        4
    );
    for private in [
        id.to_string(),
        revision.as_str().unwrap().to_owned(),
        "control_points_mm".into(),
    ] {
        assert!(!String::from_utf8_lossy(&bytes).contains(&private));
    }
}
struct Client {
    writer: WriteHalf<DuplexStream>,
    reader: BufReader<ReadHalf<DuplexStream>>,
}
impl Client {
    async fn send(&mut self, value: Value) {
        self.writer
            .write_all(format!("{value}\n").as_bytes())
            .await
            .unwrap();
    }
    async fn recv(&mut self) -> Value {
        let mut line = String::new();
        tokio::time::timeout(Duration::from_secs(15), self.reader.read_line(&mut line))
            .await
            .unwrap()
            .unwrap();
        serde_json::from_str(&line).unwrap()
    }
    async fn initialize(&mut self) {
        self.send(initialize(1)).await;
        assert_eq!(self.recv().await["result"]["protocolVersion"], "2025-06-18");
        self.send(json!({"jsonrpc":"2.0","method":"notifications/initialized"}))
            .await;
    }
}
fn start(
    h: &Harness,
    options: stdio::Options,
    capacity: usize,
) -> (Client, tokio::task::JoinHandle<std::io::Result<()>>) {
    let (client, server) = tokio::io::duplex(capacity);
    let (reader, writer) = tokio::io::split(client);
    let (sr, sw) = tokio::io::split(server);
    let service = h.service.clone();
    let task = tokio::spawn(stdio::serve(
        sr,
        sw,
        service,
        options,
        std::future::pending(),
    ));
    (
        Client {
            writer,
            reader: BufReader::new(reader),
        },
        task,
    )
}

fn synthetic_circuit_small() -> Value {
    let mut value: Value = serde_json::from_str(include_str!(
        "../../../examples/synthetic-circuit-http-manifest.json"
    ))
    .unwrap();
    value["scenarios"].as_array_mut().unwrap().truncate(1);
    value["candidates"].as_array_mut().unwrap().truncate(1);
    value["plan"]["cycles"] = json!(3);
    value["plan"]["samples_per_cycle"] = json!(4);
    value
}

#[test]
fn synthetic_sensitivity_tool_matches_service_and_checks_its_schema() {
    let h = Harness::new();
    let tool = catalog::tools()
        .into_iter()
        .find(|v| v["name"] == "analyze_synthetic_circuit_sensitivity")
        .unwrap();
    assert_eq!(tool["annotations"]["readOnlyHint"], true);
    let example: Value = serde_json::from_str(include_str!(
        "../../../examples/synthetic-circuit-sensitivity-request.json"
    ))
    .unwrap();
    assert!(jsonschema::is_valid(&tool["inputSchema"], &example));
    let input = json!({"manifest":synthetic_circuit_small(),"selection":{
        "schema_version":1,"metrics":[
            {"id":"shunt","kind":"mean_connection_flow","index":8,"change_tolerance":0.0},
            {"id":"ratio","kind":"mean_connection_flow_ratio","index":5,"denominator_index":1,"minimum_denominator_flow_m3_s":1e-8,"change_tolerance":0.01},
            {"id":"work","kind":"sampled_pressure_volume_work","index":0,"pressure_reference_pa":0.0},
            {"id":"mean-pressure","kind":"sampled_mean_pressure","index":0}
        ]
    }});
    assert!(jsonschema::is_valid(&tool["inputSchema"], &input));
    let request: hemo_research::ServiceSensitivityRequest =
        serde_json::from_value(input.clone()).unwrap();
    let expected = hemo_research::execute_service_sensitivity(&request).unwrap();
    let result = h.call("analyze_synthetic_circuit_sensitivity", input.clone());
    assert_eq!(result["isError"], false);
    assert_eq!(result["structuredContent"]["data"], expected);
    assert!(jsonschema::is_valid(
        &tool["outputSchema"],
        &result["structuredContent"]
    ));
    assert!(h.repository.list(None, 100).unwrap().is_empty());

    let mut invalid = input.clone();
    invalid["selection"]["metrics"][0]["index"] = json!(999);
    assert!(
        h.service
            .execute(
                "analyze_synthetic_circuit_sensitivity",
                invalid,
                &Cancellation::default()
            )
            .is_err()
    );
    let cancelled = Cancellation::default();
    cancelled.cancel();
    assert_eq!(
        h.service
            .execute(
                "analyze_synthetic_circuit_sensitivity",
                input.clone(),
                &cancelled
            )
            .unwrap_err()
            .code,
        "cancelled"
    );
    let small = Service::new(
        h.service.registry.clone(),
        h.service.owner,
        h.clock.clone(),
        ServiceOptions {
            export_bytes: 64,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(
        small
            .execute(
                "analyze_synthetic_circuit_sensitivity",
                input.clone(),
                &Cancellation::default()
            )
            .unwrap_err()
            .code,
        "model_limit"
    );
    let mut unknown = input;
    unknown["patient_name"] = json!("SECRET-SENTINEL");
    assert!(!jsonschema::is_valid(&tool["inputSchema"], &unknown));
    let result = catalog::tool_result(h.service.execute(
        "analyze_synthetic_circuit_sensitivity",
        unknown,
        &Cancellation::default(),
    ));
    assert_eq!(result["isError"], true);
    assert!(!result.to_string().contains("SECRET-SENTINEL"));
}

#[tokio::test]
async fn synthetic_sensitivity_stdio_uses_the_same_service() {
    let h = Harness::new();
    let input = json!({"manifest":synthetic_circuit_small(),"selection":{
        "schema_version":1,"metrics":[{"id":"flow","kind":"mean_connection_flow","index":8,"change_tolerance":0.0}]
    }});
    let expected = h
        .service
        .execute(
            "analyze_synthetic_circuit_sensitivity",
            input.clone(),
            &Cancellation::default(),
        )
        .unwrap();
    let (mut client, task) = start(&h, Default::default(), 1_000_000);
    client.initialize().await;
    client
        .send(request(
            2,
            "tools/call",
            json!({"name":"analyze_synthetic_circuit_sensitivity","arguments":input}),
        ))
        .await;
    let response = client.recv().await;
    assert_eq!(response["id"], 2);
    assert_eq!(response["result"]["isError"], false);
    assert_eq!(response["result"]["structuredContent"]["data"], expected);
    client.writer.shutdown().await.unwrap();
    tokio::time::timeout(Duration::from_secs(5), task)
        .await
        .unwrap()
        .unwrap()
        .unwrap();
}

#[test]
fn synthetic_sensitivity_tool_classifies_a_numerically_passing_pair() {
    let h = Harness::new();
    let mut manifest: Value = serde_json::from_str(include_str!(
        "../../../examples/synthetic-circuit-http-manifest.json"
    ))
    .unwrap();
    manifest["scenarios"].as_array_mut().unwrap().truncate(1);
    manifest["candidates"].as_array_mut().unwrap().truncate(1);
    let input = json!({"manifest":manifest,"selection":{"schema_version":1,"metrics":[{
        "id":"ratio","kind":"mean_connection_flow_ratio","index":5,
        "denominator_index":1,"minimum_denominator_flow_m3_s":1e-8,"change_tolerance":0.01
    }]}});
    let tool = catalog::tools()
        .into_iter()
        .find(|v| v["name"] == "analyze_synthetic_circuit_sensitivity")
        .unwrap();
    let response = h.call("analyze_synthetic_circuit_sensitivity", input);
    assert_eq!(response["isError"], false);
    assert!(jsonschema::is_valid(
        &tool["outputSchema"],
        &response["structuredContent"]
    ));
    let metric =
        &response["structuredContent"]["data"]["sensitivity"]["candidates"][0]["metrics"][0];
    let pair = &metric["scenario_pairs"][0];
    assert_eq!(metric["complete"], true);
    assert_eq!(
        metric["change_summary"]["classification"],
        "below_tolerance"
    );
    assert!((pair["baseline"].as_f64().unwrap() - 1.3999425813540054).abs() < 1e-5);
    assert!((pair["candidate"].as_f64().unwrap() - 1.1099670060488387).abs() < 1e-5);
}

#[test]
fn version_two_action_tools_share_service_and_validate_schemas() {
    let h = Harness::new();
    let mut input: Value = serde_json::from_str(include_str!(
        "../../../examples/synthetic-circuit-actions-sensitivity.json"
    ))
    .unwrap();
    input["manifest"]["scenarios"]
        .as_array_mut()
        .unwrap()
        .truncate(1);
    input["manifest"]["plan"]["cycles"] = json!(3);
    input["manifest"]["plan"]["samples_per_cycle"] = json!(4);
    input["manifest"]["candidates"].as_array_mut().unwrap().push(json!({
        "id":"invalid","action":{"kind":"scale_chamber_elastance","compartment_index":999,"minimum_multiplier":1.0,"maximum_multiplier":1.0}
    }));
    let catalog = catalog::tools();
    let analysis_tool = catalog
        .iter()
        .find(|v| v["name"] == "analyze_synthetic_circuit_actions")
        .unwrap();
    let compare_tool = catalog
        .iter()
        .find(|v| v["name"] == "compare_synthetic_circuit_actions")
        .unwrap();
    let example_manifest: Value = serde_json::from_str(include_str!(
        "../../../examples/synthetic-circuit-actions-manifest.json"
    ))
    .unwrap();
    let example_request: Value = serde_json::from_str(include_str!(
        "../../../examples/synthetic-circuit-actions-sensitivity.json"
    ))
    .unwrap();
    assert!(jsonschema::is_valid(
        &compare_tool["inputSchema"],
        &example_manifest
    ));
    assert!(jsonschema::is_valid(
        &analysis_tool["inputSchema"],
        &example_request
    ));
    assert!(jsonschema::is_valid(&analysis_tool["inputSchema"], &input));
    assert!(jsonschema::is_valid(
        &compare_tool["inputSchema"],
        &input["manifest"]
    ));
    let response = h.call("analyze_synthetic_circuit_actions", input.clone());
    assert_eq!(response["isError"], false);
    assert!(jsonschema::is_valid(
        &analysis_tool["outputSchema"],
        &response["structuredContent"]
    ));
    let comparison = h.call(
        "compare_synthetic_circuit_actions",
        input["manifest"].clone(),
    );
    assert_eq!(comparison["isError"], false);
    assert!(jsonschema::is_valid(
        &compare_tool["outputSchema"],
        &comparison["structuredContent"]
    ));
    assert_eq!(
        comparison["structuredContent"]["data"],
        response["structuredContent"]["data"]["comparison"]
    );
    assert_eq!(
        comparison["structuredContent"]["data"]["report"]["scenarios"][0]["candidates"][2]["outcome"]
            ["status"],
        "failed"
    );
    assert!(response["structuredContent"]["data"]["sensitivity"]["candidates"][2]["metrics"][0]["change_summary"]["classification"].is_null());
    assert!(h.repository.list(None, 100).unwrap().is_empty());
    let cancel = Cancellation::default();
    cancel.cancel();
    assert_eq!(
        h.service
            .execute("analyze_synthetic_circuit_actions", input.clone(), &cancel)
            .unwrap_err()
            .code,
        "cancelled"
    );
    let small = Service::new(
        h.service.registry.clone(),
        h.service.owner,
        h.clock.clone(),
        ServiceOptions {
            export_bytes: 64,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(
        small
            .execute(
                "analyze_synthetic_circuit_actions",
                input.clone(),
                &Cancellation::default()
            )
            .unwrap_err()
            .code,
        "model_limit"
    );
    let mut over_budget = input.clone();
    over_budget["manifest"]["plan"]["integrator"]["maximum_attempts"] = json!(2_400_001);
    assert_eq!(
        h.service
            .execute(
                "analyze_synthetic_circuit_actions",
                over_budget,
                &Cancellation::default()
            )
            .unwrap_err()
            .code,
        "model_limit"
    );
    let mut invalid = input;
    invalid["selection"]["metrics"][0]["index"] = json!(999);
    assert!(
        h.service
            .execute(
                "analyze_synthetic_circuit_actions",
                invalid,
                &Cancellation::default()
            )
            .is_err()
    );
}

#[test]
fn vascular_action_tool_matches_service_and_schema() {
    let h = Harness::new();
    let mut input: Value = serde_json::from_str(include_str!(
        "../../../examples/synthetic-circuit-vascular-actions.json"
    ))
    .unwrap();
    input["manifest"]["scenarios"]
        .as_array_mut()
        .unwrap()
        .truncate(1);
    input["manifest"]["plan"]["cycles"] = json!(3);
    input["manifest"]["plan"]["samples_per_cycle"] = json!(4);
    let tool = catalog::tools()
        .into_iter()
        .find(|v| v["name"] == "analyze_synthetic_circuit_actions")
        .unwrap();
    assert!(jsonschema::is_valid(&tool["inputSchema"], &input));
    let request: hemo_research::ServiceActionSensitivityRequest =
        serde_json::from_value(input.clone()).unwrap();
    let expected = hemo_research::execute_action_service_sensitivity(&request).unwrap();
    let response = h.call("analyze_synthetic_circuit_actions", input);
    assert_eq!(response["isError"], false);
    assert_eq!(response["structuredContent"]["data"], expected);
    assert!(jsonschema::is_valid(
        &tool["outputSchema"],
        &response["structuredContent"]
    ));
}

#[test]
fn vascular_action_tool_reports_scaled_pressure_in_a_passing_case() {
    let h = Harness::new();
    let mut input: Value = serde_json::from_str(include_str!(
        "../../../examples/synthetic-circuit-vascular-actions.json"
    ))
    .unwrap();
    input["manifest"]["scenarios"]
        .as_array_mut()
        .unwrap()
        .truncate(1);
    input["manifest"]["candidates"]
        .as_array_mut()
        .unwrap()
        .remove(0);
    let compartment = input["manifest"]["scenarios"][0]["compartments"][1].clone();
    let compliance = compartment["pressure_law"]["compliance_m3_per_pa"]
        .as_f64()
        .unwrap()
        * 2.;
    let reference = compartment["pressure_law"]["reference_pressure_pa"]
        .as_f64()
        .unwrap();
    let unstressed = compartment["unstressed_volume_m3"].as_f64().unwrap();
    let response = h.call("analyze_synthetic_circuit_actions", input);
    assert_eq!(response["isError"], false);
    let run = &response["structuredContent"]["data"]["comparison"]["report"]["scenarios"][0]["candidates"]
        [0]["outcome"];
    assert_eq!(run["status"], "passed_numerical_checks");
    let volumes = run["data"]["trajectory"]["volumes_m3"].as_array().unwrap();
    let peak = volumes[volumes.len() - 201..]
        .iter()
        .map(|v| reference + (v[1].as_f64().unwrap() - unstressed) / compliance)
        .fold(f64::NEG_INFINITY, f64::max);
    assert!(
        (run["data"]["summary"]["sampled_pressure_range_pa"][1][1]
            .as_f64()
            .unwrap()
            - peak)
            .abs()
            < 1e-8
    );
    assert_eq!(
        response["structuredContent"]["data"]["sensitivity"]["candidates"][0]["metrics"][1]["complete"],
        true
    );
}

#[tokio::test]
async fn version_two_action_sensitivity_runs_through_stdio() {
    let h = Harness::new();
    let mut input: Value = serde_json::from_str(include_str!(
        "../../../examples/synthetic-circuit-actions-sensitivity.json"
    ))
    .unwrap();
    input["manifest"]["scenarios"]
        .as_array_mut()
        .unwrap()
        .truncate(1);
    input["manifest"]["plan"]["cycles"] = json!(3);
    input["manifest"]["plan"]["samples_per_cycle"] = json!(4);
    let expected = h
        .service
        .execute(
            "analyze_synthetic_circuit_actions",
            input.clone(),
            &Cancellation::default(),
        )
        .unwrap();
    let (mut client, task) = start(&h, Default::default(), 1_000_000);
    client.initialize().await;
    client
        .send(request(
            2,
            "tools/call",
            json!({"name":"analyze_synthetic_circuit_actions","arguments":input}),
        ))
        .await;
    let response = client.recv().await;
    assert_eq!(response["id"], 2);
    assert_eq!(response["result"]["isError"], false);
    assert_eq!(response["result"]["structuredContent"]["data"], expected);
    client.writer.shutdown().await.unwrap();
    tokio::time::timeout(Duration::from_secs(5), task)
        .await
        .unwrap()
        .unwrap()
        .unwrap();
}

#[test]
fn version_two_action_tool_reports_work_with_changed_chamber_law() {
    let h = Harness::new();
    let mut input: Value = serde_json::from_str(include_str!(
        "../../../examples/synthetic-circuit-actions-sensitivity.json"
    ))
    .unwrap();
    input["manifest"]["scenarios"]
        .as_array_mut()
        .unwrap()
        .truncate(1);
    input["manifest"]["candidates"]
        .as_array_mut()
        .unwrap()
        .remove(0);
    input["selection"]["metrics"]
        .as_array_mut()
        .unwrap()
        .push(json!({"id":"lv-mean","kind":"sampled_mean_pressure","index":0}));
    let tool = catalog::tools()
        .into_iter()
        .find(|v| v["name"] == "analyze_synthetic_circuit_actions")
        .unwrap();
    assert!(jsonschema::is_valid(&tool["inputSchema"], &input));
    let response = h.call("analyze_synthetic_circuit_actions", input);
    assert_eq!(response["isError"], false);
    assert!(jsonschema::is_valid(
        &tool["outputSchema"],
        &response["structuredContent"]
    ));
    let metric =
        &response["structuredContent"]["data"]["sensitivity"]["candidates"][0]["metrics"][1];
    let pair = &metric["scenario_pairs"][0];
    assert_eq!(metric["complete"], true);
    assert!((pair["baseline"].as_f64().unwrap() - 1.4198100535350693).abs() < 1e-6);
    assert!((pair["candidate"].as_f64().unwrap() - 1.3955488612615357).abs() < 1e-6);
    assert_eq!(pair["change_class"], "below_tolerance");
    let mean = &response["structuredContent"]["data"]["sensitivity"]["candidates"][0]["metrics"][2];
    assert_eq!(mean["complete"], true);
    assert_eq!(mean["unit"], "Pa");
    assert_eq!(mean["scenario_pairs"][0]["sample_count"], 201);
    assert!(
        mean["scenario_pairs"][0]["candidate"]
            .as_f64()
            .unwrap()
            .is_finite()
    );
}

#[test]
fn directional_circuit_tool_matches_service_and_schema() {
    let h = Harness::new();
    let mut args = synthetic_circuit_small();
    args["include_directional_transfers"] = json!(true);
    let tool = catalog::tools()
        .into_iter()
        .find(|v| v["name"] == "compare_synthetic_circuits")
        .unwrap();
    assert!(jsonschema::is_valid(&tool["inputSchema"], &args));
    let manifest: hemo_research::Manifest = serde_json::from_value(args.clone()).unwrap();
    let expected = hemo_research::execute_service(&manifest).unwrap();
    let response = h.call("compare_synthetic_circuits", args);
    assert_eq!(response["isError"], false);
    assert_eq!(response["structuredContent"]["data"], expected);
    assert!(jsonschema::is_valid(
        &tool["outputSchema"],
        &response["structuredContent"]
    ));
    assert!(expected["report"]["scenarios"][0]["baseline"]["data"]["trajectory"]["directional"]["cumulative_reverse_m3"].is_array());
    let mut full: Value = serde_json::from_str(include_str!(
        "../../../examples/synthetic-circuit-http-manifest.json"
    ))
    .unwrap();
    full["include_directional_transfers"] = json!(true);
    assert!(
        h.service
            .execute("compare_synthetic_circuits", full, &Cancellation::default())
            .is_err()
    );
}

#[test]
fn synthetic_circuit_tool_checks_schema_limits_and_failure_isolation() {
    let h = Harness::new();
    let tool = catalog::tools()
        .into_iter()
        .find(|v| v["name"] == "compare_synthetic_circuits")
        .unwrap();
    assert_eq!(tool["annotations"]["readOnlyHint"], true);
    assert_eq!(tool["annotations"]["idempotentHint"], true);
    let mut args = synthetic_circuit_small();
    args["candidates"]
        .as_array_mut()
        .unwrap()
        .push(json!({"id":"invalid","connection_index":999,"restriction":{"kind":"closed"}}));
    let result = h.call("compare_synthetic_circuits", args.clone());
    assert_eq!(result["isError"], false);
    assert_eq!(
        result["structuredContent"]["data"]["report"]["clinical_validation"],
        false
    );
    assert_eq!(
        result["structuredContent"]["data"]["report"]["scenarios"][0]["candidates"][1]["outcome"]["status"],
        "failed"
    );
    assert!(result["structuredContent"]["data"]["report"]["scenarios"][0]["candidates"][1]["difference"].is_null());
    let mut unknown = args.clone();
    unknown["patient_name"] = json!("SECRET-SENTINEL");
    assert!(!jsonschema::is_valid(&tool["inputSchema"], &unknown));
    let response = catalog::tool_result(h.service.execute(
        "compare_synthetic_circuits",
        unknown,
        &Cancellation::default(),
    ));
    assert_eq!(response["isError"], true);
    assert!(!response.to_string().contains("SECRET-SENTINEL"));
    let mut patient = args.clone();
    patient["case_kind"] = json!("patient");
    assert!(
        h.service
            .execute(
                "compare_synthetic_circuits",
                patient,
                &Cancellation::default()
            )
            .is_err()
    );
    let mut version = args.clone();
    version["schema_version"] = json!(2);
    assert!(
        h.service
            .execute(
                "compare_synthetic_circuits",
                version,
                &Cancellation::default()
            )
            .is_err()
    );
    let mut huge = args.clone();
    huge["source_description"] = json!("x".repeat(1_000_001));
    assert_eq!(
        h.service
            .execute("compare_synthetic_circuits", huge, &Cancellation::default())
            .unwrap_err()
            .code,
        "model_limit"
    );
    let mut budget = args.clone();
    budget["plan"]["integrator"]["maximum_attempts"] = json!(2_400_001);
    assert_eq!(
        h.service
            .execute(
                "compare_synthetic_circuits",
                budget,
                &Cancellation::default()
            )
            .unwrap_err()
            .code,
        "model_limit"
    );
    let mut rejected = args.clone();
    rejected["plan"]["limits"]["maximum_periodic_volume_difference"] = json!(0.);
    let data = h
        .service
        .execute(
            "compare_synthetic_circuits",
            rejected,
            &Cancellation::default(),
        )
        .unwrap();
    assert_eq!(
        data["report"]["scenarios"][0]["baseline"]["status"],
        "rejected_numerically"
    );
    assert!(data["report"]["scenarios"][0]["candidates"][0]["difference"].is_null());
    let cancelled = Cancellation::default();
    cancelled.cancel();
    assert_eq!(
        h.service
            .execute("compare_synthetic_circuits", args.clone(), &cancelled)
            .unwrap_err()
            .code,
        "cancelled"
    );
    let small = Service::new(
        h.service.registry.clone(),
        h.service.owner,
        h.clock.clone(),
        ServiceOptions {
            export_bytes: 64,
            ..Default::default()
        },
    )
    .unwrap();
    assert_eq!(
        small
            .execute("compare_synthetic_circuits", args, &Cancellation::default())
            .unwrap_err()
            .code,
        "model_limit"
    );
    assert!(h.repository.list(None, 10).unwrap().is_empty());
    assert!(h.service.registry.close_all().unwrap().is_empty());
}

#[tokio::test]
async fn directional_circuit_stdio_matches_service_and_response_limit() {
    let h = Harness::new();
    let mut input = synthetic_circuit_small();
    input["include_directional_transfers"] = json!(true);
    let manifest: hemo_research::Manifest = serde_json::from_value(input.clone()).unwrap();
    let expected = hemo_research::execute_service(&manifest).unwrap();
    let (mut c, task) = start(&h, Default::default(), 1_000_000);
    c.initialize().await;
    c.send(request(
        2,
        "tools/call",
        json!({"name":"compare_synthetic_circuits","arguments":input.clone()}),
    ))
    .await;
    let response = c.recv().await;
    assert_eq!(response["result"]["structuredContent"]["data"], expected);
    c.writer.shutdown().await.unwrap();
    task.await.unwrap().unwrap();
    let (mut c, task) = start(
        &h,
        stdio::Options {
            maximum_response_bytes: 4096,
            ..Default::default()
        },
        1_000_000,
    );
    c.initialize().await;
    c.send(request(
        2,
        "tools/call",
        json!({"name":"compare_synthetic_circuits","arguments":input}),
    ))
    .await;
    assert_eq!(c.recv().await["error"]["code"], -32603);
    c.writer.shutdown().await.unwrap();
    task.await.unwrap().unwrap();
    assert!(h.repository.list(None, 10).unwrap().is_empty());
}

#[tokio::test]
async fn synthetic_circuit_stdio_schema_and_response_limit_are_enforced() {
    let h = Harness::new();
    let (mut c, task) = start(&h, Default::default(), 1_000_000);
    c.initialize().await;
    c.send(request(
        2,
        "tools/call",
        json!({"name":"compare_synthetic_circuits","arguments":synthetic_circuit_small()}),
    ))
    .await;
    let result = c.recv().await;
    assert_eq!(result["id"], 2);
    assert_eq!(result["result"]["isError"], false);
    let structured = &result["result"]["structuredContent"];
    assert_eq!(structured["policy"]["version"], POLICY_VERSION);
    assert_eq!(
        serde_json::from_str::<Value>(result["result"]["content"][0]["text"].as_str().unwrap())
            .unwrap(),
        *structured
    );
    let tool = catalog::tools()
        .into_iter()
        .find(|v| v["name"] == "compare_synthetic_circuits")
        .unwrap();
    assert!(jsonschema::is_valid(&tool["outputSchema"], structured));
    c.writer.shutdown().await.unwrap();
    task.await.unwrap().unwrap();
    let options = stdio::Options {
        maximum_response_bytes: 4096,
        ..Default::default()
    };
    let (mut c, task) = start(&h, options, 1_000_000);
    c.initialize().await;
    c.send(request(
        2,
        "tools/call",
        json!({"name":"compare_synthetic_circuits","arguments":synthetic_circuit_small()}),
    ))
    .await;
    let result = c.recv().await;
    assert_eq!(result["id"], 2);
    assert_eq!(result["error"]["code"], -32603);
    c.writer.shutdown().await.unwrap();
    task.await.unwrap().unwrap();
    assert!(h.repository.list(None, 10).unwrap().is_empty());
}

#[tokio::test(flavor = "multi_thread", worker_threads = 2)]
async fn synthetic_circuit_cancellation_suppresses_response_and_ping_stays_responsive() {
    let h = Harness::new();
    let (mut c, task) = start(&h, Default::default(), 1_000_000);
    c.initialize().await;
    let mut input = synthetic_circuit_small();
    input["plan"]["cycles"] = json!(500);
    input["plan"]["samples_per_cycle"] = json!(200);
    c.send(request(
        2,
        "tools/call",
        json!({"name":"compare_synthetic_circuits","arguments":input}),
    ))
    .await;
    c.send(json!({"jsonrpc":"2.0","method":"notifications/cancelled","params":{"requestId":2}}))
        .await;
    c.send(request(3, "ping", json!({}))).await;
    assert_eq!(c.recv().await["id"], 3);
    c.writer.shutdown().await.unwrap();
    tokio::time::timeout(Duration::from_secs(60), task)
        .await
        .unwrap()
        .unwrap()
        .unwrap();
    assert!(h.repository.list(None, 10).unwrap().is_empty());
    assert!(h.service.registry.close_all().unwrap().is_empty());
}
#[tokio::test]
async fn stdio_recovers_parse_errors_and_processes_fragmented_frames() {
    let h = Harness::new();
    let (mut c, task) = start(&h, Default::default(), 1_000_000);
    c.writer.write_all(b"{invalid}\n").await.unwrap();
    assert_eq!(c.recv().await["error"]["code"], -32700);
    for byte in format!("{}\n", initialize(1)).bytes() {
        c.writer.write_all(&[byte]).await.unwrap();
    }
    assert!(
        c.recv().await["result"]["instructions"]
            .as_str()
            .unwrap()
            .contains(POLICY_VERSION)
    );
    c.send(json!({"jsonrpc":"2.0","method":"notifications/initialized"}))
        .await;
    c.send(request(
        2,
        "resources/read",
        json!({"uri":"hemo://data-policy"}),
    ))
    .await;
    let policy: Value = serde_json::from_str(
        c.recv().await["result"]["contents"][0]["text"]
            .as_str()
            .unwrap(),
    )
    .unwrap();
    assert_eq!(policy["version"], POLICY_VERSION);
    c.writer.shutdown().await.unwrap();
    task.await.unwrap().unwrap();
}
#[tokio::test(flavor = "multi_thread", worker_threads = 2)]
async fn cancellation_keeps_ping_responsive_and_cannot_commit_or_cancel_a_new_run() {
    let h = Harness::new();
    let id = h.insert();
    let (mut c, task) = start(&h, Default::default(), 1_000_000);
    c.initialize().await;
    c.send(request(2,"tools/call",json!({"name":"run_simulation","arguments":{"twin_id":id,"cardiac_cycles":100,"compute_3d_fields":false,"sample_interval_seconds":0.01}}))).await;
    tokio::time::timeout(Duration::from_secs(5), async {
        loop {
            if h.service
                .registry
                .observe(id, h.service.owner)
                .unwrap()
                .is_some_and(|s| s.in_flight.is_some())
            {
                break;
            }
            tokio::time::sleep(Duration::from_millis(1)).await;
        }
    })
    .await
    .unwrap();
    c.send(json!({"jsonrpc":"2.0","method":"notifications/cancelled","params":{"requestId":2,"reason":"test"}})).await;
    c.send(request(3, "ping", json!({}))).await;
    assert_eq!(c.recv().await["id"], 3);
    tokio::time::timeout(Duration::from_secs(5), async {
        loop {
            if !h
                .service
                .registry
                .read(id, h.service.owner, |t| t.simulation_in_progress())
                .unwrap()
            {
                break;
            }
            tokio::time::sleep(Duration::from_millis(1)).await;
        }
    })
    .await
    .unwrap();
    assert!(
        h.service
            .registry
            .read(id, h.service.owner, |t| t.latest_result().is_none())
            .unwrap()
    );
    let job = h
        .service
        .registry
        .prepare_simulation(id, h.service.owner)
        .unwrap();
    c.send(json!({"jsonrpc":"2.0","method":"notifications/cancelled","params":{"requestId":2}}))
        .await;
    c.send(request(4, "ping", json!({}))).await;
    assert_eq!(c.recv().await["id"], 4);
    assert!(!job.is_cancelled());
    h.service
        .registry
        .commit_simulation(job.execute(common::request()))
        .unwrap();
    c.writer.shutdown().await.unwrap();
    task.await.unwrap().unwrap();
}
#[tokio::test]
async fn oversized_and_unterminated_input_and_nonreading_output_are_bounded() {
    let h = Harness::new();
    let options = stdio::Options {
        maximum_message_bytes: 1024,
        write_timeout: Duration::from_millis(30),
        ..Default::default()
    };
    let (mut c, task) = start(&h, options, 1_000_000);
    c.writer.write_all(&vec![b' '; 1025]).await.unwrap();
    assert!(task.await.unwrap().is_err());
    let (mut c, task) = start(&h, options, 1_000_000);
    c.writer.write_all(b"{").await.unwrap();
    c.writer.shutdown().await.unwrap();
    assert!(task.await.unwrap().is_err());
    let (mut c, task) = start(&h, options, 1024);
    c.send(initialize(1)).await;
    assert!(
        tokio::time::timeout(Duration::from_secs(2), task)
            .await
            .unwrap()
            .unwrap()
            .is_err()
    );
}

#[test]
fn stent_multiplier_and_angioplasty_use_current_material_and_branch_length() {
    let h = Harness::new();
    let id = h.insert();
    let stent = json!({"twin_id":id,"intervention_type":"stent","parameters":{"centerline_branch_id":0,"start_s":0.3,"end_s":0.7,"target_radius_mm":1.8,"blend_mm":0}});
    let applied = h.call("apply_intervention", stent);
    assert_eq!(applied["isError"], false, "{applied}");
    let revision = h
        .service
        .registry
        .read(id, h.service.owner, |t| {
            assert_eq!(
                t.active_revision()
                    .section(0, 0.5)
                    .unwrap()
                    .wall
                    .young_modulus()
                    .value,
                900_000.0
            );
            t.active_revision().id()
        })
        .unwrap();
    let heterogeneous=h.call("apply_intervention",json!({"twin_id":id,"intervention_type":"stent","parameters":{"centerline_branch_id":0,"start_s":0.1,"end_s":0.9,"target_radius_mm":2,"blend_mm":0}}));
    assert_eq!(
        heterogeneous["structuredContent"]["error"]["code"],
        "unsupported"
    );
    assert_eq!(
        h.service
            .registry
            .read(id, h.service.owner, |t| t.active_revision().id())
            .unwrap(),
        revision
    );
    let other = h.insert();
    let balloon=h.call("apply_intervention",json!({"twin_id":other,"intervention_type":"angioplasty","parameters":{"centerline_branch_id":0,"start_s":0.3,"end_s":0.7,"target_radius_mm":1.8,"blend_mm":0,"retained_fraction":0.5}}));
    assert_eq!(balloon["isError"], false, "{balloon}");
    h.service
        .registry
        .read(other, h.service.owner, |t| {
            let section = t.active_revision().section(0, 0.5).unwrap();
            assert!(section.radius.value > 0.0012);
            assert_eq!(section.wall.young_modulus().value, 300_000.0);
        })
        .unwrap();
}

#[test]
fn uploaded_stl_stent_refresh_preserves_connected_centerlines() {
    let h = Harness::new();
    let args = json!({"policy_ack":POLICY_VERSION,"mesh_format":"stl","mesh_base64":STANDARD.encode(include_bytes!("fixtures/stenosed-tube.stl")),"geometry_units":"metres","data_origin":"synthetic_fixture","wall":{"young_modulus_pa":300000,"thickness_mm":0.2,"poisson_ratio":0.5},"inflow":{"kind":"constant_cardiac_output"},"cardiac_output_l_min":0.5,"cardiac_output_origin":"estimated","venous_pressure_mmhg":5,"proximal_resistance_fraction":0.1});
    let created = h.call("create_twin_from_mesh", args);
    assert_eq!(created["isError"], false, "{created}");
    let id = created["structuredContent"]["data"]["twin_id"].clone();
    let result=h.call("apply_intervention",json!({"twin_id":id,"intervention_type":"stent","parameters":{"centerline_branch_id":0,"start_s":0.3,"end_s":0.7,"target_radius_mm":1.8,"blend_mm":0}}));
    assert_eq!(result["isError"], false, "{result}");
    let id = Uuid::parse_str(id.as_str().unwrap()).unwrap();
    h.service
        .registry
        .read(id, h.service.owner, |t| {
            let revised = t.active_revision();
            assert_eq!(revised.generation(), 1);
            assert_eq!(revised.centerlines().branches().len(), 1);
            assert!((revised.centerlines().branch_length_m(0).unwrap() - 0.04).abs() < 1e-8);
            let section = revised.section(0, 0.5).unwrap();
            assert!(
                (section.radius.value - 0.0018 * (std::f64::consts::PI / 16.0).cos()).abs() < 1e-8
            );
            assert_eq!(section.wall.young_modulus().value, 900_000.0);
            assert!(
                revised.history()[0]
                    .centerline_refresh
                    .as_ref()
                    .unwrap()
                    .extraction
                    .recovered_voronoi_edges
                    > 0
            );
        })
        .unwrap();
}

#[tokio::test(flavor = "multi_thread", worker_threads = 2)]
async fn full_compute_pool_leaves_control_available_and_eof_drains_the_reserved_run() {
    let h = Harness::new();
    let id = h.insert();
    let (mut c, task) = start(
        &h,
        stdio::Options {
            compute_parallelism: 1,
            ..Default::default()
        },
        1_000_000,
    );
    c.initialize().await;
    c.send(request(2,"tools/call",json!({"name":"run_simulation","arguments":{"twin_id":id,"cardiac_cycles":100,"compute_3d_fields":false,"sample_interval_seconds":0.01}}))).await;
    tokio::time::timeout(Duration::from_secs(5), async {
        while !h
            .service
            .registry
            .read(id, h.service.owner, |t| t.simulation_in_progress())
            .unwrap()
        {
            tokio::time::sleep(Duration::from_millis(1)).await;
        }
    })
    .await
    .unwrap();
    c.send(request(3,"tools/call",json!({"name":"export_visualization_payload","arguments":{"twin_id":id,"output_format":"glb"}}))).await;
    let busy = c.recv().await;
    assert_eq!(busy["id"], 3);
    assert_eq!(
        busy["result"]["structuredContent"]["error"]["code"],
        "capacity"
    );
    c.send(request(
        4,
        "resources/read",
        json!({"uri":format!("hemo://twins/{id}/status")}),
    ))
    .await;
    let status = c.recv().await;
    assert_eq!(status["id"], 4);
    let content: Value =
        serde_json::from_str(status["result"]["contents"][0]["text"].as_str().unwrap()).unwrap();
    assert_eq!(content["twin"]["simulation_in_progress"], true);
    c.writer.shutdown().await.unwrap();
    tokio::time::timeout(Duration::from_secs(5), task)
        .await
        .unwrap()
        .unwrap()
        .unwrap();
    h.service
        .registry
        .read(id, h.service.owner, |t| {
            assert!(!t.simulation_in_progress());
            assert!(t.latest_result().is_none());
        })
        .unwrap();
}

#[test]
fn checked_in_catalog_matches_discovered_tools() {
    let frozen: Value = serde_json::from_str(include_str!("../../../docs/mcp-tools.json")).unwrap();
    assert_eq!(frozen, json!({"tools":catalog::tools()}));
}

#[test]
fn resection_contract_sealed_status_repeat_cut_export_and_retention() {
    let h = Harness::new();
    let id = h.insert();
    let original = serde_json::to_value(h.service.status(id).unwrap()).unwrap();
    let parameters: Value = serde_json::from_str(include_str!(
        "../../hemo-service/tests/fixtures/resection-parameters.json"
    ))
    .unwrap();
    let args = json!({"twin_id":id,"intervention_type":"resection","parameters":parameters});
    let tool = catalog::tools()
        .into_iter()
        .find(|t| t["name"] == "apply_intervention")
        .unwrap();
    for path in ["/parameters", "/parameters/planes/0"] {
        let mut bad = args.clone();
        bad.pointer_mut(path).unwrap()["patient_name"] = json!("SECRET-SENTINEL");
        assert!(!jsonschema::is_valid(&tool["inputSchema"], &bad));
        let error = catalog::tool_result(h.service.execute(
            "apply_intervention",
            bad,
            &Cancellation::default(),
        ));
        assert_eq!(error["isError"], true);
        assert!(!error.to_string().contains("SECRET-SENTINEL"));
    }
    for planes in [json!([]), json!(vec![parameters["planes"][0].clone(); 65])] {
        let bad =
            json!({"twin_id":id,"intervention_type":"resection","parameters":{"planes":planes}});
        assert!(!jsonschema::is_valid(&tool["inputSchema"], &bad));
        assert!(
            h.service
                .execute("apply_intervention", bad, &Cancellation::default())
                .is_err()
        );
    }
    for plane in [
        json!({"point_mm":[0,0,25.13],"normal":[0,0,0]}),
        json!({"point_mm":[0,0,-1],"normal":[0,0,1]}),
    ] {
        let error = h.call(
            "apply_intervention",
            json!({"twin_id":id,"intervention_type":"resection","parameters":{"planes":[plane]}}),
        );
        assert_eq!(error["isError"], true);
    }
    assert_eq!(
        serde_json::to_value(h.service.status(id).unwrap()).unwrap(),
        original
    );
    let revised = h.call("apply_intervention", args);
    assert_eq!(revised["isError"], false, "{revised}");
    let current = serde_json::to_value(h.service.status(id).unwrap()).unwrap();
    assert_eq!(
        current["twin"]["terminals"][0],
        original["twin"]["terminals"][0]
    );
    assert_eq!(
        current["twin"]["terminals"][1],
        json!({"branch_id":0,"at_end":true,"sealed_by_resection":true,"condition":"closed"})
    );
    let second=h.call("apply_intervention",json!({"twin_id":id,"intervention_type":"resection","parameters":{"planes":[{"point_mm":[0,0,14.87],"normal":[0,0,-1]}]}}));
    assert_eq!(second["isError"], false, "{second}");
    let expanded=h.call("apply_intervention",json!({"twin_id":id,"intervention_type":"stent","parameters":{"centerline_branch_id":0,"start_s":0.2,"end_s":0.8,"target_radius_mm":1.8,"blend_mm":0}}));
    assert_eq!(expanded["isError"], false, "{expanded}");
    assert_ne!(
        expanded["structuredContent"]["data"]["revision_id"],
        second["structuredContent"]["data"]["revision_id"]
    );
    let revision = &expanded["structuredContent"]["data"]["revision_id"];
    let run=h.call("run_simulation",json!({"twin_id":id,"cardiac_cycles":1,"compute_3d_fields":false,"sample_interval_seconds":0.02}));
    assert_eq!(run["isError"], false, "{run}");
    assert_eq!(
        &run["structuredContent"]["data"]["run"]["revision_id"],
        revision
    );
    assert_eq!(
        run["structuredContent"]["data"]["run"]["external_volume_in_m3"],
        0.0
    );
    assert_eq!(
        run["structuredContent"]["data"]["run"]["distal_volume_out_m3"],
        0.0
    );
    let status = serde_json::to_value(h.service.status(id).unwrap()).unwrap();
    let mut invalid_graft: Value = serde_json::from_str(include_str!(
        "../../hemo-service/tests/fixtures/bypass-parameters.json"
    ))
    .unwrap();
    invalid_graft["proximal"]["branch_id"] = json!(999);
    let failed = h.call(
        "apply_intervention",
        json!({"twin_id":id,"intervention_type":"bypass_graft","parameters":invalid_graft}),
    );
    assert_eq!(failed["isError"], true);
    assert_eq!(
        failed["structuredContent"]["error"]["code"],
        "invalid_input"
    );
    assert_eq!(
        serde_json::to_value(h.service.status(id).unwrap()).unwrap(),
        status
    );
    let export = h.call(
        "export_visualization_payload",
        json!({"twin_id":id,"output_format":"glb","gzip":false}),
    );
    assert_eq!(export["isError"], false, "{export}");
    assert_eq!(
        &export["structuredContent"]["data"]["revision_id"],
        revision
    );
    let bytes = STANDARD
        .decode(
            export["structuredContent"]["data"]["payload_base64"]
                .as_str()
                .unwrap(),
        )
        .unwrap();
    assert_eq!(&bytes[..4], b"glTF");
    let closed = h.call("destroy_twin", json!({"twin_id":id}));
    assert_eq!(closed["isError"], false, "{closed}");
    let case_id = Uuid::parse_str(
        closed["structuredContent"]["data"]["state"]["receipt"]["case_id"]
            .as_str()
            .unwrap(),
    )
    .unwrap();
    let case: Value = serde_json::from_slice(&h.repository.get_json(case_id).unwrap()).unwrap();
    assert_eq!(case["interventions"].as_array().unwrap().len(), 3);
    assert!(
        case["interventions"]
            .as_array()
            .unwrap()
            .iter()
            .all(|i| i["kind"] == "resection" || i["kind"] == "stent")
    );
    assert_eq!(case["simulations"].as_array().unwrap().len(), 1);
    for private in [
        id.to_string(),
        revision.as_str().unwrap().to_owned(),
        "planes".into(),
        "point_mm".into(),
        "normal".into(),
    ] {
        assert!(!case.to_string().contains(&private));
    }
    for kind in ["bypass_graft", "resection"] {
        assert!(
            catalog::capabilities()["interventions"]
                .as_array()
                .unwrap()
                .contains(&json!(kind))
        );
    }
}
#[test]
fn closed_circuit_mcp_runs_generated_pulse_and_retains_solver_provenance() {
    let h = Harness::new();
    let circuit: Value = serde_json::from_str(include_str!(
        "../../hemo-service/tests/fixtures/closed-circuit.json"
    ))
    .unwrap();
    let args = json!({"policy_ack":POLICY_VERSION,"mesh_format":"stl","mesh_base64":STANDARD.encode(include_bytes!("fixtures/stenosed-tube.stl")),"geometry_units":"metres","data_origin":"synthetic_fixture","wall":{"young_modulus_pa":300000,"thickness_mm":0.2,"poisson_ratio":0.5},"inflow":{"kind":"closed_circulation","circuit":circuit},"heart_rate_bpm":75,"cardiac_output_l_min":0.5,"cardiac_output_origin":"estimated"});
    let created = h.call("create_twin_from_mesh", args);
    assert_eq!(created["isError"], false, "{created}");
    assert_eq!(
        created["structuredContent"]["data"]["model"]["solver"],
        "coupled0d1d"
    );
    let id = created["structuredContent"]["data"]["twin_id"].clone();
    let run = h.call("run_simulation", json!({"twin_id":id,"cardiac_cycles":1,"compute_3d_fields":false,"sample_interval_seconds":0.01}));
    assert_eq!(run["isError"], false, "{run}");
    assert_eq!(
        run["structuredContent"]["data"]["cycle_period_seconds"],
        0.8
    );
    assert_eq!(
        run["structuredContent"]["data"]["run"]["solver"],
        "coupled0d1d"
    );
    let closed = h.call("destroy_twin", json!({"twin_id":id}));
    assert_eq!(closed["isError"], false, "{closed}");
    let case_id = Uuid::parse_str(
        closed["structuredContent"]["data"]["state"]["receipt"]["case_id"]
            .as_str()
            .unwrap(),
    )
    .unwrap();
    let retained: Value = serde_json::from_slice(&h.repository.get_json(case_id).unwrap()).unwrap();
    assert_eq!(retained["simulations"][0]["solver"], "coupled0d1d");
    assert!(!retained.to_string().contains("maximum_elastance"));
}
