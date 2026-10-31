//! MCP 2025-06-18 lifecycle and JSON-RPC dispatcher, independent of stdio.
use crate::{
    catalog,
    service::{Cancellation, Service, ToolError},
};
use hemo_dataset::policy;
use serde_json::{Value, json};
use std::{
    collections::{HashMap, HashSet},
    sync::Arc,
};

pub const VERSION: &str = "2025-06-18";
pub const MAX_REQUEST_ID_BYTES: usize = 256;
pub enum Action {
    Reply(Value),
    Call {
        id: Value,
        name: String,
        arguments: Value,
        cancellation: Arc<Cancellation>,
    },
    Resource {
        id: Value,
        uri: String,
    },
    None,
}
#[derive(Clone, Copy, PartialEq)]
enum Phase {
    Fresh,
    Negotiated,
    Ready,
}
pub struct Protocol {
    phase: Phase,
    used: HashSet<String>,
    pub(crate) active: HashMap<String, Arc<Cancellation>>,
    max_requests: usize,
}
pub fn key(id: &Value) -> Option<String> {
    match id {
        // The replay ledger outlives each request. Bound its retained bytes,
        // not only its entry count, and avoid JSON-escape expansion in keys.
        Value::String(s) if s.len() <= MAX_REQUEST_ID_BYTES => Some(format!("s:{s}")),
        Value::Number(n) if n.is_i64() || n.is_u64() => Some(format!("n:{n}")),
        _ => None,
    }
}
pub fn error(id: Value, code: i32, message: &str) -> Value {
    json!({"jsonrpc":"2.0","id":id,"error":{"code":code,"message":message,"data":{"policy_version":policy::POLICY_VERSION,"policy_resource":"hemo://data-policy"}}})
}
pub fn reply(id: Value, mut result: Value) -> Value {
    result["_meta"] = json!({"hemo/policy_version":policy::POLICY_VERSION,"hemo/policy_resource":"hemo://data-policy"});
    json!({"jsonrpc":"2.0","id":id,"result":result})
}
fn only(params: &Value, keys: &[&str]) -> bool {
    params
        .as_object()
        .is_some_and(|o| o.keys().all(|k| k == "_meta" || keys.contains(&k.as_str())))
}
impl Protocol {
    pub fn new(max_requests: usize) -> Self {
        Self {
            phase: Phase::Fresh,
            used: HashSet::new(),
            active: HashMap::new(),
            max_requests,
        }
    }
    pub fn accept(&mut self, mut message: Value) -> Action {
        let Some(object) = message.as_object_mut() else {
            return Action::Reply(error(
                Value::Null,
                -32600,
                "single JSON-RPC object required",
            ));
        };
        let id = object.remove("id");
        let method = object.remove("method");
        let valid = object.remove("jsonrpc") == Some(json!("2.0"));
        let mut params = object.remove("params").unwrap_or(json!({}));
        if !valid || !object.is_empty() || !matches!(method, Some(Value::String(_))) {
            return Action::Reply(error(
                id.filter(|id| key(id).is_some()).unwrap_or(Value::Null),
                -32600,
                "invalid JSON-RPC request",
            ));
        }
        let method = method.unwrap();
        let method = method.as_str().unwrap();
        let Some(id) = id else {
            match method {
                "notifications/initialized"
                    if self.phase == Phase::Negotiated && only(&params, &[]) =>
                {
                    self.phase = Phase::Ready
                }
                "notifications/cancelled" if self.phase == Phase::Ready => {
                    if let Some(key) = params.get("requestId").and_then(key)
                        && let Some(cancel) = self.active.get(&key)
                    {
                        cancel.cancel();
                    }
                }
                _ => {}
            }
            return Action::None; // Notifications never execute tools or receive replies.
        };
        let Some(request_key) = key(&id) else {
            return Action::Reply(error(
                Value::Null,
                -32600,
                "request ID must be an integer or a string of at most 256 bytes",
            ));
        };
        if self.used.contains(&request_key) {
            return Action::Reply(error(
                id,
                -32600,
                "request ID already used on this connection",
            ));
        }
        if self.used.len() >= self.max_requests {
            return Action::Reply(error(
                id,
                -32000,
                "connection request budget exhausted; reconnect after reconciling state",
            ));
        }
        self.used.insert(request_key.clone());
        let invalid = || Action::Reply(error(id.clone(), -32602, "invalid method parameters"));
        if method == "ping" {
            return if only(&params, &[]) {
                Action::Reply(reply(id, json!({})))
            } else {
                invalid()
            };
        }
        if method == "initialize" {
            if self.phase != Phase::Fresh {
                return Action::Reply(error(id, -32600, "connection already initialized"));
            }
            if !params["protocolVersion"].is_string()
                || !params["capabilities"].is_object()
                || !params["clientInfo"]["name"].is_string()
                || !params["clientInfo"]["version"].is_string()
            {
                return invalid();
            }
            self.phase = Phase::Negotiated;
            return Action::Reply(reply(
                id,
                json!({"protocolVersion":VERSION,"capabilities":{"tools":{"listChanged":false},"resources":{"subscribe":false,"listChanged":false}},"serverInfo":{"name":"hemo-mcp","version":env!("CARGO_PKG_VERSION")},"instructions":format!("{}\nBefore create_twin_from_mesh, read hemo://data-policy and supply policy_ack={}. Before a managed repair comparison, read hemo://comparison-policy and supply its separate acknowledgment. Before a sensitivity study, read hemo://study-policy and supply its separate acknowledgment. No trained 3D inference or clinical predictive accuracy is established. Status: hemo://twins/<UUID>/status. Cancellation is cooperative and can race with commit; reconcile status before retrying a mutation. Binary geometry exports appear in structuredContent and its text representation, not in the scientific dataset.",policy::DISCLOSURE,policy::POLICY_VERSION)}),
            ));
        }
        if self.phase != Phase::Ready {
            return Action::Reply(error(
                id,
                -32000,
                "initialize and notifications/initialized required",
            ));
        }
        match method {
            "tools/list" if only(&params, &["cursor"]) && params.get("cursor").is_none() => {
                Action::Reply(reply(id, json!({"tools":catalog::tools()})))
            }
            "resources/list" if only(&params, &["cursor"]) && params.get("cursor").is_none() => {
                Action::Reply(reply(id, json!({"resources":catalog::resources()})))
            }
            "resources/templates/list"
                if only(&params, &["cursor"]) && params.get("cursor").is_none() =>
            {
                Action::Reply(reply(
                    id,
                    json!({"resourceTemplates":[{"uriTemplate":"hemo://twins/{twin_id}/status","name":"Owned twin status and publication receipt","mimeType":"application/json"}]}),
                ))
            }
            "resources/read" => {
                if !only(&params, &["uri"]) {
                    return invalid();
                }
                let Some(uri) = params["uri"].as_str() else {
                    return invalid();
                };
                Action::Resource {
                    id,
                    uri: uri.into(),
                }
            }
            "tools/call" => {
                if !only(&params, &["name", "arguments"]) {
                    return invalid();
                }
                let Some(name) = params["name"].as_str().map(str::to_owned) else {
                    return invalid();
                };
                if !catalog::NAMES.contains(&name.as_str()) {
                    return Action::Reply(error(id, -32602, "unknown tool"));
                }
                let arguments = params
                    .get_mut("arguments")
                    .map(Value::take)
                    .unwrap_or(json!({}));
                if !arguments.is_object() {
                    return invalid();
                }
                let cancellation = Arc::new(Cancellation::default());
                self.active.insert(request_key, cancellation.clone());
                Action::Call {
                    id,
                    name,
                    arguments,
                    cancellation,
                }
            }
            "tools/list" | "resources/list" | "resources/templates/list" => invalid(),
            _ => Action::Reply(error(id, -32601, "method not found")),
        }
    }
    pub fn completed(&mut self, id: &Value) {
        if let Some(key) = key(id) {
            self.active.remove(&key);
        }
    }
    pub fn cancel_all(&self) {
        for cancel in self.active.values() {
            cancel.cancel();
        }
    }
}
pub fn read_resource(service: &Service, uri: &str) -> crate::service::Result<Value> {
    let value = match uri {
        "hemo://data-policy" => json!(policy::current_policy()),
        "hemo://comparison-policy" => {
            json!({"version":policy::COMPARISON_POLICY_VERSION,"disclosure":policy::COMPARISON_DISCLOSURE,"acknowledgment_required":true,"enabled":service.registry.comparisons_enabled()})
        }
        "hemo://study-policy" => {
            json!({"version":policy::STUDY_POLICY_VERSION,"disclosure":policy::STUDY_DISCLOSURE,"acknowledgment_required":true,"enabled":service.registry.studies_enabled()})
        }
        "hemo://dataset/schema" => json!(hemo_dataset::json_schema()),
        "hemo://capabilities" => catalog::capabilities(),
        _ => {
            let id = uri
                .strip_prefix("hemo://twins/")
                .and_then(|s| s.strip_suffix("/status"))
                .and_then(|s| uuid::Uuid::parse_str(s).ok())
                .ok_or(ToolError {
                    code: "not_found",
                    message: "resource not found",
                })?;
            json!(service.status(id)?)
        }
    };
    Ok(
        json!({"contents":[{"uri":uri,"mimeType":if uri=="hemo://dataset/schema" {"application/schema+json"} else {"application/json"},"text":value.to_string()}]}),
    )
}
