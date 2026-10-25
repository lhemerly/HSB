//! HTTP-specific response records and shared scientific record re-exports.
pub(crate) use hemo_service::records::*;
use schemars::JsonSchema;
use serde::Serialize;
use uuid::Uuid;
#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub(crate) struct CancelInfo {
    pub cancel_requested: bool,
}
#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub(crate) struct CasePage {
    pub next_after: Option<Uuid>,
    pub cases: Vec<Uuid>,
}
#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub(crate) struct StreamTicket {
    pub websocket_path: String,
    pub protocols: [String; 2],
    pub expires_in_seconds: f64,
    pub single_use: bool,
}
#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub(crate) struct ErrorBody {
    pub error: ErrorDetail,
}
#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub(crate) struct ErrorDetail {
    pub code: &'static str,
    pub message: &'static str,
}
