//! Wire records shared by serialization and the generated contract.
use hemo_dataset::{Receipt, policy::DataPolicy};
use schemars::JsonSchema;
use serde::Serialize;
use uuid::Uuid;

#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BranchInfo {
    pub branch_id: u32,
    pub length_m: f64,
    pub start_node: usize,
    pub end_node: usize,
}
#[derive(Serialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum TerminalConditionKind {
    Flow,
    Pressure,
    Transmissive,
    Closed,
    Rcr,
    Circuit,
}
#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TerminalInfo {
    pub branch_id: u32,
    /// False is the branch start; true is the end in its supplied orientation.
    pub at_end: bool,
    pub sealed_by_resection: bool,
    /// Configured terminal law; branch flow restrictions are applied separately.
    pub condition: TerminalConditionKind,
}
#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ModelInfo {
    pub solver: &'static str,
    pub area: &'static str,
    pub initial_flow: &'static str,
    pub initial_pressure: &'static str,
    pub outlets: &'static str,
    pub three_dimensional_fields: bool,
}
#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct TwinInfo {
    pub twin_id: Uuid,
    pub revision_id: Uuid,
    pub generation: u64,
    pub simulation_in_progress: bool,
    pub latest_run_id: Option<Uuid>,
    pub branches: Vec<BranchInfo>,
    /// Current terminal addresses and boundary laws; no private ancestry UUIDs.
    pub terminals: Vec<TerminalInfo>,
    pub model: ModelInfo,
}
#[derive(Serialize, JsonSchema)]
pub struct CreatedTwin {
    #[serde(flatten)]
    pub twin: TwinInfo,
    pub policy: DataPolicy,
    pub lease_seconds: f64,
}
#[derive(Serialize, JsonSchema)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum LifecycleState {
    Active,
    Closing {
        reason: String,
        case_id: Option<Uuid>,
        durably_staged: bool,
        in_progress: bool,
        last_failure: Option<String>,
    },
    Published {
        reason: String,
        receipt: Receipt,
        cleanup_pending: bool,
    },
}
#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct SessionInfo {
    pub twin_id: Uuid,
    pub expires_in_seconds: f64,
    pub state: LifecycleState,
    pub checkpoint: Option<CheckpointInfo>,
}
#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CheckpointInfo {
    pub case_id: Uuid,
    pub pending: bool,
    pub last_durable: Option<hemo_dataset::CheckpointReceipt>,
}
#[derive(Serialize, JsonSchema)]
pub struct StatusInfo {
    #[serde(flatten)]
    pub session: SessionInfo,
    pub twin: Option<TwinInfo>,
}
#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RevisionInfo {
    pub twin_id: Uuid,
    pub revision_id: Uuid,
}
#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RunInfo {
    pub twin_id: Uuid,
    pub revision_id: Uuid,
    pub generation: u64,
    pub run_id: Uuid,
    pub run_sequence: u64,
    pub solver: &'static str,
    pub frame_count: usize,
    pub accepted_steps: usize,
    pub attempted_steps: usize,
    pub external_volume_in_m3: f64,
    pub distal_volume_out_m3: f64,
    pub volume_balance_error_m3: f64,
    pub total_circulation_volume_change_m3: Option<f64>,
}
#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BranchFrame {
    pub branch_id: u32,
    pub inlet_pressure_pa: f64,
    pub outlet_pressure_pa: f64,
    pub inlet_flow_m3_s: f64,
    pub outlet_flow_m3_s: f64,
    pub lumen_volume_m3: f64,
}
#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Frame {
    pub time_seconds: f64,
    pub branches: Vec<BranchFrame>,
    pub circuit: Option<CircuitFrame>,
}
#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CircuitFrame {
    pub pressures_pa: Vec<f64>,
    pub volumes_m3: Vec<f64>,
    pub total_circulation_volume_m3: f64,
}
#[derive(Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ResultInfo {
    pub run: RunInfo,
    pub offset: usize,
    pub next_offset: Option<usize>,
    pub frames: Vec<Frame>,
}

use hemo_lifecycle::{SessionState, SessionStatus};
use hemo_twin_state::{DigitalTwin, twin::SimulationResult};
pub fn twin_info(twin: &DigitalTwin) -> TwinInfo {
    use hemo_solver_1d::coupling::VesselEnd;
    use hemo_twin_state::assembly::{BranchPort, TerminalCondition};
    let graph = twin.active_revision().centerlines();
    TwinInfo {
        twin_id: twin.id().as_uuid(),
        revision_id: twin.active_revision().id().as_uuid(),
        generation: twin.generation(),
        simulation_in_progress: twin.simulation_in_progress(),
        latest_run_id: twin.latest_result().map(|r| r.run_id),
        branches: graph
            .branches()
            .iter()
            .map(|b| BranchInfo {
                branch_id: b.id,
                length_m: graph.branch_length_m(b.id).expect("validated graph"),
                start_node: b.nodes[0],
                end_node: *b.nodes.last().expect("validated graph"),
            })
            .collect(),
        terminals: twin
            .active_revision()
            .terminals()
            .map(|t| {
                let port = BranchPort {
                    branch_id: t.branch_id,
                    end: if t.at_end {
                        VesselEnd::End
                    } else {
                        VesselEnd::Start
                    },
                };
                let condition = match &twin.configuration().boundaries.entries()[&port] {
                    TerminalCondition::Flow(_) => TerminalConditionKind::Flow,
                    TerminalCondition::Pressure(_) => TerminalConditionKind::Pressure,
                    TerminalCondition::Transmissive => TerminalConditionKind::Transmissive,
                    TerminalCondition::Closed => TerminalConditionKind::Closed,
                    TerminalCondition::Rcr { .. } => TerminalConditionKind::Rcr,
                    TerminalCondition::Circuit(_) => TerminalConditionKind::Circuit,
                };
                TerminalInfo {
                    branch_id: t.branch_id,
                    at_end: t.at_end,
                    sealed_by_resection: t.sealed,
                    condition,
                }
            })
            .collect(),
        model: ModelInfo {
            solver: twin.network().model_kind().as_str(),
            area: "circular_from_wall_clearance",
            initial_flow: "zero",
            initial_pressure: "cuff_map",
            outlets: if twin.active_revision().terminals().any(|t| t.sealed) {
                "sealed_cuts_and_retained_original_conditions"
            } else {
                match twin.network().model_kind() {
                    hemo_twin_state::assembly::ModelKind::Wave1d => "cuff_co_murray_rcr",
                    hemo_twin_state::assembly::ModelKind::Coupled0d1d => "explicit_closed_circuit",
                }
            },
            three_dimensional_fields: false,
        },
    }
}
pub fn session_info(status: SessionStatus, now: std::time::Duration) -> SessionInfo {
    let state = match status.state {
        SessionState::Active => LifecycleState::Active,
        SessionState::Closing {
            reason,
            case_id,
            staged,
            in_progress,
            last_failure,
        } => LifecycleState::Closing {
            reason: format!("{reason:?}").to_lowercase(),
            case_id,
            durably_staged: staged,
            in_progress,
            last_failure: last_failure.map(|e| format!("{e:?}")),
        },
        SessionState::Published {
            reason,
            receipt,
            cleanup_pending,
        } => LifecycleState::Published {
            reason: format!("{reason:?}").to_lowercase(),
            receipt,
            cleanup_pending,
        },
    };
    SessionInfo {
        twin_id: status.session_id,
        expires_in_seconds: status.expires_at.saturating_sub(now).as_secs_f64(),
        state,
        checkpoint: status.checkpoint.map(|c| CheckpointInfo {
            case_id: c.case_id,
            pending: c.pending,
            last_durable: c.last_durable,
        }),
    }
}
pub fn run_info(result: &SimulationResult) -> RunInfo {
    RunInfo {
        twin_id: result.twin_id.as_uuid(),
        revision_id: result.anatomy_revision.as_uuid(),
        generation: result.generation,
        run_id: result.run_id,
        run_sequence: result.run_sequence,
        solver: result.model_kind.as_str(),
        frame_count: result.frames.len(),
        accepted_steps: result.accepted_steps,
        attempted_steps: result.attempted_steps,
        external_volume_in_m3: result.external_volume_in_m3,
        distal_volume_out_m3: result.distal_volume_out_m3,
        volume_balance_error_m3: result.summed_volume_balance_error_m3,
        total_circulation_volume_change_m3: result.total_circulation_volume_change_m3,
    }
}
pub fn frame_info(frame: &hemo_twin_state::assembly::NetworkFrame) -> Frame {
    Frame {
        time_seconds: frame.time_seconds,
        circuit: frame.circuit.as_ref().map(|c| CircuitFrame {
            pressures_pa: c.pressures.iter().map(|p| p.value).collect(),
            volumes_m3: c.volumes.iter().map(|v| v.value).collect(),
            total_circulation_volume_m3: c.total_circulation_volume.value,
        }),
        branches: frame
            .branches
            .iter()
            .map(|b| BranchFrame {
                branch_id: b.branch_id,
                inlet_pressure_pa: b.inlet_pressure.value,
                outlet_pressure_pa: b.outlet_pressure.value,
                inlet_flow_m3_s: b.inlet_flow.value,
                outlet_flow_m3_s: b.outlet_flow.value,
                lumen_volume_m3: b.lumen_volume.value,
            })
            .collect(),
    }
}
