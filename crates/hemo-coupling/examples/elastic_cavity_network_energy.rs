//! Synthetic cavity/network endpoint energy diagnostics; outputs full trajectories.
#[allow(dead_code)]
#[path = "support/elastic_cavity_circulation.rs"]
mod fixture;
use hemo_coupling::elastic_cavity::{
    dynamics::StepOptions,
    network_cavity::{State, WorkBudget},
};
use serde_json::{Value, json};

fn snapshot(state: &State<'_>) -> Value {
    let circulation = state.circulation();
    let pressure = circulation.pressures().unwrap();
    let cells: Vec<_> = circulation.network().segments()[0]
        .vessel()
        .cells()
        .map(|cell| json!({"area":cell.area.value,"flow":cell.flow.value}))
        .collect();
    let ports: Vec<_> = circulation.port_states().unwrap().iter().map(|p| json!({
        "node":p.network_node,"compartment":p.compartment,"vessel_pressure":p.vessel_pressure.value,
        "compartment_pressure":p.compartment_pressure.value,"outward_flow":p.outward_flow.value,"blocked":p.blocked
    })).collect();
    json!({"time":state.time_s(), "network_time":circulation.time_seconds(),
        "cavity_pressure":state.cavity_pressure_pa(), "cavity_volume":state.cavity_volume_m3(),
        "compartment_volumes":circulation.volumes_m3(),
        "compartment_pressures":pressure.iter().map(|p|p.value).collect::<Vec<_>>(),
        "vessel_volume":circulation.network().vessel_volume().value,
        "circulation_volume":circulation.total_volume().value,
        "combined_volume":state.total_volume_m3(), "cells":cells, "ports":ports})
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut runs = Vec::new();
    for (outer_step, count) in [(0.005, 16), (0.0025, 32), (0.00125, 64), (0.000625, 128)] {
        let model = fixture::model();
        let circulation = fixture::circulation_with_cells(0.000125, false, [0.069, 0.531], 128);
        let mut state = model.initialize(circulation, 0.1, || false)?;
        let initial = snapshot(&state);
        let mut records = Vec::new();
        let mut failure = None;
        for index in 0..count {
            let trial = match model.trial(
                &state,
                outer_step,
                [0., 0.5],
                StepOptions {
                    pressure_bracket_tolerance_pa: 1e-9,
                    ..StepOptions::default()
                },
                WorkBudget::default(),
                || false,
            ) {
                Ok(trial) => trial,
                Err(err) => {
                    failure = Some(json!({"step":index + 1, "cause":format!("{:?}",err.cause),
                        "pressure_evaluations":err.completed_pressure_evaluations,
                        "network_steps":err.completed_network_steps, "network_attempts":err.completed_network_attempts,
                        "last_volume_residual":err.last_volume_residual_m3}));
                    break;
                }
            };
            let report = trial.report();
            let cavity = report.cavity;
            let step_report = json!({"dt":cavity.duration_s, "inflow":cavity.inflow_m3_s,
                "resistor_volume":cavity.resistor_volume_m3, "cavity_volume_change":cavity.cavity_volume_change_m3,
                "volume_residual":cavity.volume_residual_m3, "source_volume":report.circulation_source_m3,
                "source_residual":report.circulation_source_residual_m3, "combined_error":report.combined_volume_error_m3,
                "source_pressure":report.source_pressure_pa, "network_balance":report.network.volume_balance_error.value,
                "wall_energy_change":cavity.solid_energy_change_j, "wall_numerical":cavity.backward_euler_dissipation_j,
                "wall_resistor_dissipation":cavity.resistor_dissipation_j, "wall_source_work":cavity.upstream_work_j,
                "wall_energy_residual":cavity.energy_residual_j, "pressure_evaluations":cavity.pressure_evaluations, "network_steps":report.completed_network_steps,
                "network_attempts":report.completed_network_attempts});
            state = trial.commit();
            records.push(json!({"state":snapshot(&state),"report":step_report}));
        }
        runs.push(json!({"outer_step":outer_step,"expected_count":count,"initial":initial,"records":records,"failure":failure}));
    }
    println!(
        "{}",
        json!({"duration":0.08,"inner_step":0.000125,"resistance":5e6,
        "tube_length":0.01,"unstressed_volume":1e-4,"compliances":[3.5e-7,7.5e-7],
        "young":1e6,"poisson":0.3,"runs":runs})
    );
    Ok(())
}
