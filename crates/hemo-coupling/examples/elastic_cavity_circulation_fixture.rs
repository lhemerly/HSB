//! Fixed coupled 0D/1D and elastic-cavity trajectories for independent auditing.
#[allow(dead_code)]
#[path = "support/elastic_cavity_circulation.rs"]
mod fixture;
use hemo_coupling::elastic_cavity::{
    dynamics::StepOptions,
    network_cavity::{State, WorkBudget},
};
use serde_json::{Value, json};

fn snapshot(state: &State<'_>) -> Value {
    let c = state.circulation();
    let p = c.pressures().unwrap();
    let cells: Vec<_> = c.network().segments()[0]
        .vessel()
        .cells()
        .map(|x| json!({"area":x.area.value,"flow":x.flow.value}))
        .collect();
    json!({"time":state.time_s(),"network_time":c.time_seconds(),"cavity_pressure":state.cavity_pressure_pa(),"cavity_volume":state.cavity_volume_m3(),
        "compartment_volumes":c.volumes_m3(),"compartment_pressures":p.iter().map(|p|p.value).collect::<Vec<_>>(),
        "vessel_volume":c.network().vessel_volume().value,"circulation_volume":c.total_volume().value,"combined_volume":state.total_volume_m3(),"cells":cells})
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut runs = Vec::new();
    for substep in [0.0005, 0.00025, 0.000125] {
        let model = fixture::model();
        let circ = fixture::circulation(substep, false, [0.069, 0.531]);
        let mut state = model.initialize(circ, 0.1, || false)?;
        let initial = snapshot(&state);
        let mut records = Vec::new();
        for _ in 0..6 {
            let trial = model
                .trial(
                    &state,
                    0.002,
                    [0., 0.5],
                    StepOptions::default(),
                    WorkBudget::default(),
                    || false,
                )
                .map_err(|e| e.cause)?;
            let r = trial.report();
            let c = r.cavity;
            let brackets=c.bracket_endpoints.ok_or("missing pressure bracket witnesses")?.map(|b|json!({"pressure":b.cavity_pressure_pa,"volume":b.cavity_volume_m3,"source_pressure":b.source_pressure_pa,"residual":b.volume_residual_m3}));
            let ports:Vec<_>=r.endpoint_ports.iter().map(|p|json!({"node":p.network_node,"compartment":p.compartment,"vessel_pressure":p.vessel_pressure.value,
                "compartment_pressure":p.compartment_pressure.value,"outward_flow":p.outward_flow.value,"blocked":p.blocked})).collect();
            let report = json!({"dt":c.duration_s,"inflow":c.inflow_m3_s,"resistor_volume":c.resistor_volume_m3,"cavity_volume_change":c.cavity_volume_change_m3,
                "volume_residual":c.volume_residual_m3,"wall_resistor_residual":c.wall_resistor_residual_m3,"source_volume":r.circulation_source_m3,
                "source_residual":r.circulation_source_residual_m3,"combined_error":r.combined_volume_error_m3,"source_pressure":r.source_pressure_pa,
                "pressure_bracket":r.pressure_bracket_pa,"bracket_endpoints":brackets,"pressure_evaluations":c.pressure_evaluations,
                "network_steps":r.network.steps,"network_attempts":r.network.attempts,"total_network_steps":r.completed_network_steps,"total_network_attempts":r.completed_network_attempts,
                "network_balance":r.network.volume_balance_error.value,"cell_gcl":c.maximum_cell_geometric_residual_m3,"scalar_error":c.maximum_uniform_scalar_error,
                "physical_cell_balance":c.maximum_physical_cell_flux_balance_m3,"ports":ports});
            state = trial.commit();
            records.push(json!({"state":snapshot(&state),"report":report}));
        }
        runs.push(json!({"substep":substep,"initial":initial,"records":records}));
    }
    println!(
        "{}",
        json!({"duration":0.012,"outer_step":0.002,"cavity_resistance":5e6,"port_resistance":1e6,"tube_length":0.01,
        "compartment_unstressed":1e-4,"compartment_compliances":[3.5e-7,7.5e-7],"wall_young":1e6,"wall_poisson":0.3,"runs":runs})
    );
    Ok(())
}
