//! Synthetic trajectory with discrete vessel energy decomposition.
#[allow(dead_code)]
#[path = "support/elastic_cavity_circulation.rs"]
mod fixture;
use hemo_coupling::elastic_cavity::{
    dynamics::StepOptions,
    network_cavity::{State, WorkBudget},
};
use serde_json::{Value, json};

fn snapshot(state: &State<'_>) -> Value {
    let circuit = state.circulation();
    let ports: Vec<_> = circuit.port_states().unwrap().iter().map(|p|json!({"node":p.network_node,
        "compartment":p.compartment,"vessel_pressure":p.vessel_pressure.value,"compartment_pressure":p.compartment_pressure.value,
        "outward_flow":p.outward_flow.value})).collect();
    let cells: Vec<_> = circuit.network().segments()[0]
        .vessel()
        .cells()
        .map(|c| json!({"area":c.area.value,"flow":c.flow.value}))
        .collect();
    json!({"cells":cells,"ports":ports,"time":state.time_s(), "network_time":circuit.time_seconds(),
        "cavity_pressure":state.cavity_pressure_pa(), "cavity_volume":state.cavity_volume_m3(),
        "pressures":circuit.pressures().unwrap().iter().map(|p|p.value).collect::<Vec<_>>(),
        "volumes":circuit.volumes_m3(), "total_volume":state.total_volume_m3()})
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let model = fixture::model();
    let mut state = model.initialize(
        fixture::circulation_with_cells(0.000125, false, [0.069, 0.531], 128),
        0.1,
        || false,
    )?;
    let initial = snapshot(&state);
    let mut records = Vec::new();
    for _ in 0..32 {
        let trial = model
            .trial_with_stage_energy(
                &state,
                0.0025,
                [0., 0.5],
                StepOptions::default(),
                WorkBudget::default(),
                || false,
            )
            .map_err(|e| e.cause)?;
        let report = trial.report();
        let stage = report.stage_energy.ok_or("missing stage energy")?;
        let vessel = report
            .network
            .vessel_energy
            .ok_or("missing vessel energy")?;
        let cavity = report.cavity;
        let d = vessel.decomposition;
        let decomposition = json!({"cell_energy_change":d.cell_energy_change_sum_j,
            "chain":d.chain_rule_remainder_j,"flux_boundary":d.flux_and_boundary_work_j,
            "friction":d.friction_and_stage_loss_j,"boundary_correction":d.boundary_correction_work_j,
            "increment_reconstruction":d.increment_reconstruction_work_j,"storage_gap":d.storage_summation_gap_j,
            "reconstruction_error":d.residual_reconstruction_error_j});
        let vessel_energy = json!({"initial_elastic":vessel.initial_elastic_j,"initial_kinetic":vessel.initial_kinetic_j,
            "final_elastic":vessel.final_elastic_j,"final_kinetic":vessel.final_kinetic_j,
            "viscous":vessel.viscous_dissipation_j,"boundary_pressure":vessel.boundary_pressure_work_out_j,
            "boundary_kinetic":vessel.boundary_kinetic_work_out_j,"residual":vessel.unresolved_residual_j});
        let cavity_energy = json!({"change":cavity.solid_energy_change_j,"resistor":cavity.resistor_dissipation_j,
            "numerical":cavity.backward_euler_dissipation_j,"residual":cavity.energy_residual_j});
        let entry = json!({"source_work":stage.source_work_j,"circuit_resistor_loss":stage.circuit_resistor_dissipation_j,
            "port_resistor_loss":stage.port_resistor_dissipation_j,"vessel_pressure_work":stage.vessel_pressure_work_out_j,
            "compartment_port_work":stage.compartment_port_work_in_j,
            "vessel_kinetic_work":stage.vessel_kinetic_work_out_j,"vessel_total_work":stage.vessel_total_work_out_j,"cavity_endpoint_source_work":report.cavity.upstream_work_j,
            "source_volume":report.circulation_source_m3,"source_pressure":report.source_pressure_pa,
            "volume_error":report.combined_volume_error_m3,"network_steps":report.network.steps,
            "network_attempts":report.network.attempts,"total_network_steps":report.completed_network_steps,
            "total_network_attempts":report.completed_network_attempts});
        state = trial.commit();
        records.push(json!({"state":snapshot(&state),"stage":entry,"vessel_energy":vessel_energy,"cavity_energy":cavity_energy,"decomposition":decomposition}));
    }
    println!(
        "{}",
        json!({"duration":0.08,"outer_step":0.0025,"inner_step":0.000125,
        "compartment_unstressed":1e-4,"compliances":[3.5e-7,7.5e-7],"initial":initial,"records":records})
    );
    Ok(())
}
