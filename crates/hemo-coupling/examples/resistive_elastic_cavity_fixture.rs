//! Complete histories for the synthetic resistive elastic cavity audit.
use hemo_coupling::elastic_cavity::dynamics::{Model, ModelConfig, StepOptions};
use serde_json::json;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let model = Model::new(ModelConfig::default())?;
    let mut runs = Vec::new();
    for (dt, count) in [(0.02, 10), (0.01, 20), (0.005, 40)] {
        let mut state = model.initialize(20., || false)?;
        let initial = json!({"time":state.time_s(),"pressure":state.pressure_pa(),"volume":state.volume_m3(),"energy":state.strain_energy_j()});
        let mut history = Vec::new();
        for _ in 0..count {
            let trial = model
                .trial(&state, 100., dt, StepOptions::default(), || false)
                .map_err(|f| f.cause)?;
            let r = *trial.report();
            let s = trial.state();
            history.push(json!({"time":s.time_s(),"pressure":s.pressure_pa(),"volume":s.volume_m3(),"energy":s.strain_energy_j(),
                "inflow":r.inflow_m3_s,"resistor_volume":r.resistor_volume_m3,"volume_change":r.cavity_volume_change_m3,"volume_residual":r.volume_residual_m3,
                "wall_volume":r.wall_swept_volume_m3,"inlet_outward_volume":r.inlet_outward_volume_m3,"wall_resistor_residual":r.wall_resistor_residual_m3,
                "cell_gcl":r.maximum_cell_geometric_residual_m3,"scalar_error":r.maximum_uniform_scalar_error,"physical_cell_balance":r.maximum_physical_cell_flux_balance_m3,
                "pressure_evaluations":r.pressure_evaluations,"source_work":r.upstream_work_j,"resistor_heat":r.resistor_dissipation_j,
                "energy_change":r.solid_energy_change_j,"numerical_dissipation":r.backward_euler_dissipation_j,"energy_residual":r.energy_residual_j}));
            state = trial.commit();
        }
        runs.push(json!({"dt":dt,"initial":initial,"history":history}));
    }
    println!(
        "{}",
        json!({"young":1e6,"poisson":0.3,"resistance":1e5,"upstream_pressure":100.,"duration":0.2,"runs":runs})
    );
    Ok(())
}
