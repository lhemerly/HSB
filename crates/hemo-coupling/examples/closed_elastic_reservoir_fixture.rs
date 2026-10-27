//! Complete histories for the closed 0D reservoir and elastic cavity audit.
use hemo_coupling::elastic_cavity::{
    closed_reservoir::{Config, Model},
    dynamics::StepOptions,
};
use serde_json::json;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let config = Config::default();
    let model = Model::new(config)?;
    let mut runs = Vec::new();
    for (dt, count) in [(0.02, 10), (0.01, 20), (0.005, 40)] {
        let mut state = model.initialize(20., 100., || false)?;
        let initial = json!({"time":state.time_s(),"cavity_pressure":state.cavity_pressure_pa(),"cavity_volume":state.cavity_volume_m3(),
            "cavity_energy":state.cavity_strain_energy_j(),"reservoir_pressure":state.reservoir_pressure_pa(),"reservoir_volume":state.reservoir_volume_m3(),"reservoir_energy":state.reservoir_energy_j()});
        let mut history = Vec::new();
        for _ in 0..count {
            let trial = model
                .trial(&state, dt, StepOptions::default(), || false)
                .map_err(|f| f.cause)?;
            let report = *trial.report();
            let cavity = trial.cavity_state();
            let c = report.cavity;
            history.push(json!({"time":cavity.time_s(),"cavity_pressure":cavity.pressure_pa(),"cavity_volume":cavity.volume_m3(),"cavity_energy":cavity.strain_energy_j(),
                "reservoir_pressure":report.reservoir_pressure_pa,"reservoir_volume":report.reservoir_volume_m3,
                "inflow":c.inflow_m3_s,"resistor_volume":c.resistor_volume_m3,"volume_change":c.cavity_volume_change_m3,
                "volume_residual":c.volume_residual_m3,"wall_resistor_residual":c.wall_resistor_residual_m3,"total_volume_error":report.total_volume_error_m3,
                "cell_gcl":c.maximum_cell_geometric_residual_m3,"scalar_error":c.maximum_uniform_scalar_error,"physical_cell_balance":c.maximum_physical_cell_flux_balance_m3,
                "pressure_evaluations":c.pressure_evaluations,"resistor_heat":c.resistor_dissipation_j,"wall_energy_change":c.solid_energy_change_j,
                "wall_numerical":c.backward_euler_dissipation_j,"reservoir_energy_change":report.reservoir_energy_change_j,
                "reservoir_numerical":report.reservoir_backward_euler_dissipation_j,"energy_residual":report.total_energy_residual_j}));
            state = trial.commit();
        }
        runs.push(json!({"dt":dt,"initial":initial,"history":history}));
    }
    println!(
        "{}",
        json!({"young":config.wall.young_modulus_pa,"poisson":config.wall.poisson_ratio,"resistance":config.wall.inlet_resistance_pa_s_m3,
        "reservoir_compliance":config.reservoir_compliance_m3_pa,"reservoir_unstressed_volume":config.reservoir_unstressed_volume_m3,"duration":0.2,"runs":runs})
    );
    Ok(())
}
