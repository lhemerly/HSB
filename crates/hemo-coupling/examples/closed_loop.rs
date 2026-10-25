//! Synthetic 0D/1D feedback workflow, with explicit parameters and full samples.
#[path = "../tests/common/mod.rs"]
mod common;
use hemo_core::{Time, boundary::FlowRestriction, uom::si::time::second};
use hemo_coupling::Circulation;
use serde_json::{Value, json};

fn sample(model: &Circulation) -> hemo_core::Result<Value> {
    let vessel = model.network().segments()[0].vessel();
    let cells = vessel
        .cells()
        .map(|s| json!([s.area.value, s.flow.value]))
        .collect::<Vec<_>>();
    let ports=model.port_states()?.into_iter().map(|p|json!({"node":p.network_node,"compartment":p.compartment,"vessel_pressure_pa":p.vessel_pressure.value,"compartment_pressure_pa":p.compartment_pressure.value,"outward_flow_m3_s":p.outward_flow.value,"blocked":p.blocked})).collect::<Vec<_>>();
    Ok(
        json!({"time_seconds":model.time_seconds(),"compartment_volumes_m3":model.volumes_m3(),"compartment_pressures_pa":model.pressures()?.into_iter().map(|p|p.value).collect::<Vec<_>>(),"arterial_cells_area_m2_flow_m3_s":cells,"vessel_volume_m3":model.network().vessel_volume().value,"total_volume_m3":model.total_volume().value,"ports":ports}),
    )
}
fn run(multiplier: f64) -> hemo_core::Result<Value> {
    let mut model = common::heart(0.001, 24);
    model.set_restriction(7, FlowRestriction::ResistanceMultiplier(multiplier))?;
    let initial_total = model.total_volume().value;
    let mut reports = Vec::new();
    let warm = model.advance(Time::new::<second>(15.2))?;
    let mut samples = vec![sample(&model)?];
    let mut steps = warm.network.steps;
    let mut attempts = warm.network.attempts;
    for _ in 0..80 {
        let report = model.advance(Time::new::<second>(0.01))?;
        steps += report.network.steps;
        attempts += report.network.attempts;
        reports.push(json!({"circuit_volume_change_m3":report.circuit_volume_change.value,"network_external_volume_in_m3":report.network.external_volume_in.value,"network_volume_balance_error_m3":report.network.volume_balance_error.value,"total_volume_balance_error_m3":report.total_volume_balance_error.value}));
        samples.push(sample(&model)?);
    }
    let integral = samples
        .windows(2)
        .map(|w| {
            let dt =
                w[1]["time_seconds"].as_f64().unwrap() - w[0]["time_seconds"].as_f64().unwrap();
            -0.5 * dt
                * (w[0]["ports"][0]["outward_flow_m3_s"].as_f64().unwrap()
                    + w[1]["ports"][0]["outward_flow_m3_s"].as_f64().unwrap())
        })
        .sum::<f64>();
    let duration = samples.last().unwrap()["time_seconds"].as_f64().unwrap()
        - samples[0]["time_seconds"].as_f64().unwrap();
    let endpoint_change = model
        .volumes_m3()
        .iter()
        .enumerate()
        .map(|(i, v)| (v - samples[0]["compartment_volumes_m3"][i].as_f64().unwrap()).abs())
        .fold(0.0, f64::max);
    Ok(
        json!({"distributed_resistance_multiplier":multiplier,"initial_total_volume_m3":initial_total,"initial_compartment_volumes_ml":[93,835,3000,90,176,175,550,130],"conditioning_seconds":15.2,"recorded_duration_seconds":duration,"steps":steps,"attempts":attempts,"circuit_step_bound_seconds":model.maximum_circuit_step_seconds(),"sampled_mean_aortic_inflow_m3_s":integral/duration,"cycle_endpoint_max_compartment_change_m3":endpoint_change,"samples":samples,"interval_reports":reports}),
    )
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut refinement = Vec::new();
    for h in [0.0002, 0.0001, 0.00005, 0.000025] {
        let mut model = common::heart(h, 16);
        let report = model.advance(Time::new::<second>(0.2))?;
        refinement.push(json!({"maximum_step_seconds":h,"final_compartment_volumes_m3":model.volumes_m3(),"final_cell_volumes_m3":model.network().segments()[0].vessel().cells().map(|s|s.area.value*0.25/16.0).collect::<Vec<_>>(),"total_volume_balance_error_m3":report.total_volume_balance_error.value}));
    }
    let record = json!({"schema":"hemo-closed-circulation-workflow-v1","data_kind":"synthetic_fixture","external_publication":false,"engine_version":env!("CARGO_PKG_VERSION"),"period_seconds":0.8,"vessel_length_m":0.25,"cells":24,"compartment_order":["LV","remaining_systemic_arteries","systemic_veins","RA","RV","pulmonary_arteries","pulmonary_veins","LA"],"port_resistances_mmhg_s_per_ml":[{"outward":100.0,"inward":0.01},{"outward":0.01,"inward":0.01}],"cases":[run(1.0)?,run(250.0)?],"time_refinement":refinement,"limitations":["Explicit synthetic cardiac parameters, not patient calibration or a clinical treatment prediction.","The last sampled cycle is reported after 19 conditioning cycles; periodic convergence is measured, not assumed.","Finite-leakage resistive valves have no inertance or leaflet dynamics; no validated dicrotic notch claim.","MacCormack/Heun 0D-1D coupling; no neural 3D exchange, API/twin integration or GPU latency claim."]});
    println!("{}", serde_json::to_string_pretty(&record)?);
    Ok(())
}
