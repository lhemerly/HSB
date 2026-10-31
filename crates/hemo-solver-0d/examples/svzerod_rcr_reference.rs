//! Run Heart's RCR model on the waveform supplied by the external benchmark.
//! The caller supplies paired time/flow CSV samples on stdin. This deliberately
//! uses the source case's numerical units as SI labels; see the benchmark note.
use hemo_core::{
    Pressure,
    boundary::{Compliance, Resistance, WindkesselRcr},
    uom::si::pressure::pascal,
    waveform::Waveform,
};
use hemo_solver_0d::{IntegratorOptions, rcr::RcrModel};
use std::io::{self, BufRead};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let intervals: usize = std::env::args()
        .nth(1)
        .ok_or("missing intervals")?
        .parse()?;
    if intervals == 0 || intervals > 10_000 {
        return Err("intervals outside range".into());
    }
    let mut times = Vec::new();
    let mut flow = Vec::new();
    for line in io::stdin().lock().lines() {
        let line = line?;
        let (t, q) = line.split_once(',').ok_or("expected time,flow")?;
        times.push(t.parse::<f64>()?);
        flow.push(q.parse::<f64>()?);
    }
    let initial = *flow.first().ok_or("empty waveform")? * 1000.0;
    let inflow = Waveform::new(times, flow, true)?;
    let parameters = WindkesselRcr {
        proximal: Resistance::from_si(1100.0)?,
        distal: Resistance::from_si(1000.0)?,
        compliance: Compliance::from_si(0.0001)?,
        venous_pressure: Pressure::new::<pascal>(0.0),
    };
    let model = RcrModel::new(parameters, inflow)?;
    let sample_times = (0..=10 * intervals)
        .map(|i| i as f64 / intervals as f64)
        .collect::<Vec<_>>();
    let options = IntegratorOptions {
        relative_tolerance: 1e-11,
        absolute_tolerance: 1e-9,
        initial_step_seconds: 1e-5,
        maximum_step_seconds: 0.0005,
        ..Default::default()
    };
    let result = model.simulate(Pressure::new::<pascal>(initial), &sample_times, options)?;
    println!("time,pressure_in,pressure_out,capacitor_pressure,outflow");
    for (i, t) in sample_times.iter().enumerate() {
        let pc = result.capacitor.states[i][0];
        // Source 'pressure_out' is before the RCR proximal resistor.
        let q = (result.inlet_pressure_pa[i] - pc) / 1100.0;
        println!(
            "{t:.17e},{:.17e},{:.17e},{pc:.17e},{:.17e}",
            result.inlet_pressure_pa[i],
            pc + 1000.0 * q,
            result.outlet_flow_m3_s[i]
        );
    }
    Ok(())
}
