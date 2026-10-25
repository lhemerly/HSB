use crate::{IntegratorOptions, OdeSystem, Trajectory, solve};
use hemo_core::uom::si::{pressure::pascal, time::second, volume_rate::cubic_meter_per_second};
use hemo_core::{
    Error, Pressure, Result, Time, VolumeRate, boundary::WindkesselRcr, waveform::Waveform,
};
use rayon::prelude::*;

pub struct RcrModel {
    parameters: WindkesselRcr,
    inflow: Waveform,
}

impl RcrModel {
    pub fn new(parameters: WindkesselRcr, inflow: Waveform) -> Result<Self> {
        parameters.validate()?;
        Ok(Self { parameters, inflow })
    }
    pub fn parameters(&self) -> WindkesselRcr {
        self.parameters
    }
    pub fn simulate(
        &self,
        initial_capacitor_pressure: Pressure,
        times_seconds: &[f64],
        options: IntegratorOptions,
    ) -> Result<RcrTrajectory> {
        let trajectory = solve(
            self,
            &[initial_capacitor_pressure.get::<pascal>()],
            times_seconds,
            options,
        )?;
        let mut inlet_pressure_pa = Vec::with_capacity(times_seconds.len());
        let mut outlet_flow_m3_s = Vec::with_capacity(times_seconds.len());
        for (&time, state) in times_seconds.iter().zip(&trajectory.states) {
            let capacitor = Pressure::new::<pascal>(state[0]);
            let flow = VolumeRate::new::<cubic_meter_per_second>(
                self.inflow.sample(Time::new::<second>(time))?,
            );
            inlet_pressure_pa.push(self.parameters.inlet_pressure(capacitor, flow).value);
            outlet_flow_m3_s.push(self.parameters.outflow(capacitor).value);
        }
        Ok(RcrTrajectory {
            capacitor: trajectory,
            inlet_pressure_pa,
            outlet_flow_m3_s,
        })
    }
}

impl OdeSystem for RcrModel {
    fn dimension(&self) -> usize {
        1
    }
    fn rhs(&self, time_seconds: f64, state: &[f64], derivative: &mut [f64]) -> Result<()> {
        if state.len() != 1 || derivative.len() != 1 {
            return Err(Error::InvalidInput("RCR state dimension"));
        }
        let inflow = self.inflow.sample(Time::new::<second>(time_seconds))?;
        let outflow =
            (state[0] - self.parameters.venous_pressure.value) / self.parameters.distal.si();
        derivative[0] = (inflow - outflow) / self.parameters.compliance.si();
        Ok(())
    }
}

pub struct RcrTrajectory {
    pub capacitor: Trajectory,
    pub inlet_pressure_pa: Vec<f64>,
    pub outlet_flow_m3_s: Vec<f64>,
}

/// Independent parameter sets run on Rayon's bounded worker pool. Per-case
/// failures are retained in input order and do not discard successful cases.
pub fn simulate_batch(
    cases: &[(RcrModel, Pressure)],
    times_seconds: &[f64],
    options: IntegratorOptions,
) -> Vec<Result<RcrTrajectory>> {
    cases
        .par_iter()
        .map(|(model, initial)| model.simulate(*initial, times_seconds, options))
        .collect()
}
