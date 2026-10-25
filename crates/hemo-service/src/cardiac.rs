//! Explicit closed-circuit inputs. No fitting, patient defaults or transport state.
use hemo_core::uom::si::{time::second, volume::cubic_meter};
use hemo_core::{
    boundary::{Compliance, Resistance},
    *,
};
use hemo_coupling::CirculationOptions;
use hemo_solver_0d::circuit::{ClosedLoop, Compartment, Connection, Elastance, PressureLaw};
use hemo_twin_state::assembly::{CircuitConfiguration, CircuitPort};
use schemars::JsonSchema;
use serde::Deserialize;

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ClosedCirculationInput {
    #[schemars(length(min = 2, max = 128))]
    pub compartments: Vec<CompartmentInput>,
    #[schemars(length(min = 1, max = 1024))]
    pub connections: Vec<ConnectionInput>,
    pub inlet: CircuitPortInput,
    /// Each extracted outlet connects to this compartment through its own
    /// resistor with these values. No Murray scaling or distal reservoir.
    pub outlets: CircuitPortInput,
    #[schemars(extend("exclusiveMinimum" = 0.0))]
    pub maximum_step_seconds: f64,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CompartmentInput {
    #[schemars(extend("exclusiveMinimum" = 0.0))]
    pub initial_volume_ml: f64,
    #[schemars(range(min = 0.0))]
    pub unstressed_volume_ml: f64,
    pub pressure_law: PressureLawInput,
}
#[derive(Deserialize, JsonSchema)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum PressureLawInput {
    Vascular {
        compliance_ml_per_mmhg: f64,
        reference_pressure_mmhg: f64,
    },
    /// All chambers use the explicitly supplied clinical heart-rate period.
    Chamber {
        minimum_elastance_mmhg_per_ml: f64,
        maximum_elastance_mmhg_per_ml: f64,
        active_fraction: f64,
        phase: f64,
    },
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ConnectionInput {
    pub from: usize,
    pub to: usize,
    pub forward_resistance_mmhg_s_per_ml: f64,
    pub reverse_resistance_mmhg_s_per_ml: f64,
}
#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CircuitPortInput {
    pub compartment: usize,
    pub vessel_to_compartment_mmhg_s_per_ml: f64,
    pub compartment_to_vessel_mmhg_s_per_ml: f64,
}
fn resistance(value: f64) -> Result<Resistance> {
    Resistance::from_si(value * PA_PER_MMHG * 1e6)
}
impl CircuitPortInput {
    fn convert(self) -> Result<CircuitPort> {
        Ok(CircuitPort {
            compartment: self.compartment,
            vessel_to_compartment: resistance(self.vessel_to_compartment_mmhg_s_per_ml)?,
            compartment_to_vessel: resistance(self.compartment_to_vessel_mmhg_s_per_ml)?,
        })
    }
}
impl ClosedCirculationInput {
    pub fn convert(self, period: Time) -> Result<(CircuitConfiguration, CircuitPort, CircuitPort)> {
        if !(2..=128).contains(&self.compartments.len())
            || !(1..=1024).contains(&self.connections.len())
        {
            return Err(Error::InvalidInput("invalid closed circulation size"));
        }
        error::positive(self.maximum_step_seconds, "closed circulation maximum step")?;
        let mut volumes = Vec::with_capacity(self.compartments.len());
        let compartments = self
            .compartments
            .into_iter()
            .map(|c| {
                error::positive(c.initial_volume_ml, "initial compartment volume")?;
                volumes.push(Volume::new::<cubic_meter>(c.initial_volume_ml * 1e-6));
                Ok(Compartment {
                    unstressed_volume: Volume::new::<cubic_meter>(c.unstressed_volume_ml * 1e-6),
                    pressure_law: match c.pressure_law {
                        PressureLawInput::Vascular {
                            compliance_ml_per_mmhg,
                            reference_pressure_mmhg,
                        } => PressureLaw::Vascular {
                            compliance: Compliance::from_si(
                                compliance_ml_per_mmhg * 1e-6 / PA_PER_MMHG,
                            )?,
                            reference_pressure: pressure_from_mmhg(reference_pressure_mmhg),
                        },
                        PressureLawInput::Chamber {
                            minimum_elastance_mmhg_per_ml,
                            maximum_elastance_mmhg_per_ml,
                            active_fraction,
                            phase,
                        } => PressureLaw::Chamber {
                            elastance: Elastance {
                                minimum_pa_per_m3: minimum_elastance_mmhg_per_ml
                                    * PA_PER_MMHG
                                    * 1e6,
                                maximum_pa_per_m3: maximum_elastance_mmhg_per_ml
                                    * PA_PER_MMHG
                                    * 1e6,
                                period,
                                active_fraction,
                                phase,
                            },
                        },
                    },
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let connections = self
            .connections
            .into_iter()
            .map(|c| {
                Ok(Connection {
                    from: c.from,
                    to: c.to,
                    forward_resistance: resistance(c.forward_resistance_mmhg_s_per_ml)?,
                    reverse_resistance: resistance(c.reverse_resistance_mmhg_s_per_ml)?,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let inlet = self.inlet.convert()?;
        let outlets = self.outlets.convert()?;
        if inlet.compartment >= compartments.len() || outlets.compartment >= compartments.len() {
            return Err(Error::InvalidInput("circuit terminal compartment index"));
        }
        Ok((
            CircuitConfiguration {
                model: ClosedLoop::new(compartments, connections)?,
                initial_volumes: volumes,
                options: CirculationOptions {
                    maximum_step: Time::new::<second>(self.maximum_step_seconds),
                    ..Default::default()
                },
            },
            inlet,
            outlets,
        ))
    }
}
