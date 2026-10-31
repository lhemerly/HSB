//! Strict bounded import of the version-1 numerical configuration export.
use hemo_core::{
    DynamicViscosity, Error, Length, MassDensity, Pressure, Result, Time, Volume,
    boundary::{Compliance, Resistance, WindkesselRcr},
    uom::si::{
        dynamic_viscosity::pascal_second, length::meter, mass_density::kilogram_per_cubic_meter,
        pressure::pascal, time::second, volume::cubic_meter,
    },
    waveform::Waveform,
};
use hemo_coupling::CirculationOptions;
use hemo_solver_0d::circuit::{
    AsymmetricElastance, ClosedLoop, Compartment, Connection, Elastance, PressureLaw,
};
use hemo_solver_1d::{
    coupling::{CouplingOptions, JunctionModel, VesselEnd},
    network::NetworkOptions,
};
use hemo_twin_state::assembly::{
    AssemblyOptions, BoundaryConditions, BranchPort, CircuitConfiguration, CircuitPort,
    NetworkConfiguration, TerminalCondition,
};
use serde::Deserialize;

const MAX_BYTES: usize = 16_000_000;

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Record {
    version: u32,
    assembly: Assembly,
    boundaries: Vec<Boundary>,
    circuit: Option<Circuit>,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Assembly {
    density_kg_m3: f64,
    viscosity_pa_s: f64,
    reference_pressure_pa: f64,
    maximum_segment_length_m: f64,
    minimum_segment_length_m: f64,
    target_cell_length_m: f64,
    maximum_segments: usize,
    junction_model: Junction,
    network: Network,
}
#[derive(Deserialize)]
#[serde(rename_all = "snake_case")]
enum Junction {
    StaticPressure,
    TotalPressure,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Network {
    cfl: f64,
    maximum_steps: usize,
    maximum_attempts: usize,
    maximum_cells: usize,
    extrapolate_characteristics: bool,
    coupling: Coupling,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Coupling {
    maximum_iterations: usize,
    pressure_tolerance_pa: f64,
    flow_tolerance_m3_s: f64,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Boundary {
    branch_id: u32,
    end: End,
    condition: Condition,
}
#[derive(Deserialize)]
#[serde(rename_all = "snake_case")]
enum End {
    Start,
    End,
}
#[derive(Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
enum Condition {
    Flow {
        times_seconds: Vec<f64>,
        values_si: Vec<f64>,
        periodic: bool,
    },
    Pressure {
        times_seconds: Vec<f64>,
        values_si: Vec<f64>,
        periodic: bool,
    },
    Transmissive,
    Closed,
    Circuit {
        compartment: usize,
        vessel_to_compartment_pa_s_per_m3: f64,
        compartment_to_vessel_pa_s_per_m3: f64,
    },
    Rcr {
        proximal_pa_s_per_m3: f64,
        distal_pa_s_per_m3: f64,
        compliance_m3_per_pa: f64,
        venous_pressure_pa: f64,
        initial_capacitor_pressure_pa: f64,
    },
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Circuit {
    compartments: Vec<CompartmentRecord>,
    connections: Vec<ConnectionRecord>,
    initial_volumes_m3: Vec<f64>,
    options: CircuitOptions,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct CompartmentRecord {
    unstressed_volume_m3: f64,
    pressure_law: Law,
}
#[derive(Deserialize)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
enum Law {
    Vascular {
        compliance_m3_per_pa: f64,
        reference_pressure_pa: f64,
    },
    Chamber {
        minimum_elastance_pa_per_m3: f64,
        maximum_elastance_pa_per_m3: f64,
        period_seconds: f64,
        active_fraction: f64,
        phase: f64,
    },
    AsymmetricChamber {
        minimum_elastance_pa_per_m3: f64,
        maximum_elastance_pa_per_m3: f64,
        period_seconds: f64,
        start_seconds: f64,
        contraction_seconds: f64,
        relaxation_seconds: f64,
    },
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct ConnectionRecord {
    from: usize,
    to: usize,
    forward_resistance_pa_s_per_m3: f64,
    reverse_resistance_pa_s_per_m3: f64,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct CircuitOptions {
    maximum_step_seconds: f64,
    maximum_steps: usize,
    maximum_attempts: usize,
}

/// Parse the exact `configuration` object from a version-1 export. Input bytes,
/// terminal count and total waveform samples are bounded. This checks numerical
/// configuration invariants but cannot validate compatibility with any anatomy;
/// `DigitalTwin::reconfigure` must still assemble and validate the target model.
pub fn parse(bytes: &[u8]) -> Result<NetworkConfiguration> {
    if bytes.len() > MAX_BYTES {
        return Err(Error::ResourceLimit("configuration input bytes"));
    }
    let record: Record = serde_json::from_slice(bytes)
        .map_err(|_| Error::InvalidInput("invalid configuration record"))?;
    if record.version != 1 {
        return Err(Error::Unsupported("configuration record version"));
    }
    if record.boundaries.len() > 4096 {
        return Err(Error::ResourceLimit("configuration terminal count"));
    }
    let a = record.assembly;
    let n = a.network;
    let c = n.coupling;
    for v in [
        a.density_kg_m3,
        a.viscosity_pa_s,
        a.maximum_segment_length_m,
        a.minimum_segment_length_m,
        a.target_cell_length_m,
        c.pressure_tolerance_pa,
        c.flow_tolerance_m3_s,
    ] {
        hemo_core::error::positive(v, "invalid configuration parameter")?;
    }
    if !a.reference_pressure_pa.is_finite()
        || a.minimum_segment_length_m > a.maximum_segment_length_m
        || !(1..=100_000).contains(&a.maximum_segments)
        || !(8..=5_000_000).contains(&n.maximum_cells)
        || !n.cfl.is_finite()
        || n.cfl <= 0.0
        || n.cfl > 0.9
        || n.maximum_steps == 0
        || n.maximum_attempts < n.maximum_steps
        || !(1..=128).contains(&c.maximum_iterations)
    {
        return Err(Error::InvalidInput("invalid configuration solver limits"));
    }
    let assembly = AssemblyOptions {
        density: MassDensity::new::<kilogram_per_cubic_meter>(a.density_kg_m3),
        viscosity: DynamicViscosity::new::<pascal_second>(a.viscosity_pa_s),
        reference_pressure: Pressure::new::<pascal>(a.reference_pressure_pa),
        maximum_segment_length: Length::new::<meter>(a.maximum_segment_length_m),
        minimum_segment_length: Length::new::<meter>(a.minimum_segment_length_m),
        target_cell_length: Length::new::<meter>(a.target_cell_length_m),
        maximum_segments: a.maximum_segments,
        junction_model: match a.junction_model {
            Junction::StaticPressure => JunctionModel::StaticPressure,
            Junction::TotalPressure => JunctionModel::TotalPressure,
        },
        network: NetworkOptions {
            cfl: n.cfl,
            maximum_steps: n.maximum_steps,
            maximum_attempts: n.maximum_attempts,
            maximum_cells: n.maximum_cells,
            extrapolate_characteristics: n.extrapolate_characteristics,
            coupling: CouplingOptions {
                maximum_iterations: c.maximum_iterations,
                pressure_tolerance_pa: c.pressure_tolerance_pa,
                flow_tolerance_m3_s: c.flow_tolerance_m3_s,
            },
        },
    };
    let mut entries = Vec::with_capacity(record.boundaries.len());
    let mut ports = Vec::new();
    let mut sealed = Vec::new();
    let mut samples = 0usize;
    let has_circuit = record.circuit.is_some();
    for b in record.boundaries {
        let port = BranchPort {
            branch_id: b.branch_id,
            end: match b.end {
                End::Start => VesselEnd::Start,
                End::End => VesselEnd::End,
            },
        };
        let flow = matches!(&b.condition, Condition::Flow { .. });
        let condition = match b.condition {
            Condition::Flow {
                times_seconds,
                values_si,
                periodic,
            }
            | Condition::Pressure {
                times_seconds,
                values_si,
                periodic,
            } => {
                samples = samples
                    .checked_add(times_seconds.len())
                    .ok_or(Error::ResourceLimit("configuration waveform samples"))?;
                if samples > 100_000 {
                    return Err(Error::ResourceLimit("configuration waveform samples"));
                }
                let w = Waveform::new(times_seconds, values_si, periodic)?;
                if flow {
                    TerminalCondition::Flow(w)
                } else {
                    TerminalCondition::Pressure(w)
                }
            }
            Condition::Transmissive => TerminalCondition::Transmissive,
            Condition::Closed => TerminalCondition::Closed,
            Condition::Circuit {
                compartment,
                vessel_to_compartment_pa_s_per_m3,
                compartment_to_vessel_pa_s_per_m3,
            } => TerminalCondition::Circuit(CircuitPort {
                compartment,
                vessel_to_compartment: Resistance::from_si(vessel_to_compartment_pa_s_per_m3)?,
                compartment_to_vessel: Resistance::from_si(compartment_to_vessel_pa_s_per_m3)?,
            }),
            Condition::Rcr {
                proximal_pa_s_per_m3,
                distal_pa_s_per_m3,
                compliance_m3_per_pa,
                venous_pressure_pa,
                initial_capacitor_pressure_pa,
            } => TerminalCondition::Rcr {
                parameters: WindkesselRcr {
                    proximal: Resistance::from_si(proximal_pa_s_per_m3)?,
                    distal: Resistance::from_si(distal_pa_s_per_m3)?,
                    compliance: Compliance::from_si(compliance_m3_per_pa)?,
                    venous_pressure: Pressure::new::<pascal>(venous_pressure_pa),
                },
                initial_capacitor_pressure: Pressure::new::<pascal>(initial_capacitor_pressure_pa),
            },
        };
        if has_circuit {
            match condition {
                TerminalCondition::Circuit(p) => ports.push((port, p)),
                TerminalCondition::Closed => sealed.push(port),
                _ => return Err(Error::InvalidInput("mixed circuit boundaries")),
            }
        } else {
            entries.push((port, condition));
        }
    }
    let boundaries = if let Some(c) = record.circuit {
        if !(2..=128).contains(&c.compartments.len())
            || c.connections.len() > 1024
            || c.initial_volumes_m3.len() != c.compartments.len()
        {
            return Err(Error::InvalidInput("invalid circuit size"));
        }
        if c.initial_volumes_m3
            .iter()
            .any(|v| !v.is_finite() || *v <= 0.0)
            || !c.initial_volumes_m3.iter().sum::<f64>().is_finite()
        {
            return Err(Error::InvalidInput("invalid initial circuit volumes"));
        }
        hemo_core::error::positive(c.options.maximum_step_seconds, "invalid circuit step")?;
        if c.options.maximum_steps == 0 || c.options.maximum_attempts < c.options.maximum_steps {
            return Err(Error::InvalidInput("invalid circuit limits"));
        }
        let compartments = c
            .compartments
            .into_iter()
            .map(|p| {
                Ok(Compartment {
                    unstressed_volume: Volume::new::<cubic_meter>(p.unstressed_volume_m3),
                    pressure_law: match p.pressure_law {
                        Law::Vascular {
                            compliance_m3_per_pa,
                            reference_pressure_pa,
                        } => PressureLaw::Vascular {
                            compliance: Compliance::from_si(compliance_m3_per_pa)?,
                            reference_pressure: Pressure::new::<pascal>(reference_pressure_pa),
                        },
                        Law::Chamber {
                            minimum_elastance_pa_per_m3,
                            maximum_elastance_pa_per_m3,
                            period_seconds,
                            active_fraction,
                            phase,
                        } => PressureLaw::Chamber {
                            elastance: Elastance {
                                minimum_pa_per_m3: minimum_elastance_pa_per_m3,
                                maximum_pa_per_m3: maximum_elastance_pa_per_m3,
                                period: Time::new::<second>(period_seconds),
                                active_fraction,
                                phase,
                            },
                        },
                        Law::AsymmetricChamber {
                            minimum_elastance_pa_per_m3,
                            maximum_elastance_pa_per_m3,
                            period_seconds,
                            start_seconds,
                            contraction_seconds,
                            relaxation_seconds,
                        } => PressureLaw::AsymmetricChamber {
                            elastance: AsymmetricElastance {
                                minimum_pa_per_m3: minimum_elastance_pa_per_m3,
                                maximum_pa_per_m3: maximum_elastance_pa_per_m3,
                                period: Time::new::<second>(period_seconds),
                                start_seconds,
                                contraction_seconds,
                                relaxation_seconds,
                            },
                        },
                    },
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let connections = c
            .connections
            .into_iter()
            .map(|p| {
                Ok(Connection {
                    from: p.from,
                    to: p.to,
                    forward_resistance: Resistance::from_si(p.forward_resistance_pa_s_per_m3)?,
                    reverse_resistance: Resistance::from_si(p.reverse_resistance_pa_s_per_m3)?,
                })
            })
            .collect::<Result<Vec<_>>>()?;
        let model = ClosedLoop::new_components(compartments, connections)?;
        if ports
            .iter()
            .any(|(_, p)| p.compartment >= model.compartments().len())
        {
            return Err(Error::InvalidInput("invalid circuit port"));
        }
        BoundaryConditions::closed_circulation(
            CircuitConfiguration {
                model,
                initial_volumes: c
                    .initial_volumes_m3
                    .into_iter()
                    .map(Volume::new::<cubic_meter>)
                    .collect(),
                options: CirculationOptions {
                    maximum_step: Time::new::<second>(c.options.maximum_step_seconds),
                    maximum_steps: c.options.maximum_steps,
                    maximum_attempts: c.options.maximum_attempts,
                },
            },
            ports,
        )?
        .with_closed_ports(sealed)?
    } else {
        BoundaryConditions::new(entries)?
    };
    Ok(NetworkConfiguration {
        boundaries,
        assembly,
    })
}
