//! Export resolved numerical assumptions; these records can contain sensitive data.
use hemo_core::{Error, Result};
use hemo_solver_0d::circuit::PressureLaw;
use hemo_solver_1d::coupling::{JunctionModel, VesselEnd};
use hemo_twin_state::assembly::{NetworkConfiguration, TerminalCondition};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::{Value, json};

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ConfigurationInput {
    pub configuration: Value,
    /// When provided, require the target's version-1 anatomy digest to match.
    pub expected_anatomy_sha256: Option<String>,
}

#[derive(Serialize, JsonSchema)]
pub struct ConfigurationApplied {
    pub generation: u64,
}

/// The optional digest is an exact-representation check, not authentication.
pub fn check_anatomy(
    revision: &hemo_intervene::revision::AnatomyRevision,
    expected: Option<&str>,
) -> Result<()> {
    if let Some(expected) = expected {
        if expected.len() != 64
            || !expected
                .bytes()
                .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
        {
            return Err(Error::InvalidInput("invalid anatomy fingerprint"));
        }
        if revision.model_fingerprint_v1() != expected {
            return Err(Error::InvalidInput(
                "configuration anatomy fingerprint mismatch",
            ));
        }
    }
    Ok(())
}

mod import;
pub use import::parse;

/// Imported configurations may not raise the source model's work limits or
/// switch circulation mode. Check this under the target twin's lock.
pub fn check_limits(source: &NetworkConfiguration, target: &NetworkConfiguration) -> Result<()> {
    let a = source.assembly;
    let b = target.assembly;
    if b.maximum_segments > a.maximum_segments
        || b.network.maximum_cells > a.network.maximum_cells
        || b.network.maximum_steps > a.network.maximum_steps
        || b.network.maximum_attempts > a.network.maximum_attempts
        || b.network.coupling.maximum_iterations > a.network.coupling.maximum_iterations
    {
        return Err(Error::ResourceLimit(
            "configuration exceeds source work limits",
        ));
    }
    match (source.boundaries.circuit(), target.boundaries.circuit()) {
        (None, None) => Ok(()),
        (Some(a), Some(b))
            if b.options.maximum_steps <= a.options.maximum_steps
                && b.options.maximum_attempts <= a.options.maximum_attempts
                && b.model.compartments().len() <= a.model.compartments().len()
                && b.model.connections().len() <= a.model.connections().len() =>
        {
            Ok(())
        }
        (Some(_), Some(_)) => Err(Error::ResourceLimit(
            "configuration exceeds circuit work limits",
        )),
        _ => Err(Error::InvalidInput(
            "configuration changes circulation mode",
        )),
    }
}

/// Describe the exact baseline configuration applied to both runs in a pair.
/// The result is not a complete replay archive: it excludes geometry, intervention
/// inputs, solver build, and results. The caller must protect and retain it.
pub fn describe(config: &NetworkConfiguration) -> Result<Value> {
    if config.boundaries.entries().len() > 4096 {
        return Err(Error::ResourceLimit("configuration terminal count"));
    }
    let mut samples = 0usize;
    let mut boundaries = Vec::with_capacity(config.boundaries.entries().len());
    for (port, condition) in config.boundaries.entries() {
        let boundary = match condition {
            TerminalCondition::Flow(w) | TerminalCondition::Pressure(w) => {
                samples = samples
                    .checked_add(w.times_seconds().len())
                    .ok_or(Error::ResourceLimit("configuration waveform samples"))?;
                if samples > 100_000 {
                    return Err(Error::ResourceLimit("configuration waveform samples"));
                }
                json!({"kind":if matches!(condition, TerminalCondition::Flow(_)) {"flow"} else {"pressure"}, "times_seconds":w.times_seconds(), "values_si":w.values_si(), "periodic":w.is_periodic()})
            }
            TerminalCondition::Transmissive => json!({"kind":"transmissive"}),
            TerminalCondition::Closed => json!({"kind":"closed"}),
            TerminalCondition::Circuit(p) => {
                json!({"kind":"circuit", "compartment":p.compartment, "vessel_to_compartment_pa_s_per_m3":p.vessel_to_compartment.si(), "compartment_to_vessel_pa_s_per_m3":p.compartment_to_vessel.si()})
            }
            TerminalCondition::Rcr {
                parameters,
                initial_capacitor_pressure,
            } => {
                json!({"kind":"rcr", "proximal_pa_s_per_m3":parameters.proximal.si(), "distal_pa_s_per_m3":parameters.distal.si(), "compliance_m3_per_pa":parameters.compliance.si(), "venous_pressure_pa":parameters.venous_pressure.value, "initial_capacitor_pressure_pa":initial_capacitor_pressure.value})
            }
        };
        boundaries.push(json!({"branch_id":port.branch_id,"end":match port.end {VesselEnd::Start=>"start",VesselEnd::End=>"end"},"condition":boundary}));
    }
    let a = config.assembly;
    let n = a.network;
    let mut result = json!({"version":1,"assembly":{"density_kg_m3":a.density.value,"viscosity_pa_s":a.viscosity.value,"reference_pressure_pa":a.reference_pressure.value,"maximum_segment_length_m":a.maximum_segment_length.value,"minimum_segment_length_m":a.minimum_segment_length.value,"target_cell_length_m":a.target_cell_length.value,"maximum_segments":a.maximum_segments,"junction_model":match a.junction_model {JunctionModel::StaticPressure=>"static_pressure",JunctionModel::TotalPressure=>"total_pressure"},"network":{"cfl":n.cfl,"maximum_steps":n.maximum_steps,"maximum_attempts":n.maximum_attempts,"maximum_cells":n.maximum_cells,"extrapolate_characteristics":n.extrapolate_characteristics,"coupling":{"maximum_iterations":n.coupling.maximum_iterations,"pressure_tolerance_pa":n.coupling.pressure_tolerance_pa,"flow_tolerance_m3_s":n.coupling.flow_tolerance_m3_s}}},"boundaries":boundaries});
    if let Some(c) = config.boundaries.circuit() {
        if c.initial_volumes.len() != c.model.compartments().len() {
            return Err(Error::InvalidInput("configuration circuit volume count"));
        }
        let compartments: Vec<_> = c.model.compartments().iter().map(|comp| {
            let law = match comp.pressure_law {
                PressureLaw::Vascular { compliance, reference_pressure } => json!({"kind":"vascular","compliance_m3_per_pa":compliance.si(),"reference_pressure_pa":reference_pressure.value}),
                PressureLaw::Chamber { elastance } => json!({"kind":"chamber","minimum_elastance_pa_per_m3":elastance.minimum_pa_per_m3,"maximum_elastance_pa_per_m3":elastance.maximum_pa_per_m3,"period_seconds":elastance.period.value,"active_fraction":elastance.active_fraction,"phase":elastance.phase}),
                PressureLaw::AsymmetricChamber { elastance } => json!({"kind":"asymmetric_chamber","minimum_elastance_pa_per_m3":elastance.minimum_pa_per_m3,"maximum_elastance_pa_per_m3":elastance.maximum_pa_per_m3,"period_seconds":elastance.period.value,"start_seconds":elastance.start_seconds,"contraction_seconds":elastance.contraction_seconds,"relaxation_seconds":elastance.relaxation_seconds}),
            };
            json!({"unstressed_volume_m3":comp.unstressed_volume.value,"pressure_law":law})
        }).collect();
        let connections: Vec<_> = c.model.connections().iter().map(|link| json!({"from":link.from,"to":link.to,"forward_resistance_pa_s_per_m3":link.forward_resistance.si(),"reverse_resistance_pa_s_per_m3":link.reverse_resistance.si()})).collect();
        result["circuit"] = json!({"compartments":compartments,"connections":connections,"initial_volumes_m3":c.initial_volumes.iter().map(|v| v.value).collect::<Vec<_>>(),"options":{"maximum_step_seconds":c.options.maximum_step.value,"maximum_steps":c.options.maximum_steps,"maximum_attempts":c.options.maximum_attempts}});
    }
    fn valid(value: &Value) -> bool {
        match value {
            Value::Null => false,
            Value::Array(v) => v.iter().all(valid),
            Value::Object(v) => v.values().all(valid),
            _ => true,
        }
    }
    if !valid(&result) {
        return Err(Error::Numerical("non-finite configuration assumption"));
    }
    Ok(result)
}
