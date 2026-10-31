//! Bounded transport-independent study assumptions and result pages.
use hemo_core::{
    DynamicViscosity, Error, MassDensity, Pressure, Result,
    boundary::{Compliance, Resistance},
    uom::si::{
        dynamic_viscosity::pascal_second, mass_density::kilogram_per_cubic_meter, pressure::pascal,
    },
    waveform::Waveform,
};
use hemo_dataset::study::PublishedStudyReceipt;
use hemo_intervene::revision::TerminalId;
use hemo_lifecycle::{ManagedStudyOutcome, ManagedStudyStatus};
use hemo_solver_0d::circuit::{ClosedLoop, PressureLaw};
use hemo_twin_state::{
    assembly::{BoundaryConditions, NetworkConfiguration, TerminalCondition},
    comparison::{AssumptionScenario, ComparisonStudyResult, MAX_ASSUMPTION_SCENARIOS},
    uncertainty::{ScenarioProbability, analyze_discrete_study},
};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use uuid::Uuid;

fn one() -> f64 {
    1.0
}

/// Perturbations apply to the source configuration equally in both runs.
#[derive(Debug, Clone, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct ScenarioSpec {
    #[schemars(length(min = 1, max = 48), extend("pattern" = "^[A-Za-z0-9_-]+$"))]
    pub name: String,
    #[serde(default = "one")]
    #[schemars(range(min = 0.1, max = 10.0))]
    pub flow_factor: f64,
    #[serde(default = "one")]
    #[schemars(range(min = 0.1, max = 10.0))]
    pub rcr_resistance_factor: f64,
    #[serde(default = "one")]
    #[schemars(range(min = 0.1, max = 10.0))]
    pub rcr_compliance_factor: f64,
    #[serde(default)]
    #[schemars(range(min = -100000.0, max = 100000.0))]
    pub venous_pressure_offset_pa: f64,
    #[serde(default)]
    #[schemars(range(min = -100000.0, max = 100000.0))]
    pub capacitor_pressure_offset_pa: f64,
    #[serde(default)]
    #[schemars(range(min = -100000.0, max = 100000.0))]
    pub reference_pressure_offset_pa: f64,
    #[serde(default = "one")]
    #[schemars(range(min = 0.1, max = 10.0))]
    pub density_factor: f64,
    #[serde(default = "one")]
    #[schemars(range(min = 0.1, max = 10.0))]
    pub viscosity_factor: f64,
    /// Scale every initial compartment volume in a closed circulation.
    #[serde(default = "one")]
    #[schemars(range(min = 0.1, max = 10.0))]
    pub circuit_initial_volume_factor: f64,
    /// Scale both directional resistances of every internal circuit connection.
    #[serde(default = "one")]
    #[schemars(range(min = 0.1, max = 10.0))]
    pub circuit_resistance_factor: f64,
    /// Scale every vascular compartment compliance.
    #[serde(default = "one")]
    #[schemars(range(min = 0.1, max = 10.0))]
    pub circuit_compliance_factor: f64,
    /// Scale both minimum and maximum elastance of every chamber.
    #[serde(default = "one")]
    #[schemars(range(min = 0.1, max = 10.0))]
    pub circuit_elastance_factor: f64,
}
impl ScenarioSpec {
    pub fn build(self, base: &NetworkConfiguration) -> Result<AssumptionScenario> {
        for factor in [
            self.flow_factor,
            self.rcr_resistance_factor,
            self.rcr_compliance_factor,
            self.density_factor,
            self.viscosity_factor,
            self.circuit_initial_volume_factor,
            self.circuit_resistance_factor,
            self.circuit_compliance_factor,
            self.circuit_elastance_factor,
        ] {
            if !factor.is_finite() || !(0.1..=10.0).contains(&factor) {
                return Err(Error::InvalidInput(
                    "study factors must be between 0.1 and 10",
                ));
            }
        }
        for offset in [
            self.venous_pressure_offset_pa,
            self.capacitor_pressure_offset_pa,
            self.reference_pressure_offset_pa,
        ] {
            if !offset.is_finite() || !(-100_000.0..=100_000.0).contains(&offset) {
                return Err(Error::InvalidInput("study pressure offset out of range"));
            }
        }
        let mut config = base.clone();
        let density = config.assembly.density.value * self.density_factor;
        let viscosity = config.assembly.viscosity.value * self.viscosity_factor;
        let reference =
            config.assembly.reference_pressure.value + self.reference_pressure_offset_pa;
        if !density.is_finite() || !viscosity.is_finite() || !reference.is_finite() {
            return Err(Error::Numerical("study assumption overflow"));
        }
        config.assembly.density = MassDensity::new::<kilogram_per_cubic_meter>(density);
        config.assembly.viscosity = DynamicViscosity::new::<pascal_second>(viscosity);
        config.assembly.reference_pressure = Pressure::new::<pascal>(reference);
        let circuit_change = self.circuit_initial_volume_factor != 1.0
            || self.circuit_resistance_factor != 1.0
            || self.circuit_compliance_factor != 1.0
            || self.circuit_elastance_factor != 1.0;
        if circuit_change {
            let mut circuit = base
                .boundaries
                .circuit()
                .cloned()
                .ok_or(Error::InvalidInput(
                    "study circuit perturbations require a closed circulation",
                ))?;
            if circuit.initial_volumes.len() != circuit.model.compartments().len() {
                return Err(Error::InvalidInput("study circuit initial volume count"));
            }
            for volume in &mut circuit.initial_volumes {
                volume.value *= self.circuit_initial_volume_factor;
                if !volume.value.is_finite() || volume.value <= 0.0 {
                    return Err(Error::Numerical("study circuit volume overflow"));
                }
            }
            if !circuit
                .initial_volumes
                .iter()
                .map(|v| v.value)
                .sum::<f64>()
                .is_finite()
            {
                return Err(Error::Numerical("study circuit volume overflow"));
            }
            let mut compartments = circuit.model.compartments().to_vec();
            let mut vascular_found = false;
            let mut chamber_found = false;
            for compartment in &mut compartments {
                match &mut compartment.pressure_law {
                    PressureLaw::Vascular { compliance, .. } => {
                        vascular_found = true;
                        *compliance =
                            Compliance::from_si(compliance.si() * self.circuit_compliance_factor)?;
                    }
                    PressureLaw::Chamber { elastance } => {
                        chamber_found = true;
                        elastance.minimum_pa_per_m3 *= self.circuit_elastance_factor;
                        elastance.maximum_pa_per_m3 *= self.circuit_elastance_factor;
                        elastance.validate()?;
                    }
                    PressureLaw::AsymmetricChamber { elastance } => {
                        chamber_found = true;
                        elastance.minimum_pa_per_m3 *= self.circuit_elastance_factor;
                        elastance.maximum_pa_per_m3 *= self.circuit_elastance_factor;
                        elastance.validate()?;
                    }
                }
            }
            let mut connections = circuit.model.connections().to_vec();
            for connection in &mut connections {
                connection.forward_resistance = Resistance::from_si(
                    connection.forward_resistance.si() * self.circuit_resistance_factor,
                )?;
                connection.reverse_resistance = Resistance::from_si(
                    connection.reverse_resistance.si() * self.circuit_resistance_factor,
                )?;
            }
            if (self.circuit_resistance_factor != 1.0 && connections.is_empty())
                || (self.circuit_compliance_factor != 1.0 && !vascular_found)
                || (self.circuit_elastance_factor != 1.0 && !chamber_found)
            {
                return Err(Error::InvalidInput(
                    "study circuit perturbation has no target",
                ));
            }
            circuit.model = ClosedLoop::new_components(compartments, connections)?;
            let mut ports = Vec::new();
            let mut closed = Vec::new();
            for (&port, condition) in base.boundaries.entries() {
                match condition {
                    TerminalCondition::Circuit(connection) => ports.push((port, *connection)),
                    TerminalCondition::Closed => closed.push(port),
                    _ => return Err(Error::InvalidInput("invalid closed circulation boundary")),
                }
            }
            config.boundaries = BoundaryConditions::closed_circulation(circuit, ports)?
                .with_closed_ports(closed)?;
        }
        let flow_change = self.flow_factor != 1.0;
        let rcr_change = self.rcr_resistance_factor != 1.0
            || self.rcr_compliance_factor != 1.0
            || self.venous_pressure_offset_pa != 0.0
            || self.capacitor_pressure_offset_pa != 0.0;
        if flow_change || rcr_change {
            let mut flow_found = false;
            let mut rcr_found = false;
            let mut entries = Vec::with_capacity(base.boundaries.entries().len());
            for (&port, original) in base.boundaries.entries() {
                let condition = match original {
                    TerminalCondition::Circuit(_) => {
                        return Err(Error::Unsupported(
                            "study boundary perturbations require prescribed boundaries",
                        ));
                    }
                    TerminalCondition::Flow(waveform) => {
                        flow_found = true;
                        if flow_change {
                            let values = waveform
                                .values_si()
                                .iter()
                                .map(|x| x * self.flow_factor)
                                .collect();
                            TerminalCondition::Flow(Waveform::new(
                                waveform.times_seconds().to_vec(),
                                values,
                                waveform.is_periodic(),
                            )?)
                        } else {
                            original.clone()
                        }
                    }
                    TerminalCondition::Rcr {
                        parameters,
                        initial_capacitor_pressure,
                    } => {
                        rcr_found = true;
                        if rcr_change {
                            let mut parameters = *parameters;
                            parameters.proximal = Resistance::from_si(
                                parameters.proximal.si() * self.rcr_resistance_factor,
                            )?;
                            parameters.distal = Resistance::from_si(
                                parameters.distal.si() * self.rcr_resistance_factor,
                            )?;
                            parameters.compliance = Compliance::from_si(
                                parameters.compliance.si() * self.rcr_compliance_factor,
                            )?;
                            parameters.venous_pressure = Pressure::new::<pascal>(
                                parameters.venous_pressure.value + self.venous_pressure_offset_pa,
                            );
                            let initial = Pressure::new::<pascal>(
                                initial_capacitor_pressure.value
                                    + self.capacitor_pressure_offset_pa,
                            );
                            if !parameters.venous_pressure.value.is_finite()
                                || !initial.value.is_finite()
                            {
                                return Err(Error::Numerical("study pressure overflow"));
                            }
                            TerminalCondition::Rcr {
                                parameters,
                                initial_capacitor_pressure: initial,
                            }
                        } else {
                            original.clone()
                        }
                    }
                    _ => original.clone(),
                };
                entries.push((port, condition));
            }
            if flow_change && !flow_found {
                return Err(Error::InvalidInput(
                    "study flow perturbation has no flow boundary",
                ));
            }
            if rcr_change && !rcr_found {
                return Err(Error::InvalidInput(
                    "study RCR perturbation has no RCR boundary",
                ));
            }
            config.boundaries = BoundaryConditions::new(entries)?;
        }
        Ok(AssumptionScenario {
            name: self.name,
            configuration: config,
        })
    }
}

pub fn build_scenarios(
    specs: Vec<ScenarioSpec>,
    base: &NetworkConfiguration,
) -> Result<Vec<AssumptionScenario>> {
    if specs.is_empty() || specs.len() > MAX_ASSUMPTION_SCENARIOS {
        return Err(Error::InvalidInput("study scenario count"));
    }
    let mut names = std::collections::BTreeSet::new();
    for spec in &specs {
        if spec.name.is_empty()
            || spec.name.len() > 48
            || !spec
                .name
                .bytes()
                .all(|b| b.is_ascii_alphanumeric() || b == b'_' || b == b'-')
            || !names.insert(&spec.name)
        {
            return Err(Error::InvalidInput("study scenario name"));
        }
    }
    specs.into_iter().map(|s| s.build(base)).collect()
}

#[derive(Serialize, JsonSchema)]
#[serde(tag = "state", rename_all = "snake_case")]
pub enum StudyState {
    Idle,
    Running { job_id: Uuid },
    Pending { study_id: Uuid },
    Published { study_id: Uuid },
}
impl From<ManagedStudyStatus> for StudyState {
    fn from(s: ManagedStudyStatus) -> Self {
        match s {
            ManagedStudyStatus::Idle => Self::Idle,
            ManagedStudyStatus::Running { job_id } => Self::Running { job_id },
            ManagedStudyStatus::Pending { study_id } => Self::Pending { study_id },
            ManagedStudyStatus::Published { study_id } => Self::Published { study_id },
        }
    }
}
impl From<ManagedStudyOutcome> for StudyState {
    fn from(outcome: ManagedStudyOutcome) -> Self {
        match outcome {
            ManagedStudyOutcome::Pending { study_id } => Self::Pending { study_id },
            ManagedStudyOutcome::Published { receipt, .. } => Self::Published {
                study_id: receipt.study.study_id,
            },
        }
    }
}

#[derive(Serialize, JsonSchema)]
pub struct StudyScenarioSummary {
    pub name: String,
    pub pair_id: Uuid,
    pub baseline_case_id: Uuid,
    pub candidate_case_id: Uuid,
    pub model: &'static str,
    pub reference_pressure_pa: f64,
    pub density_kg_m3: f64,
    pub viscosity_pa_s: f64,
}

#[derive(Serialize, JsonSchema)]
pub struct TerminalRange {
    #[schemars(with = "Uuid")]
    pub terminal_id: TerminalId,
    pub minimum_pressure_change_pa: f64,
    pub maximum_pressure_change_pa: f64,
    pub minimum_outward_flow_change_m3_s: f64,
    pub maximum_outward_flow_change_m3_s: f64,
}

/// Caller-provided probability for an exact scenario name.
#[derive(Debug, Clone, Deserialize, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct StudyProbability {
    #[schemars(length(min = 1, max = 48))]
    pub name: String,
    #[schemars(range(min = 0.0, max = 1.0))]
    pub probability: f64,
}

#[derive(Serialize, JsonSchema)]
pub struct DiscreteSummary {
    pub mean: f64,
    pub standard_deviation: f64,
    pub quantile_05: f64,
    pub median: f64,
    pub quantile_95: f64,
    pub probability_positive: f64,
}
impl From<hemo_twin_state::uncertainty::DiscreteSummary> for DiscreteSummary {
    fn from(value: hemo_twin_state::uncertainty::DiscreteSummary) -> Self {
        Self {
            mean: value.mean,
            standard_deviation: value.standard_deviation,
            quantile_05: value.quantile_05,
            median: value.median,
            quantile_95: value.quantile_95,
            probability_positive: value.probability_positive,
        }
    }
}

#[derive(Serialize, JsonSchema)]
pub struct TerminalUncertainty {
    #[schemars(with = "Uuid")]
    pub terminal_id: TerminalId,
    pub pressure_change_pa: DiscreteSummary,
    pub outward_flow_change_m3_s: DiscreteSummary,
}

#[derive(Serialize, JsonSchema)]
pub struct StudyUncertaintyPage {
    pub study_id: Uuid,
    pub probabilities: Vec<StudyProbability>,
    pub total_terminals: usize,
    pub offset: usize,
    pub next_offset: Option<usize>,
    pub terminals: Vec<TerminalUncertainty>,
}
impl StudyUncertaintyPage {
    pub fn new(
        study: &ComparisonStudyResult,
        receipt: &PublishedStudyReceipt,
        probabilities: &[StudyProbability],
        offset: usize,
        limit: usize,
    ) -> hemo_twin_state::twin::Result<Self> {
        if !(1..=100).contains(&limit)
            || !(1..=MAX_ASSUMPTION_SCENARIOS).contains(&probabilities.len())
        {
            return Err(Error::InvalidInput("uncertainty page limit").into());
        }
        if receipt.pairs.len() != study.scenarios.len() {
            return Err(Error::Numerical("invalid study receipt").into());
        }
        let weights = probabilities
            .iter()
            .map(|p| ScenarioProbability {
                name: p.name.clone(),
                probability: p.probability,
            })
            .collect::<Vec<_>>();
        let analysis = analyze_discrete_study(study, &weights)?;
        let total = analysis.terminals.len();
        if offset > total {
            return Err(Error::InvalidInput("uncertainty page offset").into());
        }
        let end = offset.saturating_add(limit).min(total);
        Ok(Self {
            study_id: receipt.study.study_id,
            probabilities: analysis
                .probabilities
                .into_iter()
                .map(|p| StudyProbability {
                    name: p.name,
                    probability: p.probability,
                })
                .collect(),
            total_terminals: total,
            offset,
            next_offset: (end < total).then_some(end),
            terminals: analysis.terminals[offset..end]
                .iter()
                .map(|t| TerminalUncertainty {
                    terminal_id: t.terminal,
                    pressure_change_pa: t.pressure_change_pa.into(),
                    outward_flow_change_m3_s: t.outward_flow_change_m3_s.into(),
                })
                .collect(),
        })
    }
}

#[derive(Serialize, JsonSchema)]
pub struct StudyPage {
    pub study_id: Uuid,
    pub source_twin_id: Uuid,
    pub source_revision_id: Uuid,
    pub source_generation: u64,
    pub candidate_revision_id: Uuid,
    pub window_start_seconds: f64,
    pub window_end_seconds: f64,
    pub scenarios: Vec<StudyScenarioSummary>,
    pub total_terminals: usize,
    pub offset: usize,
    pub next_offset: Option<usize>,
    pub terminals: Vec<TerminalRange>,
}
impl StudyPage {
    pub fn new(
        result: &ComparisonStudyResult,
        receipt: &PublishedStudyReceipt,
        offset: usize,
        limit: usize,
    ) -> Option<Self> {
        if result.scenarios.is_empty()
            || result.scenarios.len() > MAX_ASSUMPTION_SCENARIOS
            || receipt.pairs.len() != result.scenarios.len()
            || !(1..=100).contains(&limit)
            || offset > result.terminal_ranges.len()
        {
            return None;
        }
        let first = &result.scenarios[0].comparison;
        let scenarios = result
            .scenarios
            .iter()
            .zip(&receipt.pairs)
            .map(|(s, r)| StudyScenarioSummary {
                name: s.name.clone(),
                pair_id: r.pair.pair_id,
                baseline_case_id: r.baseline.case_id,
                candidate_case_id: r.candidate.case_id,
                model: s.comparison.baseline.model_kind.as_str(),
                reference_pressure_pa: s.comparison.configuration.assembly.reference_pressure.value,
                density_kg_m3: s.comparison.configuration.assembly.density.value,
                viscosity_pa_s: s.comparison.configuration.assembly.viscosity.value,
            })
            .collect();
        let total = result.terminal_ranges.len();
        let end = offset.saturating_add(limit).min(total);
        let terminals = result.terminal_ranges[offset..end]
            .iter()
            .map(|r| TerminalRange {
                terminal_id: r.terminal,
                minimum_pressure_change_pa: r.minimum_pressure_change_pa,
                maximum_pressure_change_pa: r.maximum_pressure_change_pa,
                minimum_outward_flow_change_m3_s: r.minimum_outward_flow_change_m3_s,
                maximum_outward_flow_change_m3_s: r.maximum_outward_flow_change_m3_s,
            })
            .collect();
        Some(Self {
            study_id: receipt.study.study_id,
            source_twin_id: first.source_twin.as_uuid(),
            source_revision_id: first.source_revision.as_uuid(),
            source_generation: first.source_generation,
            candidate_revision_id: first.candidate_revision.id().as_uuid(),
            window_start_seconds: first.window_start_s,
            window_end_seconds: first.window_end_s,
            scenarios,
            total_terminals: total,
            offset,
            next_offset: (end < total).then_some(end),
            terminals,
        })
    }
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum StudyPageError {
    ScenarioIndex,
    Offset,
    Limit,
    Frame(crate::comparison::FramePageError),
    Receipt,
}

/// Owner-visible, potentially sensitive assumptions for one published scenario.
#[derive(Serialize, JsonSchema)]
pub struct StudyConfiguration {
    pub study_id: Uuid,
    pub scenario_index: usize,
    pub name: String,
    pub pair_id: Uuid,
    /// Exact-representation digest of baseline anatomy and 1D model inputs.
    pub anatomy_sha256_v1: String,
    pub configuration: serde_json::Value,
}
impl StudyConfiguration {
    pub fn new(
        result: &ComparisonStudyResult,
        receipt: &PublishedStudyReceipt,
        index: usize,
    ) -> Result<Self> {
        if result.scenarios.len() != receipt.pairs.len() {
            return Err(Error::Numerical("invalid study receipt"));
        }
        let scenario = result
            .scenarios
            .get(index)
            .ok_or(Error::InvalidInput("study scenario index"))?;
        Ok(Self {
            study_id: receipt.study.study_id,
            scenario_index: index,
            name: scenario.name.clone(),
            pair_id: receipt.pairs[index].pair.pair_id,
            anatomy_sha256_v1: scenario.comparison.baseline_revision.model_fingerprint_v1(),
            configuration: crate::configuration::describe(&scenario.comparison.configuration)?,
        })
    }
}

#[derive(Serialize, JsonSchema)]
pub struct StudyScenarioPage {
    pub study_id: Uuid,
    pub scenario_index: usize,
    pub name: String,
    pub comparison: crate::comparison::ComparisonPage,
}
impl StudyScenarioPage {
    pub fn new(
        result: &ComparisonStudyResult,
        receipt: &PublishedStudyReceipt,
        index: usize,
        offset: usize,
        limit: usize,
    ) -> std::result::Result<Self, StudyPageError> {
        if !(1..=100).contains(&limit) {
            return Err(StudyPageError::Limit);
        }
        if result.scenarios.len() != receipt.pairs.len() {
            return Err(StudyPageError::Receipt);
        }
        let scenario = result
            .scenarios
            .get(index)
            .ok_or(StudyPageError::ScenarioIndex)?;
        let pair = receipt.pairs.get(index).ok_or(StudyPageError::Receipt)?;
        let comparison =
            crate::comparison::ComparisonPage::new(&scenario.comparison, pair, offset, limit)
                .ok_or(StudyPageError::Offset)?;
        Ok(Self {
            study_id: receipt.study.study_id,
            scenario_index: index,
            name: scenario.name.clone(),
            comparison,
        })
    }
}

#[derive(Serialize, JsonSchema)]
pub struct StudyFramePage {
    pub study_id: Uuid,
    pub scenario_index: usize,
    pub name: String,
    pub frame: crate::comparison::ComparisonFramePage,
}
impl StudyFramePage {
    #[allow(clippy::too_many_arguments)]
    pub fn new(
        result: &ComparisonStudyResult,
        receipt: &PublishedStudyReceipt,
        index: usize,
        scenario: crate::comparison::ComparisonScenario,
        frame_index: usize,
        section: crate::comparison::FrameSection,
        offset: usize,
        limit: usize,
    ) -> std::result::Result<Self, StudyPageError> {
        if result.scenarios.len() != receipt.pairs.len() {
            return Err(StudyPageError::Receipt);
        }
        let value = result
            .scenarios
            .get(index)
            .ok_or(StudyPageError::ScenarioIndex)?;
        let pair = receipt.pairs.get(index).ok_or(StudyPageError::Receipt)?;
        let frame = crate::comparison::ComparisonFramePage::new(
            &value.comparison,
            pair,
            scenario,
            frame_index,
            section,
            offset,
            limit,
        )
        .map_err(StudyPageError::Frame)?;
        Ok(Self {
            study_id: receipt.study.study_id,
            scenario_index: index,
            name: value.name.clone(),
            frame,
        })
    }
}
