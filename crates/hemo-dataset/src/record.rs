use crate::policy::{POLICY_VERSION, SCHEMA_VERSION};
use hemo_core::{
    Error, Length, Pressure, Result, Time, VolumeRate,
    boundary::CuffMeasurements,
    error::{nonnegative, positive},
    pressure_to_mmhg,
};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use std::collections::HashMap;
use uuid::Uuid;

#[derive(Debug, Clone, Copy, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum DataOrigin {
    ClinicalInput,
    SyntheticFixture,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum ValueOrigin {
    Measured,
    Estimated,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum SolverKind {
    Lumped0d,
    Wave1d,
    Coupled0d1d,
    Neural3d,
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum InterventionKind {
    Stent,
    Angioplasty,
    BypassGraft,
    Occlusion,
    Resection,
}

/// Transient scientific inputs; deliberately not serializable. No patient ID,
/// filename, dates, labels, DICOM metadata or raw surface/image data are accepted.
pub struct ScientificCase {
    pub origin: DataOrigin,
    pub cuff: CuffMeasurements,
    pub cardiac_output: VolumeRate,
    pub cardiac_output_origin: ValueOrigin,
    pub branches: Vec<BranchMeasurements>,
    pub interventions: Vec<InterventionMeasurements>,
    pub simulations: Vec<SimulationMeasurements>,
}

pub struct BranchMeasurements {
    /// Input-local numeric node references are remapped before publication.
    pub start_node: u32,
    pub end_node: u32,
    pub length: Length,
    /// Uniform normalized arc samples, resampled to exactly 16 public values.
    pub radii: Vec<Length>,
}

pub struct InterventionMeasurements {
    pub kind: InterventionKind,
    pub branch_index: usize,
    pub start_s: f64,
    pub end_s: f64,
    pub target_radius: Option<Length>,
    pub stiffness_multiplier: Option<f64>,
}

pub struct SimulationMeasurements {
    pub solver: SolverKind,
    /// SHA-256 of the locally verified weights. Required only for neural runs.
    pub model_weights_sha256: Option<[u8; 32]>,
    pub hyperemic: bool,
    pub window: Option<ObservationWindow>,
    pub mean_flow_location: MeanFlowLocation,
    pub branch_results: Vec<BranchResult>,
}
pub struct ObservationWindow {
    /// Simulation-relative time, never a patient/study date.
    pub start_time: Time,
    pub duration: Time,
    pub samples: usize,
}
#[derive(Debug, Clone, Copy, Serialize, Deserialize, JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum MeanFlowLocation {
    Inlet,
    Outlet,
    Unspecified,
}
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PublishedWindow {
    /// Simulation-relative milliseconds, rounded to 10 ms and bounded to one day.
    pub start_time_ms: u32,
    /// Rounded to 10 ms and clipped to [10 ms, one day].
    pub duration_ms: u32,
    pub samples: u32,
}

pub struct BranchResult {
    pub branch_index: usize,
    pub mean_inlet_pressure: Pressure,
    pub mean_outlet_pressure: Pressure,
    pub mean_flow: VolumeRate,
    pub peak_wss: Option<Pressure>,
    pub time_averaged_wss: Option<Pressure>,
    pub oscillatory_shear_index: Option<f64>,
}

/// Public values are generalized point estimates, not original measurements.
#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct GeneralizedInputs {
    /// Rounded to 5 mmHg, clipped to [40, 300].
    pub systolic_mmhg: u16,
    /// Rounded to 5 mmHg, clipped to [20, 220].
    pub diastolic_mmhg: u16,
    /// Rounded to 5 bpm, clipped to [20, 240].
    pub heart_rate_bpm: u16,
    /// Rounded to 0.5 L/min, clipped to [0.5, 20].
    pub cardiac_output_l_min: f64,
    pub cardiac_output_origin: ValueOrigin,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct VesselMeasurements {
    pub start_junction: u32,
    pub end_junction: u32,
    /// Rounded to 2 mm, clipped to [2, 500].
    pub length_mm: u16,
    /// Sixteen equally spaced arc samples, rounded to 250 um, clipped to
    /// [250, 30000] um. Original coordinates and anatomical labels are absent.
    pub radius_profile_um: Vec<u16>,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PublishedIntervention {
    pub kind: InterventionKind,
    pub branch_index: u32,
    /// Normalized arc location, rounded to 5 percent.
    pub start_percent: u8,
    pub end_percent: u8,
    pub target_radius_um: Option<u16>,
    /// Rounded to 0.5, clipped to [1, 100].
    pub stiffness_multiplier: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PublishedResult {
    pub branch_index: u32,
    /// Rounded to 5 mmHg, clipped to [-20, 300].
    pub mean_inlet_pressure_mmhg: i16,
    pub mean_outlet_pressure_mmhg: i16,
    /// Rounded to 0.5 mL/s, clipped to [-500, 500].
    pub mean_flow_ml_s: f64,
    /// Rounded to 0.5 Pa, clipped to [0, 100].
    pub peak_wss_pa: Option<f64>,
    pub time_averaged_wss_pa: Option<f64>,
    /// Rounded to 0.05 in [0, 0.5].
    pub oscillatory_shear_index: Option<f64>,
    /// Ratio of supplied mean pressures rounded to 0.05 in [0, 2]. This is labeled
    /// FFR only by a consumer that checks the simulation's hyperemic flag.
    pub pressure_ratio: Option<f64>,
}

#[derive(Debug, Clone, Serialize, Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct PublishedSimulation {
    pub solver: SolverKind,
    pub model_weights_sha256: Option<[u8; 32]>,
    pub hyperemic: bool,
    pub window: Option<PublishedWindow>,
    pub mean_flow_location: MeanFlowLocation,
    pub branch_results: Vec<PublishedResult>,
}

/// Constructed exclusively by a deidentifier. It cannot be deserialized from
/// an API payload and passed straight to storage, bypassing the privacy boundary.
#[derive(Debug, Clone, Serialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct DeidentifiedCase {
    schema_version: u32,
    policy_version: String,
    case_id: Uuid,
    engine_version: String,
    origin: DataOrigin,
    inputs: GeneralizedInputs,
    vessels: Vec<VesselMeasurements>,
    interventions: Vec<PublishedIntervention>,
    simulations: Vec<PublishedSimulation>,
}

impl DeidentifiedCase {
    /// Continue an existing independently generated scientific identity. Only
    /// another de-identified case can supply it; callers cannot inject a raw
    /// patient, owner or session UUID through this interface.
    pub fn with_identity_of(mut self, previous: &Self) -> Self {
        self.case_id = previous.case_id;
        self
    }
    pub fn id(&self) -> Uuid {
        self.case_id
    }
    pub fn inputs(&self) -> &GeneralizedInputs {
        &self.inputs
    }
    pub fn vessels(&self) -> &[VesselMeasurements] {
        &self.vessels
    }
    pub fn simulations(&self) -> &[PublishedSimulation] {
        &self.simulations
    }

    /// Recovery is restricted to the storage implementation. A strict private
    /// DTO plus generalized-value checks prevent an outbox file from bypassing
    /// the public-record boundary. There is no public Deserialize implementation.
    pub(crate) fn recover(bytes: &[u8]) -> std::result::Result<Self, crate::StoreError> {
        #[derive(Deserialize)]
        #[serde(deny_unknown_fields)]
        struct Stored {
            schema_version: u32,
            policy_version: String,
            case_id: Uuid,
            engine_version: String,
            origin: DataOrigin,
            inputs: GeneralizedInputs,
            vessels: Vec<VesselMeasurements>,
            interventions: Vec<PublishedIntervention>,
            simulations: Vec<PublishedSimulation>,
        }
        let s: Stored =
            serde_json::from_slice(bytes).map_err(|_| crate::StoreError::InvalidRecord)?;
        let grid = |x: f64, q: f64, lo: f64, hi: f64| {
            x.is_finite() && x >= lo && x <= hi && x == (x / q).round() * q
        };
        let invalid = || crate::StoreError::InvalidRecord;
        if s.schema_version != SCHEMA_VERSION
            || s.policy_version != POLICY_VERSION
            || s.case_id.get_version_num() != 4
            || s.engine_version.len() > 32
            || s.engine_version.split('.').count() != 3
            || s.engine_version
                .split('.')
                .any(|v| v.is_empty() || !v.bytes().all(|c| c.is_ascii_digit()))
            || s.vessels.is_empty()
            || s.vessels.len() > 256
            || s.interventions.len() > 256
            || s.simulations.len() > 64
            || !grid(s.inputs.systolic_mmhg as f64, 5.0, 40.0, 300.0)
            || !grid(s.inputs.diastolic_mmhg as f64, 5.0, 20.0, 220.0)
            || !grid(s.inputs.heart_rate_bpm as f64, 5.0, 20.0, 240.0)
            || !grid(s.inputs.cardiac_output_l_min, 0.5, 0.5, 20.0)
        {
            return Err(invalid());
        }
        let mut junctions = std::collections::BTreeSet::new();
        for v in &s.vessels {
            if v.start_junction == v.end_junction
                || !grid(v.length_mm as f64, 2.0, 2.0, 500.0)
                || v.radius_profile_um.len() != 16
                || v.radius_profile_um
                    .iter()
                    .any(|r| !grid(*r as f64, 250.0, 250.0, 30000.0))
            {
                return Err(invalid());
            }
            junctions.extend([v.start_junction, v.end_junction]);
        }
        if !junctions.iter().copied().eq(0..junctions.len() as u32) {
            return Err(invalid());
        }
        for i in &s.interventions {
            if i.branch_index as usize >= s.vessels.len()
                || i.start_percent > i.end_percent
                || !grid(i.start_percent as f64, 5.0, 0.0, 100.0)
                || !grid(i.end_percent as f64, 5.0, 0.0, 100.0)
                || i.target_radius_um
                    .is_some_and(|r| !grid(r as f64, 250.0, 250.0, 30000.0))
                || i.stiffness_multiplier
                    .is_some_and(|r| !grid(r, 0.5, 1.0, 100.0))
            {
                return Err(invalid());
            }
        }
        for simulation in &s.simulations {
            if matches!(simulation.solver, SolverKind::Neural3d)
                != simulation.model_weights_sha256.is_some()
                || simulation.branch_results.is_empty()
                || simulation.branch_results.len() > s.vessels.len()
            {
                return Err(invalid());
            }
            if let Some(w) = &simulation.window
                && (!grid(w.start_time_ms as f64, 10.0, 0.0, 86_400_000.0)
                    || !grid(w.duration_ms as f64, 10.0, 10.0, 86_400_000.0)
                    || !(2..=100_000).contains(&w.samples))
            {
                return Err(invalid());
            }
            let mut seen = std::collections::HashSet::new();
            for r in &simulation.branch_results {
                if r.branch_index as usize >= s.vessels.len()
                    || !seen.insert(r.branch_index)
                    || !grid(r.mean_inlet_pressure_mmhg as f64, 5.0, -20.0, 300.0)
                    || !grid(r.mean_outlet_pressure_mmhg as f64, 5.0, -20.0, 300.0)
                    || !grid(r.mean_flow_ml_s, 0.5, -500.0, 500.0)
                    || r.peak_wss_pa.is_some_and(|v| !grid(v, 0.5, 0.0, 100.0))
                    || r.time_averaged_wss_pa
                        .is_some_and(|v| !grid(v, 0.5, 0.0, 100.0))
                    || r.oscillatory_shear_index
                        .is_some_and(|v| !grid(v, 0.05, 0.0, 0.5))
                    || r.pressure_ratio.is_some_and(|v| !grid(v, 0.05, 0.0, 2.0))
                {
                    return Err(invalid());
                }
            }
        }
        Ok(Self {
            schema_version: s.schema_version,
            policy_version: s.policy_version,
            case_id: s.case_id,
            engine_version: s.engine_version,
            origin: s.origin,
            inputs: s.inputs,
            vessels: s.vessels,
            interventions: s.interventions,
            simulations: s.simulations,
        })
    }
}

pub trait CaseDeidentifier: Send + Sync {
    fn deidentify(&self, source: &ScientificCase) -> Result<DeidentifiedCase>;
}

pub struct StructuredDeidentifier;
impl CaseDeidentifier for StructuredDeidentifier {
    fn deidentify(&self, source: &ScientificCase) -> Result<DeidentifiedCase> {
        source.cuff.validate()?;
        positive(
            source.cardiac_output.value,
            "cardiac output must be positive",
        )?;
        if source.branches.is_empty()
            || source.branches.len() > 256
            || source.interventions.len() > 256
            || source.simulations.len() > 64
        {
            return Err(Error::ResourceLimit("scientific case size"));
        }
        let inputs = GeneralizedInputs {
            systolic_mmhg: quantize(pressure_to_mmhg(source.cuff.systolic), 5.0, 40.0, 300.0)?
                as u16,
            diastolic_mmhg: quantize(pressure_to_mmhg(source.cuff.diastolic), 5.0, 20.0, 220.0)?
                as u16,
            heart_rate_bpm: quantize(source.cuff.heart_rate.value * 60.0, 5.0, 20.0, 240.0)? as u16,
            cardiac_output_l_min: quantize(source.cardiac_output.value * 60000.0, 0.5, 0.5, 20.0)?,
            cardiac_output_origin: source.cardiac_output_origin,
        };
        let mut junctions = HashMap::new();
        let mut vessels = Vec::with_capacity(source.branches.len());
        for branch in &source.branches {
            positive(branch.length.value, "vessel length must be positive")?;
            if branch.start_node == branch.end_node || !(2..=100_000).contains(&branch.radii.len())
            {
                return Err(Error::InvalidInput("invalid vessel profile"));
            }
            for radius in &branch.radii {
                positive(radius.value, "vessel radius must be positive")?;
            }
            let mut mapped = [0; 2];
            for (i, node) in [branch.start_node, branch.end_node].into_iter().enumerate() {
                let next = junctions.len() as u32;
                mapped[i] = *junctions.entry(node).or_insert(next);
            }
            let radius_profile_um = (0..16)
                .map(|i| {
                    let location = i as f64 * (branch.radii.len() - 1) as f64 / 15.0;
                    let left = (location.floor() as usize).min(branch.radii.len() - 2);
                    let fraction = location - left as f64;
                    radius_um(
                        branch.radii[left].value * (1.0 - fraction)
                            + branch.radii[left + 1].value * fraction,
                    )
                })
                .collect::<Result<_>>()?;
            vessels.push(VesselMeasurements {
                start_junction: mapped[0],
                end_junction: mapped[1],
                length_mm: quantize(branch.length.value * 1000.0, 2.0, 2.0, 500.0)? as u16,
                radius_profile_um,
            });
        }
        let interventions = source
            .interventions
            .iter()
            .map(|item| {
                check_branch(item.branch_index, source.branches.len())?;
                if !item.start_s.is_finite()
                    || !item.end_s.is_finite()
                    || item.start_s < 0.0
                    || item.end_s > 1.0
                    || item.start_s > item.end_s
                {
                    return Err(Error::InvalidInput("intervention arc interval"));
                }
                if let Some(value) = item.stiffness_multiplier {
                    positive(value, "stiffness multiplier must be positive")?;
                }
                Ok(PublishedIntervention {
                    kind: item.kind,
                    branch_index: item.branch_index as u32,
                    start_percent: quantize(item.start_s * 100.0, 5.0, 0.0, 100.0)? as u8,
                    end_percent: quantize(item.end_s * 100.0, 5.0, 0.0, 100.0)? as u8,
                    target_radius_um: item.target_radius.map(|r| radius_um(r.value)).transpose()?,
                    stiffness_multiplier: item
                        .stiffness_multiplier
                        .map(|v| quantize(v, 0.5, 1.0, 100.0))
                        .transpose()?,
                })
            })
            .collect::<Result<_>>()?;
        let simulations = source
            .simulations
            .iter()
            .map(|simulation| {
                if matches!(simulation.solver, SolverKind::Neural3d)
                    != simulation.model_weights_sha256.is_some()
                {
                    return Err(Error::InvalidInput(
                        "neural model provenance is required and must not label a physical solver",
                    ));
                }
                if simulation.branch_results.is_empty()
                    || simulation.branch_results.len() > source.branches.len()
                {
                    return Err(Error::InvalidInput("invalid simulation result count"));
                }
                let mut seen = std::collections::HashSet::new();
                let branch_results = simulation
                    .branch_results
                    .iter()
                    .map(|r| {
                        check_branch(r.branch_index, source.branches.len())?;
                        if !seen.insert(r.branch_index) {
                            return Err(Error::InvalidInput("duplicate simulation branch result"));
                        }
                        if let Some(osi) = r.oscillatory_shear_index
                            && (!osi.is_finite() || !(0.0..=0.5).contains(&osi))
                        {
                            return Err(Error::InvalidInput("OSI must lie in [0,0.5]"));
                        }
                        let ratio = if r.mean_inlet_pressure.value > 0.0
                            && r.mean_outlet_pressure.value >= 0.0
                        {
                            Some(quantize(
                                r.mean_outlet_pressure.value / r.mean_inlet_pressure.value,
                                0.05,
                                0.0,
                                2.0,
                            )?)
                        } else {
                            None
                        };
                        Ok(PublishedResult {
                            branch_index: r.branch_index as u32,
                            mean_inlet_pressure_mmhg: quantize(
                                pressure_to_mmhg(r.mean_inlet_pressure),
                                5.0,
                                -20.0,
                                300.0,
                            )? as i16,
                            mean_outlet_pressure_mmhg: quantize(
                                pressure_to_mmhg(r.mean_outlet_pressure),
                                5.0,
                                -20.0,
                                300.0,
                            )? as i16,
                            mean_flow_ml_s: quantize(r.mean_flow.value * 1e6, 0.5, -500.0, 500.0)?,
                            peak_wss_pa: r.peak_wss.map(|p| shear(p.value)).transpose()?,
                            time_averaged_wss_pa: r
                                .time_averaged_wss
                                .map(|p| shear(p.value))
                                .transpose()?,
                            oscillatory_shear_index: r
                                .oscillatory_shear_index
                                .map(|v| quantize(v, 0.05, 0.0, 0.5))
                                .transpose()?,
                            pressure_ratio: ratio,
                        })
                    })
                    .collect::<Result<_>>()?;
                Ok(PublishedSimulation {
                    solver: simulation.solver,
                    model_weights_sha256: simulation.model_weights_sha256,
                    hyperemic: simulation.hyperemic,
                    window: simulation
                        .window
                        .as_ref()
                        .map(|w| {
                            nonnegative(w.start_time.value, "observation start time")?;
                            positive(w.duration.value, "observation duration")?;
                            if !(2..=100_000).contains(&w.samples) {
                                return Err(Error::InvalidInput("observation sample count"));
                            }
                            Ok(PublishedWindow {
                                start_time_ms: quantize(
                                    w.start_time.value * 1000.0,
                                    10.0,
                                    0.0,
                                    86_400_000.0,
                                )? as u32,
                                duration_ms: quantize(
                                    w.duration.value * 1000.0,
                                    10.0,
                                    10.0,
                                    86_400_000.0,
                                )? as u32,
                                samples: w.samples as u32,
                            })
                        })
                        .transpose()?,
                    mean_flow_location: simulation.mean_flow_location,
                    branch_results,
                })
            })
            .collect::<Result<_>>()?;
        Ok(DeidentifiedCase {
            schema_version: SCHEMA_VERSION,
            policy_version: POLICY_VERSION.into(),
            case_id: Uuid::new_v4(),
            engine_version: env!("CARGO_PKG_VERSION").into(),
            origin: source.origin,
            inputs,
            vessels,
            interventions,
            simulations,
        })
    }
}

fn check_branch(index: usize, count: usize) -> Result<()> {
    if index >= count {
        return Err(Error::InvalidInput("unknown result branch"));
    }
    Ok(())
}
fn radius_um(value_m: f64) -> Result<u16> {
    positive(value_m, "radius must be positive")?;
    Ok(quantize(value_m * 1e6, 250.0, 250.0, 30000.0)? as u16)
}
fn shear(value: f64) -> Result<f64> {
    nonnegative(value, "WSS must be nonnegative")?;
    quantize(value, 0.5, 0.0, 100.0)
}
fn quantize(value: f64, quantum: f64, lower: f64, upper: f64) -> Result<f64> {
    if !value.is_finite() {
        return Err(Error::InvalidInput("scientific values must be finite"));
    }
    Ok((value.clamp(lower, upper) / quantum).round() * quantum)
}
