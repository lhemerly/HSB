//! Strict transport DTOs and the mesh/clinical-to-twin adapter. No HTTP state.
mod resection;
use hemo_core::uom::si::{area::square_meter, length::meter, pressure::pascal};
use hemo_core::{boundary::calibrate_outlets, wall::ElasticWall, waveform::Waveform, *};
use hemo_dataset::{
    policy::POLICY_VERSION,
    record::{DataOrigin, ValueOrigin},
};
use hemo_geom::{
    HalfEdgeMesh,
    extraction::{CenterlineOptions, CenterlineRequest},
};
use hemo_intervene::revision::{AnatomyRevision, BranchInterval, FlowRestriction, Intervention};
use hemo_io::{
    clinical::{MeasurementOrigin, SignalKind, parse_clinical_json, parse_signal_csv},
    *,
};
use hemo_lifecycle::projection::CaseContext;
use hemo_solver_1d::coupling::VesselEnd;
use hemo_twin_state::{DigitalTwin, TwinLimits, assembly::*};
pub use resection::{CutPlaneInput, ResectionInput};
use serde::Deserialize;
use std::collections::HashSet;

#[derive(Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct WallInput {
    #[schemars(extend("exclusiveMinimum" = 0.0))]
    pub young_modulus_pa: f64,
    #[schemars(extend("exclusiveMinimum" = 0.0))]
    pub thickness_mm: f64,
    #[schemars(range(min = 0.0, max = 0.5))]
    pub poisson_ratio: f64,
}
impl WallInput {
    pub fn convert(self) -> Result<ElasticWall> {
        ElasticWall::new(
            Pressure::new::<pascal>(self.young_modulus_pa),
            Length::new::<meter>(self.thickness_mm * 0.001),
            self.poisson_ratio,
        )
    }
}
#[derive(Deserialize, schemars::JsonSchema)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum InflowInput {
    ConstantCardiacOutput,
    ClosedCirculation {
        circuit: crate::cardiac::ClosedCirculationInput,
    },
    FlowCsv {
        periodic: bool,
    },
    DopplerCsv {
        periodic: bool,
        mean_to_measured_ratio: f64,
    },
}
#[derive(Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct CreateOptions {
    #[schemars(schema_with = "crate::schema::mesh_format_schema")]
    pub mesh_format: MeshFormat,
    #[schemars(schema_with = "crate::schema::geometry_units_schema")]
    pub geometry_units: GeometryUnits,
    pub inlet_boundary: usize,
    pub data_origin: DataOrigin,
    pub wall: WallInput,
    pub inflow: InflowInput,
    pub venous_pressure_mmhg: Option<f64>,
    #[schemars(extend("exclusiveMinimum" = 0.0, "exclusiveMaximum" = 1.0))]
    pub proximal_resistance_fraction: Option<f64>,
}
pub fn create(
    options: CreateOptions,
    mesh: &[u8],
    clinical: &[u8],
    signal: Option<&[u8]>,
    limits: Limits,
    centerlines: CenterlineOptions,
    twin_limits: TwinLimits,
) -> hemo_twin_state::twin::Result<(DigitalTwin, CaseContext)> {
    let clinical = parse_clinical_json(clinical, limits)?;
    if clinical.left_ventricular_ejection_fraction.is_some() {
        return Err(Error::Unsupported("LVEF-driven cardiac coupling is not implemented").into());
    }
    let (co, origin) = clinical.cardiac_output.ok_or(Error::InvalidInput(
        "cardiac output and its provenance are required",
    ))?;
    let context = CaseContext {
        origin: options.data_origin,
        cuff: clinical.cuff,
        cardiac_output: co,
        cardiac_output_origin: match origin {
            MeasurementOrigin::Measured => ValueOrigin::Measured,
            MeasurementOrigin::Estimated => ValueOrigin::Estimated,
        },
    };
    let surface = HalfEdgeMesh::new(BufferMeshParser.parse(
        options.mesh_format,
        mesh,
        ParseOptions {
            units: options.geometry_units,
            limits,
        },
    )?)?;
    let request = CenterlineRequest::from_inlet_boundary(&surface, options.inlet_boundary)?;
    let root = AnatomyRevision::extract(surface, request, options.wall.convert()?, centerlines)?;
    let graph = root.centerlines();
    let starts = graph
        .branches()
        .iter()
        .map(|b| b.nodes[0])
        .collect::<HashSet<_>>();
    let ends = graph
        .branches()
        .iter()
        .map(|b| *b.nodes.last().expect("validated branch"))
        .collect::<HashSet<_>>();
    let inlets = graph
        .branches()
        .iter()
        .filter(|b| !ends.contains(&b.nodes[0]))
        .collect::<Vec<_>>();
    if inlets.len() != 1 {
        return Err(Error::Unsupported("a single inlet branch is required").into());
    }
    let inlet = inlets[0];
    let mut outlets = graph
        .branches()
        .iter()
        .filter(|b| !starts.contains(b.nodes.last().expect("validated branch")))
        .collect::<Vec<_>>();
    outlets.sort_by_key(|b| b.id);
    let boundaries = match options.inflow {
        InflowInput::ClosedCirculation { circuit } => {
            if signal.is_some()
                || options.venous_pressure_mmhg.is_some()
                || options.proximal_resistance_fraction.is_some()
            {
                return Err(Error::InvalidInput(
                    "closed circulation excludes inflow CSV and RCR calibration fields",
                )
                .into());
            }
            let (circuit, inlet_port, outlet_port) = circuit.convert(clinical.cuff.period())?;
            let mut ports = vec![(
                BranchPort {
                    branch_id: inlet.id,
                    end: VesselEnd::Start,
                },
                inlet_port,
            )];
            ports.extend(outlets.into_iter().map(|branch| {
                (
                    BranchPort {
                        branch_id: branch.id,
                        end: VesselEnd::End,
                    },
                    outlet_port,
                )
            }));
            BoundaryConditions::closed_circulation(circuit, ports)?
        }
        prescribed => {
            let inflow = match prescribed {
                InflowInput::ClosedCirculation { .. } => unreachable!("handled above"),
                InflowInput::ConstantCardiacOutput => {
                    if signal.is_some() {
                        return Err(Error::InvalidInput("unexpected inflow CSV").into());
                    }
                    Waveform::new(
                        vec![0.0, clinical.cuff.period().value],
                        vec![co.value; 2],
                        true,
                    )?
                }
                InflowInput::FlowCsv { periodic } => {
                    let signal = parse_signal_csv(
                        signal.ok_or(Error::InvalidInput("inflow CSV required"))?,
                        periodic,
                        limits,
                    )?;
                    if signal.kind != SignalKind::VolumeFlow {
                        return Err(Error::InvalidInput("flow CSV required").into());
                    }
                    signal.waveform
                }
                InflowInput::DopplerCsv {
                    periodic,
                    mean_to_measured_ratio,
                } => {
                    let signal = parse_signal_csv(
                        signal.ok_or(Error::InvalidInput("inflow CSV required"))?,
                        periodic,
                        limits,
                    )?;
                    let radius = graph.sample(inlet.id, 0.0)?.radius_m;
                    signal.doppler_to_inflow(
                        Area::new::<square_meter>(std::f64::consts::PI * radius * radius),
                        mean_to_measured_ratio,
                    )?
                }
            };
            let radii = outlets
                .iter()
                .map(|b| Ok(Length::new::<meter>(graph.sample(b.id, 1.0)?.radius_m)))
                .collect::<Result<Vec<_>>>()?;
            let rcr = calibrate_outlets(
                clinical.cuff,
                co,
                pressure_from_mmhg(options.venous_pressure_mmhg.ok_or(Error::InvalidInput(
                    "venous pressure required for RCR calibration",
                ))?),
                &radii,
                options
                    .proximal_resistance_fraction
                    .ok_or(Error::InvalidInput(
                        "proximal resistance fraction required for RCR calibration",
                    ))?,
            )?;
            let mut boundaries = vec![(
                BranchPort {
                    branch_id: inlet.id,
                    end: VesselEnd::Start,
                },
                TerminalCondition::Flow(inflow),
            )];
            for (branch, parameters) in outlets.into_iter().zip(rcr) {
                boundaries.push((
                    BranchPort {
                        branch_id: branch.id,
                        end: VesselEnd::End,
                    },
                    TerminalCondition::Rcr {
                        parameters,
                        initial_capacitor_pressure: clinical.cuff.mean_arterial_pressure(),
                    },
                ));
            }
            BoundaryConditions::new(boundaries)?
        }
    };
    let config = NetworkConfiguration {
        boundaries,
        assembly: AssemblyOptions {
            reference_pressure: clinical.cuff.mean_arterial_pressure(),
            ..Default::default()
        },
    };
    Ok((
        DigitalTwin::new(root, config, POLICY_VERSION, twin_limits)?,
        context,
    ))
}

#[derive(Deserialize, schemars::JsonSchema)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum InterventionInput {
    Resection {
        parameters: ResectionInput,
    },
    Stent {
        branch_id: u32,
        start_s: f64,
        end_s: f64,
        target_radius_mm: f64,
        blend_mm: f64,
        effective_wall: WallInput,
    },
    Angioplasty {
        branch_id: u32,
        center_s: f64,
        balloon_length_mm: f64,
        nominal_radius_mm: f64,
        blend_mm: f64,
        retained_fraction: f64,
    },
    Occlude {
        branch_id: u32,
        restriction: RestrictionInput,
    },
    BypassGraft {
        parameters: BypassInput,
    },
}
/// A selected location in the current revision; no anatomical label inference.
#[derive(Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct LandingInput {
    pub branch_id: u32,
    #[schemars(range(min = 0.0, max = 1.0))]
    pub normalized_s: f64,
}
impl LandingInput {
    fn convert(self) -> Result<hemo_intervene::graft::LandingSite> {
        if !self.normalized_s.is_finite() || !(0.0..=1.0).contains(&self.normalized_s) {
            return Err(Error::InvalidInput("invalid graft landing coordinate"));
        }
        Ok(hemo_intervene::graft::LandingSite {
            branch_id: self.branch_id,
            normalized_s: self.normalized_s,
        })
    }
}
/// Shared REST/MCP bypass parameter contract. The final graft must create one
/// loop and preserve the host's ports; schema-valid plans can fail geometry checks.
#[derive(Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct BypassInput {
    pub proximal: LandingInput,
    pub distal: LandingInput,
    /// Two inner cubic Bezier controls, each [x,y,z]. Absolute positions in the
    /// uploaded mesh's coordinate frame, always in millimetres regardless of
    /// the mesh upload's geometry_units. Endpoints come from the selected branches.
    pub control_points_mm: [[f64; 3]; 2],
    #[schemars(extend("exclusiveMinimum" = 0.0))]
    pub lumen_radius_mm: f64,
    /// Effective graft wall, required; no vein/LIMA or stiffness inference.
    pub effective_wall: WallInput,
}
impl BypassInput {
    pub fn convert(self) -> Result<Intervention> {
        hemo_core::error::positive(self.lumen_radius_mm, "graft lumen radius")?;
        if self
            .control_points_mm
            .iter()
            .flatten()
            .any(|x| !x.is_finite() || x.abs() > 1e9)
        {
            return Err(Error::InvalidInput("invalid graft control coordinates"));
        }
        Ok(Intervention::BypassGraft {
            plan: hemo_intervene::graft::BypassPlan {
                proximal: self.proximal.convert()?,
                distal: self.distal.convert()?,
                control_points_m: self
                    .control_points_mm
                    .map(|p| hemo_geom::Point3::from(p) * 0.001),
                lumen_radius: Length::new::<meter>(self.lumen_radius_mm * 0.001),
            },
            effective_wall: self.effective_wall.convert()?,
        })
    }
}
#[derive(Deserialize, schemars::JsonSchema)]
#[serde(tag = "kind", rename_all = "snake_case", deny_unknown_fields)]
pub enum RestrictionInput {
    Closed,
    ResistanceMultiplier { multiplier: f64 },
}
impl InterventionInput {
    pub fn convert(self) -> Result<Intervention> {
        let mm = |v| Length::new::<meter>(v * 0.001);
        Ok(match self {
            Self::Resection { parameters } => parameters.convert()?,
            Self::Stent {
                branch_id,
                start_s,
                end_s,
                target_radius_mm,
                blend_mm,
                effective_wall,
            } => Intervention::Stent {
                interval: BranchInterval::new(branch_id, start_s, end_s)?,
                target_radius: mm(target_radius_mm),
                blend: mm(blend_mm),
                effective_wall: effective_wall.convert()?,
            },
            Self::Angioplasty {
                branch_id,
                center_s,
                balloon_length_mm,
                nominal_radius_mm,
                blend_mm,
                retained_fraction,
            } => Intervention::Angioplasty {
                branch_id,
                center_s,
                balloon_length: mm(balloon_length_mm),
                nominal_radius: mm(nominal_radius_mm),
                blend: mm(blend_mm),
                retained_fraction,
            },
            Self::Occlude {
                branch_id,
                restriction,
            } => Intervention::Occlude {
                branch_id,
                restriction: match restriction {
                    RestrictionInput::Closed => FlowRestriction::Closed,
                    RestrictionInput::ResistanceMultiplier { multiplier } => {
                        FlowRestriction::ResistanceMultiplier(multiplier)
                    }
                },
            },
            Self::BypassGraft { parameters } => parameters.convert()?,
        })
    }
}
#[derive(Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct InterventionBatch {
    #[schemars(length(min = 1, max = 64))]
    pub interventions: Vec<InterventionInput>,
}
#[derive(Deserialize, schemars::JsonSchema)]
#[serde(rename_all = "snake_case")]
pub enum SolverInput {
    Wave1d,
    Coupled0d1d,
    /// Recognized but unavailable: returns unsupported error.
    Neural3d,
}
impl SolverInput {
    pub fn matches_model(&self, model: hemo_twin_state::assembly::ModelKind) -> bool {
        matches!(
            (self, model),
            (Self::Wave1d, hemo_twin_state::assembly::ModelKind::Wave1d)
                | (
                    Self::Coupled0d1d,
                    hemo_twin_state::assembly::ModelKind::Coupled0d1d
                )
        )
    }
}
#[derive(Deserialize, schemars::JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct RunInput {
    pub solver: SolverInput,
    #[schemars(extend("exclusiveMinimum" = 0.0))]
    pub duration_seconds: f64,
    #[schemars(extend("exclusiveMinimum" = 0.0))]
    pub sample_interval_seconds: f64,
}
