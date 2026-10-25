use hemo_core::uom::si::{
    length::meter, pressure::pascal, time::second, volume_rate::cubic_meter_per_second,
};
use hemo_core::{boundary::CuffMeasurements, error::positive, *};
use hemo_dataset::{CaseDeidentifier, DeidentifiedCase, StructuredDeidentifier, record::*};
use hemo_intervene::revision::{AnatomyRevision, Intervention};
use hemo_twin_state::DigitalTwin;
use std::collections::BTreeMap;

#[derive(Clone, Copy)]
pub struct CaseContext {
    pub origin: DataOrigin,
    pub cuff: CuffMeasurements,
    pub cardiac_output: VolumeRate,
    pub cardiac_output_origin: ValueOrigin,
}
impl CaseContext {
    pub fn validate(self) -> Result<()> {
        self.cuff.validate()?;
        positive(self.cardiac_output.value, "cardiac output must be positive")
    }
}
fn scientific_anatomy(anatomy: &AnatomyRevision, context: CaseContext) -> Result<ScientificCase> {
    context.validate()?;
    let graph = anatomy.centerlines();
    if graph.branches().len() > 256
        || anatomy
            .history()
            .iter()
            .map(|h| h.current_intervals().len())
            .sum::<usize>()
            > 256
    {
        return Err(Error::ResourceLimit("scientific case anatomy/history"));
    }
    let mut order = graph.branches().iter().collect::<Vec<_>>();
    order.sort_by_key(|b| b.id);
    let indices = order
        .iter()
        .enumerate()
        .map(|(i, b)| (b.id, i))
        .collect::<BTreeMap<_, _>>();
    let branches = order
        .iter()
        .map(|b| {
            Ok(BranchMeasurements {
                start_node: b.nodes[0] as u32,
                end_node: *b.nodes.last().expect("validated branch") as u32,
                length: Length::new::<meter>(graph.branch_length_m(b.id)?),
                radii: (0..16)
                    .map(|i| {
                        Ok(Length::new::<meter>(
                            graph.sample(b.id, i as f64 / 15.0)?.radius_m,
                        ))
                    })
                    .collect::<Result<Vec<_>>>()?,
            })
        })
        .collect::<Result<Vec<_>>>()?;
    let interventions =
        anatomy
            .history()
            .iter()
            .flat_map(|h| h.current_intervals().map(move |interval| (h, interval)))
            .map(|(h, interval)| {
                let (kind, target) = match h.action {
                    Intervention::Resection { .. } => (InterventionKind::Resection, None),
                    Intervention::Stent { target_radius, .. } => {
                        (InterventionKind::Stent, Some(target_radius))
                    }
                    Intervention::Angioplasty { nominal_radius, .. } => {
                        (InterventionKind::Angioplasty, Some(nominal_radius))
                    }
                    Intervention::Occlude { .. } => (InterventionKind::Occlusion, None),
                    Intervention::BypassGraft { plan, .. } => {
                        (InterventionKind::BypassGraft, Some(plan.lumen_radius))
                    }
                };
                Ok(InterventionMeasurements {
                    kind,
                    branch_index: *indices.get(&interval.branch_id()).ok_or(
                        Error::InvalidInput("historical intervention branch missing"),
                    )?,
                    start_s: interval.start_s(),
                    end_s: interval.end_s(),
                    target_radius: target,
                    // A homogeneous wall modulus is not a verified multiplier relative
                    // to every prior material patch. Do not invent that comparison.
                    stiffness_multiplier: None,
                })
            })
            .collect::<Result<Vec<_>>>()?;
    Ok(ScientificCase {
        origin: context.origin,
        cuff: context.cuff,
        cardiac_output: context.cardiac_output,
        cardiac_output_origin: context.cardiac_output_origin,
        branches,
        interventions,
        simulations: Vec::new(),
    })
}
/// Run the actual de-identification admission rules before a revision commits.
/// This has no storage side effects and does not retain raw geometry or anchors.
pub fn validate_revision_retention(anatomy: &AnatomyRevision, context: CaseContext) -> Result<()> {
    StructuredDeidentifier
        .deidentify(&scientific_anatomy(anatomy, context)?)
        .map(|_| ())
}
pub fn project(twin: &DigitalTwin, context: CaseContext) -> Result<DeidentifiedCase> {
    let anatomy = twin.active_revision();
    let mut source = scientific_anatomy(anatomy, context)?;
    let mut ordered = anatomy.centerlines().branches().iter().collect::<Vec<_>>();
    ordered.sort_by_key(|b| b.id);
    let indices = ordered
        .iter()
        .enumerate()
        .map(|(i, b)| (b.id, i))
        .collect::<BTreeMap<_, _>>();
    let branches = &source.branches;
    let mut simulations = Vec::new();
    if let Some(result) = twin.latest_result() {
        if result.twin_id != twin.id()
            || result.anatomy_revision != anatomy.id()
            || result.generation != twin.generation()
            || result.frames.len() < 2
        {
            return Err(Error::InvalidInput(
                "simulation provenance does not match final anatomy",
            ));
        }
        let first = result.frames[0].time_seconds;
        let duration = result.frames.last().expect("nonempty frames").time_seconds - first;
        positive(duration, "simulation observation duration")?;
        let mut integrals = vec![[0.0; 3]; branches.len()];
        for pair in result.frames.windows(2) {
            let dt = pair[1].time_seconds - pair[0].time_seconds;
            positive(dt, "simulation frame spacing")?;
            if pair.iter().any(|f| f.branches.len() != branches.len()) {
                return Err(Error::InvalidInput("incomplete simulation branches"));
            }
            let mut seen = std::collections::HashSet::new();
            for (a, b) in pair[0].branches.iter().zip(&pair[1].branches) {
                let &i = indices
                    .get(&a.branch_id)
                    .ok_or(Error::InvalidInput("simulation branch missing"))?;
                if a.branch_id != b.branch_id || !seen.insert(i) {
                    return Err(Error::InvalidInput("simulation branch order"));
                }
                for (target, (x, y)) in integrals[i].iter_mut().zip([
                    (a.inlet_pressure.value, b.inlet_pressure.value),
                    (a.outlet_pressure.value, b.outlet_pressure.value),
                    (a.inlet_flow.value, b.inlet_flow.value),
                ]) {
                    *target += 0.5 * dt * (x + y);
                }
            }
        }
        simulations.push(SimulationMeasurements {
            solver: match result.model_kind {
                hemo_twin_state::assembly::ModelKind::Wave1d => SolverKind::Wave1d,
                hemo_twin_state::assembly::ModelKind::Coupled0d1d => SolverKind::Coupled0d1d,
            },
            model_weights_sha256: None,
            hyperemic: false,
            window: Some(ObservationWindow {
                start_time: Time::new::<second>(first),
                duration: Time::new::<second>(duration),
                samples: result.frames.len(),
            }),
            mean_flow_location: MeanFlowLocation::Inlet,
            branch_results: integrals
                .into_iter()
                .enumerate()
                .map(|(i, v)| BranchResult {
                    branch_index: i,
                    mean_inlet_pressure: Pressure::new::<pascal>(v[0] / duration),
                    mean_outlet_pressure: Pressure::new::<pascal>(v[1] / duration),
                    mean_flow: VolumeRate::new::<cubic_meter_per_second>(v[2] / duration),
                    peak_wss: None,
                    time_averaged_wss: None,
                    oscillatory_shear_index: None,
                })
                .collect(),
        });
    }
    source.simulations = simulations;
    StructuredDeidentifier.deidentify(&source)
}
