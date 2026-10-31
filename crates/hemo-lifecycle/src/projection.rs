use hemo_core::uom::si::{
    length::meter, pressure::pascal, time::second, volume_rate::cubic_meter_per_second,
};
use hemo_core::{boundary::CuffMeasurements, error::positive, *};
use hemo_dataset::{CaseDeidentifier, DeidentifiedCase, StructuredDeidentifier, record::*};
use hemo_intervene::revision::{AnatomyRevision, Intervention, InterventionEngine};
use hemo_twin_state::{
    DigitalTwin,
    comparison::{
        AssumptionScenario, ComparisonJob, ComparisonResult, ComparisonStudyJob,
        ComparisonStudyResult, MAX_ASSUMPTION_SCENARIOS,
    },
    twin::SimulationResult,
};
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
/// Prepare a comparison only after both scenario anatomies pass the existing
/// retention projection rules. This is admission, not persistence or publication.
pub fn prepare_comparison(
    twin: &DigitalTwin,
    context: CaseContext,
    engine: &InterventionEngine<'_>,
    actions: &[Intervention],
) -> hemo_twin_state::twin::Result<ComparisonJob> {
    twin.prepare_comparison_validated(engine, actions, |baseline, candidate| {
        validate_revision_retention(baseline, context)?;
        validate_revision_retention(candidate, context)
    })
}

/// Check both shared anatomies against retention admission before any study
/// simulation is reserved. No scenario cases are stored or published.
pub fn prepare_comparison_study(
    twin: &DigitalTwin,
    context: CaseContext,
    engine: &InterventionEngine<'_>,
    actions: &[Intervention],
    scenarios: Vec<AssumptionScenario>,
) -> hemo_twin_state::twin::Result<ComparisonStudyJob> {
    twin.prepare_comparison_study_validated(engine, actions, scenarios, |baseline, candidate| {
        validate_revision_retention(baseline, context)?;
        validate_revision_retention(candidate, context)
    })
}

/// Two separately de-identified schema-2 cases. No durable pair association is
/// represented or published by this type.
pub struct ComparisonCases {
    pub baseline: DeidentifiedCase,
    pub candidate: DeidentifiedCase,
}

/// De-identified cases in input scenario order. Scenario names and study
/// summaries are intentionally excluded; neither this type nor its pairs are
/// stored or linked by a durable study identity.
pub struct ComparisonStudyCases {
    pub scenarios: Vec<ComparisonCases>,
}
impl ComparisonStudyCases {
    /// Assign a fresh private study identity and pair identities. This does not
    /// stage or publish the cases; retain the value for idempotent retries.
    pub fn into_study(
        self,
    ) -> std::result::Result<hemo_dataset::study::DeidentifiedStudy, hemo_dataset::StoreError> {
        let pairs = self
            .scenarios
            .into_iter()
            .map(ComparisonCases::into_pair)
            .collect::<std::result::Result<Vec<_>, _>>()?;
        hemo_dataset::study::DeidentifiedStudy::new(pairs)
    }
}

/// Project every scenario or return an error without returning partial cases.
/// Structural checks do not authenticate a caller-supplied study or its ranges.
pub fn project_comparison_study(
    study: &ComparisonStudyResult,
    context: CaseContext,
) -> Result<ComparisonStudyCases> {
    if study.scenarios.is_empty() || study.scenarios.len() > MAX_ASSUMPTION_SCENARIOS {
        return Err(Error::InvalidInput("comparison study scenario count"));
    }
    let first = &study.scenarios[0].comparison;
    let mut scenarios = Vec::with_capacity(study.scenarios.len());
    let mut ids = std::collections::BTreeSet::new();
    let mut twins = std::collections::HashSet::new();
    let mut runs = std::collections::HashSet::new();
    for scenario in &study.scenarios {
        let comparison = &scenario.comparison;
        if comparison.source_twin != first.source_twin
            || comparison.source_revision != first.source_revision
            || comparison.source_generation != first.source_generation
            || comparison.candidate_revision.id() != first.candidate_revision.id()
            || comparison.baseline.frames.len() != first.baseline.frames.len()
            || comparison
                .baseline
                .frames
                .iter()
                .zip(&first.baseline.frames)
                .any(|(a, b)| {
                    let (a, b) = (a.time_seconds, b.time_seconds);
                    !a.is_finite()
                        || !b.is_finite()
                        || (a - b).abs() > 1e-12 * a.abs().max(b.abs()).max(1.)
                })
        {
            return Err(Error::InvalidInput("comparison study scenario mismatch"));
        }
        if !twins.insert(comparison.baseline.twin_id)
            || !twins.insert(comparison.candidate.twin_id)
            || !runs.insert(comparison.baseline.run_id)
            || !runs.insert(comparison.candidate.run_id)
        {
            return Err(Error::InvalidInput(
                "comparison study scenario identity reused",
            ));
        }
        let cases = project_comparison(comparison, context)?;
        if !ids.insert(cases.baseline.id()) || !ids.insert(cases.candidate.id()) {
            return Err(Error::Numerical("comparison study case identity collision"));
        }
        scenarios.push(cases);
    }
    Ok(ComparisonStudyCases { scenarios })
}
impl ComparisonCases {
    /// Assign one fresh private pair identity to the two existing case IDs.
    /// The caller must keep this value for idempotent publication retries.
    pub fn into_pair(
        self,
    ) -> std::result::Result<hemo_dataset::comparison::DeidentifiedPair, hemo_dataset::StoreError>
    {
        hemo_dataset::comparison::DeidentifiedPair::new(self.baseline, self.candidate)
    }
}

/// Project both scenario results using the same disclosure and generalization
/// rules as a session. Checks are structural; callers must own the fresh result
/// and must not treat these checks as authentication of caller-supplied data.
pub fn project_comparison(
    comparison: &ComparisonResult,
    context: CaseContext,
) -> Result<ComparisonCases> {
    if comparison.baseline_revision.id() != comparison.source_revision
        || comparison.baseline.anatomy_revision != comparison.baseline_revision.id()
        || comparison.candidate.anatomy_revision != comparison.candidate_revision.id()
        || comparison.baseline.twin_id == comparison.candidate.twin_id
        || comparison.baseline.run_id == comparison.candidate.run_id
        || comparison.baseline.model_kind != comparison.candidate.model_kind
        || comparison.baseline.twin_id == comparison.source_twin
        || comparison.candidate.twin_id == comparison.source_twin
        || comparison.baseline_revision.root_id() != comparison.candidate_revision.root_id()
        || (comparison.candidate_revision.id() != comparison.source_revision
            && comparison.candidate_revision.parent_id() != Some(comparison.source_revision))
    {
        return Err(Error::InvalidInput("comparison scenario provenance"));
    }
    let a = &comparison.baseline.frames;
    let b = &comparison.candidate.frames;
    if a.len() < 2
        || a.len() != b.len()
        || !comparison.window_start_s.is_finite()
        || !comparison.window_end_s.is_finite()
        || a[0].time_seconds != comparison.window_start_s
        || a.last().expect("nonempty").time_seconds != comparison.window_end_s
        || comparison.window_end_s <= comparison.window_start_s
        || a.iter().zip(b).any(|(x, y)| {
            let (x, y) = (x.time_seconds, y.time_seconds);
            !x.is_finite() || !y.is_finite() || (x - y).abs() > 1e-12 * x.abs().max(y.abs()).max(1.)
        })
    {
        return Err(Error::InvalidInput("comparison observation window"));
    }
    let baseline = project_case(
        &comparison.baseline_revision,
        Some(&comparison.baseline),
        context,
    )?;
    let candidate = project_case(
        &comparison.candidate_revision,
        Some(&comparison.candidate),
        context,
    )?;
    if baseline.id() == candidate.id() {
        return Err(Error::Numerical("comparison case identity collision"));
    }
    Ok(ComparisonCases {
        baseline,
        candidate,
    })
}

pub fn project(twin: &DigitalTwin, context: CaseContext) -> Result<DeidentifiedCase> {
    let anatomy = twin.active_revision();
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
    }
    project_case(anatomy, twin.latest_result().map(|r| r.as_ref()), context)
}

fn project_case(
    anatomy: &AnatomyRevision,
    result: Option<&SimulationResult>,
    context: CaseContext,
) -> Result<DeidentifiedCase> {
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
    if let Some(result) = result {
        if result.anatomy_revision != anatomy.id() || result.frames.len() < 2 {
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
