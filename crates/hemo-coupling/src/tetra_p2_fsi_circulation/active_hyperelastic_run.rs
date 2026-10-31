//! Bounded matching-interface active FSI/circulation runs.
use super::*;

/// A physical endpoint and prescribed cellwise stress for one run step.
#[derive(Clone, Copy)]
pub struct ActiveRunInput<'a> {
    pub coupling: Inputs<'a>,
    pub next_tension_pa: &'a [f64],
}

/// A completed run, with cumulative volume and conservative work accounting.
pub struct ActiveHyperelasticRun<'body, 'mesh> {
    fsi: tetra_p2_fsi::ActiveHyperelasticStep<'body, 'mesh>,
    circulation: Circulation,
    steps: Vec<RunStep>,
    usage: RunUsage,
    budget: RunBudget,
    initial_circuit: f64,
    initial_fluid: f64,
}
impl<'body, 'mesh> ActiveHyperelasticRun<'body, 'mesh> {
    pub fn fsi(&self) -> &tetra_p2_fsi::ActiveHyperelasticStep<'body, 'mesh> {
        &self.fsi
    }
    pub fn circulation(&self) -> &Circulation {
        &self.circulation
    }
    pub fn steps(&self) -> &[RunStep] {
        &self.steps
    }
    pub fn usage(&self) -> RunUsage {
        self.usage
    }
    pub fn budget(&self) -> RunBudget {
        self.budget
    }
    pub fn initial_volumes_m3(&self) -> (f64, f64) {
        (self.initial_circuit, self.initial_fluid)
    }
    pub fn commit(
        self,
    ) -> (
        tetra_p2_fsi::ActiveHyperelasticStep<'body, 'mesh>,
        Circulation,
    ) {
        (self.fsi, self.circulation)
    }
}

fn bounded_trial<'body, 'mesh>(
    old: ActiveHyperelasticOld<'_, 'body, 'mesh>,
    entry: ActiveRunInput<'_>,
    options: &Options,
    step_budget: AdvanceBudget,
    budget: RunBudget,
    usage: &mut RunUsage,
    cancelled: &impl Fn() -> bool,
) -> Result<ActiveHyperelasticTrial<'body, 'mesh>> {
    let mut allowed = options
        .maximum_fsi_evaluations
        .min(
            budget
                .maximum_fsi_evaluations
                .saturating_sub(usage.fsi_evaluations),
        )
        .min(
            budget
                .maximum_network_evaluations
                .saturating_sub(usage.network_evaluations),
        );
    for (per, used, limit) in [
        (
            options.fsi.maximum_sparse_work,
            usage.admitted_sparse_work,
            budget.maximum_sparse_work,
        ),
        (
            options.fsi.maximum_structural_cell_applications,
            usage.admitted_structural_cell_applications,
            budget.maximum_structural_cell_applications,
        ),
        (
            options.fsi.maximum_harmonic_cell_applications,
            usage.admitted_harmonic_cell_applications,
            budget.maximum_harmonic_cell_applications,
        ),
        (
            options.fsi.maximum_total_jacobian_subintervals,
            usage.admitted_jacobian_subintervals,
            budget.maximum_jacobian_subintervals,
        ),
    ] {
        if per == 0 {
            return Err(Error::InvalidInput("FSI circulation run work limits"));
        }
        allowed =
            allowed.min(usize::try_from(limit.saturating_sub(used) / per).unwrap_or(usize::MAX));
    }
    let remaining_steps = step_budget.maximum_steps.min(
        budget
            .maximum_network_steps
            .saturating_sub(usage.network_steps),
    );
    let remaining_attempts = step_budget.maximum_attempts.min(
        budget
            .maximum_network_attempts
            .saturating_sub(usage.network_attempts),
    );
    if allowed == 0 || remaining_steps == 0 || remaining_attempts == 0 {
        return Err(Error::ResourceLimit("FSI circulation run budget"));
    }
    let mut bounded = options.clone();
    bounded.maximum_fsi_evaluations = allowed;
    bounded.coupling.maximum_network_evaluations =
        bounded.coupling.maximum_network_evaluations.min(
            budget
                .maximum_network_evaluations
                .saturating_sub(usage.network_evaluations),
        );
    let trial = trial_active_hyperelastic(
        old,
        entry.coupling,
        entry.next_tension_pa,
        &bounded,
        AdvanceBudget {
            maximum_steps: remaining_steps,
            maximum_attempts: remaining_attempts,
        },
        cancelled,
    )?;
    usage.fsi_evaluations = usage
        .fsi_evaluations
        .checked_add(trial.fsi_evaluations)
        .ok_or(Error::ResourceLimit("FSI circulation run budget"))?;
    usage.network_evaluations = usage
        .network_evaluations
        .checked_add(trial.network_evaluations)
        .ok_or(Error::ResourceLimit("FSI circulation run budget"))?;
    usage.network_steps = usage
        .network_steps
        .checked_add(trial.network_steps)
        .ok_or(Error::ResourceLimit("FSI circulation run budget"))?;
    usage.network_attempts = usage
        .network_attempts
        .checked_add(trial.network_attempts)
        .ok_or(Error::ResourceLimit("FSI circulation run budget"))?;
    usage.admitted_sparse_work = charged_add(
        usage.admitted_sparse_work,
        options.fsi.maximum_sparse_work,
        trial.fsi_evaluations,
        budget.maximum_sparse_work,
    )?;
    usage.admitted_structural_cell_applications = charged_add(
        usage.admitted_structural_cell_applications,
        options.fsi.maximum_structural_cell_applications,
        trial.fsi_evaluations,
        budget.maximum_structural_cell_applications,
    )?;
    usage.admitted_harmonic_cell_applications = charged_add(
        usage.admitted_harmonic_cell_applications,
        options.fsi.maximum_harmonic_cell_applications,
        trial.fsi_evaluations,
        budget.maximum_harmonic_cell_applications,
    )?;
    usage.admitted_jacobian_subintervals = charged_add(
        usage.admitted_jacobian_subintervals,
        options.fsi.maximum_total_jacobian_subintervals,
        trial.fsi_evaluations,
        budget.maximum_jacobian_subintervals,
    )?;
    Ok(trial)
}

/// Run prescribed active steps with a cumulative work and volume budget.
/// On failure no physical endpoint is returned. Observations already emitted
/// by the callback cannot be rolled back.
pub fn run_active_hyperelastic_observed<'body, 'mesh, T>(
    initial: ActiveHyperelasticOld<'_, 'body, 'mesh>,
    inputs: &[ActiveRunInput<'_>],
    options: &Options,
    step_budget: AdvanceBudget,
    run_budget: RunBudget,
    mut observe: impl FnMut(
        &tetra_p2_fsi::ActiveHyperelasticStep<'body, 'mesh>,
        &Circulation,
        &RunStep,
    ) -> Result<T>,
    cancelled: impl Fn() -> bool,
) -> Result<(ActiveHyperelasticRun<'body, 'mesh>, Vec<T>)> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if inputs.is_empty()
        || run_budget.maximum_steps == 0
        || run_budget.maximum_steps > 4096
        || !(1..=256).contains(&options.maximum_fsi_evaluations)
        || !(1..=512).contains(&options.coupling.maximum_network_evaluations)
        || !run_budget.maximum_cumulative_volume_error_m3.is_finite()
        || run_budget.maximum_cumulative_volume_error_m3 <= 0.
    {
        return Err(Error::InvalidInput(
            "active FSI circulation run steps or tolerance",
        ));
    }
    if inputs.len() > run_budget.maximum_steps {
        return Err(Error::ResourceLimit("active FSI circulation run steps"));
    }
    let initial_circuit = initial.circulation.total_volume().value;
    let initial_fluid = volume_with_cancel(initial.fluid.model().mesh(), &cancelled)?;
    if !initial_circuit.is_finite() {
        return Err(Error::Numerical("active FSI circulation run volume"));
    }
    let interface = initial.interface;
    let mut usage = RunUsage::default();
    let mut records = Vec::with_capacity(inputs.len());
    let mut observations = Vec::with_capacity(inputs.len());
    let mut state: Option<(
        tetra_p2_fsi::ActiveHyperelasticStep<'body, 'mesh>,
        Circulation,
    )> = None;
    for &entry in inputs {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let input = entry.coupling;
        let trial = match &state {
            None => bounded_trial(
                initial,
                entry,
                options,
                step_budget,
                run_budget,
                &mut usage,
                &cancelled,
            )?,
            Some((fsi, circulation)) => {
                if !same_offsets(
                    fsi.endpoint_port_traction_offsets_pa(),
                    input.port_traction_offsets.map(|o| o.old_pa),
                ) {
                    return Err(Error::InvalidInput(
                        "active FSI circulation traction history",
                    ));
                }
                let model = fsi.endpoint_model(&cancelled)?;
                let fluid = fsi.bind_fluid(&model)?;
                let old = ActiveHyperelasticOld {
                    interface,
                    fluid: &fluid,
                    solid: fsi.solid(),
                    circulation,
                    face_pressure_pa: fsi.endpoint_port_pressure_pa(),
                };
                bounded_trial(
                    old,
                    entry,
                    options,
                    step_budget,
                    run_budget,
                    &mut usage,
                    &cancelled,
                )?
            }
        };
        let volume = (trial.circulation().total_volume().value - initial_circuit)
            + (volume_with_cancel(trial.fsi().endpoint_mesh(), &cancelled)? - initial_fluid);
        if !volume.is_finite() || volume.abs() > run_budget.maximum_cumulative_volume_error_m3 {
            return Err(Error::Numerical("active FSI circulation cumulative volume"));
        }
        let record = RunStep {
            time_s: trial.fsi().solid().time_s(),
            dt_s: input.dt_s,
            port_pressures_pa: trial.port_pressures_pa.clone(),
            port_relative_volumes_m3: trial.port_relative_volumes_m3.clone(),
            port_source_start_m3_s: trial.port_source_start_m3_s.clone(),
            port_source_end_m3_s: trial.port_source_end_m3_s.clone(),
            maximum_pressure_residual_pa: trial.maximum_pressure_residual_pa,
            circuit_source_residual_m3: trial.circuit_source_residual_m3,
            total_volume_change_m3: trial.total_volume_change_m3,
            cumulative_volume_change_m3: volume,
            fsi_evaluations: trial.fsi_evaluations,
            pressure_nonlinear_backtracks: trial.pressure_nonlinear_backtracks,
            network_evaluations: trial.network_evaluations,
            network_steps: trial.network_steps,
            network_attempts: trial.network_attempts,
            fsi: *trial.fsi().diagnostics(),
            network: trial.network.clone(),
        };
        observations.push(observe(trial.fsi(), trial.circulation(), &record)?);
        records.push(record);
        state = Some(trial.commit());
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    let (fsi, circulation) =
        state.ok_or(Error::InvalidInput("active FSI circulation empty run"))?;
    Ok((
        ActiveHyperelasticRun {
            fsi,
            circulation,
            steps: records,
            usage,
            budget: run_budget,
            initial_circuit,
            initial_fluid,
        },
        observations,
    ))
}

/// Run without retaining observations.
pub fn run_active_hyperelastic<'body, 'mesh>(
    initial: ActiveHyperelasticOld<'_, 'body, 'mesh>,
    inputs: &[ActiveRunInput<'_>],
    options: &Options,
    step_budget: AdvanceBudget,
    run_budget: RunBudget,
    cancelled: impl Fn() -> bool,
) -> Result<ActiveHyperelasticRun<'body, 'mesh>> {
    run_active_hyperelastic_observed(
        initial,
        inputs,
        options,
        step_budget,
        run_budget,
        |_, _, _| Ok(()),
        cancelled,
    )
    .map(|(run, _)| run)
}
