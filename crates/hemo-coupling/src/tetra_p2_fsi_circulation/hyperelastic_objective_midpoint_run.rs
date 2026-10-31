//! Finite-strain objective-midpoint circulation runs and bounded retries.
use super::*;

/// A completed objective run. Its interface history borrows the original
/// objective operator and is retained with the physical endpoint.
pub struct HyperelasticObjectiveMidpointRun<'i, 'body, 'mesh> {
    pub(super) fsi: tetra_p2_fsi::HyperelasticStep<'body, 'mesh>,
    pub(super) circulation: Circulation,
    pub(super) interface: tetra_p2_fsi::HyperelasticObjectiveMidpointHistory<'i, 'i>,
    pub(super) steps: Vec<RunStep>,
    pub(super) usage: RunUsage,
    pub(super) retry_reservations: RunUsage,
    pub(super) mortar_usage: MortarRunUsage,
    pub(super) initial_circuit: f64,
    pub(super) initial_fluid: f64,
    pub(super) budget: RunBudget,
    pub(super) ports: Vec<Port>,
    pub(super) source_profile: SourceProfile,
}
impl<'i, 'body, 'mesh> HyperelasticObjectiveMidpointRun<'i, 'body, 'mesh> {
    pub fn fsi(&self) -> &tetra_p2_fsi::HyperelasticStep<'body, 'mesh> {
        &self.fsi
    }
    pub fn circulation(&self) -> &Circulation {
        &self.circulation
    }
    pub fn interface(&self) -> &tetra_p2_fsi::HyperelasticObjectiveMidpointHistory<'i, 'i> {
        &self.interface
    }
    pub fn steps(&self) -> &[RunStep] {
        &self.steps
    }
    pub fn usage(&self) -> RunUsage {
        self.usage
    }
    pub fn retry_reservations(&self) -> RunUsage {
        self.retry_reservations
    }
    pub fn mortar_usage(&self) -> MortarRunUsage {
        self.mortar_usage
    }
    pub fn initial_volumes_m3(&self) -> (f64, f64) {
        (self.initial_circuit, self.initial_fluid)
    }
    pub fn commit(
        self,
    ) -> (
        tetra_p2_fsi::HyperelasticStep<'body, 'mesh>,
        Circulation,
        tetra_p2_fsi::HyperelasticObjectiveMidpointHistory<'i, 'i>,
    ) {
        (self.fsi, self.circulation, self.interface)
    }
}

struct Context {
    initial_circuit: f64,
    initial_fluid: f64,
    usage: RunUsage,
    retry_reservations: RunUsage,
    mortar_usage: MortarRunUsage,
    records: Vec<RunStep>,
    budget: RunBudget,
    ports: Vec<Port>,
    source_profile: SourceProfile,
}

/// Advance an objective-interface run with a whole-run mortar work cap.
/// Initial states are unchanged on error. Finite-strain midpoint run checkpoints are not yet supported.
#[allow(clippy::too_many_arguments)]
pub fn run_hyperelastic_objective_midpoint<'i, 'body, 'mesh>(
    initial: HyperelasticObjectiveMidpointOld<'i, '_, 'body, 'mesh>,
    inputs: &[Inputs<'_>],
    options: &Options,
    limits: ObjectiveMidpointCirculationOptions,
    step_budget: AdvanceBudget,
    run_budget: RunBudget,
    maximum_mortar_work: u64,
    cancelled: impl Fn() -> bool,
) -> Result<HyperelasticObjectiveMidpointRun<'i, 'body, 'mesh>> {
    run_hyperelastic_objective_midpoint_observed(
        initial,
        inputs,
        options,
        limits,
        step_budget,
        run_budget,
        maximum_mortar_work,
        |_, _, _, _| Ok(()),
        cancelled,
    )
    .map(|(run, _)| run)
}

/// Collect one caller-defined observation for each accepted endpoint. Rejected
/// pressure probes are never observed. On any error no run or observation list
/// is returned, while external side effects of the observer cannot be undone.
/// The run step limit bounds observation count, not size or computation cost.
#[allow(clippy::too_many_arguments)]
pub fn run_hyperelastic_objective_midpoint_observed<'i, 'body, 'mesh, T>(
    initial: HyperelasticObjectiveMidpointOld<'i, '_, 'body, 'mesh>,
    inputs: &[Inputs<'_>],
    options: &Options,
    limits: ObjectiveMidpointCirculationOptions,
    step_budget: AdvanceBudget,
    run_budget: RunBudget,
    maximum_mortar_work: u64,
    observe: impl FnMut(
        &tetra_p2_fsi::HyperelasticStep<'body, 'mesh>,
        &Circulation,
        &tetra_p2_fsi::HyperelasticObjectiveMidpointHistory<'i, 'i>,
        &RunStep,
    ) -> Result<T>,
    cancelled: impl Fn() -> bool,
) -> Result<(HyperelasticObjectiveMidpointRun<'i, 'body, 'mesh>, Vec<T>)> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if maximum_mortar_work == 0 {
        return Err(Error::InvalidInput("FSI circulation run mortar work"));
    }
    let initial_circuit = initial.circulation.total_volume().value;
    let initial_fluid = volume_with_cancel(initial.fluid.model().mesh(), &cancelled)?;
    if !initial_circuit.is_finite() {
        return Err(Error::Numerical("FSI circulation run volume"));
    }
    let context = Context {
        initial_circuit,
        initial_fluid,
        usage: RunUsage::default(),
        retry_reservations: RunUsage::default(),
        mortar_usage: MortarRunUsage {
            maximum_work: maximum_mortar_work,
            admitted_work: 0,
            retry_reserved_work: 0,
        },
        records: Vec::new(),
        budget: run_budget,
        ports: options.ports.clone(),
        source_profile: options.source_profile,
    };
    advance(
        initial,
        inputs,
        options,
        limits,
        step_budget,
        context,
        observe,
        cancelled,
    )
}

/// Continue without resetting the original volume baseline or work limits.
/// The original run stays usable if this call fails. The same operator,
/// ports and source profile are required.
pub fn continue_hyperelastic_objective_midpoint_run<'i, 'body, 'mesh>(
    previous: &HyperelasticObjectiveMidpointRun<'i, 'body, 'mesh>,
    interface: &'i ObjectiveMortar<'i>,
    inputs: &[Inputs<'_>],
    options: &Options,
    limits: ObjectiveMidpointCirculationOptions,
    step_budget: AdvanceBudget,
    cancelled: impl Fn() -> bool,
) -> Result<HyperelasticObjectiveMidpointRun<'i, 'body, 'mesh>> {
    continue_hyperelastic_objective_midpoint_run_observed(
        previous,
        interface,
        inputs,
        options,
        limits,
        step_budget,
        |_, _, _, _| Ok(()),
        cancelled,
    )
    .map(|(run, _)| run)
}

/// Continue an objective run and collect observations only for newly accepted
/// endpoints. A failure leaves the original run unchanged; observer side
/// effects remain the caller's responsibility.
#[allow(clippy::too_many_arguments)]
pub fn continue_hyperelastic_objective_midpoint_run_observed<'i, 'body, 'mesh, T>(
    previous: &HyperelasticObjectiveMidpointRun<'i, 'body, 'mesh>,
    interface: &'i ObjectiveMortar<'i>,
    inputs: &[Inputs<'_>],
    options: &Options,
    limits: ObjectiveMidpointCirculationOptions,
    step_budget: AdvanceBudget,
    observe: impl FnMut(
        &tetra_p2_fsi::HyperelasticStep<'body, 'mesh>,
        &Circulation,
        &tetra_p2_fsi::HyperelasticObjectiveMidpointHistory<'i, 'i>,
        &RunStep,
    ) -> Result<T>,
    cancelled: impl Fn() -> bool,
) -> Result<(HyperelasticObjectiveMidpointRun<'i, 'body, 'mesh>, Vec<T>)> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if !previous.interface.step().belongs_to(interface)
        || !std::ptr::eq(
            interface.base().overlap().transfer.structural_mesh(),
            previous.fsi.solid().body().mesh(),
        )
        || options.source_profile != previous.source_profile
        || options.ports.len() != previous.ports.len()
        || options
            .ports
            .iter()
            .zip(&previous.ports)
            .any(|(a, b)| a.compartment != b.compartment || a.faces != b.faces)
    {
        return Err(Error::InvalidInput(
            "FSI circulation continuation definition",
        ));
    }
    if let Some(first) = inputs.first() {
        if !same_offsets(
            previous.fsi.endpoint_port_traction_offsets_pa(),
            first.port_traction_offsets.map(|o| o.old_pa),
        ) {
            return Err(Error::InvalidInput("FSI circulation traction history"));
        }
    }
    let model = previous.fsi.endpoint_model(&cancelled)?;
    let fluid = previous.fsi.bind_fluid(&model)?;
    let initial = HyperelasticObjectiveMidpointOld {
        interface,
        previous: Some(&previous.interface),
        fluid: &fluid,
        solid: previous.fsi.solid(),
        circulation: &previous.circulation,
        face_pressure_pa: previous.fsi.endpoint_port_pressure_pa(),
    };
    let context = Context {
        initial_circuit: previous.initial_circuit,
        initial_fluid: previous.initial_fluid,
        usage: previous.usage,
        retry_reservations: previous.retry_reservations,
        mortar_usage: previous.mortar_usage,
        records: previous.steps.clone(),
        budget: previous.budget,
        ports: previous.ports.clone(),
        source_profile: previous.source_profile,
    };
    advance(
        initial,
        inputs,
        options,
        limits,
        step_budget,
        context,
        observe,
        cancelled,
    )
}

#[allow(clippy::too_many_arguments)]
fn bounded_objective_trial<'i, 'body, 'mesh>(
    old: HyperelasticObjectiveMidpointOld<'i, '_, 'body, 'mesh>,
    input: Inputs<'_>,
    options: &Options,
    limits: ObjectiveMidpointCirculationOptions,
    step_budget: AdvanceBudget,
    budget: RunBudget,
    usage: &mut RunUsage,
    mortar_usage: &mut MortarRunUsage,
    cancelled: &impl Fn() -> bool,
) -> Result<HyperelasticObjectiveMidpointTrial<'i, 'body, 'mesh>> {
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
    let per_mortar = tetra_p2_fsi::objective_midpoint_mortar_work_bound(
        old.interface,
        options.fsi.maximum_iterations,
        limits.step,
        limits.force,
    )?;
    if per_mortar > limits.fsi.maximum_total_mortar_work {
        return Err(Error::ResourceLimit("FSI circulation mortar work"));
    }
    let remaining_mortar = mortar_usage
        .maximum_work
        .checked_sub(mortar_usage.retry_reserved_work)
        .and_then(|n| n.checked_sub(mortar_usage.admitted_work))
        .ok_or(Error::ResourceLimit("FSI circulation run mortar work"))?;
    let room = (remaining_mortar / per_mortar).min(limits.maximum_total_mortar_work / per_mortar);
    allowed = allowed.min(usize::try_from(room).unwrap_or(usize::MAX));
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
    let trial = trial_hyperelastic_objective_midpoint(
        old,
        input,
        &bounded,
        limits,
        AdvanceBudget {
            maximum_steps: remaining_steps,
            maximum_attempts: remaining_attempts,
        },
        cancelled,
    )?;
    usage.fsi_evaluations = usage
        .fsi_evaluations
        .checked_add(trial.trial.fsi_evaluations)
        .ok_or(Error::ResourceLimit("FSI circulation run budget"))?;
    usage.network_evaluations = usage
        .network_evaluations
        .checked_add(trial.trial.network_evaluations)
        .ok_or(Error::ResourceLimit("FSI circulation run budget"))?;
    usage.network_steps = usage
        .network_steps
        .checked_add(trial.trial.network_steps)
        .ok_or(Error::ResourceLimit("FSI circulation run budget"))?;
    usage.network_attempts = usage
        .network_attempts
        .checked_add(trial.trial.network_attempts)
        .ok_or(Error::ResourceLimit("FSI circulation run budget"))?;
    usage.admitted_sparse_work = charged_add(
        usage.admitted_sparse_work,
        options.fsi.maximum_sparse_work,
        trial.trial.fsi_evaluations,
        budget.maximum_sparse_work,
    )?;
    usage.admitted_structural_cell_applications = charged_add(
        usage.admitted_structural_cell_applications,
        options.fsi.maximum_structural_cell_applications,
        trial.trial.fsi_evaluations,
        budget.maximum_structural_cell_applications,
    )?;
    usage.admitted_harmonic_cell_applications = charged_add(
        usage.admitted_harmonic_cell_applications,
        options.fsi.maximum_harmonic_cell_applications,
        trial.trial.fsi_evaluations,
        budget.maximum_harmonic_cell_applications,
    )?;
    usage.admitted_jacobian_subintervals = charged_add(
        usage.admitted_jacobian_subintervals,
        options.fsi.maximum_total_jacobian_subintervals,
        trial.trial.fsi_evaluations,
        budget.maximum_jacobian_subintervals,
    )?;
    let available = mortar_usage
        .maximum_work
        .checked_sub(mortar_usage.retry_reserved_work)
        .ok_or(Error::ResourceLimit("FSI circulation run mortar work"))?;
    mortar_usage.admitted_work = charged_add(
        mortar_usage.admitted_work,
        per_mortar,
        trial.trial.fsi_evaluations,
        available,
    )?;
    Ok(trial)
}

#[allow(clippy::too_many_arguments)]
fn advance<'i, 'body, 'mesh, T>(
    initial: HyperelasticObjectiveMidpointOld<'i, '_, 'body, 'mesh>,
    inputs: &[Inputs<'_>],
    options: &Options,
    limits: ObjectiveMidpointCirculationOptions,
    step_budget: AdvanceBudget,
    mut context: Context,
    mut observe: impl FnMut(
        &tetra_p2_fsi::HyperelasticStep<'body, 'mesh>,
        &Circulation,
        &tetra_p2_fsi::HyperelasticObjectiveMidpointHistory<'i, 'i>,
        &RunStep,
    ) -> Result<T>,
    cancelled: impl Fn() -> bool,
) -> Result<(HyperelasticObjectiveMidpointRun<'i, 'body, 'mesh>, Vec<T>)> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    let budget = context.budget;
    if inputs.is_empty()
        || budget.maximum_steps == 0
        || budget.maximum_steps > 4096
        || !(1..=256).contains(&options.maximum_fsi_evaluations)
        || !(1..=512).contains(&options.coupling.maximum_network_evaluations)
        || !budget.maximum_cumulative_volume_error_m3.is_finite()
        || budget.maximum_cumulative_volume_error_m3 <= 0.
    {
        return Err(Error::InvalidInput(
            "FSI circulation run steps or tolerance",
        ));
    }
    if context
        .records
        .len()
        .checked_add(inputs.len())
        .is_none_or(|n| n > budget.maximum_steps)
    {
        return Err(Error::ResourceLimit("FSI circulation run steps"));
    }
    let available = budget_after_reservations(budget, context.retry_reservations)?;
    let interface = initial.interface;
    let mut state: Option<(
        tetra_p2_fsi::HyperelasticStep<'body, 'mesh>,
        Circulation,
        tetra_p2_fsi::HyperelasticObjectiveMidpointHistory<'i, 'i>,
    )> = None;
    let mut mortar = context.mortar_usage;
    let mut observations = Vec::with_capacity(inputs.len());
    for &input in inputs {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let result = match &state {
            None => bounded_objective_trial(
                initial,
                input,
                options,
                limits,
                step_budget,
                available,
                &mut context.usage,
                &mut mortar,
                &cancelled,
            )?,
            Some((fsi, circulation, prior)) => {
                if !same_offsets(
                    fsi.endpoint_port_traction_offsets_pa(),
                    input.port_traction_offsets.map(|o| o.old_pa),
                ) {
                    return Err(Error::InvalidInput("FSI circulation traction history"));
                }
                let model = fsi.endpoint_model(&cancelled)?;
                let fluid = fsi.bind_fluid(&model)?;
                let old = HyperelasticObjectiveMidpointOld {
                    interface,
                    previous: Some(prior),
                    fluid: &fluid,
                    solid: fsi.solid(),
                    circulation,
                    face_pressure_pa: fsi.endpoint_port_pressure_pa(),
                };
                bounded_objective_trial(
                    old,
                    input,
                    options,
                    limits,
                    step_budget,
                    available,
                    &mut context.usage,
                    &mut mortar,
                    &cancelled,
                )?
            }
        };
        let HyperelasticObjectiveMidpointTrial {
            trial,
            history: objective,
        } = result;
        let volume = (trial.circulation().total_volume().value - context.initial_circuit)
            + (volume_with_cancel(trial.fsi().endpoint_mesh(), &cancelled)?
                - context.initial_fluid);
        if !volume.is_finite() || volume.abs() > budget.maximum_cumulative_volume_error_m3 {
            return Err(Error::Numerical("FSI circulation cumulative volume"));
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
        observations.push(observe(
            trial.fsi(),
            trial.circulation(),
            &objective,
            &record,
        )?);
        context.records.push(record);
        let (fsi, circulation) = trial.commit();
        state = Some((fsi, circulation, objective));
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    let (fsi, circulation, interface) =
        state.ok_or(Error::InvalidInput("FSI circulation empty run"))?;
    Ok((
        HyperelasticObjectiveMidpointRun {
            fsi,
            circulation,
            interface,
            steps: context.records,
            usage: context.usage,
            retry_reservations: context.retry_reservations,
            mortar_usage: mortar,
            initial_circuit: context.initial_circuit,
            initial_fluid: context.initial_fluid,
            budget,
            ports: context.ports,
            source_profile: context.source_profile,
        },
        observations,
    ))
}

/// An owned continuation attempt preserves the physical endpoint on rejection.
pub enum HyperelasticObjectiveMidpointContinuationAttempt<'i, 'body, 'mesh> {
    Advanced(HyperelasticObjectiveMidpointRun<'i, 'body, 'mesh>),
    Rejected {
        run: HyperelasticObjectiveMidpointRun<'i, 'body, 'mesh>,
        error: Error,
        reservation_charged: bool,
    },
}

/// Reserve worst-case work before attempting one continuation. Rejected calls
/// after preflight charge both ordinary and mortar retry reservations.
#[allow(clippy::too_many_arguments)]
pub fn attempt_continue_hyperelastic_objective_midpoint<'i, 'body, 'mesh>(
    previous: HyperelasticObjectiveMidpointRun<'i, 'body, 'mesh>,
    interface: &'i ObjectiveMortar<'i>,
    input: Inputs<'_>,
    options: &Options,
    limits: ObjectiveMidpointCirculationOptions,
    step_budget: AdvanceBudget,
    cancelled: impl Fn() -> bool,
) -> HyperelasticObjectiveMidpointContinuationAttempt<'i, 'body, 'mesh> {
    match attempt_continue_hyperelastic_objective_midpoint_observed(
        previous,
        interface,
        input,
        options,
        limits,
        step_budget,
        |_, _, _, _| Ok(()),
        cancelled,
    ) {
        HyperelasticObjectiveMidpointContinuationObserved::Advanced { run, .. } => {
            HyperelasticObjectiveMidpointContinuationAttempt::Advanced(run)
        }
        HyperelasticObjectiveMidpointContinuationObserved::Rejected {
            run,
            error,
            reservation_charged,
        } => HyperelasticObjectiveMidpointContinuationAttempt::Rejected {
            run,
            error,
            reservation_charged,
        },
    }
}

/// Result of an observed continuation; a rejected attempt returns the original
/// physical state and its charged or uncharged retry ledger.
pub enum HyperelasticObjectiveMidpointContinuationObserved<'i, 'body, 'mesh, T> {
    Advanced {
        run: HyperelasticObjectiveMidpointRun<'i, 'body, 'mesh>,
        observations: Vec<T>,
    },
    Rejected {
        run: HyperelasticObjectiveMidpointRun<'i, 'body, 'mesh>,
        error: Error,
        reservation_charged: bool,
    },
}

/// Attempt one observed continuation with worst-case retry reservations.
/// An observer error after preflight is a rejection and charges the full
/// reservation. External observer side effects cannot be rolled back.
#[allow(clippy::too_many_arguments)]
pub fn attempt_continue_hyperelastic_objective_midpoint_observed<'i, 'body, 'mesh, T>(
    mut previous: HyperelasticObjectiveMidpointRun<'i, 'body, 'mesh>,
    interface: &'i ObjectiveMortar<'i>,
    input: Inputs<'_>,
    options: &Options,
    limits: ObjectiveMidpointCirculationOptions,
    step_budget: AdvanceBudget,
    observe: impl FnMut(
        &tetra_p2_fsi::HyperelasticStep<'body, 'mesh>,
        &Circulation,
        &tetra_p2_fsi::HyperelasticObjectiveMidpointHistory<'i, 'i>,
        &RunStep,
    ) -> Result<T>,
    cancelled: impl Fn() -> bool,
) -> HyperelasticObjectiveMidpointContinuationObserved<'i, 'body, 'mesh, T> {
    let preflight = (|| {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        if previous.steps.len() >= previous.budget.maximum_steps {
            return Err(Error::ResourceLimit("FSI circulation run steps"));
        }
        let reservation = reserve_retry(options, step_budget)?;
        ensure_usage_within(
            previous.budget,
            add_usage(
                add_usage(previous.usage, previous.retry_reservations)?,
                reservation,
            )?,
        )?;
        let per = tetra_p2_fsi::objective_midpoint_mortar_work_bound(
            interface,
            options.fsi.maximum_iterations,
            limits.step,
            limits.force,
        )?;
        let total = objective_midpoint_mortar_work_bound(
            interface,
            options.fsi.maximum_iterations,
            limits.step,
            limits.force,
            options.maximum_fsi_evaluations,
        )?;
        if per > limits.fsi.maximum_total_mortar_work || total > limits.maximum_total_mortar_work {
            return Err(Error::ResourceLimit("FSI circulation mortar work"));
        }
        let ledger = previous.mortar_usage;
        if ledger
            .admitted_work
            .checked_add(ledger.retry_reserved_work)
            .and_then(|v| v.checked_add(total))
            .is_none_or(|v| v > ledger.maximum_work)
        {
            return Err(Error::ResourceLimit("FSI circulation run mortar work"));
        }
        Ok((reservation, total))
    })();
    let (reservation, mortar) = match preflight {
        Ok(v) => v,
        Err(error) => {
            return HyperelasticObjectiveMidpointContinuationObserved::Rejected {
                run: previous,
                error,
                reservation_charged: false,
            };
        }
    };
    match continue_hyperelastic_objective_midpoint_run_observed(
        &previous,
        interface,
        &[input],
        options,
        limits,
        step_budget,
        observe,
        cancelled,
    ) {
        Ok((run, observations)) => {
            HyperelasticObjectiveMidpointContinuationObserved::Advanced { run, observations }
        }
        Err(error) => {
            previous.retry_reservations = add_usage(previous.retry_reservations, reservation)
                .expect("preflight checked reservation");
            previous.mortar_usage.retry_reserved_work = previous
                .mortar_usage
                .retry_reserved_work
                .checked_add(mortar)
                .expect("preflight checked mortar reservation");
            HyperelasticObjectiveMidpointContinuationObserved::Rejected {
                run: previous,
                error,
                reservation_charged: true,
            }
        }
    }
}
