//! Bounded fixed-reference mortar finite-strain circulation runs.
use super::*;

/// Accepted finite-strain run with its original conservation and work ledger.
pub struct HyperelasticMortarRun<'body, 'mesh> {
    pub(super) fsi: tetra_p2_fsi::HyperelasticStep<'body, 'mesh>,
    pub(super) circulation: Circulation,
    pub(super) steps: Vec<RunStep>,
    pub(super) usage: RunUsage,
    pub(super) retry_reservations: RunUsage,
    pub(super) mortar_usage: MortarRunUsage,
    pub(super) initial_circuit: f64,
    pub(super) initial_fluid: f64,
    pub(super) budget: RunBudget,
    pub(super) interface_definition: MortarDefinition,
    pub(super) ports: Vec<Port>,
    pub(super) source_profile: SourceProfile,
}

impl<'body, 'mesh> HyperelasticMortarRun<'body, 'mesh> {
    pub fn fsi(&self) -> &tetra_p2_fsi::HyperelasticStep<'body, 'mesh> {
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
    /// Worst-case work reserved for unsuccessful owned continuation attempts.
    pub fn retry_reservations(&self) -> RunUsage {
        self.retry_reservations
    }
    /// Conservative mortar work admitted or reserved for failed attempts.
    pub fn mortar_usage(&self) -> MortarRunUsage {
        self.mortar_usage
    }
    pub fn budget(&self) -> RunBudget {
        self.budget
    }
    pub fn initial_volumes_m3(&self) -> (f64, f64) {
        (self.initial_circuit, self.initial_fluid)
    }
    pub fn commit(self) -> (tetra_p2_fsi::HyperelasticStep<'body, 'mesh>, Circulation) {
        (self.fsi, self.circulation)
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
    interface_definition: MortarDefinition,
    ports: Vec<Port>,
    source_profile: SourceProfile,
}

/// Run prescribed finite-strain fixed-reference mortar steps transactionally.
/// The caller supplies consistent structural force histories. Work limits bound
/// admitted solver work, not construction, allocation or wall-clock time.
#[allow(clippy::too_many_arguments)]
pub fn run_hyperelastic_mortar<'body, 'mesh>(
    initial: HyperelasticMortarOld<'_, 'body, 'mesh>,
    inputs: &[Inputs<'_>],
    options: &Options,
    mortar: MortarCirculationOptions,
    step_budget: AdvanceBudget,
    run_budget: RunBudget,
    maximum_mortar_work: u64,
    cancelled: impl Fn() -> bool,
) -> Result<HyperelasticMortarRun<'body, 'mesh>> {
    run_hyperelastic_mortar_observed(
        initial,
        inputs,
        options,
        mortar,
        step_budget,
        run_budget,
        maximum_mortar_work,
        |_, _, _| Ok(()),
        cancelled,
    )
    .map(|(run, _)| run)
}

/// Observe validated endpoints only. Observer side effects cannot be rolled
/// back if a later step, observer, or cancellation causes the run to fail.
#[allow(clippy::too_many_arguments)]
pub fn run_hyperelastic_mortar_observed<'body, 'mesh, T>(
    initial: HyperelasticMortarOld<'_, 'body, 'mesh>,
    inputs: &[Inputs<'_>],
    options: &Options,
    mortar: MortarCirculationOptions,
    step_budget: AdvanceBudget,
    run_budget: RunBudget,
    maximum_mortar_work: u64,
    observe: impl FnMut(
        &tetra_p2_fsi::HyperelasticStep<'body, 'mesh>,
        &Circulation,
        &RunStep,
    ) -> Result<T>,
    cancelled: impl Fn() -> bool,
) -> Result<(HyperelasticMortarRun<'body, 'mesh>, Vec<T>)> {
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
        interface_definition: initial.interface.definition(),
        ports: options.ports.clone(),
        source_profile: options.source_profile,
    };
    advance(
        initial,
        inputs,
        options,
        mortar,
        step_budget,
        context,
        observe,
        cancelled,
    )
}

/// Continue from an accepted run without resetting its work or volume limits.
/// A failed borrowed continuation leaves `previous` unchanged and does not
/// charge work. Use an owned attempt to retain conservative retry reservations.
pub fn continue_hyperelastic_mortar_run<'body, 'mesh>(
    previous: &HyperelasticMortarRun<'body, 'mesh>,
    interface: &CoplanarMortar<'_>,
    inputs: &[Inputs<'_>],
    options: &Options,
    mortar: MortarCirculationOptions,
    step_budget: AdvanceBudget,
    cancelled: impl Fn() -> bool,
) -> Result<HyperelasticMortarRun<'body, 'mesh>> {
    continue_hyperelastic_mortar_run_observed(
        previous,
        interface,
        inputs,
        options,
        mortar,
        step_budget,
        |_, _, _| Ok(()),
        cancelled,
    )
    .map(|(run, _)| run)
}

/// Continue and collect observations for the newly accepted endpoints only.
#[allow(clippy::too_many_arguments)]
pub fn continue_hyperelastic_mortar_run_observed<'body, 'mesh, T>(
    previous: &HyperelasticMortarRun<'body, 'mesh>,
    interface: &CoplanarMortar<'_>,
    inputs: &[Inputs<'_>],
    options: &Options,
    mortar: MortarCirculationOptions,
    step_budget: AdvanceBudget,
    observe: impl FnMut(
        &tetra_p2_fsi::HyperelasticStep<'body, 'mesh>,
        &Circulation,
        &RunStep,
    ) -> Result<T>,
    cancelled: impl Fn() -> bool,
) -> Result<(HyperelasticMortarRun<'body, 'mesh>, Vec<T>)> {
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if interface.definition() != previous.interface_definition
        || !std::ptr::eq(
            interface.overlap().transfer.structural_mesh(),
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
    if inputs.first().is_some_and(|first| {
        !same_offsets(
            previous.fsi.endpoint_port_traction_offsets_pa(),
            first.port_traction_offsets.map(|o| o.old_pa),
        )
    }) {
        return Err(Error::InvalidInput("FSI circulation traction history"));
    }
    let model = previous.fsi.endpoint_model(&cancelled)?;
    let fluid = previous.fsi.bind_fluid(&model)?;
    let old = HyperelasticMortarOld {
        interface,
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
        interface_definition: previous.interface_definition.clone(),
        ports: previous.ports.clone(),
        source_profile: previous.source_profile,
    };
    advance(
        old,
        inputs,
        options,
        mortar,
        step_budget,
        context,
        observe,
        cancelled,
    )
}

/// An owned attempt either advances or returns the unchanged physical endpoint.
/// Rejections after admission retain a worst-case reservation, not measured work.
pub enum HyperelasticMortarContinuationAttempt<'body, 'mesh, T> {
    Advanced {
        run: HyperelasticMortarRun<'body, 'mesh>,
        observations: Vec<T>,
    },
    Rejected {
        run: HyperelasticMortarRun<'body, 'mesh>,
        error: Error,
        reservation_charged: bool,
    },
}

/// Attempt one continuation with conservative work reserved on failure.
/// Observer side effects are the caller's responsibility.
#[allow(clippy::too_many_arguments)]
pub fn attempt_continue_hyperelastic_mortar_observed<'body, 'mesh, T>(
    mut previous: HyperelasticMortarRun<'body, 'mesh>,
    interface: &CoplanarMortar<'_>,
    input: Inputs<'_>,
    options: &Options,
    mortar: MortarCirculationOptions,
    step_budget: AdvanceBudget,
    observe: impl FnMut(
        &tetra_p2_fsi::HyperelasticStep<'body, 'mesh>,
        &Circulation,
        &RunStep,
    ) -> Result<T>,
    cancelled: impl Fn() -> bool,
) -> HyperelasticMortarContinuationAttempt<'body, 'mesh, T> {
    let preflight = (|| {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        if previous.steps.len() >= previous.budget.maximum_steps {
            return Err(Error::ResourceLimit("FSI circulation run steps"));
        }
        let reservation = reserve_retry(options, step_budget)?;
        let total = add_usage(
            add_usage(previous.usage, previous.retry_reservations)?,
            reservation,
        )?;
        ensure_usage_within(previous.budget, total)?;
        let per = tetra_p2_fsi::mortar_work_bound(interface, options.fsi.maximum_iterations)?;
        let mortar_reservation = mortar_work_bound(
            interface,
            options.fsi.maximum_iterations,
            options.maximum_fsi_evaluations,
        )?;
        if per > mortar.fsi.maximum_total_mortar_work
            || mortar_reservation > mortar.maximum_total_mortar_work
        {
            return Err(Error::ResourceLimit("FSI circulation mortar work"));
        }
        let ledger = previous.mortar_usage;
        let total_mortar = ledger
            .admitted_work
            .checked_add(ledger.retry_reserved_work)
            .and_then(|v| v.checked_add(mortar_reservation))
            .ok_or(Error::ResourceLimit("FSI circulation run mortar work"))?;
        if total_mortar > ledger.maximum_work {
            return Err(Error::ResourceLimit("FSI circulation run mortar work"));
        }
        Ok((reservation, mortar_reservation))
    })();
    let (reservation, mortar_reservation) = match preflight {
        Ok(value) => value,
        Err(error) => {
            return HyperelasticMortarContinuationAttempt::Rejected {
                run: previous,
                error,
                reservation_charged: false,
            };
        }
    };
    match continue_hyperelastic_mortar_run_observed(
        &previous,
        interface,
        &[input],
        options,
        mortar,
        step_budget,
        observe,
        cancelled,
    ) {
        Ok((run, observations)) => {
            HyperelasticMortarContinuationAttempt::Advanced { run, observations }
        }
        Err(error) => {
            // The preflight checked this exact addition.
            previous.retry_reservations = add_usage(previous.retry_reservations, reservation)
                .expect("retry reservation was preflight checked");
            previous.mortar_usage.retry_reserved_work = previous
                .mortar_usage
                .retry_reserved_work
                .checked_add(mortar_reservation)
                .expect("mortar reservation was preflight checked");
            HyperelasticMortarContinuationAttempt::Rejected {
                run: previous,
                error,
                reservation_charged: true,
            }
        }
    }
}

/// Attempt one continuation without endpoint observations.
pub fn attempt_continue_hyperelastic_mortar<'body, 'mesh>(
    previous: HyperelasticMortarRun<'body, 'mesh>,
    interface: &CoplanarMortar<'_>,
    input: Inputs<'_>,
    options: &Options,
    mortar: MortarCirculationOptions,
    step_budget: AdvanceBudget,
    cancelled: impl Fn() -> bool,
) -> HyperelasticMortarContinuationAttempt<'body, 'mesh, ()> {
    attempt_continue_hyperelastic_mortar_observed(
        previous,
        interface,
        input,
        options,
        mortar,
        step_budget,
        |_, _, _| Ok(()),
        cancelled,
    )
}

#[allow(clippy::too_many_arguments)]
fn bounded_trial<'body, 'mesh>(
    old: HyperelasticMortarOld<'_, 'body, 'mesh>,
    input: Inputs<'_>,
    options: &Options,
    mortar: MortarCirculationOptions,
    step_budget: AdvanceBudget,
    budget: RunBudget,
    usage: &mut RunUsage,
    mortar_usage: &mut MortarRunUsage,
    cancelled: &impl Fn() -> bool,
) -> Result<HyperelasticTrial<'body, 'mesh>> {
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
    let per_mortar =
        tetra_p2_fsi::mortar_work_bound(old.interface, options.fsi.maximum_iterations)?;
    if per_mortar > mortar.fsi.maximum_total_mortar_work {
        return Err(Error::ResourceLimit("FSI circulation mortar work"));
    }
    let remaining_mortar = mortar_usage
        .maximum_work
        .checked_sub(mortar_usage.retry_reserved_work)
        .and_then(|n| n.checked_sub(mortar_usage.admitted_work))
        .ok_or(Error::ResourceLimit("FSI circulation run mortar work"))?;
    let room = (remaining_mortar / per_mortar).min(mortar.maximum_total_mortar_work / per_mortar);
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
    let trial = trial_hyperelastic_mortar(
        old,
        input,
        &bounded,
        mortar,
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
    let available = mortar_usage
        .maximum_work
        .checked_sub(mortar_usage.retry_reserved_work)
        .ok_or(Error::ResourceLimit("FSI circulation run mortar work"))?;
    mortar_usage.admitted_work = charged_add(
        mortar_usage.admitted_work,
        per_mortar,
        trial.fsi_evaluations,
        available,
    )?;
    Ok(trial)
}

#[allow(clippy::too_many_arguments)]
fn advance<'body, 'mesh, T>(
    initial: HyperelasticMortarOld<'_, 'body, 'mesh>,
    inputs: &[Inputs<'_>],
    options: &Options,
    mortar: MortarCirculationOptions,
    step_budget: AdvanceBudget,
    context: Context,
    mut observe: impl FnMut(
        &tetra_p2_fsi::HyperelasticStep<'body, 'mesh>,
        &Circulation,
        &RunStep,
    ) -> Result<T>,
    cancelled: impl Fn() -> bool,
) -> Result<(HyperelasticMortarRun<'body, 'mesh>, Vec<T>)> {
    let Context {
        initial_circuit,
        initial_fluid,
        mut usage,
        retry_reservations,
        mut mortar_usage,
        mut records,
        budget,
        interface_definition,
        ports,
        source_profile,
    } = context;
    if cancelled() {
        return Err(Error::Cancelled);
    }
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
    if records
        .len()
        .checked_add(inputs.len())
        .is_none_or(|n| n > budget.maximum_steps)
    {
        return Err(Error::ResourceLimit("FSI circulation run steps"));
    }
    let interface = initial.interface;
    let available_budget = budget_after_reservations(budget, retry_reservations)?;
    let mut observations = Vec::with_capacity(inputs.len());
    let mut state: Option<(tetra_p2_fsi::HyperelasticStep<'body, 'mesh>, Circulation)> = None;
    for &input in inputs {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let trial = match &state {
            None => bounded_trial(
                initial,
                input,
                options,
                mortar,
                step_budget,
                available_budget,
                &mut usage,
                &mut mortar_usage,
                &cancelled,
            )?,
            Some((fsi, circulation)) => {
                if !same_offsets(
                    fsi.endpoint_port_traction_offsets_pa(),
                    input.port_traction_offsets.map(|o| o.old_pa),
                ) {
                    return Err(Error::InvalidInput("FSI circulation traction history"));
                }
                let model = fsi.endpoint_model(&cancelled)?;
                let fluid = fsi.bind_fluid(&model)?;
                let old = HyperelasticMortarOld {
                    interface,
                    fluid: &fluid,
                    solid: fsi.solid(),
                    circulation,
                    face_pressure_pa: fsi.endpoint_port_pressure_pa(),
                };
                bounded_trial(
                    old,
                    input,
                    options,
                    mortar,
                    step_budget,
                    available_budget,
                    &mut usage,
                    &mut mortar_usage,
                    &cancelled,
                )?
            }
        };
        let volume = (trial.circulation().total_volume().value - initial_circuit)
            + (volume_with_cancel(trial.fsi().endpoint_mesh(), &cancelled)? - initial_fluid);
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
        observations.push(observe(trial.fsi(), trial.circulation(), &record)?);
        records.push(record);
        state = Some(trial.commit());
    }
    if cancelled() {
        return Err(Error::Cancelled);
    }
    let (fsi, circulation) = state.ok_or(Error::InvalidInput("FSI circulation empty run"))?;
    Ok((
        HyperelasticMortarRun {
            fsi,
            circulation,
            steps: records,
            usage,
            retry_reservations,
            mortar_usage,
            initial_circuit,
            initial_fluid,
            budget,
            interface_definition,
            ports,
            source_profile,
        },
        observations,
    ))
}
