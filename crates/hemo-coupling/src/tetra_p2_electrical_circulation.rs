//! Experimental one-way electrical → active wall → FSI/circulation step.
//!
//! The electrical model uses the undeformed reference mesh. This module does
//! not implement mechanoelectric feedback, calibrated excitation–contraction
//! dynamics, or a clinically validated heart model.
use crate::{
    Circulation, tetra_p2_fsi,
    tetra_p2_fsi_circulation::{
        self, ActiveHyperelasticOld, ActiveHyperelasticTrial, Inputs, Options,
    },
};
use hemo_core::{Error, Result};
use hemo_electrophysiology::{Model as ElectricalModel, State as ElectricalState};
use hemo_solver_1d::network::AdvanceBudget;
use std::ptr;

/// Explicit substep and work bounds and the heuristic activation pulse.
#[derive(Clone, Copy, Debug)]
pub struct ElectricalOptions {
    pub substeps: usize,
    pub maximum_cell_applications: usize,
    pub pulse_duration_s: f64,
    pub peak_tension_pa: f64,
}

/// Electrical participant and its stimulus, held constant during one FSI step.
pub struct ElectricalInputs<'a, 'e, 'em> {
    pub model: &'e ElectricalModel<'em>,
    pub old: &'a ElectricalState<'e, 'em>,
    pub applied_per_s: &'a [f64],
    pub options: ElectricalOptions,
}

/// Candidate for all domains. Dropping it leaves every old state unchanged.
pub struct Trial<'e, 'em, 'body, 'mesh> {
    electrical: ElectricalState<'e, 'em>,
    coupled: ActiveHyperelasticTrial<'body, 'mesh>,
}

impl<'e, 'em, 'body, 'mesh> Trial<'e, 'em, 'body, 'mesh> {
    pub fn electrical(&self) -> &ElectricalState<'e, 'em> {
        &self.electrical
    }
    pub fn coupled(&self) -> &ActiveHyperelasticTrial<'body, 'mesh> {
        &self.coupled
    }
    pub fn commit(
        self,
    ) -> (
        ElectricalState<'e, 'em>,
        tetra_p2_fsi::ActiveHyperelasticStep<'body, 'mesh>,
        Circulation,
    ) {
        let (fsi, circulation) = self.coupled.commit();
        (self.electrical, fsi, circulation)
    }
}

/// Advance electrical state with a stimulus held constant over the FSI step,
/// then pressure-match using the resulting endpoint tension. The pulse is
/// evaluated on the electrical reference mesh and is fixed across FSI probes.
/// A single immutable options value must be used consistently across steps;
/// this transient interface does not authenticate checkpoint provenance.
pub fn trial<'s, 'e, 'em, 'body, 'mesh>(
    electrical_inputs: ElectricalInputs<'_, 'e, 'em>,
    old: ActiveHyperelasticOld<'s, 'body, 'mesh>,
    inputs: Inputs<'s>,
    options: &Options,
    budget: AdvanceBudget,
    cancelled: impl Fn() -> bool,
) -> Result<Trial<'e, 'em, 'body, 'mesh>> {
    let ElectricalInputs {
        model: electrical,
        old: old_electrical,
        applied_per_s,
        options: electrical_options,
    } = electrical_inputs;
    if cancelled() {
        return Err(Error::Cancelled);
    }
    if !ptr::eq(electrical.mesh(), old.solid.body().mesh()) {
        return Err(Error::InvalidInput(
            "electrical and solid reference mesh mismatch",
        ));
    }
    if !(1..=10_000).contains(&electrical_options.substeps)
        || electrical_options.maximum_cell_applications == 0
        || !inputs.dt_s.is_finite()
        || inputs.dt_s <= 0.0
    {
        return Err(Error::InvalidInput("electrical coupling work or step"));
    }
    // Include the old and new per-cell tension projections as well as the
    // diffusion passes. Model construction and FSI work have separate budgets.
    let passes = electrical_options
        .substeps
        .checked_add(2)
        .ok_or(Error::ResourceLimit("electrical coupling work"))?;
    let work = electrical
        .mesh()
        .cells()
        .len()
        .checked_mul(passes)
        .ok_or(Error::ResourceLimit("electrical coupling work"))?;
    if work > electrical_options.maximum_cell_applications {
        return Err(Error::ResourceLimit("electrical coupling work"));
    }
    let time = old.solid.time_s();
    let tolerance = 1e-14_f64.max(time.abs() * 1e-12);
    if !time.is_finite() || (old_electrical.time_s() - time).abs() > tolerance {
        return Err(Error::InvalidInput("electrical and FSI time mismatch"));
    }
    let prior_tension = electrical.cell_tension_pa(
        old_electrical,
        electrical_options.pulse_duration_s,
        electrical_options.peak_tension_pa,
    )?;
    if prior_tension != old.solid.tension_pa() {
        return Err(Error::InvalidInput(
            "electrical and solid prior tension mismatch",
        ));
    }
    let final_time = old_electrical.time_s() + inputs.dt_s;
    if !final_time.is_finite() || final_time <= old_electrical.time_s() {
        return Err(Error::InvalidInput("electrical coupling endpoint time"));
    }
    let substep = inputs.dt_s / electrical_options.substeps as f64;
    if !substep.is_finite() || substep <= 0.0 || substep > electrical.diffusion_step_limit_s() {
        return Err(Error::InvalidInput("electrical coupling substep"));
    }
    let mut next = old_electrical.clone();
    for i in 0..electrical_options.substeps {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let dt = if i + 1 == electrical_options.substeps {
            final_time - next.time_s()
        } else {
            substep
        };
        next = electrical.step(&next, dt, applied_per_s, &cancelled)?;
    }
    let tension = electrical.cell_tension_pa(
        &next,
        electrical_options.pulse_duration_s,
        electrical_options.peak_tension_pa,
    )?;
    let coupled = tetra_p2_fsi_circulation::trial_active_hyperelastic(
        old, inputs, &tension, options, budget, &cancelled,
    )?;
    if (next.time_s() - coupled.fsi().solid().time_s()).abs() > tolerance {
        return Err(Error::Numerical(
            "electrical and FSI endpoint time mismatch",
        ));
    }
    Ok(Trial {
        electrical: next,
        coupled,
    })
}
