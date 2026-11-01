//! Explicit Beeler–Reuter cell kinetics with tetrahedral tissue diffusion.
//!
//! The voltage field is in mV, the tissue clock in seconds, and the inward
//! stimulus is in µA/mm². The cell model is historical and uncalibrated for
//! human patients. This is not software for medical decisions.
use crate::{Model as DiffusionModel, Reactivation, State as DiffusionState, beeler_reuter};
use hemo_core::{Error, Result};
use std::ptr;

/// Per-step work bounds; excludes construction and caller-owned work.
#[derive(Clone, Copy, Debug)]
pub struct WorkLimits {
    pub maximum_nodal_updates: usize,
    pub maximum_cell_applications: usize,
}

/// Tissue model bound to an existing diffusion-only model.
pub struct Model<'a, 'm> {
    diffusion: &'a DiffusionModel<'m>,
    variant: beeler_reuter::EquationVariant,
}

/// Immutable, model-bound candidate with synchronized ionic and voltage fields.
#[derive(Clone)]
pub struct State<'t, 'a, 'm> {
    model: &'t Model<'a, 'm>,
    electrical: DiffusionState<'a, 'm>,
    cells: Vec<beeler_reuter::State>,
}

impl<'a, 'm> Model<'a, 'm> {
    /// The supplied diffusion model must not also enable FitzHugh–Nagumo kinetics.
    pub fn new(diffusion: &'a DiffusionModel<'m>) -> Result<Self> {
        Self::new_with_variant(diffusion, beeler_reuter::EquationVariant::Cellml)
    }

    /// Select the cell gate-rate convention explicitly; tissue remains experimental.
    pub fn new_with_variant(
        diffusion: &'a DiffusionModel<'m>,
        variant: beeler_reuter::EquationVariant,
    ) -> Result<Self> {
        if diffusion.reaction.is_some() {
            return Err(Error::InvalidInput(
                "Beeler–Reuter tissue reaction conflict",
            ));
        }
        Ok(Self { diffusion, variant })
    }

    /// Project a piecewise-constant current density per tetrahedron to nodal
    /// rates using the same lumped volumes as the diffusion model. This
    /// preserves the discrete volume integral, subject to floating-point error.
    pub fn project_cell_stimulus(
        &self,
        cell_stimulus_ua_mm2: &[f64],
        maximum_cell_applications: usize,
        cancelled: impl Fn() -> bool,
    ) -> Result<Vec<f64>> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let mesh = self.diffusion.mesh();
        if maximum_cell_applications == 0
            || cell_stimulus_ua_mm2.len() != mesh.cells().len()
            || cell_stimulus_ua_mm2.iter().any(|x| !x.is_finite())
        {
            return Err(Error::InvalidInput("Beeler–Reuter cell stimulus"));
        }
        if mesh.cells().len() > maximum_cell_applications {
            return Err(Error::ResourceLimit(
                "Beeler–Reuter stimulus projection work",
            ));
        }
        let mut projected = vec![0.0; mesh.vertices_m().len()];
        for (i, ((ids, geometry), source)) in mesh
            .cells()
            .iter()
            .zip(mesh.cell_geometry())
            .zip(cell_stimulus_ua_mm2)
            .enumerate()
        {
            if i % 1024 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            let load = geometry.volume_m3() * source / 4.0;
            if !load.is_finite() {
                return Err(Error::Numerical("Beeler–Reuter stimulus projection"));
            }
            for id in ids {
                projected[*id as usize] += load;
            }
        }
        for (i, (value, mass)) in projected
            .iter_mut()
            .zip(self.diffusion.lumped_volumes_m3())
            .enumerate()
        {
            if i % 4096 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            *value /= mass;
            if !value.is_finite() {
                return Err(Error::Numerical("Beeler–Reuter stimulus projection"));
            }
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(projected)
    }

    /// Voltage and gate initial values are supplied per mesh vertex. Activation
    /// threshold and optional reset are expressed in mV; refractory time is s.
    pub fn initial_state<'t>(
        &'t self,
        cells: &[beeler_reuter::State],
        threshold_mv: f64,
        reactivation: Option<Reactivation>,
        cancelled: impl Fn() -> bool,
    ) -> Result<State<'t, 'a, 'm>> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        if cells.len() != self.diffusion.mesh().vertices_m().len() {
            return Err(Error::InvalidInput("Beeler–Reuter tissue initial length"));
        }
        let mut voltage = Vec::with_capacity(cells.len());
        for (i, cell) in cells.iter().enumerate() {
            if i % 1024 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            beeler_reuter::rates_with_variant(*cell, 0.0, self.variant)?;
            voltage.push(cell.voltage_mv);
        }
        let recovery = vec![0.0; cells.len()];
        let electrical = match reactivation {
            Some(r) => {
                self.diffusion
                    .initial_state_repeating(&voltage, &recovery, threshold_mv, r)?
            }
            None => self
                .diffusion
                .initial_state(&voltage, &recovery, threshold_mv)?,
        };
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(State {
            model: self,
            electrical,
            cells: cells.to_vec(),
        })
    }

    /// Return one Euler candidate with stimulus held constant through the step.
    /// The caller must choose and refine dt for ionic kinetics; the existing
    /// diffusion-only bound is necessary but not sufficient for stability.
    pub fn step<'t>(
        &'t self,
        old: &State<'t, 'a, 'm>,
        dt_s: f64,
        stimulus_ua_mm2: &[f64],
        limits: WorkLimits,
        cancelled: impl Fn() -> bool,
    ) -> Result<State<'t, 'a, 'm>> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        if !ptr::eq(old.model, self)
            || !dt_s.is_finite()
            || dt_s <= 0.0
            || dt_s > self.diffusion.diffusion_step_limit_s()
            || stimulus_ua_mm2.len() != old.cells.len()
            || limits.maximum_nodal_updates == 0
            || limits.maximum_cell_applications == 0
        {
            return Err(Error::InvalidInput("Beeler–Reuter tissue step"));
        }
        if old.cells.len() > limits.maximum_nodal_updates
            || self.diffusion.mesh().cells().len() > limits.maximum_cell_applications
        {
            return Err(Error::ResourceLimit("Beeler–Reuter tissue work"));
        }
        let dt_ms = 1000.0 * dt_s;
        if !dt_ms.is_finite() || dt_ms <= 0.0 {
            return Err(Error::InvalidInput("Beeler–Reuter tissue time conversion"));
        }
        let mut source_mv_per_s = Vec::with_capacity(old.cells.len());
        let mut cells = Vec::with_capacity(old.cells.len());
        for (i, (&cell, &stimulus)) in old.cells.iter().zip(stimulus_ua_mm2).enumerate() {
            if i % 1024 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            if cell.voltage_mv != old.electrical.voltage()[i] {
                return Err(Error::InvalidInput("Beeler–Reuter tissue voltage mismatch"));
            }
            let rates = beeler_reuter::rates_with_variant(cell, stimulus, self.variant)?;
            source_mv_per_s.push(1000.0 * rates.0[0]);
            cells.push(beeler_reuter::step_with_rates(cell, dt_ms, rates)?);
        }
        let electrical =
            self.diffusion
                .step(&old.electrical, dt_s, &source_mv_per_s, &cancelled)?;
        for (i, (cell, &voltage)) in cells.iter_mut().zip(electrical.voltage()).enumerate() {
            if i % 1024 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            cell.voltage_mv = voltage;
            cell.validate()
                .map_err(|_| Error::Numerical("Beeler–Reuter tissue state"))?;
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(State {
            model: self,
            electrical,
            cells,
        })
    }
}

impl State<'_, '_, '_> {
    pub fn time_s(&self) -> f64 {
        self.electrical.time_s()
    }
    pub fn electrical(&self) -> &DiffusionState<'_, '_> {
        &self.electrical
    }
    pub fn cells(&self) -> &[beeler_reuter::State] {
        &self.cells
    }
}
