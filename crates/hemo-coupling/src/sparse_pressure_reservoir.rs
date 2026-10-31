//! Experimental staggered coupling of compact pressure nodes to 0D reservoirs.
//! No anatomical, general 3D, energy-conserving, or clinical validity is implied.
use hemo_core::{Error, Result, Volume, uom::si::volume::cubic_meter};
use hemo_solver_0d::circuit::{Compartment, PressureLaw};
use hemo_solver_3d::voxel::sparse::pressure::{
    Acceptance, PortPressure, PressureState, StepExchange,
};

pub mod circulation;

const MAX_STEPS: usize = 2048;
const MAX_PROBE_UPDATES: usize = 500_000_000;
const MAX_PORT_SAMPLES: usize = 1_000_000;

#[derive(Debug, Clone, Copy)]
pub struct Reservoir {
    pub port_id: u32,
    pub compartment: Compartment,
    pub volume: Volume,
}

#[derive(Debug, Clone, Copy)]
pub struct Limits {
    pub pressure_tolerance_pa: f64,
    pub probe_mass_tolerance_kg: f64,
    pub global_relative_mass_tolerance: f64,
    pub maximum_relative_collision_source: Option<f64>,
    pub solver: Acceptance,
}
impl Limits {
    fn validate(self) -> Result<()> {
        if !self.pressure_tolerance_pa.is_finite()
            || self.pressure_tolerance_pa <= 0.
            || !self.probe_mass_tolerance_kg.is_finite()
            || self.probe_mass_tolerance_kg <= 0.
            || !self.global_relative_mass_tolerance.is_finite()
            || !(0. ..=0.1).contains(&self.global_relative_mass_tolerance)
            || self
                .maximum_relative_collision_source
                .is_some_and(|x| !x.is_finite() || !(0. ..=0.1).contains(&x))
            || !self.solver.maximum_mach.is_finite()
            || !(0. ..=0.15).contains(&self.solver.maximum_mach)
            || !self
                .solver
                .maximum_relative_mass_balance_residual
                .is_finite()
            || !(0. ..=0.1).contains(&self.solver.maximum_relative_mass_balance_residual)
        {
            return Err(Error::InvalidInput("sparse reservoir limits"));
        }
        Ok(())
    }
}

#[derive(Debug, Clone)]
pub struct State {
    flow: PressureState,
    reservoirs: Vec<Reservoir>,
    reference_interior_mass_kg: f64,
    absolute_collision_mass_kg: f64,
    committed: bool,
}

#[derive(Debug, Clone)]
pub struct Step {
    pub exchange: StepExchange,
    pub reservoir_pressures_pa: Vec<PortPressure>,
    pub reservoir_volumes_m3: Vec<f64>,
    pub probe_transfer_max_difference_kg: f64,
    pub pressure_residual_pa: f64,
    pub global_mass_residual_kg: f64,
    pub pressure_transfer_work_j: f64,
}

#[derive(Debug)]
pub struct Trial {
    state: State,
    steps: Vec<Step>,
}
impl Trial {
    pub fn steps(&self) -> &[Step] {
        &self.steps
    }
    pub fn commit(mut self) -> State {
        self.state.committed = true;
        self.state
    }
}

#[derive(Debug)]
pub struct Failure {
    pub cause: Error,
    /// Completed trial steps are discarded, not committed progress.
    pub completed_steps: usize,
}
impl std::fmt::Display for Failure {
    fn fmt(&self, f: &mut std::fmt::Formatter<'_>) -> std::fmt::Result {
        write!(
            f,
            "{} after {} discarded coupled steps",
            self.cause, self.completed_steps
        )
    }
}
impl std::error::Error for Failure {}

fn pressure(reservoir: Reservoir, time_s: f64) -> Result<f64> {
    if !reservoir.volume.value.is_finite()
        || reservoir.volume.value <= 0.
        || !reservoir.compartment.unstressed_volume.value.is_finite()
        || reservoir.compartment.unstressed_volume.value < 0.
    {
        return Err(Error::InvalidInput("sparse reservoir volume"));
    }
    match reservoir.compartment.pressure_law {
        PressureLaw::Vascular {
            reference_pressure, ..
        } if reference_pressure.value.is_finite() => {}
        _ => {
            return Err(Error::InvalidInput(
                "sparse reservoir requires vascular compliance",
            ));
        }
    }
    let p = reservoir
        .compartment
        .pressure_pa(time_s, reservoir.volume.value);
    if !p.is_finite() {
        return Err(Error::Numerical("sparse reservoir pressure"));
    }
    Ok(p)
}

impl State {
    /// A fresh accounting window. The committed solver's pressure nodes must
    /// match the supplied reservoir pressures at its current time.
    pub fn new(
        flow: PressureState,
        mut reservoirs: Vec<Reservoir>,
        initial_pressure_tolerance_pa: f64,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        if !flow.is_committed()
            || !initial_pressure_tolerance_pa.is_finite()
            || initial_pressure_tolerance_pa <= 0.
        {
            return Err(Error::InvalidInput("sparse reservoir initial state"));
        }
        reservoirs.sort_unstable_by_key(|r| r.port_id);
        if reservoirs.len() != flow.domain().port_ids().len()
            || !reservoirs
                .iter()
                .map(|r| r.port_id)
                .eq(flow.domain().port_ids().iter().copied())
        {
            return Err(Error::InvalidInput("sparse reservoir port bindings"));
        }
        let time = flow.sparse().time_s();
        let targets: Vec<_> = reservoirs
            .iter()
            .map(|&r| {
                Ok(PortPressure {
                    port_id: r.port_id,
                    gauge_pa: pressure(r, time)?,
                })
            })
            .collect::<Result<_>>()?;
        let cfg = flow.sparse().domain().config();
        let scale = cfg.density_kg_m3 * (cfg.spacing_m / cfg.timestep_s).powi(2) / 3.;
        if !scale.is_finite()
            || scale <= 0.
            || targets
                .iter()
                .any(|p| !(-0.1..=0.1).contains(&(p.gauge_pa / scale)))
        {
            return Err(Error::InvalidInput(
                "sparse reservoir target outside solver range",
            ));
        }
        if flow.boundary_pressure_residual_pa(&targets, &cancelled)? > initial_pressure_tolerance_pa
        {
            return Err(Error::InvalidInput(
                "sparse reservoir initial pressure mismatch",
            ));
        }
        let mass = flow.interior_mass_kg()?;
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(Self {
            flow,
            reservoirs,
            reference_interior_mass_kg: mass,
            absolute_collision_mass_kg: 0.,
            committed: true,
        })
    }
    pub fn flow(&self) -> &PressureState {
        &self.flow
    }
    pub fn reservoirs(&self) -> &[Reservoir] {
        &self.reservoirs
    }
    pub fn relative_absolute_collision_source(&self) -> f64 {
        self.absolute_collision_mass_kg / self.reference_interior_mass_kg
    }

    /// The callback receives the number of completed, still-discardable steps.
    /// Two solver trials are run from the same committed state per step.
    pub fn trial_cpu(
        &self,
        steps: usize,
        limits: Limits,
        cancelled: impl Fn(usize) -> bool,
    ) -> std::result::Result<Trial, Failure> {
        let fail = |cause, completed_steps| Failure {
            cause,
            completed_steps,
        };
        if !self.committed {
            return Err(fail(
                Error::InvalidInput("sparse reservoir staged state"),
                0,
            ));
        }
        limits.validate().map_err(|e| fail(e, 0))?;
        if steps == 0
            || steps > MAX_STEPS
            || self
                .flow
                .sparse()
                .domain()
                .fluid_cells()
                .checked_mul(steps)
                .and_then(|x| x.checked_mul(2))
                .is_none_or(|x| x > MAX_PROBE_UPDATES)
            || self
                .reservoirs
                .len()
                .checked_mul(steps)
                .is_none_or(|x| x > MAX_PORT_SAMPLES)
        {
            return Err(fail(Error::ResourceLimit("sparse reservoir work"), 0));
        }
        if limits
            .maximum_relative_collision_source
            .is_some_and(|x| self.relative_absolute_collision_source() > x)
        {
            return Err(fail(
                Error::Numerical("sparse reservoir collision budget"),
                0,
            ));
        }
        let mut state = self.clone();
        let mut records = Vec::with_capacity(steps);
        for k in 0..steps {
            if cancelled(k) {
                return Err(fail(Error::Cancelled, k));
            }
            let (next, record) = state
                .one_step(limits, || cancelled(k))
                .map_err(|e| fail(e, k))?;
            state = next;
            records.push(record);
        }
        if cancelled(steps) {
            return Err(fail(Error::Cancelled, steps));
        }
        state.committed = false;
        Ok(Trial {
            state,
            steps: records,
        })
    }

    fn one_step(&self, limits: Limits, cancelled: impl Fn() -> bool) -> Result<(State, Step)> {
        let old_time = self.flow.sparse().time_s();
        let cfg = self.flow.sparse().domain().config();
        let density = cfg.density_kg_m3;
        let initial: Vec<_> = self
            .reservoirs
            .iter()
            .map(|&r| {
                Ok(PortPressure {
                    port_id: r.port_id,
                    gauge_pa: pressure(r, old_time)?,
                })
            })
            .collect::<Result<_>>()?;
        let probe = self
            .flow
            .trial_cpu(&[initial], &cancelled)
            .map_err(|e| e.cause)?;
        let probe_exchange = probe.diagnostics().exchanges[0].clone();
        probe.commit(limits.solver)?;
        let mut predicted = self.reservoirs.clone();
        for (r, x) in predicted.iter_mut().zip(&probe_exchange.ports) {
            if r.port_id != x.port_id {
                return Err(Error::InvalidInput("sparse reservoir transfer port"));
            }
            r.volume = Volume::new::<cubic_meter>(r.volume.value + x.outward_mass_kg / density);
        }
        let next_step = self
            .flow
            .sparse()
            .steps()
            .checked_add(1)
            .ok_or(Error::ResourceLimit("sparse reservoir steps"))?;
        let next_time = next_step as f64 * cfg.timestep_s;
        if !next_time.is_finite() || next_time <= old_time {
            return Err(Error::Numerical("sparse reservoir time"));
        }
        let targets: Vec<_> = predicted
            .iter()
            .map(|&r| {
                Ok(PortPressure {
                    port_id: r.port_id,
                    gauge_pa: pressure(r, next_time)?,
                })
            })
            .collect::<Result<_>>()?;
        let trial = self
            .flow
            .trial_cpu(std::slice::from_ref(&targets), &cancelled)
            .map_err(|e| e.cause)?;
        let diagnostics = trial.diagnostics().clone();
        let exchange = diagnostics.exchanges[0].clone();
        let mut maximum_difference = 0f64;
        let mut updated = self.reservoirs.clone();
        for ((r, a), b) in updated
            .iter_mut()
            .zip(&exchange.ports)
            .zip(&probe_exchange.ports)
        {
            if r.port_id != a.port_id || a.port_id != b.port_id {
                return Err(Error::InvalidInput("sparse reservoir transfer port"));
            }
            maximum_difference =
                maximum_difference.max((a.outward_mass_kg - b.outward_mass_kg).abs());
            r.volume = Volume::new::<cubic_meter>(r.volume.value + a.outward_mass_kg / density);
        }
        if !maximum_difference.is_finite() || maximum_difference > limits.probe_mass_tolerance_kg {
            return Err(Error::Numerical("sparse reservoir probe transfer mismatch"));
        }
        let actual: Vec<_> = updated
            .iter()
            .map(|&r| {
                Ok(PortPressure {
                    port_id: r.port_id,
                    gauge_pa: pressure(r, next_time)?,
                })
            })
            .collect::<Result<_>>()?;
        let mut residual = trial
            .state()
            .boundary_pressure_residual_pa(&actual, &cancelled)?;
        for (a, b) in actual.iter().zip(&targets) {
            residual = residual.max((a.gauge_pa - b.gauge_pa).abs());
        }
        if !residual.is_finite() || residual > limits.pressure_tolerance_pa {
            return Err(Error::Numerical("sparse reservoir pressure roundtrip"));
        }
        let mut volume_change = 0.;
        let mut old_volume = 0.;
        for (a, b) in updated.iter().zip(&self.reservoirs) {
            volume_change += a.volume.value - b.volume.value;
            old_volume += b.volume.value;
        }
        let global = diagnostics.final_interior_mass_kg - diagnostics.initial_interior_mass_kg
            + density * volume_change
            - exchange.collision_mass_change_kg;
        let total = diagnostics.initial_interior_mass_kg + density * old_volume;
        if !global.is_finite()
            || !total.is_finite()
            || total <= 0.
            || global.abs() / total > limits.global_relative_mass_tolerance
        {
            return Err(Error::Numerical("sparse reservoir closed-system mass"));
        }
        let work: f64 = actual
            .iter()
            .zip(&exchange.ports)
            .map(|(p, x)| p.gauge_pa * x.outward_mass_kg / density)
            .sum();
        if !work.is_finite() {
            return Err(Error::Numerical("sparse reservoir diagnostic work"));
        }
        let collision = self.absolute_collision_mass_kg + exchange.collision_mass_change_kg.abs();
        if !collision.is_finite()
            || !(collision / self.reference_interior_mass_kg).is_finite()
            || limits
                .maximum_relative_collision_source
                .is_some_and(|x| collision / self.reference_interior_mass_kg > x)
        {
            return Err(Error::Numerical("sparse reservoir collision budget"));
        }
        let flow = trial.commit(limits.solver)?;
        let volumes = updated.iter().map(|x| x.volume.value).collect();
        let state = State {
            flow,
            reservoirs: updated,
            reference_interior_mass_kg: self.reference_interior_mass_kg,
            absolute_collision_mass_kg: collision,
            committed: false,
        };
        Ok((
            state,
            Step {
                exchange,
                reservoir_pressures_pa: actual,
                reservoir_volumes_m3: volumes,
                probe_transfer_max_difference_kg: maximum_difference,
                pressure_residual_pa: residual,
                global_mass_residual_kg: global,
                pressure_transfer_work_j: work,
            },
        ))
    }
}
