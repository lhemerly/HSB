//! Experimental compact multiport 3D to closed 0D/1D circulation coupling.
//! This one-step staggered method is not an implicit or clinical model.
pub mod checkpoint;
use super::{
    Failure, Limits, MAX_PORT_SAMPLES, MAX_PROBE_UPDATES, MAX_STEPS, Reservoir,
    State as ReservoirState, pressure,
};
use crate::{CircuitBoundary, Circulation, PortState};
use hemo_core::{
    Error, Result, Time, Volume,
    uom::si::{time::second, volume::cubic_meter},
};
use hemo_solver_0d::circuit::PressureLaw;
use hemo_solver_1d::{
    Boundary,
    dynamics::{BoundaryDynamics, BoundaryExchange},
    network::{AdvanceBudget, NetworkAdvance},
};
use hemo_solver_3d::voxel::sparse::pressure::{PortPressure, PressureState, StepExchange};

#[derive(Debug, Clone, Copy)]
pub struct Binding {
    pub port_id: u32,
    pub compartment: usize,
}

#[derive(Clone)]
struct SourcedCircuit {
    circuit: CircuitBoundary,
    indices: Vec<usize>,
    source_m3_s: Vec<f64>,
}
impl BoundaryDynamics for SourcedCircuit {
    fn state(&self) -> &[f64] {
        self.circuit.state()
    }
    fn set_state(&mut self, state: &[f64]) -> Result<()> {
        self.circuit.set_state(state)
    }
    fn boundary(&self, node: usize, time: f64) -> Result<Boundary> {
        self.circuit.boundary(node, time)
    }
    fn rhs(&self, time: f64, exchanges: &[BoundaryExchange], derivative: &mut [f64]) -> Result<()> {
        self.circuit.rhs(time, exchanges, derivative)?;
        for (&i, &source) in self.indices.iter().zip(&self.source_m3_s) {
            derivative[i] += source;
            if !derivative[i].is_finite() {
                return Err(Error::Numerical("sparse multiscale source overflow"));
            }
        }
        Ok(())
    }
    fn maximum_step_seconds(&self, time: f64) -> Result<f64> {
        self.circuit.maximum_step_seconds(time)
    }
}

#[derive(Debug, Clone)]
pub struct MultiscaleState {
    fluid: ReservoirState,
    circulation: Circulation,
    bindings: Vec<Binding>,
}

#[derive(Debug, Clone)]
pub struct Step {
    pub exchange: StepExchange,
    pub pressures_pa: Vec<PortPressure>,
    pub compartment_volumes_m3: Vec<f64>,
    pub network: NetworkAdvance,
    pub circulation_source_residual_m3: f64,
    pub initial_circulation_volume_m3: f64,
    pub final_circulation_volume_m3: f64,
    pub final_vessel_volume_m3: f64,
    pub final_circuit_volume_m3: f64,
    pub initial_interior_mass_kg: f64,
    pub final_interior_mass_kg: f64,
    pub interior_mass_residual_kg: f64,
    pub maximum_mach: f64,
    pub global_mass_residual_kg: f64,
    pub pressure_residual_pa: f64,
    pub probe_transfer_max_difference_kg: f64,
    pub pressure_transfer_work_j: f64,
    pub port_states: Vec<PortState>,
}

/// A joint trial exposes diagnostics, not its staged state.
///
/// ```compile_fail
/// use hemo_coupling::sparse_pressure_reservoir::circulation::Trial;
/// fn bypass_commit(trial: &Trial) {
///     let _ = trial.state.to_checkpoint_bytes(|| false);
/// }
/// ```
#[derive(Debug)]
pub struct Trial {
    state: MultiscaleState,
    steps: Vec<Step>,
}
impl Trial {
    pub fn steps(&self) -> &[Step] {
        &self.steps
    }
    pub fn commit(mut self) -> MultiscaleState {
        self.state.fluid.committed = true;
        self.state
    }
}

fn same_time(a: f64, b: f64) -> bool {
    a.is_finite() && b.is_finite() && (a - b).abs() <= 1e-14_f64.max(a.abs().max(b.abs()) * 1e-12)
}

impl MultiscaleState {
    /// Every 3D port must bind exactly once to a vascular compartment. Several
    /// ports may share one compartment; their source terms are added. All 1D
    /// tube densities and the two clocks must agree with the 3D solver.
    pub fn new(
        flow: PressureState,
        circulation: Circulation,
        mut bindings: Vec<Binding>,
        initial_pressure_tolerance_pa: f64,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        if !circulation.external_links().is_empty() {
            return Err(Error::InvalidInput(
                "circulation requires moving FSI external coupling",
            ));
        }
        bindings.sort_unstable_by_key(|b| b.port_id);
        if !bindings
            .iter()
            .map(|b| b.port_id)
            .eq(flow.domain().port_ids().iter().copied())
            || bindings
                .iter()
                .any(|b| b.compartment >= circulation.circuit.model.compartments().len())
        {
            return Err(Error::InvalidInput("sparse multiscale bindings"));
        }
        let density = flow.sparse().domain().config().density_kg_m3;
        if circulation
            .network
            .segments()
            .iter()
            .any(|s| (s.vessel().tube().density().value / density - 1.).abs() > 1e-12)
        {
            return Err(Error::InvalidInput("sparse multiscale density mismatch"));
        }
        if !same_time(flow.sparse().time_s(), circulation.time_seconds()) {
            return Err(Error::InvalidInput("sparse multiscale clocks differ"));
        }
        let models = circulation.circuit.model.compartments();
        if bindings.iter().any(|b| {
            !matches!(
                models[b.compartment].pressure_law,
                PressureLaw::Vascular { .. }
            )
        }) {
            return Err(Error::InvalidInput(
                "sparse multiscale requires vascular compartments",
            ));
        }
        let reservoirs = bindings
            .iter()
            .map(|b| Reservoir {
                port_id: b.port_id,
                compartment: models[b.compartment],
                volume: Volume::new::<cubic_meter>(circulation.circuit.volumes[b.compartment]),
            })
            .collect();
        let fluid =
            ReservoirState::new(flow, reservoirs, initial_pressure_tolerance_pa, &cancelled)?;
        Ok(Self {
            fluid,
            circulation,
            bindings,
        })
    }

    pub fn fluid(&self) -> &ReservoirState {
        &self.fluid
    }
    pub fn circulation(&self) -> &Circulation {
        &self.circulation
    }
    pub fn bindings(&self) -> &[Binding] {
        &self.bindings
    }

    /// Bounded transaction across all lattice and network substeps.
    pub fn trial_cpu(
        &self,
        steps: usize,
        limits: Limits,
        budget: AdvanceBudget,
        cancelled: impl Fn(usize) -> bool,
    ) -> std::result::Result<Trial, Failure> {
        self.trial_cpu_inner(steps, limits, budget, false, cancelled)
    }

    /// Opt-in single-solve variant. It previews transfers from the committed
    /// state instead of validating a discarded old-pressure trial. All checks
    /// apply to the final pressure trial; the method is still staggered.
    pub fn trial_cpu_preview(
        &self,
        steps: usize,
        limits: Limits,
        budget: AdvanceBudget,
        cancelled: impl Fn(usize) -> bool,
    ) -> std::result::Result<Trial, Failure> {
        self.trial_cpu_inner(steps, limits, budget, true, cancelled)
    }

    fn trial_cpu_inner(
        &self,
        steps: usize,
        limits: Limits,
        budget: AdvanceBudget,
        preview: bool,
        cancelled: impl Fn(usize) -> bool,
    ) -> std::result::Result<Trial, Failure> {
        let fail = |cause, completed_steps| Failure {
            cause,
            completed_steps,
        };
        if !self.fluid.committed {
            return Err(fail(
                Error::InvalidInput("sparse multiscale staged state"),
                0,
            ));
        }
        limits.validate().map_err(|e| fail(e, 0))?;
        if steps == 0
            || steps > MAX_STEPS
            || budget.maximum_steps == 0
            || budget.maximum_attempts == 0
            || self
                .fluid
                .flow
                .sparse()
                .domain()
                .fluid_cells()
                .checked_mul(steps)
                .and_then(|x| x.checked_mul(2))
                .is_none_or(|x| x > MAX_PROBE_UPDATES)
            || self
                .bindings
                .len()
                .checked_mul(steps)
                .is_none_or(|x| x > MAX_PORT_SAMPLES)
        {
            return Err(fail(Error::ResourceLimit("sparse multiscale work"), 0));
        }
        if limits
            .maximum_relative_collision_source
            .is_some_and(|m| self.fluid.relative_absolute_collision_source() > m)
        {
            return Err(fail(
                Error::Numerical("sparse multiscale collision budget"),
                0,
            ));
        }
        let maximum_steps = budget
            .maximum_steps
            .min(self.circulation.options.maximum_steps);
        let maximum_attempts = budget
            .maximum_attempts
            .min(self.circulation.options.maximum_attempts);
        let mut used_steps = 0usize;
        let mut used_attempts = 0usize;
        let mut state = self.clone();
        let mut records = Vec::with_capacity(steps);
        for k in 0..steps {
            if cancelled(k) {
                return Err(fail(Error::Cancelled, k));
            }
            let remaining = AdvanceBudget {
                maximum_steps: maximum_steps.saturating_sub(used_steps),
                maximum_attempts: maximum_attempts.saturating_sub(used_attempts),
            };
            if remaining.maximum_steps == 0 || remaining.maximum_attempts == 0 {
                return Err(fail(
                    Error::ResourceLimit("sparse multiscale network work"),
                    k,
                ));
            }
            let (next, record) = state
                .one_step(limits, remaining, preview, || cancelled(k))
                .map_err(|e| fail(e, k))?;
            used_steps = used_steps
                .checked_add(record.network.steps)
                .ok_or_else(|| fail(Error::ResourceLimit("sparse multiscale network steps"), k))?;
            used_attempts = used_attempts
                .checked_add(record.network.attempts)
                .ok_or_else(|| {
                    fail(
                        Error::ResourceLimit("sparse multiscale network attempts"),
                        k,
                    )
                })?;
            state = next;
            records.push(record);
        }
        if cancelled(steps) {
            return Err(fail(Error::Cancelled, steps));
        }
        state.fluid.committed = false;
        Ok(Trial {
            state,
            steps: records,
        })
    }

    fn one_step(
        &self,
        limits: Limits,
        budget: AdvanceBudget,
        preview: bool,
        cancelled: impl Fn() -> bool,
    ) -> Result<(Self, Step)> {
        let old_time = self.fluid.flow.sparse().time_s();
        let current: Vec<_> = self
            .fluid
            .reservoirs
            .iter()
            .map(|&r| {
                Ok(PortPressure {
                    port_id: r.port_id,
                    gauge_pa: pressure(r, old_time)?,
                })
            })
            .collect::<Result<_>>()?;
        let probe_ports = if preview {
            self.fluid.flow.preview_next_transfer(&cancelled)?.ports
        } else {
            let probe = self
                .fluid
                .flow
                .trial_cpu(&[current], &cancelled)
                .map_err(|e| e.cause)?;
            let ports = probe.diagnostics().exchanges[0].ports.clone();
            probe.commit(limits.solver)?;
            ports
        };
        let cfg = self.fluid.flow.sparse().domain().config();
        let density = cfg.density_kg_m3;
        let next_step = self
            .fluid
            .flow
            .sparse()
            .steps()
            .checked_add(1)
            .ok_or(Error::ResourceLimit("sparse multiscale steps"))?;
        let next_time = next_step as f64 * cfg.timestep_s;
        let span = next_time - self.circulation.time_seconds();
        if !next_time.is_finite()
            || !span.is_finite()
            || span <= 0.
            || !same_time(old_time, self.circulation.time_seconds())
        {
            return Err(Error::Numerical("sparse multiscale time"));
        }
        let mut sources = Vec::with_capacity(self.bindings.len());
        for (binding, x) in self.bindings.iter().zip(&probe_ports) {
            if binding.port_id != x.port_id {
                return Err(Error::InvalidInput("sparse multiscale port transfer"));
            }
            let source = x.outward_mass_kg / density / span;
            if !source.is_finite() {
                return Err(Error::Numerical("sparse multiscale source"));
            }
            sources.push(source);
        }
        let mut circulation = self.circulation.clone();
        let initial_volume = circulation.total_volume().value;
        let mut dynamic = SourcedCircuit {
            circuit: circulation.circuit.clone(),
            indices: self.bindings.iter().map(|b| b.compartment).collect(),
            source_m3_s: sources,
        };
        let network = circulation.network.advance_coupled_bounded(
            Time::new::<second>(span),
            &mut dynamic,
            || {
                if cancelled() {
                    Err(Error::Cancelled)
                } else {
                    Ok(())
                }
            },
            budget,
        )?;
        circulation.circuit = dynamic.circuit;
        if !same_time(circulation.time_seconds(), next_time) {
            return Err(Error::Numerical("sparse multiscale final time"));
        }
        let final_volume = circulation.total_volume().value;
        let mut reservoirs = Vec::with_capacity(self.bindings.len());
        for b in &self.bindings {
            reservoirs.push(Reservoir {
                port_id: b.port_id,
                compartment: circulation.circuit.model.compartments()[b.compartment],
                volume: Volume::new::<cubic_meter>(circulation.circuit.volumes[b.compartment]),
            });
        }
        let targets: Vec<_> = reservoirs
            .iter()
            .map(|&r| {
                Ok(PortPressure {
                    port_id: r.port_id,
                    gauge_pa: pressure(r, next_time)?,
                })
            })
            .collect::<Result<_>>()?;
        let trial = self
            .fluid
            .flow
            .trial_cpu(std::slice::from_ref(&targets), &cancelled)
            .map_err(|e| e.cause)?;
        let diagnostics = trial.diagnostics().clone();
        let exchange = diagnostics.exchanges[0].clone();
        let mut transfer_error = 0f64;
        for (a, b) in exchange.ports.iter().zip(&probe_ports) {
            if a.port_id != b.port_id {
                return Err(Error::InvalidInput("sparse multiscale port transfer"));
            }
            transfer_error = transfer_error.max((a.outward_mass_kg - b.outward_mass_kg).abs());
        }
        if !transfer_error.is_finite() || transfer_error > limits.probe_mass_tolerance_kg {
            return Err(Error::Numerical("sparse multiscale probe transfer"));
        }
        let mismatch = trial
            .state()
            .boundary_pressure_residual_pa(&targets, &cancelled)?;
        if !mismatch.is_finite() || mismatch > limits.pressure_tolerance_pa {
            return Err(Error::Numerical("sparse multiscale pressure roundtrip"));
        }
        let source_mass: f64 = probe_ports.iter().map(|p| p.outward_mass_kg).sum();
        let volume_residual = final_volume - initial_volume - source_mass / density;
        let global = diagnostics.final_interior_mass_kg - diagnostics.initial_interior_mass_kg
            + density * (final_volume - initial_volume)
            - exchange.collision_mass_change_kg;
        let total = diagnostics.initial_interior_mass_kg + density * initial_volume;
        if !volume_residual.is_finite()
            || !global.is_finite()
            || !total.is_finite()
            || total <= 0.
            || global.abs() / total > limits.global_relative_mass_tolerance
        {
            return Err(Error::Numerical("sparse multiscale closed-system mass"));
        }
        let work: f64 = targets
            .iter()
            .zip(&exchange.ports)
            .map(|(p, x)| p.gauge_pa * x.outward_mass_kg / density)
            .sum();
        if !work.is_finite() {
            return Err(Error::Numerical("sparse multiscale diagnostic work"));
        }
        let collision =
            self.fluid.absolute_collision_mass_kg + exchange.collision_mass_change_kg.abs();
        if !collision.is_finite()
            || !(collision / self.fluid.reference_interior_mass_kg).is_finite()
            || limits
                .maximum_relative_collision_source
                .is_some_and(|x| collision / self.fluid.reference_interior_mass_kg > x)
        {
            return Err(Error::Numerical("sparse multiscale collision budget"));
        }
        let flow = trial.commit(limits.solver)?;
        let port_states = circulation.port_states()?;
        let final_vessel_volume_m3 = circulation.network.vessel_volume().value;
        let final_circuit_volume_m3 = circulation.circuit.volumes.iter().sum();
        let volumes = reservoirs.iter().map(|r| r.volume.value).collect();
        let fluid = ReservoirState {
            flow,
            reservoirs,
            reference_interior_mass_kg: self.fluid.reference_interior_mass_kg,
            absolute_collision_mass_kg: collision,
            committed: false,
        };
        let next = Self {
            fluid,
            circulation,
            bindings: self.bindings.clone(),
        };
        let record = Step {
            exchange,
            pressures_pa: targets,
            compartment_volumes_m3: volumes,
            network,
            circulation_source_residual_m3: volume_residual,
            initial_circulation_volume_m3: initial_volume,
            final_circulation_volume_m3: final_volume,
            final_vessel_volume_m3,
            final_circuit_volume_m3,
            initial_interior_mass_kg: diagnostics.initial_interior_mass_kg,
            final_interior_mass_kg: diagnostics.final_interior_mass_kg,
            interior_mass_residual_kg: diagnostics.mass_balance_residual_kg,
            maximum_mach: diagnostics.maximum_mach,
            global_mass_residual_kg: global,
            pressure_residual_pa: mismatch,
            probe_transfer_max_difference_kg: transfer_error,
            pressure_transfer_work_j: work,
            port_states,
        };
        Ok((next, record))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use hemo_core::{
        Pressure, VolumeRate,
        uom::si::{pressure::pascal, volume_rate::cubic_meter_per_second},
    };

    #[allow(dead_code)]
    mod fixture {
        use crate as hemo_coupling;
        include!(concat!(
            env!("CARGO_MANIFEST_DIR"),
            "/examples/support/pressure_channel_circulation.rs"
        ));
    }

    #[test]
    fn shared_compartment_adds_every_port_source() {
        let (_, circulation) = fixture::parts(8, 91, 100., 0.0005, false, 1060., None);
        let circuit = circulation.circuit;
        let sourced = SourcedCircuit {
            circuit: circuit.clone(),
            indices: vec![0, 1, 0],
            source_m3_s: vec![1e-7, -4e-7, 2e-7],
        };
        let exchanges = [0, 1].map(|node| BoundaryExchange {
            node,
            pressure: Pressure::new::<pascal>(0.),
            outward_flow: VolumeRate::new::<cubic_meter_per_second>(0.),
        });
        let mut original = [0.; 2];
        let mut got = [0.; 2];
        circuit.rhs(0., &exchanges, &mut original).unwrap();
        sourced.rhs(0., &exchanges, &mut got).unwrap();
        assert!((got[0] - original[0] - 3e-7).abs() < 1e-20);
        assert!((got[1] - original[1] + 4e-7).abs() < 1e-20);
    }
}
