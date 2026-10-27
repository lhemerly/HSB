//! Backward-Euler lumped inflow and quasi-static elastic-cavity experiment.
//! No 3D momentum, solid inertia, valve mechanics or clinical validity is implied.
use super::{CavityCase, Config, Solution};
use hemo_core::uom::si::{velocity::meter_per_second, volume_rate::cubic_meter_per_second};
use hemo_core::{Error, Result, Velocity, VolumeRate};
use hemo_fields::{
    conservative_flux::{BoundaryFlux, FluxTopology, ProjectionOptions},
    moving_flux::{LedgerOptions, MovingFluxLedger, ScalarOptions, advance_scalar},
};
use hemo_geom::{
    Point3,
    moving_volume::{MotionOptions, trial},
    volume::TetrahedralMesh,
};
use std::ptr;

const VOLUME_LIMIT_M3: f64 = 1e-12;
const ENERGY_LIMIT_J: f64 = 1e-9;
const SCALAR_LIMIT: f64 = 1e-9;

#[derive(Debug, Clone, Copy)]
pub struct ModelConfig {
    pub young_modulus_pa: f64,
    pub poisson_ratio: f64,
    pub inlet_resistance_pa_s_m3: f64,
}
impl Default for ModelConfig {
    fn default() -> Self {
        Self {
            young_modulus_pa: 1e6,
            poisson_ratio: 0.3,
            inlet_resistance_pa_s_m3: 1e5,
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub struct StepOptions {
    pub maximum_pressure_evaluations: usize,
    pub pressure_bracket_tolerance_pa: f64,
    pub volume_balance_tolerance_m3: f64,
}
impl Default for StepOptions {
    fn default() -> Self {
        Self {
            maximum_pressure_evaluations: 64,
            pressure_bracket_tolerance_pa: 1e-8,
            volume_balance_tolerance_m3: 1e-12,
        }
    }
}

#[derive(Debug)]
pub struct Failure {
    pub cause: Error,
    pub completed_pressure_evaluations: usize,
    pub last_volume_residual_m3: Option<f64>,
}

struct SourceSpec<F> {
    initial_pressure_pa: f64,
    bracket_pa: Option<[f64; 2]>,
    pressure: F,
}

#[derive(Debug)]
pub struct Model {
    case: CavityCase,
    config: ModelConfig,
}

/// A committed state or a read-only view of a staged state.
#[derive(Debug)]
pub struct State<'a> {
    model: &'a Model,
    solution: Solution,
    time_s: f64,
    committed: bool,
}
impl State<'_> {
    pub fn time_s(&self) -> f64 {
        self.time_s
    }
    pub fn pressure_pa(&self) -> f64 {
        self.solution.pressure_pa
    }
    pub fn volume_m3(&self) -> f64 {
        self.solution.fluid_volume_m3
    }
    pub fn strain_energy_j(&self) -> f64 {
        self.solution.elastic_strain_energy_j
    }
    pub fn solid_displacement_m(&self) -> &[[f64; 3]] {
        &self.solution.solid_displacement_m
    }
    pub fn is_committed(&self) -> bool {
        self.committed
    }
}

#[derive(Debug, Clone, Copy)]
pub struct BracketEndpoint {
    pub cavity_pressure_pa: f64,
    pub cavity_volume_m3: f64,
    pub source_pressure_pa: f64,
    pub volume_residual_m3: f64,
}

#[derive(Debug, Clone, Copy)]
pub struct StepReport {
    pub duration_s: f64,
    pub upstream_pressure_pa: f64,
    /// Positive into the cavity.
    pub inflow_m3_s: f64,
    pub resistor_volume_m3: f64,
    pub cavity_volume_change_m3: f64,
    pub volume_residual_m3: f64,
    pub wall_swept_volume_m3: f64,
    /// Physical volume prescribed outward at the fixed inlet.
    pub inlet_outward_volume_m3: f64,
    pub wall_resistor_residual_m3: f64,
    pub pressure_evaluations: usize,
    /// Present when explicit endpoint evaluations were required.
    pub bracket_endpoints: Option<[BracketEndpoint; 2]>,
    pub maximum_cell_geometric_residual_m3: f64,
    pub maximum_uniform_scalar_error: f64,
    pub maximum_physical_cell_flux_balance_m3: f64,
    pub upstream_work_j: f64,
    pub resistor_dissipation_j: f64,
    pub solid_energy_change_j: f64,
    pub backward_euler_dissipation_j: f64,
    pub energy_residual_j: f64,
}

#[derive(Debug)]
pub struct Trial<'a> {
    state: State<'a>,
    report: StepReport,
}
impl<'a> Trial<'a> {
    pub fn state(&self) -> &State<'a> {
        &self.state
    }
    pub fn report(&self) -> &StepReport {
        &self.report
    }
    pub fn commit(mut self) -> State<'a> {
        self.state.committed = true;
        self.state
    }
}

impl Model {
    pub fn new(config: ModelConfig) -> Result<Self> {
        if !config.young_modulus_pa.is_finite()
            || config.young_modulus_pa <= 0.
            || !config.poisson_ratio.is_finite()
            || config.poisson_ratio <= -1.
            || config.poisson_ratio > 0.49
            || !config.inlet_resistance_pa_s_m3.is_finite()
            || config.inlet_resistance_pa_s_m3 <= 0.
        {
            return Err(Error::InvalidInput("resistive cavity model configuration"));
        }
        Ok(Self {
            case: CavityCase::new()?,
            config,
        })
    }
    fn static_solution(&self, p: f64, cancelled: &impl Fn() -> bool) -> Result<Solution> {
        self.case
            .solve(
                Config {
                    young_modulus_pa: self.config.young_modulus_pa,
                    poisson_ratio: self.config.poisson_ratio,
                    reference_pressure_pa: p,
                    reference_fluid_bulk_modulus_pa: 0.,
                    pressure_relaxation: 0.5,
                    maximum_iterations: 1,
                },
                cancelled,
            )
            .map_err(|e| e.cause)
    }
    /// Initialize a committed equilibrium at physical time zero.
    pub fn initialize(&self, pressure_pa: f64, cancelled: impl Fn() -> bool) -> Result<State<'_>> {
        let solution = self.static_solution(pressure_pa, &cancelled)?;
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(State {
            model: self,
            solution,
            time_s: 0.,
            committed: true,
        })
    }

    /// Stage one bounded, conservative step without mutating the input state.
    pub fn trial<'a>(
        &'a self,
        old: &State<'a>,
        upstream_pressure_pa: f64,
        dt: f64,
        options: StepOptions,
        cancelled: impl Fn() -> bool,
    ) -> std::result::Result<Trial<'a>, Failure> {
        self.trial_with_source(
            old,
            upstream_pressure_pa,
            dt,
            options,
            |_| Ok(upstream_pressure_pa),
            cancelled,
        )
    }

    // The closed-reservoir adapter supplies a pure monotone pressure law of
    // candidate cavity volume. The public fixed-pressure method above retains
    // its original behavior.
    pub(super) fn trial_with_source<'a>(
        &'a self,
        old: &State<'a>,
        upstream_pressure_pa: f64,
        dt: f64,
        options: StepOptions,
        source_pressure: impl Fn(f64) -> Result<f64>,
        cancelled: impl Fn() -> bool,
    ) -> std::result::Result<Trial<'a>, Failure> {
        self.trial_impl(
            old,
            dt,
            options,
            SourceSpec {
                initial_pressure_pa: upstream_pressure_pa,
                bracket_pa: None,
                pressure: source_pressure,
            },
            cancelled,
        )
    }

    pub(super) fn trial_with_bounded_source<'a>(
        &'a self,
        old: &State<'a>,
        bracket_pa: [f64; 2],
        dt: f64,
        options: StepOptions,
        source_pressure: impl Fn(f64) -> Result<f64>,
        cancelled: impl Fn() -> bool,
    ) -> std::result::Result<Trial<'a>, Failure> {
        self.trial_impl(
            old,
            dt,
            options,
            SourceSpec {
                initial_pressure_pa: bracket_pa[1],
                bracket_pa: Some(bracket_pa),
                pressure: source_pressure,
            },
            cancelled,
        )
    }

    fn trial_impl<'a>(
        &'a self,
        old: &State<'a>,
        dt: f64,
        options: StepOptions,
        source: SourceSpec<impl Fn(f64) -> Result<f64>>,
        cancelled: impl Fn() -> bool,
    ) -> std::result::Result<Trial<'a>, Failure> {
        let mut completed = 0usize;
        let mut last = None;
        let mut run = || -> Result<Trial<'a>> {
            if cancelled() {
                return Err(Error::Cancelled);
            }
            if !ptr::eq(self, old.model) || !old.committed {
                return Err(Error::InvalidInput(
                    "resistive cavity committed model identity",
                ));
            }
            let next_time = old.time_s + dt;
            if !source.initial_pressure_pa.is_finite()
                || source.initial_pressure_pa < 0.
                || !dt.is_finite()
                || dt <= 0.
                || !next_time.is_finite()
                || next_time <= old.time_s
                || options.maximum_pressure_evaluations == 0
                || options.maximum_pressure_evaluations > 128
                || !options.pressure_bracket_tolerance_pa.is_finite()
                || options.pressure_bracket_tolerance_pa <= 0.
                || options.pressure_bracket_tolerance_pa > 1e-4
                || !options.volume_balance_tolerance_m3.is_finite()
                || options.volume_balance_tolerance_m3 <= 0.
                || options.volume_balance_tolerance_m3 > VOLUME_LIMIT_M3
            {
                return Err(Error::InvalidInput("resistive cavity step options"));
            }
            let (mut lo, mut hi) = source.bracket_pa.map_or(
                (
                    old.pressure_pa().min(source.initial_pressure_pa),
                    old.pressure_pa().max(source.initial_pressure_pa),
                ),
                |[a, b]| (a, b),
            );
            if !lo.is_finite()
                || !hi.is_finite()
                || lo < 0.
                || (source.bracket_pa.is_some() && lo >= hi)
            {
                return Err(Error::InvalidInput("resistive cavity pressure bracket"));
            }
            let mut evaluate = |p: f64| -> Result<(Solution, f64, f64, f64)> {
                if cancelled() {
                    return Err(Error::Cancelled);
                }
                if !p.is_finite() {
                    return Err(Error::Numerical("resistive cavity pressure bracket"));
                }
                let solution = self.static_solution(p, &cancelled)?;
                let candidate_source = (source.pressure)(solution.fluid_volume_m3)?;
                if !candidate_source.is_finite() || candidate_source < 0. {
                    return Err(Error::Numerical("resistive cavity source pressure range"));
                }
                let flow = (candidate_source - p) / self.config.inlet_resistance_pa_s_m3;
                let residual = solution.fluid_volume_m3 - old.volume_m3() - dt * flow;
                if !flow.is_finite() || !residual.is_finite() {
                    return Err(Error::Numerical("resistive cavity volume balance overflow"));
                }
                completed += 1;
                last = Some(residual);
                Ok((solution, flow, residual, candidate_source))
            };
            let mut bracket_endpoints = None;
            let used = if source.bracket_pa.is_some() {
                if options.maximum_pressure_evaluations < 2 {
                    return Err(Error::ResourceLimit(
                        "resistive cavity pressure iteration limit",
                    ));
                }
                let low = evaluate(lo)?;
                let high = evaluate(hi)?;
                let low_residual = low.2;
                let high_residual = high.2;
                if low_residual > 0. || high_residual < 0. {
                    return Err(Error::InvalidInput(
                        "resistive cavity pressure not bracketed",
                    ));
                }
                bracket_endpoints = Some([
                    BracketEndpoint {
                        cavity_pressure_pa: lo,
                        cavity_volume_m3: low.0.fluid_volume_m3,
                        source_pressure_pa: low.3,
                        volume_residual_m3: low_residual,
                    },
                    BracketEndpoint {
                        cavity_pressure_pa: hi,
                        cavity_volume_m3: high.0.fluid_volume_m3,
                        source_pressure_pa: high.3,
                        volume_residual_m3: high_residual,
                    },
                ]);
                2
            } else {
                0
            };
            let mut accepted = None;
            for _ in used..options.maximum_pressure_evaluations {
                let p = lo + (hi - lo) / 2.;
                let (solution, flow, residual, candidate_source) = evaluate(p)?;
                if residual.abs() <= options.volume_balance_tolerance_m3
                    && hi - lo <= options.pressure_bracket_tolerance_pa
                {
                    accepted = Some((solution, flow, residual, candidate_source));
                    break;
                }
                if residual > 0. {
                    hi = p;
                } else {
                    lo = p;
                }
            }
            let (solution, flow, residual, upstream_pressure_pa) = accepted.ok_or(
                Error::ResourceLimit("resistive cavity pressure iteration limit"),
            )?;
            let reference = &self.case.fluid;
            let mut old_vertices = Vec::with_capacity(reference.vertices_m().len());
            let mut increment = Vec::with_capacity(reference.vertices_m().len());
            for (i, p) in reference.vertices_m().iter().enumerate() {
                let (previous, next) =
                    self.case.fluid_to_solid[i].map_or(([0.; 3], [0.; 3]), |j| {
                        (
                            old.solution.solid_displacement_m[j],
                            solution.solid_displacement_m[j],
                        )
                    });
                old_vertices.push(Point3::new(
                    p.x + previous[0],
                    p.y + previous[1],
                    p.z + previous[2],
                ));
                increment.push(std::array::from_fn(|axis| next[axis] - previous[axis]));
            }
            let mesh = TetrahedralMesh::new(
                old_vertices,
                reference.cells().to_vec(),
                Default::default(),
                &cancelled,
            )?;
            let motion = trial(&mesh, &increment, dt, MotionOptions::default(), &cancelled)?;
            if (motion.initial_volume_m3 - old.volume_m3()).abs() > VOLUME_LIMIT_M3
                || (motion.endpoint_volume_m3 - solution.fluid_volume_m3).abs() > VOLUME_LIMIT_M3
            {
                return Err(Error::Numerical(
                    "resistive cavity incremental volume identity",
                ));
            }
            let topology = FluxTopology::new(&mesh, Default::default(), &cancelled)?;
            let ledger =
                MovingFluxLedger::build(&topology, &motion, LedgerOptions::default(), &cancelled)?;
            let cell_error = ledger
                .cells()
                .iter()
                .map(|c| c.residual_m3.abs())
                .fold(0f64, f64::max);
            let wall_volume: f64 = motion
                .faces
                .iter()
                .filter(|f| self.case.fluid_wall.contains(&f.boundary_face))
                .map(|f| f.swept_volume_m3)
                .sum();
            let other_sweep: f64 = motion
                .faces
                .iter()
                .filter(|f| !self.case.fluid_wall.contains(&f.boundary_face))
                .map(|f| f.swept_volume_m3.abs())
                .sum();
            let volume_change = solution.fluid_volume_m3 - old.volume_m3();
            if cell_error > VOLUME_LIMIT_M3
                || other_sweep > VOLUME_LIMIT_M3
                || (wall_volume - volume_change).abs() > VOLUME_LIMIT_M3
                || (wall_volume - flow * dt).abs() > VOLUME_LIMIT_M3
            {
                return Err(Error::Numerical("resistive cavity wall volume balance"));
            }
            // The projection constructs conservative face volumes, not a momentum solution.
            let inlet_area: f64 = mesh
                .boundary_faces()
                .iter()
                .filter(|f| {
                    f.vertices()
                        .iter()
                        .all(|&id| mesh.vertices_m()[id as usize].x == 0.)
                })
                .map(|f| f.area_m2())
                .sum();
            if !inlet_area.is_finite() || inlet_area <= 0. {
                return Err(Error::Numerical("resistive cavity inlet geometry"));
            }
            let boundaries: Vec<_> = mesh
                .boundary_faces()
                .iter()
                .enumerate()
                .map(|(i, face)| {
                    let volume = if self.case.fluid_wall.contains(&i) {
                        motion.faces[i].swept_volume_m3
                    } else if face
                        .vertices()
                        .iter()
                        .all(|&id| mesh.vertices_m()[id as usize].x == 0.)
                    {
                        -wall_volume * face.area_m2() / inlet_area
                    } else {
                        0.
                    };
                    BoundaryFlux::Prescribed(VolumeRate::new::<cubic_meter_per_second>(volume / dt))
                })
                .collect();
            let velocity =
                vec![[Velocity::new::<meter_per_second>(0.); 3]; mesh.vertices_m().len()];
            let projected = topology.project(
                &velocity,
                &boundaries,
                ProjectionOptions::default(),
                &cancelled,
            )?;
            let physical: Vec<_> = projected.face_flows_m3_s().iter().map(|q| q * dt).collect();
            let scalar = advance_scalar(
                &ledger,
                &vec![1.; mesh.cells().len()],
                &physical,
                &vec![Some(1.); mesh.boundary_faces().len()],
                ScalarOptions::default(),
                &cancelled,
            )?;
            let scalar_error = scalar
                .concentration
                .iter()
                .map(|x| (x - 1.).abs())
                .fold(0f64, f64::max);
            if scalar_error > SCALAR_LIMIT {
                return Err(Error::Numerical(
                    "resistive cavity uniform scalar consistency",
                ));
            }
            let source = upstream_pressure_pa * flow * dt;
            let dissipated = self.config.inlet_resistance_pa_s_m3 * flow * flow * dt;
            let energy_change = solution.elastic_strain_energy_j - old.strain_energy_j();
            let numeric = 0.5 * (solution.pressure_pa - old.pressure_pa()) * volume_change;
            let energy_residual = source - dissipated - energy_change - numeric;
            if [source, dissipated, energy_change, numeric, energy_residual]
                .iter()
                .any(|x| !x.is_finite())
                || dissipated < -1e-12
                || numeric < -1e-12
                || energy_residual.abs() > ENERGY_LIMIT_J
            {
                return Err(Error::Numerical("resistive cavity energy ledger"));
            }
            if cancelled() {
                return Err(Error::Cancelled);
            }
            let report = StepReport {
                duration_s: dt,
                upstream_pressure_pa,
                inflow_m3_s: flow,
                resistor_volume_m3: flow * dt,
                cavity_volume_change_m3: volume_change,
                volume_residual_m3: residual,
                wall_swept_volume_m3: wall_volume,
                inlet_outward_volume_m3: -wall_volume,
                wall_resistor_residual_m3: wall_volume - flow * dt,
                pressure_evaluations: completed,
                bracket_endpoints,
                maximum_cell_geometric_residual_m3: cell_error,
                maximum_uniform_scalar_error: scalar_error,
                maximum_physical_cell_flux_balance_m3: scalar.maximum_physical_balance_m3,
                upstream_work_j: source,
                resistor_dissipation_j: dissipated,
                solid_energy_change_j: energy_change,
                backward_euler_dissipation_j: numeric,
                energy_residual_j: energy_residual,
            };
            Ok(Trial {
                state: State {
                    model: self,
                    solution,
                    time_s: next_time,
                    committed: false,
                },
                report,
            })
        };
        run().map_err(|cause| Failure {
            cause,
            completed_pressure_evaluations: completed,
            last_volume_residual_m3: last,
        })
    }
}
