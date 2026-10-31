//! Sealed lumped compressible fluid with a dynamic small-strain solid.
//! No 3D fluid momentum, moving-mesh CFD or physiological validity is implied.
use hemo_core::{Error, Result};
use hemo_mechanics::dynamics::{Acceptance as SolidAcceptance, DynamicBody, State as SolidState};
use std::{collections::HashSet, ptr};
pub mod network;
pub mod reservoir;
const MAX_COUPLED_CELL_APPLICATIONS: usize = 100_000_000;

/// Maximum accepted residuals and total interface work for one joint step.
#[derive(Clone, Copy, Debug)]
pub struct Options {
    pub maximum_pressure_evaluations: usize,
    pub pressure_perturbation_pa: f64,
    pub maximum_absolute_pressure_pa: f64,
    pub pressure_tolerance_pa: f64,
    pub inventory_tolerance_m3: f64,
    pub relative_energy_tolerance: f64,
    pub absolute_energy_tolerance_j: f64,
    pub solid_acceptance: SolidAcceptance,
}
impl Options {
    fn validate(self) -> Result<()> {
        if !(2..=128).contains(&self.maximum_pressure_evaluations)
            || !self.pressure_perturbation_pa.is_finite()
            || self.pressure_perturbation_pa <= 0.
            || !self.maximum_absolute_pressure_pa.is_finite()
            || self.maximum_absolute_pressure_pa <= 0.
            || !self.pressure_tolerance_pa.is_finite()
            || self.pressure_tolerance_pa <= 0.
            || !self.inventory_tolerance_m3.is_finite()
            || self.inventory_tolerance_m3 < 0.
            || !self.relative_energy_tolerance.is_finite()
            || !(0. ..=0.1).contains(&self.relative_energy_tolerance)
            || !self.absolute_energy_tolerance_j.is_finite()
            || self.absolute_energy_tolerance_j < 0.
        {
            return Err(Error::InvalidInput("inertial cavity options"));
        }
        if !self.solid_acceptance.relative_energy_residual.is_finite()
            || !(0. ..=0.1).contains(&self.solid_acceptance.relative_energy_residual)
            || !self.solid_acceptance.absolute_energy_residual_j.is_finite()
            || self.solid_acceptance.absolute_energy_residual_j < 0.
        {
            return Err(Error::InvalidInput("inertial cavity solid acceptance"));
        }
        Ok(())
    }
}

pub struct Model<'body, 'mesh> {
    body: &'body DynamicBody<'mesh>,
    volume_gradient: Vec<[f64; 3]>,
    reference_volume_m3: f64,
    compliance_m3_pa: f64,
}
#[derive(Clone)]
pub struct State<'model, 'body, 'mesh> {
    model: &'model Model<'body, 'mesh>,
    solid: SolidState<'body, 'mesh>,
    pressure_pa: f64,
    volume_m3: f64,
}
impl State<'_, '_, '_> {
    pub fn time_s(&self) -> f64 {
        self.solid.time_s()
    }
    pub fn pressure_pa(&self) -> f64 {
        self.pressure_pa
    }
    pub fn volume_m3(&self) -> f64 {
        self.volume_m3
    }
    pub fn solid(&self) -> &SolidState<'_, '_> {
        &self.solid
    }
    pub fn fluid_energy_j(&self) -> f64 {
        0.5 * self.model.compliance_m3_pa * self.pressure_pa * self.pressure_pa
    }
}
#[derive(Debug)]
pub struct Failure {
    pub cause: Error,
    pub completed_pressure_evaluations: usize,
    pub last_pressure_residual_pa: Option<f64>,
}
#[derive(Clone, Copy, Debug)]
pub struct Report {
    pub pressure_evaluations: usize,
    pub pressure_residual_pa: f64,
    pub volume_change_m3: f64,
    pub fluid_inventory_residual_m3: f64,
    pub structural_work_j: f64,
    pub pressure_work_j: f64,
    pub pressure_work_residual_j: f64,
    pub solid_energy_change_j: f64,
    pub fluid_energy_change_j: f64,
    pub combined_energy_residual_j: f64,
}
/// The staged joint state is private until committed.
///
/// ```compile_fail
/// use hemo_coupling::elastic_cavity::inertial::Trial;
/// fn bypass_commit(trial: Trial<'_, '_, '_>) {
///     let _ = trial.state;
/// }
/// ```
pub struct Trial<'model, 'body, 'mesh> {
    state: State<'model, 'body, 'mesh>,
    report: Report,
}
impl<'model, 'body, 'mesh> Trial<'model, 'body, 'mesh> {
    pub fn report(&self) -> &Report {
        &self.report
    }
    pub fn commit(self) -> State<'model, 'body, 'mesh> {
        self.state
    }
}
struct Candidate<'body, 'mesh> {
    solid: SolidState<'body, 'mesh>,
    pressure: f64,
    volume: f64,
    delta: f64,
    residual: f64,
    work: f64,
}

impl<'body, 'mesh> Model<'body, 'mesh> {
    /// Faces must be actual, distinct solid boundary faces. Pressure acts
    /// opposite the solid's outward normal; reference volume is caller supplied.
    pub fn new(
        body: &'body DynamicBody<'mesh>,
        faces: &[usize],
        reference_volume_m3: f64,
        compliance_m3_pa: f64,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let mesh = body.mesh();
        if faces.is_empty()
            || faces.len() > mesh.boundary_faces().len()
            || !reference_volume_m3.is_finite()
            || reference_volume_m3 <= 0.
            || !compliance_m3_pa.is_finite()
            || compliance_m3_pa <= 0.
        {
            return Err(Error::InvalidInput(
                "inertial cavity geometry or compliance",
            ));
        }
        let mut seen = HashSet::new();
        let mut gradient = vec![[0.; 3]; mesh.vertices_m().len()];
        for (i, &id) in faces.iter().enumerate() {
            if i % 1024 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            let face = mesh
                .boundary_faces()
                .get(id)
                .ok_or(Error::InvalidInput("inertial cavity face"))?;
            if !seen.insert(id) {
                return Err(Error::InvalidInput("inertial cavity duplicate face"));
            }
            let n = face.outward_normal();
            let weight = face.area_m2() / 3.;
            for v in face.vertices() {
                for (a, normal) in n.iter().enumerate() {
                    gradient[v as usize][a] -= weight * normal;
                }
            }
        }
        let norm = gradient.iter().flatten().fold(0f64, |a, &b| a.hypot(b));
        if !norm.is_finite() || norm <= 0. {
            return Err(Error::Numerical("inertial cavity interface"));
        }
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(Self {
            body,
            volume_gradient: gradient,
            reference_volume_m3,
            compliance_m3_pa,
        })
    }
    /// Nodal volume derivative and pressure load per pascal, in m².
    pub fn volume_gradient_m2(&self) -> &[[f64; 3]] {
        &self.volume_gradient
    }
    fn volume(&self, u: &[[f64; 3]]) -> Result<f64> {
        if u.len() != self.volume_gradient.len() {
            return Err(Error::InvalidInput("inertial cavity displacement"));
        }
        let mut volume = self.reference_volume_m3;
        for (g, x) in self.volume_gradient.iter().zip(u) {
            for i in 0..3 {
                volume += g[i] * x[i];
            }
        }
        if !volume.is_finite() || volume <= 0. {
            return Err(Error::Numerical("inertial cavity volume"));
        }
        Ok(volume)
    }
    fn loads(&self, p: f64) -> Result<Vec<[f64; 3]>> {
        if !p.is_finite() {
            return Err(Error::InvalidInput("inertial cavity pressure"));
        }
        let result: Vec<_> = self
            .volume_gradient
            .iter()
            .map(|g| g.map(|x| x * p))
            .collect();
        if result.iter().flatten().any(|x| !x.is_finite()) {
            return Err(Error::Numerical("inertial cavity force"));
        }
        Ok(result)
    }
    /// Initialize at time zero with pressure as the fluid's initial gauge pressure.
    pub fn initialize<'model>(
        &'model self,
        displacement: &[[f64; 3]],
        velocity: &[[f64; 3]],
        pressure_pa: f64,
        cancelled: impl Fn() -> bool,
    ) -> Result<State<'model, 'body, 'mesh>> {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let volume = self.volume(displacement)?;
        let force = self.loads(pressure_pa)?;
        let inventory = volume + self.compliance_m3_pa * pressure_pa;
        if !inventory.is_finite() || inventory <= 0. {
            return Err(Error::InvalidInput("inertial cavity fluid inventory"));
        }
        let energy = 0.5 * self.compliance_m3_pa * pressure_pa * pressure_pa;
        if !energy.is_finite() {
            return Err(Error::Numerical("inertial cavity fluid energy"));
        }
        let solid = self
            .body
            .initial_state(displacement, velocity, &force, &cancelled)?;
        if cancelled() {
            return Err(Error::Cancelled);
        }
        Ok(State {
            model: self,
            solid,
            pressure_pa,
            volume_m3: volume,
        })
    }
    /// Stage a two-way pressure/solid transaction. No intermediate candidate is exposed.
    pub fn trial_step<'model>(
        &'model self,
        old: &State<'model, 'body, 'mesh>,
        dt: f64,
        options: Options,
        cancelled: impl Fn() -> bool,
    ) -> std::result::Result<Trial<'model, 'body, 'mesh>, Failure> {
        let mut evaluations = 0usize;
        let mut last = None;
        let mut run = || -> Result<Trial<'model, 'body, 'mesh>> {
            if cancelled() {
                return Err(Error::Cancelled);
            }
            options.validate()?;
            if !ptr::eq(self, old.model) {
                return Err(Error::InvalidInput("inertial cavity model identity"));
            }
            if self
                .body
                .maximum_step_cell_applications()
                .checked_mul(options.maximum_pressure_evaluations)
                .is_none_or(|x| x > MAX_COUPLED_CELL_APPLICATIONS)
            {
                return Err(Error::ResourceLimit("inertial cavity work budget"));
            }
            let evaluate = |p: f64,
                            evaluations: &mut usize,
                            last: &mut Option<f64>|
             -> Result<Candidate<'body, 'mesh>> {
                if cancelled() {
                    return Err(Error::Cancelled);
                }
                if *evaluations >= options.maximum_pressure_evaluations {
                    return Err(Error::ResourceLimit("inertial cavity pressure evaluations"));
                }
                if !p.is_finite() || p.abs() > options.maximum_absolute_pressure_pa {
                    return Err(Error::InvalidInput("inertial cavity pressure bound"));
                }
                let force = self.loads(p)?;
                let trial = old.solid.trial_step(dt, &force, &cancelled)?;
                let work = trial.diagnostics().external_work_j;
                let solid = trial.commit(options.solid_acceptance)?;
                let volume = self.volume(solid.displacement_m())?;
                let mut delta = 0.;
                for ((g, next), previous) in self
                    .volume_gradient
                    .iter()
                    .zip(solid.displacement_m())
                    .zip(old.solid.displacement_m())
                {
                    for i in 0..3 {
                        delta += g[i] * (next[i] - previous[i]);
                    }
                }
                let residual = p - old.pressure_pa + delta / self.compliance_m3_pa;
                if !delta.is_finite() || !residual.is_finite() {
                    return Err(Error::Numerical("inertial cavity residual"));
                }
                *evaluations += 1;
                *last = Some(residual);
                Ok(Candidate {
                    solid,
                    pressure: p,
                    volume,
                    delta,
                    residual,
                    work,
                })
            };
            let mut a = evaluate(old.pressure_pa, &mut evaluations, &mut last)?;
            if a.residual.abs() > options.pressure_tolerance_pa {
                let mut b = evaluate(
                    old.pressure_pa + options.pressure_perturbation_pa,
                    &mut evaluations,
                    &mut last,
                )?;
                while b.residual.abs() > options.pressure_tolerance_pa {
                    let dx = b.pressure - a.pressure;
                    let slope = (b.residual - a.residual) / dx;
                    if !slope.is_finite() || slope <= 1e-12 {
                        return Err(Error::Numerical("inertial cavity pressure response"));
                    }
                    let next = b.pressure - b.residual / slope;
                    if !next.is_finite() || next == b.pressure {
                        return Err(Error::Numerical("inertial cavity pressure convergence"));
                    }
                    a = b;
                    b = evaluate(next, &mut evaluations, &mut last)?;
                }
                a = b;
            }
            let inventory = a.delta + self.compliance_m3_pa * (a.pressure - old.pressure_pa);
            let final_inventory = a.volume + self.compliance_m3_pa * a.pressure;
            let pressure_work = 0.5 * (a.pressure + old.pressure_pa) * a.delta;
            let work_residual = a.work - pressure_work;
            let old_solid = old.solid.kinetic_energy_j() + old.solid.strain_energy_j();
            let new_solid = a.solid.kinetic_energy_j() + a.solid.strain_energy_j();
            let old_fluid = old.fluid_energy_j();
            let new_fluid = 0.5 * self.compliance_m3_pa * a.pressure * a.pressure;
            let solid_change = new_solid - old_solid;
            let fluid_change = new_fluid - old_fluid;
            let energy_residual = solid_change + fluid_change;
            let scale = old_solid
                .abs()
                .max(new_solid.abs())
                .max(old_fluid.abs())
                .max(new_fluid.abs())
                .max(pressure_work.abs());
            let energy_limit = options
                .absolute_energy_tolerance_j
                .max(options.relative_energy_tolerance * scale);
            if !inventory.is_finite()
                || !final_inventory.is_finite()
                || final_inventory <= 0.
                || inventory.abs() > options.inventory_tolerance_m3
                || !pressure_work.is_finite()
                || !work_residual.is_finite()
                || !energy_residual.is_finite()
                || !energy_limit.is_finite()
                || work_residual.abs() > energy_limit
                || energy_residual.abs() > energy_limit
            {
                return Err(Error::Numerical("inertial cavity conservation"));
            }
            if cancelled() {
                return Err(Error::Cancelled);
            }
            let report = Report {
                pressure_evaluations: evaluations,
                pressure_residual_pa: a.residual,
                volume_change_m3: a.delta,
                fluid_inventory_residual_m3: inventory,
                structural_work_j: a.work,
                pressure_work_j: pressure_work,
                pressure_work_residual_j: work_residual,
                solid_energy_change_j: solid_change,
                fluid_energy_change_j: fluid_change,
                combined_energy_residual_j: energy_residual,
            };
            let state = State {
                model: self,
                solid: a.solid,
                pressure_pa: a.pressure,
                volume_m3: a.volume,
            };
            Ok(Trial { state, report })
        };
        run().map_err(|cause| Failure {
            cause,
            completed_pressure_evaluations: evaluations,
            last_pressure_residual_pa: last,
        })
    }
}
