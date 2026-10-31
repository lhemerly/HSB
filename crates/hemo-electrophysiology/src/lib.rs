//! Experimental tetrahedral reaction–diffusion and activation-to-tension tools.
//!
//! This is a reduced research model, not a validated human ionic model or a
//! medical device. The reduced tissue model uses normalized voltage; the
//! isolated Beeler–Reuter module explicitly uses millivolts.
pub mod beeler_reuter;
pub mod beeler_reuter_tissue;

use hemo_core::{Error, Result};
use hemo_geom::volume::TetrahedralMesh;
use std::ptr;

/// Effective diffusion along and across a unit reference fiber, in m²/s.
#[derive(Clone, Copy, Debug)]
pub struct Conductivity {
    pub fiber: [f64; 3],
    pub longitudinal_m2_s: f64,
    pub transverse_m2_s: f64,
}

/// A symmetric positive-definite effective diffusion tensor in m²/s.
/// Symmetric off-diagonal entries must be exactly equal.
#[derive(Clone, Copy, Debug)]
pub struct DiffusionTensor {
    pub tensor_m2_s: [[f64; 3]; 3],
}

enum DiffusionInput<'a> {
    Fiber(&'a [Conductivity]),
    Tensor(&'a [DiffusionTensor]),
}

impl DiffusionInput<'_> {
    fn len(&self) -> usize {
        match self {
            Self::Fiber(values) => values.len(),
            Self::Tensor(values) => values.len(),
        }
    }
}

// Cholesky on a scaled matrix avoids overflow in the positive-definiteness
// check. Matrices too close to singular for this check are rejected.
fn validate_tensor(tensor: [[f64; 3]; 3]) -> Result<()> {
    let scale = tensor.iter().flatten().fold(0.0_f64, |m, x| m.max(x.abs()));
    if tensor.iter().flatten().any(|x| !x.is_finite())
        || !scale.is_finite()
        || scale <= 0.0
        || tensor[0][1] != tensor[1][0]
        || tensor[0][2] != tensor[2][0]
        || tensor[1][2] != tensor[2][1]
    {
        return Err(Error::InvalidInput("electrophysiology diffusion tensor"));
    }
    let a = tensor[0][0] / scale;
    if a <= 0.0 {
        return Err(Error::InvalidInput("electrophysiology diffusion tensor"));
    }
    let l00 = a.sqrt();
    let l10 = tensor[1][0] / scale / l00;
    let l20 = tensor[2][0] / scale / l00;
    let p1 = tensor[1][1] / scale - l10 * l10;
    if !p1.is_finite() || p1 <= 0.0 {
        return Err(Error::InvalidInput("electrophysiology diffusion tensor"));
    }
    let l21 = (tensor[2][1] / scale - l20 * l10) / p1.sqrt();
    let p2 = tensor[2][2] / scale - l20 * l20 - l21 * l21;
    if !p2.is_finite() || p2 <= 0.0 {
        return Err(Error::InvalidInput("electrophysiology diffusion tensor"));
    }
    Ok(())
}

/// Dimensionless FitzHugh–Nagumo reaction with a caller-chosen time scale.
/// `du/dt = rate*(u-u³/3-w)+applied_per_s` and
/// `dw/dt = rate*epsilon*(u+a-b*w)`; this is not human ionic kinetics.
#[derive(Clone, Copy, Debug)]
pub struct Reaction {
    pub rate_per_s: f64,
    pub epsilon: f64,
    pub a: f64,
    pub b: f64,
}

/// Re-arm a node after it falls to `reset_below`; a new upward crossing is
/// accepted only after the refractory time since its last accepted activation.
#[derive(Clone, Copy, Debug)]
pub struct Reactivation {
    pub reset_below: f64,
    pub refractory_s: f64,
}

/// Explicit resource limits; cell applications include each diffusion step.
#[derive(Clone, Copy, Debug)]
pub struct Limits {
    pub maximum_vertices: usize,
    pub maximum_cells: usize,
    pub maximum_cell_applications_per_step: usize,
}

impl Default for Limits {
    fn default() -> Self {
        Self {
            maximum_vertices: 250_000,
            maximum_cells: 1_500_000,
            maximum_cell_applications_per_step: 1_500_000,
        }
    }
}

#[derive(Clone)]
struct Element {
    ids: [u32; 4],
    stiffness: [[f64; 4]; 4],
}

/// Mass-lumped P1 finite elements with homogeneous no-flux outer boundary.
pub struct Model<'m> {
    mesh: &'m TetrahedralMesh,
    elements: Vec<Element>,
    mass: Vec<f64>,
    diffusion_step_limit_s: f64,
    reaction: Option<Reaction>,
}

/// State remains tied to the exact immutable model that created it.
#[derive(Clone)]
pub struct State<'a, 'm> {
    model: &'a Model<'m>,
    time_s: f64,
    voltage: Vec<f64>,
    recovery: Vec<f64>,
    /// First accepted activation remains stable across repeated pacing.
    activation_times_s: Vec<Option<f64>>,
    last_activation_times_s: Vec<Option<f64>>,
    activation_counts: Vec<u64>,
    armed: Vec<bool>,
    threshold: f64,
    reactivation: Option<Reactivation>,
}

fn cancel(cancelled: &impl Fn() -> bool) -> Result<()> {
    if cancelled() {
        Err(Error::Cancelled)
    } else {
        Ok(())
    }
}

impl<'m> Model<'m> {
    pub fn new(
        mesh: &'m TetrahedralMesh,
        conductivity: &[Conductivity],
        reaction: Option<Reaction>,
        limits: Limits,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        Self::build(
            mesh,
            DiffusionInput::Fiber(conductivity),
            reaction,
            limits,
            cancelled,
        )
    }

    /// Construct a model with one symmetric positive-definite diffusion tensor
    /// per reference cell, supporting general orthotropic tissue directions.
    pub fn new_with_tensors(
        mesh: &'m TetrahedralMesh,
        tensors: &[DiffusionTensor],
        reaction: Option<Reaction>,
        limits: Limits,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        Self::build(
            mesh,
            DiffusionInput::Tensor(tensors),
            reaction,
            limits,
            cancelled,
        )
    }

    fn build(
        mesh: &'m TetrahedralMesh,
        conductivity: DiffusionInput<'_>,
        reaction: Option<Reaction>,
        limits: Limits,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        cancel(&cancelled)?;
        let n = mesh.vertices_m().len();
        if limits.maximum_vertices == 0
            || limits.maximum_cells == 0
            || limits.maximum_cell_applications_per_step == 0
        {
            return Err(Error::InvalidInput("electrophysiology limits"));
        }
        if n > limits.maximum_vertices
            || mesh.cells().len() > limits.maximum_cells
            || mesh.cells().len() > limits.maximum_cell_applications_per_step
        {
            return Err(Error::ResourceLimit("electrophysiology mesh work"));
        }
        if conductivity.len() != mesh.cells().len() {
            return Err(Error::InvalidInput("electrophysiology conductivity length"));
        }
        if reaction.is_some_and(|r| {
            !r.rate_per_s.is_finite()
                || r.rate_per_s <= 0.0
                || !r.epsilon.is_finite()
                || r.epsilon <= 0.0
                || !r.a.is_finite()
                || !r.b.is_finite()
                || r.b < 0.0
        }) {
            return Err(Error::InvalidInput("electrophysiology reaction parameters"));
        }
        let mut mass = vec![0.0; n];
        let mut row_bound = vec![0.0; n];
        let mut elements = Vec::with_capacity(mesh.cells().len());
        for (index, (&ids, geom)) in mesh.cells().iter().zip(mesh.cell_geometry()).enumerate() {
            if index % 1024 == 0 {
                cancel(&cancelled)?;
            }
            let gradients = geom.basis_gradients_per_meter();
            let volume = geom.volume_m3();
            let mut stiffness = [[0.0; 4]; 4];
            match &conductivity {
                DiffusionInput::Fiber(values) => {
                    let c = values[index];
                    let norm2: f64 = c.fiber.iter().map(|x| x * x).sum();
                    if !norm2.is_finite()
                        || (norm2 - 1.0).abs() > 1e-8
                        || !c.longitudinal_m2_s.is_finite()
                        || c.longitudinal_m2_s <= 0.0
                        || !c.transverse_m2_s.is_finite()
                        || c.transverse_m2_s <= 0.0
                    {
                        return Err(Error::InvalidInput(
                            "electrophysiology fiber or diffusivity",
                        ));
                    }
                    for i in 0..4 {
                        let gi_f: f64 = gradients[i].iter().zip(c.fiber).map(|(g, f)| g * f).sum();
                        for j in 0..4 {
                            let gj_f: f64 =
                                gradients[j].iter().zip(c.fiber).map(|(g, f)| g * f).sum();
                            let dot: f64 = gradients[i]
                                .iter()
                                .zip(gradients[j])
                                .map(|(a, b)| a * b)
                                .sum();
                            stiffness[i][j] = volume
                                * (c.transverse_m2_s * dot
                                    + (c.longitudinal_m2_s - c.transverse_m2_s) * gi_f * gj_f);
                        }
                    }
                }
                DiffusionInput::Tensor(values) => {
                    let tensor = values[index].tensor_m2_s;
                    validate_tensor(tensor)?;
                    for i in 0..4 {
                        for j in 0..4 {
                            stiffness[i][j] = volume
                                * (0..3)
                                    .map(|a| {
                                        (0..3)
                                            .map(|b| {
                                                gradients[i][a] * tensor[a][b] * gradients[j][b]
                                            })
                                            .sum::<f64>()
                                    })
                                    .sum::<f64>();
                        }
                    }
                }
            }
            for i in 0..4 {
                let id = ids[i] as usize;
                mass[id] += volume / 4.0;
                row_bound[id] += stiffness[i].iter().map(|x| x.abs()).sum::<f64>();
            }
            if stiffness.iter().flatten().any(|x| !x.is_finite()) {
                return Err(Error::Numerical("electrophysiology stiffness"));
            }
            elements.push(Element { ids, stiffness });
        }
        let mut max_bound = 0.0_f64;
        for (m, row) in mass.iter().zip(row_bound) {
            if !m.is_finite() || *m <= 0.0 || !row.is_finite() {
                return Err(Error::Numerical("electrophysiology mass or stiffness"));
            }
            max_bound = max_bound.max(row / m);
        }
        if !max_bound.is_finite() || max_bound <= 0.0 {
            return Err(Error::Numerical("electrophysiology diffusion bound"));
        }
        Ok(Self {
            mesh,
            elements,
            mass,
            diffusion_step_limit_s: 1.0 / max_bound,
            reaction,
        })
    }

    /// Conservative diffusion-only Euler step bound, not a reaction stability guarantee.
    pub fn diffusion_step_limit_s(&self) -> f64 {
        self.diffusion_step_limit_s
    }
    pub fn lumped_volumes_m3(&self) -> &[f64] {
        &self.mass
    }
    /// Reference mesh and cell ordering used by this electrical model.
    pub fn mesh(&self) -> &'m TetrahedralMesh {
        self.mesh
    }

    pub fn initial_state<'a>(
        &'a self,
        voltage: &[f64],
        recovery: &[f64],
        threshold: f64,
    ) -> Result<State<'a, 'm>> {
        self.initial_state_with_reactivation(voltage, recovery, threshold, None)
    }

    /// Enable repeated detection. The initial threshold crossing counts as an
    /// activation at zero; a node initially below threshold starts armed.
    pub fn initial_state_repeating<'a>(
        &'a self,
        voltage: &[f64],
        recovery: &[f64],
        threshold: f64,
        reactivation: Reactivation,
    ) -> Result<State<'a, 'm>> {
        self.initial_state_with_reactivation(voltage, recovery, threshold, Some(reactivation))
    }

    fn initial_state_with_reactivation<'a>(
        &'a self,
        voltage: &[f64],
        recovery: &[f64],
        threshold: f64,
        reactivation: Option<Reactivation>,
    ) -> Result<State<'a, 'm>> {
        if voltage.len() != self.mass.len()
            || recovery.len() != self.mass.len()
            || !threshold.is_finite()
            || voltage
                .iter()
                .chain(recovery)
                .any(|x| !x.is_finite() || x.abs() > 1e6)
            || reactivation.is_some_and(|r| {
                !r.reset_below.is_finite()
                    || r.reset_below >= threshold
                    || !r.refractory_s.is_finite()
                    || r.refractory_s < 0.0
            })
        {
            return Err(Error::InvalidInput("electrophysiology initial state"));
        }
        Ok(State {
            model: self,
            time_s: 0.0,
            voltage: voltage.to_vec(),
            recovery: recovery.to_vec(),
            activation_times_s: voltage
                .iter()
                .map(|v| (*v >= threshold).then_some(0.0))
                .collect(),
            last_activation_times_s: voltage
                .iter()
                .map(|v| (*v >= threshold).then_some(0.0))
                .collect(),
            activation_counts: voltage.iter().map(|v| u64::from(*v >= threshold)).collect(),
            armed: voltage.iter().map(|v| *v < threshold).collect(),
            threshold,
            reactivation,
        })
    }

    /// Advance one explicit step; failure and cancellation leave `old` unchanged.
    /// Applied current is a normalized, spatially nodal rate, held over the step.
    pub fn step<'a>(
        &'a self,
        old: &State<'a, 'm>,
        dt_s: f64,
        applied_per_s: &[f64],
        cancelled: impl Fn() -> bool,
    ) -> Result<State<'a, 'm>> {
        cancel(&cancelled)?;
        if !ptr::eq(old.model, self)
            || !dt_s.is_finite()
            || dt_s <= 0.0
            || dt_s > self.diffusion_step_limit_s
            || !old.time_s.is_finite()
            || !(old.time_s + dt_s).is_finite()
            || old.time_s + dt_s <= old.time_s
            || applied_per_s.len() != self.mass.len()
            || applied_per_s.iter().any(|v| !v.is_finite())
        {
            return Err(Error::InvalidInput("electrophysiology step"));
        }
        let mut diffusion = vec![0.0; self.mass.len()];
        for (index, element) in self.elements.iter().enumerate() {
            if index % 1024 == 0 {
                cancel(&cancelled)?;
            }
            for i in 0..4 {
                let sum: f64 = (0..4)
                    .map(|j| element.stiffness[i][j] * old.voltage[element.ids[j] as usize])
                    .sum();
                diffusion[element.ids[i] as usize] -= sum;
            }
        }
        let mut next = old.clone();
        next.time_s = old.time_s + dt_s;
        for i in 0..self.mass.len() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            let u = old.voltage[i];
            let w = old.recovery[i];
            let (du, dw) = self.reaction.map_or((0.0, 0.0), |r| {
                (
                    r.rate_per_s * (u - u * u * u / 3.0 - w),
                    r.rate_per_s * r.epsilon * (u + r.a - r.b * w),
                )
            });
            let new_u = u + dt_s * (diffusion[i] / self.mass[i] + du + applied_per_s[i]);
            let new_w = w + dt_s * dw;
            if !new_u.is_finite() || !new_w.is_finite() || new_u.abs() > 1e6 || new_w.abs() > 1e6 {
                return Err(Error::Numerical("electrophysiology state overflow"));
            }
            next.voltage[i] = new_u;
            next.recovery[i] = new_w;
            if old.armed[i] && u < old.threshold && new_u >= old.threshold {
                let fraction = (old.threshold - u) / (new_u - u);
                let crossing = old.time_s + fraction * dt_s;
                let outside_refractory = old.last_activation_times_s[i].is_none_or(|last| {
                    old.reactivation
                        .is_some_and(|r| crossing - last >= r.refractory_s)
                });
                // Even a refractory crossing disarms the node; another event
                // requires a subsequent drop to the reset level.
                next.armed[i] = false;
                if outside_refractory {
                    next.activation_times_s[i].get_or_insert(crossing);
                    next.last_activation_times_s[i] = Some(crossing);
                    next.activation_counts[i] = old.activation_counts[i]
                        .checked_add(1)
                        .ok_or(Error::ResourceLimit("electrophysiology activation count"))?;
                }
            } else if old.reactivation.is_some_and(|r| new_u <= r.reset_below) {
                next.armed[i] = true;
            }
        }
        cancel(&cancelled)?;
        Ok(next)
    }

    /// Heuristic pulse in each reference cell, suitable for the mechanics
    /// active `Field` tension slice; not a calibrated contraction model.
    pub fn cell_tension_pa(
        &self,
        state: &State<'_, 'm>,
        duration_s: f64,
        peak_pa: f64,
    ) -> Result<Vec<f64>> {
        if !ptr::eq(state.model, self)
            || !duration_s.is_finite()
            || duration_s <= 0.0
            || !peak_pa.is_finite()
            || peak_pa < 0.0
        {
            return Err(Error::InvalidInput("electrophysiology tension pulse"));
        }
        let mut tension = Vec::with_capacity(self.mesh.cells().len());
        for ids in self.mesh.cells() {
            let mut value = 0.0;
            for id in ids {
                if let Some(start) = state.last_activation_times_s[*id as usize] {
                    let elapsed = state.time_s - start;
                    if elapsed >= 0.0 && elapsed < duration_s {
                        value += peak_pa
                            * (std::f64::consts::PI * elapsed / duration_s).sin().powi(2)
                            / 4.0;
                    }
                }
            }
            if !value.is_finite() {
                return Err(Error::Numerical("electrophysiology tension"));
            }
            tension.push(value);
        }
        Ok(tension)
    }
}

impl State<'_, '_> {
    pub fn time_s(&self) -> f64 {
        self.time_s
    }
    pub fn voltage(&self) -> &[f64] {
        &self.voltage
    }
    pub fn recovery(&self) -> &[f64] {
        &self.recovery
    }
    pub fn activation_times_s(&self) -> &[Option<f64>] {
        &self.activation_times_s
    }
    pub fn last_activation_times_s(&self) -> &[Option<f64>] {
        &self.last_activation_times_s
    }
    pub fn activation_counts(&self) -> &[u64] {
        &self.activation_counts
    }
}
