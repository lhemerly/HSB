//! Configuration-dependent objective mortar motion and tangent transfer.
use super::{CoplanarMortar, MortarDiagnostics, MortarTransfer, cancel};
use hemo_core::{Error, Result};
use std::collections::BTreeSet;

mod midpoint;
mod secant;
mod step;
#[cfg(feature = "p2-fsi-circulation")]
pub(crate) use midpoint::ObjectiveMidpointStepHistory;
pub use midpoint::{
    ObjectiveMidpointDiagnostics, ObjectiveMidpointForce, ObjectiveMidpointForceLimits,
    ObjectiveMidpointOptions, ObjectiveMidpointStep,
};
pub use secant::{ObjectiveSecant, ObjectiveSecantDiagnostics, ObjectiveSecantOptions};
#[cfg(feature = "p2-fsi-circulation")]
pub(crate) use step::ObjectiveStepHistory;
pub use step::{ObjectiveStep, ObjectiveStepOptions};

/// Limits for the three-anchor objective frame and its reference gap.
#[derive(Debug, Clone, Copy)]
#[cfg_attr(feature = "p2-fsi-circulation", derive(serde::Serialize))]
pub struct ObjectiveOptions {
    /// Smallest permitted reference anchor span, in metres.
    pub minimum_reference_span_m: f64,
    /// Minimum and maximum current anchor-edge lengths divided by the reference span.
    pub minimum_current_edge_ratio: f64,
    pub maximum_current_edge_ratio: f64,
    /// Minimum sine of the angle between the two anchor edges, in (0,1].
    pub minimum_sine_angle: f64,
    /// Maximum projected reference nodal gap divided by the reference span.
    pub maximum_relative_gap: f64,
}

#[derive(Debug, Clone, Copy)]
struct Frame {
    a: [f64; 3],
    b: [f64; 3],
    e: [[f64; 3]; 3],
    a_norm: f64,
    cross_norm: f64,
}

/// An explicit nonlinear motion map for the experimental objective FSI path.
#[derive(Debug)]
pub struct ObjectiveMortar<'m> {
    base: CoplanarMortar<'m>,
    options: ObjectiveOptions,
    anchors: [usize; 3],
    reference_span: f64,
    reference_edges: [[f64; 3]; 2],
    reference_frame: Frame,
    gaps: Vec<[f64; 3]>,
    interface_nodes: Vec<usize>,
}

/// Frozen configuration and its objective displacement. Velocity and force
/// methods use the tangent and transpose at this exact configuration.
#[derive(Debug)]
pub struct ObjectiveState<'a, 'm> {
    mortar: &'a ObjectiveMortar<'m>,
    frame: Frame,
    displacement: Vec<[f64; 3]>,
    diagnostics: MortarDiagnostics,
}

fn dot(a: [f64; 3], b: [f64; 3]) -> f64 {
    (0..3).map(|k| a[k] * b[k]).sum()
}
fn cross(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}
fn norm(a: [f64; 3]) -> f64 {
    a[0].hypot(a[1]).hypot(a[2])
}
fn sub(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| a[i] - b[i])
}
fn add(a: [f64; 3], b: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| a[i] + b[i])
}
fn unit_tangent(e: [f64; 3], v: [f64; 3], length: f64) -> [f64; 3] {
    let d = dot(e, v);
    std::array::from_fn(|k| (v[k] - e[k] * d) / length)
}
fn frame(a: [f64; 3], b: [f64; 3], opts: ObjectiveOptions) -> Result<Frame> {
    let a_norm = norm(a);
    let b_norm = norm(b);
    let c = cross(a, b);
    let cross_norm = norm(c);
    if !a_norm.is_finite()
        || !b_norm.is_finite()
        || !cross_norm.is_finite()
        || a_norm < opts.minimum_current_edge_ratio
        || b_norm < opts.minimum_current_edge_ratio
        || a_norm > opts.maximum_current_edge_ratio
        || b_norm > opts.maximum_current_edge_ratio
        || cross_norm < opts.minimum_sine_angle * a_norm * b_norm
    {
        return Err(Error::InvalidInput("objective mortar anchor geometry"));
    }
    let e1 = a.map(|v| v / a_norm);
    let e3 = c.map(|v| v / cross_norm);
    let e2 = cross(e3, e1);
    if e2.iter().any(|v| !v.is_finite()) {
        return Err(Error::Numerical("objective mortar frame"));
    }
    Ok(Frame {
        a,
        b,
        e: [e1, e2, e3],
        a_norm,
        cross_norm,
    })
}
fn work(base: usize, extra: usize, limit: usize) -> Result<usize> {
    base.checked_add(extra)
        .filter(|&x| x <= limit)
        .ok_or(Error::ResourceLimit("mortar work"))
}

impl<'m> ObjectiveMortar<'m> {
    /// Wrap an uncorrected mortar. Three deterministic interface anchors are
    /// selected to span the reference patch. The linear rigid correction and
    /// this nonlinear map are mutually exclusive.
    pub fn new(
        base: CoplanarMortar<'m>,
        options: ObjectiveOptions,
        cancelled: impl Fn() -> bool,
    ) -> Result<Self> {
        cancel(&cancelled)?;
        if base.rigid_correction.is_some() {
            return Err(Error::InvalidInput(
                "objective mortar requires uncorrected base",
            ));
        }
        if !options.minimum_reference_span_m.is_finite()
            || options.minimum_reference_span_m <= 0.
            || !options.minimum_current_edge_ratio.is_finite()
            || options.minimum_current_edge_ratio <= 0.
            || !options.maximum_current_edge_ratio.is_finite()
            || options.maximum_current_edge_ratio < 1.
            || options.minimum_current_edge_ratio > 1.
            || !options.minimum_sine_angle.is_finite()
            || options.minimum_sine_angle <= 0.
            || options.minimum_sine_angle > 1.
            || !options.maximum_relative_gap.is_finite()
            || !(0. ..=1.).contains(&options.maximum_relative_gap)
        {
            return Err(Error::InvalidInput("objective mortar options"));
        }
        let solid = base.overlap.transfer.structural_mesh();
        let mut selected = BTreeSet::new();
        for (i, sample) in base.samples.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            for (&id, &weight) in sample.solid_vertices.iter().zip(&sample.solid_weights) {
                if weight > 0. {
                    selected.insert(id);
                }
            }
        }
        if selected.len() < 3 {
            return Err(Error::InvalidInput("objective mortar anchors"));
        }
        let first = *selected.first().expect("nonempty anchors");
        let p = solid.vertices_m()[first];
        let origin = [p.x, p.y, p.z];
        let relative = |id: usize| {
            let p = solid.vertices_m()[id];
            sub([p.x, p.y, p.z], origin)
        };
        let mut second = first;
        let mut span = 0.;
        for (i, &id) in selected.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            let length = norm(relative(id));
            if !length.is_finite() {
                return Err(Error::Numerical("objective mortar anchor range"));
            }
            if length > span {
                span = length;
                second = id;
            }
        }
        if span < options.minimum_reference_span_m || !span.is_finite() {
            return Err(Error::InvalidInput("objective mortar reference span"));
        }
        let a = relative(second).map(|v| v / span);
        let mut third = first;
        let mut area = 0.;
        for (i, &id) in selected.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            let b = relative(id).map(|v| v / span);
            let value = norm(cross(a, b));
            if !value.is_finite() {
                return Err(Error::Numerical("objective mortar anchor range"));
            }
            if value > area {
                area = value;
                third = id;
            }
        }
        if third == first || third == second {
            return Err(Error::InvalidInput("objective mortar anchors"));
        }
        let b = relative(third).map(|v| v / span);
        let reference_frame = frame(a, b, options)?;
        let mut reference_values = vec![[0.; 3]; solid.vertices_m().len()];
        for (i, &id) in selected.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            reference_values[id] = relative(id);
        }
        let mapped = base.interpolate(&reference_values, &cancelled)?.values;
        let fluid = base.overlap.transfer.fluid_mesh();
        let mut gaps = Vec::with_capacity(mapped.len());
        for (i, (&id, predicted)) in base.fluid_vertices.iter().zip(mapped).enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            let p = fluid.vertices_m()[id];
            let d = sub(sub([p.x, p.y, p.z], origin), predicted);
            let ratio = norm(d) / span;
            if !ratio.is_finite() {
                return Err(Error::Numerical("objective mortar reference gap"));
            }
            if ratio > options.maximum_relative_gap {
                return Err(Error::InvalidInput("objective mortar reference gap"));
            }
            gaps.push(reference_frame.e.map(|axis| dot(axis, d)));
        }
        cancel(&cancelled)?;
        Ok(Self {
            base,
            options,
            anchors: [first, second, third],
            reference_span: span,
            reference_edges: [a, b],
            reference_frame,
            gaps,
            interface_nodes: selected.into_iter().collect(),
        })
    }

    pub fn fluid_vertices(&self) -> &[usize] {
        self.base.fluid_vertices()
    }
    pub fn anchors(&self) -> [usize; 3] {
        self.anchors
    }
    #[cfg(feature = "p2-fsi-circulation")]
    pub(crate) fn checkpoint_options(&self) -> ObjectiveOptions {
        self.options
    }
    pub fn base(&self) -> &CoplanarMortar<'m> {
        &self.base
    }

    /// Capture one structural displacement and construct the associated fluid
    /// displacement. The frame is held fixed for this state's tangent calls.
    pub fn state<'a>(
        &'a self,
        displacement: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<ObjectiveState<'a, 'm>> {
        cancel(&cancelled)?;
        if displacement.len()
            != self
                .base
                .overlap
                .transfer
                .structural_mesh()
                .vertices_m()
                .len()
            || displacement.iter().flatten().any(|x| !x.is_finite())
        {
            return Err(Error::InvalidInput("objective mortar displacement"));
        }
        let [a, b, c] = self.anchors;
        let da = sub(displacement[b], displacement[a]).map(|x| x / self.reference_span);
        let db = sub(displacement[c], displacement[a]).map(|x| x / self.reference_span);
        let current = frame(
            add(self.reference_edges[0], da),
            add(self.reference_edges[1], db),
            self.options,
        )?;
        let mut mapped = self.base.interpolate(displacement, &cancelled)?;
        mapped.diagnostics.work = work(
            mapped.diagnostics.work,
            self.gaps.len(),
            self.base.options.maximum_work,
        )?;
        for (i, (out, &gap)) in mapped.values.iter_mut().zip(&self.gaps).enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            for (k, &weight) in gap.iter().enumerate() {
                for (axis, value) in out.iter_mut().enumerate() {
                    *value += (current.e[k][axis] - self.reference_frame.e[k][axis]) * weight;
                }
            }
        }
        if mapped.values.iter().flatten().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("objective mortar displacement"));
        }
        Ok(ObjectiveState {
            mortar: self,
            frame: current,
            displacement: mapped.values,
            diagnostics: mapped.diagnostics,
        })
    }
}

impl ObjectiveState<'_, '_> {
    pub fn displacement_m(&self) -> &[[f64; 3]] {
        &self.displacement
    }
    pub fn diagnostics(&self) -> MortarDiagnostics {
        self.diagnostics
    }
    /// Apply the exact tangent of the frozen nonlinear displacement map.
    pub fn velocity(
        &self,
        velocity: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<MortarTransfer> {
        cancel(&cancelled)?;
        if velocity.len()
            != self
                .mortar
                .base
                .overlap
                .transfer
                .structural_mesh()
                .vertices_m()
                .len()
            || velocity.iter().flatten().any(|v| !v.is_finite())
        {
            return Err(Error::InvalidInput("objective mortar velocity"));
        }
        let [a, b, c] = self.mortar.anchors;
        let da = sub(velocity[b], velocity[a]).map(|v| v / self.mortar.reference_span);
        let db = sub(velocity[c], velocity[a]).map(|v| v / self.mortar.reference_span);
        let f = self.frame;
        let de1 = unit_tangent(f.e[0], da, f.a_norm);
        let dc = add(cross(da, f.b), cross(f.a, db));
        let de3 = unit_tangent(f.e[2], dc, f.cross_norm);
        let de2 = add(cross(de3, f.e[0]), cross(f.e[2], de1));
        let de = [de1, de2, de3];
        let mut mapped = self.mortar.base.interpolate(velocity, &cancelled)?;
        mapped.diagnostics.work = work(
            mapped.diagnostics.work,
            self.mortar.gaps.len(),
            self.mortar.base.options.maximum_work,
        )?;
        for (i, (out, &gap)) in mapped.values.iter_mut().zip(&self.mortar.gaps).enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            for (k, &weight) in gap.iter().enumerate() {
                for (axis, value) in out.iter_mut().enumerate() {
                    *value += de[k][axis] * weight;
                }
            }
        }
        if mapped.values.iter().flatten().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("objective mortar velocity"));
        }
        Ok(mapped)
    }

    /// Apply the transpose of this state's velocity tangent to fluid forces.
    pub fn distribute_forces(
        &self,
        fluid_forces_n: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<MortarTransfer> {
        cancel(&cancelled)?;
        if fluid_forces_n.len() != self.mortar.gaps.len()
            || fluid_forces_n.iter().flatten().any(|v| !v.is_finite())
        {
            return Err(Error::InvalidInput("objective mortar fluid force"));
        }
        let mut mapped = self
            .mortar
            .base
            .distribute_forces(fluid_forces_n, &cancelled)?;
        mapped.diagnostics.work = work(
            mapped.diagnostics.work,
            self.mortar.gaps.len(),
            self.mortar.base.options.maximum_work,
        )?;
        let mut sums = [[0.; 3]; 3];
        for (i, (&gap, &force)) in self.mortar.gaps.iter().zip(fluid_forces_n).enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            for (sum, &weight) in sums.iter_mut().zip(&gap) {
                for (value, &component) in sum.iter_mut().zip(&force) {
                    *value += weight * component;
                }
            }
        }
        let f = self.frame;
        let g1 = add(sums[0], cross(sums[1], f.e[2]));
        let g3 = add(sums[2], cross(f.e[0], sums[1]));
        let cgrad = unit_tangent(f.e[2], g3, f.cross_norm);
        let a_grad = add(unit_tangent(f.e[0], g1, f.a_norm), cross(f.b, cgrad))
            .map(|v| v / self.mortar.reference_span);
        let b_grad = cross(cgrad, f.a).map(|v| v / self.mortar.reference_span);
        let [a, b, c] = self.mortar.anchors;
        for k in 0..3 {
            mapped.values[b][k] += a_grad[k];
            mapped.values[c][k] += b_grad[k];
            mapped.values[a][k] -= a_grad[k] + b_grad[k];
        }
        if mapped.values.iter().flatten().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("objective mortar force"));
        }
        Ok(mapped)
    }
}
