//! Bounded work-conjugate endpoint transfer for a Newmark step.
use super::super::rigid::inverse_spd;
use super::super::{MortarTransfer, cancel};
use super::{ObjectiveMortar, ObjectiveState, cross, dot, norm, sub, work};
use hemo_core::{Error, Result};

/// Admission limits for the rank-one time-discrete correction.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(
    feature = "p2-fsi-circulation",
    derive(serde::Serialize, serde::Deserialize)
)]
#[cfg_attr(feature = "p2-fsi-circulation", serde(deny_unknown_fields))]
pub struct ObjectiveStepOptions {
    /// Absolute and relative L2 tolerances for an uncorrected velocity mismatch.
    pub absolute_velocity_tolerance_m_s: f64,
    pub relative_velocity_tolerance: f64,
    /// Reject a correction when nonrigid velocity is too small relative to
    /// the centered interface velocity.
    pub minimum_deformation_fraction: f64,
    /// Minimum dimensionless Cholesky pivot of the current rigid fit.
    pub minimum_normalized_pivot: f64,
    /// Maximum operator norm of the rank-one correction.
    pub maximum_correction_gain: f64,
    /// Maximum normalized translation or rotation leakage of its direction.
    pub maximum_rigid_leakage: f64,
    /// Conservative upper bound on construction face/sample/vertex visits.
    pub maximum_total_work: usize,
}

#[derive(Debug, Clone, Copy)]
pub struct ObjectiveStepDiagnostics {
    pub construction_work_bound: usize,
    pub mismatch_before_m_s: f64,
    pub mismatch_after_m_s: f64,
    pub correction_gain: f64,
    pub rigid_leakage: f64,
    pub corrected: bool,
}

/// One admitted Newmark endpoint transfer. Its tangent is a time-discrete
/// linear operator, not the instantaneous derivative of the nonlinear map.
#[derive(Debug)]
pub struct ObjectiveStep<'a, 'm> {
    end: ObjectiveState<'a, 'm>,
    structural_displacement: Vec<[f64; 3]>,
    structural_velocity: Vec<[f64; 3]>,
    wall_velocity: Vec<[f64; 3]>,
    direction: Vec<(usize, [f64; 3])>,
    mismatch: Vec<[f64; 3]>,
    deformation_norm: f64,
    diagnostics: ObjectiveStepDiagnostics,
    #[cfg(feature = "p2-fsi-circulation")]
    history: ObjectiveStepHistory,
}

/// Inputs needed to reconstruct the accepted time-discrete transfer.
#[cfg(feature = "p2-fsi-circulation")]
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct ObjectiveStepHistory {
    pub(crate) old_displacement: Vec<[f64; 3]>,
    pub(crate) new_displacement: Vec<[f64; 3]>,
    pub(crate) old_velocity: Vec<[f64; 3]>,
    pub(crate) old_wall_velocity: Vec<[f64; 3]>,
    pub(crate) dt_s: f64,
    pub(crate) options: ObjectiveStepOptions,
}

fn vector_norm(values: &[[f64; 3]]) -> f64 {
    values.iter().flatten().fold(0f64, |a, &x| a.hypot(x))
}
fn matrix_vector(a: [[f64; 3]; 3], v: [f64; 3]) -> [f64; 3] {
    std::array::from_fn(|i| dot(a[i], v))
}

impl<'m> ObjectiveMortar<'m> {
    /// Reconstruct the exact accepted time-discrete transfer from stored inputs.
    #[cfg(feature = "p2-fsi-circulation")]
    pub(crate) fn restore_step_history<'a>(
        &'a self,
        history: ObjectiveStepHistory,
        maximum_work: usize,
        cancelled: impl Fn() -> bool,
    ) -> Result<ObjectiveStep<'a, 'm>> {
        if history.options.maximum_total_work > maximum_work {
            return Err(Error::ResourceLimit("objective checkpoint step work"));
        }
        self.newmark_step_impl(
            &history.old_displacement,
            &history.new_displacement,
            &history.old_velocity,
            Some(&history.old_wall_velocity),
            history.dt_s,
            history.options,
            &cancelled,
        )
    }
    /// Conservative per-step construction reservation for the current
    /// interface and underlying mortar limits.
    pub fn newmark_work_bound(&self) -> Result<usize> {
        self.base
            .options
            .maximum_work
            .checked_mul(4)
            .and_then(|v| {
                self.interface_nodes
                    .len()
                    .checked_mul(6)
                    .and_then(|n| v.checked_add(n))
            })
            .and_then(|v| {
                self.gaps
                    .len()
                    .checked_mul(4)
                    .and_then(|n| v.checked_add(n))
            })
            .ok_or(Error::ResourceLimit("objective step work"))
    }
    /// Build a time-discrete endpoint operator that maps the structural
    /// Newmark velocity to the mesh's Newmark velocity, up to the stated
    /// tolerance. If necessary, a rank-one correction is constrained to be
    /// orthogonal to all current rigid velocities. Incompatible or ill-
    /// conditioned near-rigid steps are rejected.
    pub fn newmark_step<'a>(
        &'a self,
        old_displacement: &[[f64; 3]],
        new_displacement: &[[f64; 3]],
        old_velocity: &[[f64; 3]],
        dt_s: f64,
        options: ObjectiveStepOptions,
        cancelled: impl Fn() -> bool,
    ) -> Result<ObjectiveStep<'a, 'm>> {
        self.newmark_step_impl(
            old_displacement,
            new_displacement,
            old_velocity,
            None,
            dt_s,
            options,
            &cancelled,
        )
    }

    /// Continue from the exact discrete endpoint and wall-velocity history of
    /// a prior step built by this same objective operator.
    pub fn continue_newmark_step<'a>(
        &'a self,
        previous: &ObjectiveStep<'_, 'm>,
        new_displacement: &[[f64; 3]],
        dt_s: f64,
        options: ObjectiveStepOptions,
        cancelled: impl Fn() -> bool,
    ) -> Result<ObjectiveStep<'a, 'm>> {
        if !std::ptr::eq(self, previous.end.mortar) {
            return Err(Error::InvalidInput("objective step operator changed"));
        }
        self.newmark_step_impl(
            &previous.structural_displacement,
            new_displacement,
            &previous.structural_velocity,
            Some(&previous.wall_velocity),
            dt_s,
            options,
            &cancelled,
        )
    }

    /// Continue with an accepted structural state that may differ from the
    /// prior fixed-point guess by caller-bounded displacement and velocity
    /// tolerances. The previous discrete wall velocity remains authoritative.
    #[allow(clippy::too_many_arguments)]
    pub fn continue_newmark_step_with_state<'a>(
        &'a self,
        previous: &ObjectiveStep<'_, 'm>,
        old_displacement: &[[f64; 3]],
        old_velocity: &[[f64; 3]],
        new_displacement: &[[f64; 3]],
        dt_s: f64,
        displacement_tolerance_m: f64,
        velocity_tolerance_m_s: f64,
        options: ObjectiveStepOptions,
        cancelled: impl Fn() -> bool,
    ) -> Result<ObjectiveStep<'a, 'm>> {
        cancel(&cancelled)?;
        if !std::ptr::eq(self, previous.end.mortar) {
            return Err(Error::InvalidInput("objective step operator changed"));
        }
        if !displacement_tolerance_m.is_finite()
            || displacement_tolerance_m < 0.
            || !velocity_tolerance_m_s.is_finite()
            || velocity_tolerance_m_s < 0.
            || old_displacement.len() != previous.structural_displacement.len()
            || old_velocity.len() != previous.structural_velocity.len()
        {
            return Err(Error::InvalidInput("objective step history tolerances"));
        }
        for (i, ((actual_u, saved_u), (actual_v, saved_v))) in old_displacement
            .iter()
            .zip(&previous.structural_displacement)
            .zip(old_velocity.iter().zip(&previous.structural_velocity))
            .enumerate()
        {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            for k in 0..3 {
                if !actual_u[k].is_finite()
                    || !actual_v[k].is_finite()
                    || (actual_u[k] - saved_u[k]).abs() > displacement_tolerance_m
                    || (actual_v[k] - saved_v[k]).abs() > velocity_tolerance_m_s
                {
                    return Err(Error::InvalidInput("objective step history mismatch"));
                }
            }
        }
        self.newmark_step_impl(
            old_displacement,
            new_displacement,
            old_velocity,
            Some(&previous.wall_velocity),
            dt_s,
            options,
            &cancelled,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn newmark_step_impl<'a>(
        &'a self,
        old_displacement: &[[f64; 3]],
        new_displacement: &[[f64; 3]],
        old_velocity: &[[f64; 3]],
        prior_wall: Option<&[[f64; 3]]>,
        dt_s: f64,
        options: ObjectiveStepOptions,
        cancelled: &impl Fn() -> bool,
    ) -> Result<ObjectiveStep<'a, 'm>> {
        cancel(&cancelled)?;
        if !dt_s.is_finite()
            || dt_s <= 0.
            || !options.absolute_velocity_tolerance_m_s.is_finite()
            || options.absolute_velocity_tolerance_m_s < 0.
            || !options.relative_velocity_tolerance.is_finite()
            || !(0. ..=1.).contains(&options.relative_velocity_tolerance)
            || (options.absolute_velocity_tolerance_m_s == 0.
                && options.relative_velocity_tolerance == 0.)
            || !options.minimum_deformation_fraction.is_finite()
            || options.minimum_deformation_fraction <= 0.
            || options.minimum_deformation_fraction > 1.
            || !options.minimum_normalized_pivot.is_finite()
            || options.minimum_normalized_pivot <= 0.
            || options.minimum_normalized_pivot > 1.
            || !options.maximum_correction_gain.is_finite()
            || options.maximum_correction_gain <= 0.
            || !options.maximum_rigid_leakage.is_finite()
            || options.maximum_rigid_leakage <= 0.
            || options.maximum_rigid_leakage > 1e-4
        {
            return Err(Error::InvalidInput("objective step options"));
        }
        let solid = self.base.overlap.transfer.structural_mesh();
        let n = solid.vertices_m().len();
        if old_displacement.len() != n
            || new_displacement.len() != n
            || old_velocity.len() != n
            || old_displacement
                .iter()
                .chain(new_displacement)
                .chain(old_velocity)
                .flatten()
                .any(|x| !x.is_finite())
        {
            return Err(Error::InvalidInput("objective step structural fields"));
        }
        let ns = self.interface_nodes.len();
        let nf = self.gaps.len();
        let bound = self.newmark_work_bound()?;
        if bound > options.maximum_total_work {
            return Err(Error::ResourceLimit("objective step work"));
        }
        let old = self.state(old_displacement, cancelled)?;
        let end = self.state(new_displacement, cancelled)?;
        let old_wall = if let Some(values) = prior_wall {
            if values.len() != nf || values.iter().flatten().any(|v| !v.is_finite()) {
                return Err(Error::InvalidInput("objective step prior wall velocity"));
            }
            values.to_vec()
        } else {
            old.velocity(old_velocity, cancelled)?.values
        };
        #[cfg(feature = "p2-fsi-circulation")]
        let history = ObjectiveStepHistory {
            old_displacement: old_displacement.to_vec(),
            new_displacement: new_displacement.to_vec(),
            old_velocity: old_velocity.to_vec(),
            old_wall_velocity: old_wall.clone(),
            dt_s,
            options,
        };
        let structural_velocity: Vec<[f64; 3]> = old_displacement
            .iter()
            .zip(new_displacement)
            .zip(old_velocity)
            .map(|((a, b), v)| std::array::from_fn(|k| 2. * (b[k] - a[k]) / dt_s - v[k]))
            .collect();
        if structural_velocity.iter().flatten().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("objective step velocity"));
        }
        let end_tangent = end.velocity(&structural_velocity, cancelled)?;
        let wall_velocity: Vec<[f64; 3]> = old
            .displacement_m()
            .iter()
            .zip(end.displacement_m())
            .zip(old_wall)
            .map(|((a, b), v)| std::array::from_fn(|k| 2. * (b[k] - a[k]) / dt_s - v[k]))
            .collect();
        if wall_velocity.iter().flatten().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("objective step wall velocity"));
        }
        let mismatch: Vec<_> = wall_velocity
            .iter()
            .zip(&end_tangent.values)
            .map(|(&a, &b)| sub(a, b))
            .collect();
        let before = vector_norm(&mismatch);
        let target_norm = vector_norm(&wall_velocity);
        let tangent_norm = vector_norm(&end_tangent.values);
        let tolerance = options.absolute_velocity_tolerance_m_s
            + options.relative_velocity_tolerance * target_norm.max(tangent_norm);
        if !before.is_finite() || !tolerance.is_finite() {
            return Err(Error::Numerical("objective step mismatch"));
        }
        if before <= tolerance {
            return Ok(ObjectiveStep {
                end,
                structural_displacement: new_displacement.to_vec(),
                structural_velocity,
                wall_velocity,
                direction: Vec::new(),
                mismatch: Vec::new(),
                deformation_norm: 0.,
                diagnostics: ObjectiveStepDiagnostics {
                    construction_work_bound: bound,
                    mismatch_before_m_s: before,
                    mismatch_after_m_s: before,
                    correction_gain: 0.,
                    rigid_leakage: 0.,
                    corrected: false,
                },
                #[cfg(feature = "p2-fsi-circulation")]
                history,
            });
        }
        let anchor = self.interface_nodes[0];
        let p0 = solid.vertices_m()[anchor];
        let u0 = new_displacement[anchor];
        let v0 = structural_velocity[anchor];
        let relative = |id: usize| {
            let p = solid.vertices_m()[id];
            std::array::from_fn(|k| {
                ((p[k] - p0[k]) + (new_displacement[id][k] - u0[k])) / self.reference_span
            })
        };
        let mut center = [0.; 3];
        let mut mean_velocity = [0.; 3];
        let inv_n = 1. / ns as f64;
        for (i, &id) in self.interface_nodes.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            let r = relative(id);
            let v = sub(structural_velocity[id], v0);
            for k in 0..3 {
                center[k] += inv_n * r[k];
                mean_velocity[k] += inv_n * v[k];
            }
        }
        let mut inertia = [[0.; 3]; 3];
        let mut angular = [0.; 3];
        let mut centered_norm = 0f64;
        for (i, &id) in self.interface_nodes.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            let r = sub(relative(id), center);
            let v = sub(sub(structural_velocity[id], v0), mean_velocity);
            centered_norm = centered_norm.hypot(norm(v));
            let r2 = dot(r, r);
            let moment = cross(r, v);
            for a in 0..3 {
                angular[a] += inv_n * moment[a];
                for b in 0..3 {
                    inertia[a][b] += inv_n * ((if a == b { r2 } else { 0. }) - r[a] * r[b]);
                }
            }
        }
        let inverse =
            inverse_spd(inertia, options.minimum_normalized_pivot).map_err(|e| match e {
                Error::InvalidInput(_) => Error::InvalidInput("objective step rigid fit"),
                other => other,
            })?;
        let omega = matrix_vector(inverse, angular);
        let mut deformation = Vec::with_capacity(ns);
        let mut deformation_norm = 0f64;
        for (i, &id) in self.interface_nodes.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            let r = sub(relative(id), center);
            let v = sub(sub(structural_velocity[id], v0), mean_velocity);
            let d = sub(v, cross(omega, r));
            deformation_norm = deformation_norm.hypot(norm(d));
            deformation.push((id, r, d));
        }
        if !centered_norm.is_finite()
            || !deformation_norm.is_finite()
            || deformation_norm == 0.
            || deformation_norm < options.minimum_deformation_fraction * centered_norm
        {
            return Err(Error::InvalidInput("objective step rigid secant mismatch"));
        }
        let anchor_position = deformation[0].1;
        let mut direction = Vec::with_capacity(ns);
        let mut translation = [0.; 3];
        let mut rotation = [0.; 3];
        for (i, (id, r, d)) in deformation.into_iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            let q = d.map(|x| x / deformation_norm);
            let m = cross(sub(r, anchor_position), q);
            for k in 0..3 {
                translation[k] += q[k];
                rotation[k] += m[k];
            }
            direction.push((id, q));
        }
        let denom = (ns as f64).sqrt();
        let leakage = (norm(translation) / denom).max(norm(rotation) / denom);
        if !leakage.is_finite() || leakage > options.maximum_rigid_leakage {
            return Err(Error::InvalidInput("objective step rigid leakage"));
        }
        // The stable velocity dot product subtracts the anchor velocity; its
        // exact transpose therefore modifies the anchor coefficient by the
        // sum of all direction vectors. Include that coefficient in the gain.
        let mut effective_norm = 0f64;
        for (i, (_, q)) in direction.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            effective_norm =
                effective_norm.hypot(norm(if i == 0 { sub(*q, translation) } else { *q }));
        }
        let gain = before / deformation_norm * effective_norm;
        if !gain.is_finite() || gain > options.maximum_correction_gain {
            return Err(Error::InvalidInput("objective step correction gain"));
        }
        let anchor_velocity = structural_velocity[direction[0].0];
        let coefficient = direction
            .iter()
            .map(|(id, q)| dot(*q, sub(structural_velocity[*id], anchor_velocity)))
            .sum::<f64>()
            / deformation_norm;
        let remaining: Vec<[f64; 3]> = mismatch
            .iter()
            .map(|e| e.map(|v| v * (1. - coefficient)))
            .collect();
        let after = vector_norm(&remaining);
        if !coefficient.is_finite() || !after.is_finite() || after > tolerance {
            return Err(Error::Numerical("objective step secant residual"));
        }
        cancel(&cancelled)?;
        Ok(ObjectiveStep {
            end,
            structural_displacement: new_displacement.to_vec(),
            structural_velocity,
            wall_velocity,
            direction,
            mismatch,
            deformation_norm,
            diagnostics: ObjectiveStepDiagnostics {
                construction_work_bound: bound,
                mismatch_before_m_s: before,
                mismatch_after_m_s: after,
                correction_gain: gain,
                rigid_leakage: leakage,
                corrected: true,
            },
            #[cfg(feature = "p2-fsi-circulation")]
            history,
        })
    }
}

impl ObjectiveStep<'_, '_> {
    #[cfg(feature = "p2-fsi-circulation")]
    pub(crate) fn checkpoint_history(&self) -> &ObjectiveStepHistory {
        &self.history
    }
    pub fn belongs_to(&self, mortar: &ObjectiveMortar<'_>) -> bool {
        std::ptr::eq(self.end.mortar, mortar)
    }
    pub fn endpoint(&self) -> &ObjectiveState<'_, '_> {
        &self.end
    }
    pub fn structural_velocity_m_s(&self) -> &[[f64; 3]] {
        &self.structural_velocity
    }
    pub fn structural_displacement_m(&self) -> &[[f64; 3]] {
        &self.structural_displacement
    }
    pub fn wall_velocity_m_s(&self) -> &[[f64; 3]] {
        &self.wall_velocity
    }
    pub fn diagnostics(&self) -> ObjectiveStepDiagnostics {
        self.diagnostics
    }

    /// Apply the admitted fixed linear time-discrete velocity operator.
    pub fn velocity(
        &self,
        velocity: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<MortarTransfer> {
        let mut mapped = self.end.velocity(velocity, &cancelled)?;
        if self.direction.is_empty() {
            return Ok(mapped);
        }
        let extra = self
            .direction
            .len()
            .checked_add(self.mismatch.len())
            .ok_or(Error::ResourceLimit("mortar work"))?;
        mapped.diagnostics.work = work(
            mapped.diagnostics.work,
            extra,
            self.end.mortar.base.options.maximum_work,
        )?;
        let mut scalar = 0.;
        let anchor = velocity[self.direction[0].0];
        for (i, (id, q)) in self.direction.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            scalar += dot(*q, sub(velocity[*id], anchor));
        }
        scalar /= self.deformation_norm;
        for (i, (out, &e)) in mapped.values.iter_mut().zip(&self.mismatch).enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            for k in 0..3 {
                out[k] += scalar * e[k];
            }
        }
        if mapped.values.iter().flatten().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("objective step velocity transfer"));
        }
        Ok(mapped)
    }
    /// Apply the exact transpose of this fixed time-discrete operator.
    pub fn distribute_forces(
        &self,
        fluid_forces_n: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<MortarTransfer> {
        let mut mapped = self.end.distribute_forces(fluid_forces_n, &cancelled)?;
        if self.direction.is_empty() {
            return Ok(mapped);
        }
        let extra = self
            .direction
            .len()
            .checked_add(self.mismatch.len())
            .ok_or(Error::ResourceLimit("mortar work"))?;
        mapped.diagnostics.work = work(
            mapped.diagnostics.work,
            extra,
            self.end.mortar.base.options.maximum_work,
        )?;
        let mut scalar = 0.;
        for (i, (&e, &f)) in self.mismatch.iter().zip(fluid_forces_n).enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            scalar += dot(e, f);
        }
        scalar /= self.deformation_norm;
        let mut anchor_force = [0.; 3];
        for (i, (id, q)) in self.direction.iter().enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            for (k, component) in anchor_force.iter_mut().enumerate() {
                let add = scalar * q[k];
                mapped.values[*id][k] += add;
                *component += add;
            }
        }
        for (value, add) in mapped.values[self.direction[0].0]
            .iter_mut()
            .zip(anchor_force)
        {
            *value -= add;
        }
        if mapped.values.iter().flatten().any(|v| !v.is_finite()) {
            return Err(Error::Numerical("objective step force transfer"));
        }
        Ok(mapped)
    }
}
