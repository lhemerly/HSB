//! History-bearing, work-conjugate midpoint interface transfer.
use super::{ObjectiveMortar, ObjectiveSecant, ObjectiveSecantOptions, cancel, cross, sub};
use crate::surface_overlap::MortarTransfer;
use hemo_core::{Error, Result};

/// Explicit admission limits for midpoint and endpoint wall kinematics.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(
    feature = "p2-fsi-circulation",
    derive(serde::Serialize, serde::Deserialize)
)]
#[cfg_attr(feature = "p2-fsi-circulation", serde(deny_unknown_fields))]
pub struct ObjectiveMidpointOptions {
    pub secant: ObjectiveSecantOptions,
    pub absolute_stage_velocity_tolerance_m_s: f64,
    pub relative_stage_velocity_tolerance: f64,
    pub absolute_endpoint_velocity_tolerance_m_s: f64,
    pub relative_endpoint_velocity_tolerance: f64,
    /// Reservation for construction and stage-velocity verification. It
    /// excludes nested solver vector operations and allocation costs.
    pub maximum_total_work: usize,
}

#[derive(Debug, Clone, Copy)]
pub struct ObjectiveMidpointDiagnostics {
    pub stage_velocity_error_m_s: f64,
    pub stage_velocity_tolerance_m_s: f64,
    pub endpoint_velocity_error_m_s: f64,
    pub endpoint_velocity_tolerance_m_s: f64,
    pub construction_work_bound: usize,
}

/// Limits for a stage force and moment check about a common fixed origin.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(
    feature = "p2-fsi-circulation",
    derive(serde::Serialize, serde::Deserialize)
)]
#[cfg_attr(feature = "p2-fsi-circulation", serde(deny_unknown_fields))]
pub struct ObjectiveMidpointForceLimits {
    pub absolute_power_tolerance_w: f64,
    pub relative_power_tolerance: f64,
    pub absolute_resultant_tolerance_n: f64,
    pub relative_resultant_tolerance: f64,
    pub absolute_moment_tolerance_nm: f64,
    pub relative_moment_tolerance: f64,
    /// Reservation for one transpose transfer and outer balance visits.
    pub maximum_total_work: usize,
}

/// An admitted force transfer and its explicit stage-balance measurements.
#[derive(Debug)]
pub struct ObjectiveMidpointForce {
    pub structural: MortarTransfer,
    pub fluid_power_w: f64,
    pub structural_power_w: f64,
    pub power_residual_w: f64,
    pub resultant_residual_n: [f64; 3],
    pub moment_residual_nm: [f64; 3],
    pub work_bound: usize,
}

/// A midpoint path transfer retaining the discrete endpoint wall history.
/// It does not contain fluid or structural states and is not an FSI step.
#[derive(Debug)]
pub struct ObjectiveMidpointStep<'a, 'm> {
    secant: ObjectiveSecant<'a, 'm>,
    old_displacement: Vec<[f64; 3]>,
    displacement: Vec<[f64; 3]>,
    structural_stage_velocity: Vec<[f64; 3]>,
    structural_endpoint_velocity: Vec<[f64; 3]>,
    wall_stage_velocity: Vec<[f64; 3]>,
    wall_endpoint_velocity: Vec<[f64; 3]>,
    transfer_work_limit: usize,
    diagnostics: ObjectiveMidpointDiagnostics,
    #[cfg(feature = "p2-fsi-circulation")]
    history: ObjectiveMidpointStepHistory,
}

/// Exact inputs for reconstructing one accepted midpoint transfer.
#[cfg(feature = "p2-fsi-circulation")]
#[derive(Debug, Clone, serde::Serialize, serde::Deserialize)]
#[serde(deny_unknown_fields)]
pub(crate) struct ObjectiveMidpointStepHistory {
    pub(crate) old_displacement: Vec<[f64; 3]>,
    pub(crate) new_displacement: Vec<[f64; 3]>,
    pub(crate) old_velocity: Vec<[f64; 3]>,
    pub(crate) old_wall_velocity: Vec<[f64; 3]>,
    pub(crate) dt_s: f64,
    pub(crate) options: ObjectiveMidpointOptions,
}

fn valid_tolerances(abs: f64, rel: f64) -> bool {
    abs.is_finite()
        && abs >= 0.
        && rel.is_finite()
        && (0. ..=1.).contains(&rel)
        && (abs > 0. || rel > 0.)
}
fn max_abs(values: [f64; 3]) -> f64 {
    values.into_iter().fold(0f64, |a, x| a.max(x.abs()))
}
fn admit(error: f64, scale: f64, absolute: f64, relative: f64, label: &'static str) -> Result<f64> {
    let tolerance = absolute + relative * scale;
    if !error.is_finite() || !scale.is_finite() || !tolerance.is_finite() {
        return Err(Error::Numerical(label));
    }
    if error > tolerance {
        return Err(Error::Numerical(label));
    }
    Ok(tolerance)
}

impl<'m> ObjectiveMortar<'m> {
    /// Start midpoint history from the instantaneous old-state wall tangent.
    pub fn midpoint_step<'a>(
        &'a self,
        old_displacement: &[[f64; 3]],
        new_displacement: &[[f64; 3]],
        old_velocity: &[[f64; 3]],
        dt_s: f64,
        options: ObjectiveMidpointOptions,
        cancelled: impl Fn() -> bool,
    ) -> Result<ObjectiveMidpointStep<'a, 'm>> {
        self.midpoint_step_impl(
            None,
            old_displacement,
            new_displacement,
            old_velocity,
            dt_s,
            0.,
            0.,
            None,
            options,
            &cancelled,
        )
    }

    /// Continue using the exact prior structural and wall endpoint history.
    pub fn continue_midpoint_step<'a>(
        &'a self,
        previous: &ObjectiveMidpointStep<'_, 'm>,
        new_displacement: &[[f64; 3]],
        dt_s: f64,
        options: ObjectiveMidpointOptions,
        cancelled: impl Fn() -> bool,
    ) -> Result<ObjectiveMidpointStep<'a, 'm>> {
        self.midpoint_step_impl(
            Some(previous),
            &previous.displacement,
            new_displacement,
            &previous.structural_endpoint_velocity,
            dt_s,
            0.,
            0.,
            None,
            options,
            &cancelled,
        )
    }

    /// Continue from a caller state within explicit tolerances of prior history.
    #[allow(clippy::too_many_arguments)]
    pub fn continue_midpoint_step_with_state<'a>(
        &'a self,
        previous: &ObjectiveMidpointStep<'_, 'm>,
        old_displacement: &[[f64; 3]],
        new_displacement: &[[f64; 3]],
        old_velocity: &[[f64; 3]],
        dt_s: f64,
        history_displacement_tolerance_m: f64,
        history_velocity_tolerance_m_s: f64,
        options: ObjectiveMidpointOptions,
        cancelled: impl Fn() -> bool,
    ) -> Result<ObjectiveMidpointStep<'a, 'm>> {
        self.midpoint_step_impl(
            Some(previous),
            old_displacement,
            new_displacement,
            old_velocity,
            dt_s,
            history_displacement_tolerance_m,
            history_velocity_tolerance_m_s,
            None,
            options,
            &cancelled,
        )
    }

    #[allow(clippy::too_many_arguments)]
    fn midpoint_step_impl<'a>(
        &'a self,
        previous: Option<&ObjectiveMidpointStep<'_, 'm>>,
        old: &[[f64; 3]],
        new: &[[f64; 3]],
        old_velocity: &[[f64; 3]],
        dt: f64,
        history_u: f64,
        history_v: f64,
        restored_wall: Option<&[[f64; 3]]>,
        options: ObjectiveMidpointOptions,
        cancelled: &impl Fn() -> bool,
    ) -> Result<ObjectiveMidpointStep<'a, 'm>> {
        cancel(cancelled)?;
        if !dt.is_finite()
            || dt <= 0.
            || !history_u.is_finite()
            || history_u < 0.
            || !history_v.is_finite()
            || history_v < 0.
            || !valid_tolerances(
                options.absolute_stage_velocity_tolerance_m_s,
                options.relative_stage_velocity_tolerance,
            )
            || !valid_tolerances(
                options.absolute_endpoint_velocity_tolerance_m_s,
                options.relative_endpoint_velocity_tolerance,
            )
        {
            return Err(Error::InvalidInput("objective midpoint options"));
        }
        let ns = self
            .base
            .overlap
            .transfer
            .structural_mesh()
            .vertices_m()
            .len();
        let nf = self.gaps.len();
        if old.len() != ns
            || new.len() != ns
            || old_velocity.len() != ns
            || old_velocity.iter().flatten().any(|v| !v.is_finite())
        {
            return Err(Error::InvalidInput("objective midpoint structural history"));
        }
        let bound = options
            .secant
            .maximum_total_work
            .checked_mul(2)
            .and_then(|v| {
                self.base
                    .options
                    .maximum_work
                    .checked_mul(2)
                    .and_then(|w| v.checked_add(w))
            })
            .and_then(|v| {
                ns.checked_add(nf)
                    .and_then(|n| n.checked_mul(8))
                    .and_then(|n| v.checked_add(n))
            })
            .ok_or(Error::ResourceLimit("objective midpoint work"))?;
        if bound > options.maximum_total_work {
            return Err(Error::ResourceLimit("objective midpoint work"));
        }
        if let Some(p) = previous {
            if !std::ptr::eq(self, p.secant.end().mortar)
                || p.displacement.len() != ns
                || p.structural_endpoint_velocity.len() != ns
                || p.wall_endpoint_velocity.len() != nf
            {
                return Err(Error::InvalidInput("objective midpoint history mismatch"));
            }
            for (i, ((u, prior_u), (v, prior_v))) in old
                .iter()
                .zip(&p.displacement)
                .zip(old_velocity.iter().zip(&p.structural_endpoint_velocity))
                .enumerate()
            {
                if i % 4096 == 0 {
                    cancel(cancelled)?;
                }
                for k in 0..3 {
                    if !u[k].is_finite()
                        || (u[k] - prior_u[k]).abs() > history_u
                        || (v[k] - prior_v[k]).abs() > history_v
                    {
                        return Err(Error::InvalidInput("objective midpoint history mismatch"));
                    }
                }
            }
        }
        let secant = self.secant(old, new, options.secant, cancelled)?;
        let old_wall = if let Some(values) = restored_wall {
            if previous.is_some()
                || values.len() != nf
                || values.iter().flatten().any(|v| !v.is_finite())
            {
                return Err(Error::InvalidInput(
                    "objective midpoint restored wall history",
                ));
            }
            values.to_vec()
        } else if let Some(p) = previous {
            p.wall_endpoint_velocity.clone()
        } else {
            secant.start().velocity(old_velocity, cancelled)?.values
        };
        let mut structural_stage = Vec::with_capacity(ns);
        let mut structural_endpoint = Vec::with_capacity(ns);
        for (i, ((a, b), v)) in old.iter().zip(new).zip(old_velocity).enumerate() {
            if i % 4096 == 0 {
                cancel(cancelled)?;
            }
            let mid = std::array::from_fn(|k| (b[k] - a[k]) / dt);
            let end = std::array::from_fn(|k| 2. * mid[k] - v[k]);
            structural_stage.push(mid);
            structural_endpoint.push(end);
        }
        if structural_stage
            .iter()
            .chain(&structural_endpoint)
            .flatten()
            .any(|x| !x.is_finite())
        {
            return Err(Error::Numerical("objective midpoint velocity"));
        }
        let mapped = secant.velocity(&structural_stage, cancelled)?.values;
        let endpoint_tangent = secant
            .end()
            .velocity(&structural_endpoint, cancelled)?
            .values;
        let mut wall_stage = Vec::with_capacity(nf);
        let mut wall_endpoint = Vec::with_capacity(nf);
        let mut stage_error = 0f64;
        let mut stage_scale = 0f64;
        let mut endpoint_error = 0f64;
        let mut endpoint_scale = 0f64;
        for (i, (((a, b), prior), (m, tangent))) in secant
            .start()
            .displacement_m()
            .iter()
            .zip(secant.end().displacement_m())
            .zip(&old_wall)
            .zip(mapped.iter().zip(&endpoint_tangent))
            .enumerate()
        {
            if i % 4096 == 0 {
                cancel(cancelled)?;
            }
            let mid: [f64; 3] = std::array::from_fn(|k| (b[k] - a[k]) / dt);
            let end: [f64; 3] = std::array::from_fn(|k| 2. * mid[k] - prior[k]);
            if mid.iter().chain(&end).any(|x| !x.is_finite()) {
                return Err(Error::Numerical("objective midpoint wall velocity"));
            }
            for k in 0..3 {
                stage_error = stage_error.max((mid[k] - m[k]).abs());
                stage_scale = stage_scale.max(mid[k].abs()).max(m[k].abs());
                endpoint_error = endpoint_error.max((end[k] - tangent[k]).abs());
                endpoint_scale = endpoint_scale.max(end[k].abs()).max(tangent[k].abs());
            }
            wall_stage.push(mid);
            wall_endpoint.push(end);
        }
        let stage_tolerance = admit(
            stage_error,
            stage_scale,
            options.absolute_stage_velocity_tolerance_m_s,
            options.relative_stage_velocity_tolerance,
            "objective midpoint stage velocity",
        )?;
        let endpoint_tolerance = admit(
            endpoint_error,
            endpoint_scale,
            options.absolute_endpoint_velocity_tolerance_m_s,
            options.relative_endpoint_velocity_tolerance,
            "objective midpoint endpoint velocity",
        )?;
        cancel(cancelled)?;
        Ok(ObjectiveMidpointStep {
            secant,
            old_displacement: old.to_vec(),
            displacement: new.to_vec(),
            structural_stage_velocity: structural_stage,
            structural_endpoint_velocity: structural_endpoint,
            wall_stage_velocity: wall_stage,
            wall_endpoint_velocity: wall_endpoint,
            transfer_work_limit: options.secant.maximum_total_work,
            diagnostics: ObjectiveMidpointDiagnostics {
                stage_velocity_error_m_s: stage_error,
                stage_velocity_tolerance_m_s: stage_tolerance,
                endpoint_velocity_error_m_s: endpoint_error,
                endpoint_velocity_tolerance_m_s: endpoint_tolerance,
                construction_work_bound: bound,
            },
            #[cfg(feature = "p2-fsi-circulation")]
            history: ObjectiveMidpointStepHistory {
                old_displacement: old.to_vec(),
                new_displacement: new.to_vec(),
                old_velocity: old_velocity.to_vec(),
                old_wall_velocity: old_wall,
                dt_s: dt,
                options,
            },
        })
    }

    /// Reconstruct a transfer from bounded, previously accepted inputs.
    #[cfg(feature = "p2-fsi-circulation")]
    pub(crate) fn restore_midpoint_step_history<'a>(
        &'a self,
        history: ObjectiveMidpointStepHistory,
        maximum_work: usize,
        cancelled: impl Fn() -> bool,
    ) -> Result<ObjectiveMidpointStep<'a, 'm>> {
        if history.options.maximum_total_work > maximum_work {
            return Err(Error::ResourceLimit("objective midpoint checkpoint work"));
        }
        self.midpoint_step_impl(
            None,
            &history.old_displacement,
            &history.new_displacement,
            &history.old_velocity,
            history.dt_s,
            0.,
            0.,
            Some(&history.old_wall_velocity),
            history.options,
            &cancelled,
        )
    }
}

impl ObjectiveMidpointStep<'_, '_> {
    #[cfg(feature = "p2-fsi-circulation")]
    pub(crate) fn checkpoint_history(&self) -> &ObjectiveMidpointStepHistory {
        &self.history
    }
    pub fn belongs_to(&self, mortar: &ObjectiveMortar<'_>) -> bool {
        std::ptr::eq(self.secant.end().mortar, mortar)
    }
    pub fn secant(&self) -> &ObjectiveSecant<'_, '_> {
        &self.secant
    }
    pub fn structural_displacement_m(&self) -> &[[f64; 3]] {
        &self.displacement
    }
    pub fn structural_stage_velocity_m_s(&self) -> &[[f64; 3]] {
        &self.structural_stage_velocity
    }
    pub fn structural_endpoint_velocity_m_s(&self) -> &[[f64; 3]] {
        &self.structural_endpoint_velocity
    }
    pub fn wall_stage_velocity_m_s(&self) -> &[[f64; 3]] {
        &self.wall_stage_velocity
    }
    pub fn wall_endpoint_velocity_m_s(&self) -> &[[f64; 3]] {
        &self.wall_endpoint_velocity
    }
    pub fn diagnostics(&self) -> ObjectiveMidpointDiagnostics {
        self.diagnostics
    }

    /// Transfer forces and require stage power, resultant and moment balances.
    /// Positions are arithmetic midpoints of the old and new endpoint meshes;
    /// a consumer must check any different geometry used by its own solver.
    pub fn distribute_forces(
        &self,
        forces: &[[f64; 3]],
        limits: ObjectiveMidpointForceLimits,
        cancelled: impl Fn() -> bool,
    ) -> Result<ObjectiveMidpointForce> {
        cancel(&cancelled)?;
        if !valid_tolerances(
            limits.absolute_power_tolerance_w,
            limits.relative_power_tolerance,
        ) || !valid_tolerances(
            limits.absolute_resultant_tolerance_n,
            limits.relative_resultant_tolerance,
        ) || !valid_tolerances(
            limits.absolute_moment_tolerance_nm,
            limits.relative_moment_tolerance,
        ) {
            return Err(Error::InvalidInput("objective midpoint force limits"));
        }
        let mortar = self.secant.end().mortar;
        let ns = self.displacement.len();
        let nf = mortar.fluid_vertices().len();
        if forces.len() != nf || forces.iter().flatten().any(|x| !x.is_finite()) {
            return Err(Error::InvalidInput("objective midpoint forces"));
        }
        let bound = self
            .transfer_work_limit
            .checked_add(ns)
            .and_then(|v| v.checked_add(nf))
            .ok_or(Error::ResourceLimit("objective midpoint force work"))?;
        if bound > limits.maximum_total_work {
            return Err(Error::ResourceLimit("objective midpoint force work"));
        }
        let structural = self.secant.distribute_forces(forces, &cancelled)?;
        let fluid_ref = mortar.base.overlap.transfer.fluid_mesh();
        let solid_ref = mortar.base.overlap.transfer.structural_mesh();
        let origin = fluid_ref.vertices_m()[mortar.fluid_vertices()[0]];
        let origin = [origin.x, origin.y, origin.z];
        let mut fp = 0.;
        let mut sp = 0.;
        let mut fsum = [0.; 3];
        let mut ssum = [0.; 3];
        let mut fm = [0.; 3];
        let mut sm = [0.; 3];
        for (i, (((&node, force), (a, b)), vel)) in mortar
            .fluid_vertices()
            .iter()
            .zip(forces)
            .zip(
                self.secant
                    .start()
                    .displacement_m()
                    .iter()
                    .zip(self.secant.end().displacement_m()),
            )
            .zip(&self.wall_stage_velocity)
            .enumerate()
        {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            let point = fluid_ref.vertices_m()[node];
            let position = [point.x, point.y, point.z];
            let mid = std::array::from_fn(|k| position[k] - origin[k] + 0.5 * a[k] + 0.5 * b[k]);
            let moment = cross(mid, *force);
            for k in 0..3 {
                fp += force[k] * vel[k];
                fsum[k] += force[k];
                fm[k] += moment[k];
            }
        }
        for (i, (((point, force), (a, b)), vel)) in solid_ref
            .vertices_m()
            .iter()
            .zip(&structural.values)
            .zip(self.old_displacement.iter().zip(&self.displacement))
            .zip(&self.structural_stage_velocity)
            .enumerate()
        {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            let position = [point.x, point.y, point.z];
            let mid = std::array::from_fn(|k| position[k] - origin[k] + 0.5 * a[k] + 0.5 * b[k]);
            let moment = cross(mid, *force);
            for k in 0..3 {
                sp += force[k] * vel[k];
                ssum[k] += force[k];
                sm[k] += moment[k];
            }
        }
        let resultant = sub(fsum, ssum);
        let moment = sub(fm, sm);
        let power = fp - sp;
        if [fp, sp, power].iter().any(|x| !x.is_finite())
            || fsum
                .iter()
                .chain(&ssum)
                .chain(&fm)
                .chain(&sm)
                .chain(&resultant)
                .chain(&moment)
                .any(|x| !x.is_finite())
        {
            return Err(Error::Numerical("objective midpoint force balance"));
        }
        admit(
            power.abs(),
            fp.abs().max(sp.abs()),
            limits.absolute_power_tolerance_w,
            limits.relative_power_tolerance,
            "objective midpoint power",
        )?;
        admit(
            max_abs(resultant),
            max_abs(fsum).max(max_abs(ssum)),
            limits.absolute_resultant_tolerance_n,
            limits.relative_resultant_tolerance,
            "objective midpoint resultant",
        )?;
        admit(
            max_abs(moment),
            max_abs(fm).max(max_abs(sm)),
            limits.absolute_moment_tolerance_nm,
            limits.relative_moment_tolerance,
            "objective midpoint moment",
        )?;
        cancel(&cancelled)?;
        Ok(ObjectiveMidpointForce {
            structural,
            fluid_power_w: fp,
            structural_power_w: sp,
            power_residual_w: power,
            resultant_residual_n: resultant,
            moment_residual_nm: moment,
            work_bound: bound,
        })
    }
}
