//! Bounded path-integrated tangent transfer for objective interface motion.
use super::{Frame, ObjectiveMortar, ObjectiveState, add, cancel, cross, frame, norm, sub};
use crate::surface_overlap::{MortarDiagnostics, MortarTransfer};
use hemo_core::{Error, Result};

/// Admission and work limits for one straight displacement path.
#[derive(Debug, Clone, Copy, PartialEq)]
#[cfg_attr(
    feature = "p2-fsi-circulation",
    derive(serde::Serialize, serde::Deserialize)
)]
#[cfg_attr(feature = "p2-fsi-circulation", serde(deny_unknown_fields))]
pub struct ObjectiveSecantOptions {
    /// Number of equal path panels; each uses four Gauss-Legendre points.
    pub quadrature_panels: usize,
    /// Maximum absolute component error in the displacement secant, in metres.
    pub absolute_displacement_tolerance_m: f64,
    /// Relative tolerance scaled by the larger secant or transferred increment.
    pub relative_displacement_tolerance: f64,
    /// Maximum interval checks used to bound anchor geometry over the path.
    pub maximum_path_intervals: usize,
    /// Bounds nested mortar face/sample budgets and selected outer vector and
    /// interval visits. Underlying solver vector operations and allocation
    /// costs are excluded; this is not a bound on CPU time or memory in bytes.
    pub maximum_total_work: usize,
}

#[derive(Debug, Clone, Copy)]
pub struct ObjectiveSecantDiagnostics {
    pub quadrature_points: usize,
    pub path_intervals_checked: usize,
    pub maximum_displacement_error_m: f64,
    pub displacement_tolerance_m: f64,
    /// Reserved nested mortar budgets and selected outer visits, not CPU time.
    pub construction_work_bound: usize,
}

/// A frozen path-averaged tangent and its matching transpose.
///
/// This is a stage transfer, not a Newmark endpoint velocity operator. The
/// interval bounds certify anchor geometry conservatively in floating point;
/// they do not certify the intervening volume mesh or contact geometry.
#[derive(Debug)]
pub struct ObjectiveSecant<'a, 'm> {
    mortar: &'a ObjectiveMortar<'m>,
    start: ObjectiveState<'a, 'm>,
    end: ObjectiveState<'a, 'm>,
    samples: Vec<(f64, ObjectiveState<'a, 'm>)>,
    maximum_total_work: usize,
    diagnostics: ObjectiveSecantDiagnostics,
}

const POINTS: [f64; 4] = [
    0.069_431_844_202_973_71,
    0.330_009_478_207_571_87,
    0.669_990_521_792_428_1,
    0.930_568_155_797_026_2,
];
const WEIGHTS: [f64; 4] = [
    0.173_927_422_568_726_92,
    0.326_072_577_431_273_07,
    0.326_072_577_431_273_07,
    0.173_927_422_568_726_92,
];

fn reservation(
    points: usize,
    base: usize,
    solid: usize,
    fluid: usize,
    intervals: usize,
) -> Result<usize> {
    let calls = points.checked_mul(2).and_then(|v| v.checked_add(2));
    let transfer = calls.and_then(|v| v.checked_mul(base));
    let samples = solid.checked_add(fluid).and_then(|v| v.checked_mul(points));
    let endpoints = solid.checked_add(fluid).and_then(|v| v.checked_mul(3));
    transfer
        .and_then(|v| samples.and_then(|s| v.checked_add(s)))
        .and_then(|v| endpoints.and_then(|e| v.checked_add(e)))
        .and_then(|v| v.checked_add(intervals))
        .ok_or(Error::ResourceLimit("objective secant work"))
}

fn path_intervals(
    start: Frame,
    end: Frame,
    mortar: &ObjectiveMortar<'_>,
    maximum: usize,
    cancelled: &impl Fn() -> bool,
) -> Result<usize> {
    let da = sub(end.a, start.a);
    let db = sub(end.b, start.b);
    let na = norm(da);
    let nb = norm(db);
    let mut pending = vec![(0., 1.)];
    let mut checked = 0usize;
    while let Some((lo, hi)) = pending.pop() {
        cancel(cancelled)?;
        checked = checked
            .checked_add(1)
            .ok_or(Error::ResourceLimit("objective secant path"))?;
        if checked > maximum {
            return Err(Error::ResourceLimit("objective secant path"));
        }
        let mid = 0.5 * lo + 0.5 * hi;
        let a = add(start.a, da.map(|x| x * mid));
        let b = add(start.b, db.map(|x| x * mid));
        // A rejected midpoint is a real sampled invalid configuration.
        frame(a, b, mortar.options)?;
        let an = norm(a);
        let bn = norm(b);
        let radius = 0.5 * (hi - lo);
        let ra = radius * na;
        let rb = radius * nb;
        // Inflate interval bounds to account conservatively for floating-point
        // arithmetic. This is not an exact-predicate geometry certificate.
        let pad = 128. * f64::EPSILON * (1. + an + bn + ra + rb);
        let a_low = an - ra - pad;
        let b_low = bn - rb - pad;
        let a_high = an + ra + pad;
        let b_high = bn + rb + pad;
        let cross_low = norm(cross(a, b)) - ra * bn - rb * an - ra * rb - pad;
        let options = mortar.options;
        if a_low >= options.minimum_current_edge_ratio
            && b_low >= options.minimum_current_edge_ratio
            && a_high <= options.maximum_current_edge_ratio
            && b_high <= options.maximum_current_edge_ratio
            && cross_low >= options.minimum_sine_angle * a_high * b_high
        {
            continue;
        }
        if mid <= lo || mid >= hi {
            return Err(Error::Numerical("objective secant path resolution"));
        }
        pending.push((mid, hi));
        pending.push((lo, mid));
    }
    Ok(checked)
}

impl<'m> ObjectiveMortar<'m> {
    /// Integrate frozen tangents along a straight structural displacement path.
    ///
    /// The same quadrature weights are used for the tangent and its transpose.
    /// Construction admits the operator only if its displacement secant is
    /// within the caller's tolerance and the anchor path passes conservative
    /// interval bounds. Work and geometry outside the interface are not tested.
    pub fn secant<'a>(
        &'a self,
        old: &[[f64; 3]],
        new: &[[f64; 3]],
        options: ObjectiveSecantOptions,
        cancelled: impl Fn() -> bool,
    ) -> Result<ObjectiveSecant<'a, 'm>> {
        cancel(&cancelled)?;
        if !(1..=64).contains(&options.quadrature_panels)
            || !(1..=16_384).contains(&options.maximum_path_intervals)
            || !options.absolute_displacement_tolerance_m.is_finite()
            || options.absolute_displacement_tolerance_m < 0.
            || !options.relative_displacement_tolerance.is_finite()
            || !(0. ..=1.).contains(&options.relative_displacement_tolerance)
            || (options.absolute_displacement_tolerance_m == 0.
                && options.relative_displacement_tolerance == 0.)
        {
            return Err(Error::InvalidInput("objective secant options"));
        }
        let solid = self
            .base
            .overlap
            .transfer
            .structural_mesh()
            .vertices_m()
            .len();
        let fluid = self.gaps.len();
        let points = options.quadrature_panels * POINTS.len();
        let bound = reservation(
            points,
            self.base.options.maximum_work,
            solid,
            fluid,
            options.maximum_path_intervals,
        )?;
        if bound > options.maximum_total_work {
            return Err(Error::ResourceLimit("objective secant work"));
        }
        if old.len() != solid || new.len() != solid {
            return Err(Error::InvalidInput("objective secant displacement"));
        }
        let start = self.state(old, &cancelled)?;
        let end = self.state(new, &cancelled)?;
        let interval_count = path_intervals(
            start.frame,
            end.frame,
            self,
            options.maximum_path_intervals,
            &cancelled,
        )?;
        let mut increment = Vec::with_capacity(solid);
        for (i, (a, b)) in old.iter().zip(new).enumerate() {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            increment.push(std::array::from_fn(|k| b[k] - a[k]));
        }
        if increment.iter().flatten().any(|x| !x.is_finite()) {
            return Err(Error::Numerical("objective secant increment"));
        }
        let mut mapped = vec![[0.; 3]; fluid];
        let mut samples = Vec::with_capacity(points);
        for panel in 0..options.quadrature_panels {
            for (&point, &weight) in POINTS.iter().zip(&WEIGHTS) {
                cancel(&cancelled)?;
                let t = (panel as f64 + point) / options.quadrature_panels as f64;
                let weight = weight / options.quadrature_panels as f64;
                let mut path = Vec::with_capacity(solid);
                for (i, (a, d)) in old.iter().zip(&increment).enumerate() {
                    if i % 4096 == 0 {
                        cancel(&cancelled)?;
                    }
                    path.push(std::array::from_fn(|k| a[k] + t * d[k]));
                }
                let state = self.state(&path, &cancelled)?;
                let transfer = state.velocity(&increment, &cancelled)?;
                for (i, (out, value)) in mapped.iter_mut().zip(&transfer.values).enumerate() {
                    if i % 4096 == 0 {
                        cancel(&cancelled)?;
                    }
                    for k in 0..3 {
                        out[k] += weight * value[k];
                    }
                }
                samples.push((weight, state));
            }
        }
        if mapped.iter().flatten().any(|x| !x.is_finite()) {
            return Err(Error::Numerical("objective secant transfer"));
        }
        let mut error = 0f64;
        let mut scale = 0f64;
        for (i, ((a, b), value)) in start
            .displacement_m()
            .iter()
            .zip(end.displacement_m())
            .zip(&mapped)
            .enumerate()
        {
            if i % 4096 == 0 {
                cancel(&cancelled)?;
            }
            for k in 0..3 {
                let difference = b[k] - a[k];
                error = error.max((difference - value[k]).abs());
                scale = scale.max(difference.abs()).max(value[k].abs());
            }
        }
        let tolerance = options.absolute_displacement_tolerance_m
            + options.relative_displacement_tolerance * scale;
        if !error.is_finite() || !tolerance.is_finite() {
            return Err(Error::Numerical("objective secant residual"));
        }
        if error > tolerance {
            return Err(Error::Numerical("objective secant did not meet tolerance"));
        }
        cancel(&cancelled)?;
        Ok(ObjectiveSecant {
            mortar: self,
            start,
            end,
            samples,
            maximum_total_work: options.maximum_total_work,
            diagnostics: ObjectiveSecantDiagnostics {
                quadrature_points: points,
                path_intervals_checked: interval_count,
                maximum_displacement_error_m: error,
                displacement_tolerance_m: tolerance,
                construction_work_bound: bound,
            },
        })
    }
}

impl ObjectiveSecant<'_, '_> {
    pub fn start(&self) -> &ObjectiveState<'_, '_> {
        &self.start
    }
    pub fn end(&self) -> &ObjectiveState<'_, '_> {
        &self.end
    }
    pub fn diagnostics(&self) -> ObjectiveSecantDiagnostics {
        self.diagnostics
    }

    /// Apply the frozen path-averaged tangent to an arbitrary structural vector.
    pub fn velocity(
        &self,
        velocity: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<MortarTransfer> {
        self.transfer(velocity, false, &cancelled)
    }
    /// Apply the exact quadrature transpose to fluid forces, up to solve error.
    pub fn distribute_forces(
        &self,
        forces: &[[f64; 3]],
        cancelled: impl Fn() -> bool,
    ) -> Result<MortarTransfer> {
        self.transfer(forces, true, &cancelled)
    }
    fn transfer(
        &self,
        input: &[[f64; 3]],
        force: bool,
        cancelled: &impl Fn() -> bool,
    ) -> Result<MortarTransfer> {
        cancel(cancelled)?;
        let solid = self
            .mortar
            .base
            .overlap
            .transfer
            .structural_mesh()
            .vertices_m()
            .len();
        let fluid = self.mortar.gaps.len();
        let (expected, output) = if force {
            (fluid, solid)
        } else {
            (solid, fluid)
        };
        if input.len() != expected || input.iter().flatten().any(|x| !x.is_finite()) {
            return Err(Error::InvalidInput("objective secant transfer input"));
        }
        let per = self
            .mortar
            .base
            .options
            .maximum_work
            .checked_add(expected)
            .and_then(|v| v.checked_add(output))
            .ok_or(Error::ResourceLimit("objective secant transfer work"))?;
        let bound = per
            .checked_mul(self.samples.len())
            .and_then(|v| v.checked_add(output))
            .ok_or(Error::ResourceLimit("objective secant transfer work"))?;
        if bound > self.maximum_total_work {
            return Err(Error::ResourceLimit("objective secant transfer work"));
        }
        let mut values = vec![[0.; 3]; output];
        let mut diagnostics = MortarDiagnostics {
            iterations: 0,
            maximum_relative_true_residual: 0.,
            work: 0,
        };
        for (weight, state) in &self.samples {
            cancel(cancelled)?;
            let sample = if force {
                state.distribute_forces(input, cancelled)?
            } else {
                state.velocity(input, cancelled)?
            };
            diagnostics.iterations = diagnostics
                .iterations
                .checked_add(sample.diagnostics.iterations)
                .ok_or(Error::ResourceLimit("objective secant iterations"))?;
            diagnostics.work = diagnostics
                .work
                .checked_add(sample.diagnostics.work)
                .ok_or(Error::ResourceLimit("objective secant transfer work"))?;
            diagnostics.maximum_relative_true_residual = diagnostics
                .maximum_relative_true_residual
                .max(sample.diagnostics.maximum_relative_true_residual);
            for (i, (out, value)) in values.iter_mut().zip(&sample.values).enumerate() {
                if i % 4096 == 0 {
                    cancel(cancelled)?;
                }
                for k in 0..3 {
                    out[k] += weight * value[k];
                }
            }
        }
        if values.iter().flatten().any(|x| !x.is_finite()) {
            return Err(Error::Numerical("objective secant transfer"));
        }
        cancel(cancelled)?;
        Ok(MortarTransfer {
            values,
            diagnostics,
        })
    }
}
