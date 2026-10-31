//! Bounded Newton-CG solve for the finite-strain P1 solid.
//!
//! The tangent must have positive curvature on free degrees of freedom. This
//! solver fails rather than silently regularizing an indefinite tangent; it is
//! not a general post-buckling or near-incompressible solver.
use super::{Evaluation, Limits, Material, active, evaluate, tangent_action};
use crate::Constraint;
use hemo_core::{Error, Result};
use hemo_geom::volume::TetrahedralMesh;

#[derive(Clone, Copy, Debug)]
pub struct Options {
    pub limits: Limits,
    pub relative_tolerance: f64,
    pub absolute_tolerance_n: f64,
    pub linear_relative_tolerance: f64,
    pub maximum_newton_iterations: usize,
    pub maximum_linear_iterations: usize,
    pub maximum_backtracks: usize,
    /// Upper bound for cell visits across residual and tangent applications.
    pub maximum_cell_applications: usize,
}

impl Default for Options {
    fn default() -> Self {
        Self {
            limits: Limits::default(),
            relative_tolerance: 1e-8,
            absolute_tolerance_n: 1e-9,
            linear_relative_tolerance: 1e-6,
            maximum_newton_iterations: 20,
            maximum_linear_iterations: 300,
            maximum_backtracks: 16,
            maximum_cell_applications: 100_000_000,
        }
    }
}

#[derive(Debug)]
pub struct Solution {
    pub displacement_m: Vec<[f64; 3]>,
    pub evaluation: Evaluation,
    /// Constraint forces exerted on the body, zero on free degrees of freedom.
    pub reaction_force_n: Vec<[f64; 3]>,
    pub free_residual_norm_n: f64,
    pub iterations: usize,
    pub linear_iterations: usize,
}

fn dot(a: &[[f64; 3]], b: &[[f64; 3]]) -> f64 {
    a.iter()
        .zip(b)
        .flat_map(|(x, y)| (0..3).map(move |i| x[i] * y[i]))
        .sum()
}
fn norm(a: &[[f64; 3]]) -> Result<f64> {
    let value = a.iter().flatten().fold(0.0_f64, |n, &x| n.hypot(x));
    if !value.is_finite() {
        return Err(Error::Numerical("hyperelastic residual overflow"));
    }
    Ok(value)
}
#[derive(Clone, Copy)]
pub(super) struct DiagonalShift<'a> {
    pub diagonal: &'a [f64],
    pub center: &'a [[f64; 3]],
}

pub(super) struct Problem<'a> {
    pub mesh: &'a TetrahedralMesh,
    pub material: Material,
    pub initial_displacement_m: &'a [[f64; 3]],
    pub external_force_n: &'a [[f64; 3]],
    pub constraints: &'a [Constraint],
    pub options: Options,
    pub shift: Option<DiagonalShift<'a>>,
    pub active: Option<active::Field<'a>>,
}

fn free_residual(
    external: &[[f64; 3]],
    internal: &[[f64; 3]],
    fixed: &[[bool; 3]],
    displacement: &[[f64; 3]],
    shift: Option<DiagonalShift<'_>>,
) -> Vec<[f64; 3]> {
    external
        .iter()
        .zip(internal)
        .zip(fixed)
        .enumerate()
        .map(|(vertex, ((f, p), c))| {
            std::array::from_fn(|i| {
                if c[i] {
                    0.0
                } else {
                    let shifted = shift.map_or(0.0, |s| {
                        s.diagonal[vertex] * (displacement[vertex][i] - s.center[vertex][i])
                    });
                    f[i] - p[i] - shifted
                }
            })
        })
        .collect()
}

/// Solve equilibrium from an explicit initial field and nodal loads.
///
/// Constraints are prescribed components in the reference coordinates; the
/// corresponding values replace the initial field. Loads are fixed nodal
/// forces, not follower loads. A fresh residual is checked before return.
pub fn solve(
    mesh: &TetrahedralMesh,
    material: Material,
    initial_displacement_m: &[[f64; 3]],
    external_force_n: &[[f64; 3]],
    constraints: &[Constraint],
    options: Options,
    cancelled: impl Fn() -> bool,
) -> Result<Solution> {
    solve_problem(
        Problem {
            mesh,
            material,
            initial_displacement_m,
            external_force_n,
            constraints,
            options,
            shift: None,
            active: None,
        },
        cancelled,
    )
}

/// Solve equilibrium with a fixed prescribed active fiber stress in each cell.
/// The returned strain energy is passive only; activation supplies active work.
#[allow(clippy::too_many_arguments)]
pub fn solve_active(
    mesh: &TetrahedralMesh,
    material: Material,
    initial_displacement_m: &[[f64; 3]],
    external_force_n: &[[f64; 3]],
    constraints: &[Constraint],
    field: active::Field<'_>,
    options: Options,
    cancelled: impl Fn() -> bool,
) -> Result<Solution> {
    solve_problem(
        Problem {
            mesh,
            material,
            initial_displacement_m,
            external_force_n,
            constraints,
            options,
            shift: None,
            active: Some(field),
        },
        cancelled,
    )
}

pub(super) fn solve_problem(
    problem: Problem<'_>,
    cancelled: impl Fn() -> bool,
) -> Result<Solution> {
    let Problem {
        mesh,
        material,
        initial_displacement_m,
        external_force_n,
        constraints,
        options,
        shift,
        active,
    } = problem;
    crate::check_cancel(&cancelled)?;
    let n = mesh.vertices_m().len();
    if initial_displacement_m.len() != n
        || external_force_n.len() != n
        || initial_displacement_m
            .iter()
            .chain(external_force_n)
            .flatten()
            .any(|v| !v.is_finite())
        || constraints.len() > n.saturating_mul(3)
    {
        return Err(Error::InvalidInput("hyperelastic static fields"));
    }
    if let Some(s) = shift {
        if s.diagonal.len() != n
            || s.center.len() != n
            || s.diagonal.iter().any(|v| !v.is_finite() || *v < 0.0)
            || s.center.iter().flatten().any(|v| !v.is_finite())
        {
            return Err(Error::InvalidInput("hyperelastic diagonal shift"));
        }
    }
    if !options.relative_tolerance.is_finite()
        || !(0.0..=0.1).contains(&options.relative_tolerance)
        || !options.absolute_tolerance_n.is_finite()
        || options.absolute_tolerance_n <= 0.0
        || !options.linear_relative_tolerance.is_finite()
        || !(0.0..0.5).contains(&options.linear_relative_tolerance)
        || options.linear_relative_tolerance == 0.0
        || options.maximum_newton_iterations == 0
        || options.maximum_newton_iterations > 1_000
        || options.maximum_linear_iterations == 0
        || options.maximum_linear_iterations > 10_000
        || options.maximum_backtracks > 64
    {
        return Err(Error::InvalidInput("hyperelastic static options"));
    }
    let visits = options
        .maximum_linear_iterations
        .checked_add(options.maximum_backtracks)
        .and_then(|v| v.checked_add(2))
        .and_then(|v| v.checked_mul(options.maximum_newton_iterations))
        .and_then(|v| v.checked_add(1))
        .and_then(|v| v.checked_mul(mesh.cells().len()))
        .ok_or(Error::ResourceLimit("hyperelastic static work"))?;
    // Active evaluations include field validation, passive assembly, active
    // assembly and a cell-stress finiteness pass; tangents require no more.
    let visits = visits
        .checked_mul(if active.is_some() { 4 } else { 1 })
        .ok_or(Error::ResourceLimit("hyperelastic static work"))?;
    if visits > options.maximum_cell_applications {
        return Err(Error::ResourceLimit("hyperelastic static work"));
    }
    let mut fixed = vec![[false; 3]; n];
    let mut displacement = initial_displacement_m.to_vec();
    for c in constraints {
        if c.vertex >= n || c.axis >= 3 || !c.displacement_m.is_finite() || fixed[c.vertex][c.axis]
        {
            return Err(Error::InvalidInput("hyperelastic static constraint"));
        }
        fixed[c.vertex][c.axis] = true;
        displacement[c.vertex][c.axis] = c.displacement_m;
    }
    let free_force: Vec<_> = external_force_n
        .iter()
        .zip(&fixed)
        .map(|(f, c)| std::array::from_fn(|i| if c[i] { 0.0 } else { f[i] }))
        .collect();
    let target = options.absolute_tolerance_n + options.relative_tolerance * norm(&free_force)?;
    if !target.is_finite() {
        return Err(Error::Numerical("hyperelastic static tolerance overflow"));
    }
    let evaluate_state = |displacement: &[[f64; 3]]| match active {
        Some(field) => active::evaluate(
            mesh,
            material,
            displacement,
            field,
            options.limits,
            &cancelled,
        ),
        None => evaluate(mesh, material, displacement, options.limits, &cancelled),
    };
    let mut state = evaluate_state(&displacement)?;
    let mut total_linear = 0usize;
    for iteration in 0..=options.maximum_newton_iterations {
        crate::check_cancel(&cancelled)?;
        let residual = free_residual(
            external_force_n,
            &state.internal_force_n,
            &fixed,
            &displacement,
            shift,
        );
        let residual_norm = norm(&residual)?;
        if residual_norm <= target {
            let reactions = external_force_n
                .iter()
                .zip(&state.internal_force_n)
                .zip(&fixed)
                .enumerate()
                .map(|(vertex, ((external, internal), c))| {
                    std::array::from_fn(|i| {
                        if c[i] {
                            internal[i] - external[i]
                                + shift.map_or(0.0, |s| {
                                    s.diagonal[vertex]
                                        * (displacement[vertex][i] - s.center[vertex][i])
                                })
                        } else {
                            0.0
                        }
                    })
                })
                .collect::<Vec<[f64; 3]>>();
            if reactions.iter().flatten().any(|v| !v.is_finite()) {
                return Err(Error::Numerical("hyperelastic reaction overflow"));
            }
            return Ok(Solution {
                displacement_m: displacement,
                evaluation: state,
                reaction_force_n: reactions,
                free_residual_norm_n: residual_norm,
                iterations: iteration,
                linear_iterations: total_linear,
            });
        }
        if iteration == options.maximum_newton_iterations {
            return Err(Error::ResourceLimit(
                "hyperelastic static Newton iterations",
            ));
        }
        let mut step = vec![[0.0; 3]; n];
        let mut linear_residual = residual.clone();
        let mut direction = linear_residual.clone();
        let mut rr = dot(&linear_residual, &linear_residual);
        if !rr.is_finite() || rr <= 0.0 {
            return Err(Error::Numerical("hyperelastic linear residual"));
        }
        let linear_target = options.linear_relative_tolerance * residual_norm;
        let mut converged = false;
        for _ in 0..options.maximum_linear_iterations {
            crate::check_cancel(&cancelled)?;
            let mut product = match active {
                Some(field) => active::tangent_action(
                    mesh,
                    material,
                    &displacement,
                    &direction,
                    field,
                    options.limits,
                    &cancelled,
                )?,
                None => tangent_action(
                    mesh,
                    material,
                    &displacement,
                    &direction,
                    options.limits,
                    &cancelled,
                )?,
            };
            for (vertex, (p, c)) in product.iter_mut().zip(&fixed).enumerate() {
                for i in 0..3 {
                    if c[i] {
                        p[i] = 0.0;
                    } else if let Some(s) = shift {
                        p[i] += s.diagonal[vertex] * direction[vertex][i];
                    }
                }
            }
            let curvature = dot(&direction, &product);
            if !curvature.is_finite() || curvature <= 0.0 {
                return Err(Error::Numerical(
                    "hyperelastic tangent nonpositive curvature",
                ));
            }
            let alpha = rr / curvature;
            if !alpha.is_finite() {
                return Err(Error::Numerical("hyperelastic linear step"));
            }
            for ((x, r), (p, ap)) in step
                .iter_mut()
                .zip(&mut linear_residual)
                .zip(direction.iter().zip(&product))
            {
                for i in 0..3 {
                    x[i] += alpha * p[i];
                    r[i] -= alpha * ap[i];
                }
            }
            total_linear += 1;
            if norm(&linear_residual)? <= linear_target {
                converged = true;
                break;
            }
            let next = dot(&linear_residual, &linear_residual);
            if !next.is_finite() || next <= 0.0 {
                return Err(Error::Numerical("hyperelastic linear residual"));
            }
            let beta = next / rr;
            for (p, r) in direction.iter_mut().zip(&linear_residual) {
                for i in 0..3 {
                    p[i] = r[i] + beta * p[i];
                }
            }
            rr = next;
        }
        if !converged {
            return Err(Error::ResourceLimit(
                "hyperelastic static linear iterations",
            ));
        }
        let mut alpha = 1.0;
        let mut accepted = None;
        for _ in 0..=options.maximum_backtracks {
            crate::check_cancel(&cancelled)?;
            let candidate: Vec<_> = displacement
                .iter()
                .zip(&step)
                .map(|(u, d)| std::array::from_fn(|i| u[i] + alpha * d[i]))
                .collect();
            match evaluate_state(&candidate) {
                Ok(trial) => {
                    let trial_norm = norm(&free_residual(
                        external_force_n,
                        &trial.internal_force_n,
                        &fixed,
                        &candidate,
                        shift,
                    ))?;
                    if trial_norm <= (1.0 - 1e-4 * alpha) * residual_norm || trial_norm <= target {
                        accepted = Some((candidate, trial));
                        break;
                    }
                }
                Err(Error::Numerical(_)) => {}
                Err(other) => return Err(other),
            }
            alpha *= 0.5;
        }
        (displacement, state) =
            accepted.ok_or(Error::Numerical("hyperelastic static line search"))?;
    }
    Err(Error::Numerical("hyperelastic static unreachable"))
}
