//! Bounded, regularized Anderson type-II fixed-point updates.
use hemo_core::{Error, Result};
use std::collections::VecDeque;

type Field = Vec<[f64; 3]>;

#[derive(Clone, Copy)]
pub(super) struct Settings {
    pub beta: f64,
    pub depth: usize,
    pub regularization: f64,
    pub step_limit: f64,
    pub filter: Option<f64>,
}

#[derive(Clone, Default)]
pub(super) struct MultiSecant {
    previous: Option<(Field, Field)>,
    differences: VecDeque<(Field, Field)>,
    pub updates: usize,
}

fn max_abs(values: &[[f64; 3]]) -> f64 {
    values.iter().flatten().fold(0_f64, |a, &b| a.max(b.abs()))
}

impl MultiSecant {
    // Retain within-window secants but never form a difference between two
    // different fixed-point maps at a time-window boundary.
    pub fn begin_window(&mut self) {
        self.previous = None;
    }

    pub fn advance(
        &mut self,
        guess: &mut [[f64; 3]],
        candidate: &[[f64; 3]],
        settings: Settings,
        cancelled: &impl Fn() -> bool,
    ) -> Result<()> {
        let Settings {
            beta,
            depth,
            regularization,
            step_limit,
            filter,
        } = settings;
        if cancelled() {
            return Err(Error::Cancelled);
        }
        if guess.len() != candidate.len()
            || guess.is_empty()
            || !(1..=8).contains(&depth)
            || !beta.is_finite()
            || !(0.0..=1.0).contains(&beta)
            || beta == 0.0
            || !regularization.is_finite()
            || !(1e-14..=0.1).contains(&regularization)
            || !step_limit.is_finite()
            || !(0.1..=100.0).contains(&step_limit)
            || filter.is_some_and(|f| !f.is_finite() || !(1e-12..=0.5).contains(&f))
            || guess
                .iter()
                .chain(candidate)
                .flatten()
                .any(|x| !x.is_finite())
        {
            return Err(Error::InvalidInput("FSI multisecant inputs"));
        }
        let mut residual = Vec::with_capacity(guess.len());
        for (i, (x, y)) in guess.iter().zip(candidate).enumerate() {
            if i % 4096 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            let r = std::array::from_fn(|k| y[k] - x[k]);
            if r.iter().any(|v| !v.is_finite()) {
                return Err(Error::Numerical("FSI multisecant residual"));
            }
            residual.push(r);
        }
        if let Some((previous_guess, previous_residual)) = self.previous.take() {
            if previous_guess.len() != guess.len() || previous_residual.len() != guess.len() {
                return Err(Error::InvalidInput("FSI multisecant history"));
            }
            let dx: Field = guess
                .iter()
                .zip(&previous_guess)
                .map(|(x, p)| std::array::from_fn(|k| x[k] - p[k]))
                .collect();
            let dr: Field = residual
                .iter()
                .zip(&previous_residual)
                .map(|(x, p)| std::array::from_fn(|k| x[k] - p[k]))
                .collect();
            if dx.iter().chain(&dr).flatten().any(|v| !v.is_finite()) {
                return Err(Error::Numerical("FSI multisecant history"));
            }
            self.differences.push_back((dx, dr));
            while self.differences.len() > depth {
                self.differences.pop_front();
            }
        }
        self.previous = Some((guess.to_vec(), residual.clone()));
        let n = self.differences.len();
        let mut step: Field = residual.iter().map(|r| r.map(|x| beta * x)).collect();
        let scale = self
            .differences
            .iter()
            .fold(max_abs(&residual), |s, (_, dr)| s.max(max_abs(dr)));
        if n > 0 && scale > 0.0 && scale.is_finite() {
            let coefficients = if let Some(tolerance) = filter {
                solve_filtered(&self.differences, &residual, scale, tolerance, cancelled)?
            } else {
                let mut gram = [[0.0; 8]; 8];
                let mut rhs = [0.0; 8];
                for (i, (_, di)) in self.differences.iter().enumerate() {
                    for (vertex, (d, r)) in di.iter().zip(&residual).enumerate() {
                        if vertex % 4096 == 0 && cancelled() {
                            return Err(Error::Cancelled);
                        }
                        for k in 0..3 {
                            rhs[i] += (d[k] / scale) * (r[k] / scale);
                        }
                    }
                    for (j, (_, dj)) in self.differences.iter().enumerate().take(i + 1) {
                        let value: f64 = di
                            .iter()
                            .zip(dj)
                            .map(|(a, b)| {
                                (0..3).map(|k| (a[k] / scale) * (b[k] / scale)).sum::<f64>()
                            })
                            .sum();
                        gram[i][j] = value;
                        gram[j][i] = value;
                    }
                }
                let diagonal = (0..n).map(|i| gram[i][i]).fold(0_f64, f64::max).max(1.0);
                for (i, row) in gram.iter_mut().enumerate().take(n) {
                    row[i] += regularization * diagonal;
                }
                solve_spd(gram, rhs, n)
            };
            if let Some(coefficients) = coefficients {
                let mut correction_ok = true;
                for (coefficient, (dx, dr)) in coefficients.iter().zip(&self.differences) {
                    for ((s, x), r) in step.iter_mut().zip(dx).zip(dr) {
                        for k in 0..3 {
                            s[k] -= coefficient * (x[k] + beta * r[k]);
                            correction_ok &= s[k].is_finite();
                        }
                    }
                }
                if correction_ok {
                    self.updates += 1;
                } else {
                    step = residual.iter().map(|r| r.map(|x| beta * x)).collect();
                }
            }
        }
        let norm = max_abs(&residual);
        let limit = step_limit * norm;
        let step_norm = max_abs(&step);
        if !limit.is_finite() || !step_norm.is_finite() {
            return Err(Error::Numerical("FSI multisecant step"));
        }
        let factor = if step_norm > limit {
            limit / step_norm
        } else {
            1.0
        };
        for (i, (x, dx)) in guess.iter_mut().zip(step).enumerate() {
            if i % 4096 == 0 && cancelled() {
                return Err(Error::Cancelled);
            }
            for k in 0..3 {
                x[k] += factor * dx[k];
                if !x[k].is_finite() {
                    return Err(Error::Numerical("FSI multisecant update"));
                }
            }
        }
        Ok(())
    }
}

// Solve the unregularized history least squares with two-pass modified
// Gram-Schmidt and relative column filtering. The basis is rebuilt each solve.
fn solve_filtered(
    differences: &VecDeque<(Field, Field)>,
    residual: &[[f64; 3]],
    scale: f64,
    tolerance: f64,
    cancelled: &impl Fn() -> bool,
) -> Result<Option<Vec<f64>>> {
    let mut q: Vec<Field> = Vec::new();
    let mut selected = Vec::new();
    let mut upper = [[0.0; 8]; 8];
    let mut rhs = [0.0; 8];
    for (index, (_, dr)) in differences.iter().enumerate() {
        if cancelled() {
            return Err(Error::Cancelled);
        }
        let mut column: Field = dr.iter().map(|v| v.map(|x| x / scale)).collect();
        let original = column.iter().flatten().fold(0.0_f64, |a, &x| a.hypot(x));
        if !original.is_finite() || original == 0.0 {
            continue;
        }
        let mut projections = [0.0; 8];
        for _ in 0..2 {
            for (j, basis) in q.iter().enumerate() {
                let mut dot = 0.0;
                for (i, (a, b)) in basis.iter().zip(&column).enumerate() {
                    if i % 4096 == 0 && cancelled() {
                        return Err(Error::Cancelled);
                    }
                    for k in 0..3 {
                        dot += a[k] * b[k];
                    }
                }
                projections[j] += dot;
                for (a, b) in column.iter_mut().zip(basis) {
                    for k in 0..3 {
                        a[k] -= dot * b[k];
                    }
                }
            }
        }
        let norm = column.iter().flatten().fold(0.0_f64, |a, &x| a.hypot(x));
        if !norm.is_finite() || norm <= tolerance * original {
            continue;
        }
        let j = q.len();
        for i in 0..j {
            upper[i][j] = projections[i];
        }
        upper[j][j] = norm;
        let mut value = 0.0;
        for (a, r) in column.iter_mut().zip(residual) {
            for k in 0..3 {
                a[k] /= norm;
                value += a[k] * (r[k] / scale);
            }
        }
        rhs[j] = value;
        q.push(column);
        selected.push(index);
    }
    if selected.is_empty() {
        return Ok(None);
    }
    let mut coefficients = vec![0.0; differences.len()];
    for i in (0..selected.len()).rev() {
        let mut value = rhs[i];
        for j in i + 1..selected.len() {
            value -= upper[i][j] * coefficients[selected[j]];
        }
        value /= upper[i][i];
        if !value.is_finite() {
            return Ok(None);
        }
        coefficients[selected[i]] = value;
    }
    Ok(Some(coefficients))
}

// Cholesky on the bounded, positively regularized normal equations. A failed
// or nonfinite factorization is a safe fallback to the unaccelerated step.
fn solve_spd(mut a: [[f64; 8]; 8], mut b: [f64; 8], n: usize) -> Option<Vec<f64>> {
    for i in 0..n {
        for j in 0..=i {
            let mut x = a[i][j];
            for k in 0..j {
                x -= a[i][k] * a[j][k];
            }
            if i == j {
                if !x.is_finite() || x <= 0.0 {
                    return None;
                }
                a[i][j] = x.sqrt();
            } else {
                a[i][j] = x / a[j][j];
            }
        }
    }
    for i in 0..n {
        for k in 0..i {
            b[i] -= a[i][k] * b[k];
        }
        b[i] /= a[i][i];
    }
    for i in (0..n).rev() {
        for k in i + 1..n {
            b[i] -= a[k][i] * b[k];
        }
        b[i] /= a[i][i];
    }
    b[..n]
        .iter()
        .all(|x| x.is_finite())
        .then(|| b[..n].to_vec())
}

#[cfg(test)]
mod tests {
    use super::*;

    fn map(x: [f64; 3]) -> [f64; 3] {
        [x[0] + 0.05 * (1.0 - x[0]), x[1] + 1.0 - 51.0 * x[1], 0.0]
    }
    fn error(x: [f64; 3]) -> f64 {
        let y = map(x);
        (y[0] - x[0]).hypot(y[1] - x[1])
    }
    #[test]
    fn multisecant_reduces_stiff_two_mode_residual() {
        let mut accelerated = [[0.0; 3]];
        let mut fixed = accelerated;
        let mut state = MultiSecant::default();
        let settings = Settings {
            beta: 0.02,
            depth: 4,
            regularization: 1e-12,
            step_limit: 100.0,
            filter: None,
        };
        for _ in 0..8 {
            let candidate = [map(accelerated[0])];
            state
                .advance(&mut accelerated, &candidate, settings, &|| false)
                .unwrap();
            let y = map(fixed[0]);
            for (x, y) in fixed[0].iter_mut().zip(y) {
                *x += 0.02 * (y - *x);
            }
        }
        assert!(state.updates > 0);
        println!(
            "fixed_residual={:.12e} multisecant_residual={:.12e}",
            error(fixed[0]),
            error(accelerated[0])
        );
        assert!(
            error(accelerated[0]) < 0.01 * error(fixed[0]),
            "accelerated={accelerated:?} fixed={fixed:?}"
        );
    }
    #[test]
    fn filtered_history_rejects_dependent_columns_and_solves_independent_ones() {
        let mut history = VecDeque::new();
        for v in [[1.0, 0.0, 0.0], [1.0, 1e-8, 0.0], [0.0, 1.0, 0.0]] {
            history.push_back((vec![[0.0; 3]], vec![v]));
        }
        let c = solve_filtered(&history, &[[2.0, 3.0, 0.0]], 1.0, 1e-3, &|| false)
            .unwrap()
            .unwrap();
        assert!((c[0] - 2.0).abs() < 1e-12);
        assert_eq!(c[1], 0.0);
        assert!((c[2] - 3.0).abs() < 1e-12);
        let skew = VecDeque::from([
            (vec![[0.0; 3]], vec![[1.0, 1.0, 0.0]]),
            (vec![[0.0; 3]], vec![[1.0, 0.0, 0.0]]),
        ]);
        let skew_c = solve_filtered(&skew, &[[3.0, 2.0, 0.0]], 1.0, 1e-3, &|| false)
            .unwrap()
            .unwrap();
        assert!((skew_c[0] - 2.0).abs() < 1e-12);
        assert!((skew_c[1] - 1.0).abs() < 1e-12);
        assert!(matches!(
            solve_filtered(&history, &[[2.0, 3.0, 0.0]], 1.0, 1e-3, &|| true),
            Err(Error::Cancelled)
        ));
        let zero = VecDeque::from([(vec![[0.0; 3]], vec![[0.0; 3]])]);
        assert!(
            solve_filtered(&zero, &[[2.0, 3.0, 0.0]], 1.0, 1e-3, &|| false)
                .unwrap()
                .is_none()
        );
    }

    #[test]
    fn filtered_multisecant_reduces_stiff_residual_and_respects_update_limit() {
        let settings = Settings {
            beta: 0.02,
            depth: 4,
            regularization: 1e-10,
            step_limit: 100.0,
            filter: Some(1e-3),
        };
        let mut state = MultiSecant::default();
        let mut x = [[0.0; 3]];
        for _ in 0..8 {
            let y = [map(x[0])];
            state.advance(&mut x, &y, settings, &|| false).unwrap();
        }
        assert!(state.updates > 0);
        assert!(error(x[0]) < 1e-6, "filtered residual {}", error(x[0]));
        let mut bounded = MultiSecant::default();
        let mut x = [[0.0; 3]];
        for _ in 0..4 {
            let before = x[0][0];
            let y = [[before + 1.0, 0.0, 0.0]];
            bounded
                .advance(
                    &mut x,
                    &y,
                    Settings {
                        step_limit: 0.1,
                        ..settings
                    },
                    &|| false,
                )
                .unwrap();
            assert!((x[0][0] - before).abs() <= 0.100000000001);
        }
        assert!(matches!(
            bounded.advance(
                &mut x,
                &[[0.0; 3]],
                Settings {
                    filter: Some(f64::NAN),
                    ..settings
                },
                &|| false
            ),
            Err(Error::InvalidInput(_))
        ));
    }

    #[test]
    fn filtered_history_reuse_solves_a_shifted_fixed_point_without_cross_window_secant() {
        let settings = Settings {
            beta: 0.02,
            depth: 4,
            regularization: 1e-10,
            step_limit: 100.0,
            filter: Some(1e-3),
        };
        let mut prior = MultiSecant::default();
        let mut x = [[0.0; 3]];
        for _ in 0..6 {
            let y = [map(x[0])];
            prior.advance(&mut x, &y, settings, &|| false).unwrap();
        }
        assert!(!prior.differences.is_empty());
        assert!(prior.differences.len() <= settings.depth);
        let prior_count = prior.differences.len();
        let mut reused = prior.clone();
        reused.begin_window();
        assert!(reused.previous.is_none());
        let shifted = |x: [f64; 3]| [x[0] + 0.05 * (2.0 - x[0]), x[1] - 1.0 - 51.0 * x[1], 0.0];
        let mut reused_x = [[0.0; 3]];
        let mut fresh_x = reused_x;
        let reused_y = [shifted(reused_x[0])];
        reused
            .advance(&mut reused_x, &reused_y, settings, &|| false)
            .unwrap();
        let mut fresh = MultiSecant::default();
        let fresh_y = [shifted(fresh_x[0])];
        fresh
            .advance(&mut fresh_x, &fresh_y, settings, &|| false)
            .unwrap();
        assert_eq!(reused.differences.len(), prior_count);
        let residual = |x: [f64; 3]| {
            let y = shifted(x);
            (y[0] - x[0]).hypot(y[1] - x[1])
        };
        assert!(
            residual(reused_x[0]) < residual(fresh_x[0]) * 0.01,
            "reused={} fresh={}",
            residual(reused_x[0]),
            residual(fresh_x[0])
        );
        assert!((reused_x[0][0] - 2.0).abs() < 1e-8);
        assert!((reused_x[0][1] + 1.0 / 51.0).abs() < 1e-8);
        assert!(prior.previous.is_some());
        assert_eq!(prior.differences.len(), prior_count);
    }

    #[test]
    fn degenerate_history_step_limit_and_cancellation_are_bounded() {
        let mut state = MultiSecant::default();
        let mut x = [[0.0; 3]];
        let settings = Settings {
            beta: 0.5,
            depth: 3,
            regularization: 1e-12,
            step_limit: 0.1,
            filter: None,
        };
        for _ in 0..4 {
            let before = x[0];
            let y = [[x[0][0] + 1.0, x[0][1], x[0][2]]];
            state.advance(&mut x, &y, settings, &|| false).unwrap();
            assert!((x[0][0] - before[0]).abs() <= 0.100000000001);
            assert!(x[0].iter().all(|v| v.is_finite()));
        }
        let before = x;
        assert!(matches!(
            state.advance(&mut x, &[[0.; 3]], settings, &|| true),
            Err(Error::Cancelled)
        ));
        assert_eq!(x, before);
        assert!(matches!(
            state.advance(
                &mut x,
                &[[0.; 3]],
                Settings {
                    depth: 0,
                    ..settings
                },
                &|| false
            ),
            Err(Error::InvalidInput("FSI multisecant inputs"))
        ));
        assert!(solve_spd([[0.; 8]; 8], [1.; 8], 1).is_none());
    }
}
