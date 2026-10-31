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
}

#[derive(Default)]
pub(super) struct MultiSecant {
    previous: Option<(Field, Field)>,
    differences: VecDeque<(Field, Field)>,
    pub updates: usize,
}

fn max_abs(values: &[[f64; 3]]) -> f64 {
    values.iter().flatten().fold(0_f64, |a, &b| a.max(b.abs()))
}

impl MultiSecant {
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
                        .map(|(a, b)| (0..3).map(|k| (a[k] / scale) * (b[k] / scale)).sum::<f64>())
                        .sum();
                    gram[i][j] = value;
                    gram[j][i] = value;
                }
            }
            let diagonal = (0..n).map(|i| gram[i][i]).fold(0_f64, f64::max).max(1.0);
            for (i, row) in gram.iter_mut().enumerate().take(n) {
                row[i] += regularization * diagonal;
            }
            if let Some(coefficients) = solve_spd(gram, rhs, n) {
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
    fn degenerate_history_step_limit_and_cancellation_are_bounded() {
        let mut state = MultiSecant::default();
        let mut x = [[0.0; 3]];
        let settings = Settings {
            beta: 0.5,
            depth: 3,
            regularization: 1e-12,
            step_limit: 0.1,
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
