//! Conservative, slope-limited cell-centred fluxes for the opt-in network path.
use super::{BoundarySample, SpatialScheme, SpatialStep, Tube, validate_state};
use hemo_core::{Error, Result, error::positive};

fn minmod(a: f64, b: f64) -> f64 {
    if a.signum() == b.signum() {
        a.signum() * a.abs().min(b.abs())
    } else {
        0.0
    }
}

// Left face state from five uniform cell averages. Normalizing differences
// makes the dimensionless regularizer independent of SI units and offsets.
fn wenoz5(v: [f64; 5]) -> f64 {
    let d = v.map(|x| x - v[2]);
    let scale = d.iter().fold(0.0_f64, |a, x| a.max(x.abs()));
    if scale == 0.0 {
        return v[2];
    }
    let z = d.map(|x| x / scale);
    let sq = |x: f64| x * x;
    let beta = [
        13.0 / 12.0 * sq(z[0] - 2.0 * z[1] + z[2]) + 0.25 * sq(z[0] - 4.0 * z[1] + 3.0 * z[2]),
        13.0 / 12.0 * sq(z[1] - 2.0 * z[2] + z[3]) + 0.25 * sq(z[1] - z[3]),
        13.0 / 12.0 * sq(z[2] - 2.0 * z[3] + z[4]) + 0.25 * sq(3.0 * z[2] - 4.0 * z[3] + z[4]),
    ];
    let tau = (beta[0] - beta[2]).abs();
    let weights = [
        0.1 * (1.0 + sq(tau / (beta[0] + 1e-12))),
        0.6 * (1.0 + sq(tau / (beta[1] + 1e-12))),
        0.3 * (1.0 + sq(tau / (beta[2] + 1e-12))),
    ];
    let candidates = [
        (2.0 * z[0] - 7.0 * z[1] + 11.0 * z[2]) / 6.0,
        (-z[1] + 5.0 * z[2] + 2.0 * z[3]) / 6.0,
        (2.0 * z[2] + 5.0 * z[3] - z[4]) / 6.0,
    ];
    v[2] + scale
        * (weights[0] * candidates[0] + weights[1] * candidates[1] + weights[2] * candidates[2])
        / (weights[0] + weights[1] + weights[2])
}

/// The endpoints use the exact physical stage flux supplied by the network.
/// Internal faces use limited conservative states and Rusanov flux.
pub(super) fn faces(
    tube: Tube,
    cells: &[[f64; 2]],
    bounds: &[BoundarySample; 2],
    scheme: SpatialScheme,
    control: &impl Fn() -> Result<()>,
) -> Result<(Vec<[f64; 2]>, f64)> {
    let n = cells.len();
    let mut slopes = vec![[0.0; 2]; n];
    for i in 1..n - 1 {
        if i % 1024 == 0 {
            control()?;
        }
        for k in 0..2 {
            let left = cells[i][k] - cells[i - 1][k];
            let right = cells[i + 1][k] - cells[i][k];
            slopes[i][k] = match scheme {
                SpatialScheme::LimitedFiniteVolume => minmod(left, right),
                SpatialScheme::MonotonizedCentral | SpatialScheme::WenoZ5 => {
                    minmod(0.5 * left + 0.5 * right, minmod(2.0 * left, 2.0 * right))
                }
                SpatialScheme::MacCormack => {
                    return Err(Error::InvalidInput("limited flux scheme"));
                }
            };
        }
    }
    let mut fluxes = vec![[0.0; 2]; n + 1];
    fluxes[0] = bounds[0].flux;
    fluxes[n] = bounds[1].flux;
    let mut speed: f64 = 0.0;
    for i in 0..n - 1 {
        if i % 1024 == 0 {
            control()?;
        }
        let mut left = [
            cells[i][0] + 0.5 * slopes[i][0],
            cells[i][1] + 0.5 * slopes[i][1],
        ];
        let mut right = [
            cells[i + 1][0] - 0.5 * slopes[i + 1][0],
            cells[i + 1][1] - 0.5 * slopes[i + 1][1],
        ];
        if scheme == SpatialScheme::WenoZ5 && i >= 2 && i + 3 < n {
            for k in 0..2 {
                left[k] = wenoz5([
                    cells[i - 2][k],
                    cells[i - 1][k],
                    cells[i][k],
                    cells[i + 1][k],
                    cells[i + 2][k],
                ]);
                right[k] = wenoz5([
                    cells[i + 3][k],
                    cells[i + 2][k],
                    cells[i + 1][k],
                    cells[i][k],
                    cells[i - 1][k],
                ]);
            }
        }
        validate_state(&[left, right])?;
        let a = ((left[1] / left[0]).abs() + tube.wave_speed(left[0]))
            .max((right[1] / right[0]).abs() + tube.wave_speed(right[0]));
        positive(a, "invalid reconstructed characteristic speed")?;
        speed = speed.max(a);
        let fl = tube.flux(left);
        let fr = tube.flux(right);
        for k in 0..2 {
            fluxes[i + 1][k] = 0.5 * (fl[k] + fr[k] - a * (right[k] - left[k]));
        }
    }
    if fluxes.iter().flatten().any(|v| !v.is_finite()) {
        return Err(Error::Numerical("limited flux overflow"));
    }
    Ok((fluxes, speed))
}

pub(super) fn euler(
    step: SpatialStep,
    state: &[[f64; 2]],
    bounds: &[BoundarySample; 2],
    scheme: SpatialScheme,
    output: &mut [[f64; 2]],
    control: &impl Fn() -> Result<()>,
) -> Result<()> {
    let (flux, _) = faces(step.tube, state, bounds, scheme, control)?;
    let factor = step.dt * state.len() as f64 / step.tube.length.value;
    for i in 0..state.len() {
        if i % 1024 == 0 {
            control()?;
        }
        for k in 0..2 {
            output[i][k] = state[i][k] - factor * (flux[i + 1][k] - flux[i][k]);
        }
        output[i][1] += step.dt * step.drag * step.tube.friction(state[i]);
    }
    validate_state(output)
}

#[cfg(test)]
mod wenoz_tests {
    use super::wenoz5;
    #[test]
    fn constant_affine_offsets_and_mirror_are_preserved() {
        assert_eq!(wenoz5([2.; 5]), 2.);
        let v = [0., 1., 2., 3., 4.];
        assert!((wenoz5(v) - 2.5).abs() < 1e-14);
        let mirrored = [4., 3., 2., 1., 0.];
        assert!((wenoz5(mirrored) - 1.5).abs() < 1e-14);
        let shifted = v.map(|x| 10. + 3. * x);
        assert!((wenoz5(shifted) - (10. + 3. * wenoz5(v))).abs() < 1e-13);
        for v in [
            [0., 0., 0., 1., 1.],
            [-1e-20, 0., 2e-20, 4e-20, 5e-20],
            [1e5, 1e5, 1e5, 1e5, 1e5],
        ] {
            assert!(wenoz5(v).is_finite());
        }
    }
    #[test]
    fn smooth_sine_cell_average_reconstruction_refines() {
        let err = |h: f64| {
            let face = 0.37_f64;
            let cells = [-2., -1., 0., 1., 2.].map(|j| {
                let center = face + (j - 0.5) * h;
                2. * (h / 2.).sin() / h * center.sin()
            });
            (wenoz5(cells) - face.sin()).abs()
        };
        let (a, b, c) = (err(0.2), err(0.1), err(0.05));
        assert!(b < a * 0.15 && c < b * 0.15, "errors {a} {b} {c}");
    }
}
