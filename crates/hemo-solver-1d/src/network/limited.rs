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
                SpatialScheme::MonotonizedCentral => {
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
        let left = [
            cells[i][0] + 0.5 * slopes[i][0],
            cells[i][1] + 0.5 * slopes[i][1],
        ];
        let right = [
            cells[i + 1][0] - 0.5 * slopes[i + 1][0],
            cells[i + 1][1] - 0.5 * slopes[i + 1][1],
        ];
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
