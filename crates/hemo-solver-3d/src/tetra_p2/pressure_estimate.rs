//! Optional endpoint estimates from consecutive midpoint pressure stages.
use hemo_core::{Error, Result};

/// Linearly extrapolate from two consecutive midpoint pressure fields to the
/// end of the second step. The fields must use the same node order and gauge;
/// that correspondence is the caller's responsibility. The first stage has no
/// estimate. This does not mutate or replace the solver's endpoint pressure,
/// reaction, traction, or checkpoint history, and is not an error bound.
pub fn estimate_endpoint(
    previous_stage_pa: &[f64],
    previous_step_seconds: f64,
    current_stage_pa: &[f64],
    current_step_seconds: f64,
) -> Result<Vec<f64>> {
    if previous_stage_pa.is_empty() || previous_stage_pa.len() != current_stage_pa.len() {
        return Err(Error::InvalidInput("midpoint pressure stage shape"));
    }
    if previous_stage_pa.len() > 40_000 {
        return Err(Error::ResourceLimit("midpoint pressure stage size"));
    }
    if !previous_step_seconds.is_finite()
        || previous_step_seconds <= 0.0
        || !current_step_seconds.is_finite()
        || current_step_seconds <= 0.0
        || previous_stage_pa
            .iter()
            .chain(current_stage_pa)
            .any(|v| !v.is_finite())
    {
        return Err(Error::InvalidInput("midpoint pressure stage values"));
    }
    // Avoid overflowing h_prev + h for two individually finite step lengths.
    let ratio = if previous_step_seconds >= current_step_seconds {
        let scaled = current_step_seconds / previous_step_seconds;
        scaled / (1.0 + scaled)
    } else {
        1.0 / (1.0 + previous_step_seconds / current_step_seconds)
    };
    previous_stage_pa
        .iter()
        .zip(current_stage_pa)
        .map(|(&previous, &current)| {
            let estimate = current + ratio * (current - previous);
            if estimate.is_finite() {
                Ok(estimate)
            } else {
                Err(Error::Numerical("midpoint pressure estimate overflow"))
            }
        })
        .collect()
}

/// Quadratic time extrapolation from three consecutive midpoint stages, oldest
/// first, to the current endpoint. Steps may be unequal. The sum of absolute
/// interpolation weights is limited to 32 to bound amplification of uniform
/// stage perturbations. Node identity, gauge and the meaning of pressure on a
/// moving mesh remain the caller's responsibility. No solver state is changed.
pub fn estimate_endpoint_quadratic(stages: [&[f64]; 3], steps: [f64; 3]) -> Result<Vec<f64>> {
    let count = stages[0].len();
    if count == 0 || stages.iter().any(|v| v.len() != count) {
        return Err(Error::InvalidInput("midpoint pressure stage shape"));
    }
    if count > 40_000 {
        return Err(Error::ResourceLimit("midpoint pressure stage size"));
    }
    if steps.iter().any(|v| !v.is_finite() || *v <= 0.0)
        || stages.iter().flat_map(|v| v.iter()).any(|v| !v.is_finite())
    {
        return Err(Error::InvalidInput("midpoint pressure stage values"));
    }
    // Normalize before forming sums so finite large step lengths cannot overflow.
    let scale = steps.into_iter().fold(0.0_f64, f64::max);
    let [old, prior, current] = steps.map(|h| h / scale);
    let a = current * 0.5;
    let d1 = (prior + current) * 0.5;
    let d2 = (old + prior) * 0.5;
    if a == 0.0 || d1 == 0.0 || d2 == 0.0 {
        return Err(Error::Numerical("midpoint pressure step ratio"));
    }
    let weights = [
        (a / (d1 + d2)) * ((a + d1) / d2),
        -(a / d1) * (1.0 + (a + d1) / d2),
        (1.0 + a / d1) * (1.0 + a / (d1 + d2)),
    ];
    if weights.iter().any(|w| !w.is_finite()) || weights.iter().map(|w| w.abs()).sum::<f64>() > 32.0
    {
        return Err(Error::ResourceLimit(
            "midpoint pressure weight amplification",
        ));
    }
    (0..count)
        .map(|i| {
            let value =
                weights[0] * stages[0][i] + weights[1] * stages[1][i] + weights[2] * stages[2][i];
            if value.is_finite() {
                Ok(value)
            } else {
                Err(Error::Numerical("midpoint pressure estimate overflow"))
            }
        })
        .collect()
}
