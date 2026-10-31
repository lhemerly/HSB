//! Optional endpoint estimate from two consecutive midpoint pressure stages.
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
