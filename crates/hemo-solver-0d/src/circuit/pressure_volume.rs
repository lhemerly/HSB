//! Sampled pressure-volume path integral for a single compartment.
//!
//! This is a trapezoidal approximation to `-integral((p - p_ref) dV)` in
//! joules. It neither closes an open path nor establishes physiological work.
use hemo_core::{Error, Result};

/// Signed path integral and the endpoint mismatch needed to interpret it.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct PressureVolumeWork {
    pub work_j: f64,
    pub start_time_s: f64,
    pub end_time_s: f64,
    pub start_volume_m3: f64,
    pub end_volume_m3: f64,
    pub volume_change_m3: f64,
    pub pressure_reference_pa: f64,
    pub sample_count: usize,
}

/// Integrate the given chronological samples without adding a closing segment.
///
/// Pressures and `pressure_reference_pa` must use the same pressure datum.
/// Changing the reference by `d` changes the reported work by `d * delta_V`.
/// No sampling-error bound or periodicity is inferred from this calculation.
pub fn sampled_pressure_volume_work(
    times_s: &[f64],
    pressures_pa: &[f64],
    volumes_m3: &[f64],
    pressure_reference_pa: f64,
) -> Result<PressureVolumeWork> {
    let n = times_s.len();
    if n < 2
        || pressures_pa.len() != n
        || volumes_m3.len() != n
        || !pressure_reference_pa.is_finite()
    {
        return Err(Error::InvalidInput(
            "pressure-volume sample dimensions or reference",
        ));
    }
    if n > 1_000_000 {
        return Err(Error::ResourceLimit("pressure-volume samples"));
    }
    if times_s.iter().any(|x| !x.is_finite())
        || pressures_pa.iter().any(|x| !x.is_finite())
        || volumes_m3.iter().any(|x| !x.is_finite() || *x <= 0.0)
        || times_s.windows(2).any(|x| x[1] <= x[0])
    {
        return Err(Error::InvalidInput("invalid pressure-volume samples"));
    }
    let mut sum = 0.0;
    let mut correction = 0.0;
    for i in 1..n {
        // Halving before adding avoids overflow when both pressures are large.
        let p0 = pressures_pa[i - 1] - pressure_reference_pa;
        let p1 = pressures_pa[i] - pressure_reference_pa;
        let dv = volumes_m3[i] - volumes_m3[i - 1];
        let term = -(0.5 * p0 + 0.5 * p1) * dv;
        if !p0.is_finite() || !p1.is_finite() || !dv.is_finite() || !term.is_finite() {
            return Err(Error::Numerical("pressure-volume term overflow"));
        }
        // Neumaier compensation limits cancellation in long paths.
        let next = sum + term;
        if !next.is_finite() {
            return Err(Error::Numerical("pressure-volume sum overflow"));
        }
        correction += if sum.abs() >= term.abs() {
            (sum - next) + term
        } else {
            (term - next) + sum
        };
        if !correction.is_finite() {
            return Err(Error::Numerical("pressure-volume correction overflow"));
        }
        sum = next;
    }
    let work = sum + correction;
    let change = volumes_m3[n - 1] - volumes_m3[0];
    if !work.is_finite() || !change.is_finite() {
        return Err(Error::Numerical("pressure-volume result overflow"));
    }
    Ok(PressureVolumeWork {
        work_j: work,
        start_time_s: times_s[0],
        end_time_s: times_s[n - 1],
        start_volume_m3: volumes_m3[0],
        end_volume_m3: volumes_m3[n - 1],
        volume_change_m3: change,
        pressure_reference_pa,
        sample_count: n,
    })
}
