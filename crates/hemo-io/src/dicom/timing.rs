use hemo_core::{Error, Result};

/// An explicit interpretation of classic single-frame cardiac image timing.
/// Nominal-cycle bins associate existing slices; they do not resample time or
/// establish simultaneous acquisition, cardiac registration or ECG accuracy.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum TimingPolicy {
    #[default]
    Exact,
    NominalCardiacCycleBins,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct CardiacPhase {
    /// One-based half-open bin within the nominal cycle.
    pub index: u32,
    pub count: u32,
}

/// Caller-selected equal nominal-cycle bins, not a DICOM-defined phase label.
/// No rounding, wrapping, filename ordering or implicit fallback is performed.
pub fn nominal_cardiac_phase(trigger_ms: f64, nominal_ms: f64, count: u32) -> Result<CardiacPhase> {
    if !trigger_ms.is_finite()
        || !nominal_ms.is_finite()
        || nominal_ms <= 0.
        || trigger_ms < 0.
        || trigger_ms >= nominal_ms
        || !(1..=1000).contains(&count)
    {
        return Err(Error::InvalidInput("invalid nominal cardiac cycle timing"));
    }
    let bin = (trigger_ms / nominal_ms * f64::from(count)).floor();
    // Reject floating-point overflow into a neighbouring cycle; never clamp it.
    if bin < 0. || bin >= f64::from(count) {
        return Err(Error::InvalidInput("cardiac timing is outside cycle bins"));
    }
    Ok(CardiacPhase {
        index: bin as u32 + 1,
        count,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cycle_bins_are_half_open_and_do_not_wrap() {
        for (time, index) in [(0., 1), (24., 1), (49., 1), (50., 2), (975., 20)] {
            assert_eq!(nominal_cardiac_phase(time, 1000., 20).unwrap().index, index);
        }
        assert_eq!(
            nominal_cardiac_phase(975., 1000., 20).unwrap(),
            nominal_cardiac_phase(1072.5, 1100., 20).unwrap()
        );
        for time in [-1., 1000., 2000., f64::NAN, f64::INFINITY] {
            assert!(nominal_cardiac_phase(time, 1000., 20).is_err());
        }
        for rr in [0., -1., f64::NAN, f64::INFINITY] {
            assert!(nominal_cardiac_phase(1., rr, 20).is_err());
        }
        for count in [0, 1001, u32::MAX] {
            assert!(nominal_cardiac_phase(1., 1000., count).is_err());
        }
    }
}
