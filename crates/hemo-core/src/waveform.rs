use crate::{Error, Result, Time};
use serde::{Deserialize, Serialize};

/// Piecewise linear waveform. Times are seconds, values use the SI unit of the
/// consuming boundary (m³/s for inflow, Pa for pressure, m/s for Doppler).
/// Periodic inputs must explicitly include a closing sample with matching value.
#[derive(Debug, Clone, Serialize, Deserialize)]
#[serde(try_from = "WaveformInput")]
pub struct Waveform {
    times: Vec<f64>,
    values: Vec<f64>,
    periodic: bool,
}

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct WaveformInput {
    times: Vec<f64>,
    values: Vec<f64>,
    periodic: bool,
}

impl TryFrom<WaveformInput> for Waveform {
    type Error = Error;
    fn try_from(w: WaveformInput) -> Result<Self> {
        Self::new(w.times, w.values, w.periodic)
    }
}

impl Waveform {
    pub fn new(times: Vec<f64>, values: Vec<f64>, periodic: bool) -> Result<Self> {
        if times.len() < 2 || times.len() != values.len() || times.len() > 1_000_000 {
            return Err(Error::InvalidInput(
                "waveform needs 2 to 1000000 paired samples",
            ));
        }
        if times.iter().chain(&values).any(|v| !v.is_finite())
            || times[0] != 0.0
            || times.windows(2).any(|w| w[1] <= w[0])
        {
            return Err(Error::InvalidInput(
                "waveform times must start at zero and strictly increase; samples must be finite",
            ));
        }
        if periodic && values[0] != *values.last().expect("validated size") {
            return Err(Error::InvalidInput(
                "periodic waveform must close at its initial value",
            ));
        }
        Ok(Self {
            times,
            values,
            periodic,
        })
    }

    pub fn duration_seconds(&self) -> f64 {
        *self.times.last().expect("validated size")
    }
    pub fn is_periodic(&self) -> bool {
        self.periodic
    }
    pub fn times_seconds(&self) -> &[f64] {
        &self.times
    }
    pub fn values_si(&self) -> &[f64] {
        &self.values
    }

    pub fn sample(&self, time: Time) -> Result<f64> {
        let mut t = time.value;
        if !t.is_finite() || t < 0.0 {
            return Err(Error::InvalidInput(
                "sample time must be finite and nonnegative",
            ));
        }
        if self.periodic {
            t = t.rem_euclid(self.duration_seconds());
        } else if t > self.duration_seconds() {
            return Err(Error::InvalidInput("sample outside waveform interval"));
        }
        let i = self
            .times
            .partition_point(|v| *v < t)
            .clamp(1, self.times.len() - 1);
        let fraction = (t - self.times[i - 1]) / (self.times[i] - self.times[i - 1]);
        Ok(self.values[i - 1] * (1.0 - fraction) + self.values[i] * fraction)
    }
}
