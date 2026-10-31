use crate::{
    Error, Frequency, Length, Pressure, Result, Time, Volume, VolumeRate, error::positive,
    pressure_from_mmhg,
};
use serde::{Deserialize, Serialize};
use uom::si::{
    frequency::hertz, length::meter, pressure::pascal, time::second, volume::cubic_meter,
    volume_rate::cubic_meter_per_second,
};

/// Shared intervention/solver constraint. Complete closure is represented
/// separately from a finite increase in hydraulic resistance.
#[derive(Debug, Clone, Copy, PartialEq, Serialize)]
pub enum FlowRestriction {
    ResistanceMultiplier(f64),
    Closed,
}
impl FlowRestriction {
    pub fn validate(self) -> Result<()> {
        if let Self::ResistanceMultiplier(value) = self
            && (!value.is_finite() || value < 1.0)
        {
            return Err(Error::InvalidInput(
                "resistance multiplier must be finite and at least one",
            ));
        }
        Ok(())
    }
}

/// Hydraulic resistance in Pa s / m³, with dimensionally typed operations.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(try_from = "f64", into = "f64")]
pub struct Resistance(f64);

impl Resistance {
    pub fn from_si(value: f64) -> Result<Self> {
        positive(value, "resistance must be finite and positive")?;
        Ok(Self(value))
    }
    pub fn si(self) -> f64 {
        self.0
    }
    pub fn pressure_drop(self, flow: VolumeRate) -> Pressure {
        Pressure::new::<pascal>(self.0 * flow.get::<cubic_meter_per_second>())
    }
    pub fn flow(self, pressure_drop: Pressure) -> VolumeRate {
        VolumeRate::new::<cubic_meter_per_second>(pressure_drop.get::<pascal>() / self.0)
    }
}

impl TryFrom<f64> for Resistance {
    type Error = Error;
    fn try_from(value: f64) -> Result<Self> {
        Self::from_si(value)
    }
}
impl From<Resistance> for f64 {
    fn from(value: Resistance) -> Self {
        value.0
    }
}

/// Hydraulic compliance in m³ / Pa.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(try_from = "f64", into = "f64")]
pub struct Compliance(f64);

impl Compliance {
    pub fn from_si(value: f64) -> Result<Self> {
        positive(value, "compliance must be finite and positive")?;
        Ok(Self(value))
    }
    pub fn si(self) -> f64 {
        self.0
    }
    pub fn volume(self, pressure: Pressure) -> Volume {
        Volume::new::<cubic_meter>(self.0 * pressure.get::<pascal>())
    }
    pub fn pressure(self, volume: Volume) -> Pressure {
        Pressure::new::<pascal>(volume.get::<cubic_meter>() / self.0)
    }
    pub fn time_constant(self, resistance: Resistance) -> Time {
        Time::new::<second>(self.0 * resistance.0)
    }
}
impl TryFrom<f64> for Compliance {
    type Error = Error;
    fn try_from(value: f64) -> Result<Self> {
        Self::from_si(value)
    }
}
impl From<Compliance> for f64 {
    fn from(value: Compliance) -> Self {
        value.0
    }
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct WindkesselRcr {
    pub proximal: Resistance,
    pub distal: Resistance,
    pub compliance: Compliance,
    pub venous_pressure: Pressure,
}

impl WindkesselRcr {
    pub fn validate(&self) -> Result<()> {
        if !self.venous_pressure.value.is_finite() {
            return Err(Error::InvalidInput("venous pressure must be finite"));
        }
        Ok(())
    }
    pub fn inlet_pressure(&self, capacitor: Pressure, inflow: VolumeRate) -> Pressure {
        capacitor + self.proximal.pressure_drop(inflow)
    }
    pub fn outflow(&self, capacitor: Pressure) -> VolumeRate {
        self.distal.flow(capacitor - self.venous_pressure)
    }
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct CuffMeasurements {
    pub systolic: Pressure,
    pub diastolic: Pressure,
    pub heart_rate: Frequency,
}

impl CuffMeasurements {
    pub fn from_clinical(
        systolic_mmhg: f64,
        diastolic_mmhg: f64,
        heart_rate_bpm: f64,
    ) -> Result<Self> {
        let result = Self {
            systolic: pressure_from_mmhg(systolic_mmhg),
            diastolic: pressure_from_mmhg(diastolic_mmhg),
            heart_rate: Frequency::new::<hertz>(heart_rate_bpm / 60.0),
        };
        result.validate()?;
        Ok(result)
    }
    pub fn validate(&self) -> Result<()> {
        positive(self.systolic.value, "systolic pressure must be positive")?;
        positive(self.diastolic.value, "diastolic pressure must be positive")?;
        positive(self.heart_rate.value, "heart rate must be positive")?;
        if self.systolic <= self.diastolic {
            return Err(Error::InvalidInput(
                "systolic pressure must exceed diastolic pressure",
            ));
        }
        Ok(())
    }
    pub fn mean_arterial_pressure(&self) -> Pressure {
        self.diastolic + (self.systolic - self.diastolic) / 3.0
    }
    pub fn period(&self) -> Time {
        Time::new::<second>(1.0 / self.heart_rate.get::<hertz>())
    }
}

/// Calibrate an RCR circuit at each terminal outlet. Cardiac output is required:
/// cuff pressure and HR alone do not determine it. Caller must track whether CO
/// is measured or estimated. Murray fractions preserve parallel total R and C.
pub fn calibrate_outlets(
    cuff: CuffMeasurements,
    cardiac_output: VolumeRate,
    venous_pressure: Pressure,
    outlet_radii: &[Length],
    proximal_fraction: f64,
) -> Result<Vec<WindkesselRcr>> {
    cuff.validate()?;
    positive(cardiac_output.value, "cardiac output must be positive")?;
    if outlet_radii.is_empty()
        || !proximal_fraction.is_finite()
        || proximal_fraction <= 0.0
        || proximal_fraction >= 1.0
    {
        return Err(Error::InvalidInput(
            "outlets and proximal resistance fraction are invalid",
        ));
    }
    let pressure_drop = cuff.mean_arterial_pressure() - venous_pressure;
    positive(pressure_drop.value, "MAP must exceed venous pressure")?;
    let resistance = pressure_drop.get::<pascal>() / cardiac_output.get::<cubic_meter_per_second>();
    let stroke_volume =
        cardiac_output.get::<cubic_meter_per_second>() / cuff.heart_rate.get::<hertz>();
    let compliance = stroke_volume / (cuff.systolic - cuff.diastolic).get::<pascal>();
    // Normalize before cubing to avoid overflow for extreme finite inputs.
    let mut maximum: f64 = 0.0;
    for r in outlet_radii {
        positive(r.get::<meter>(), "outlet radius must be positive")?;
        maximum = maximum.max(r.get::<meter>());
    }
    let weights: Vec<_> = outlet_radii
        .iter()
        .map(|r| (r.get::<meter>() / maximum).powi(3))
        .collect();
    let sum: f64 = weights.iter().sum();
    weights
        .into_iter()
        .map(|w| {
            let fraction = w / sum;
            Ok(WindkesselRcr {
                proximal: Resistance::from_si(resistance * proximal_fraction / fraction)?,
                distal: Resistance::from_si(resistance * (1.0 - proximal_fraction) / fraction)?,
                compliance: Compliance::from_si(compliance * fraction)?,
                venous_pressure,
            })
        })
        .collect()
}

/// Closed caller-specified interval. It carries no probability interpretation.
#[derive(Debug, Clone, Copy)]
pub struct ClosedRange<T> {
    pub minimum: T,
    pub maximum: T,
}

/// Independent ranges for the inputs of the cuff-based RCR heuristic.
#[derive(Debug, Clone, Copy)]
pub struct CuffMeasurementRanges {
    pub systolic: ClosedRange<Pressure>,
    pub diastolic: ClosedRange<Pressure>,
    pub heart_rate: ClosedRange<Frequency>,
}

/// Marginal bounds for one outlet; extrema need not occur in one scenario.
#[derive(Debug, Clone, Copy)]
pub struct WindkesselRcrBounds {
    pub proximal: ClosedRange<Resistance>,
    pub distal: ClosedRange<Resistance>,
    pub compliance: ClosedRange<Compliance>,
    pub venous_pressure: ClosedRange<Pressure>,
}

fn validate_range(lo: f64, hi: f64, strictly_positive: bool) -> Result<()> {
    if !lo.is_finite() || !hi.is_finite() || lo > hi || (strictly_positive && lo <= 0.0) {
        return Err(Error::InvalidInput("invalid calibration input range"));
    }
    Ok(())
}

/// Propagate independent closed input ranges through [`calibrate_outlets`].
///
/// Bounds are marginal, floating-point results for this heuristic only. They
/// are not joint bounds, probabilities, confidence intervals, or validation.
/// Every combination in the input box must be valid; no filtering is applied.
pub fn calibrate_outlet_ranges(
    cuff: CuffMeasurementRanges,
    cardiac_output: ClosedRange<VolumeRate>,
    venous_pressure: ClosedRange<Pressure>,
    outlet_radii: &[ClosedRange<Length>],
    proximal_fraction: ClosedRange<f64>,
) -> Result<Vec<WindkesselRcrBounds>> {
    let (s0, s1) = (cuff.systolic.minimum.value, cuff.systolic.maximum.value);
    let (d0, d1) = (cuff.diastolic.minimum.value, cuff.diastolic.maximum.value);
    let (h0, h1) = (cuff.heart_rate.minimum.value, cuff.heart_rate.maximum.value);
    let (q0, q1) = (cardiac_output.minimum.value, cardiac_output.maximum.value);
    let (v0, v1) = (venous_pressure.minimum.value, venous_pressure.maximum.value);
    let (a0, a1) = (proximal_fraction.minimum, proximal_fraction.maximum);
    for (lo, hi) in [(s0, s1), (d0, d1), (h0, h1), (q0, q1), (a0, a1)] {
        validate_range(lo, hi, true)?;
    }
    validate_range(v0, v1, false)?;
    if s0 <= d1 || a1 >= 1.0 || outlet_radii.is_empty() {
        return Err(Error::InvalidInput("invalid RCR calibration input box"));
    }
    if outlet_radii.len() > 100_000 {
        return Err(Error::ResourceLimit("RCR calibration outlet count"));
    }
    let drop_min = d0 + (s0 - d0) / 3.0 - v1;
    let drop_max = d1 + (s1 - d1) / 3.0 - v0;
    positive(drop_min, "minimum MAP must exceed maximum venous pressure")?;
    positive(drop_max, "invalid maximum pressure drop")?;
    let r_min = drop_min / q1;
    let r_max = drop_max / q0;
    let c_min = (q0 / h1) / (s1 - d0);
    let c_max = (q1 / h0) / (s0 - d1);
    for value in [r_min, r_max, c_min, c_max] {
        positive(value, "RCR calibration range overflow or underflow")?;
    }

    let mut max_radius = 0.0_f64;
    for radius in outlet_radii {
        validate_range(radius.minimum.value, radius.maximum.value, true)?;
        max_radius = max_radius.max(radius.maximum.value);
    }
    let mut weights = Vec::with_capacity(outlet_radii.len());
    let mut prefix_min = vec![0.0];
    let mut prefix_max = vec![0.0];
    for radius in outlet_radii {
        let lo = (radius.minimum.value / max_radius).powi(3);
        let hi = (radius.maximum.value / max_radius).powi(3);
        positive(lo, "RCR radius range underflow")?;
        positive(hi, "RCR radius range underflow")?;
        weights.push((lo, hi));
        prefix_min.push(prefix_min.last().copied().unwrap() + lo);
        prefix_max.push(prefix_max.last().copied().unwrap() + hi);
    }
    let mut suffix_min = 0.0;
    let mut suffix_max = 0.0;
    let mut result = Vec::with_capacity(outlet_radii.len());
    for i in (0..weights.len()).rev() {
        let (own_min, own_max) = weights[i];
        let f_min = own_min / (own_min + prefix_max[i] + suffix_max);
        let f_max = own_max / (own_max + prefix_min[i] + suffix_min);
        positive(f_min, "RCR fraction range underflow")?;
        positive(f_max, "RCR fraction range underflow")?;
        result.push(WindkesselRcrBounds {
            proximal: ClosedRange {
                minimum: Resistance::from_si(r_min * a0 / f_max)?,
                maximum: Resistance::from_si(r_max * a1 / f_min)?,
            },
            distal: ClosedRange {
                minimum: Resistance::from_si(r_min * (1.0 - a1) / f_max)?,
                maximum: Resistance::from_si(r_max * (1.0 - a0) / f_min)?,
            },
            compliance: ClosedRange {
                minimum: Compliance::from_si(c_min * f_min)?,
                maximum: Compliance::from_si(c_max * f_max)?,
            },
            venous_pressure,
        });
        suffix_min += own_min;
        suffix_max += own_max;
    }
    result.reverse();
    Ok(result)
}
