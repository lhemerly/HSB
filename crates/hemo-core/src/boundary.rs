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
