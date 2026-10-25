use crate::{
    Limits,
    util::{malformed, number},
};
use hemo_core::uom::si::volume_rate::cubic_meter_per_second;
use hemo_core::{
    Area, Error, PA_PER_MMHG, Result, VolumeRate, boundary::CuffMeasurements, error::positive,
    waveform::Waveform,
};
use serde::Deserialize;

#[derive(Debug, Clone, Copy, Deserialize)]
#[serde(rename_all = "snake_case")]
pub enum MeasurementOrigin {
    Measured,
    Estimated,
}

pub struct ClinicalInputs {
    pub cuff: CuffMeasurements,
    pub cardiac_output: Option<(VolumeRate, MeasurementOrigin)>,
    pub left_ventricular_ejection_fraction: Option<f64>,
}
#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct ClinicalJson {
    systolic_bp_mmhg: f64,
    diastolic_bp_mmhg: f64,
    heart_rate_bpm: f64,
    cardiac_output_l_min: Option<f64>,
    cardiac_output_origin: Option<MeasurementOrigin>,
    lvef_percent: Option<f64>,
}
pub fn parse_clinical_json(bytes: &[u8], limits: Limits) -> Result<ClinicalInputs> {
    limits.check_input(bytes)?;
    let input: ClinicalJson = serde_json::from_slice(bytes).map_err(|_| malformed())?;
    let cuff = CuffMeasurements::from_clinical(
        input.systolic_bp_mmhg,
        input.diastolic_bp_mmhg,
        input.heart_rate_bpm,
    )?;
    let cardiac_output = match (input.cardiac_output_l_min, input.cardiac_output_origin) {
        (None, None) => None,
        (Some(value), Some(origin)) => {
            positive(value, "cardiac output must be positive")?;
            Some((
                VolumeRate::new::<cubic_meter_per_second>(value / 60000.0),
                origin,
            ))
        }
        _ => {
            return Err(Error::InvalidInput(
                "cardiac output and its provenance must be supplied together",
            ));
        }
    };
    if input
        .lvef_percent
        .is_some_and(|v| !v.is_finite() || !(0.0..=100.0).contains(&v))
    {
        return Err(Error::InvalidInput("LVEF must lie in [0,100] percent"));
    }
    Ok(ClinicalInputs {
        cuff,
        cardiac_output,
        left_ventricular_ejection_fraction: input.lvef_percent.map(|v| v / 100.0),
    })
}

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum SignalKind {
    DopplerVelocity,
    ArterialPressure,
    VolumeFlow,
}
pub struct HemodynamicSignal {
    pub kind: SignalKind,
    pub waveform: Waveform,
}
impl HemodynamicSignal {
    /// Convert a Doppler velocity profile to volumetric inflow. The caller
    /// supplies cross-section area and the mean/measured velocity ratio (1 for
    /// spatial-mean Doppler, 0.5 for a parabolic centerline measurement).
    pub fn doppler_to_inflow(&self, area: Area, mean_to_measured_ratio: f64) -> Result<Waveform> {
        if self.kind != SignalKind::DopplerVelocity {
            return Err(Error::InvalidInput("velocity signal required"));
        }
        positive(area.value, "Doppler cross-section area must be positive")?;
        if !mean_to_measured_ratio.is_finite()
            || mean_to_measured_ratio <= 0.0
            || mean_to_measured_ratio > 1.0
        {
            return Err(Error::InvalidInput(
                "velocity profile ratio must lie in (0,1]",
            ));
        }
        let values = self
            .waveform
            .values_si()
            .iter()
            .map(|v| v * area.value * mean_to_measured_ratio)
            .collect();
        // Preserve the explicitly chosen periodicity rather than inferring it
        // from coincident endpoint values of a nonperiodic recording.
        Waveform::new(
            self.waveform.times_seconds().to_vec(),
            values,
            self.waveform.is_periodic(),
        )
    }
}

/// CSV with exactly two named columns. Time is relative seconds starting at
/// zero. Supported value headers: velocity_m_s, pressure_pa, pressure_mmhg,
/// flow_m3_s, flow_ml_s. Arbitrary columns and source labels are rejected.
pub fn parse_signal_csv(bytes: &[u8], periodic: bool, limits: Limits) -> Result<HemodynamicSignal> {
    limits.check_input(bytes)?;
    let text = std::str::from_utf8(bytes).map_err(|_| malformed())?;
    let mut lines = text.lines().map(str::trim).filter(|s| !s.is_empty());
    let header: Vec<_> = lines
        .next()
        .ok_or_else(malformed)?
        .split(',')
        .take(3)
        .map(str::trim)
        .collect();
    if header.len() != 2 || header[0] != "time_s" {
        return Err(Error::InvalidInput(
            "waveform requires time_s and one SI/clinical value column",
        ));
    }
    let (kind, scale) = match header[1] {
        "velocity_m_s" => (SignalKind::DopplerVelocity, 1.0),
        "pressure_pa" => (SignalKind::ArterialPressure, 1.0),
        "pressure_mmhg" => (SignalKind::ArterialPressure, PA_PER_MMHG),
        "flow_m3_s" => (SignalKind::VolumeFlow, 1.0),
        "flow_ml_s" => (SignalKind::VolumeFlow, 1e-6),
        _ => return Err(Error::Unsupported("waveform value column")),
    };
    let mut times = Vec::new();
    let mut values = Vec::new();
    for line in lines {
        if times.len() >= limits.waveform_samples || times.len() >= limits.decoded_bytes / 16 {
            return Err(Error::ResourceLimit("waveform sample count"));
        }
        let (time, value) = line.split_once(',').ok_or_else(malformed)?;
        times.push(number(time.trim())?);
        values.push(number(value.trim())? * scale);
    }
    Ok(HemodynamicSignal {
        kind,
        waveform: Waveform::new(times, values, periodic)?,
    })
}
