//! Shared SI quantities, constitutive laws and numerical contracts.
//!
//! The core has no IO, runtime, storage, geometry, GPU or solver dependency.
//! Unit-bearing quantities cross module boundaries; solver arrays may use
//! explicitly documented SI `f64` values internally.

pub mod blood;
pub mod boundary;
pub mod error;
pub mod metrics;
pub mod wall;
pub mod waveform;

pub use error::{Error, Result};
pub use uom;
pub use uom::si::f64::{
    Area, DynamicViscosity, Frequency, Length, MassDensity, Pressure, Time, Velocity, Volume,
    VolumeRate,
};

/// Conversion factor for conventional millimetres of mercury.
pub const PA_PER_MMHG: f64 = 133.322_387_415;

pub fn pressure_from_mmhg(value: f64) -> Pressure {
    Pressure::new::<uom::si::pressure::pascal>(value * PA_PER_MMHG)
}

pub fn pressure_to_mmhg(value: Pressure) -> f64 {
    value.get::<uom::si::pressure::pascal>() / PA_PER_MMHG
}

/// Compile-time dimensional checking is inherited from `uom`.
///
/// ```compile_fail
/// use hemo_core::{Length, Pressure};
/// let invalid = Length::default() + Pressure::default();
/// ```
pub struct DimensionalAnalysis;
