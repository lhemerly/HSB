//! Explicit effective wall parameters for the thin-wall elastic tube model.
use crate::{Error, Length, Pressure, Result, error::positive};
use serde::{Deserialize, Serialize};
use uom::si::{length::meter, pressure::pascal};

/// Effective homogeneous isotropic wall, not bare stent-strut material.
/// No material parameters are inferred from an intervention name or pressure.
#[derive(Debug, Clone, Copy, PartialEq, Serialize, Deserialize)]
#[serde(try_from = "WallInput", into = "WallInput")]
pub struct ElasticWall {
    young_modulus: Pressure,
    thickness: Length,
    poisson_ratio: f64,
}
#[derive(Serialize, Deserialize)]
#[serde(deny_unknown_fields)]
struct WallInput {
    young_modulus_pa: f64,
    thickness_m: f64,
    poisson_ratio: f64,
}
impl ElasticWall {
    pub fn new(young_modulus: Pressure, thickness: Length, poisson_ratio: f64) -> Result<Self> {
        positive(young_modulus.value, "wall modulus must be positive")?;
        positive(thickness.value, "wall thickness must be positive")?;
        if !poisson_ratio.is_finite() || !(0.0..=0.5).contains(&poisson_ratio) {
            return Err(Error::InvalidInput(
                "wall Poisson ratio must lie in [0,0.5]",
            ));
        }
        Ok(Self {
            young_modulus,
            thickness,
            poisson_ratio,
        })
    }
    pub fn young_modulus(self) -> Pressure {
        self.young_modulus
    }
    pub fn thickness(self) -> Length {
        self.thickness
    }
    pub fn poisson_ratio(self) -> f64 {
        self.poisson_ratio
    }
    /// K = E h / ((1-nu²) r0), for P-P_ref = K(sqrt(A/A_ref)-1).
    /// Thin-wall, small-strain constitutive assumptions remain the caller's
    /// modeling choice; this is not a pressure-dependent plasticity law.
    pub fn tube_stiffness(self, reference_radius: Length) -> Result<Pressure> {
        positive(reference_radius.value, "reference radius must be positive")?;
        let stiffness = self.young_modulus * (self.thickness / reference_radius).value
            / (1.0 - self.poisson_ratio.powi(2));
        positive(stiffness.value, "wall stiffness overflow")?;
        Ok(stiffness)
    }
}
impl TryFrom<WallInput> for ElasticWall {
    type Error = Error;
    fn try_from(value: WallInput) -> Result<Self> {
        Self::new(
            Pressure::new::<pascal>(value.young_modulus_pa),
            Length::new::<meter>(value.thickness_m),
            value.poisson_ratio,
        )
    }
}
impl From<ElasticWall> for WallInput {
    fn from(value: ElasticWall) -> Self {
        Self {
            young_modulus_pa: value.young_modulus.value,
            thickness_m: value.thickness.value,
            poisson_ratio: value.poisson_ratio,
        }
    }
}
