use crate::{DynamicViscosity, Error, Frequency, MassDensity, Result, Time, error::positive};
use serde::{Deserialize, Serialize};
use uom::si::{
    dynamic_viscosity::pascal_second, frequency::hertz, mass_density::kilogram_per_cubic_meter,
    time::second,
};

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub enum ViscosityModel {
    Newtonian {
        viscosity: DynamicViscosity,
    },
    CarreauYasuda {
        mu_zero: DynamicViscosity,
        mu_infinity: DynamicViscosity,
        relaxation: Time,
        transition: f64,
        power: f64,
    },
}

impl ViscosityModel {
    pub fn validate(&self) -> Result<()> {
        match *self {
            Self::Newtonian { viscosity } => positive(
                viscosity.get::<pascal_second>(),
                "viscosity must be positive",
            ),
            Self::CarreauYasuda {
                mu_zero,
                mu_infinity,
                relaxation,
                transition,
                power,
            } => {
                positive(
                    mu_infinity.get::<pascal_second>(),
                    "limiting viscosity must be positive",
                )?;
                positive(
                    relaxation.get::<second>(),
                    "relaxation time must be positive",
                )?;
                positive(transition, "transition exponent must be positive")?;
                if !mu_zero.value.is_finite()
                    || mu_zero < mu_infinity
                    || !power.is_finite()
                    || !(0.0..=1.0).contains(&power)
                {
                    return Err(Error::InvalidInput(
                        "invalid shear-thinning viscosity parameters",
                    ));
                }
                Ok(())
            }
        }
    }

    pub fn evaluate(&self, shear_rate: Frequency) -> Result<DynamicViscosity> {
        self.validate()?;
        let rate = shear_rate.get::<hertz>();
        crate::error::nonnegative(rate, "shear rate must be finite and nonnegative")?;
        Ok(match *self {
            Self::Newtonian { viscosity } => viscosity,
            Self::CarreauYasuda {
                mu_zero,
                mu_infinity,
                relaxation,
                transition,
                power,
            } => {
                let factor = (1.0 + (relaxation.get::<second>() * rate).powf(transition))
                    .powf((power - 1.0) / transition);
                mu_infinity + (mu_zero - mu_infinity) * factor
            }
        })
    }
}

#[derive(Debug, Clone, Copy, Serialize, Deserialize)]
pub struct Blood {
    pub density: MassDensity,
    pub viscosity: ViscosityModel,
}

impl Blood {
    pub fn validate(&self) -> Result<()> {
        positive(
            self.density.get::<kilogram_per_cubic_meter>(),
            "density must be positive",
        )?;
        self.viscosity.validate()
    }
}

impl Default for Blood {
    fn default() -> Self {
        Self {
            density: MassDensity::new::<kilogram_per_cubic_meter>(1060.0),
            viscosity: ViscosityModel::Newtonian {
                viscosity: DynamicViscosity::new::<pascal_second>(0.004),
            },
        }
    }
}
