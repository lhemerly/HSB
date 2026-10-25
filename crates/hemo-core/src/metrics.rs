//! Biomarkers use time integration, not unweighted sample averages.
use crate::{DynamicViscosity, Error, Pressure, Result, error::positive};

pub type Vector3 = [f64; 3];
pub type Tensor3 = [[f64; 3]; 3];

/// Incompressible Newtonian Cauchy stress: -p I + mu (grad u + grad u^T).
pub fn cauchy_stress(
    pressure: Pressure,
    viscosity: DynamicViscosity,
    velocity_gradient_per_second: Tensor3,
) -> Result<Tensor3> {
    positive(viscosity.value, "viscosity must be positive")?;
    if !pressure.value.is_finite()
        || velocity_gradient_per_second
            .iter()
            .flatten()
            .any(|x| !x.is_finite())
    {
        return Err(Error::InvalidInput("stress inputs must be finite"));
    }
    let mut stress = [[0.0; 3]; 3];
    for i in 0..3 {
        for j in 0..3 {
            stress[i][j] = viscosity.value
                * (velocity_gradient_per_second[i][j] + velocity_gradient_per_second[j][i])
                - if i == j { pressure.value } else { 0.0 };
        }
    }
    if stress.iter().flatten().any(|x| !x.is_finite()) {
        return Err(Error::Numerical("stress overflow"));
    }
    Ok(stress)
}

/// Tangential traction sigma.n - (n.sigma.n)n, in Pa. Rejects non-unit normals.
pub fn wall_shear_stress(stress_pa: Tensor3, normal: Vector3) -> Result<Vector3> {
    if stress_pa
        .iter()
        .flatten()
        .chain(normal.iter())
        .any(|x| !x.is_finite())
        || (dot(normal, normal) - 1.0).abs() > 1e-6
    {
        return Err(Error::InvalidInput(
            "finite stress and a unit wall normal are required",
        ));
    }
    let traction = stress_pa.map(|row| dot(row, normal));
    let normal_stress = dot(traction, normal);
    let shear = std::array::from_fn(|i| traction[i] - normal_stress * normal[i]);
    if shear.iter().any(|x| !x.is_finite()) {
        return Err(Error::Numerical("wall shear stress overflow"));
    }
    Ok(shear)
}

#[derive(Debug, Clone, Copy, PartialEq)]
pub struct ShearMetrics {
    pub time_averaged_wss_pa: f64,
    /// Undefined when the time-integral of the WSS magnitude is zero.
    pub oscillatory_shear_index: Option<f64>,
    pub peak_wss_pa: f64,
}

pub fn shear_metrics(times_seconds: &[f64], wss_pa: &[Vector3]) -> Result<ShearMetrics> {
    if times_seconds.len() < 2
        || times_seconds.len() != wss_pa.len()
        || times_seconds
            .iter()
            .chain(wss_pa.iter().flatten())
            .any(|x| !x.is_finite())
        || times_seconds.windows(2).any(|w| w[1] <= w[0])
    {
        return Err(Error::InvalidInput(
            "shear integration requires finite ordered paired samples",
        ));
    }
    let mut vector_integral = [0.0; 3];
    let mut magnitude_integral = 0.0;
    let mut peak: f64 = 0.0;
    for (t, w) in times_seconds.windows(2).zip(wss_pa.windows(2)) {
        let dt = t[1] - t[0];
        let a = norm(w[0]);
        let b = norm(w[1]);
        peak = peak.max(a).max(b);
        magnitude_integral += dt * (a + b) / 2.0;
        for (i, integral) in vector_integral.iter_mut().enumerate() {
            *integral += dt * (w[0][i] + w[1][i]) / 2.0;
        }
    }
    let duration = times_seconds[times_seconds.len() - 1] - times_seconds[0];
    if !magnitude_integral.is_finite()
        || !duration.is_finite()
        || vector_integral.iter().any(|v| !v.is_finite())
    {
        return Err(Error::Numerical("shear integration overflow"));
    }
    Ok(ShearMetrics {
        time_averaged_wss_pa: magnitude_integral / duration,
        oscillatory_shear_index: (magnitude_integral > 0.0)
            .then(|| (0.5 * (1.0 - norm(vector_integral) / magnitude_integral)).clamp(0.0, 0.5)),
        peak_wss_pa: peak,
    })
}

/// Ratio of cycle-mean distal and aortic pressures. Calling this FFR requires
/// hyperemic boundary conditions; this function does not establish hyperemia.
pub fn pressure_ratio(distal: Pressure, aortic: Pressure) -> Result<f64> {
    positive(aortic.value, "aortic pressure must be positive")?;
    crate::error::nonnegative(distal.value, "distal pressure must be nonnegative")?;
    let ratio = distal.value / aortic.value;
    if !ratio.is_finite() {
        return Err(Error::Numerical("pressure ratio overflow"));
    }
    Ok(ratio)
}

fn dot(a: Vector3, b: Vector3) -> f64 {
    a.iter().zip(b).map(|(a, b)| a * b).sum()
}
fn norm(a: Vector3) -> f64 {
    a[0].hypot(a[1]).hypot(a[2])
}
