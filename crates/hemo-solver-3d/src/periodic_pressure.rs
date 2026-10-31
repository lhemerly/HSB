//! Bounded f64 CPU diagnostic for mean-free incompressible periodic pressure.
//!
//! Projection and spectral filtering change the supplied velocity; this is not
//! lattice equation-of-state pressure, a wall-boundary solver, or clinical CFD.
use crate::{MAX_CELLS, State};
use hemo_core::{Error, Result};
use rustfft::{Fft, FftPlanner, num_complex::Complex};
use std::f64::consts::PI;

/// Cubic periodic box. Input cells use x-fastest `(z,y,x)` storage and SI units.
#[derive(Debug, Clone, Copy)]
pub struct PeriodicPressureConfig {
    pub cells_per_axis: usize,
    pub box_length_m: f64,
    pub density_kg_m3: f64,
}

/// Diagnostics apply to this projected/filtered periodic approximation only.
#[derive(Debug, Clone, Copy)]
pub struct PressureDiagnostics {
    pub normalized_spectral_divergence: f64,
    pub relative_poisson_residual: f64,
    pub relative_velocity_change: f64,
    pub max_velocity_imaginary_m_s: f64,
    pub max_pressure_imaginary_pa: f64,
}

/// Independent output arrays; no input or lattice state is changed.
#[derive(Debug, Clone)]
pub struct PeriodicPressure {
    pub projected_velocity_m_s: Vec<[f64; 3]>,
    /// Zero-mean incompressible diagnostic pressure in pascals.
    pub pressure_pa: Vec<f64>,
    pub diagnostics: PressureDiagnostics,
}

#[derive(Clone, Copy)]
struct Mode {
    k: [f64; 3],
    k2: f64,
    retained: bool,
}
fn finite_complex(v: Complex<f64>) -> bool {
    v.re.is_finite() && v.im.is_finite()
}
pub(crate) fn mode_index(i: usize, n: usize) -> isize {
    if i <= (n - 1) / 2 {
        i as isize
    } else {
        i as isize - n as isize
    }
}
fn check_control(cancelled: &impl Fn() -> bool) -> Result<()> {
    if cancelled() {
        Err(Error::Cancelled)
    } else {
        Ok(())
    }
}

pub(crate) fn fft3(
    data: &mut [Complex<f64>],
    n: usize,
    fft: &dyn Fft<f64>,
    inverse: bool,
    cancelled: &impl Fn() -> bool,
) -> Result<()> {
    let mut scratch = vec![Complex::new(0., 0.); fft.get_inplace_scratch_len()];
    let mut line = vec![Complex::new(0., 0.); n];
    for z in 0..n {
        for y in 0..n {
            if (z * n + y) & 63 == 0 {
                check_control(cancelled)?;
            }
            let base = (z * n + y) * n;
            fft.process_with_scratch(&mut data[base..base + n], &mut scratch);
        }
    }
    for z in 0..n {
        for x in 0..n {
            if (z * n + x) & 63 == 0 {
                check_control(cancelled)?;
            }
            for y in 0..n {
                line[y] = data[(z * n + y) * n + x];
            }
            fft.process_with_scratch(&mut line, &mut scratch);
            for y in 0..n {
                data[(z * n + y) * n + x] = line[y];
            }
        }
    }
    for y in 0..n {
        for x in 0..n {
            if (y * n + x) & 63 == 0 {
                check_control(cancelled)?;
            }
            for z in 0..n {
                line[z] = data[(z * n + y) * n + x];
            }
            fft.process_with_scratch(&mut line, &mut scratch);
            for z in 0..n {
                data[(z * n + y) * n + x] = line[z];
            }
        }
    }
    let scale = if inverse {
        1. / (data.len() as f64)
    } else {
        1.
    };
    for item in data.iter_mut() {
        *item *= scale;
        if !finite_complex(*item) {
            return Err(Error::Numerical("periodic pressure FFT overflow"));
        }
    }
    Ok(())
}

/// Recover a projected velocity and incompressible pressure from periodic SI
/// cell-centered velocities. The caller is responsible for periodicity and
/// suitability of the constant-density approximation.
pub fn recover_periodic_pressure(
    config: PeriodicPressureConfig,
    velocity_m_s: &[[f64; 3]],
    cancelled: impl Fn() -> bool,
) -> Result<PeriodicPressure> {
    check_control(&cancelled)?;
    let n = config.cells_per_axis;
    if !(8..=128).contains(&n)
        || !config.box_length_m.is_finite()
        || config.box_length_m <= 0.
        || !config.density_kg_m3.is_finite()
        || config.density_kg_m3 <= 0.
    {
        return Err(Error::InvalidInput("periodic pressure configuration"));
    }
    let count = n
        .checked_mul(n)
        .and_then(|v| v.checked_mul(n))
        .filter(|&v| v <= MAX_CELLS)
        .ok_or(Error::ResourceLimit("periodic pressure cell limit"))?;
    if velocity_m_s.len() != count || velocity_m_s.iter().flatten().any(|v| !v.is_finite()) {
        return Err(Error::InvalidInput("periodic pressure velocity field"));
    }
    let factor = 2. * PI / config.box_length_m;
    if !factor.is_finite() || factor <= 0. {
        return Err(Error::Numerical("periodic pressure wave scale"));
    }
    let mut modes = Vec::with_capacity(count);
    for z in 0..n {
        for y in 0..n {
            for x in 0..n {
                let index = [mode_index(x, n), mode_index(y, n), mode_index(z, n)];
                let k = index.map(|i| i as f64 * factor);
                let k2 = k.iter().map(|a| a * a).sum::<f64>();
                if !k2.is_finite() || (index != [0, 0, 0] && k2 == 0.) {
                    return Err(Error::Numerical("periodic pressure wave overflow"));
                }
                modes.push(Mode {
                    k,
                    k2,
                    retained: index.iter().all(|i| 3 * i.unsigned_abs() < n),
                });
            }
        }
    }
    let mut planner = FftPlanner::<f64>::new();
    let forward = planner.plan_fft_forward(n);
    let inverse = planner.plan_fft_inverse(n);
    // A uniform velocity contributes no pressure to a projected periodic flow.
    // Remove a representable reference before transforming and forming products
    // so that a large background does not swamp the fluctuating pressure.
    let reference = velocity_m_s[0];
    let mut spectra: [Vec<Complex<f64>>; 3] = std::array::from_fn(|axis| {
        velocity_m_s
            .iter()
            .map(|u| Complex::new(u[axis] - reference[axis], 0.))
            .collect()
    });
    for component in &mut spectra {
        fft3(component, n, forward.as_ref(), false, &cancelled)?;
    }
    let (mut div_sq, mut projected_sq) = (0., 0.);
    for (idx, mode) in modes.iter().enumerate() {
        if idx & 4095 == 0 {
            check_control(&cancelled)?;
        }
        if !mode.retained {
            for component in &mut spectra {
                component[idx] = Complex::new(0., 0.);
            }
            continue;
        }
        let dot = (0..3)
            .map(|i| spectra[i][idx] * mode.k[i])
            .sum::<Complex<f64>>();
        if mode.k2 > 0. {
            for (i, component) in spectra.iter_mut().enumerate() {
                component[idx] -= dot * (mode.k[i] / mode.k2);
            }
        }
        let residual = (0..3)
            .map(|i| spectra[i][idx] * mode.k[i])
            .sum::<Complex<f64>>();
        div_sq += residual.norm_sqr();
        projected_sq += (0..3)
            .map(|i| {
                let v = if idx == 0 {
                    spectra[i][idx] + Complex::new(reference[i] * count as f64, 0.)
                } else {
                    spectra[i][idx]
                };
                v.norm_sqr()
            })
            .sum::<f64>();
    }
    if !div_sq.is_finite() || !projected_sq.is_finite() {
        return Err(Error::Numerical("periodic pressure projection overflow"));
    }
    let divergence = if projected_sq > 0. {
        config.box_length_m * (div_sq / projected_sq).sqrt()
    } else {
        0.
    };
    let mut max_vel_imag: f64 = 0.;
    for component in &mut spectra {
        fft3(component, n, inverse.as_ref(), true, &cancelled)?;
        for v in component {
            max_vel_imag = max_vel_imag.max(v.im.abs());
        }
    }
    let mut projected = vec![[0.; 3]; count];
    let (mut change_sq, mut input_sq) = (0., 0.);
    for i in 0..count {
        for (axis, component) in spectra.iter().enumerate() {
            projected[i][axis] = component[i].re + reference[axis];
            change_sq += (projected[i][axis] - velocity_m_s[i][axis]).powi(2);
            input_sq += velocity_m_s[i][axis].powi(2);
        }
    }
    if !change_sq.is_finite() || !input_sq.is_finite() {
        return Err(Error::Numerical("periodic pressure velocity norm overflow"));
    }
    if input_sq == 0. && velocity_m_s.iter().flatten().any(|v| *v != 0.) {
        return Err(Error::Numerical(
            "periodic pressure velocity norm underflow",
        ));
    }
    let velocity_change = if input_sq > 0. {
        (change_sq / input_sq).sqrt()
    } else {
        change_sq.sqrt()
    };
    let mut source = vec![Complex::new(0., 0.); count];
    let mut product = vec![Complex::new(0., 0.); count];
    for i in 0..3 {
        for j in i..3 {
            check_control(&cancelled)?;
            for (idx, value) in product.iter_mut().enumerate() {
                *value = Complex::new(spectra[i][idx].re * spectra[j][idx].re, 0.);
            }
            fft3(&mut product, n, forward.as_ref(), false, &cancelled)?;
            let multiplier = if i == j { 1. } else { 2. };
            for (idx, mode) in modes.iter().enumerate() {
                if mode.retained {
                    source[idx] += product[idx] * (multiplier * mode.k[i] * mode.k[j]);
                }
            }
        }
    }
    if source.iter().any(|v| !finite_complex(*v)) {
        return Err(Error::Numerical("periodic pressure source overflow"));
    }
    let mut pressure_spectrum = vec![Complex::new(0., 0.); count];
    for (idx, mode) in modes.iter().enumerate() {
        if mode.retained && mode.k2 > 0. {
            pressure_spectrum[idx] = -source[idx] * (config.density_kg_m3 / mode.k2);
        }
    }
    fft3(
        &mut pressure_spectrum,
        n,
        inverse.as_ref(),
        true,
        &cancelled,
    )?;
    let max_pressure_imag = pressure_spectrum
        .iter()
        .map(|v| v.im.abs())
        .fold(0., f64::max);
    let mean = pressure_spectrum.iter().map(|v| v.re).sum::<f64>() / (count as f64);
    if !mean.is_finite() {
        return Err(Error::Numerical("periodic pressure mean overflow"));
    }
    let pressure: Vec<_> = pressure_spectrum.iter().map(|v| v.re - mean).collect();
    let mut verify: Vec<_> = pressure.iter().map(|p| Complex::new(*p, 0.)).collect();
    fft3(&mut verify, n, forward.as_ref(), false, &cancelled)?;
    let (mut residual_sq, mut rhs_sq) = (0., 0.);
    for idx in 0..count {
        let rhs = source[idx] * config.density_kg_m3;
        residual_sq += (-verify[idx] * modes[idx].k2 - rhs).norm_sqr();
        rhs_sq += rhs.norm_sqr();
    }
    if !residual_sq.is_finite() || !rhs_sq.is_finite() {
        return Err(Error::Numerical("periodic pressure residual overflow"));
    }
    if rhs_sq == 0. && source.iter().any(|v| v.re != 0. || v.im != 0.) {
        return Err(Error::Numerical("periodic pressure source norm underflow"));
    }
    let residual = if rhs_sq > 0. {
        (residual_sq / rhs_sq).sqrt()
    } else {
        residual_sq.sqrt()
    };
    if !divergence.is_finite() || !velocity_change.is_finite() || !residual.is_finite() {
        return Err(Error::Numerical("periodic pressure diagnostic overflow"));
    }
    check_control(&cancelled)?;
    Ok(PeriodicPressure {
        projected_velocity_m_s: projected,
        pressure_pa: pressure,
        diagnostics: PressureDiagnostics {
            normalized_spectral_divergence: divergence,
            relative_poisson_residual: residual,
            relative_velocity_change: velocity_change,
            max_velocity_imaginary_m_s: max_vel_imag,
            max_pressure_imaginary_pa: max_pressure_imag,
        },
    })
}

impl State {
    /// Explicit incompressible diagnostic; does not replace lattice pressure.
    pub fn diagnostic_periodic_pressure(
        &self,
        cancelled: impl Fn() -> bool,
    ) -> Result<PeriodicPressure> {
        check_control(&cancelled)?;
        let config = self.config();
        if config.wall_y
            || config.dimensions[0] != config.dimensions[1]
            || config.dimensions[1] != config.dimensions[2]
        {
            return Err(Error::InvalidInput(
                "periodic pressure requires a cubic periodic lattice",
            ));
        }
        let fields = self.fields()?;
        check_control(&cancelled)?;
        recover_periodic_pressure(
            PeriodicPressureConfig {
                cells_per_axis: config.dimensions[0],
                box_length_m: config.spacing_m * config.dimensions[0] as f64,
                density_kg_m3: config.density_kg_m3,
            },
            &fields.velocity_m_s,
            cancelled,
        )
    }
}
