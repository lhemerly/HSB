//! Experimental incompressible, periodic, constant-density CPU reference flow.
//!
//! The Fourier Galerkin approximation is dealiased, and its viscous linear
//! part is integrated exactly. This model has no walls, ports or forcing.
use crate::{
    MAX_CELLS,
    periodic_pressure::{
        PeriodicPressure, PeriodicPressureConfig, fft3, mode_index, recover_periodic_pressure,
    },
};
use hemo_core::{Error, Result};
use rustfft::{Fft, FftPlanner, num_complex::Complex};
use std::{f64::consts::PI, sync::Arc};

type Spectra = [Vec<Complex<f64>>; 3];

/// A periodic cube and constant material properties, in SI units.
#[derive(Clone, Copy, Debug)]
pub struct PeriodicFlowConfig {
    pub cells_per_axis: usize,
    pub box_length_m: f64,
    pub density_kg_m3: f64,
    pub kinematic_viscosity_m2_s: f64,
}

#[derive(Clone, Copy)]
struct Mode {
    k: [f64; 3],
    k2: f64,
    retained: bool,
}

/// State is private so a rejected step cannot mutate the committed solution.
#[derive(Clone)]
pub struct PeriodicFlow {
    config: PeriodicFlowConfig,
    time_s: f64,
    modes: Vec<Mode>,
    velocity_hat: Spectra,
    forward: Arc<dyn Fft<f64>>,
    inverse: Arc<dyn Fft<f64>>,
}

fn control(cancel: &impl Fn() -> bool) -> Result<()> {
    if cancel() {
        Err(Error::Cancelled)
    } else {
        Ok(())
    }
}
fn valid(v: Complex<f64>) -> bool {
    v.re.is_finite() && v.im.is_finite()
}
fn cross(a: [Complex<f64>; 3], b: [Complex<f64>; 3]) -> [Complex<f64>; 3] {
    [
        a[1] * b[2] - a[2] * b[1],
        a[2] * b[0] - a[0] * b[2],
        a[0] * b[1] - a[1] * b[0],
    ]
}

impl PeriodicFlow {
    /// Inputs are x-fastest cell-center velocities. Non-solenoidal and filtered
    /// components are rejected at a relative spectral L2 tolerance of 1e-10.
    pub fn new(
        config: PeriodicFlowConfig,
        velocity: &[[f64; 3]],
        cancel: impl Fn() -> bool,
    ) -> Result<Self> {
        control(&cancel)?;
        let n = config.cells_per_axis;
        if !(8..=128).contains(&n)
            || !config.box_length_m.is_finite()
            || config.box_length_m <= 0.
            || !config.density_kg_m3.is_finite()
            || config.density_kg_m3 <= 0.
            || !config.kinematic_viscosity_m2_s.is_finite()
            || config.kinematic_viscosity_m2_s < 0.
        {
            return Err(Error::InvalidInput("periodic flow configuration"));
        }
        let count = n
            .checked_mul(n)
            .and_then(|x| x.checked_mul(n))
            .filter(|&x| x <= MAX_CELLS)
            .ok_or(Error::ResourceLimit("periodic flow cell limit"))?;
        if velocity.len() != count || velocity.iter().flatten().any(|v| !v.is_finite()) {
            return Err(Error::InvalidInput("periodic flow velocity"));
        }
        let factor = 2. * PI / config.box_length_m;
        if !factor.is_finite() || factor <= 0. {
            return Err(Error::Numerical("periodic flow wave scale"));
        }
        let mut modes = Vec::with_capacity(count);
        for z in 0..n {
            for y in 0..n {
                for x in 0..n {
                    let ijk = [mode_index(x, n), mode_index(y, n), mode_index(z, n)];
                    let k = ijk.map(|i| i as f64 * factor);
                    let k2 = k.iter().map(|x| x * x).sum::<f64>();
                    if !k2.is_finite()
                        || (ijk != [0, 0, 0] && k2 == 0.)
                        || !(k2 * config.kinematic_viscosity_m2_s).is_finite()
                    {
                        return Err(Error::Numerical("periodic flow wave overflow"));
                    }
                    modes.push(Mode {
                        k,
                        k2,
                        retained: ijk.iter().all(|i| 3 * i.unsigned_abs() < n),
                    });
                }
            }
        }
        let mut planner = FftPlanner::<f64>::new();
        let forward = planner.plan_fft_forward(n);
        let inverse = planner.plan_fft_inverse(n);
        let mut velocity_hat: Spectra =
            std::array::from_fn(|a| velocity.iter().map(|u| Complex::new(u[a], 0.)).collect());
        for v in &mut velocity_hat {
            fft3(v, n, forward.as_ref(), false, &cancel)?;
        }
        let mut total = 0.;
        let mut discarded = 0.;
        for (i, m) in modes.iter().enumerate() {
            if i & 4095 == 0 {
                control(&cancel)?;
            }
            let u: [Complex<f64>; 3] = std::array::from_fn(|a| velocity_hat[a][i]);
            let dot = (0..3).map(|a| u[a] * m.k[a]).sum::<Complex<f64>>();
            for a in 0..3 {
                let p = if !m.retained {
                    Complex::new(0., 0.)
                } else if m.k2 > 0. {
                    u[a] - dot * (m.k[a] / m.k2)
                } else {
                    u[a]
                };
                total += u[a].norm_sqr();
                discarded += (u[a] - p).norm_sqr();
                velocity_hat[a][i] = p;
            }
        }
        if !total.is_finite()
            || !discarded.is_finite()
            || (total == 0. && velocity.iter().flatten().any(|&x| x != 0.))
        {
            return Err(Error::Numerical("periodic flow velocity norm"));
        }
        if discarded > total * 1e-20 {
            return Err(Error::InvalidInput(
                "periodic flow input is not solenoidal and band-limited",
            ));
        }
        Ok(Self {
            config,
            time_s: 0.,
            modes,
            velocity_hat,
            forward,
            inverse,
        })
    }

    pub fn time_s(&self) -> f64 {
        self.time_s
    }

    fn physical(&self, u: &Spectra, cancel: &impl Fn() -> bool) -> Result<Spectra> {
        let mut v = u.clone();
        for a in &mut v {
            fft3(
                a,
                self.config.cells_per_axis,
                self.inverse.as_ref(),
                true,
                cancel,
            )?;
        }
        Ok(v)
    }

    /// Return an independent array of the current cell-centered SI velocities.
    pub fn velocity(&self, cancel: impl Fn() -> bool) -> Result<Vec<[f64; 3]>> {
        let u = self.physical(&self.velocity_hat, &cancel)?;
        Ok((0..u[0].len())
            .map(|i| [u[0][i].re, u[1][i].re, u[2][i].re])
            .collect())
    }

    /// Independently recover mean-free incompressible pressure from the state.
    pub fn pressure(&self, cancel: impl Fn() -> bool) -> Result<PeriodicPressure> {
        let u = self.velocity(&cancel)?;
        recover_periodic_pressure(
            PeriodicPressureConfig {
                cells_per_axis: self.config.cells_per_axis,
                box_length_m: self.config.box_length_m,
                density_kg_m3: self.config.density_kg_m3,
            },
            &u,
            cancel,
        )
    }

    // P(u × curl u) equals -P((u·∇)u); P removes pressure gradients.
    fn nonlinear(&self, u: &Spectra, dt: f64, cancel: &impl Fn() -> bool) -> Result<Spectra> {
        let n = self.config.cells_per_axis;
        let count = self.modes.len();
        let vel = self.physical(u, cancel)?;
        let mut curl: Spectra = std::array::from_fn(|_| vec![Complex::new(0., 0.); count]);
        for (i, m) in self.modes.iter().enumerate() {
            if i & 4095 == 0 {
                control(cancel)?;
            }
            let c = cross(
                m.k.map(|x| Complex::new(0., x)),
                std::array::from_fn(|a| u[a][i]),
            );
            for a in 0..3 {
                curl[a][i] = c[a];
            }
        }
        for a in &mut curl {
            fft3(a, n, self.inverse.as_ref(), true, cancel)?;
        }
        let mut out: Spectra = std::array::from_fn(|_| vec![Complex::new(0., 0.); count]);
        let mut max_speed: f64 = 0.;
        for i in 0..count {
            if i & 4095 == 0 {
                control(cancel)?;
            }
            let v = [vel[0][i].re, vel[1][i].re, vel[2][i].re];
            let w = [curl[0][i].re, curl[1][i].re, curl[2][i].re];
            let speed = v.iter().map(|x| x * x).sum::<f64>().sqrt();
            max_speed = max_speed.max(speed);
            let c = cross(
                v.map(|x| Complex::new(x, 0.)),
                w.map(|x| Complex::new(x, 0.)),
            );
            for a in 0..3 {
                out[a][i] = c[a];
            }
        }
        // Conservative dimensionless bound, checked at each RK stage.
        let cfl = dt * max_speed * PI * (n as f64) / self.config.box_length_m;
        if !cfl.is_finite() || cfl > 0.5 {
            return Err(Error::ResourceLimit("periodic flow advective step limit"));
        }
        for a in &mut out {
            fft3(a, n, self.forward.as_ref(), false, cancel)?;
        }
        for (i, m) in self.modes.iter().enumerate() {
            if i & 4095 == 0 {
                control(cancel)?;
            }
            let dot = (0..3).map(|a| out[a][i] * m.k[a]).sum::<Complex<f64>>();
            for (a, component) in out.iter_mut().enumerate() {
                if !m.retained {
                    component[i] = Complex::new(0., 0.);
                } else if m.k2 > 0. {
                    component[i] -= dot * (m.k[a] / m.k2);
                }
                if !valid(component[i]) {
                    return Err(Error::Numerical("periodic flow nonlinear overflow"));
                }
            }
        }
        Ok(out)
    }

    /// One transactional integrating-factor RK4 step. Rejections leave state unchanged.
    pub fn advance(&mut self, dt: f64, cancel: impl Fn() -> bool) -> Result<()> {
        control(&cancel)?;
        let next = self.time_s + dt;
        if !dt.is_finite() || dt <= 0. || !next.is_finite() || next <= self.time_s {
            return Err(Error::InvalidInput("periodic flow timestep"));
        }
        let count = self.modes.len();
        let u = &self.velocity_hat;
        let e: Vec<f64> = self
            .modes
            .iter()
            .map(|m| (-self.config.kinematic_viscosity_m2_s * m.k2 * dt).exp())
            .collect();
        let eh: Vec<f64> = self
            .modes
            .iter()
            .map(|m| (-0.5 * self.config.kinematic_viscosity_m2_s * m.k2 * dt).exp())
            .collect();
        let n1 = self.nonlinear(u, dt, &cancel)?;
        let mut temp: Spectra = std::array::from_fn(|_| vec![Complex::new(0., 0.); count]);
        for a in 0..3 {
            for (i, &half) in eh.iter().enumerate() {
                temp[a][i] = half * (u[a][i] + n1[a][i] * (dt / 2.));
            }
        }
        let n2 = self.nonlinear(&temp, dt, &cancel)?;
        for a in 0..3 {
            for (i, &half) in eh.iter().enumerate() {
                temp[a][i] = half * u[a][i] + n2[a][i] * (dt / 2.);
            }
        }
        let n3 = self.nonlinear(&temp, dt, &cancel)?;
        for a in 0..3 {
            for i in 0..count {
                temp[a][i] = e[i] * u[a][i] + eh[i] * n3[a][i] * dt;
            }
        }
        let n4 = self.nonlinear(&temp, dt, &cancel)?;
        for a in 0..3 {
            for i in 0..count {
                if i & 4095 == 0 {
                    control(&cancel)?;
                }
                temp[a][i] = e[i] * u[a][i]
                    + (e[i] * n1[a][i] + 2. * eh[i] * n2[a][i] + 2. * eh[i] * n3[a][i] + n4[a][i])
                        * (dt / 6.);
                if !valid(temp[a][i]) {
                    return Err(Error::Numerical("periodic flow step overflow"));
                }
            }
        }
        control(&cancel)?;
        self.velocity_hat = temp;
        self.time_s = next;
        Ok(())
    }
}
