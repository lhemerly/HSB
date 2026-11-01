//! Beeler–Reuter 1977 mammalian ventricular single-cell research model.
//!
//! The equations and parameter choices follow the Physiome Model Repository's
//! CellML exposure `c1` (changeset cb090c96a2ce). This historical mammalian
//! model is not a calibrated human model or software for medical decisions.
//! Time is in ms, voltage in mV, membrane stimulus in µA/mm², and calcium uses
//! the concentration units of that exposure.
use hemo_core::{Error, Result};

/// State ordering is voltage, m, h, j, intracellular calcium, d, f, x1.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct State {
    pub voltage_mv: f64,
    pub m: f64,
    pub h: f64,
    pub j: f64,
    pub calcium: f64,
    pub d: f64,
    pub f: f64,
    pub x1: f64,
}

impl Default for State {
    fn default() -> Self {
        Self {
            voltage_mv: -84.624,
            m: 0.011,
            h: 0.988,
            j: 0.975,
            calcium: 1e-4,
            d: 0.003,
            f: 0.994,
            x1: 0.0001,
        }
    }
}

impl State {
    pub fn values(self) -> [f64; 8] {
        [
            self.voltage_mv,
            self.m,
            self.h,
            self.j,
            self.calcium,
            self.d,
            self.f,
            self.x1,
        ]
    }

    pub(crate) fn validate(self) -> Result<()> {
        if !self.voltage_mv.is_finite()
            || !self.calcium.is_finite()
            || self.calcium <= 0.0
            || [self.m, self.h, self.j, self.d, self.f, self.x1]
                .iter()
                .any(|g| !g.is_finite() || !(0.0..=1.0).contains(g))
        {
            return Err(Error::InvalidInput("Beeler–Reuter state"));
        }
        Ok(())
    }
}

/// Per-millisecond derivatives in the order returned by `State::values`.
#[derive(Clone, Copy, Debug)]
pub struct Rates(pub [f64; 8]);

/// Choice of gate-rate constants. The default retains the published CellML
/// exposure; CEPS uses rounded coefficients in three exponents. Matching
/// these coefficients alone does not establish agreement with CEPS tissue.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum EquationVariant {
    #[default]
    Cellml,
    CepsRoundedRates,
}

/// Compute cell derivatives. Positive stimulus denotes inward depolarizing current.
pub fn rates(state: State, stimulus_ua_mm2: f64) -> Result<Rates> {
    rates_with_variant(state, stimulus_ua_mm2, EquationVariant::Cellml)
}

/// Compute rates using an explicitly chosen gate-rate convention.
pub fn rates_with_variant(
    state: State,
    stimulus_ua_mm2: f64,
    variant: EquationVariant,
) -> Result<Rates> {
    state.validate()?;
    if !stimulus_ua_mm2.is_finite() {
        return Err(Error::InvalidInput("Beeler–Reuter stimulus"));
    }
    let v = state.voltage_mv;
    let xm = v + 47.0;
    let am = if xm == 0.0 {
        10.0
    } else {
        -xm / (-0.1 * xm).exp_m1()
    };
    let bm = 40.0 * (-0.056 * (v + 72.0)).exp();
    let ah = 0.126 * (-0.25 * (v + 77.0)).exp();
    let bh = 1.7 / (1.0 + (-0.082 * (v + 22.5)).exp());
    let aj = 0.055 * (-0.25 * (v + 78.0)).exp() / (1.0 + (-0.2 * (v + 78.0)).exp());
    let bj = 0.3 / (1.0 + (-0.1 * (v + 32.0)).exp());
    let (ad_exponent, af_exponent, ax_exponent) = match variant {
        EquationVariant::Cellml => (-(v - 5.0) / 13.89, (v + 28.0) / 6.67, (v + 50.0) / 17.5),
        EquationVariant::CepsRoundedRates => {
            (-(v - 5.0) * 0.072, (v + 28.0) * 0.15, (v + 50.0) * 0.057)
        }
    };
    let ad = 0.095 * (-(v - 5.0) / 100.0).exp() / (1.0 + ad_exponent.exp());
    let bd = 0.07 * (-(v + 44.0) / 59.0).exp() / (1.0 + ((v + 44.0) / 20.0).exp());
    let af = 0.012 * (-(v + 28.0) / 125.0).exp() / (1.0 + af_exponent.exp());
    let bf = 0.0065 * (-(v + 30.0) / 50.0).exp() / (1.0 + (-(v + 30.0) / 5.0).exp());
    let ax = 0.0005 * ((v + 50.0) / 12.1).exp() / (1.0 + ax_exponent.exp());
    let bx = 0.0013 * (-(v + 20.0) / 16.67).exp() / (1.0 + (-(v + 20.0) / 25.0).exp());
    let reversal_s = -82.3 - 13.0287 * (state.calcium * 0.001).ln();
    let i_s = 0.0009 * state.d * state.f * (v - reversal_s);
    let i_na = (0.04 * state.m.powi(3) * state.h * state.j + 0.00003) * (v - 50.0);
    let i_x = state.x1 * 0.008 * (0.04 * (v + 77.0)).exp_m1() / (0.04 * (v + 35.0)).exp();
    let xk = v + 23.0;
    let removable = if xk == 0.0 {
        5.0
    } else {
        0.2 * xk / -(-0.04 * xk).exp_m1()
    };
    let i_k = 0.0035
        * (4.0 * (0.04 * (v + 85.0)).exp_m1()
            / ((0.08 * (v + 53.0)).exp() + (0.04 * (v + 53.0)).exp())
            + removable);
    let result = [
        (stimulus_ua_mm2 - i_na - i_s - i_x - i_k) / 0.01,
        am * (1.0 - state.m) - bm * state.m,
        ah * (1.0 - state.h) - bh * state.h,
        aj * (1.0 - state.j) - bj * state.j,
        -0.01 * i_s + 0.07 * (0.0001 - state.calcium),
        ad * (1.0 - state.d) - bd * state.d,
        af * (1.0 - state.f) - bf * state.f,
        ax * (1.0 - state.x1) - bx * state.x1,
    ];
    if result.iter().any(|x| !x.is_finite()) {
        return Err(Error::Numerical("Beeler–Reuter derivative"));
    }
    Ok(Rates(result))
}

/// Explicit Euler candidate. Failure leaves the supplied state unchanged;
/// the caller must select a time step appropriate for these stiff kinetics.
pub fn step(old: State, dt_ms: f64, stimulus_ua_mm2: f64) -> Result<State> {
    step_with_variant(old, dt_ms, stimulus_ua_mm2, EquationVariant::Cellml)
}

/// Explicit Euler candidate with an explicitly selected gate-rate convention.
pub fn step_with_variant(
    old: State,
    dt_ms: f64,
    stimulus_ua_mm2: f64,
    variant: EquationVariant,
) -> Result<State> {
    if !dt_ms.is_finite() || dt_ms <= 0.0 {
        return Err(Error::InvalidInput("Beeler–Reuter time step"));
    }
    let derivative = rates_with_variant(old, stimulus_ua_mm2, variant)?;
    step_with_rates(old, dt_ms, derivative)
}

// Share the exact Euler cell update with the reaction–diffusion tissue path,
// avoiding a second evaluation of the nonlinear ionic rates.
pub(crate) fn step_with_rates(old: State, dt_ms: f64, derivative: Rates) -> Result<State> {
    if !dt_ms.is_finite() || dt_ms <= 0.0 {
        return Err(Error::InvalidInput("Beeler–Reuter time step"));
    }
    let derivative = derivative.0;
    let old = old.values();
    let next = std::array::from_fn::<_, 8, _>(|i| old[i] + dt_ms * derivative[i]);
    let state = State {
        voltage_mv: next[0],
        m: next[1],
        h: next[2],
        j: next[3],
        calcium: next[4],
        d: next[5],
        f: next[6],
        x1: next[7],
    };
    state
        .validate()
        .map_err(|_| Error::Numerical("Beeler–Reuter state update"))?;
    Ok(state)
}
