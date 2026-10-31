//! Nonlinear 1D arterial flow with experimental elastic tube laws.
//!
//! A conservative MacCormack predictor/corrector uses adaptive CFL-limited
//! substeps. No artificial pressure or area clamping is performed: loss of
//! positivity, supercritical boundary data or exhausted work returns an error.
//! Characteristic network coupling is separate from the spatial scheme.
pub mod coupling;
pub mod dynamics;
pub mod network;
use hemo_core::uom::si::{
    area::square_meter, pressure::pascal, volume_rate::cubic_meter_per_second,
};
use hemo_core::{
    Area, DynamicViscosity, Error, Length, MassDensity, Pressure, Result, Time, VolumeRate,
    error::positive,
};

#[derive(Debug, Clone, Copy)]
pub struct Tube {
    length: Length,
    reference_area: Area,
    reference_pressure: Pressure,
    stiffness: Pressure,
    density: MassDensity,
    viscosity: DynamicViscosity,
    wall_law: WallLaw,
}

/// Constitutive law; both variants use a pressure-valued reference stiffness.
#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub enum WallLaw {
    /// `P_ref + K*(sqrt(A/A_ref)-1)`, the legacy default.
    SquareRoot,
    /// `P_ref + K*(1-sqrt(A_ref/A))`, an experimental Olufsen form.
    Olufsen,
}

impl Tube {
    /// Construct the existing square-root tube law from explicit effective wall
    /// properties, assuming a circular reference section of the supplied area.
    pub fn from_wall(
        length: Length,
        reference_area: Area,
        reference_pressure: Pressure,
        wall: hemo_core::wall::ElasticWall,
        density: MassDensity,
        viscosity: DynamicViscosity,
    ) -> Result<Self> {
        positive(reference_area.value, "reference area must be positive")?;
        let radius = Length::new::<hemo_core::uom::si::length::meter>(
            (reference_area.value / std::f64::consts::PI).sqrt(),
        );
        Self::new(
            length,
            reference_area,
            reference_pressure,
            wall.tube_stiffness(radius)?,
            density,
            viscosity,
        )
    }

    /// P(A) = P_ref + K (sqrt(A/A_ref) - 1). K is a pressure, and includes
    /// wall thickness and elastic modulus; it is not Young's modulus itself.
    pub fn new(
        length: Length,
        reference_area: Area,
        reference_pressure: Pressure,
        stiffness: Pressure,
        density: MassDensity,
        viscosity: DynamicViscosity,
    ) -> Result<Self> {
        for v in [
            length.value,
            reference_area.value,
            stiffness.value,
            density.value,
            viscosity.value,
        ] {
            positive(
                v,
                "tube dimensions and material properties must be positive",
            )?;
        }
        if !reference_pressure.value.is_finite() {
            return Err(Error::InvalidInput("reference pressure must be finite"));
        }
        Ok(Self {
            length,
            reference_area,
            reference_pressure,
            stiffness,
            density,
            viscosity,
            wall_law: WallLaw::SquareRoot,
        })
    }
    /// Select an experimental constitutive law before creating the vessel.
    pub fn with_wall_law(mut self, law: WallLaw) -> Self {
        self.wall_law = law;
        self
    }
    pub fn wall_law(&self) -> WallLaw {
        self.wall_law
    }
    pub fn length(&self) -> Length {
        self.length
    }
    pub fn reference_area(&self) -> Area {
        self.reference_area
    }
    /// Constant mass density shared by this vessel, in SI units.
    pub fn density(&self) -> MassDensity {
        self.density
    }
    pub fn pressure(&self, area: Area) -> Result<Pressure> {
        positive(area.value, "area must be positive")?;
        let ratio = (area.value / self.reference_area.value).sqrt();
        let value = self.reference_pressure.value
            + self.stiffness.value
                * match self.wall_law {
                    WallLaw::SquareRoot => ratio - 1.0,
                    WallLaw::Olufsen => 1.0 - 1.0 / ratio,
                };
        if !value.is_finite() {
            return Err(Error::Numerical("tube pressure overflow"));
        }
        Ok(Pressure::new::<pascal>(value))
    }
    pub fn area_at_pressure(&self, pressure: Pressure) -> Result<Area> {
        let offset = (pressure.value - self.reference_pressure.value) / self.stiffness.value;
        let root = match self.wall_law {
            WallLaw::SquareRoot => 1.0 + offset,
            WallLaw::Olufsen => 1.0 - offset,
        };
        positive(root, "pressure lies outside the positive-area tube law")?;
        let area = match self.wall_law {
            WallLaw::SquareRoot => self.reference_area.value * root.powi(2),
            WallLaw::Olufsen => self.reference_area.value / root.powi(2),
        };
        positive(area, "tube area overflow")?;
        Ok(Area::new::<square_meter>(area))
    }
    pub fn wave_speed_m_s(&self, area: Area) -> Result<f64> {
        positive(area.value, "area must be positive")?;
        let c = self.wave_speed(area.value);
        positive(c, "wave speed must be finite and positive")?;
        Ok(c)
    }
    fn wave_speed(&self, area: f64) -> f64 {
        let ratio = (area / self.reference_area.value).sqrt();
        (self.stiffness.value / (2.0 * self.density.value)
            * match self.wall_law {
                WallLaw::SquareRoot => ratio,
                WallLaw::Olufsen => 1.0 / ratio,
            })
        .sqrt()
    }
    fn characteristic_sign(&self) -> f64 {
        match self.wall_law {
            WallLaw::SquareRoot => 1.0,
            WallLaw::Olufsen => -1.0,
        }
    }
    fn flux(&self, state: [f64; 2]) -> [f64; 2] {
        let [a, q] = state;
        [
            q,
            q * q / a
                + match self.wall_law {
                    WallLaw::SquareRoot => {
                        self.stiffness.value * a * (a / self.reference_area.value).sqrt()
                            / (3.0 * self.density.value)
                    }
                    WallLaw::Olufsen => {
                        self.stiffness.value * a * (self.reference_area.value / a).sqrt()
                            / self.density.value
                    }
                },
        ]
    }
    fn friction(&self, state: [f64; 2]) -> f64 {
        -8.0 * std::f64::consts::PI * self.viscosity.value / self.density.value * state[1]
            / state[0]
    }
}

#[derive(Debug, Clone, Copy)]
pub struct CellState {
    pub area: Area,
    pub flow: VolumeRate,
}
impl CellState {
    fn raw(self) -> [f64; 2] {
        [self.area.value, self.flow.value]
    }
    fn from_raw(x: [f64; 2]) -> Self {
        Self {
            area: Area::new::<square_meter>(x[0]),
            flow: VolumeRate::new::<cubic_meter_per_second>(x[1]),
        }
    }
}

#[derive(Debug, Clone, Copy)]
pub enum Boundary {
    /// Zero-gradient extrapolation. Exact for a uniform state; only approximate
    /// absorption for finite-amplitude waves.
    Transmissive,
    Pressure(Pressure),
    Flow(VolumeRate),
    /// P_face = P_reservoir + R(nQ), with nQ positive out of the vessel.
    /// Distinct directional resistances represent a finite-leakage valve.
    Resistive {
        pressure: Pressure,
        outward_resistance: hemo_core::boundary::Resistance,
        inward_resistance: hemo_core::boundary::Resistance,
    },
    /// Reflective, impermeable end.
    Closed,
}

#[derive(Debug, Clone, Copy)]
pub struct SolverOptions {
    pub cfl: f64,
    pub maximum_steps: usize,
}
impl Default for SolverOptions {
    fn default() -> Self {
        Self {
            cfl: 0.5,
            maximum_steps: 1_000_000,
        }
    }
}

#[derive(Debug, Clone)]
pub struct Vessel {
    tube: Tube,
    state: Vec<[f64; 2]>,
    time_seconds: f64,
    options: SolverOptions,
}

impl Vessel {
    pub fn new(tube: Tube, initial: Vec<CellState>, options: SolverOptions) -> Result<Self> {
        if !(8..=100_000).contains(&initial.len())
            || !options.cfl.is_finite()
            || options.cfl <= 0.0
            || options.cfl > 0.9
            || options.maximum_steps == 0
        {
            return Err(Error::InvalidInput(
                "invalid vessel grid or CFL configuration",
            ));
        }
        let state: Vec<_> = initial.into_iter().map(CellState::raw).collect();
        validate_state(&state)?;
        Ok(Self {
            tube,
            state,
            time_seconds: 0.0,
            options,
        })
    }
    pub fn tube(&self) -> Tube {
        self.tube
    }
    pub fn time_seconds(&self) -> f64 {
        self.time_seconds
    }
    pub fn cells(&self) -> impl ExactSizeIterator<Item = CellState> + '_ {
        self.state.iter().copied().map(CellState::from_raw)
    }
    pub fn volume_m3(&self) -> f64 {
        self.state.iter().map(|s| s[0]).sum::<f64>() * self.tube.length.value
            / self.state.len() as f64
    }

    /// Advance transactionally: invalid boundaries or a failed numerical step
    /// leave the original vessel unchanged. Boundary callback times are in s.
    /// The callback must be deterministic and side-effect free: rejected
    /// predictor trials can query it again at earlier times.
    pub fn advance(
        &mut self,
        duration: Time,
        boundaries: impl Fn(f64) -> Result<(Boundary, Boundary)>,
    ) -> Result<usize> {
        positive(duration.value, "advance duration must be positive")?;
        let target = self.time_seconds + duration.value;
        if !target.is_finite() || target <= self.time_seconds {
            return Err(Error::InvalidInput("invalid target time"));
        }
        let mut working = self.clone();
        let steps = working.advance_inner(target, &boundaries)?;
        *self = working;
        Ok(steps)
    }

    fn advance_inner(
        &mut self,
        target: f64,
        boundaries: &impl Fn(f64) -> Result<(Boundary, Boundary)>,
    ) -> Result<usize> {
        let n = self.state.len();
        let mut predictor = vec![[0.0; 2]; n];
        let mut next = predictor.clone();
        let mut steps = 0;
        while self.time_seconds < target {
            if steps >= self.options.maximum_steps {
                return Err(Error::ResourceLimit("1D step budget"));
            }
            let (left_bc, right_bc) = boundaries(self.time_seconds)?;
            let left = self.ghost(self.state[0], left_bc, true)?;
            let right = self.ghost(self.state[n - 1], right_bc, false)?;
            let current_boundaries = [
                BoundarySample::new(self.tube, left, left_bc),
                BoundarySample::new(self.tube, right, right_bc),
            ];
            let mut dt = stable_dt(
                self.tube,
                &self.state,
                &current_boundaries,
                1.0,
                self.options.cfl,
            )?
            .min(target - self.time_seconds);
            // A changed boundary or predictor state can increase wave speed.
            // Bound retries separately from the accepted-step budget.
            let mut attempts = 0;
            let predicted_boundaries = loop {
                if attempts >= 64 {
                    return Err(Error::ResourceLimit("1D predictor attempt budget"));
                }
                attempts += 1;
                if !dt.is_finite() || dt <= 0.0 || self.time_seconds + dt == self.time_seconds {
                    return Err(Error::Numerical("1D time step cannot advance"));
                }
                SpatialStep {
                    tube: self.tube,
                    dt,
                    drag: 1.0,
                }
                .predict(&self.state, right, &mut predictor);
                validate_state(&predictor)?;
                let (predicted_left_bc, predicted_right_bc) = boundaries(self.time_seconds + dt)?;
                let predicted_left = self.ghost(predictor[0], predicted_left_bc, true)?;
                let predicted_right = self.ghost(predictor[n - 1], predicted_right_bc, false)?;
                let predicted_boundaries = [
                    BoundarySample::new(self.tube, predicted_left, predicted_left_bc),
                    BoundarySample::new(self.tube, predicted_right, predicted_right_bc),
                ];
                let limit = stable_dt(
                    self.tube,
                    &predictor,
                    &predicted_boundaries,
                    1.0,
                    self.options.cfl,
                )?;
                if dt > limit * (1.0 + 1e-12) {
                    dt = limit;
                    continue;
                }
                break predicted_boundaries;
            };
            let spatial = SpatialStep {
                tube: self.tube,
                dt,
                drag: 1.0,
            };
            spatial.correct(
                &self.state,
                &predictor,
                &current_boundaries,
                &predicted_boundaries,
                &mut next,
            );
            validate_state(&next)?;
            std::mem::swap(&mut self.state, &mut next);
            self.time_seconds = if dt == target - self.time_seconds {
                target
            } else {
                self.time_seconds + dt
            };
            steps += 1;
        }
        Ok(steps)
    }

    fn ghost(&self, interior: [f64; 2], boundary: Boundary, inlet: bool) -> Result<[f64; 2]> {
        let [ai, qi] = interior;
        let ci = self.tube.wave_speed(ai);
        if qi.abs() / ai >= ci {
            return Err(Error::Numerical("1D boundaries require subcritical flow"));
        }
        let sign = if inlet { -1.0 } else { 1.0 };
        let wall_sign = self.tube.characteristic_sign();
        let invariant = qi / ai + sign * wall_sign * 4.0 * ci;
        let result = match boundary {
            Boundary::Transmissive => interior,
            Boundary::Closed => [ai, -qi],
            Boundary::Pressure(pressure) => {
                let a = self.tube.area_at_pressure(pressure)?.value;
                [
                    a,
                    a * (invariant - sign * wall_sign * 4.0 * self.tube.wave_speed(a)),
                ]
            }
            Boundary::Flow(flow) => {
                let q = flow.value;
                if !q.is_finite() {
                    return Err(Error::InvalidInput("boundary flow must be finite"));
                }
                let mut a = ai;
                let mut converged = false;
                for _ in 0..80 {
                    let c = self.tube.wave_speed(a);
                    let residual = q / a + sign * wall_sign * 4.0 * c - invariant;
                    if residual.abs() < 1e-10 * ci.max(1.0) {
                        converged = true;
                        break;
                    }
                    let derivative = -q / a.powi(2) + sign * c / a;
                    if !derivative.is_finite() || derivative == 0.0 {
                        break;
                    }
                    a = (a - residual / derivative).clamp(0.5 * a, 1.5 * a);
                }
                if !converged {
                    return Err(Error::Numerical(
                        "characteristic flow boundary did not converge",
                    ));
                }
                [a, q]
            }
            Boundary::Resistive {
                pressure,
                outward_resistance,
                inward_resistance,
            } => coupling::solve_resistive(
                coupling::CharacteristicPort {
                    tube: self.tube,
                    interior: CellState::from_raw(interior),
                    end: if inlet {
                        coupling::VesselEnd::Start
                    } else {
                        coupling::VesselEnd::End
                    },
                },
                pressure.value,
                outward_resistance.si(),
                inward_resistance.si(),
                Default::default(),
            )?,
        };
        validate_state(&[result])?;
        if result[1].abs() / result[0] >= self.tube.wave_speed(result[0]) {
            return Err(Error::Numerical("supercritical boundary state"));
        }
        Ok(result)
    }
}

#[derive(Debug, Clone, Copy)]
struct BoundarySample {
    state: [f64; 2],
    flux: [f64; 2],
}
impl BoundarySample {
    fn new(tube: Tube, state: [f64; 2], boundary: Boundary) -> Self {
        let mut flux = tube.flux(state);
        if matches!(boundary, Boundary::Closed) {
            flux[0] = 0.0;
        }
        Self { state, flux }
    }
    fn physical(tube: Tube, state: [f64; 2]) -> Self {
        Self {
            state,
            flux: tube.flux(state),
        }
    }
}
fn stable_dt(
    tube: Tube,
    state: &[[f64; 2]],
    boundaries: &[BoundarySample; 2],
    drag: f64,
    cfl: f64,
) -> Result<f64> {
    let mut max_speed: f64 = 0.0;
    let mut friction_rate: f64 = 0.0;
    for cell in state.iter().chain(boundaries.iter().map(|b| &b.state)) {
        max_speed = max_speed.max((cell[1] / cell[0]).abs() + tube.wave_speed(cell[0]));
        friction_rate = friction_rate.max(
            drag * 8.0 * std::f64::consts::PI * tube.viscosity.value / tube.density.value / cell[0],
        );
    }
    positive(max_speed, "invalid 1D characteristic speed")?;
    let dt = (cfl * tube.length.value / state.len() as f64 / max_speed).min(0.5 / friction_rate);
    positive(dt, "invalid 1D stable step")?;
    Ok(dt)
}
struct SpatialStep {
    tube: Tube,
    dt: f64,
    drag: f64,
}
impl SpatialStep {
    fn predict(&self, state: &[[f64; 2]], right: [f64; 2], output: &mut [[f64; 2]]) {
        let n = state.len();
        let dx = self.tube.length.value / n as f64;
        for (i, predicted) in output.iter_mut().enumerate() {
            let f = self.tube.flux(state[i]);
            let fr = self
                .tube
                .flux(if i + 1 == n { right } else { state[i + 1] });
            for k in 0..2 {
                predicted[k] = state[i][k] - self.dt / dx * (fr[k] - f[k]);
            }
            predicted[1] += self.dt * self.drag * self.tube.friction(state[i]);
        }
    }
    fn correct(
        &self,
        state: &[[f64; 2]],
        predicted: &[[f64; 2]],
        old_bounds: &[BoundarySample; 2],
        new_bounds: &[BoundarySample; 2],
        output: &mut [[f64; 2]],
    ) {
        let n = state.len();
        let dx = self.tube.length.value / n as f64;
        for i in 0..n {
            let f = self.tube.flux(predicted[i]);
            let fl = self.tube.flux(if i == 0 {
                new_bounds[0].state
            } else {
                predicted[i - 1]
            });
            for k in 0..2 {
                output[i][k] =
                    0.5 * (state[i][k] + predicted[i][k] - self.dt / dx * (f[k] - fl[k]));
            }
            output[i][1] += 0.5 * self.dt * self.drag * self.tube.friction(predicted[i]);
        }
        // Replace MacCormack's one-sided stencil flux by the same physical
        // boundary flux used by the coupled vessel/capacitor at both stages.
        let stencil_left = [
            self.tube.flux(state[0]),
            self.tube.flux(new_bounds[0].state),
        ];
        let stencil_right = [
            self.tube.flux(old_bounds[1].state),
            self.tube.flux(predicted[n - 1]),
        ];
        for k in 0..2 {
            let left = 0.5 * (old_bounds[0].flux[k] + new_bounds[0].flux[k]);
            let right = 0.5 * (old_bounds[1].flux[k] + new_bounds[1].flux[k]);
            output[0][k] += self.dt / dx * (left - 0.5 * (stencil_left[0][k] + stencil_left[1][k]));
            output[n - 1][k] -=
                self.dt / dx * (right - 0.5 * (stencil_right[0][k] + stencil_right[1][k]));
        }
    }
}

fn validate_state(state: &[[f64; 2]]) -> Result<()> {
    if state
        .iter()
        .any(|s| !s[0].is_finite() || s[0] <= 0.0 || !s[1].is_finite())
    {
        return Err(Error::Numerical("nonpositive area or nonfinite 1D state"));
    }
    Ok(())
}

#[cfg(test)]
mod olufsen_law_tests {
    use super::*;
    use hemo_core::uom::si::{
        dynamic_viscosity::pascal_second, length::meter, mass_density::kilogram_per_cubic_meter,
    };
    fn tube() -> Tube {
        Tube::new(
            Length::new::<meter>(0.1),
            Area::new::<square_meter>(1e-4),
            Pressure::new::<pascal>(10000.),
            Pressure::new::<pascal>(100000.),
            MassDensity::new::<kilogram_per_cubic_meter>(1060.),
            DynamicViscosity::new::<pascal_second>(0.004),
        )
        .unwrap()
        .with_wall_law(WallLaw::Olufsen)
    }
    #[test]
    fn pressure_inverse_wave_speed_and_conservative_flux_are_consistent() {
        let t = tube();
        for factor in [0.5, 0.8, 1., 1.2, 2.] {
            let area = 1e-4 * factor;
            let a = Area::new::<square_meter>(area);
            let p = t.pressure(a).unwrap();
            let expected = 10000. + 100000. * (1. - 1. / factor.sqrt());
            assert!((p.value - expected).abs() < 1e-9);
            assert!((t.area_at_pressure(p).unwrap().value / area - 1.).abs() < 1e-12);
            let h = area * 1e-5;
            let plus = t
                .pressure(Area::new::<square_meter>(area + h))
                .unwrap()
                .value;
            let minus = t
                .pressure(Area::new::<square_meter>(area - h))
                .unwrap()
                .value;
            let dp = (plus - minus) / (2. * h);
            let c = t.wave_speed_m_s(a).unwrap();
            assert!((c * c - area * dp / 1060.).abs() < 1e-7 * c * c);
            let fp = t.flux([area + h, 0.])[1];
            let fm = t.flux([area - h, 0.])[1];
            let df = (fp - fm) / (2. * h);
            assert!((df - area * dp / 1060.).abs() < 1e-7 * df.abs());
        }
        assert!(
            t.area_at_pressure(Pressure::new::<pascal>(110000.))
                .is_err()
        );
        assert!(
            t.area_at_pressure(Pressure::new::<pascal>(110001.))
                .is_err()
        );
        assert!(t.pressure(Area::new::<square_meter>(0.)).is_err());
    }
}
