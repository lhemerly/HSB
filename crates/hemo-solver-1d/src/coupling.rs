//! Subcritical characteristic matching at zero-volume junctions and RCR ports.
use crate::{CellState, Tube, validate_state};
use hemo_core::uom::si::{pressure::pascal, volume_rate::cubic_meter_per_second};
use hemo_core::{Error, Pressure, Result, VolumeRate, error::positive};

#[derive(Debug, Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash)]
pub enum VesselEnd {
    Start,
    End,
}
impl VesselEnd {
    pub(crate) fn sign(self) -> f64 {
        match self {
            Self::Start => -1.0,
            Self::End => 1.0,
        }
    }
    pub(crate) fn index(self) -> usize {
        match self {
            Self::Start => 0,
            Self::End => 1,
        }
    }
}
#[derive(Debug, Clone, Copy)]
pub enum JunctionModel {
    StaticPressure,
    TotalPressure,
}
#[derive(Debug, Clone, Copy)]
pub struct CouplingOptions {
    /// Maximum root updates; the state reached by the final update is checked.
    pub maximum_iterations: usize,
    pub pressure_tolerance_pa: f64,
    pub flow_tolerance_m3_s: f64,
}
impl Default for CouplingOptions {
    fn default() -> Self {
        Self {
            maximum_iterations: 80,
            pressure_tolerance_pa: 1e-6,
            flow_tolerance_m3_s: 1e-14,
        }
    }
}
impl CouplingOptions {
    pub(crate) fn validate(self) -> Result<()> {
        if !(1..=128).contains(&self.maximum_iterations) {
            return Err(Error::InvalidInput("invalid coupling iteration limit"));
        }
        positive(
            self.pressure_tolerance_pa,
            "invalid coupling pressure tolerance",
        )?;
        positive(self.flow_tolerance_m3_s, "invalid coupling flow tolerance")
    }
}
#[derive(Debug, Clone, Copy)]
pub struct CharacteristicPort {
    pub tube: Tube,
    pub interior: CellState,
    pub end: VesselEnd,
}
#[derive(Debug, Clone)]
pub struct JunctionSolution {
    /// State order is identical to the supplied port order.
    pub states: Vec<CellState>,
    pub common_head: Pressure,
    pub flow_residual_before_roundoff_correction: VolumeRate,
    pub maximum_head_mismatch: Pressure,
}

#[derive(Clone, Copy)]
struct Characteristic {
    port: CharacteristicPort,
    speed: f64,
    pressure: f64,
    invariant: f64,
}
impl Characteristic {
    fn new(port: CharacteristicPort) -> Result<Self> {
        validate_state(&[port.interior.raw()])?;
        let a = port.interior.area.value;
        let speed = port.tube.wave_speed(a);
        positive(speed, "invalid port wave speed")?;
        let velocity = port.interior.flow.value / a;
        if velocity.abs() >= speed {
            return Err(Error::Numerical("network ports require subcritical flow"));
        }
        // The sign normalizes either law's outgoing invariant to a positive j.
        Ok(Self {
            port,
            speed,
            pressure: port.tube.pressure(port.interior.area)?.value,
            invariant: port.tube.characteristic_sign() * port.end.sign() * velocity + 4.0 * speed,
        })
    }
    fn speed_bounds(self) -> (f64, f64) {
        (
            // Total head has zero derivative at the lower sonic limit. A
            // speed margin below sqrt(epsilon) vanishes when encoded as head,
            // making the quadratic inverse nonfinite at a bracket endpoint.
            self.invariant / 5.0 * (1.0 + 1e-5),
            self.invariant / 3.0 * (1.0 - 1e-5),
        )
    }
    fn state(self, speed: f64) -> Result<[f64; 2]> {
        let sign = self.port.tube.characteristic_sign();
        let ratio = speed / self.speed;
        let area = match self.port.tube.wall_law() {
            crate::WallLaw::SquareRoot => self.port.interior.area.value * ratio.powi(4),
            crate::WallLaw::Olufsen => self.port.interior.area.value / ratio.powi(4),
        };
        let velocity = self.port.end.sign() * sign * (self.invariant - 4.0 * speed);
        let state = [area, area * velocity];
        validate_state(&[state])?;
        if velocity.abs() >= self.port.tube.wave_speed(area) {
            return Err(Error::Numerical("supercritical coupled port"));
        }
        Ok(state)
    }
    fn head(self, speed: f64, model: JunctionModel) -> Result<f64> {
        let state = self.state(speed)?;
        head(self.port.tube, state, model)
    }
    fn head_bounds(self, model: JunctionModel) -> Result<(f64, f64)> {
        let (a, b) = self.speed_bounds();
        let (x, y) = (self.head(a, model)?, self.head(b, model)?);
        Ok((x.min(y), x.max(y)))
    }
    fn at_head(self, value: f64, model: JunctionModel) -> Result<([f64; 2], f64)> {
        let rho = self.port.tube.density.value;
        let speed = match model {
            JunctionModel::StaticPressure => (self.speed.powi(2)
                + self.port.tube.characteristic_sign() * (value - self.pressure) / (2.0 * rho))
                .sqrt(),
            JunctionModel::TotalPressure => {
                let sign = self.port.tube.characteristic_sign();
                let h = (value - self.pressure) / rho + 2.0 * sign * self.speed.powi(2);
                match self.port.tube.wall_law() {
                    crate::WallLaw::SquareRoot => {
                        0.2 * self.invariant + 0.1 * (10.0 * h - self.invariant.powi(2)).sqrt()
                    }
                    crate::WallLaw::Olufsen => {
                        self.invariant / 3.0
                            - (4.0 * self.invariant.powi(2) + 24.0 * h).sqrt() / 12.0
                    }
                }
            }
        };
        let state = self.state(speed)?;
        let derivative = match model {
            JunctionModel::StaticPressure => match self.port.tube.wall_law() {
                crate::WallLaw::SquareRoot => {
                    state[0] * (self.invariant - 5.0 * speed) / (rho * speed.powi(2))
                }
                crate::WallLaw::Olufsen => {
                    let outward_velocity = self.port.end.sign() * state[1] / state[0];
                    state[0] * (outward_velocity - speed) / (rho * speed.powi(2))
                }
            },
            JunctionModel::TotalPressure => -state[0] / (rho * speed),
        };
        if !derivative.is_finite() || derivative >= 0.0 {
            return Err(Error::Numerical("invalid junction derivative"));
        }
        Ok((state, derivative))
    }
}

/// Static-pressure response along the outgoing 1D characteristic. The flow
/// derivative is d(outward flow)/d(pressure), in m^3/(s Pa), and is negative.
#[derive(Debug, Clone, Copy)]
pub struct PressureResponse {
    pub state: CellState,
    pub outward_flow: VolumeRate,
    pub flow_derivative_m3_s_pa: f64,
}

impl CharacteristicPort {
    /// Admissible static-pressure interval with a margin from sonic endpoints.
    pub fn pressure_interval(self) -> Result<[Pressure; 2]> {
        let c = Characteristic::new(self)?;
        let (a, b) = c.head_bounds(JunctionModel::StaticPressure)?;
        Ok([Pressure::new::<pascal>(a), Pressure::new::<pascal>(b)])
    }

    pub fn at_pressure(self, pressure: Pressure) -> Result<PressureResponse> {
        if !pressure.value.is_finite() {
            return Err(Error::InvalidInput("nonfinite characteristic pressure"));
        }
        let c = Characteristic::new(self)?;
        let (a, b) = c.head_bounds(JunctionModel::StaticPressure)?;
        if pressure.value < a || pressure.value > b {
            return Err(Error::Numerical(
                "pressure outside subcritical port interval",
            ));
        }
        let (state, derivative) = c.at_head(pressure.value, JunctionModel::StaticPressure)?;
        Ok(PressureResponse {
            state: CellState::from_raw(state),
            outward_flow: VolumeRate::new::<cubic_meter_per_second>(self.end.sign() * state[1]),
            flow_derivative_m3_s_pa: derivative,
        })
    }

    /// Check an externally matched face state before it can supply a mass flux.
    /// This uses the same invariant tolerance as the junction roundoff check.
    pub fn validate_matched_state(self, state: CellState) -> Result<()> {
        let characteristic = Characteristic::new(self)?;
        validate_state(&[state.raw()])?;
        let speed = self.tube.wave_speed(state.area.value);
        let velocity = state.flow.value / state.area.value;
        if !speed.is_finite()
            || velocity.abs() >= speed
            || (self.tube.characteristic_sign() * self.end.sign() * velocity + 4.0 * speed
                - characteristic.invariant)
                .abs()
                > 1e-9 * speed.max(1.0)
        {
            return Err(Error::Numerical(
                "external state violates outgoing characteristic",
            ));
        }
        self.tube.pressure(state.area)?;
        Ok(())
    }
}
fn head(tube: Tube, state: [f64; 2], model: JunctionModel) -> Result<f64> {
    let mut p = tube.pressure(CellState::from_raw(state).area)?.value;
    if matches!(model, JunctionModel::TotalPressure) {
        p += 0.5 * tube.density.value * (state[1] / state[0]).powi(2);
    }
    if !p.is_finite() {
        return Err(Error::Numerical("junction pressure overflow"));
    }
    Ok(p)
}

pub fn solve_junction(
    ports: &[CharacteristicPort],
    model: JunctionModel,
    options: CouplingOptions,
) -> Result<JunctionSolution> {
    options.validate()?;
    if !(2..=1024).contains(&ports.len()) {
        return Err(Error::ResourceLimit("junction degree"));
    }
    let characteristics = ports
        .iter()
        .copied()
        .map(Characteristic::new)
        .collect::<Result<Vec<_>>>()?;
    let density = ports[0].tube.density.value;
    if ports
        .iter()
        .any(|p| (p.tube.density.value / density - 1.0).abs() > 1e-12)
    {
        return Err(Error::InvalidInput("junction density mismatch"));
    }
    let mut lower = f64::NEG_INFINITY;
    let mut upper = f64::INFINITY;
    for &port in &characteristics {
        let (a, b) = port.head_bounds(model)?;
        lower = lower.max(a);
        upper = upper.min(b);
    }
    if !lower.is_finite() || !upper.is_finite() || lower >= upper {
        return Err(Error::Numerical("no shared subcritical junction interval"));
    }
    let evaluate = |h| -> Result<(Vec<[f64; 2]>, f64, f64)> {
        let mut states = Vec::with_capacity(ports.len());
        let mut flow = 0.0;
        let mut derivative = 0.0;
        for port in &characteristics {
            let (state, d) = port.at_head(h, model)?;
            flow += port.port.end.sign() * state[1];
            derivative += d;
            states.push(state);
        }
        Ok((states, flow, derivative))
    };
    if evaluate(lower)?.1 < 0.0 || evaluate(upper)?.1 > 0.0 {
        return Err(Error::Numerical(
            "junction solution leaves subcritical interval",
        ));
    }
    let mut h = 0.5 * lower + 0.5 * upper;
    for iteration in 0..=options.maximum_iterations {
        let (mut states, residual, derivative) = evaluate(h)?;
        if residual.abs() <= options.flow_tolerance_m3_s
            && (residual / derivative).abs() <= options.pressure_tolerance_pa
        {
            // Remove only a root-solver/roundoff residual so the shared mass
            // flux sums to zero. Recheck both pressure and characteristic error.
            let last = states.len() - 1;
            let sum = states[..last]
                .iter()
                .zip(ports)
                .map(|(s, p)| p.end.sign() * s[1])
                .sum::<f64>();
            states[last][1] = -ports[last].end.sign() * sum;
            let mut mismatch: f64 = 0.0;
            for ((state, port), characteristic) in states.iter().zip(ports).zip(&characteristics) {
                validate_state(&[*state])?;
                let c = port.tube.wave_speed(state[0]);
                let u = state[1] / state[0];
                if u.abs() >= c
                    || (port.tube.characteristic_sign() * port.end.sign() * u + 4.0 * c
                        - characteristic.invariant)
                        .abs()
                        > 1e-9 * c.max(1.0)
                {
                    return Err(Error::Numerical(
                        "junction conservation correction exceeds characteristic tolerance",
                    ));
                }
                mismatch = mismatch.max((head(port.tube, *state, model)? - h).abs());
            }
            if mismatch > options.pressure_tolerance_pa * 4.0 + 32.0 * f64::EPSILON * h.abs() {
                return Err(Error::Numerical("junction head mismatch"));
            }
            return Ok(JunctionSolution {
                states: states.into_iter().map(CellState::from_raw).collect(),
                common_head: Pressure::new::<pascal>(h),
                flow_residual_before_roundoff_correction: VolumeRate::new::<cubic_meter_per_second>(
                    residual,
                ),
                maximum_head_mismatch: Pressure::new::<pascal>(mismatch),
            });
        }
        if iteration == options.maximum_iterations {
            break;
        }
        if residual > 0.0 {
            lower = h;
        } else {
            upper = h;
        }
        let newton = h - residual / derivative;
        h = if newton > lower && newton < upper {
            newton
        } else {
            0.5 * lower + 0.5 * upper
        };
    }
    Err(Error::Numerical("junction solve did not converge"))
}

pub(crate) fn solve_rcr(
    port: CharacteristicPort,
    capacitor_pressure: f64,
    proximal_resistance: f64,
    options: CouplingOptions,
) -> Result<[f64; 2]> {
    solve_resistive(
        port,
        capacitor_pressure,
        proximal_resistance,
        proximal_resistance,
        options,
    )
}

pub(crate) fn solve_resistive(
    port: CharacteristicPort,
    reservoir_pressure: f64,
    outward_resistance: f64,
    inward_resistance: f64,
    options: CouplingOptions,
) -> Result<[f64; 2]> {
    if !reservoir_pressure.is_finite() {
        return Err(Error::InvalidInput(
            "resistive reservoir pressure must be finite",
        ));
    }
    let characteristic = Characteristic::new(port)?;
    let (mut lower, mut upper) = characteristic.speed_bounds();
    let evaluate = |c| -> Result<([f64; 2], f64, f64)> {
        let state = characteristic.state(c)?;
        let outflow = port.end.sign() * state[1];
        let resistance = if outflow >= 0.0 {
            outward_resistance
        } else {
            inward_resistance
        };
        let sign = port.tube.characteristic_sign();
        let residual = sign
            * (head(port.tube, state, JunctionModel::StaticPressure)?
                - resistance * outflow
                - reservoir_pressure);
        let flow_derivative = match port.tube.wall_law() {
            crate::WallLaw::SquareRoot => 4.0 * state[0] * (characteristic.invariant / c - 5.0),
            crate::WallLaw::Olufsen => 4.0 * state[0] * (characteristic.invariant / c - 3.0),
        };
        let derivative =
            sign * (4.0 * sign * port.tube.density.value * c - resistance * flow_derivative);
        if !residual.is_finite() || !derivative.is_finite() || derivative <= 0.0 {
            return Err(Error::Numerical("invalid RCR port derivative"));
        }
        Ok((state, residual, derivative))
    };
    if evaluate(lower)?.1 > 0.0 || evaluate(upper)?.1 < 0.0 {
        return Err(Error::Numerical("RCR solution leaves subcritical interval"));
    }
    let mut c = characteristic.speed.clamp(lower, upper);
    for iteration in 0..=options.maximum_iterations {
        let (state, residual, derivative) = evaluate(c)?;
        if residual.abs() <= options.pressure_tolerance_pa {
            return Ok(state);
        }
        if iteration == options.maximum_iterations {
            break;
        }
        if residual < 0.0 {
            lower = c;
        } else {
            upper = c;
        }
        let newton = c - residual / derivative;
        c = if newton > lower && newton < upper {
            newton
        } else {
            0.5 * lower + 0.5 * upper
        };
    }
    Err(Error::Numerical("RCR port solve did not converge"))
}

#[cfg(test)]
mod final_iteration_tests {
    use super::*;
    use hemo_core::uom::si::{
        area::square_meter, dynamic_viscosity::pascal_second, length::meter,
        mass_density::kilogram_per_cubic_meter,
    };
    use hemo_core::{Area, DynamicViscosity, Length, MassDensity};

    fn port(end: VesselEnd, flow: f64) -> CharacteristicPort {
        let tube = Tube::new(
            Length::new::<meter>(1.),
            Area::new::<square_meter>(1e-4),
            Pressure::new::<pascal>(10_000.),
            Pressure::new::<pascal>(50_000.),
            MassDensity::new::<kilogram_per_cubic_meter>(1000.),
            DynamicViscosity::new::<pascal_second>(0.004),
        )
        .unwrap();
        CharacteristicPort {
            tube,
            interior: CellState {
                area: tube.reference_area(),
                flow: VolumeRate::new::<cubic_meter_per_second>(flow),
            },
            end,
        }
    }

    #[test]
    fn junction_accepts_state_reached_by_final_allowed_update() {
        let ports = [
            port(VesselEnd::End, 2e-6),
            port(VesselEnd::Start, 1e-6),
            port(VesselEnd::End, -1e-6),
        ];
        let reference =
            solve_junction(&ports, JunctionModel::StaticPressure, Default::default()).unwrap();
        let options = CouplingOptions {
            maximum_iterations: 5,
            ..Default::default()
        };
        assert!(
            solve_junction(
                &ports,
                JunctionModel::StaticPressure,
                CouplingOptions {
                    maximum_iterations: 4,
                    ..options
                }
            )
            .is_err()
        );
        let actual = solve_junction(&ports, JunctionModel::StaticPressure, options).unwrap();
        assert!(
            (actual.common_head.value - reference.common_head.value).abs()
                <= options.pressure_tolerance_pa
        );
        assert!(
            actual.flow_residual_before_roundoff_correction.value.abs()
                <= options.flow_tolerance_m3_s
        );
        assert!(
            actual.maximum_head_mismatch.value
                <= options.pressure_tolerance_pa * 4.
                    + 32. * f64::EPSILON * actual.common_head.value.abs()
        );
        let net: f64 = actual
            .states
            .iter()
            .zip(ports)
            .map(|(s, p)| p.end.sign() * s.flow.value)
            .sum();
        assert_eq!(net, 0.);
    }

    #[test]
    fn resistive_port_accepts_state_reached_by_final_allowed_update() {
        let p = port(VesselEnd::End, 2e-6);
        let reference = solve_resistive(p, 9_999., 1e8, 1e8, Default::default()).unwrap();
        let options = CouplingOptions {
            maximum_iterations: 3,
            ..Default::default()
        };
        assert!(
            solve_resistive(
                p,
                9_999.,
                1e8,
                1e8,
                CouplingOptions {
                    maximum_iterations: 2,
                    ..options
                }
            )
            .is_err()
        );
        let actual = solve_resistive(p, 9_999., 1e8, 1e8, options).unwrap();
        let pressure = p
            .tube
            .pressure(Area::new::<square_meter>(actual[0]))
            .unwrap()
            .value;
        assert!((pressure - 1e8 * actual[1] - 9_999.).abs() <= options.pressure_tolerance_pa);
        assert!((actual[0] - reference[0]).abs() <= 1e-15);
        assert!((actual[1] - reference[1]).abs() <= 1e-15);
    }

    #[test]
    fn resistive_final_check_preserves_orientation_and_directional_law() {
        for end in [VesselEnd::Start, VesselEnd::End] {
            for reservoir in [9_900., 10_100.] {
                let p = port(end, 0.);
                let reference =
                    solve_resistive(p, reservoir, 1e8, 3e8, Default::default()).unwrap();
                let (limit, actual) = (1..=12)
                    .find_map(|limit| {
                        let options = CouplingOptions {
                            maximum_iterations: limit,
                            ..Default::default()
                        };
                        solve_resistive(p, reservoir, 1e8, 3e8, options)
                            .ok()
                            .map(|state| (limit, state))
                    })
                    .expect("bounded solve must converge");
                assert!(limit > 1);
                assert!(
                    solve_resistive(
                        p,
                        reservoir,
                        1e8,
                        3e8,
                        CouplingOptions {
                            maximum_iterations: limit - 1,
                            ..Default::default()
                        }
                    )
                    .is_err()
                );
                let outward = end.sign() * actual[1];
                assert_eq!(outward.is_sign_positive(), reservoir < 10_000.);
                let resistance = if outward >= 0. { 1e8 } else { 3e8 };
                let pressure = p
                    .tube
                    .pressure(Area::new::<square_meter>(actual[0]))
                    .unwrap()
                    .value;
                assert!(
                    (pressure - resistance * outward - reservoir).abs()
                        <= CouplingOptions::default().pressure_tolerance_pa
                );
                assert!((actual[0] - reference[0]).abs() <= 1e-15);
                assert!((actual[1] - reference[1]).abs() <= 1e-15);
            }
        }
    }
}

#[cfg(test)]
mod olufsen_characteristic_tests {
    use super::*;
    use hemo_core::uom::si::{
        area::square_meter, dynamic_viscosity::pascal_second, length::meter,
        mass_density::kilogram_per_cubic_meter,
    };
    use hemo_core::{Area, DynamicViscosity, Length, MassDensity};
    #[test]
    fn olufsen_static_and_total_head_inversion_and_derivatives_cover_both_ends() {
        let t = Tube::new(
            Length::new::<meter>(0.1),
            Area::new::<square_meter>(1e-4),
            Pressure::new::<pascal>(10000.),
            Pressure::new::<pascal>(100000.),
            MassDensity::new::<kilogram_per_cubic_meter>(1060.),
            DynamicViscosity::new::<pascal_second>(0.004),
        )
        .unwrap()
        .with_wall_law(crate::WallLaw::Olufsen);
        for end in [VesselEnd::Start, VesselEnd::End] {
            for q in [-2e-6, 2e-6] {
                let port = CharacteristicPort {
                    tube: t,
                    interior: CellState {
                        area: Area::new::<square_meter>(1e-4),
                        flow: VolumeRate::new::<cubic_meter_per_second>(q),
                    },
                    end,
                };
                let c = Characteristic::new(port).unwrap();
                for fraction in [0.21, 0.25, 0.30, 0.32] {
                    let speed = c.invariant * fraction;
                    let expected = c.state(speed).unwrap();
                    for model in [JunctionModel::StaticPressure, JunctionModel::TotalPressure] {
                        let head = c.head(speed, model).unwrap();
                        let (actual, derivative) = c.at_head(head, model).unwrap();
                        assert!((actual[0] / expected[0] - 1.).abs() < 1e-10);
                        assert!((actual[1] - expected[1]).abs() < 1e-12);
                        let plus = c.at_head(head + 0.01, model).unwrap().0;
                        let minus = c.at_head(head - 0.01, model).unwrap().0;
                        let fd = port.end.sign() * (plus[1] - minus[1]) / 0.02;
                        assert!(
                            derivative < 0. && (fd - derivative).abs() < 1e-6 * derivative.abs(),
                            "{fd} {derivative}"
                        );
                    }
                }
            }
        }
    }
}
