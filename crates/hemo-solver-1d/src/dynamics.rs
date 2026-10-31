//! Synchronous external boundary ODE interface. No dependency on a particular
//! lumped model, cardiac anatomy, transport, or storage implementation.
use crate::{
    Boundary, CellState, Tube,
    coupling::{CharacteristicPort, VesselEnd},
    validate_state,
};
use hemo_core::{Error, Pressure, Result, VolumeRate};

#[derive(Debug, Clone, Copy)]
pub struct BoundaryExchange {
    pub node: usize,
    /// Static pressure at the same physical face as the shared mass flux.
    pub pressure: Pressure,
    /// Positive flow leaves the 1D domain and enters the external system.
    pub outward_flow: VolumeRate,
}

/// Read-only external endpoint data for one synchronized network stage.
/// A blocked distal endpoint is included, but must receive a Closed response.
#[derive(Debug, Clone, Copy)]
pub struct ExternalPort {
    pub node: usize,
    pub blocked: bool,
    pub(crate) tube: Tube,
    pub(crate) end: VesselEnd,
    pub(crate) interior: CellState,
    pub(crate) adjacent: CellState,
    pub(crate) extrapolate: bool,
}
impl ExternalPort {
    /// The outgoing characteristic uses the network's configured face
    /// extrapolation. Legacy prescribed boundaries do not need this query.
    pub fn characteristic(self) -> Result<CharacteristicPort> {
        if self.blocked {
            return Err(Error::InvalidInput("blocked external characteristic"));
        }
        let mut interior = self.interior.raw();
        if self.extrapolate {
            let n = self.end.sign();
            let wall_sign = self.tube.characteristic_sign();
            let invariant =
                |v: [f64; 2]| v[1] / v[0] + n * wall_sign * 4.0 * self.tube.wave_speed(v[0]);
            let w = 1.5 * invariant(interior) - 0.5 * invariant(self.adjacent.raw());
            interior[1] =
                interior[0] * (w - n * wall_sign * 4.0 * self.tube.wave_speed(interior[0]));
        }
        validate_state(&[interior])?;
        Ok(CharacteristicPort {
            tube: self.tube,
            interior: CellState::from_raw(interior),
            end: self.end,
        })
    }
}

#[derive(Debug, Clone, Copy)]
pub enum ExternalBoundary {
    /// Existing prescribed/closed/resistive boundary semantics, unchanged.
    Prescribed(Boundary),
    /// A jointly solved physical face, checked against its outgoing invariant.
    Matched(CellState),
}

#[derive(Debug, Clone, Copy)]
pub struct ExternalBoundaryResponse {
    pub node: usize,
    pub boundary: ExternalBoundary,
}

/// State must be independently owned by each clone. Queries/RHS must be pure:
/// rejected trial stages are evaluated again. The network advances this state
/// with Heun's method using its exact two boundary mass-flux stages. Both
/// systems commit only after the complete requested interval succeeds.
pub trait BoundaryDynamics: Clone {
    fn state(&self) -> &[f64];
    /// Validate dimension, finiteness, and model-specific admissibility before
    /// changing state. State dimension must remain constant (at most 4096).
    fn set_state(&mut self, state: &[f64]) -> Result<()>;
    fn boundary(&self, node: usize, time_seconds: f64) -> Result<Boundary>;
    /// Resolve all External nodes together, in the supplied node order, once
    /// for each trial stage. Implementations must be pure and bounded; every
    /// requested node needs exactly one same-order response. This default keeps
    /// independent boundary callbacks, including their blocked-port behavior.
    fn resolve_boundaries(
        &self,
        time_seconds: f64,
        ports: &[ExternalPort],
        control: &dyn Fn() -> Result<()>,
    ) -> Result<Vec<ExternalBoundaryResponse>> {
        ports
            .iter()
            .map(|port| {
                control()?;
                Ok(ExternalBoundaryResponse {
                    node: port.node,
                    boundary: ExternalBoundary::Prescribed(if port.blocked {
                        Boundary::Closed
                    } else {
                        self.boundary(port.node, time_seconds)?
                    }),
                })
            })
            .collect()
    }
    /// Write every derivative entry. One exchange per External node is supplied,
    /// including zero for an occluded port.
    fn rhs(
        &self,
        time_seconds: f64,
        exchanges: &[BoundaryExchange],
        derivative: &mut [f64],
    ) -> Result<()>;
    /// A finite positive stability/resolution bound, evaluated at both stages.
    fn maximum_step_seconds(&self, time_seconds: f64) -> Result<f64>;
}

#[derive(Clone, Copy)]
pub(crate) struct Prescribed<'a>(pub &'a dyn Fn(usize, f64) -> Result<Boundary>);
impl BoundaryDynamics for Prescribed<'_> {
    fn state(&self) -> &[f64] {
        &[]
    }
    fn set_state(&mut self, state: &[f64]) -> Result<()> {
        if state.is_empty() {
            Ok(())
        } else {
            Err(Error::InvalidInput("prescribed boundary has no ODE state"))
        }
    }
    fn boundary(&self, node: usize, time: f64) -> Result<Boundary> {
        self.0(node, time)
    }
    fn rhs(&self, _: f64, _: &[BoundaryExchange], derivative: &mut [f64]) -> Result<()> {
        self.set_empty_derivative(derivative)
    }
    fn maximum_step_seconds(&self, _: f64) -> Result<f64> {
        Ok(f64::MAX)
    }
}
impl Prescribed<'_> {
    fn set_empty_derivative(&self, derivative: &mut [f64]) -> Result<()> {
        if derivative.is_empty() {
            Ok(())
        } else {
            Err(Error::InvalidInput(
                "prescribed boundary derivative dimension",
            ))
        }
    }
}
