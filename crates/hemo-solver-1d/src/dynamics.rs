//! Synchronous external boundary ODE interface. No dependency on a particular
//! lumped model, cardiac anatomy, transport, or storage implementation.
use crate::Boundary;
use hemo_core::{Error, Result, VolumeRate};

#[derive(Debug, Clone, Copy)]
pub struct BoundaryExchange {
    pub node: usize,
    /// Positive flow leaves the 1D domain and enters the external system.
    pub outward_flow: VolumeRate,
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
