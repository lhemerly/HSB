//! Anatomy-to-network assembly and revision-bound in-memory twin state.
//! No HTTP, filesystem, runtime scheduler or model-weight loading lives here.
pub mod assembly;
pub mod comparison;
pub mod reference_area_manifest;
pub mod twin;
pub mod uncertainty;

pub use twin::{DigitalTwin, SimulationJob, SimulationRequest, TwinError, TwinLimits};
