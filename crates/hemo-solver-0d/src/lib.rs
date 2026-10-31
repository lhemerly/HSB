//! Lumped cardiovascular circuits and adaptive RK4 integration.
//! All models are independent of API, anatomy and persistence.
pub mod circuit;
pub mod comparison;
pub mod inertial_circuit;
pub mod integrate;
pub mod rcr;

pub use integrate::{IntegratorOptions, OdeSystem, Trajectory, solve};

/// Package version of this compiled solver; exact builds require a binary digest.
pub const SOLVER_VERSION: &str = env!("CARGO_PKG_VERSION");
