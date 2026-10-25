//! Lumped cardiovascular circuits and adaptive RK4 integration.
//! All models are independent of API, anatomy and persistence.
pub mod circuit;
pub mod integrate;
pub mod rcr;

pub use integrate::{IntegratorOptions, OdeSystem, Trajectory, solve};
