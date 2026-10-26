//! Native inference for explicitly identified, externally supplied 3D surrogate models.
//!
//! The first adapter reproduces the released FIMH 2023 SEGNN velocity model. Its
//! source units are unresolved: these experimental tensors MUST NOT be interpreted
//! as SI fields or used as a boundary-conditioned clinical solver. The module has
//! no dependency on transport, storage, twin state, or Python.
pub mod contract;
mod graph;
mod inference;
pub mod meshgraphnet;
pub mod preprocess;

pub use burn_ndarray::NdArray;
#[cfg(feature = "gpu")]
pub use burn_wgpu::{self as wgpu, Wgpu};
pub use graph::{PreparationLimits, PreparedGraph};
pub use inference::{InferenceOptions, Segnn, TraceSink, VelocityPrediction};

pub type CpuBackend = NdArray<f32, i32>;
