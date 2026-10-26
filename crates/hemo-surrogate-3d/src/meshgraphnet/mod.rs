//! Encode-process-decode multigraph inference with explicit normalized tensors.
//! This is an operator, not a trained cardiovascular model or time integrator.
//! The edge/node update ordering follows DeepMind's MeshGraphNets core; see
//! LICENSE-meshgraphnets.txt and docs/meshgraphnet.md for provenance and scope.
pub mod contract;
mod graph;
mod inference;
mod reduction;

pub use graph::{GraphLimits, PreparedGraph, ReductionStatistics};
pub use inference::{InferenceLimits, MeshGraphNet, Prediction, Stage, TraceSink};
