//! Non-destructive geometric interventions. All geometry uses metres.
//! No HTTP, session, file-format or dataset-storage dependency.
pub mod correspondence;
pub mod deform;
pub mod field;
#[cfg(feature = "gpu")]
pub mod gpu;
pub mod graft;
pub mod graft_topology;
mod graph_topology;
pub mod lumen_binding;
pub mod resection;
pub mod resection_topology;
pub mod revision;
mod topology;

pub use deform::{CpuDeformer, Deformation, DeformationOptions, MeshDeformer, VertexWeights};
pub use field::{Capsule, ExpansionField, FieldSample};
