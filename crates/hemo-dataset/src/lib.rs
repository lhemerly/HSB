//! De-identified individual scientific cases, isolated from raw ingestion and
//! session state. Only the fixed public schema can cross the persistence port.
pub mod checkpoint;
pub mod comparison;
pub mod policy;
pub mod record;
pub mod store;
pub mod study;

pub use checkpoint::{
    Checkpoint, CheckpointLease, CheckpointOwnership, CheckpointReceipt, CheckpointStore,
    FileCheckpoints, checkpoint_verified,
};
pub use record::{CaseDeidentifier, DeidentifiedCase, ScientificCase, StructuredDeidentifier};
pub use store::{
    DatasetRepository, FileDataset, FileOutbox, PublicationOutbox, Receipt, StoreError,
    publish_verified, stage_verified, validate_public_json,
};

/// Machine-readable public schema. The API serves this exact schema alongside
/// the policy, so downstream users know the units and generalization levels.
pub fn json_schema() -> schemars::Schema {
    schemars::schema_for!(DeidentifiedCase)
}
