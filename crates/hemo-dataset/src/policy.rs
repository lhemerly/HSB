use serde::Serialize;

pub const POLICY_VERSION: &str = "individual-cases-v1";
pub const SCHEMA_VERSION: u32 = 2;

pub const DISCLOSURE: &str = "This service retains de-identified individual cases for an open scientific dataset. Published cases contain generalized hemodynamic inputs, vessel measurements, virtual interventions and simulation summaries. Names, patient identifiers, dates, source filenames, free text, raw images, original surface meshes and original spatial coordinates are excluded. Clinical values and anatomical measurements are rounded and bounded. Dataset case IDs are random and independent of session IDs. De-identification reduces identification risk but does not guarantee that an individual can never be recognized from unusual measurements or outside information. De-identified checkpoints are saved during active sessions. After an unexpected service stop, the last durable snapshot may be published; interrupted work is not resumed. Ending or deleting a session does not delete its published scientific case. Public copies may remain available indefinitely.";

#[derive(Debug, Clone, Serialize, schemars::JsonSchema)]
pub struct DataPolicy {
    pub version: &'static str,
    pub schema_version: u32,
    pub disclosure: &'static str,
    pub publication_unit: &'static str,
    pub retention: &'static str,
    pub raw_input_retained: bool,
    pub raw_input_handling: &'static str,
    pub acknowledgment_required: bool,
}

pub fn current_policy() -> DataPolicy {
    DataPolicy {
        version: POLICY_VERSION,
        schema_version: SCHEMA_VERSION,
        disclosure: DISCLOSURE,
        publication_unit: "individual_deidentified_case",
        retention: "indefinite_public_scientific_dataset",
        raw_input_retained: false,
        raw_input_handling: "Raw uploads are not persisted by the application. Active checkpoints contain only generalized scientific fields. Live anatomy remains in process memory until final de-identified staging succeeds; worker and response copies can outlive session closure. Complete memory erasure and OS page locking are not guaranteed.",
        acknowledgment_required: true,
    }
}

pub fn check_acknowledgment(version: &str) -> hemo_core::Result<()> {
    if version != POLICY_VERSION {
        return Err(hemo_core::Error::InvalidInput(
            "current dataset retention policy must be acknowledged",
        ));
    }
    Ok(())
}

/// Additional opt-in for a managed comparison that retains a private link
/// between two generalized cases. This does not alter existing session policy.
pub const COMPARISON_POLICY_VERSION: &str = "comparison-pairs-v1";
pub const COMPARISON_DISCLOSURE: &str = "A comparison retains two de-identified individual cases in the public scientific dataset and stores a private durable relationship between them. Public cases can appear separately, including after an interrupted operation; deleting a session does not retract them. Linking generalized cases can increase re-identification risk. Raw images and original anatomy are not stored in the pair journal.";
pub fn check_comparison_acknowledgment(version: &str) -> hemo_core::Result<()> {
    if version != COMPARISON_POLICY_VERSION {
        return Err(hemo_core::Error::InvalidInput(
            "comparison retention policy must be acknowledged",
        ));
    }
    Ok(())
}

/// Separate opt-in for publishing all pairs in a sensitivity study.
pub const STUDY_POLICY_VERSION: &str = "comparison-studies-v1";
pub const STUDY_DISCLOSURE: &str = "A comparison study retains between two and sixteen de-identified individual cases in the public scientific dataset and stores private durable associations among their pairs. Cases can appear separately, including after interruption; deleting a session does not retract them. Linking generalized cases can increase re-identification risk. The study journal excludes raw images, original anatomy, scenario labels and configurations.";
pub fn check_study_acknowledgment(version: &str) -> hemo_core::Result<()> {
    if version != STUDY_POLICY_VERSION {
        return Err(hemo_core::Error::InvalidInput(
            "study retention policy must be acknowledged",
        ));
    }
    Ok(())
}
