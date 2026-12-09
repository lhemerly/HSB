//! Admission of a reviewed Blender revision and its actual TetGen volume.
use crate::{
    heart_store::{HeartStore, read_bounded_regular_file},
    service::{Result, ToolError},
};
use hemo_geom::heart::{ValidationStatus, check_meshing_readiness};
use hemo_io::{Limits, heart_gltf::import_tagged_glb};
use schemars::JsonSchema;
use serde::{Deserialize, Serialize};
use serde_json::Value;
use sha2::{Digest, Sha256};
use std::path::{Path, PathBuf};

#[derive(Deserialize, JsonSchema)]
#[serde(deny_unknown_fields)]
pub struct Input {
    pub volume_id: String,
    /// Directory produced by the Blender reimport command.
    pub correction_dir: PathBuf,
    pub handoff: PathBuf,
    pub review: PathBuf,
    pub source: PathBuf,
    pub source_provenance: PathBuf,
    pub edited_blend: PathBuf,
}

#[derive(Serialize, JsonSchema)]
pub struct Readiness {
    pub status: &'static str,
    pub model_id: String,
    pub volume_id: String,
    pub correction_sha256: String,
    pub meshing_receipt_sha256: String,
    pub research_only: bool,
    pub clinical_validation: bool,
}

fn invalid() -> ToolError {
    ToolError {
        code: "correction_provenance_mismatch",
        message: "Corrected model, review, source or mesh receipts do not match",
    }
}

/// Accept the same receipt envelopes as the Blender handoff.
fn source_binding(mut receipt: &Value) -> Option<&str> {
    for key in ["result", "structuredContent", "data", "details"] {
        if let Some(nested) = receipt.get(key) {
            receipt = nested;
        }
    }
    let hash = receipt
        .get("preview_sha256")
        .or_else(|| receipt.get("original_glb_sha256"))?
        .as_str()?;
    Some(hash.strip_prefix("sha256:").unwrap_or(hash))
}

fn digest(bytes: &[u8]) -> String {
    format!("{:x}", Sha256::digest(bytes))
}

fn receipt(path: &Path) -> Result<(String, Value)> {
    let bytes = read_bounded_regular_file(path, 4_000_000)?;
    let json = serde_json::from_slice(&bytes).map_err(|_| invalid())?;
    Ok((digest(&bytes), json))
}

pub(crate) fn check(store: &HeartStore, input: Input) -> Result<Readiness> {
    let (correction_sha256, correction) = receipt(&input.correction_dir.join("correction.json"))?;
    let (review_hash, review) = receipt(&input.review)?;
    let (handoff_hash, handoff) = receipt(&input.handoff)?;
    let (validation_hash, validation) = receipt(&input.correction_dir.join("validation.json"))?;
    let (provenance_hash, provenance) = receipt(&input.source_provenance)?;
    let limit = Limits::default().input_bytes;
    let source_hash = digest(&read_bounded_regular_file(&input.source, limit)?);
    let blend_hash = digest(&read_bounded_regular_file(&input.edited_blend, limit)?);
    let bytes = read_bounded_regular_file(&input.correction_dir.join("corrected.glb"), limit)?;
    if correction["schema"] != "heart-blender-correction-v1"
        || correction["status"] != "geometry_validated"
        || review["schema"] != "heart-blender-review-v1"
        || handoff["schema"] != "heart-blender-handoff-v1"
        || source_binding(&provenance) != Some(&source_hash)
        || correction["corrected_sha256"] != digest(&bytes)
        || correction["review_sha256"] != review_hash
        || correction["handoff_sha256"] != handoff_hash
        || correction["validation_sha256"] != validation_hash
        || [&correction, &review, &handoff].iter().any(|v| {
            v["source_sha256"] != source_hash || v["source_provenance_sha256"] != provenance_hash
        })
        || [&correction, &review]
            .iter()
            .any(|v| v["edited_blend_sha256"] != blend_hash)
        || ["reviewer", "semantic_basis", "correction"]
            .iter()
            .any(|k| {
                review[*k]
                    .as_str()
                    .is_none_or(|text| text.trim().is_empty())
            })
        || correction["boundary_face_counts"] != review["boundary_face_counts"]
    {
        return Err(invalid());
    }
    let geometry = import_tagged_glb(&bytes, &Limits::default())?;
    let model_id = geometry.canonical_model_hash();
    let stored = store.load_model_manifest(&model_id)?;
    if correction["model_id"] != model_id
        || validation["model_id"] != model_id
        || stored.status != ValidationStatus::Valid
        || !stored.persisted
        || !check_meshing_readiness(&geometry).ready
    {
        return Err(invalid());
    }
    let regions = validation["tags"]["regions"]
        .as_array()
        .ok_or_else(invalid)?;
    if review["boundary_face_counts"]
        .as_object()
        .is_none_or(|counts| counts.len() != regions.len())
    {
        return Err(invalid());
    }
    for region in regions {
        let tag = region["tag"].as_str().ok_or_else(invalid)?;
        if !region["triangles"].is_u64()
            || review["boundary_face_counts"][tag] != region["triangles"]
        {
            return Err(invalid());
        }
    }
    if serde_json::from_value::<hemo_geom::heart::HeartValidationReport>(validation)
        .map_err(|_| invalid())?
        != stored
    {
        return Err(invalid());
    }
    let meshing = store.verified_meshing_receipt(&input.volume_id)?;
    let mesh: Value = serde_json::from_slice(&meshing).map_err(|_| invalid())?;
    if mesh["schema"] != "heart-tetgen-volume-meshing-v1"
        || mesh["exit_code"] != 0
        || mesh["surface_model_id"] != model_id
        || mesh["result"]["cell_count"].as_u64().unwrap_or(0) == 0
        || mesh["result"]["anatomy_mesh_link"]["relative_volume_difference"]
            .as_f64()
            .is_none_or(|delta| !(0.0..=1e-8).contains(&delta))
    {
        return Err(invalid());
    }
    Ok(Readiness {
        status: "simulation_ready",
        model_id,
        volume_id: input.volume_id,
        correction_sha256,
        meshing_receipt_sha256: digest(&meshing),
        research_only: true,
        clinical_validation: false,
    })
}
