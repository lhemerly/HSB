//! Versioned exchange records. Deserialization alone never admits a model or graph.
use hemo_core::{Error, Result};
use serde::{Deserialize, Serialize};

pub const SCHEMA: &str = "segnn-hemodynamics-fimh2023-per-case-v1";
pub const CHECKPOINT_SHA256: &str =
    "b9540e1bec63c2c58944220b6a1e291e68e44927f6e3d2597aea24fbfbf4bf2a";
pub const UPSTREAM_COMMIT: &str = "9fe4e852fb1ae174b4a9861a42a6291ec569710f";

#[derive(Debug, Clone, Copy, PartialEq, Eq, Deserialize, Serialize)]
#[serde(rename_all = "snake_case")]
pub enum SourceUnits {
    UnspecifiedSourceUnits,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Gate {
    pub scalar_factor: f32,
    pub gate_factor: f32,
}

/// Four row-major [input, output] bilinear coefficient matrices, one per l<=1
/// spherical harmonic attribute. Bias precedes the optional 12-scalar/4-vector gate.
#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct TensorProduct {
    pub input: usize,
    pub output: usize,
    pub matrices: [Vec<f32>; 4],
    pub bias: Vec<f32>,
    pub gate: Option<Gate>,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Normalization {
    pub weight: Vec<f32>,
    pub bias: Vec<f32>,
    pub epsilon: f32,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct MessageLayer {
    pub message_layer_1: TensorProduct,
    pub message_layer_2: TensorProduct,
    pub update_layer_1: TensorProduct,
    pub update_layer_2: TensorProduct,
    pub dim_adapt_layer: TensorProduct,
    pub feature_norm: Option<Normalization>,
    pub message_norm: Option<Normalization>,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ModelRecord {
    pub schema: String,
    /// Provenance assertion, not an authenticity check. Verify the source artifact
    /// and exported record hash before admission; the reference exporter does both.
    pub checkpoint_sha256: String,
    pub upstream_commit: String,
    pub units: SourceUnits,
    pub embedding: TensorProduct,
    pub layers: [MessageLayer; 8],
    pub ambient: [TensorProduct; 2],
}

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ScaleRecord {
    pub positions: Vec<[f32; 3]>,
    /// Directed edges [sender, receiver]. Order is preserved during reduction.
    pub edges: Vec<[u32; 2]>,
    /// Previous-scale vertex -> current-scale cluster. Absent only at scale zero.
    pub cluster: Option<Vec<u32>>,
}

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct GraphRecord {
    pub schema: String,
    pub units: SourceUnits,
    /// Displacements to nearest inlet, wall, outlet vertices, in that order.
    /// Native tetrahedral preprocessing is available through `preprocess`.
    pub features: Vec<[f32; 9]>,
    pub scales: [ScaleRecord; 3],
}

impl ModelRecord {
    pub(crate) fn validate(&self) -> Result<()> {
        if self.schema != SCHEMA
            || self.checkpoint_sha256 != CHECKPOINT_SHA256
            || self.upstream_commit != UPSTREAM_COMMIT
        {
            return Err(Error::Unsupported("SEGNN artifact identity or schema"));
        }
        self.embedding.validate(9, 24, false)?;
        for (i, layer) in self.layers.iter().enumerate() {
            let input = if i == 5 || i == 6 { 48 } else { 24 };
            layer.message_layer_1.validate(2 * input + 1, 28, true)?;
            layer.message_layer_2.validate(24, 28, true)?;
            layer.update_layer_1.validate(input + 24, 28, true)?;
            layer.update_layer_2.validate(24, 24, false)?;
            layer.dim_adapt_layer.validate(input, 24, false)?;
            for norm in [&layer.message_norm, &layer.feature_norm] {
                if norm.is_some() != (i < 7) {
                    return Err(Error::InvalidInput("SEGNN normalization placement"));
                }
                if let Some(norm) = norm {
                    for array in [&norm.weight, &norm.bias] {
                        finite_size(array, 24)?;
                    }
                    if norm.epsilon != 1e-5
                        || norm.bias[12..].iter().any(|b| *b != 0.0)
                        || norm.weight[12..]
                            .as_chunks::<3>()
                            .0
                            .iter()
                            .any(|v| v[0] != v[1] || v[1] != v[2])
                    {
                        return Err(Error::InvalidInput("SEGNN per-case normalization contract"));
                    }
                }
            }
        }
        self.ambient[0].validate(24, 28, true)?;
        self.ambient[1].validate(24, 3, false)
    }
}

impl TensorProduct {
    fn validate(&self, input: usize, output: usize, gated: bool) -> Result<()> {
        if self.input != input || self.output != output || self.gate.is_some() != gated {
            return Err(Error::InvalidInput("SEGNN tensor product shape"));
        }
        for matrix in &self.matrices {
            finite_size(matrix, input * output)?;
        }
        finite_size(&self.bias, output)?;
        if let Some(gate) = &self.gate
            && (!gate.scalar_factor.is_finite()
                || !gate.gate_factor.is_finite()
                || gate.scalar_factor <= 0.0
                || gate.gate_factor <= 0.0)
        {
            return Err(Error::InvalidInput("SEGNN gate normalization"));
        }
        Ok(())
    }
}

fn finite_size(values: &[f32], length: usize) -> Result<()> {
    if values.len() != length || values.iter().any(|v| !v.is_finite()) {
        return Err(Error::InvalidInput(
            "SEGNN tensor size or nonfinite coefficient",
        ));
    }
    Ok(())
}
