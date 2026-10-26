//! Versioned normalized tensor records. Admission is separate from parsing.
use hemo_core::{Error, Result};
use serde::{Deserialize, Serialize};

pub const SCHEMA: &str = "meshgraphnets-encode-process-decode-normalized-v1";

#[derive(Debug, Clone, Deserialize, Serialize, PartialEq)]
#[serde(deny_unknown_fields)]
pub struct Matrix {
    pub rows: usize,
    pub columns: usize,
    pub values: Vec<f32>,
}
impl Matrix {
    pub(crate) fn validate(&self, maximum_elements: usize) -> Result<()> {
        let count = self
            .rows
            .checked_mul(self.columns)
            .ok_or(Error::ResourceLimit("MGN matrix size"))?;
        if count > maximum_elements {
            return Err(Error::ResourceLimit("MGN matrix size"));
        }
        if self.rows == 0
            || self.columns == 0
            || self.values.len() != count
            || self.values.iter().any(|v| !v.is_finite())
        {
            return Err(Error::InvalidInput("MGN matrix shape or finite values"));
        }
        Ok(())
    }
}

#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Linear {
    /// Row-major [input, output], unlike PyTorch's [output, input] weight.
    pub weight: Matrix,
    pub bias: Vec<f32>,
}
#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct LayerNorm {
    pub weight: Vec<f32>,
    pub bias: Vec<f32>,
    pub epsilon: f32,
}
#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Mlp {
    /// ReLU after every linear layer except the last; then optional row LayerNorm.
    pub layers: Vec<Linear>,
    pub normalization: Option<LayerNorm>,
}
#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct Processor {
    /// One edge update for each edge set, in the model's declared order.
    pub edges: Vec<Mlp>,
    pub nodes: Mlp,
}
#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct ModelRecord {
    pub schema: String,
    pub latent_width: usize,
    pub edge_names: Vec<String>,
    pub node_encoder: Mlp,
    pub edge_encoders: Vec<Mlp>,
    pub processors: Vec<Processor>,
    pub decoder: Mlp,
}
#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct EdgeSet {
    pub name: String,
    /// Directed [sender, receiver] edges. Order, duplicates and self edges persist.
    pub edges: Vec<[u32; 2]>,
    pub features: Matrix,
}
#[derive(Debug, Clone, Deserialize, Serialize)]
#[serde(deny_unknown_fields)]
pub struct GraphRecord {
    pub schema: String,
    pub nodes: Matrix,
    pub edge_sets: Vec<EdgeSet>,
}

#[derive(Debug, Clone, Copy)]
pub struct ModelLimits {
    pub maximum_latent_width: usize,
    pub maximum_processors: usize,
    pub maximum_mlp_layers: usize,
    pub maximum_parameters: usize,
}
impl Default for ModelLimits {
    fn default() -> Self {
        Self {
            maximum_latent_width: 512,
            maximum_processors: 32,
            maximum_mlp_layers: 8,
            maximum_parameters: 16_777_216,
        }
    }
}

pub(crate) fn names(names: &[String]) -> Result<()> {
    if names.is_empty()
        || names.len() > 8
        || names.iter().enumerate().any(|(i, n)| {
            n.is_empty()
                || n.len() > 64
                || !n.bytes().all(|b| b.is_ascii_alphanumeric() || b == b'_')
                || names[..i].contains(n)
        })
    {
        return Err(Error::InvalidInput("MGN edge-set names"));
    }
    Ok(())
}
impl ModelRecord {
    pub(crate) fn validate(&self, limits: ModelLimits) -> Result<()> {
        if self.schema != SCHEMA {
            return Err(Error::Unsupported("MGN model schema"));
        }
        names(&self.edge_names)?;
        if limits.maximum_latent_width == 0
            || limits.maximum_latent_width > 4096
            || limits.maximum_processors == 0
            || limits.maximum_processors > 256
            || limits.maximum_mlp_layers == 0
            || limits.maximum_mlp_layers > 32
            || limits.maximum_parameters == 0
            || limits.maximum_parameters > 67_108_864
        {
            return Err(Error::InvalidInput("MGN model limits"));
        }
        let h = self.latent_width;
        if h > limits.maximum_latent_width || self.processors.len() > limits.maximum_processors {
            return Err(Error::ResourceLimit("MGN model dimensions"));
        }
        if h == 0 || self.processors.is_empty() || self.edge_encoders.len() != self.edge_names.len()
        {
            return Err(Error::InvalidInput("MGN model dimensions"));
        }
        let node_width = h
            .checked_mul(1 + self.edge_names.len())
            .ok_or(Error::ResourceLimit("MGN node width"))?;
        let edge_width = h
            .checked_mul(3)
            .ok_or(Error::ResourceLimit("MGN edge width"))?;
        let mut remaining = limits.maximum_parameters;
        self.node_encoder
            .validate(None, h, h, true, limits, &mut remaining)?;
        for e in &self.edge_encoders {
            e.validate(None, h, h, true, limits, &mut remaining)?;
        }
        for p in &self.processors {
            if p.edges.len() != self.edge_names.len() {
                return Err(Error::InvalidInput("MGN processor edge sets"));
            }
            for e in &p.edges {
                e.validate(Some(edge_width), h, h, true, limits, &mut remaining)?;
            }
            p.nodes
                .validate(Some(node_width), h, h, true, limits, &mut remaining)?;
        }
        let output = self
            .decoder
            .layers
            .last()
            .map(|l| l.weight.columns)
            .unwrap_or(0);
        self.decoder
            .validate(Some(h), output, h, false, limits, &mut remaining)
    }
}
impl Mlp {
    fn validate(
        &self,
        input: Option<usize>,
        output: usize,
        hidden: usize,
        normalized: bool,
        limits: ModelLimits,
        remaining: &mut usize,
    ) -> Result<()> {
        if self.layers.len() > limits.maximum_mlp_layers {
            return Err(Error::ResourceLimit("MGN MLP depth"));
        }
        if self.layers.is_empty() || self.normalization.is_some() != normalized || output == 0 {
            return Err(Error::InvalidInput("MGN MLP structure"));
        }
        let mut previous = input;
        for (i, l) in self.layers.iter().enumerate() {
            l.weight.validate(*remaining)?;
            let count = l
                .weight
                .values
                .len()
                .checked_add(l.bias.len())
                .ok_or(Error::ResourceLimit("MGN parameters"))?;
            *remaining = remaining
                .checked_sub(count)
                .ok_or(Error::ResourceLimit("MGN parameters"))?;
            let expected = if i + 1 == self.layers.len() {
                output
            } else {
                hidden
            };
            if previous.is_some_and(|n| l.weight.rows != n)
                || l.weight.columns != expected
                || l.bias.len() != expected
                || l.bias.iter().any(|x| !x.is_finite())
            {
                return Err(Error::InvalidInput("MGN linear layer"));
            }
            previous = Some(expected);
        }
        if let Some(n) = &self.normalization {
            let count = output
                .checked_mul(2)
                .ok_or(Error::ResourceLimit("MGN parameters"))?;
            *remaining = remaining
                .checked_sub(count)
                .ok_or(Error::ResourceLimit("MGN parameters"))?;
            if n.weight.len() != output
                || n.bias.len() != output
                || !n.epsilon.is_finite()
                || n.epsilon <= 0.
                || n.weight.iter().chain(&n.bias).any(|x| !x.is_finite())
            {
                return Err(Error::InvalidInput("MGN layer normalization"));
            }
        }
        Ok(())
    }
}
