use super::{SeriesGrid, bounded_file};
use crate::{
    Limits,
    util::{malformed, number},
};
use flate2::bufread::GzDecoder;
use hemo_core::{Error, Result};
use serde::Deserialize;
use sha2::{Digest, Sha256};
use std::{
    collections::{BTreeMap, BTreeSet},
    io::Read,
    path::Path,
};

#[derive(Deserialize)]
#[serde(deny_unknown_fields)]
struct Manifest {
    schema: String,
    series_uid: String,
    source_sha256: Vec<String>,
    labelmap_sha256: String,
    labels: BTreeMap<u8, String>,
    review_status: String,
    provenance: String,
}

/// Manifest provenance and review status are caller attestations. Neither is
/// anatomical validation or admission to mechanics.
pub struct RegisteredLabels {
    pub voxels: Vec<u8>,
    pub labels: BTreeMap<u8, String>,
    pub review_status: String,
    pub labelmap_sha256: String,
    pub provenance: String,
}

fn vector(s: &str) -> Result<[f64; 3]> {
    let mut v = s
        .trim()
        .strip_prefix('(')
        .and_then(|v| v.strip_suffix(')'))
        .ok_or_else(malformed)?
        .split(',');
    let mut out = [0.; 3];
    for value in &mut out {
        *value = number(v.next().ok_or_else(malformed)?.trim())?;
    }
    if v.next().is_some() {
        return Err(malformed());
    }
    Ok(out)
}
fn directions(mut s: &str) -> Result<[[f64; 3]; 3]> {
    let mut out = [[0.; 3]; 3];
    for axis in &mut out {
        let end = s.find(')').ok_or_else(malformed)?;
        *axis = vector(&s[..=end])?;
        s = &s[end + 1..];
    }
    if !s.trim().is_empty() {
        return Err(malformed());
    }
    Ok(out)
}

fn decode(grid: &SeriesGrid, data: &[u8]) -> Result<Vec<u8>> {
    let prefix = &data[..data.len().min(64 * 1024)];
    let (end, delimiter) = prefix
        .windows(2)
        .position(|w| w == b"\n\n")
        .map(|i| (i, 2))
        .into_iter()
        .chain(
            prefix
                .windows(4)
                .position(|w| w == b"\r\n\r\n")
                .map(|i| (i, 4)),
        )
        .min()
        .ok_or(Error::InvalidInput("bounded attached NRRD header required"))?;
    let mut lines = std::str::from_utf8(&prefix[..end])
        .map_err(|_| malformed())?
        .lines();
    if !matches!(lines.next(), Some("NRRD0004" | "NRRD0005")) {
        return Err(Error::Unsupported("NRRD version"));
    }
    let mut fields = BTreeMap::new();
    for line in lines.filter(|s| !s.starts_with('#')) {
        let (key, value) = line.split_once(':').ok_or_else(malformed)?;
        let key = key.trim().to_ascii_lowercase();
        if !matches!(
            key.as_str(),
            "dimension"
                | "type"
                | "sizes"
                | "space"
                | "space directions"
                | "space origin"
                | "encoding"
                | "kinds"
                | "endian"
                | "space units"
                | "content"
        ) {
            return Err(Error::Unsupported(
                "unrecognized field in registered NRRD schema",
            ));
        }
        if fields.insert(key, value.trim()).is_some() {
            return Err(malformed());
        }
    }
    let get = |key: &str| {
        fields
            .get(key)
            .copied()
            .ok_or(Error::InvalidInput("required NRRD field missing"))
    };
    if get("dimension")? != "3"
        || !matches!(
            get("type")?,
            "unsigned char" | "uchar" | "uint8" | "uint8_t"
        )
    {
        return Err(Error::Unsupported("expected a 3D uint8 NRRD labelmap"));
    }
    if let Some(kinds) = fields.get("kinds")
        && !kinds.split_whitespace().eq(["domain", "domain", "domain"])
    {
        return Err(Error::Unsupported("non-spatial NRRD axis"));
    }
    let sizes = get("sizes")?
        .split_whitespace()
        .map(|s| s.parse::<usize>().map_err(|_| malformed()))
        .collect::<Result<Vec<_>>>()?;
    if sizes != grid.dimensions {
        return Err(Error::InvalidInput(
            "labelmap grid dimensions do not match selected DICOM",
        ));
    }
    let n = sizes
        .iter()
        .try_fold(1usize, |n, d| n.checked_mul(*d))
        .filter(|n| *n > 0 && *n <= Limits::default().voxels)
        .ok_or(Error::ResourceLimit("labelmap voxels"))?;
    let sign = match get("space")? {
        "left-posterior-superior" | "LPS" => [1., 1., 1.],
        "right-anterior-superior" | "RAS" => [-1., -1., 1.],
        _ => return Err(Error::Unsupported("NRRD patient coordinate convention")),
    };
    // This interchange schema declares millimetres as the default for
    // anatomical NRRDs without explicit units (including Slicer CTACardio).
    let scale = match fields.get("space units") {
        None => 0.001,
        Some(units) if units.split_whitespace().eq(["\"mm\""; 3]) => 0.001,
        Some(units) if units.split_whitespace().eq(["\"m\""; 3]) => 1.,
        _ => return Err(Error::Unsupported("NRRD spatial units")),
    };
    let origin = vector(get("space origin")?)?;
    let axes = directions(get("space directions")?)?;
    // Compare transformed corners, not just individual increments: a small
    // per-slice discrepancy can accumulate into material displacement.
    for mask in 0..8 {
        for j in 0..3 {
            let mut label = origin[j];
            let mut src = grid.origin_m[j];
            for k in 0..3 {
                if mask & (1 << k) != 0 {
                    let i = (sizes[k] - 1) as f64;
                    label += axes[k][j] * i;
                    src += grid.axes_m[k][j] * i;
                }
            }
            let delta = (label * scale * sign[j] - src).abs();
            if !delta.is_finite() || delta > 1e-6 {
                return Err(Error::InvalidInput(
                    "labelmap affine does not register to selected DICOM",
                ));
            }
        }
    }
    // A one-voxel axis still needs its recorded physical spacing and sign.
    for (axis, k) in axes.iter().zip(0..3) {
        for j in 0..3 {
            let delta = (axis[j] * scale * sign[j] - grid.axes_m[k][j]).abs();
            if !delta.is_finite() || delta > 1e-8 {
                return Err(Error::InvalidInput(
                    "labelmap voxel axes do not match selected DICOM",
                ));
            }
        }
    }
    let payload = &data[end + delimiter..];
    match get("encoding")? {
        "raw" if payload.len() == n => Ok(payload.to_vec()),
        "raw" => Err(Error::InvalidInput("NRRD payload length")),
        "gzip" | "gz" => {
            let mut decoder = GzDecoder::new(payload);
            let mut voxels = Vec::with_capacity(n);
            decoder
                .by_ref()
                .take(n as u64 + 1)
                .read_to_end(&mut voxels)
                .map_err(|_| malformed())?;
            if voxels.len() != n || !decoder.into_inner().is_empty() {
                return Err(Error::InvalidInput(
                    "NRRD gzip payload length or trailing data",
                ));
            }
            Ok(voxels)
        }
        _ => Err(Error::Unsupported("NRRD encoding")),
    }
}

pub fn read_labels(grid: &SeriesGrid, nrrd: &Path, manifest: &Path) -> Result<RegisteredLabels> {
    let raw = bounded_file(manifest, 2 * 1024 * 1024)?;
    let mut manifest: Manifest = serde_json::from_slice(&raw)
        .map_err(|_| Error::InvalidInput("malformed registered-labelmap manifest"))?;
    manifest.source_sha256.sort();
    if manifest.schema != "heart-registered-labelmap-v1"
        || manifest.series_uid != grid.series_uid
        || manifest.source_sha256 != grid.source_sha256
        || grid.source_sha256.is_empty()
    {
        return Err(Error::InvalidInput(
            "labelmap source hashes or series identity mismatch",
        ));
    }
    if !matches!(
        manifest.review_status.as_str(),
        "reviewed" | "predicted_unvalidated"
    ) || manifest.provenance.trim().is_empty()
        || manifest.provenance.len() > 4096
        || manifest.labels.is_empty()
        || manifest.labels.contains_key(&0)
        || manifest
            .labels
            .values()
            .any(|s| s.trim().is_empty() || s.len() > 128 || s.chars().any(char::is_control))
        || manifest.labels.values().collect::<BTreeSet<_>>().len() != manifest.labels.len()
    {
        return Err(Error::InvalidInput(
            "labelmap requires provenance, review status and unique named nonzero labels",
        ));
    }
    let data = bounded_file(nrrd, Limits::default().voxels + 1024 * 1024)?;
    if format!("{:x}", Sha256::digest(&data)) != manifest.labelmap_sha256 {
        return Err(Error::InvalidInput("labelmap SHA-256 mismatch"));
    }
    let voxels = decode(grid, &data)?;
    let mut seen = [false; 256];
    for &v in &voxels {
        seen[v as usize] = true;
    }
    if (1..=255).any(|id| seen[id as usize] != manifest.labels.contains_key(&id)) {
        return Err(Error::InvalidInput(
            "declared labels differ from observed voxel values",
        ));
    }
    Ok(RegisteredLabels {
        voxels,
        labels: manifest.labels,
        review_status: manifest.review_status,
        labelmap_sha256: manifest.labelmap_sha256,
        provenance: manifest.provenance,
    })
}
