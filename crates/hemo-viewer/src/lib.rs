//! Local, offline DICOM volume viewer generation. Not for clinical use.
use base64::{Engine, engine::general_purpose::STANDARD};
use hemo_core::{Error, Result};
use hemo_io::{
    Limits,
    dicom::{DicomSeriesParser, Modality, NativeDicomParser, VoxelVolume},
};
use serde::Serialize;
use zeroize::{Zeroize, Zeroizing};

const MAX_AXIS: usize = 256;
const TEMPLATE: &str = include_str!("viewer.html");

#[derive(Serialize)]
struct ViewerData {
    original_dimensions: [usize; 3],
    dimensions: [usize; 3],
    stride: [usize; 3],
    axes_m: [[f64; 3]; 3],
    modality: &'static str,
    value_min: f32,
    value_max: f32,
    pixels_f32_le_base64: String,
}
impl Drop for ViewerData {
    fn drop(&mut self) {
        self.pixels_f32_le_base64.zeroize();
    }
}

/// Decode a series and produce a self-contained HTML viewer. Its output
/// contains image-derived patient data and must be handled accordingly.
pub fn render(instances: &[&[u8]], limits: Limits) -> Result<Zeroizing<String>> {
    let volume = NativeDicomParser.parse_series(instances, limits)?;
    render_volume(&volume)
}

fn render_volume(volume: &VoxelVolume) -> Result<Zeroizing<String>> {
    let original_dimensions = volume.dimensions();
    let stride = original_dimensions.map(|n| n.div_ceil(MAX_AXIS));
    let dimensions = std::array::from_fn(|i| (original_dimensions[i] - 1) / stride[i] + 1);
    let count = dimensions
        .into_iter()
        .try_fold(1usize, |a, b| a.checked_mul(b))
        .ok_or(Error::ResourceLimit("viewer volume size"))?;
    let mut pixels = Zeroizing::new(Vec::new());
    pixels
        .try_reserve_exact(count * 4)
        .map_err(|_| Error::ResourceLimit("viewer allocation"))?;
    let mut value_min = f32::INFINITY;
    let mut value_max = f32::NEG_INFINITY;
    let voxels = volume.voxels();
    for z in 0..dimensions[2] {
        for y in 0..dimensions[1] {
            for x in 0..dimensions[0] {
                let index = x * stride[0]
                    + original_dimensions[0]
                        * (y * stride[1] + original_dimensions[1] * z * stride[2]);
                let value = voxels[index];
                if !value.is_finite() {
                    return Err(Error::InvalidInput("viewer voxel must be finite"));
                }
                value_min = value_min.min(value);
                value_max = value_max.max(value);
                pixels.extend_from_slice(&value.to_le_bytes());
            }
        }
    }
    let axes = volume.voxel_axes_m();
    let axes_m = std::array::from_fn(|i| {
        [
            axes[i].x * stride[i] as f64,
            axes[i].y * stride[i] as f64,
            axes[i].z * stride[i] as f64,
        ]
    });
    let data = ViewerData {
        original_dimensions,
        dimensions,
        stride,
        axes_m,
        modality: match volume.modality() {
            Modality::Ct => "CT",
            Modality::Mr => "MR",
        },
        value_min,
        value_max,
        pixels_f32_le_base64: STANDARD.encode(&*pixels),
    };
    let mut encoded = Zeroizing::new(
        serde_json::to_string(&data).map_err(|_| Error::Numerical("viewer serialization"))?,
    );
    let mut html = Zeroizing::new(TEMPLATE.replace("__HEART_VIEWER_DATA__", &encoded));
    // Avoid extra allocations surviving after the generated HTML is returned.
    encoded.zeroize();
    if html.len() > 100_000_000 {
        html.zeroize();
        return Err(Error::ResourceLimit("viewer HTML size"));
    }
    Ok(html)
}
