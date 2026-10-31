//! Local, offline DICOM volume viewer generation. Not for clinical use.
use base64::{Engine, engine::general_purpose::STANDARD};
use dicom_pixeldata::PixelDecoder;
use hemo_core::{Error, Result};
use hemo_io::{
    Limits,
    dicom::{DicomSeriesParser, Modality, NativeDicomParser, VoxelVolume},
};
use serde::Serialize;
use std::io::Cursor;
use zeroize::{Zeroize, Zeroizing};

const MAX_AXIS: usize = 256;
const TEMPLATE: &str = include_str!("viewer.html");

#[derive(Serialize)]
struct ViewerData {
    original_dimensions: [usize; 3],
    dimensions: [usize; 3],
    stride: [usize; 3],
    axes_m: Option<[[f64; 3]; 3]>,
    spatial_geometry_known: bool,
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
    match NativeDicomParser.parse_series(instances, limits) {
        Ok(volume) => render_volume(&volume),
        Err(Error::InvalidInput("required DICOM spatial attribute is missing"))
            if instances.len() == 1 =>
        {
            render_unoriented_frames(instances[0], limits)
        }
        Err(error) => Err(error),
    }
}

fn render_volume(volume: &VoxelVolume) -> Result<Zeroizing<String>> {
    let axes = volume.voxel_axes_m();
    let axes_m = std::array::from_fn(|i| [axes[i].x, axes[i].y, axes[i].z]);
    render_pixels(
        volume.dimensions(),
        Some(axes_m),
        volume.modality(),
        volume.voxels(),
    )
}

/// A single DICOM object lacking spatial geometry can still be browsed as an
/// ordered collection of frames. It cannot be used to infer a 3D volume.
fn render_unoriented_frames(input: &[u8], limits: Limits) -> Result<Zeroizing<String>> {
    limits.check_input(input)?;
    let object = dicom_object::from_reader(Cursor::new(input))
        .map_err(|_| Error::InvalidInput("invalid DICOM image"))?;
    let number = |name: &'static str| -> Result<u32> {
        object
            .element_by_name(name)
            .map_err(|_| Error::InvalidInput("missing DICOM pixel attribute"))?
            .to_int::<u32>()
            .map_err(|_| Error::InvalidInput("invalid DICOM pixel attribute"))
    };
    let modality = match object
        .element_by_name("Modality")
        .map_err(|_| Error::InvalidInput("missing DICOM modality"))?
        .to_str()
        .map_err(|_| Error::InvalidInput("invalid DICOM modality"))?
        .trim()
    {
        "CT" => Modality::Ct,
        "MR" => Modality::Mr,
        _ => return Err(Error::Unsupported("viewer accepts CT or MR images")),
    };
    let frames = match object.element_by_name("NumberOfFrames") {
        Ok(value) => value
            .to_int::<u32>()
            .map_err(|_| Error::InvalidInput("invalid DICOM frame count"))?,
        Err(_) => 1,
    };
    let photometric = object
        .element_by_name("PhotometricInterpretation")
        .map_err(|_| Error::InvalidInput("missing DICOM photometric interpretation"))?
        .to_str()
        .map_err(|_| Error::InvalidInput("invalid DICOM photometric interpretation"))?;
    if !matches!(photometric.trim(), "MONOCHROME1" | "MONOCHROME2") {
        return Err(Error::Unsupported("viewer accepts monochrome images"));
    }
    let dimensions = [
        number("Columns")? as usize,
        number("Rows")? as usize,
        frames as usize,
    ];
    let bits = number("BitsAllocated")?;
    if dimensions.contains(&0) || number("SamplesPerPixel")? != 1 || ![8, 16, 32].contains(&bits) {
        return Err(Error::Unsupported("unsupported DICOM pixel layout"));
    }
    let count = dimensions
        .iter()
        .try_fold(1usize, |a, &b| a.checked_mul(b))
        .ok_or(Error::ResourceLimit("DICOM frame count"))?;
    if count > limits.voxels
        || count
            .checked_mul(4)
            .is_none_or(|n| n > limits.decoded_bytes)
    {
        return Err(Error::ResourceLimit("DICOM decoded pixels"));
    }
    let decoded = object
        .decode_pixel_data()
        .map_err(|_| Error::Unsupported("unsupported DICOM pixel encoding"))?;
    if decoded.samples_per_pixel() != 1
        || decoded.rows() as usize != dimensions[1]
        || decoded.columns() as usize != dimensions[0]
        || decoded.number_of_frames() as usize != dimensions[2]
    {
        return Err(Error::InvalidInput("inconsistent DICOM pixel dimensions"));
    }
    let pixels = Zeroizing::new(
        decoded
            .to_vec::<f32>()
            .map_err(|_| Error::InvalidInput("invalid DICOM pixels"))?,
    );
    if pixels.len() != count {
        return Err(Error::InvalidInput("invalid DICOM pixel count"));
    }
    render_pixels(dimensions, None, modality, &pixels)
}

fn render_pixels(
    original_dimensions: [usize; 3],
    original_axes: Option<[[f64; 3]; 3]>,
    modality: Modality,
    voxels: &[f32],
) -> Result<Zeroizing<String>> {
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
    let axes_m =
        original_axes.map(|axes| std::array::from_fn(|i| axes[i].map(|x| x * stride[i] as f64)));
    let data = ViewerData {
        original_dimensions,
        dimensions,
        stride,
        axes_m,
        spatial_geometry_known: axes_m.is_some(),
        modality: match modality {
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
