//! Local, offline DICOM volume viewer generation. Not for clinical use.
pub mod demo;
#[path = "discover.rs"]
pub mod discovery;
#[path = "labelmap_data.rs"]
pub mod labelmap;
pub mod nrrd;

use base64::{Engine, engine::general_purpose::STANDARD};
use dicom_pixeldata::PixelDecoder;
use hemo_core::{Error, Result};
use hemo_io::{
    Limits,
    dicom::{
        DicomSeriesParser, Modality, NativeDicomParser, PhotometricInterpretation, VoxelVolume,
    },
};
use serde::Serialize;
use std::io::Cursor;
use zeroize::{Zeroize, Zeroizing};

const MAX_AXIS: usize = 512;
const MAX_PIXEL_BYTES: usize = 66_000_000;
const TEMPLATE: &str = include_str!("viewer.html");
const REGION_JS: &str = include_str!("region.js");

#[derive(Serialize)]
struct ViewerData {
    original_dimensions: [usize; 3],
    dimensions: [usize; 3],
    stride: [usize; 3],
    axes_m: Option<[[f64; 3]; 3]>,
    spatial_geometry_known: bool,
    max_slice_origin_fit_error_m: Option<f64>,
    biped_patient_coordinates: bool,
    modality: &'static str,
    invert_grayscale: bool,
    value_min: f32,
    value_max: f32,
    pixel_encoding: &'static str,
    pixels_base64: String,
}
impl Drop for ViewerData {
    fn drop(&mut self) {
        self.pixels_base64.zeroize();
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

pub fn render_volume(volume: &VoxelVolume) -> Result<Zeroizing<String>> {
    let axes = volume.voxel_axes_m();
    let axes_m = std::array::from_fn(|i| [axes[i].x, axes[i].y, axes[i].z]);
    render_pixels(
        volume.dimensions(),
        Some(axes_m),
        volume.max_slice_origin_fit_error_m(),
        volume.modality(),
        volume.photometric_interpretation() == PhotometricInterpretation::Monochrome1,
        volume.biped_patient_coordinates(),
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
    let invert_grayscale = match photometric.trim() {
        "MONOCHROME1" => true,
        "MONOCHROME2" => false,
        _ => return Err(Error::Unsupported("viewer accepts monochrome images")),
    };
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
    render_pixels(
        dimensions,
        None,
        None,
        modality,
        invert_grayscale,
        false,
        &pixels,
    )
}

fn render_pixels(
    original_dimensions: [usize; 3],
    original_axes: Option<[[f64; 3]; 3]>,
    max_slice_origin_fit_error_m: Option<f64>,
    modality: Modality,
    invert_grayscale: bool,
    biped_patient_coordinates: bool,
    voxels: &[f32],
) -> Result<Zeroizing<String>> {
    if original_dimensions.contains(&0)
        || original_dimensions
            .iter()
            .try_fold(1usize, |a, &b| a.checked_mul(b))
            != Some(voxels.len())
    {
        return Err(Error::InvalidInput("invalid viewer volume dimensions"));
    }
    if voxels.iter().any(|v| !v.is_finite()) {
        return Err(Error::InvalidInput("viewer voxel must be finite"));
    }
    let integer_pixels = voxels.iter().all(|&v| {
        v >= i16::MIN as f32
            && v <= i16::MAX as f32
            && v.fract() == 0.0
            && v.to_bits() != (-0.0f32).to_bits()
    });
    let bytes_per_pixel = if integer_pixels { 2 } else { 4 };
    let mut stride = original_dimensions.map(|n| n.div_ceil(MAX_AXIS));
    let (dimensions, count) = loop {
        let dimensions: [usize; 3] =
            std::array::from_fn(|i| (original_dimensions[i] - 1) / stride[i] + 1);
        let count = dimensions
            .into_iter()
            .try_fold(1usize, |a, b| a.checked_mul(b))
            .ok_or(Error::ResourceLimit("viewer volume size"))?;
        let size = count
            .checked_mul(bytes_per_pixel)
            .ok_or(Error::ResourceLimit("viewer volume size"))?;
        if size <= MAX_PIXEL_BYTES {
            break (dimensions, count);
        }
        let axis = if dimensions[2] > 1 {
            2
        } else if dimensions[0] >= dimensions[1] && dimensions[0] > 1 {
            0
        } else {
            1
        };
        let factor = size.div_ceil(MAX_PIXEL_BYTES);
        stride[axis] = stride[axis]
            .saturating_mul(factor)
            .min(original_dimensions[axis]);
    };
    let mut pixels = Zeroizing::new(Vec::new());
    pixels
        .try_reserve_exact(count * bytes_per_pixel)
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
                if integer_pixels {
                    pixels.extend_from_slice(&(value as i16).to_le_bytes());
                } else {
                    pixels.extend_from_slice(&value.to_le_bytes());
                }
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
        max_slice_origin_fit_error_m,
        biped_patient_coordinates: axes_m.is_some() && biped_patient_coordinates,
        modality: match modality {
            Modality::Ct => "CT",
            Modality::Mr => "MR",
        },
        invert_grayscale,
        value_min,
        value_max,
        pixel_encoding: if integer_pixels { "i16_le" } else { "f32_le" },
        pixels_base64: STANDARD.encode(&*pixels),
    };
    let mut encoded = Zeroizing::new(
        serde_json::to_string(&data).map_err(|_| Error::Numerical("viewer serialization"))?,
    );
    let template = TEMPLATE.replace("__HEART_REGION_JS__", REGION_JS);
    let mut html = Zeroizing::new(template.replace("__HEART_VIEWER_DATA__", &encoded));
    // Avoid extra allocations surviving after the generated HTML is returned.
    encoded.zeroize();
    if html.len() > 100_000_000 {
        html.zeroize();
        return Err(Error::ResourceLimit("viewer HTML size"));
    }
    Ok(html)
}

#[cfg(test)]
mod tests {
    use super::*;

    fn data(html: &str) -> serde_json::Value {
        let marker = "<script type=\"application/json\" id=\"volume-data\">";
        let start = html.find(marker).unwrap() + marker.len();
        let end = start + html[start..].find("</script>").unwrap();
        serde_json::from_str(&html[start..end]).unwrap()
    }

    #[test]
    fn full_resolution_integer_pixels_and_fractional_values_are_preserved() {
        let mut source = vec![42.0; 512 * 512 * 2];
        source[0] = -1024.0;
        let result = render_pixels(
            [512, 512, 2],
            None,
            None,
            Modality::Ct,
            false,
            false,
            &source,
        )
        .unwrap();
        let payload = data(&result);
        assert_eq!(payload["dimensions"], serde_json::json!([512, 512, 2]));
        assert_eq!(payload["stride"], serde_json::json!([1, 1, 1]));
        assert_eq!(payload["pixel_encoding"], "i16_le");
        let bytes = STANDARD
            .decode(payload["pixels_base64"].as_str().unwrap())
            .unwrap();
        assert_eq!(i16::from_le_bytes(bytes[..2].try_into().unwrap()), -1024);
        assert_eq!(bytes.len(), source.len() * 2);

        let fractional = [-0.0f32, 1.25, -32769.0];
        let result = render_pixels(
            [3, 1, 1],
            None,
            None,
            Modality::Mr,
            false,
            false,
            &fractional,
        )
        .unwrap();
        let payload = data(&result);
        assert_eq!(payload["pixel_encoding"], "f32_le");
        let bytes = STANDARD
            .decode(payload["pixels_base64"].as_str().unwrap())
            .unwrap();
        for (bytes, expected) in bytes.chunks_exact(4).zip(fractional) {
            assert_eq!(
                f32::from_le_bytes(bytes.try_into().unwrap()).to_bits(),
                expected.to_bits()
            );
        }
    }
}
