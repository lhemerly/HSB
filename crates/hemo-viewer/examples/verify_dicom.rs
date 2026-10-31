//! Check one ordered DICOM instance against an independent Rust pixel decoder.
//! This checks decoded pixels, not visual rendering or clinical accuracy.
use base64::{Engine, engine::general_purpose::STANDARD};
use dicom_pixeldata::PixelDecoder;
use std::{env, fs, io::Cursor};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let paths: Vec<_> = env::args_os().skip(1).collect();
    if paths.is_empty() {
        return Err("usage: verify_dicom DICOM_FILE [...]".into());
    }
    for path in paths {
        let source = fs::read(path)?;
        let object = dicom_object::from_reader(Cursor::new(&source))?;
        let decoded = object.decode_pixel_data()?;
        let expected = decoded.to_vec::<f32>()?;
        let html = hemo_viewer::render(&[&source], hemo_io::Limits::default())?;
        let marker = "<script type=\"application/json\" id=\"volume-data\">";
        let start = html.find(marker).ok_or("missing viewer data")? + marker.len();
        let end = start
            + html[start..]
                .find("</script>")
                .ok_or("missing data terminator")?;
        let data: serde_json::Value = serde_json::from_str(&html[start..end])?;
        let mut frame_order: Vec<usize> = (0..decoded.number_of_frames() as usize).collect();
        if frame_order.len() > 1 && data["spatial_geometry_known"] == true {
            let shared = object
                .element_by_name("SharedFunctionalGroupsSequence")?
                .items()
                .ok_or("missing shared groups")?
                .first()
                .ok_or("empty shared groups")?;
            let orientation = shared
                .element_by_name("PlaneOrientationSequence")?
                .items()
                .ok_or("missing orientation sequence")?
                .first()
                .ok_or("empty orientation sequence")?
                .element_by_name("ImageOrientationPatient")?
                .to_multi_float64()?;
            if orientation.len() != 6 {
                return Err("invalid orientation".into());
            }
            let n = [
                orientation[1] * orientation[5] - orientation[2] * orientation[4],
                orientation[2] * orientation[3] - orientation[0] * orientation[5],
                orientation[0] * orientation[4] - orientation[1] * orientation[3],
            ];
            let frames = object
                .element_by_name("PerFrameFunctionalGroupsSequence")?
                .items()
                .ok_or("missing per-frame groups")?;
            if frames.len() != frame_order.len() {
                return Err("frame count mismatch".into());
            }
            let positions = frames
                .iter()
                .map(|frame| -> Result<f64, Box<dyn std::error::Error>> {
                    let position = frame
                        .element_by_name("PlanePositionSequence")?
                        .items()
                        .ok_or("missing position sequence")?
                        .first()
                        .ok_or("empty position sequence")?
                        .element_by_name("ImagePositionPatient")?
                        .to_multi_float64()?;
                    if position.len() != 3 {
                        return Err("invalid frame position".into());
                    }
                    Ok(position.iter().zip(n).map(|(a, b)| a * b).sum())
                })
                .collect::<Result<Vec<_>, _>>()?;
            frame_order.sort_by(|&a, &b| positions[a].total_cmp(&positions[b]));
        }
        let original = [
            decoded.columns() as usize,
            decoded.rows() as usize,
            decoded.number_of_frames() as usize,
        ];
        let stride: [usize; 3] = serde_json::from_value(data["stride"].clone())?;
        if stride.contains(&0) {
            return Err("invalid stride".into());
        }
        let dimensions = std::array::from_fn::<_, 3, _>(|i| (original[i] - 1) / stride[i] + 1);
        if data["original_dimensions"] != serde_json::json!(original)
            || data["dimensions"] != serde_json::json!(dimensions)
            || data["stride"] != serde_json::json!(stride)
        {
            return Err("viewer dimension mismatch".into());
        }
        let bytes = STANDARD.decode(data["pixels_base64"].as_str().ok_or("missing pixels")?)?;
        let width = match data["pixel_encoding"].as_str() {
            Some("i16_le") => 2,
            Some("f32_le") => 4,
            _ => return Err("unknown pixel encoding".into()),
        };
        if expected.len() != original.iter().product::<usize>()
            || bytes.len() != dimensions.iter().product::<usize>() * width
        {
            return Err("viewer pixel count mismatch".into());
        }
        let mut mismatch = 0;
        for z in 0..dimensions[2] {
            for y in 0..dimensions[1] {
                for x in 0..dimensions[0] {
                    let output = x + dimensions[0] * (y + dimensions[1] * z);
                    let input = x * stride[0]
                        + original[0] * (y * stride[1] + original[1] * frame_order[z * stride[2]]);
                    let actual = if width == 2 {
                        i16::from_le_bytes(bytes[2 * output..2 * output + 2].try_into()?) as f32
                    } else {
                        f32::from_le_bytes(bytes[4 * output..4 * output + 4].try_into()?)
                    };
                    mismatch += usize::from(actual != expected[input]);
                }
            }
        }
        if mismatch != 0 {
            return Err(format!("independent decoder mismatch: {mismatch} values").into());
        }
        let scope = if data["spatial_geometry_known"] == true {
            "independent decoder"
        } else {
            "same fallback decoder (consistency only)"
        };
        println!(
            "Verified {} × {} × {} displayed pixels against {scope}.",
            dimensions[0], dimensions[1], dimensions[2]
        );
    }
    Ok(())
}
