//! Compare a one-series classic DICOM directory with an independent decoder.
//! No patient metadata, images, or coordinates are printed.
use base64::{Engine, engine::general_purpose::STANDARD};
use dicom_pixeldata::PixelDecoder;
use std::{
    env, fs,
    io::{BufRead, BufReader, Cursor},
};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args_os().skip(1);
    let directory = args
        .next()
        .ok_or("usage: verify_series DIRECTORY [NRRD_FILE]")?;
    let nrrd = args.next();
    if args.next().is_some() {
        return Err("usage: verify_series DIRECTORY [NRRD_FILE]".into());
    }
    let mut files = Vec::new();
    let mut bytes_read = 0usize;
    for entry in fs::read_dir(directory)? {
        let path = entry?.path();
        if !path.is_file() {
            continue;
        }
        bytes_read = bytes_read
            .checked_add(usize::try_from(fs::metadata(&path)?.len())?)
            .ok_or("input size overflow")?;
        if bytes_read > hemo_io::Limits::default().input_bytes || files.len() >= 10_000 {
            return Err("input limit exceeded".into());
        }
        let bytes = fs::read(path)?;
        if bytes.len() >= 132 && &bytes[128..132] == b"DICM" {
            files.push(bytes);
        }
    }
    if files.len() < 2 || files.len() > 10_000 {
        return Err("expected 2 to 10000 DICOM files".into());
    }
    let references: Vec<_> = files.iter().map(Vec::as_slice).collect();
    let html = hemo_viewer::render(&references, hemo_io::Limits::default())?;
    let marker = "<script type=\"application/json\" id=\"volume-data\">";
    let start = html.find(marker).ok_or("missing viewer data")? + marker.len();
    let end = start
        + html[start..]
            .find("</script>")
            .ok_or("missing data terminator")?;
    let data: serde_json::Value = serde_json::from_str(&html[start..end])?;
    if data["spatial_geometry_known"] != true {
        return Err("expected spatial volume".into());
    }
    let dims: [usize; 3] = serde_json::from_value(data["dimensions"].clone())?;
    let original: [usize; 3] = serde_json::from_value(data["original_dimensions"].clone())?;
    let stride: [usize; 3] = serde_json::from_value(data["stride"].clone())?;
    let axes: [[f64; 3]; 3] = serde_json::from_value(data["axes_m"].clone())?;
    if files.len() != original[2] {
        return Err("one frame per file required".into());
    }
    let mut frames = Vec::with_capacity(files.len());
    let mut normal = None;
    let mut biped = true;
    for bytes in &files {
        let object = dicom_object::from_reader(Cursor::new(bytes))?;
        let direction = object
            .element_by_name("ImageOrientationPatient")?
            .to_multi_float64()?;
        let position = object
            .element_by_name("ImagePositionPatient")?
            .to_multi_float64()?;
        let spacing = object.element_by_name("PixelSpacing")?.to_multi_float64()?;
        if direction.len() != 6 || position.len() != 3 || spacing.len() != 2 {
            return Err("invalid geometry".into());
        }
        if let Ok(kind) = object.element_by_name("AnatomicalOrientationType") {
            biped &= kind.to_str()?.trim() == "BIPED";
        }
        for k in 0..3 {
            let x = direction[k] * spacing[1] * 0.001 * stride[0] as f64;
            let y = direction[k + 3] * spacing[0] * 0.001 * stride[1] as f64;
            if (axes[0][k] - x).abs() > 1e-7 || (axes[1][k] - y).abs() > 1e-7 {
                return Err("in-plane viewer axis differs from source".into());
            }
        }
        let n = [
            direction[1] * direction[5] - direction[2] * direction[4],
            direction[2] * direction[3] - direction[0] * direction[5],
            direction[0] * direction[4] - direction[1] * direction[3],
        ];
        if normal
            .is_some_and(|previous: [f64; 3]| (0..3).any(|i| (previous[i] - n[i]).abs() > 1e-5))
        {
            return Err("inconsistent orientation".into());
        }
        normal = Some(n);
        let location = position.iter().zip(n).map(|(a, b)| a * b).sum::<f64>();
        let pixels = object.decode_pixel_data()?;
        if pixels.number_of_frames() != 1
            || pixels.columns() as usize != original[0]
            || pixels.rows() as usize != original[1]
        {
            return Err("inconsistent source frames".into());
        }
        frames.push((
            location,
            [position[0], position[1], position[2]],
            pixels.to_vec::<f32>()?,
        ));
    }
    frames.sort_by(|a, b| a.0.total_cmp(&b.0));
    if frames.windows(2).any(|pair| pair[0].0 >= pair[1].0) {
        return Err("duplicate frame positions".into());
    }
    if let Some(path) = nrrd {
        let mut input = BufReader::new(fs::File::open(path)?);
        let mut line = String::new();
        let mut header_bytes = 0usize;
        let mut found = None;
        loop {
            line.clear();
            if input.read_line(&mut line)? == 0 {
                return Err("truncated NRRD header".into());
            }
            header_bytes += line.len();
            if header_bytes > 8192 {
                return Err("oversized NRRD header".into());
            }
            if line == "\n" || line == "\r\n" {
                break;
            }
            if let Some(raw) = line.strip_prefix("space origin: ") {
                if found.is_some() {
                    return Err("duplicate NRRD origin".into());
                }
                let values = raw
                    .trim()
                    .trim_matches(['(', ')'])
                    .split(',')
                    .map(str::parse::<f64>)
                    .collect::<Result<Vec<_>, _>>()?;
                if values.len() != 3 || values.iter().any(|n| !n.is_finite()) {
                    return Err("invalid NRRD origin".into());
                }
                found = Some(values);
            }
        }
        let origin = found.ok_or("missing NRRD origin")?;
        if (0..3).any(|k| (origin[k] - frames[0].1[k]).abs() > 1e-6) {
            return Err("NRRD origin differs from source DICOM".into());
        }
        println!("NRRD origin matches the first physical DICOM slice.");
    }
    for (k, &actual) in axes[2].iter().enumerate() {
        let z = (frames[1].1[k] - frames[0].1[k]) * 0.001 * stride[2] as f64;
        if (actual - z).abs() > 1e-7 {
            return Err("through-plane viewer axis differs from source".into());
        }
    }
    if data["biped_patient_coordinates"] != biped {
        return Err("patient coordinate convention mismatch".into());
    }
    let displayed = STANDARD.decode(data["pixels_base64"].as_str().ok_or("missing pixels")?)?;
    let width = match data["pixel_encoding"].as_str() {
        Some("i16_le") => 2,
        Some("f32_le") => 4,
        _ => return Err("unknown pixel encoding".into()),
    };
    if stride.contains(&0)
        || (0..3).any(|i| dims[i] != (original[i] - 1) / stride[i] + 1)
        || displayed.len() != dims.iter().product::<usize>() * width
    {
        return Err("incorrect viewer pixel count".into());
    }
    let mut mismatches = 0usize;
    for z in 0..dims[2] {
        for y in 0..dims[1] {
            for x in 0..dims[0] {
                let out = x + dims[0] * (y + dims[1] * z);
                let source = x * stride[0] + original[0] * y * stride[1];
                let actual = if width == 2 {
                    i16::from_le_bytes(displayed[2 * out..2 * out + 2].try_into()?) as f32
                } else {
                    f32::from_le_bytes(displayed[4 * out..4 * out + 4].try_into()?)
                };
                mismatches += usize::from(actual != frames[z * stride[2]].2[source]);
            }
        }
    }
    if mismatches != 0 {
        return Err(format!("independent pixel mismatches: {mismatches}").into());
    }
    println!(
        "Verified {} files, {} × {} × {} displayed voxels and patient axes against an independent Rust DICOM reader.",
        files.len(),
        dims[0],
        dims[1],
        dims[2]
    );
    Ok(())
}
