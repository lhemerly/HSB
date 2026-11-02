use base64::{Engine, engine::general_purpose::STANDARD};
use hemo_io::Limits;
use hemo_viewer::demo;
use std::{fs, process::Command};

fn payload(html: &str) -> serde_json::Value {
    let marker = "<script type=\"application/json\" id=\"volume-data\">";
    let start = html.find(marker).unwrap() + marker.len();
    let end = start + html[start..].find("</script>").unwrap();
    serde_json::from_str(&html[start..end]).unwrap()
}

#[test]
fn standalone_binary_can_create_the_demo_and_explain_its_commands() {
    let binary = env!("CARGO_BIN_EXE_hemo-viewer");
    let help = Command::new(binary).arg("--help").output().unwrap();
    assert!(help.status.success());
    assert!(String::from_utf8_lossy(&help.stdout).contains("--demo --output"));
    let version = Command::new(binary).arg("--version").output().unwrap();
    assert!(version.status.success());
    assert!(String::from_utf8_lossy(&version.stdout).starts_with("hemo-viewer "));
    let dir = tempfile::tempdir().unwrap();
    let output = dir.path().join("demo.html");
    let run = || {
        Command::new(binary)
            .args(["--demo", "--output"])
            .arg(&output)
            .output()
            .unwrap()
    };
    let first = run();
    assert!(
        first.status.success(),
        "{}",
        String::from_utf8_lossy(&first.stderr)
    );
    let html = fs::read_to_string(&output).unwrap();
    assert_eq!(
        payload(&html)["dimensions"],
        serde_json::json!([32, 32, 24])
    );
    assert!(!html.contains("ViewerCanary"));
    assert!(!run().status.success());
    assert_eq!(fs::read_to_string(output).unwrap(), html);
}

#[test]
fn synthetic_series_generates_offline_viewer_without_source_tags() {
    let images = demo::demo_images();
    let forward: Vec<_> = images.iter().map(Vec::as_slice).collect();
    let reverse: Vec<_> = images.iter().rev().map(Vec::as_slice).collect();
    let html = hemo_viewer::render(&reverse, Limits::default()).unwrap();
    assert_eq!(
        *html,
        *hemo_viewer::render(&forward, Limits::default()).unwrap()
    );
    assert!(!html.contains("ViewerCanary"));
    assert!(!html.contains("__HEART_VIEWER_DATA__"));
    assert!(!html.contains("__HEART_REGION_JS__"));
    assert!(html.contains("Limit 3D region (displayed voxel indices)"));
    assert!(html.contains("not for diagnosis or treatment"));
    let data = payload(&html);
    assert_eq!(data["dimensions"], serde_json::json!([32, 32, 24]));
    assert_eq!(data["modality"], "CT");
    assert_eq!(data["biped_patient_coordinates"], true);
    assert!(data["max_slice_origin_fit_error_m"].as_f64().unwrap() < 1e-12);
    let pixels = STANDARD
        .decode(data["pixels_base64"].as_str().unwrap())
        .unwrap();
    assert_eq!(data["pixel_encoding"], "i16_le");
    assert_eq!(pixels.len(), 32 * 32 * 24 * 2);
    let voxel = |x: usize, y: usize, z: usize| {
        let i = 2 * (x + 32 * (y + 32 * z));
        i16::from_le_bytes(pixels[i..i + 2].try_into().unwrap()) as f32
    };
    assert_eq!(voxel(0, 0, 0), -900.);
    assert_eq!(voxel(16, 16, 12), 250.);
    assert!(hemo_viewer::render(&[b"not a DICOM"], Limits::default()).is_err());
    assert!(hemo_viewer::render(&[forward[0], forward[0]], Limits::default()).is_err());
    assert!(
        hemo_viewer::render(
            &forward,
            Limits {
                voxels: 10,
                ..Limits::default()
            }
        )
        .is_err()
    );
}

#[test]
fn missing_spatial_geometry_opens_as_frames_without_3d_geometry() {
    let original = demo::demo_images().remove(12);
    let tag = [0x20, 0x00, 0x37, 0x00];
    let matches: Vec<_> = original
        .windows(4)
        .enumerate()
        .filter_map(|(i, v)| (v == tag).then_some(i))
        .collect();
    assert_eq!(matches.len(), 1);
    let offset = matches[0];
    let length = u16::from_le_bytes([original[offset + 6], original[offset + 7]]) as usize;
    let mut missing = original.clone();
    missing.drain(offset..offset + 8 + length);
    let normal = hemo_viewer::render(&[&original], Limits::default()).unwrap();
    let fallback = hemo_viewer::render(&[&missing], Limits::default()).unwrap();
    let a = payload(&normal);
    let b = payload(&fallback);
    assert_eq!(a["spatial_geometry_known"], true);
    assert!(a["max_slice_origin_fit_error_m"].is_null());
    assert!(b["max_slice_origin_fit_error_m"].is_null());
    assert_eq!(b["spatial_geometry_known"], false);
    assert_eq!(b["biped_patient_coordinates"], false);
    assert!(b["axes_m"].is_null());
    assert_eq!(a["pixels_base64"], b["pixels_base64"]);
    assert!(fallback.contains("3D is unavailable because this DICOM file lacks spatial geometry"));
    assert!(hemo_viewer::render(&[&missing, &missing], Limits::default()).is_err());
    assert!(
        hemo_viewer::render(
            &[&missing],
            Limits {
                voxels: 10,
                ..Limits::default()
            }
        )
        .is_err()
    );
}

#[test]
fn non_biped_or_mixed_coordinate_conventions_disable_patient_labels() {
    let mut images = demo::demo_images();
    let tag = [0x10, 0, 0x10, 0, b'P', b'N'];
    let image = &mut images[0];
    let offset = image.windows(tag.len()).position(|v| v == tag).unwrap();
    let length = u16::from_le_bytes([image[offset + 6], image[offset + 7]]) as usize;
    image[offset + 2] = 0x10;
    image[offset + 3] = 0x22;
    image[offset + 4..offset + 6].copy_from_slice(b"CS");
    image[offset + 8..offset + 8 + length].fill(b' ');
    image[offset + 8..offset + 17].copy_from_slice(b"QUADRUPED");
    let refs: Vec<_> = images.iter().map(Vec::as_slice).collect();
    let result = hemo_viewer::render(&refs, Limits::default()).unwrap();
    let data = payload(&result);
    assert_eq!(data["spatial_geometry_known"], true);
    assert_eq!(data["biped_patient_coordinates"], false);
}

#[test]
fn monochrome_polarity_is_preserved_without_changing_voxels() {
    use hemo_io::dicom::{DicomSeriesParser, NativeDicomParser, PhotometricInterpretation};
    let normal = demo::demo_images();
    let inverted: Vec<Vec<u8>> = normal
        .iter()
        .map(|image| {
            let mut changed = image.clone();
            let position = changed
                .windows(11)
                .position(|v| v == b"MONOCHROME2")
                .unwrap();
            changed[position + 10] = b'1';
            changed
        })
        .collect();
    let a: Vec<_> = normal.iter().map(Vec::as_slice).collect();
    let b: Vec<_> = inverted.iter().map(Vec::as_slice).collect();
    let normal_data = payload(&hemo_viewer::render(&a, Limits::default()).unwrap());
    let inverse_data = payload(&hemo_viewer::render(&b, Limits::default()).unwrap());
    assert_eq!(normal_data["invert_grayscale"], false);
    assert_eq!(inverse_data["invert_grayscale"], true);
    assert_eq!(normal_data["pixels_base64"], inverse_data["pixels_base64"]);
    let volume = NativeDicomParser
        .parse_series(&b, Limits::default())
        .unwrap();
    assert_eq!(
        volume.photometric_interpretation(),
        PhotometricInterpretation::Monochrome1
    );

    let mut mixed = b.clone();
    mixed[0] = a[0];
    assert!(hemo_viewer::render(&mixed, Limits::default()).is_err());

    let mut fallback = inverted[0].clone();
    let tag = [0x20, 0, 0x37, 0];
    let offset = fallback.windows(4).position(|v| v == tag).unwrap();
    let length = u16::from_le_bytes([fallback[offset + 6], fallback[offset + 7]]) as usize;
    fallback.drain(offset..offset + 8 + length);
    let fallback_data = payload(&hemo_viewer::render(&[&fallback], Limits::default()).unwrap());
    assert_eq!(fallback_data["invert_grayscale"], true);
    assert_eq!(fallback_data["spatial_geometry_known"], false);
}

#[test]
fn cli_loads_directory_and_refuses_to_overwrite() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("series");
    fs::create_dir(&input).unwrap();
    for (index, image) in demo::demo_images().iter().enumerate() {
        fs::write(input.join(format!("{index:03}.dcm")), image).unwrap();
    }
    fs::write(input.join("notes.txt"), b"not a DICOM file").unwrap();
    let output = dir.path().join("viewer.html");
    let run = || {
        Command::new(env!("CARGO_BIN_EXE_hemo-viewer"))
            .arg("--output")
            .arg(&output)
            .arg(&input)
            .output()
            .unwrap()
    };
    assert!(run().status.success());
    let saved = fs::read(&output).unwrap();
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        assert_eq!(
            fs::metadata(&output).unwrap().permissions().mode() & 0o777,
            0o600
        );
    }
    assert!(
        !saved
            .windows(b"ViewerCanary".len())
            .any(|v| v == b"ViewerCanary")
    );
    assert!(!run().status.success());
    assert_eq!(fs::read(&output).unwrap(), saved);
}

#[test]
fn nrrd_export_preserves_voxels_and_tilted_patient_affine() {
    use hemo_io::dicom::{DicomSeriesParser, NativeDicomParser};
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("series");
    fs::create_dir(&input).unwrap();
    let mut images: Vec<_> = demo::demo_images().into_iter().take(8).collect();
    let tag = [0x20, 0, 0x32, 0, b'D', b'S'];
    for (z, image) in images.iter_mut().enumerate() {
        let offset = image.windows(tag.len()).position(|v| v == tag).unwrap() + 8;
        assert_eq!(&image[offset..offset + 4], b"0\\0\\");
        image[offset] = b'1' + z as u8;
        image[offset + 2] = b'2';
        fs::write(input.join(format!("{z:03}.dcm")), image).unwrap();
    }
    let references: Vec<_> = images.iter().rev().map(Vec::as_slice).collect();
    let volume = NativeDicomParser
        .parse_series(&references, Limits::default())
        .unwrap();
    let path = dir.path().join("volume.nrrd");
    let run = || {
        Command::new(env!("CARGO_BIN_EXE_hemo-viewer"))
            .args(["--export-nrrd", "--output"])
            .arg(&path)
            .arg(&input)
            .output()
            .unwrap()
    };
    let result = run();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let saved = fs::read(&path).unwrap();
    let offset = saved.windows(2).position(|v| v == b"\n\n").unwrap() + 2;
    let header = std::str::from_utf8(&saved[..offset]).unwrap();
    assert!(header.starts_with("NRRD0005\n"));
    assert!(header.contains("# Maximum source slice-origin affine fit residual in mm:"));
    assert!(header.contains("space: left-posterior-superior\n"));
    assert!(header.contains("sizes: 32 32 8\n"));
    assert!(!header.contains("ViewerCanary"));
    let directions = header
        .lines()
        .find_map(|line| line.strip_prefix("space directions: "))
        .unwrap();
    let vectors: Vec<Vec<f64>> = directions
        .split_whitespace()
        .map(|part| {
            part.trim_matches(['(', ')'])
                .split(',')
                .map(|n| n.parse().unwrap())
                .collect()
        })
        .collect();
    assert_eq!(vectors.len(), 3);
    for (i, axis) in volume.voxel_axes_m().iter().enumerate() {
        for k in 0..3 {
            assert!((vectors[i][k] - axis[k] * 1000.0).abs() < 1e-12);
        }
    }
    assert_eq!(vectors[2], vec![1.0, 0.0, 1.0]);
    let origin = header
        .lines()
        .find_map(|line| line.strip_prefix("space origin: "))
        .unwrap();
    let coordinates: Vec<f64> = origin
        .trim_matches(['(', ')'])
        .split(',')
        .map(|n| n.parse().unwrap())
        .collect();
    let expected = volume.origin_m();
    for k in 0..3 {
        assert!((coordinates[k] - expected[k] * 1000.0).abs() < 1e-12);
    }
    assert_eq!(coordinates, vec![1.0, 2.0, 0.0]);
    let data = &saved[offset..];
    assert_eq!(data.len(), volume.voxels().len() * 4);
    for (chunk, &voxel) in data.chunks_exact(4).zip(volume.voxels()) {
        assert_eq!(
            f32::from_le_bytes(chunk.try_into().unwrap()).to_bits(),
            voxel.to_bits()
        );
    }
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        assert_eq!(
            fs::metadata(&path).unwrap().permissions().mode() & 0o777,
            0o600
        );
    }
    assert!(!run().status.success());
    assert_eq!(fs::read(&path).unwrap(), saved);
}

#[test]
fn nrrd_export_rejects_missing_geometry_and_non_biped_coordinates() {
    let dir = tempfile::tempdir().unwrap();
    let mut image = demo::demo_images().remove(0);
    let tag = [0x20, 0, 0x37, 0];
    let offset = image.windows(4).position(|v| v == tag).unwrap();
    let length = u16::from_le_bytes([image[offset + 6], image[offset + 7]]) as usize;
    image.drain(offset..offset + 8 + length);
    let input = dir.path().join("missing.dcm");
    fs::write(&input, &image).unwrap();
    let output = dir.path().join("missing.nrrd");
    let run = Command::new(env!("CARGO_BIN_EXE_hemo-viewer"))
        .args(["--export-nrrd", "--output"])
        .arg(&output)
        .arg(&input)
        .output()
        .unwrap();
    assert!(!run.status.success());
    assert!(!output.exists());

    let mut image = demo::demo_images().remove(0);
    let tag = [0x10, 0, 0x10, 0, b'P', b'N'];
    let offset = image.windows(tag.len()).position(|v| v == tag).unwrap();
    let length = u16::from_le_bytes([image[offset + 6], image[offset + 7]]) as usize;
    image[offset + 2] = 0x10;
    image[offset + 3] = 0x22;
    image[offset + 4..offset + 6].copy_from_slice(b"CS");
    image[offset + 8..offset + 8 + length].fill(b' ');
    image[offset + 8..offset + 17].copy_from_slice(b"QUADRUPED");
    let input = dir.path().join("quadruped.dcm");
    fs::write(&input, image).unwrap();
    let output = dir.path().join("quadruped.nrrd");
    let run = Command::new(env!("CARGO_BIN_EXE_hemo-viewer"))
        .args(["--export-nrrd", "--output"])
        .arg(&output)
        .arg(&input)
        .output()
        .unwrap();
    assert!(!run.status.success());
    assert!(!output.exists());
}

#[test]
fn cli_discovers_nested_series_and_loads_the_selected_one() {
    let dir = tempfile::tempdir().unwrap();
    let first = dir.path().join("study/series-a");
    let second = dir.path().join("study/series-b");
    fs::create_dir_all(&first).unwrap();
    fs::create_dir_all(&second).unwrap();
    let tag = [0x20, 0, 0x0e, 0, b'U', b'I', 8, 0];
    for (index, image) in demo::demo_images().iter().enumerate() {
        fs::write(first.join(format!("{index:03}.dcm")), image).unwrap();
        let mut other = image.clone();
        let offset = other.windows(tag.len()).position(|v| v == tag).unwrap() + tag.len();
        assert_eq!(&other[offset..offset + 7], b"1.2.3.4");
        other[offset + 6] = b'5';
        fs::write(second.join(format!("{index:03}.dcm")), other).unwrap();
    }
    #[cfg(unix)]
    std::os::unix::fs::symlink(&first, dir.path().join("linked-series")).unwrap();
    let list = Command::new(env!("CARGO_BIN_EXE_hemo-viewer"))
        .arg("--list")
        .arg(dir.path())
        .output()
        .unwrap();
    assert!(
        list.status.success(),
        "{}",
        String::from_utf8_lossy(&list.stderr)
    );
    let listing = String::from_utf8(list.stdout).unwrap();
    assert!(!listing.contains("ViewerCanary"));
    assert!(!listing.contains("1.2.3.4"));
    let lines: Vec<_> = listing.lines().skip(1).collect();
    assert_eq!(lines.len(), 2);
    let codes: Vec<_> = lines
        .iter()
        .map(|line| {
            let parts: Vec<_> = line.split_whitespace().collect();
            assert_eq!(&parts[1..], &["CT", "24", "32x32", "-", "-", "-", "-"]);
            parts[0]
        })
        .collect();
    assert_ne!(codes[0], codes[1]);
    for (index, code) in codes.iter().enumerate() {
        let output = dir.path().join(format!("viewer-{index}.html"));
        let run = Command::new(env!("CARGO_BIN_EXE_hemo-viewer"))
            .args(["--series", code, "--output"])
            .arg(&output)
            .arg(dir.path())
            .output()
            .unwrap();
        assert!(
            run.status.success(),
            "{}",
            String::from_utf8_lossy(&run.stderr)
        );
        let html = fs::read_to_string(output).unwrap();
        assert_eq!(
            payload(&html)["dimensions"],
            serde_json::json!([32, 32, 24])
        );
        let nrrd = dir.path().join(format!("volume-{index}.nrrd"));
        let run = Command::new(env!("CARGO_BIN_EXE_hemo-viewer"))
            .args(["--series", code, "--export-nrrd", "--output"])
            .arg(&nrrd)
            .arg(dir.path())
            .output()
            .unwrap();
        assert!(
            run.status.success(),
            "{}",
            String::from_utf8_lossy(&run.stderr)
        );
        let volume = fs::read(nrrd).unwrap();
        assert!(volume.starts_with(b"NRRD0005\n"));
    }
    let missing = dir.path().join("missing.html");
    let run = Command::new(env!("CARGO_BIN_EXE_hemo-viewer"))
        .args(["--series", "0000000000000000", "--output"])
        .arg(&missing)
        .arg(dir.path())
        .output()
        .unwrap();
    assert!(!run.status.success());
    assert!(!missing.exists());
}
