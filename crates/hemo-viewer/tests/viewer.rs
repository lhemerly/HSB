#[path = "../examples/demo.rs"]
#[allow(dead_code)]
mod demo;

use base64::{Engine, engine::general_purpose::STANDARD};
use hemo_io::Limits;
use std::{fs, process::Command};

fn payload(html: &str) -> serde_json::Value {
    let marker = "<script type=\"application/json\" id=\"volume-data\">";
    let start = html.find(marker).unwrap() + marker.len();
    let end = start + html[start..].find("</script>").unwrap();
    serde_json::from_str(&html[start..end]).unwrap()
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
    assert!(html.contains("not for diagnosis or treatment"));
    let data = payload(&html);
    assert_eq!(data["dimensions"], serde_json::json!([32, 32, 24]));
    assert_eq!(data["modality"], "CT");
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
    assert_eq!(b["spatial_geometry_known"], false);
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
