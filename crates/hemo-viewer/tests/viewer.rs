#[path = "../examples/demo.rs"]
#[allow(dead_code)]
mod demo;

use base64::{Engine, engine::general_purpose::STANDARD};
use hemo_io::Limits;
use std::{fs, process::Command};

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
    let start = html
        .find("<script type=\"application/json\" id=\"volume-data\">")
        .unwrap()
        + "<script type=\"application/json\" id=\"volume-data\">".len();
    let end = start + html[start..].find("</script>").unwrap();
    let data: serde_json::Value = serde_json::from_str(&html[start..end]).unwrap();
    assert_eq!(data["dimensions"], serde_json::json!([32, 32, 24]));
    assert_eq!(data["modality"], "CT");
    let pixels = STANDARD
        .decode(data["pixels_f32_le_base64"].as_str().unwrap())
        .unwrap();
    assert_eq!(pixels.len(), 32 * 32 * 24 * 4);
    let voxel = |x: usize, y: usize, z: usize| {
        let i = 4 * (x + 32 * (y + 32 * z));
        f32::from_le_bytes(pixels[i..i + 4].try_into().unwrap())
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
