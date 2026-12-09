//! Minimal deterministic classic Part 10 fixtures exercise spatial ordering,
//! patient coordinates, series selection and source-registered label import.
use flate2::{Compression, write::GzEncoder};
use hemo_io::dicom_workflow::{SeriesGrid, read_labels, read_series};
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{
    fs,
    io::Write,
    path::{Path, PathBuf},
    sync::atomic::{AtomicUsize, Ordering},
};

struct Temp(PathBuf);
impl Temp {
    fn new() -> Self {
        static NEXT: AtomicUsize = AtomicUsize::new(0);
        let path = std::env::temp_dir().join(format!(
            "hemo-io-reconstruction-{}-{}",
            std::process::id(),
            NEXT.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir(&path).unwrap();
        Self(path)
    }
}
impl Drop for Temp {
    fn drop(&mut self) {
        fs::remove_dir_all(&self.0).unwrap();
    }
}

fn tag(out: &mut Vec<u8>, g: u16, e: u16, vr: &[u8; 2], value: &[u8]) {
    let mut value = value.to_vec();
    if value.len() % 2 == 1 {
        value.push(if vr == b"UI" || vr == b"OB" { 0 } else { b' ' })
    }
    out.extend(g.to_le_bytes());
    out.extend(e.to_le_bytes());
    out.extend(vr);
    if vr == b"OB" {
        out.extend([0u8; 2]);
        out.extend((value.len() as u32).to_le_bytes());
    } else {
        out.extend((value.len() as u16).to_le_bytes())
    }
    out.extend(value);
}
fn slice(path: &Path, series: &str, z: i32, sop: &str) {
    let mut b = vec![0; 128];
    b.extend(b"DICM");
    tag(&mut b, 2, 16, b"UI", b"1.2.840.10008.1.2.1");
    for (g, e, vr, value) in [
        (8, 24, b"UI", sop),
        (8, 96, b"CS", "CT"),
        (32, 13, b"UI", "1.2.3"),
        (32, 14, b"UI", series),
        (32, 82, b"UI", "1.2.5"),
        (32, 50, b"DS", &format!("10\\20\\{z}")),
        (32, 55, b"DS", "0\\1\\0\\-1\\0\\0"),
        (40, 4, b"CS", "MONOCHROME2"),
        (40, 48, b"DS", "2\\3"),
        (24, 80, b"DS", "4"),
    ] {
        tag(&mut b, g, e, vr, value.as_bytes())
    }
    for (e, v) in [
        (2, 1u16),
        (16, 2),
        (17, 3),
        (256, 8),
        (257, 8),
        (258, 7),
        (259, 0),
    ] {
        tag(&mut b, 40, e, b"US", &v.to_le_bytes());
    }
    tag(&mut b, 0x7fe0, 16, b"OB", &[0, 1, 2, 3, 4, 5]);
    fs::write(path, b).unwrap()
}
fn make_stack(dir: &Path) -> SeriesGrid {
    slice(&dir.join("a.dcm"), "1.2.4", 34, "1.2.6.2");
    slice(&dir.join("b.dcm"), "1.2.4", 30, "1.2.6.1");
    read_series(dir, None).unwrap()
}

#[test]
fn axes_spacing_order_and_explicit_series() {
    let t = Temp::new();
    let grid = make_stack(&t.0);
    assert_eq!(grid.dimensions, [3, 2, 2]);
    assert_eq!(grid.origin_m, [0.01, 0.02, 0.03]);
    assert_eq!(grid.axes_m[0], [0., 0.003, 0.]);
    assert_eq!(grid.axes_m[1], [-0.002, 0., 0.]);
    assert!((grid.axes_m[2][2] - 0.004).abs() < 1e-12);
    slice(&t.0.join("other.dcm"), "9.8", 0, "9.8.1");
    assert!(read_series(&t.0, None).is_err());
    assert_eq!(
        read_series(&t.0, Some("1.2.4")).unwrap().source_sha256,
        grid.source_sha256
    );
    assert!(read_series(&t.0, Some("0.1")).is_err());
    slice(&t.0.join("repeat.dcm"), "1.2.4", 34, "1.2.6.3");
    assert!(read_series(&t.0, Some("1.2.4")).is_err());
    slice(&t.0.join("repeat.dcm"), "1.2.4", 39, "1.2.6.3");
    assert!(read_series(&t.0, Some("1.2.4")).is_err());
}

fn nrrd(payload: &[u8], origin: &str, encoding: &str) -> Vec<u8> {
    let mut data=format!("NRRD0005\ndimension: 3\ntype: uint8\nsizes: 3 2 2\nspace: right-anterior-superior\nspace origin: ({origin})\nspace directions: (0,-3,0) (2,0,0) (0,0,4)\nencoding: {encoding}\n\n").into_bytes();
    data.extend(payload);
    data
}
fn manifest(grid: &SeriesGrid, nrrd: &[u8]) -> Value {
    json!({"schema":"heart-registered-labelmap-v1","series_uid":grid.series_uid,
    "source_sha256":grid.source_sha256,"labelmap_sha256":format!("{:x}",Sha256::digest(nrrd)),
    "labels":{"3":"fixture structure"},"review_status":"reviewed","provenance":"scripted review of synthetic voxel array"})
}
#[test]
fn registered_labels_check_hashes_voxels_and_ras_affine() {
    let t = Temp::new();
    let grid = make_stack(&t.0);
    let n = t.0.join("label.nrrd");
    let m = t.0.join("manifest.json");
    let voxels = [0, 0, 3, 3, 0, 3, 3, 3, 0, 3, 3, 3];
    let submit = |blob: &[u8], manifest: &Value| {
        fs::write(&n, blob).unwrap();
        fs::write(&m, manifest.to_string()).unwrap();
        read_labels(&grid, &n, &m)
    };
    let raw = nrrd(&voxels, "-10,-20,30", "raw");
    let valid = manifest(&grid, &raw);
    assert_eq!(submit(&raw, &valid).unwrap().voxels, voxels);
    let mut wrong = valid.clone();
    wrong["labels"] = json!({"4":"fixture structure"});
    assert!(submit(&raw, &wrong).is_err());
    wrong = valid.clone();
    wrong["source_sha256"] = json!(["wrong"]);
    assert!(submit(&raw, &wrong).is_err());
    wrong = valid.clone();
    wrong["labelmap_sha256"] = json!("wrong");
    assert!(submit(&raw, &wrong).is_err());
    let shifted = nrrd(&voxels, "-11,-20,30", "raw");
    assert!(submit(&shifted, &manifest(&grid, &shifted)).is_err());
    let mut gzip = GzEncoder::new(Vec::new(), Compression::fast());
    gzip.write_all(&voxels).unwrap();
    let compressed = gzip.finish().unwrap();
    let mut data = nrrd(&compressed, "-10,-20,30", "gzip");
    assert_eq!(
        submit(&data, &manifest(&grid, &data)).unwrap().voxels,
        voxels
    );
    data.push(0);
    assert!(submit(&data, &manifest(&grid, &data)).is_err());
    let short = nrrd(&voxels[..7], "-10,-20,30", "raw");
    assert!(submit(&short, &manifest(&grid, &short)).is_err());
}

#[test]
fn rejects_inconsistent_registration_inputs_and_truncated_pixeldataset() {
    let t = Temp::new();
    make_stack(&t.0);
    let p = t.0.join("a.dcm");
    let original = fs::read(&p).unwrap();
    let mut different_frame = original.clone();
    let idx = different_frame
        .windows(5)
        .position(|b| b == b"1.2.5")
        .unwrap();
    different_frame[idx + 4] = b'9';
    fs::write(&p, different_frame).unwrap();
    assert!(read_series(&t.0, None).is_err());

    let mut different_phase = original.clone();
    tag(&mut different_phase, 32, 256, b"IS", b"2");
    fs::write(&p, different_phase).unwrap();
    assert!(read_series(&t.0, None).is_err());

    let mut oblique = original.clone();
    let idx = oblique
        .windows(12)
        .position(|b| b == b"0\\1\\0\\-1\\0\\0")
        .unwrap();
    oblique[idx] = b'1';
    fs::write(&p, oblique).unwrap();
    assert!(read_series(&t.0, None).is_err());

    fs::write(&p, &original[..original.len() - 1]).unwrap();
    assert!(read_series(&t.0, None).is_err());
}
