use flate2::{Compression, write::GzEncoder};
use hemo_geom::HalfEdgeMesh;
use hemo_io::{
    BufferMeshParser, GeometryUnits, Limits, MeshFormat, MeshParser, ParseOptions,
    dicom::{DicomSeriesParser, NativeDicomParser},
};
use sha2::{Digest, Sha256};
use std::{fs, io::Write, process::Command};

fn input_values() -> Vec<u16> {
    let images = hemo_viewer::demo::demo_images();
    let refs: Vec<_> = images.iter().map(Vec::as_slice).collect();
    let volume = NativeDicomParser
        .parse_series(&refs, Limits::default())
        .unwrap();
    volume
        .voxels()
        .iter()
        .enumerate()
        .map(|(i, &x)| {
            if x == 250. {
                2
            } else if i == 0 {
                7
            } else {
                0
            }
        })
        .collect()
}

fn gzip_ras(values: &[u16], shift_mm: f64) -> Vec<u8> {
    let header = format!(
        "NRRD0005\ntype: unsigned short\ndimension: 3\nspace: right-anterior-superior\nsizes: 32 32 24\nspace directions: (-1,0,0) (0,-1,0) (0,0,1)\nspace units: \"mm\" \"mm\" \"mm\"\nkinds: domain domain domain\nendian: big\nencoding: gzip\nspace origin: ({shift_mm},0,0)\n\n"
    );
    let mut compressor = GzEncoder::new(Vec::new(), Compression::default());
    for v in values {
        compressor.write_all(&v.to_be_bytes()).unwrap();
    }
    let mut bytes = header.into_bytes();
    bytes.extend(compressor.finish().unwrap());
    bytes
}

#[test]
fn imports_gzip_ras_labelmap_and_rejects_misalignment_or_boundary_labels() {
    let dir = tempfile::tempdir().unwrap();
    let labels = dir.path().join("labels.nrrd");
    let values = input_values();
    let source = gzip_ras(&values, 0.0);
    fs::write(&labels, &source).unwrap();
    let listing = Command::new(env!("CARGO_BIN_EXE_hemo-viewer"))
        .arg("list-labels")
        .arg(&labels)
        .args(["--labelmap-scale-to-m", "0.001"])
        .output()
        .unwrap();
    assert!(listing.status.success());
    let text = String::from_utf8(listing.stdout).unwrap();
    assert!(
        text.lines()
            .any(|line| line.split_whitespace().collect::<Vec<_>>() == ["2", "4184"])
    );
    let run = |dest: &std::path::Path, label: &str, scale: &str| {
        Command::new(env!("CARGO_BIN_EXE_hemo-viewer"))
            .args(["import-labelmap", "--demo", "--labelmap"])
            .arg(&labels)
            .args(["--label", label, "--labelmap-scale-to-m", scale, "--output"])
            .arg(dest)
            .output()
            .unwrap()
    };
    let out = dir.path().join("result");
    let result = run(&out, "2", "0.001");
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(out.join("import.json")).unwrap()).unwrap();
    assert_eq!(report["label"], 2);
    assert!(
        report["input"]["max_slice_origin_fit_error_m"]
            .as_f64()
            .is_some()
    );
    assert_eq!(report["selected_voxels"], 4184);
    assert_eq!(
        report["labelmap_sha256"],
        format!("{:x}", Sha256::digest(&source))
    );
    assert_eq!(report["geometry_max_corner_component_error_m"], 0.0);
    let lo: Vec<usize> = serde_json::from_value(report["roi_min"].clone()).unwrap();
    let hi: Vec<usize> = serde_json::from_value(report["roi_max_inclusive"].clone()).unwrap();
    let data = fs::read(out.join("mask.nrrd")).unwrap();
    let offset = data.windows(2).position(|x| x == b"\n\n").unwrap() + 2;
    let mut expected = Vec::new();
    for z in lo[2]..=hi[2] {
        for y in lo[1]..=hi[1] {
            for x in lo[0]..=hi[0] {
                expected.push(u8::from(values[x + 32 * (y + 32 * z)] == 2));
            }
        }
    }
    assert_eq!(&data[offset..], expected);
    let mesh = BufferMeshParser
        .parse(
            MeshFormat::Vtp,
            &fs::read(out.join("surface.vtp")).unwrap(),
            ParseOptions {
                units: GeometryUnits::Metres,
                limits: Limits::default(),
            },
        )
        .unwrap();
    assert!(HalfEdgeMesh::new(mesh).unwrap().is_closed());
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        assert_eq!(
            fs::metadata(&out).unwrap().permissions().mode() & 0o777,
            0o700
        );
        assert_eq!(
            fs::metadata(out.join("import.json"))
                .unwrap()
                .permissions()
                .mode()
                & 0o777,
            0o600
        );
    }
    assert!(!run(&out, "2", "0.001").status.success());
    let bad = dir.path().join("bad");
    fs::write(&labels, gzip_ras(&values, 2.0)).unwrap();
    let invalid = run(&bad, "2", "0.001");
    assert!(!invalid.status.success());
    assert!(String::from_utf8_lossy(&invalid.stderr).contains("geometry differs"));
    assert!(!bad.exists());
    fs::write(&labels, &source).unwrap();
    assert!(!run(&bad, "2", "1").status.success());
    assert!(!bad.exists());
    let boundary = run(&bad, "7", "0.001");
    assert!(!boundary.status.success());
    assert!(String::from_utf8_lossy(&boundary.stderr).contains("touches image boundary"));
    assert!(!bad.exists());
    assert!(!run(&bad, "3", "0.001").status.success());
    assert!(!bad.exists());
    fs::write(&labels, &source[..source.len() - 4]).unwrap();
    assert!(!run(&bad, "2", "0.001").status.success());
    assert!(!bad.exists());
}

#[test]
fn rejects_four_dimensional_and_slicer_segmentation_metadata() {
    let dir = tempfile::tempdir().unwrap();
    let labels = dir.path().join("labels.nrrd");
    let out = dir.path().join("out");
    let run = || {
        Command::new(env!("CARGO_BIN_EXE_hemo-viewer"))
            .args(["import-labelmap", "--demo", "--labelmap"])
            .arg(&labels)
            .args(["--label", "1", "--labelmap-scale-to-m", "0.001", "--output"])
            .arg(&out)
            .output()
            .unwrap()
    };
    fs::write(&labels, b"NRRD0005\ndimension: 4\n\n").unwrap();
    assert!(!run().status.success());
    fs::write(
        &labels,
        b"NRRD0005\nSegmentation_ReferenceImageExtentOffset:=1 2 3\ndimension: 3\n\n",
    )
    .unwrap();
    assert!(!run().status.success());
    fs::write(
        &labels,
        b"NRRD0005\ndimension: 3\ndata file: external.raw\n\n",
    )
    .unwrap();
    assert!(!run().status.success());
    assert!(!out.exists());
}

#[test]
fn imports_raw_lps_with_crlf_and_an_explicit_unlabeled_unit_scale() {
    let dir = tempfile::tempdir().unwrap();
    let labels = dir.path().join("labels.nrrd");
    let out = dir.path().join("out");
    let mut file=b"NRRD0005\r\ntype: uchar\r\ndimension: 3\r\nspace: left-posterior-superior\r\nsizes: 32 32 24\r\nspace directions: (1, 0, 0) (0, 1, 0) (0, 0, 1)\r\nencoding: raw\r\nspace origin: (0, 0, 0)\r\n\r\n".to_vec();
    file.extend(
        input_values()
            .iter()
            .map(|v| if *v == 2 { 10u8 } else { 0u8 }),
    );
    fs::write(&labels, file).unwrap();
    let run = Command::new(env!("CARGO_BIN_EXE_hemo-viewer"))
        .args(["import-labelmap", "--demo", "--labelmap"])
        .arg(&labels)
        .args([
            "--label",
            "10",
            "--labelmap-scale-to-m",
            "0.001",
            "--output",
        ])
        .arg(&out)
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(out.join("import.json")).unwrap()).unwrap();
    assert_eq!(report["selected_voxels"], 4184);
}

#[test]
fn imports_a_labelmap_on_a_tilted_dicom_grid_without_losing_shear() {
    let dir = tempfile::tempdir().unwrap();
    let input = dir.path().join("dicom");
    fs::create_dir(&input).unwrap();
    for (z, mut image) in hemo_viewer::demo::demo_images().into_iter().enumerate() {
        let tag = [0x20, 0, 0x32, 0, b'D', b'S'];
        let pos = image.windows(tag.len()).position(|v| v == tag).unwrap();
        let len = u16::from_le_bytes([image[pos + 6], image[pos + 7]]) as usize;
        let mut value = format!("{z}\\0\\{z}").into_bytes();
        if value.len() & 1 == 1 {
            value.push(b' ');
        }
        image[pos + 6..pos + 8].copy_from_slice(&(value.len() as u16).to_le_bytes());
        image.splice(pos + 8..pos + 8 + len, value);
        fs::write(input.join(format!("{z:03}.dcm")), image).unwrap();
    }
    let list = Command::new(env!("CARGO_BIN_EXE_hemo-viewer"))
        .arg("--list")
        .arg(&input)
        .output()
        .unwrap();
    assert!(list.status.success());
    let listing = String::from_utf8(list.stdout).unwrap();
    let code = listing
        .lines()
        .nth(1)
        .unwrap()
        .split_whitespace()
        .next()
        .unwrap();
    let header = "NRRD0005\ntype: ushort\ndimension: 3\nspace: left-posterior-superior\nsizes: 32 32 24\nspace directions: (1,0,0) (0,1,0) (1,0,1)\nspace units: \"mm\" \"mm\" \"mm\"\nendian: little\nencoding: raw\nspace origin: (0,0,0)\n\n";
    let mut data = header.as_bytes().to_vec();
    for v in input_values() {
        data.extend_from_slice(&v.to_le_bytes());
    }
    let labels = dir.path().join("labels.nrrd");
    fs::write(&labels, &data).unwrap();
    let out = dir.path().join("out");
    let run = || {
        Command::new(env!("CARGO_BIN_EXE_hemo-viewer"))
            .args(["import-labelmap", "--input"])
            .arg(&input)
            .arg("--series")
            .arg(code)
            .arg("--labelmap")
            .arg(&labels)
            .args(["--label", "2", "--labelmap-scale-to-m", "0.001", "--output"])
            .arg(&out)
            .output()
            .unwrap()
    };
    let result = run();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(out.join("import.json")).unwrap()).unwrap();
    let min: Vec<usize> = serde_json::from_value(report["roi_min"].clone()).unwrap();
    let mask = fs::read(out.join("mask.nrrd")).unwrap();
    let n = mask.windows(2).position(|v| v == b"\n\n").unwrap() + 2;
    let header = std::str::from_utf8(&mask[..n]).unwrap();
    let vector = |s: &str| {
        s.trim_matches(['(', ')'])
            .split(',')
            .map(|x| x.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    let axes = header
        .lines()
        .find_map(|s| s.strip_prefix("space directions: "))
        .unwrap()
        .split_whitespace()
        .map(vector)
        .collect::<Vec<_>>();
    assert_eq!(
        axes,
        vec![vec![1., 0., 0.], vec![0., 1., 0.], vec![1., 0., 1.]]
    );
    let origin = vector(
        header
            .lines()
            .find_map(|s| s.strip_prefix("space origin: "))
            .unwrap(),
    );
    assert_eq!(
        origin,
        vec![(min[0] + min[2]) as f64, min[1] as f64, min[2] as f64]
    );
    let bad = header.replace("(1,0,1)", "(0,0,1)");
    let mut bad_data = bad.into_bytes();
    bad_data.extend_from_slice(&data[header.len()..]);
    fs::write(&labels, bad_data).unwrap();
    let alternate = dir.path().join("bad");
    let rejected = Command::new(env!("CARGO_BIN_EXE_hemo-viewer"))
        .args(["import-labelmap", "--input"])
        .arg(&input)
        .arg("--series")
        .arg(code)
        .arg("--labelmap")
        .arg(&labels)
        .args(["--label", "2", "--labelmap-scale-to-m", "0.001", "--output"])
        .arg(&alternate)
        .output()
        .unwrap();
    assert!(!rejected.status.success());
    assert!(!alternate.exists());
}

#[test]
fn demo_labelmap_is_reusable_and_does_not_overwrite() {
    let dir = tempfile::tempdir().unwrap();
    let labels = dir.path().join("demo.nrrd");
    let output = dir.path().join("import");
    let run = || {
        Command::new(env!("CARGO_BIN_EXE_hemo-viewer"))
            .arg("--demo-labelmap")
            .arg("--output")
            .arg(&labels)
            .output()
            .unwrap()
    };
    assert!(run().status.success());
    assert!(!run().status.success());
    let imported = Command::new(env!("CARGO_BIN_EXE_hemo-viewer"))
        .args(["import-labelmap", "--demo", "--labelmap"])
        .arg(&labels)
        .args(["--label", "1", "--labelmap-scale-to-m", "0.001", "--output"])
        .arg(&output)
        .output()
        .unwrap();
    assert!(
        imported.status.success(),
        "{}",
        String::from_utf8_lossy(&imported.stderr)
    );
    let result: serde_json::Value =
        serde_json::from_slice(&fs::read(output.join("import.json")).unwrap()).unwrap();
    assert_eq!(result["selected_voxels"], 4184);
}
