use hemo_geom::HalfEdgeMesh;
use hemo_io::{
    BufferMeshParser, GeometryUnits, Limits, MeshFormat, MeshParser, ParseOptions,
    dicom::{DicomSeriesParser, NativeDicomParser},
};
use sha2::{Digest, Sha256};
use std::{fs, process::Command};

#[test]
fn demo_dicom_to_mask_and_surface_preserves_geometry_and_source_identity() {
    let dir = tempfile::tempdir().unwrap();
    let config = dir.path().join("config.json");
    let mut settings = serde_json::json!({"schema":"heart-seeded-segmentation-v1","roi_min":[1,2,1],"roi_max":[30,29,22],"seed":[16,16,12],"threshold_low":200,"threshold_high":300,"max_selected_voxels":10000});
    fs::write(&config, serde_json::to_vec(&settings).unwrap()).unwrap();
    let output = dir.path().join("demo-output");
    let run = |out: &std::path::Path| {
        Command::new(env!("CARGO_BIN_EXE_hemo-viewer"))
            .args(["segment", "--demo", "--config"])
            .arg(&config)
            .arg("--output")
            .arg(out)
            .output()
            .unwrap()
    };
    let result = run(&output);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let report: serde_json::Value =
        serde_json::from_slice(&fs::read(output.join("segmentation.json")).unwrap()).unwrap();
    let images = hemo_viewer::demo::demo_images();
    let refs: Vec<_> = images.iter().map(Vec::as_slice).collect();
    let volume = NativeDicomParser
        .parse_series(&refs, Limits::default())
        .unwrap();
    assert_eq!(
        report["input"]["max_slice_origin_fit_error_m"].as_f64(),
        volume.max_slice_origin_fit_error_m()
    );
    let nrrd = fs::read(output.join("mask.nrrd")).unwrap();
    let nrrd_end = nrrd.windows(2).position(|s| s == b"\n\n").unwrap() + 2;
    let header = std::str::from_utf8(&nrrd[..nrrd_end]).unwrap();
    assert!(header.contains("type: uchar\n"));
    assert!(header.contains("sizes: 30 28 22\n"));
    assert!(header.contains("space: left-posterior-superior\n"));
    let origin = header
        .lines()
        .find_map(|l| l.strip_prefix("space origin: "))
        .unwrap()
        .trim_matches(['(', ')'])
        .split(',')
        .map(|x| x.parse::<f64>().unwrap())
        .collect::<Vec<_>>();
    assert_eq!(origin, vec![1., 2., 1.]);
    let mut expected = Vec::new();
    for z in 1..=22 {
        for y in 2..=29 {
            for x in 1..=30 {
                expected.push(u8::from(volume.voxels()[x + 32 * (y + 32 * z)] == 250.));
            }
        }
    }
    assert_eq!(&nrrd[nrrd_end..], expected);
    assert_eq!(
        report["selected_voxels"].as_u64().unwrap(),
        expected.iter().map(|&x| u64::from(x)).sum::<u64>()
    );
    assert_eq!(
        report["mask"]["sha256"],
        format!("{:x}", Sha256::digest(&nrrd))
    );
    let vtp = fs::read(output.join("surface.vtp")).unwrap();
    assert_eq!(
        report["surface"]["sha256"],
        format!("{:x}", Sha256::digest(&vtp))
    );
    let mesh = BufferMeshParser
        .parse(
            MeshFormat::Vtp,
            &vtp,
            ParseOptions {
                units: GeometryUnits::Metres,
                limits: Limits::default(),
            },
        )
        .unwrap();
    assert!(HalfEdgeMesh::new(mesh).unwrap().is_closed());
    assert!(
        !vtp.windows(b"ViewerCanary".len())
            .any(|w| w == b"ViewerCanary")
    );
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        assert_eq!(
            fs::metadata(&output).unwrap().permissions().mode() & 0o777,
            0o700
        );
        assert_eq!(
            fs::metadata(output.join("mask.nrrd"))
                .unwrap()
                .permissions()
                .mode()
                & 0o777,
            0o600
        );
    }
    assert!(!run(&output).status.success());

    let input = dir.path().join("source");
    fs::create_dir(&input).unwrap();
    for (i, image) in images.iter().rev().enumerate() {
        fs::write(input.join(format!("{i}.dcm")), image).unwrap();
    }
    let listed = Command::new(env!("CARGO_BIN_EXE_hemo-viewer"))
        .arg("--list")
        .arg(&input)
        .output()
        .unwrap();
    assert!(listed.status.success());
    let text = String::from_utf8(listed.stdout).unwrap();
    let code = text
        .lines()
        .nth(1)
        .unwrap()
        .split_whitespace()
        .next()
        .unwrap();
    let selected = dir.path().join("selected-output");
    let chosen = Command::new(env!("CARGO_BIN_EXE_hemo-viewer"))
        .args(["segment", "--input"])
        .arg(&input)
        .arg("--series")
        .arg(code)
        .arg("--config")
        .arg(&config)
        .arg("--output")
        .arg(&selected)
        .output()
        .unwrap();
    assert!(
        chosen.status.success(),
        "{}",
        String::from_utf8_lossy(&chosen.stderr)
    );
    let second: serde_json::Value =
        serde_json::from_slice(&fs::read(selected.join("segmentation.json")).unwrap()).unwrap();
    assert_eq!(
        report["input"]["content_set_sha256"],
        second["input"]["content_set_sha256"]
    );
    assert_eq!(report["surface"]["sha256"], second["surface"]["sha256"]);
    assert_eq!(report["mask"]["sha256"], second["mask"]["sha256"]);

    settings["roi_min"] = serde_json::json!([5, 5, 3]);
    settings["roi_max"] = serde_json::json!([26, 26, 20]);
    settings["max_selected_voxels"] = serde_json::json!(8000);
    fs::write(&config, serde_json::to_vec(&settings).unwrap()).unwrap();
    let bad = dir.path().join("bad");
    let rejected = run(&bad);
    assert!(!rejected.status.success());
    assert!(String::from_utf8_lossy(&rejected.stderr).contains("touches ROI boundary"));
    assert!(!bad.exists());
    fs::write(&config, vec![b' '; 65_537]).unwrap();
    let oversized = run(&bad);
    assert!(!oversized.status.success());
    assert!(String::from_utf8_lossy(&oversized.stderr).contains("config size limit"));
    assert!(!bad.exists());
}

#[test]
fn tilted_dicom_keeps_mask_and_surface_in_the_same_patient_frame() {
    let dir = tempfile::tempdir().unwrap();
    let config = dir.path().join("config.json");
    fs::write(&config,br#"{"schema":"heart-seeded-segmentation-v1","roi_min":[1,2,1],"roi_max":[30,29,22],"seed":[16,16,12],"threshold_low":200,"threshold_high":300,"max_selected_voxels":10000}"#).unwrap();
    let reference = dir.path().join("reference");
    let run = Command::new(env!("CARGO_BIN_EXE_hemo-viewer"))
        .args(["segment", "--demo", "--config"])
        .arg(&config)
        .arg("--output")
        .arg(&reference)
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let input = dir.path().join("tilted");
    fs::create_dir(&input).unwrap();
    for (z, mut image) in hemo_viewer::demo::demo_images().into_iter().enumerate() {
        let tag = [0x20, 0, 0x32, 0, b'D', b'S'];
        let pos = image.windows(tag.len()).position(|w| w == tag).unwrap();
        let size = u16::from_le_bytes([image[pos + 6], image[pos + 7]]) as usize;
        let mut val = format!("{z}\\0\\{z}").into_bytes();
        if val.len() % 2 != 0 {
            val.push(b' ');
        }
        image[pos + 6..pos + 8].copy_from_slice(&(val.len() as u16).to_le_bytes());
        image.splice(pos + 8..pos + 8 + size, val);
        fs::write(input.join(format!("{z:03}.dcm")), image).unwrap();
    }
    let listing = Command::new(env!("CARGO_BIN_EXE_hemo-viewer"))
        .arg("--list")
        .arg(&input)
        .output()
        .unwrap();
    assert!(listing.status.success());
    let listed = String::from_utf8(listing.stdout).unwrap();
    let code = listed
        .lines()
        .nth(1)
        .unwrap()
        .split_whitespace()
        .next()
        .unwrap();
    let output = dir.path().join("output");
    let run = Command::new(env!("CARGO_BIN_EXE_hemo-viewer"))
        .args(["segment", "--input"])
        .arg(&input)
        .arg("--series")
        .arg(code)
        .arg("--config")
        .arg(&config)
        .arg("--output")
        .arg(&output)
        .output()
        .unwrap();
    assert!(
        run.status.success(),
        "{}",
        String::from_utf8_lossy(&run.stderr)
    );
    let mask = fs::read(output.join("mask.nrrd")).unwrap();
    let end = mask.windows(2).position(|x| x == b"\n\n").unwrap() + 2;
    let header = std::str::from_utf8(&mask[..end]).unwrap();
    let parse_vec = |s: &str| {
        s.trim_matches(['(', ')'])
            .split(',')
            .map(|x| x.parse::<f64>().unwrap())
            .collect::<Vec<_>>()
    };
    let origin = parse_vec(
        header
            .lines()
            .find_map(|l| l.strip_prefix("space origin: "))
            .unwrap(),
    );
    assert_eq!(origin, vec![2., 2., 1.]);
    let axes = header
        .lines()
        .find_map(|l| l.strip_prefix("space directions: "))
        .unwrap()
        .split_whitespace()
        .map(parse_vec)
        .collect::<Vec<_>>();
    assert_eq!(
        axes,
        vec![vec![1., 0., 0.], vec![0., 1., 0.], vec![1., 0., 1.]]
    );
    let other = fs::read(reference.join("mask.nrrd")).unwrap();
    let other_end = other.windows(2).position(|x| x == b"\n\n").unwrap() + 2;
    assert_eq!(&mask[end..], &other[other_end..]);
    let load = |p: &std::path::Path| {
        BufferMeshParser
            .parse(
                MeshFormat::Vtp,
                &fs::read(p).unwrap(),
                ParseOptions {
                    units: GeometryUnits::Metres,
                    limits: Limits::default(),
                },
            )
            .unwrap()
    };
    let a = load(&reference.join("surface.vtp"));
    let b = load(&output.join("surface.vtp"));
    assert_eq!(a.vertices().len(), b.vertices().len());
    for (a, b) in a.vertices().iter().zip(b.vertices()) {
        assert!(
            (b.x - a.x - a.z).abs() < 1e-12
                && (b.y - a.y).abs() < 1e-12
                && (b.z - a.z).abs() < 1e-12
        );
    }
}
