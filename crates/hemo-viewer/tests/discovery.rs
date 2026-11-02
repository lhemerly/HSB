use hemo_io::{
    Limits,
    dicom::{DicomSeriesParser, NativeDicomParser, TimingPolicy},
};
use hemo_viewer::{demo, discovery};
use std::fs;

fn timed(mut bytes: Vec<u8>, position: Option<&str>, trigger: Option<&str>) -> Vec<u8> {
    // Insert sorted explicit-VR elements into the known synthetic fixture.
    for (tag, vr, value, before) in [
        ([0x18, 0, 0x60, 0x10], b"DS", trigger, [0x20, 0, 0x0e, 0]),
        ([0x20, 0, 0x00, 0x01], b"IS", position, [0x28, 0, 0x02, 0]),
    ] {
        if let Some(value) = value {
            let mut value = value.as_bytes().to_vec();
            if value.len() % 2 != 0 {
                value.push(b' ');
            }
            let mut field = tag.to_vec();
            field.extend_from_slice(vr);
            field.extend_from_slice(&(value.len() as u16).to_le_bytes());
            field.extend(value);
            let offset = bytes.windows(4).position(|w| w == before).unwrap();
            bytes.splice(offset..offset, field);
        }
    }
    bytes
}

fn cardiac(mut bytes: Vec<u8>, rr: &str, count: &str) -> Vec<u8> {
    // The demo is CT; explicitly turn this synthetic timing fixture into MR.
    let modality = bytes.windows(4).position(|w| w == [8, 0, 0x60, 0]).unwrap();
    bytes[modality + 8..modality + 10].copy_from_slice(b"MR");
    for (tag, value) in [([0x18, 0, 0x62, 0x10], rr), ([0x18, 0, 0x90, 0x10], count)] {
        let mut value = value.as_bytes().to_vec();
        if value.len() % 2 != 0 {
            value.push(b' ');
        }
        let mut field = tag.to_vec();
        field.extend_from_slice(b"IS");
        field.extend_from_slice(&(value.len() as u16).to_le_bytes());
        field.extend(value);
        let offset = bytes
            .windows(4)
            .position(|w| w == [0x20, 0, 0x0e, 0])
            .unwrap();
        bytes.splice(offset..offset, field);
    }
    bytes
}

#[test]
fn nominal_cycle_discovery_preserves_timing_and_rechecks_the_selected_policy() {
    let root = tempfile::tempdir().unwrap();
    let images = demo::demo_images();
    for (i, image) in images.into_iter().enumerate() {
        let b = cardiac(
            timed(image, None, Some(if i % 2 == 0 { "975" } else { "1072.5" })),
            if i % 2 == 0 { "1000" } else { "1100" },
            "20",
        );
        fs::write(root.path().join(format!("{i}.dcm")), b).unwrap();
    }
    let exact = discovery::discover(root.path(), Limits::default()).unwrap();
    assert_eq!(exact.len(), 2);
    let policy = TimingPolicy::NominalCardiacCycleBins;
    let groups = discovery::discover_with_policy(root.path(), Limits::default(), policy).unwrap();
    assert_eq!(groups.len(), 1);
    let g = &groups[0];
    assert_eq!(g.files.len(), 24);
    assert_eq!(g.cardiac_phase.unwrap().index, 20);
    assert_eq!(g.trigger_time_range_ms, Some([975., 1072.5]));
    assert_eq!(g.nominal_interval_range_ms, Some([1000., 1100.]));
    assert_eq!(g.trigger_time_ms, None);
    assert!(exact.iter().all(|s| s.code != g.code));
    let raw: Vec<_> = g.files.iter().map(|p| fs::read(p).unwrap()).collect();
    for bytes in &raw {
        assert!(discovery::has_series_code_with_policy(bytes, &g.code, policy).unwrap());
        assert!(!discovery::has_series_code(bytes, &g.code).unwrap());
    }
    let refs: Vec<_> = raw.iter().map(Vec::as_slice).collect();
    assert_eq!(
        NativeDicomParser
            .parse_series_with_timing_policy(&refs, Limits::default(), policy)
            .unwrap()
            .dimensions(),
        [32, 32, 24]
    );
    // A changed cardiac image count must not silently form a second interpretation.
    fs::write(
        root.path().join("changed.dcm"),
        cardiac(
            timed(demo::demo_images()[0].clone(), None, Some("975")),
            "1000",
            "21",
        ),
    )
    .unwrap();
    assert!(discovery::discover_with_policy(root.path(), Limits::default(), policy).is_err());
}

#[test]
fn classic_cine_groups_are_explicit_stable_and_rechecked() {
    let root = tempfile::tempdir().unwrap();
    let images = demo::demo_images();
    let untimed = root.path().join("untimed");
    fs::create_dir(&untimed).unwrap();
    fs::write(untimed.join("a.dcm"), &images[0]).unwrap();
    let old = discovery::discover(&untimed, Limits::default())
        .unwrap()
        .remove(0)
        .code;
    let cine = root.path().join("cine");
    fs::create_dir(&cine).unwrap();
    let mut files = Vec::new();
    for (i, image) in images.into_iter().enumerate() {
        let v = timed(
            image,
            None,
            Some(if i < 12 {
                if i % 2 == 0 { "40" } else { "4e1" }
            } else {
                "80"
            }),
        );
        fs::write(cine.join(format!("{}.dcm", 23 - i)), &v).unwrap();
        files.push(v);
    }
    let groups = discovery::discover(&cine, Limits::default()).unwrap();
    assert_eq!(groups.len(), 2);
    for group in &groups {
        assert_eq!(group.files.len(), 12);
        assert_ne!(group.code, old);
        assert!(group.temporal_position.is_none());
        let raw: Vec<_> = group.files.iter().map(|p| fs::read(p).unwrap()).collect();
        let refs: Vec<_> = raw.iter().map(Vec::as_slice).collect();
        assert_eq!(
            NativeDicomParser
                .parse_series(&refs, Limits::default())
                .unwrap()
                .dimensions(),
            [32, 32, 12]
        );
        for file in &raw {
            assert!(discovery::has_series_code(file, &group.code).unwrap());
        }
        let other = groups.iter().find(|g| g.code != group.code).unwrap();
        assert!(!discovery::has_series_code(&raw[0], &other.code).unwrap());
    }
    assert!(
        NativeDicomParser
            .parse_series(&[&files[0], &files[12]], Limits::default())
            .is_err()
    );
    let again = discovery::discover(&cine, Limits::default()).unwrap();
    assert_eq!(
        groups.iter().map(|s| &s.code).collect::<Vec<_>>(),
        again.iter().map(|s| &s.code).collect::<Vec<_>>()
    );
}

#[test]
fn temporal_position_and_invalid_timing_are_not_silently_ignored() {
    let root = tempfile::tempdir().unwrap();
    let images = demo::demo_images();
    for (i, pos) in ["1", "2"].into_iter().enumerate() {
        fs::write(
            root.path().join(format!("{i}.dcm")),
            timed(images[i].clone(), Some(pos), Some("40")),
        )
        .unwrap();
    }
    let groups = discovery::discover(root.path(), Limits::default()).unwrap();
    assert_eq!(groups.len(), 2);
    assert!(groups.iter().all(|g| g.temporal_position.is_some()));
    for (position, trigger) in [
        (Some("0"), None),
        (None, Some("NaN")),
        (None, Some("1e999")),
    ] {
        let r = tempfile::tempdir().unwrap();
        fs::write(
            r.path().join("bad.dcm"),
            timed(images[0].clone(), position, trigger),
        )
        .unwrap();
        assert!(discovery::discover(r.path(), Limits::default()).is_err());
    }
}

#[test]
#[ignore = "requires the publisher Sunnybrook SC-N-02 DICOM case"]
fn public_sunnybrook_cine_groups_and_pixels() {
    use dicom_object::OpenFileOptions;
    use dicom_pixeldata::PixelDecoder;
    use sha2::{Digest, Sha256};
    let root = std::path::PathBuf::from(
        std::env::var_os("HEART_SUNNYBROOK_CASE").expect("set HEART_SUNNYBROOK_CASE"),
    );
    let output = std::path::PathBuf::from(
        std::env::var_os("HEART_SUNNYBROOK_PIXEL_EVIDENCE")
            .expect("set HEART_SUNNYBROOK_PIXEL_EVIDENCE"),
    );
    let mut files: Vec<_> = fs::read_dir(&root)
        .unwrap()
        .map(|p| p.unwrap().path())
        .filter(|p| p.extension().is_some_and(|e| e == "dcm"))
        .collect();
    files.sort();
    assert_eq!(files.len(), 180);
    let raw: Vec<_> = files.iter().map(|p| fs::read(p).unwrap()).collect();
    let mut hashes: Vec<_> = raw.iter().map(Sha256::digest).collect();
    hashes.sort_unstable();
    let mut hash = Sha256::new();
    hash.update(b"heart-dicom-content-set-v1\0");
    hash.update((hashes.len() as u64).to_le_bytes());
    for h in hashes {
        hash.update(h);
    }
    let source_hash = format!("{:x}", hash.finalize());
    assert_eq!(
        source_hash,
        "7d16bfdf8c1d0aeb45aa9516e71c1b3a6b7cdbff881d8d2c24705a3c011084ca"
    );
    let groups = discovery::discover(&root, Limits::default()).unwrap();
    assert_eq!(groups.len(), 20);
    assert!(groups.iter().all(|g| g.files.len() == 9));
    assert!(
        NativeDicomParser
            .parse_series(
                &raw.iter().map(Vec::as_slice).collect::<Vec<_>>(),
                Limits::default()
            )
            .is_err()
    );
    let group = groups
        .iter()
        .find(|g| g.trigger_time_ms == Some(929.))
        .unwrap();
    let selected: Vec<_> = group.files.iter().map(|p| fs::read(p).unwrap()).collect();
    let volume = NativeDicomParser
        .parse_series(
            &selected.iter().map(Vec::as_slice).collect::<Vec<_>>(),
            Limits::default(),
        )
        .unwrap();
    assert_eq!(volume.dimensions(), [256, 256, 9]);
    let mut objects: Vec<_> = group
        .files
        .iter()
        .map(|p| OpenFileOptions::new().open_file(p).unwrap())
        .collect();
    let iop = objects[0]
        .element_by_name("ImageOrientationPatient")
        .unwrap()
        .to_multi_float64()
        .unwrap();
    let normal = [
        iop[1] * iop[5] - iop[2] * iop[4],
        iop[2] * iop[3] - iop[0] * iop[5],
        iop[0] * iop[4] - iop[1] * iop[3],
    ];
    let projection = |o: &dicom_object::DefaultDicomObject| {
        let p = o
            .element_by_name("ImagePositionPatient")
            .unwrap()
            .to_multi_float64()
            .unwrap();
        p.iter().zip(normal).map(|(a, b)| a * b).sum::<f64>()
    };
    objects.sort_by(|a, b| projection(a).total_cmp(&projection(b)));
    let mut independent = Vec::new();
    for object in &objects {
        independent.extend(object.decode_pixel_data().unwrap().to_vec::<f32>().unwrap());
    }
    assert_eq!(volume.voxels(), independent);
    let mut h = Sha256::new();
    for x in independent {
        h.update(x.to_le_bytes());
    }
    let first = objects[0]
        .element_by_name("ImagePositionPatient")
        .unwrap()
        .to_multi_float64()
        .unwrap();
    let last = objects[8]
        .element_by_name("ImagePositionPatient")
        .unwrap()
        .to_multi_float64()
        .unwrap();
    let spacing = objects[0]
        .element_by_name("PixelSpacing")
        .unwrap()
        .to_multi_float64()
        .unwrap();
    for k in 0..3 {
        assert!((volume.origin_m()[k] - first[k] * 0.001).abs() < 1e-12);
        assert!((volume.voxel_axes_m()[0][k] - iop[k] * spacing[1] * 0.001).abs() < 1e-12);
        assert!((volume.voxel_axes_m()[1][k] - iop[k + 3] * spacing[0] * 0.001).abs() < 1e-12);
        assert!((volume.voxel_axes_m()[2][k] - (last[k] - first[k]) * 0.001 / 8.).abs() < 1e-12);
    }
    let value = serde_json::json!({"schema":"heart-sunnybrook-cine-pixel-check-v1","scope":"public human cine phase discovery and independent DICOM-library pixel/affine agreement; no segmentation, model or clinical validation","source_case":"SC-N-02","content_set_sha256":source_hash,"files":180,"groups":20,"files_per_group":9,"selected_trigger_time_ms":929.,"dimensions":volume.dimensions(),"voxel_count":volume.voxels().len(),"independent_pixel_values_equal":true,"independent_affine_check_pass":true,"voxel_f32_le_sha256":format!("{:x}",h.finalize()),"mixed_phase_stack_rejected":true,"clinical_validation":false});
    let mut out = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(output)
        .unwrap();
    std::io::Write::write_all(
        &mut out,
        serde_json::to_string_pretty(&value).unwrap().as_bytes(),
    )
    .unwrap();
}

#[test]
#[ignore = "requires the publisher Sunnybrook SC-N-03 DICOM case"]
fn public_variable_rr_cine_matches_publisher_phases_and_independent_pixels() {
    use dicom_object::OpenFileOptions;
    use dicom_pixeldata::PixelDecoder;
    use sha2::{Digest, Sha256};
    let root = std::path::PathBuf::from(
        std::env::var_os("HEART_SUNNYBROOK_CASE").expect("set HEART_SUNNYBROOK_CASE"),
    );
    let output = std::path::PathBuf::from(
        std::env::var_os("HEART_SUNNYBROOK_PIXEL_EVIDENCE")
            .expect("set HEART_SUNNYBROOK_PIXEL_EVIDENCE"),
    );
    let mut files: Vec<_> = fs::read_dir(&root)
        .unwrap()
        .map(|p| p.unwrap().path())
        .filter(|p| p.extension().is_some_and(|e| e == "dcm"))
        .collect();
    files.sort();
    assert_eq!(files.len(), 400);
    let raw: Vec<_> = files.iter().map(|p| fs::read(p).unwrap()).collect();
    let mut hashes: Vec<_> = raw.iter().map(Sha256::digest).collect();
    hashes.sort_unstable();
    let mut h = Sha256::new();
    h.update(b"heart-dicom-content-set-v1\0");
    h.update((hashes.len() as u64).to_le_bytes());
    for hash in hashes {
        h.update(hash);
    }
    let source_hash = format!("{:x}", h.finalize());
    assert_eq!(
        source_hash,
        "bc73a22da146a0ad572e7d4b425f979333ff3b3939abac494a9c3708a470f392"
    );
    assert_eq!(
        discovery::discover(&root, Limits::default()).unwrap().len(),
        100
    );
    let policy = TimingPolicy::NominalCardiacCycleBins;
    let groups = discovery::discover_with_policy(&root, Limits::default(), policy).unwrap();
    assert_eq!(groups.len(), 20);
    assert!(
        NativeDicomParser
            .parse_series_with_timing_policy(
                &raw.iter().map(Vec::as_slice).collect::<Vec<_>>(),
                Limits::default(),
                policy
            )
            .is_err()
    );
    let mut phases = Vec::new();
    let mut assigned = 0;
    for (index, g) in groups.iter().enumerate() {
        let phase = g.cardiac_phase.unwrap();
        assert_eq!((phase.index, phase.count), (index as u32 + 1, 20));
        assert_eq!(g.files.len(), 20);
        assert_eq!(g.nominal_interval_range_ms, Some([1034., 1111.]));
        assert!(g.trigger_time_ms.is_none());
        let selected: Vec<_> = g.files.iter().map(|p| fs::read(p).unwrap()).collect();
        let refs: Vec<_> = selected.iter().map(Vec::as_slice).collect();
        assert!(
            NativeDicomParser
                .parse_series(&refs, Limits::default())
                .is_err()
        );
        let volume = NativeDicomParser
            .parse_series_with_timing_policy(&refs, Limits::default(), policy)
            .unwrap();
        assert_eq!(volume.dimensions(), [256, 256, 20]);
        let mut objects: Vec<_> = g
            .files
            .iter()
            .map(|p| {
                let o = OpenFileOptions::new().open_file(p).unwrap();
                let instance = o
                    .element_by_name("InstanceNumber")
                    .unwrap()
                    .to_int::<u32>()
                    .unwrap();
                // Independent publisher getPhase convention in evaluation_code/compare_contours.m.
                assert_eq!((instance - 1) % 20 + 1, phase.index);
                let filename_instance = p
                    .file_stem()
                    .unwrap()
                    .to_str()
                    .unwrap()
                    .rsplit('-')
                    .next()
                    .unwrap()
                    .parse::<u32>()
                    .unwrap();
                assert_eq!(instance, filename_instance);
                assert!(
                    discovery::has_series_code_with_policy(&fs::read(p).unwrap(), &g.code, policy)
                        .unwrap()
                );
                assigned += 1;
                o
            })
            .collect();
        let iop = objects[0]
            .element_by_name("ImageOrientationPatient")
            .unwrap()
            .to_multi_float64()
            .unwrap();
        let normal = [
            iop[1] * iop[5] - iop[2] * iop[4],
            iop[2] * iop[3] - iop[0] * iop[5],
            iop[0] * iop[4] - iop[1] * iop[3],
        ];
        let projection = |o: &dicom_object::DefaultDicomObject| {
            o.element_by_name("ImagePositionPatient")
                .unwrap()
                .to_multi_float64()
                .unwrap()
                .iter()
                .zip(normal)
                .map(|(a, b)| a * b)
                .sum::<f64>()
        };
        objects.sort_by(|a, b| projection(a).total_cmp(&projection(b)));
        let mut independent = Vec::new();
        for o in &objects {
            independent.extend(o.decode_pixel_data().unwrap().to_vec::<f32>().unwrap());
        }
        assert_eq!(volume.voxels(), independent);
        let first = objects[0]
            .element_by_name("ImagePositionPatient")
            .unwrap()
            .to_multi_float64()
            .unwrap();
        let last = objects[19]
            .element_by_name("ImagePositionPatient")
            .unwrap()
            .to_multi_float64()
            .unwrap();
        let spacing = objects[0]
            .element_by_name("PixelSpacing")
            .unwrap()
            .to_multi_float64()
            .unwrap();
        for k in 0..3 {
            assert!((volume.origin_m()[k] - first[k] * 0.001).abs() < 1e-12);
            assert!((volume.voxel_axes_m()[0][k] - iop[k] * spacing[1] * 0.001).abs() < 1e-12);
            assert!((volume.voxel_axes_m()[1][k] - iop[k + 3] * spacing[0] * 0.001).abs() < 1e-12);
            assert!(
                (volume.voxel_axes_m()[2][k] - (last[k] - first[k]) * 0.001 / 19.).abs() < 1e-12
            );
        }
        let mut pixels = Sha256::new();
        for x in independent {
            pixels.update(x.to_le_bytes());
        }
        phases.push(serde_json::json!({"phase":phase.index,"files":20,"dimensions":volume.dimensions(),"trigger_time_range_ms":g.trigger_time_range_ms,"nominal_interval_range_ms":g.nominal_interval_range_ms,"voxel_f32_le_sha256":format!("{:x}",pixels.finalize())}));
        if phase.index == 20
            && let Some(path) = std::env::var_os("HEART_SUNNYBROOK_PHASE_NRRD")
        {
            let mut file = fs::OpenOptions::new()
                .write(true)
                .create_new(true)
                .open(path)
                .unwrap();
            hemo_viewer::nrrd::write_nrrd(&volume, &mut file).unwrap();
        }
    }
    assert_eq!(assigned, 400);
    let value = serde_json::json!({"schema":"heart-sunnybrook-variable-rr-pixels-v1","source_case":"SC-N-03","content_set_sha256":source_hash,"cine_grouping":"nominal_cardiac_cycle_bins","publisher_phase_assignments_matched":400,"independent_pixel_values_compared":20*256*256*20,"independent_pixels_and_affines_pass":true,"default_exact_groups":100,"groups":20,"phases":phases,"clinical_validation":false});
    let mut file = fs::OpenOptions::new()
        .write(true)
        .create_new(true)
        .open(output)
        .unwrap();
    std::io::Write::write_all(
        &mut file,
        serde_json::to_string_pretty(&value).unwrap().as_bytes(),
    )
    .unwrap();
}
