use sha2::{Digest, Sha256};
use std::{fs, path::Path, process::Command};

fn mesh(input: &Path, stride: &str, output: &Path) -> std::process::Output {
    Command::new(env!("CARGO_BIN_EXE_hemo-viewer"))
        .args(["mesh-mask", "--segmentation"])
        .arg(input)
        .args(["--stride", stride, "--output"])
        .arg(output)
        .output()
        .unwrap()
}
fn fixture(dir: &Path, data: &[u8]) {
    fixture_dims(dir, [2, 2, 2], data);
}
fn fixture_dims(dir: &Path, dims: [usize; 3], data: &[u8]) {
    assert_eq!(data.len(), dims.iter().product::<usize>());
    fs::create_dir(dir).unwrap();
    let mut raw = format!("NRRD0005\ntype: uchar\ndimension: 3\nspace: left-posterior-superior\nsizes: {} {} {}\nspace directions: (2,0.1,0) (0,1,0) (0,0,3)\nkinds: domain domain domain\nspace units: \"mm\" \"mm\" \"mm\"\nencoding: raw\nspace origin: (10,20,30)\n\n", dims[0], dims[1], dims[2]).into_bytes();
    raw.extend_from_slice(data);
    fs::write(dir.join("mask.nrrd"), &raw).unwrap();
    let receipt = serde_json::json!({"schema":"heart-seeded-segmentation-result-v1","mask":{"file":"mask.nrrd","sha256":format!("{:x}",Sha256::digest(&raw)),"dimensions":dims,"origin_lps_m":[0.01,0.02,0.03]},"input":{"axes_m":[[0.002,0.0001,0.0],[0.0,0.001,0.0],[0.0,0.0,0.003]],"content_set_sha256":"0000000000000000000000000000000000000000000000000000000000000000"},"selected_voxels":data.iter().filter(|&&b|b==1).count()});
    fs::write(
        dir.join("segmentation.json"),
        serde_json::to_vec(&receipt).unwrap(),
    )
    .unwrap();
}

#[test]
fn partial_edge_blocks_keep_real_grid_bounds_and_volume() {
    let d = tempfile::tempdir().unwrap();
    let mask = d.path().join("odd-mask");
    // The last two of the four x-edge voxels are background; the partial
    // block is exactly half full and must be retained under the tie rule.
    fixture_dims(&mask, [3, 2, 2], &[1, 1, 1, 1, 1, 1, 1, 1, 0, 1, 1, 0]);
    let out = d.path().join("mesh");
    let result = mesh(&mask, "2", &out);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let info: serde_json::Value =
        serde_json::from_slice(&fs::read(out.join("mesh.json")).unwrap()).unwrap();
    assert_eq!(info["retained_blocks"], 2);
    assert_eq!(info["retained_block_voxel_volume"], 12);
    assert_eq!(info["vertices"], 12);
    assert_eq!(info["tetrahedra"], 12);
    assert!((info["original_foreground_volume_m3"].as_f64().unwrap() - 60e-9).abs() < 1e-20);
    assert!((info["block_foreground_volume_m3"].as_f64().unwrap() - 72e-9).abs() < 1e-20);
    assert!((info["tetrahedral_volume_m3"].as_f64().unwrap() - 72e-9).abs() < 1e-20);
    assert!((info["block_volume_change_fraction"].as_f64().unwrap() - 0.2).abs() < 1e-14);
    let imported = hemo_io::vtu::read_tetrahedral(
        &fs::read(out.join("mesh.vtu")).unwrap(),
        &[],
        Default::default(),
        || false,
    )
    .unwrap();
    let max_x = imported
        .positions_source_units()
        .iter()
        .map(|p| p[0])
        .fold(f64::NEG_INFINITY, f64::max);
    assert!((max_x - 0.015).abs() < 1e-14); // center at x=2, plus half a voxel
}

#[test]
fn partial_blocks_work_on_each_grid_axis() {
    let d = tempfile::tempdir().unwrap();
    for (i, dims) in [[3, 2, 2], [2, 3, 2], [2, 2, 3]].into_iter().enumerate() {
        let mask = d.path().join(format!("mask-{i}"));
        fixture_dims(&mask, dims, &[1; 12]);
        let out = d.path().join(format!("mesh-{i}"));
        let result = mesh(&mask, "2", &out);
        assert!(
            result.status.success(),
            "{}",
            String::from_utf8_lossy(&result.stderr)
        );
        let info: serde_json::Value =
            serde_json::from_slice(&fs::read(out.join("mesh.json")).unwrap()).unwrap();
        assert_eq!(info["retained_block_voxel_volume"], 12);
        assert!((info["tetrahedral_volume_m3"].as_f64().unwrap() - 72e-9).abs() < 1e-20);
    }
}

#[test]
fn voxel_blocks_preserve_affine_volume_and_reject_changed_or_nonmanifold_inputs() {
    let d = tempfile::tempdir().unwrap();
    let mask = d.path().join("mask");
    fixture(&mask, &[1; 8]);
    let out = d.path().join("mesh");
    let result = mesh(&mask, "1", &out);
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let info: serde_json::Value =
        serde_json::from_slice(&fs::read(out.join("mesh.json")).unwrap()).unwrap();
    assert_eq!(info["vertices"], 27);
    assert_eq!(info["tetrahedra"], 48);
    assert_eq!(info["retained_blocks"], 8);
    assert!((info["tetrahedral_volume_m3"].as_f64().unwrap() - 48e-9).abs() < 1e-20);
    let data = fs::read(out.join("mesh.vtu")).unwrap();
    assert_eq!(info["mesh_sha256"], format!("{:x}", Sha256::digest(&data)));
    let imported = hemo_io::vtu::read_tetrahedral(&data, &[], Default::default(), || false)
        .unwrap()
        .into_si(1.0, Default::default(), || false)
        .unwrap();
    assert_eq!(imported.mesh.vertices_m().len(), 27);
    assert_eq!(imported.mesh.cells().len(), 48);
    let p = imported.mesh.vertices_m()[0];
    assert!((p.x - 0.009).abs() < 1e-14);
    assert!((p.y - 0.01945).abs() < 1e-14);
    assert!((p.z - 0.0285).abs() < 1e-14);
    let coarse = d.path().join("coarse");
    assert!(mesh(&mask, "2", &coarse).status.success());
    let coarse_info: serde_json::Value =
        serde_json::from_slice(&fs::read(coarse.join("mesh.json")).unwrap()).unwrap();
    assert_eq!(coarse_info["retained_blocks"], 1);
    assert_eq!(coarse_info["vertices"], 8);
    assert_eq!(coarse_info["tetrahedra"], 6);
    assert!(
        (coarse_info["block_volume_change_fraction"]
            .as_f64()
            .unwrap())
        .abs()
            < 1e-14
    );
    let bad = d.path().join("bad");
    assert!(!mesh(&mask, "3", &bad).status.success());
    assert!(!bad.exists());
    let tie = d.path().join("tie");
    fixture(&tie, &[1, 1, 1, 1, 0, 0, 0, 0]);
    let tie_result = d.path().join("tie-result");
    assert!(mesh(&tie, "2", &tie_result).status.success());
    let tie_info: serde_json::Value =
        serde_json::from_slice(&fs::read(tie_result.join("mesh.json")).unwrap()).unwrap();
    assert_eq!(tie_info["retained_blocks"], 1);
    assert!((tie_info["block_volume_change_fraction"].as_f64().unwrap() - 1.0).abs() < 1e-14);
    let reflected = d.path().join("reflected");
    fixture(&reflected, &[1; 8]);
    let bytes = fs::read(reflected.join("mask.nrrd")).unwrap();
    let marker = b"(2,0.1,0)";
    let position = bytes
        .windows(marker.len())
        .position(|v| v == marker)
        .unwrap();
    let mut changed = bytes[..position].to_vec();
    changed.extend_from_slice(b"(-2,0.1,0)");
    changed.extend_from_slice(&bytes[position + marker.len()..]);
    fs::write(reflected.join("mask.nrrd"), &changed).unwrap();
    let receipt_path = reflected.join("segmentation.json");
    let mut receipt: serde_json::Value =
        serde_json::from_slice(&fs::read(&receipt_path).unwrap()).unwrap();
    receipt["mask"]["sha256"] = serde_json::json!(format!("{:x}", Sha256::digest(&changed)));
    receipt["input"]["axes_m"][0][0] = serde_json::json!(-0.002);
    fs::write(&receipt_path, serde_json::to_vec(&receipt).unwrap()).unwrap();
    let reflected_output = d.path().join("reflected-output");
    assert!(mesh(&reflected, "2", &reflected_output).status.success());
    let reflected_mesh = hemo_io::vtu::read_tetrahedral(
        &fs::read(reflected_output.join("mesh.vtu")).unwrap(),
        &[],
        Default::default(),
        || false,
    )
    .unwrap();
    for cell in reflected_mesh.cells() {
        let p = cell.map(|id| {
            let q = reflected_mesh.positions_source_units()[id as usize];
            hemo_geom::Point3::new(q[0], q[1], q[2])
        });
        assert!((p[1] - p[0]).dot(&(p[2] - p[0]).cross(&(p[3] - p[0]))) > 0.0);
    }
    fs::write(mask.join("mask.nrrd"), b"tampered").unwrap();
    assert!(!mesh(&mask, "1", &bad).status.success());
    assert!(!bad.exists());
    let diagonal = d.path().join("diagonal");
    fixture(&diagonal, &[1, 0, 0, 0, 0, 0, 0, 1]);
    assert!(!mesh(&diagonal, "1", &bad).status.success());
    assert!(!bad.exists());
}
