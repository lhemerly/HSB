#![cfg(target_os = "linux")]
use serde_json::{Value, json};
use sha2::{Digest, Sha256};
use std::{fs, path::Path, process::Command};

const SURFACE: &str = r#"<?xml version="1.0"?><VTKFile type="PolyData" version="0.1" byte_order="LittleEndian"><PolyData><Piece NumberOfPoints="4" NumberOfPolys="4" NumberOfVerts="0" NumberOfLines="0" NumberOfStrips="0"><Points><DataArray type="Float64" NumberOfComponents="3" format="ascii">0 0 0 1 0 0 0 1 0 0 0 1</DataArray></Points><Polys><DataArray type="Int32" Name="connectivity" format="ascii">0 2 1 0 1 3 0 3 2 1 2 3</DataArray><DataArray type="Int32" Name="offsets" format="ascii">3 6 9 12</DataArray></Polys></Piece></PolyData></VTKFile>"#;

fn fixture(root: &Path) {
    fs::write(root.join("surface.vtp"), SURFACE).unwrap();
    let report = json!({"schema":"heart-imported-labelmap-result-v1","coordinate_frame":"DICOM BIPED LPS; metres","surface":{"sha256":format!("{:x}",Sha256::digest(SURFACE.as_bytes())),"closed":true}});
    fs::write(root.join("anatomy.json"), report.to_string()).unwrap();
}
fn command(root: &Path, mesher: &Path, output: &Path) -> Command {
    let mut c = Command::new(env!("CARGO_BIN_EXE_hemo-sim"));
    c.arg("mesh-anatomy")
        .arg("--anatomy-report")
        .arg(root.join("anatomy.json"))
        .arg("--surface")
        .arg(root.join("surface.vtp"))
        .arg("--mesher")
        .arg(mesher)
        .arg("--output")
        .arg(output);
    c
}
#[test]
fn source_mismatch_rejects_before_mesher_or_destination() {
    let root = tempfile::tempdir().unwrap();
    fixture(root.path());
    fs::write(
        root.path().join("surface.vtp"),
        SURFACE.replace("1 0 0", "2 0 0"),
    )
    .unwrap();
    let out = root.path().join("rejected");
    let result = command(root.path(), Path::new("/missing/mesher"), &out)
        .output()
        .unwrap();
    assert!(!result.status.success());
    assert!(!out.exists());
    assert!(String::from_utf8_lossy(&result.stderr).contains("surface do not match"));
}
#[test]
fn failed_and_empty_native_outputs_keep_failed_receipts() {
    let root = tempfile::tempdir().unwrap();
    fixture(root.path());
    for (name, mesher) in [("failed", "/usr/bin/false"), ("empty", "/usr/bin/true")] {
        let out = root.path().join(name);
        assert!(
            !command(root.path(), Path::new(mesher), &out)
                .status()
                .unwrap()
                .success()
        );
        let receipt: Value =
            serde_json::from_slice(&fs::read(out.join("meshing.json")).unwrap()).unwrap();
        assert_eq!(receipt["status"], "failed");
        assert!(receipt.get("result").is_none());
        assert!(!out.join("mesh.vtu").exists());
        #[cfg(unix)]
        {
            use std::os::unix::fs::PermissionsExt;
            assert_eq!(
                fs::metadata(&out).unwrap().permissions().mode() & 0o777,
                0o700
            );
        }
        let original = fs::read(out.join("meshing.json")).unwrap();
        assert!(
            !command(root.path(), Path::new(mesher), &out)
                .status()
                .unwrap()
                .success()
        );
        assert_eq!(fs::read(out.join("meshing.json")).unwrap(), original);
    }
}
#[test]
fn native_success_with_changed_anatomy_is_rejected() {
    use std::os::unix::fs::PermissionsExt;
    let root = tempfile::tempdir().unwrap();
    fixture(root.path());
    let mesher = root.path().join("wrong mesher");
    fs::write(&mesher,"#!/bin/sh\ncat > surface.1.node <<'EOF'\n4 3 0 0\n0 0 0 0\n1 2 0 0\n2 0 1 0\n3 0 0 1\nEOF\ncat > surface.1.ele <<'EOF'\n1 4 0\n0 0 1 2 3\nEOF\n").unwrap();
    fs::set_permissions(&mesher, fs::Permissions::from_mode(0o700)).unwrap();
    let out = root.path().join("changed");
    assert!(
        !command(root.path(), &mesher, &out)
            .status()
            .unwrap()
            .success()
    );
    let receipt: Value =
        serde_json::from_slice(&fs::read(out.join("meshing.json")).unwrap()).unwrap();
    assert_eq!(receipt["exit_code"], 0);
    assert_eq!(receipt["status"], "failed");
    assert!(
        receipt["error"]
            .as_str()
            .unwrap()
            .contains("exact anatomy coordinates")
    );
    assert!(!out.join("mesh.vtu").exists());
}
#[test]
fn conditioning_validation_precedes_destination_and_physical_override_is_explicit() {
    let root = tempfile::tempdir().unwrap();
    fixture(root.path());
    for mode in ["unknown", "image-grid"] {
        let out = root.path().join(mode);
        let result = command(root.path(), Path::new("/bin/false"), &out)
            .args(["--conditioning", mode])
            .output()
            .unwrap();
        assert!(!result.status.success());
        assert!(!out.exists());
    }
    let p = root.path().join("anatomy.json");
    let mut report: Value = serde_json::from_slice(&fs::read(&p).unwrap()).unwrap();
    report["input"] = json!({"axes_lps_m":[[1,0,0],[0,1,0],[0,0,1]]});
    report["mask"] = json!({"origin_lps_m":[0.01,0,0],"dimensions":[2,2,2]});
    fs::write(&p, report.to_string()).unwrap();
    let out = root.path().join("nonlattice");
    let result = command(root.path(), Path::new("/bin/false"), &out)
        .output()
        .unwrap();
    assert!(!result.status.success());
    assert!(!out.exists());
    assert!(String::from_utf8_lossy(&result.stderr).contains("no snapping permitted"));
    let out = root.path().join("physical");
    assert!(
        !command(root.path(), Path::new("/bin/false"), &out)
            .args(["--conditioning", "physical"])
            .status()
            .unwrap()
            .success()
    );
    let receipt: Value =
        serde_json::from_slice(&fs::read(out.join("meshing.json")).unwrap()).unwrap();
    assert_eq!(receipt["conditioning"]["method"], "physical");
    assert_eq!(receipt["conditioning"]["requested_mode"], "physical");
}
#[test]
#[ignore = "requires HEART_TETGEN pointing to a trusted separately installed mesher"]
fn external_tetgen_produces_exact_boundary_and_private_vtu() {
    let mesher = std::env::var_os("HEART_TETGEN").expect("set HEART_TETGEN");
    let root = tempfile::tempdir().unwrap();
    fixture(root.path());
    let out = root.path().join("meshed with spaces");
    let result = command(root.path(), Path::new(&mesher), &out)
        .output()
        .unwrap();
    assert!(
        result.status.success(),
        "{}",
        String::from_utf8_lossy(&result.stderr)
    );
    let receipt: Value =
        serde_json::from_slice(&fs::read(out.join("meshing.json")).unwrap()).unwrap();
    assert_eq!(receipt["status"], "meshed_unvalidated");
    let link = &receipt["result"]["anatomy_mesh_link"];
    assert_eq!(link["exact_boundary_vertices"], 4);
    assert_eq!(link["exact_boundary_facets"], 4);
    assert!(link["relative_volume_difference"].as_f64().unwrap() <= 1e-8);
    let bytes = fs::read(out.join("mesh.vtu")).unwrap();
    assert_eq!(
        receipt["result"]["mesh_sha256"],
        format!("{:x}", Sha256::digest(&bytes))
    );
    let mesh = hemo_io::vtu::read_tetrahedral(&bytes, &[], Default::default(), || false)
        .unwrap()
        .into_si(1., Default::default(), || false)
        .unwrap()
        .mesh;
    assert_eq!(mesh.boundary_faces().len(), 4);
    #[cfg(unix)]
    {
        use std::os::unix::fs::PermissionsExt;
        for p in fs::read_dir(&out).unwrap() {
            assert_eq!(
                p.unwrap().metadata().unwrap().permissions().mode() & 0o777,
                0o600
            );
        }
    }
}
