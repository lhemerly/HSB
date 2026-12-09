use hemo_core::uom;
use hemo_geom::Point3;
use hemo_geom::fibers::{FiberConfig, generate_fibers};
use hemo_geom::heart::{
    CardiacSurfaceTag, TaggedTriangleMesh, ValidationStatus, validate_heart_model,
};
use hemo_geom::volume::{TetrahedralMesh, VolumeLimits};
use hemo_io::Limits;
use hemo_io::heart_gltf::{
    canonical_to_gltf_y_up, export_tagged_glb, gltf_y_up_to_canonical, import_tagged_glb,
};
use hemo_io::obj::{ObjUpAxis, parse_tagged_obj};
use hemo_io::vtu::{PointArrayRequest, VtuLimits, read_tetrahedral_with_cell_arrays};
use hemo_io::vtu_heart::{
    TaggedBoundaryMap, export_reference_vtu_frame_to_glb, export_standalone_vtu_frame_to_glb,
    write_vtu_with_fibers,
};
use serde_json::{Value, json};
use std::fmt::Write as _;

fn f32_point(x: f64, y: f64, z: f64) -> Point3<f64> {
    Point3::new(
        f64::from(x as f32),
        f64::from(y as f32),
        f64::from(z as f32),
    )
}

fn make_canonical_lv_shell() -> TaggedTriangleMesh {
    let outer_rx = 0.035;
    let outer_rz = 0.075;
    let inner_rx = 0.022;
    let inner_rz = 0.058;
    let n_theta = 18usize;
    let n_phi = 8usize;
    let phi_max: f64 = 1.95;
    let z_base = -outer_rz * phi_max.cos();
    let inner_phi_max = (-z_base / inner_rz).clamp(-0.99, 0.99).acos();

    let mut vertices = Vec::new();
    let mut triangles = Vec::new();
    let mut face_tags = Vec::new();

    let epi_apex = 0u32;
    vertices.push(f32_point(0.0, 0.0, -outer_rz));
    let mut epi_rings = Vec::with_capacity(n_phi);
    for p in 1..=n_phi {
        let phi = phi_max * (p as f64) / (n_phi as f64);
        let r = outer_rx * phi.sin();
        let z = -outer_rz * phi.cos();
        let start = vertices.len() as u32;
        for t in 0..n_theta {
            let theta = 2.0 * std::f64::consts::PI * (t as f64) / (n_theta as f64);
            vertices.push(f32_point(r * theta.cos(), r * theta.sin(), z));
        }
        epi_rings.push(start);
    }
    let ring0 = epi_rings[0];
    for t in 0..n_theta {
        let tn = (t + 1) % n_theta;
        triangles.push([epi_apex, ring0 + tn as u32, ring0 + t as u32]);
        face_tags.push(Some(CardiacSurfaceTag::Epi));
    }
    for p in 0..n_phi - 1 {
        let r0 = epi_rings[p];
        let r1 = epi_rings[p + 1];
        for t in 0..n_theta {
            let tn = (t + 1) % n_theta;
            let a = r0 + t as u32;
            let b = r0 + tn as u32;
            let c = r1 + tn as u32;
            let d = r1 + t as u32;
            triangles.push([a, b, c]);
            face_tags.push(Some(CardiacSurfaceTag::Epi));
            triangles.push([a, c, d]);
            face_tags.push(Some(CardiacSurfaceTag::Epi));
        }
    }

    let lv_apex = vertices.len() as u32;
    vertices.push(f32_point(0.0, 0.0, -inner_rz));
    let mut lv_rings = Vec::with_capacity(n_phi);
    for p in 1..=n_phi {
        let phi = inner_phi_max * (p as f64) / (n_phi as f64);
        let r = inner_rx * phi.sin();
        let z = if p == n_phi {
            z_base
        } else {
            -inner_rz * phi.cos()
        };
        let start = vertices.len() as u32;
        for t in 0..n_theta {
            let theta = 2.0 * std::f64::consts::PI * (t as f64) / (n_theta as f64);
            vertices.push(f32_point(r * theta.cos(), r * theta.sin(), z));
        }
        lv_rings.push(start);
    }
    let lring0 = lv_rings[0];
    for t in 0..n_theta {
        let tn = (t + 1) % n_theta;
        triangles.push([lv_apex, lring0 + t as u32, lring0 + tn as u32]);
        face_tags.push(Some(CardiacSurfaceTag::LvEndo));
    }
    for p in 0..n_phi - 1 {
        let r0 = lv_rings[p];
        let r1 = lv_rings[p + 1];
        for t in 0..n_theta {
            let tn = (t + 1) % n_theta;
            let a = r0 + t as u32;
            let b = r0 + tn as u32;
            let c = r1 + tn as u32;
            let d = r1 + t as u32;
            triangles.push([a, c, b]);
            face_tags.push(Some(CardiacSurfaceTag::LvEndo));
            triangles.push([a, d, c]);
            face_tags.push(Some(CardiacSurfaceTag::LvEndo));
        }
    }

    let epi_top = epi_rings[n_phi - 1];
    let lv_top = lv_rings[n_phi - 1];
    for t in 0..n_theta {
        let tn = (t + 1) % n_theta;
        let eo0 = epi_top + t as u32;
        let eo1 = epi_top + tn as u32;
        let li0 = lv_top + t as u32;
        let li1 = lv_top + tn as u32;
        triangles.push([li0, eo0, eo1]);
        face_tags.push(Some(CardiacSurfaceTag::Base));
        triangles.push([li0, eo1, li1]);
        face_tags.push(Some(CardiacSurfaceTag::Base));
    }

    TaggedTriangleMesh::from_raw_parts(vertices, triangles, face_tags).unwrap()
}

fn make_canonical_biventricular_shell() -> TaggedTriangleMesh {
    let nx = 7usize;
    let ny = 3usize;
    let dx = 0.084 / nx as f64;
    let dy = 0.048 / ny as f64;
    let z_base = 0.02;
    let z_epi_bot = -0.05;
    let z_lv_bot = -0.035;
    let z_rv_bot = -0.030;

    let mut vertices = Vec::new();
    let mut triangles = Vec::new();
    let mut face_tags = Vec::new();

    let top_idx = |ix: usize, iy: usize| -> u32 { (iy * (nx + 1) + ix) as u32 };
    for iy in 0..=ny {
        for ix in 0..=nx {
            let x = -0.042 + (ix as f64) * dx;
            let y = -0.024 + (iy as f64) * dy;
            vertices.push(f32_point(x, y, z_base));
        }
    }
    for iy in 0..ny {
        for ix in 0..nx {
            if iy == 1 && (ix == 1 || ix == 5) {
                continue;
            }
            let a = top_idx(ix, iy);
            let b = top_idx(ix + 1, iy);
            let c = top_idx(ix + 1, iy + 1);
            let d = top_idx(ix, iy + 1);
            triangles.push([a, b, c]);
            face_tags.push(Some(CardiacSurfaceTag::Base));
            triangles.push([a, c, d]);
            face_tags.push(Some(CardiacSurfaceTag::Base));
        }
    }

    let mut epi_top_loop = Vec::new();
    for ix in 0..nx {
        epi_top_loop.push(top_idx(ix, 0));
    }
    for iy in 0..ny {
        epi_top_loop.push(top_idx(nx, iy));
    }
    for ix in (1..=nx).rev() {
        epi_top_loop.push(top_idx(ix, ny));
    }
    for iy in (1..=ny).rev() {
        epi_top_loop.push(top_idx(0, iy));
    }

    let epi_bot_start = vertices.len() as u32;
    for &top_v in &epi_top_loop {
        let p = vertices[top_v as usize];
        vertices.push(f32_point(p.x * 0.85, p.y * 0.85, z_epi_bot));
    }
    let epi_bot_center = vertices.len() as u32;
    vertices.push(f32_point(0.0, 0.0, z_epi_bot - 0.005));

    let m = epi_top_loop.len();
    for i in 0..m {
        let inext = (i + 1) % m;
        let t0 = epi_top_loop[i];
        let t1 = epi_top_loop[inext];
        let b0 = epi_bot_start + i as u32;
        let b1 = epi_bot_start + inext as u32;
        triangles.push([t0, b0, b1]);
        face_tags.push(Some(CardiacSurfaceTag::Epi));
        triangles.push([t0, b1, t1]);
        face_tags.push(Some(CardiacSurfaceTag::Epi));
        triangles.push([epi_bot_center, b1, b0]);
        face_tags.push(Some(CardiacSurfaceTag::Epi));
    }

    let add_cavity_cup = |ix: usize,
                          iy: usize,
                          z_bot: f64,
                          tag: CardiacSurfaceTag,
                          verts: &mut Vec<Point3<f64>>,
                          tris: &mut Vec<[u32; 3]>,
                          tags: &mut Vec<Option<CardiacSurfaceTag>>| {
        let top_ring = [
            top_idx(ix, iy),
            top_idx(ix + 1, iy),
            top_idx(ix + 1, iy + 1),
            top_idx(ix, iy + 1),
        ];
        let cx = 0.25 * top_ring.iter().map(|&i| verts[i as usize].x).sum::<f64>();
        let cy = 0.25 * top_ring.iter().map(|&i| verts[i as usize].y).sum::<f64>();
        let bot_start = verts.len() as u32;
        for &tv in &top_ring {
            let p = verts[tv as usize];
            verts.push(f32_point(
                cx + (p.x - cx) * 0.85,
                cy + (p.y - cy) * 0.85,
                z_bot,
            ));
        }
        let bot_center = verts.len() as u32;
        verts.push(f32_point(cx, cy, z_bot - 0.003));
        for i in 0..4 {
            let inext = (i + 1) % 4;
            let t0 = top_ring[i];
            let t1 = top_ring[inext];
            let b0 = bot_start + i as u32;
            let b1 = bot_start + inext as u32;
            tris.push([t0, t1, b1]);
            tags.push(Some(tag));
            tris.push([t0, b1, b0]);
            tags.push(Some(tag));
            tris.push([bot_center, b0, b1]);
            tags.push(Some(tag));
        }
    };

    add_cavity_cup(
        1,
        1,
        z_lv_bot,
        CardiacSurfaceTag::LvEndo,
        &mut vertices,
        &mut triangles,
        &mut face_tags,
    );
    add_cavity_cup(
        5,
        1,
        z_rv_bot,
        CardiacSurfaceTag::RvEndo,
        &mut vertices,
        &mut triangles,
        &mut face_tags,
    );

    TaggedTriangleMesh::from_raw_parts(vertices, triangles, face_tags).unwrap()
}

fn make_lv_cup_tet_mesh() -> (TetrahedralMesh, TaggedBoundaryMap) {
    // 3x3x3 grid of 0.02 m cubes with center cavity column (1, 1, 1..3) removed -> valid LV cup
    let nx = 3usize;
    let ny = 3usize;
    let nz = 3usize;
    let h = 0.02_f64;
    let mut grid = Vec::new();
    let vidx = |ix: usize, iy: usize, iz: usize| -> usize { (iz * (ny + 1) + iy) * (nx + 1) + ix };
    for iz in 0..=nz {
        for iy in 0..=ny {
            for ix in 0..=nx {
                grid.push(f32_point(ix as f64 * h, iy as f64 * h, iz as f64 * h));
            }
        }
    }
    let mut raw_cells = Vec::new();
    for iz in 0..nz {
        for iy in 0..ny {
            for ix in 0..nx {
                if ix == 1 && iy == 1 && iz >= 1 {
                    continue;
                }
                let c000 = vidx(ix, iy, iz) as u32;
                let c100 = vidx(ix + 1, iy, iz) as u32;
                let c010 = vidx(ix, iy + 1, iz) as u32;
                let c110 = vidx(ix + 1, iy + 1, iz) as u32;
                let c001 = vidx(ix, iy, iz + 1) as u32;
                let c101 = vidx(ix + 1, iy, iz + 1) as u32;
                let c011 = vidx(ix, iy + 1, iz + 1) as u32;
                let c111 = vidx(ix + 1, iy + 1, iz + 1) as u32;
                let tets = [
                    [c000, c100, c110, c111],
                    [c000, c110, c010, c111],
                    [c000, c010, c011, c111],
                    [c000, c011, c001, c111],
                    [c000, c001, c101, c111],
                    [c000, c101, c100, c111],
                ];
                for mut c in tets {
                    let p = c.map(|i| grid[i as usize]);
                    if (p[1] - p[0]).dot(&(p[2] - p[0]).cross(&(p[3] - p[0]))) < 0.0 {
                        c.swap(0, 1);
                    }
                    raw_cells.push(c);
                }
            }
        }
    }

    let mesh = TetrahedralMesh::new(grid, raw_cells, VolumeLimits::unbounded(), || false).unwrap();
    let tags: Vec<CardiacSurfaceTag> = mesh
        .boundary_faces()
        .iter()
        .map(|bf| {
            let pts = bf.vertices().map(|v| mesh.vertices_m()[v as usize]);
            let c = Point3::from((pts[0].coords + pts[1].coords + pts[2].coords) / 3.0);
            if (c.z - 0.06).abs() < 1e-6 {
                CardiacSurfaceTag::Base
            } else if c.x < 1e-6
                || (c.x - 0.06).abs() < 1e-6
                || c.y < 1e-6
                || (c.y - 0.06).abs() < 1e-6
                || c.z < 1e-6
            {
                CardiacSurfaceTag::Epi
            } else {
                CardiacSurfaceTag::LvEndo
            }
        })
        .collect();
    let boundary = TaggedBoundaryMap::from_boundary_tags(&mesh, &tags).unwrap();
    (mesh, boundary)
}

fn native_cells(mesh: &TetrahedralMesh) -> Vec<[u32; 4]> {
    mesh.cells()
        .iter()
        .map(|c| {
            let p = c.map(|v| mesh.vertices_m()[v as usize]);
            let e1 = p[1] - p[0];
            let e2 = p[2] - p[0];
            let e3 = p[3] - p[0];
            let mut res = *c;
            if e1.dot(&e2.cross(&e3)) > 0.0 {
                res.swap(0, 1);
            }
            res
        })
        .collect()
}

fn build_result_vtu(
    mesh: &TetrahedralMesh,
    use_native_order: bool,
    use_float32_points: bool,
    displacements: &[[f64; 3]],
    time_value_s: Option<f64>,
) -> Vec<u8> {
    let cells = if use_native_order {
        native_cells(mesh)
    } else {
        mesh.cells().to_vec()
    };
    let point_type = if use_float32_points {
        "Float32"
    } else {
        "Float64"
    };
    let mut xml = String::new();
    writeln!(
        xml,
        "<?xml version=\"1.0\"?><VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\"><UnstructuredGrid>"
    )
    .unwrap();
    if let Some(t) = time_value_s {
        writeln!(
            xml,
            "<FieldData><DataArray type=\"Float64\" Name=\"TimeValue\" NumberOfTuples=\"1\" format=\"ascii\">{t}</DataArray></FieldData>"
        )
        .unwrap();
    }
    writeln!(
        xml,
        "<Piece NumberOfPoints=\"{}\" NumberOfCells=\"{}\"><Points><DataArray type=\"{point_type}\" Name=\"Points\" NumberOfComponents=\"3\" format=\"ascii\">",
        mesh.vertices_m().len(),
        cells.len()
    )
    .unwrap();
    for p in mesh.vertices_m() {
        if use_float32_points {
            writeln!(xml, "{} {} {}", p.x as f32, p.y as f32, p.z as f32).unwrap();
        } else {
            writeln!(xml, "{} {} {}", p.x, p.y, p.z).unwrap();
        }
    }
    xml.push_str("</DataArray></Points><Cells><DataArray type=\"Int32\" Name=\"connectivity\" NumberOfComponents=\"1\" format=\"ascii\">");
    for c in &cells {
        writeln!(xml, "{} {} {} {}", c[0], c[1], c[2], c[3]).unwrap();
    }
    xml.push_str("</DataArray><DataArray type=\"Int32\" Name=\"offsets\" NumberOfComponents=\"1\" format=\"ascii\">");
    for i in 1..=cells.len() {
        writeln!(xml, "{}", 4 * i).unwrap();
    }
    xml.push_str("</DataArray><DataArray type=\"UInt8\" Name=\"types\" NumberOfComponents=\"1\" format=\"ascii\">");
    for _ in &cells {
        xml.push_str("10 ");
    }
    xml.push_str("</DataArray></Cells><PointData><DataArray type=\"Float64\" Name=\"Displacement\" NumberOfComponents=\"3\" format=\"ascii\">");
    for d in displacements {
        writeln!(xml, "{} {} {}", d[0], d[1], d[2]).unwrap();
    }
    xml.push_str("</DataArray></PointData></Piece></UnstructuredGrid></VTKFile>");
    xml.into_bytes()
}

#[test]
fn canonical_lv_and_biventricular_glb_round_trip_and_independent_gltf_parse() {
    // Verify coordinate transform exact inverse
    let p = Point3::new(0.025, -0.04, 0.06);
    let y_up = canonical_to_gltf_y_up(p);
    assert!((y_up - Point3::new(0.025, 0.06, 0.04)).norm() < 1e-15);
    assert!((gltf_y_up_to_canonical(y_up) - p).norm() < 1e-15);

    for (name, mesh, expected_materials) in [
        (
            "lv",
            make_canonical_lv_shell(),
            vec!["epi", "lv_endo", "base"],
        ),
        (
            "biventricular",
            make_canonical_biventricular_shell(),
            vec!["epi", "lv_endo", "base", "rv_endo"],
        ),
    ] {
        let report_orig = validate_heart_model(&mesh);
        assert_eq!(report_orig.status, ValidationStatus::Valid, "{name}");

        let orig_hash = mesh.canonical_model_hash();
        let glb_bytes = export_tagged_glb(&mesh, Some(&orig_hash), Some(json!({"fixture": name})))
            .expect("export glb");

        // Independent `gltf` crate parse + GLB JSON chunk material name verification
        let parsed = gltf::Gltf::from_slice(&glb_bytes).expect("gltf::Gltf::from_slice");
        assert_eq!(parsed.materials().count(), expected_materials.len());
        assert_eq!(&glb_bytes[..4], b"glTF");
        let json_len = u32::from_le_bytes(glb_bytes[12..16].try_into().unwrap()) as usize;
        assert_eq!(&glb_bytes[16..20], b"JSON");
        let doc_json: Value = serde_json::from_slice(&glb_bytes[20..20 + json_len]).unwrap();
        let mat_names: Vec<String> = doc_json["materials"]
            .as_array()
            .unwrap()
            .iter()
            .filter_map(|m| m["name"].as_str().map(str::to_string))
            .collect();
        assert_eq!(mat_names, expected_materials);

        let extras_raw = parsed.document.as_json().extras.as_ref().unwrap().get();
        let extras: Value = serde_json::from_str(extras_raw).unwrap();
        assert_eq!(extras["research_only"], true);
        assert_eq!(extras["clinical_validation"], false);
        assert_eq!(extras["coordinate_frame"], "glTF 2.0 Y-up metres");
        assert_eq!(extras["model_id"], orig_hash);

        // Re-import via heart_gltf and verify deterministic canonical hash on subsequent round-trip
        let reimported = import_tagged_glb(&glb_bytes, &Limits::default()).expect("reimport glb");
        let reimported_hash = reimported.canonical_model_hash();
        let glb_2 = export_tagged_glb(&reimported, Some(&reimported_hash), None).unwrap();
        let reimported_2 = import_tagged_glb(&glb_2, &Limits::default()).unwrap();
        assert_eq!(reimported_2.canonical_model_hash(), reimported_hash);

        // For LV shell already ordered in ALL_TAGS order, first import matches original hash too!
        if name == "lv" {
            assert_eq!(reimported_hash, orig_hash);
        }

        let re_report = validate_heart_model(&reimported);
        assert_eq!(re_report.status, ValidationStatus::Valid, "{name}");
        assert!(re_report.topology.watertight);
        assert!(re_report.topology.manifold);
        assert!(re_report.topology.outward_normals);
        assert_eq!(re_report.tags.untagged_faces, 0);
    }
}

#[test]
fn obj_fallback_ingestion_handles_tags_relative_indices_ignored_mtllib_and_up_axis() {
    // 1. Tag priority (usemtl -> g -> o), v/vt/vn, negative relative indices, ignored mtllib
    let obj_zup = "\
# Canonical Z-up OBJ fixture
mtllib /nonexistent/forbidden/heart_materials.mtl
o base
v 0.0 0.0 0.0
v 0.06 0.0 0.0
v 0.0 0.06 0.0
v 0.0 0.0 0.08 1.0
v 0.06 0.0 0.08
v 0.0 0.06 0.08
vt 0.25 0.75
vn 0.0 0.0 1.0
usemtl LV-Endo.001
f 1/1/1 3//1 2/1/1
usemtl UnrecognizedMaterial.002
g base
f -3 -2 -1
usemtl epi
f 1 2 5 4
f 2 3 6 5
f 3 1 4 6
";
    let mesh = parse_tagged_obj(obj_zup.as_bytes(), &Limits::default(), ObjUpAxis::ZUp)
        .expect("parse Z-up OBJ");
    assert_eq!(mesh.vertices().len(), 6);
    assert_eq!(mesh.triangles().len(), 8);
    assert_eq!(
        mesh.face_tags(),
        &[
            Some(CardiacSurfaceTag::LvEndo),
            Some(CardiacSurfaceTag::Base),
            Some(CardiacSurfaceTag::Epi),
            Some(CardiacSurfaceTag::Epi),
            Some(CardiacSurfaceTag::Epi),
            Some(CardiacSurfaceTag::Epi),
            Some(CardiacSurfaceTag::Epi),
            Some(CardiacSurfaceTag::Epi),
        ]
    );
    let report = validate_heart_model(&mesh);
    assert!(report.topology.watertight);
    assert!(report.topology.manifold);
    assert!(report.topology.outward_normals);
    assert_eq!(report.tags.untagged_faces, 0);

    // 2. Compare ZUp vs YUp conversion on canonical LV mesh serialized to OBJ
    let lv = make_canonical_lv_shell();
    let mut obj_z_str = String::new();
    let mut obj_y_str = String::new();
    for p in lv.vertices() {
        writeln!(obj_z_str, "v {} {} {}", p.x, p.y, p.z).unwrap();
        let y_p = canonical_to_gltf_y_up(*p);
        writeln!(obj_y_str, "v {} {} {}", y_p.x, y_p.y, y_p.z).unwrap();
    }
    let mut cur_tag: Option<CardiacSurfaceTag> = None;
    for (tri, tag) in lv.triangles().iter().zip(lv.face_tags().iter()) {
        if *tag != cur_tag {
            cur_tag = *tag;
            let name = cur_tag.unwrap().as_str();
            writeln!(obj_z_str, "usemtl {name}").unwrap();
            writeln!(obj_y_str, "usemtl {name}").unwrap();
        }
        let line = format!("f {} {} {}", tri[0] + 1, tri[1] + 1, tri[2] + 1);
        writeln!(obj_z_str, "{line}").unwrap();
        writeln!(obj_y_str, "{line}").unwrap();
    }
    let parsed_z =
        parse_tagged_obj(obj_z_str.as_bytes(), &Limits::default(), ObjUpAxis::ZUp).unwrap();
    let parsed_y =
        parse_tagged_obj(obj_y_str.as_bytes(), &Limits::default(), ObjUpAxis::YUp).unwrap();
    assert_eq!(
        parsed_z.canonical_model_hash(),
        parsed_y.canonical_model_hash()
    );
    assert_eq!(
        validate_heart_model(&parsed_y).status,
        ValidationStatus::Valid
    );
}

#[test]
fn deformed_reference_and_standalone_vtu_frames_export_to_valid_glb_with_displaced_coords() {
    let (tet_mesh, boundary) = make_lv_cup_tet_mesh();
    let fibers = generate_fibers(
        &tet_mesh,
        &boundary.to_fibers_boundary(),
        &FiberConfig::default(),
    )
    .unwrap();
    let fib_vtu = write_vtu_with_fibers(&tet_mesh, &fibers).unwrap();
    let decoded_fib = read_tetrahedral_with_cell_arrays(
        &fib_vtu,
        &[],
        &[PointArrayRequest {
            name: "FIB_DIR",
            components: 3,
        }],
        VtuLimits::default(),
        || false,
    )
    .unwrap();
    assert_eq!(
        decoded_fib.cell_arrays()[0].values().len(),
        tet_mesh.cells().len() * 3
    );

    // Apply uniform apical-to-basal stretch displacement u = (0.003, -0.002, 0.004) on z=0.06 vertices
    let mut displacements = Vec::with_capacity(tet_mesh.vertices_m().len());
    for p in tet_mesh.vertices_m() {
        if (p.z - 0.06).abs() < 1e-6 {
            displacements.push([0.003, -0.002, 0.004]);
        } else {
            displacements.push([0.0, 0.0, 0.0]);
        }
    }

    // 1. Reference VTU with svMultiPhysics native_cell_order (negative determinants) + Float32 points
    let ref_vtu = build_result_vtu(&tet_mesh, true, true, &displacements, Some(0.125));
    let ref_export =
        export_reference_vtu_frame_to_glb(&tet_mesh, &boundary, &ref_vtu, &Limits::default())
            .expect("export reference native-order Float32 result.vtu");
    assert_eq!(ref_export.time_value_s, Some(0.125));
    let expected_disp = (0.003_f64.powi(2) + 0.002_f64.powi(2) + 0.004_f64.powi(2)).sqrt();
    assert!((ref_export.maximum_displacement_m - expected_disp).abs() < 1e-12);
    assert!(
        (ref_export
            .maximum_displacement()
            .get::<uom::si::length::meter>()
            - expected_disp)
            .abs()
            < 1e-12
    );
    assert_eq!(
        ref_export
            .time_value()
            .unwrap()
            .get::<uom::si::time::second>(),
        0.125
    );

    let parsed = gltf::Gltf::from_slice(&ref_export.glb_bytes).expect("gltf parse");
    let extras_raw = parsed.document.as_json().extras.as_ref().unwrap().get();
    let extras: Value = serde_json::from_str(extras_raw).unwrap();
    assert_eq!(extras["research_only"], true);
    assert_eq!(extras["clinical_validation"], false);
    assert_eq!(extras["time_value_s"], 0.125);

    let reimported_ref = import_tagged_glb(&ref_export.glb_bytes, &Limits::default()).unwrap();
    let bbox = reimported_ref.bounding_box_m();
    assert!(
        (bbox.max[0] - 0.063).abs() < 1e-5,
        "expected displaced max x ~0.063, got {}",
        bbox.max[0]
    );
    assert!(
        (bbox.min[1] - (-0.002)).abs() < 1e-5,
        "expected displaced min y ~-0.002, got {}",
        bbox.min[1]
    );
    assert!(
        (bbox.max[2] - 0.064).abs() < 1e-5,
        "expected displaced max z ~0.064, got {}",
        bbox.max[2]
    );
    assert_eq!(
        validate_heart_model(&reimported_ref).status,
        ValidationStatus::Valid
    );

    // 2. Standalone VTU export (negative determinants normalized automatically)
    let standalone_vtu = build_result_vtu(&tet_mesh, true, false, &displacements, Some(0.25));
    let standalone_untagged =
        export_standalone_vtu_frame_to_glb(&standalone_vtu, None, &Limits::default())
            .expect("standalone untagged VTU export");
    let parsed_untagged = gltf::Gltf::from_slice(&standalone_untagged.glb_bytes).unwrap();
    let u_extras: Value = serde_json::from_str(
        parsed_untagged
            .document
            .as_json()
            .extras
            .as_ref()
            .unwrap()
            .get(),
    )
    .unwrap();
    assert_eq!(u_extras["research_only"], true);
    assert_eq!(u_extras["default_surface_label"], "myocardium");

    let standalone_tagged =
        export_standalone_vtu_frame_to_glb(&standalone_vtu, Some(&boundary), &Limits::default())
            .expect("standalone tagged VTU export");
    let reimported_standalone =
        import_tagged_glb(&standalone_tagged.glb_bytes, &Limits::default()).unwrap();
    assert_eq!(
        reimported_standalone.canonical_model_hash(),
        reimported_ref.canonical_model_hash()
    );
}
