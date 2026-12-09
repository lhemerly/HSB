use hemo_core::{Error, Length, uom};
use hemo_geom::Point3;
use hemo_geom::fibers::{FiberConfig, TaggedBoundaryFace, TaggedBoundaryFaces, generate_fibers};
use hemo_geom::heart::{
    CardiacSurfaceTag, DiagnosticCode, DiagnosticSeverity, TaggedTriangleMesh, ValidationStatus,
    check_meshing_readiness, validate_heart_model,
};
use hemo_geom::volume::{TetrahedralMesh, VolumeLimits};
use std::collections::HashSet;

/// Build a canonical closed LV ellipsoidal cup in Z-up metres with `epi`, `lv_endo`, and `base`.
fn make_canonical_lv_shell(
    outer_rx: f64,
    outer_rz: f64,
    inner_rx: f64,
    inner_rz: f64,
    n_theta: usize,
    n_phi: usize,
    invert_all: bool,
) -> TaggedTriangleMesh {
    let phi_max: f64 = 1.95;
    let z_base = -outer_rz * phi_max.cos();
    let inner_phi_max = (-z_base / inner_rz).clamp(-0.99, 0.99).acos();

    let mut vertices = Vec::new();
    let mut triangles = Vec::new();
    let mut face_tags = Vec::new();

    let epi_apex = 0u32;
    vertices.push(Point3::new(0.0, 0.0, -outer_rz));
    let mut epi_rings = Vec::with_capacity(n_phi);
    for p in 1..=n_phi {
        let phi = phi_max * (p as f64) / (n_phi as f64);
        let r = outer_rx * phi.sin();
        let z = -outer_rz * phi.cos();
        let start = vertices.len() as u32;
        for t in 0..n_theta {
            let theta = 2.0 * std::f64::consts::PI * (t as f64) / (n_theta as f64);
            vertices.push(Point3::new(r * theta.cos(), r * theta.sin(), z));
        }
        epi_rings.push(start);
    }

    let ring0 = epi_rings[0];
    for t in 0..n_theta {
        let t_next = (t + 1) % n_theta;
        triangles.push([epi_apex, ring0 + t_next as u32, ring0 + t as u32]);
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
    vertices.push(Point3::new(0.0, 0.0, -inner_rz));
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
            vertices.push(Point3::new(r * theta.cos(), r * theta.sin(), z));
        }
        lv_rings.push(start);
    }

    let lring0 = lv_rings[0];
    for t in 0..n_theta {
        let t_next = (t + 1) % n_theta;
        triangles.push([lv_apex, lring0 + t as u32, lring0 + t_next as u32]);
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

    if invert_all {
        for tri in &mut triangles {
            tri.swap(1, 2);
        }
    }

    TaggedTriangleMesh::from_raw_parts(vertices, triangles, face_tags).expect("valid LV shell")
}

/// Build a canonical closed 1-component biventricular shell (`epi`, `lv_endo`, `rv_endo`, `base`).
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
            vertices.push(Point3::new(x, y, z_base));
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
        vertices.push(Point3::new(p.x * 0.85, p.y * 0.85, z_epi_bot));
    }
    let epi_bot_center = vertices.len() as u32;
    vertices.push(Point3::new(0.0, 0.0, z_epi_bot - 0.005));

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
            verts.push(Point3::new(
                cx + (p.x - cx) * 0.85,
                cy + (p.y - cy) * 0.85,
                z_bot,
            ));
        }
        let bot_center = verts.len() as u32;
        verts.push(Point3::new(cx, cy, z_bot - 0.003));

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

    TaggedTriangleMesh::from_raw_parts(vertices, triangles, face_tags)
        .expect("valid biventricular shell")
}

fn make_lv_annulus_tet_mesh(
    r_in: f64,
    r_out: f64,
    z_bot: f64,
    z_top: f64,
    nr: usize,
    nt: usize,
    nz: usize,
) -> (TetrahedralMesh, TaggedBoundaryFaces) {
    let mut vertices = Vec::new();
    let idx = |ir: usize, it: usize, iz: usize| -> u32 {
        let it_wrap = it % nt;
        ((iz * (nr + 1) + ir) * nt + it_wrap) as u32
    };
    for iz in 0..=nz {
        let z = z_bot + (z_top - z_bot) * (iz as f64) / (nz as f64);
        for ir in 0..=nr {
            let r = r_in + (r_out - r_in) * (ir as f64) / (nr as f64);
            for it in 0..nt {
                let theta = 2.0 * std::f64::consts::PI * (it as f64) / (nt as f64);
                vertices.push(Point3::new(r * theta.cos(), r * theta.sin(), z));
            }
        }
    }

    let mut cells = Vec::new();
    for iz in 0..nz {
        for ir in 0..nr {
            for it in 0..nt {
                let c000 = idx(ir, it, iz);
                let c100 = idx(ir + 1, it, iz);
                let c010 = idx(ir, it + 1, iz);
                let c110 = idx(ir + 1, it + 1, iz);
                let c001 = idx(ir, it, iz + 1);
                let c101 = idx(ir + 1, it, iz + 1);
                let c011 = idx(ir, it + 1, iz + 1);
                let c111 = idx(ir + 1, it + 1, iz + 1);

                let tets = [
                    [c000, c100, c110, c111],
                    [c000, c110, c010, c111],
                    [c000, c010, c011, c111],
                    [c000, c011, c001, c111],
                    [c000, c001, c101, c111],
                    [c000, c101, c100, c111],
                ];
                for mut tet in tets {
                    let p = tet.map(|i| vertices[i as usize]);
                    let det = (p[1] - p[0]).dot(&(p[2] - p[0]).cross(&(p[3] - p[0])));
                    assert!(det.abs() > 1e-18);
                    if det < 0.0 {
                        tet.swap(0, 1);
                    }
                    cells.push(tet);
                }
            }
        }
    }

    let mesh = TetrahedralMesh::new(vertices, cells, VolumeLimits::unbounded(), || false).unwrap();
    let mut tagged = Vec::with_capacity(mesh.boundary_faces().len());
    for bf in mesh.boundary_faces() {
        let pts = bf.vertices().map(|v| mesh.vertices_m()[v as usize]);
        let c = Point3::from((pts[0].coords + pts[1].coords + pts[2].coords) / 3.0);
        let radial = (c.x.powi(2) + c.y.powi(2)).sqrt();
        let tag = if (c.z - z_top).abs() < 1e-9 || (c.z - z_bot).abs() < 1e-9 {
            if (c.z - z_top).abs() < 1e-9 {
                CardiacSurfaceTag::Base
            } else {
                CardiacSurfaceTag::Epi
            }
        } else if (radial - r_out).abs() < (radial - r_in).abs() {
            CardiacSurfaceTag::Epi
        } else {
            CardiacSurfaceTag::LvEndo
        };
        tagged.push(TaggedBoundaryFace {
            vertices: bf.vertices(),
            tag,
        });
    }
    (mesh, TaggedBoundaryFaces::new(tagged))
}

fn make_biventricular_tet_mesh() -> (TetrahedralMesh, TaggedBoundaryFaces) {
    let nx = 7usize;
    let ny = 3usize;
    let nz = 4usize;
    let dx = 0.012;
    let dy = 0.014;
    let dz = 0.015;

    let mut grid_verts = Vec::new();
    let vidx = |ix: usize, iy: usize, iz: usize| -> usize { (iz * (ny + 1) + iy) * (nx + 1) + ix };
    for iz in 0..=nz {
        for iy in 0..=ny {
            for ix in 0..=nx {
                grid_verts.push(Point3::new(
                    (ix as f64 - 3.5) * dx,
                    (iy as f64 - 1.5) * dy,
                    (iz as f64) * dz,
                ));
            }
        }
    }

    let mut raw_cells = Vec::new();
    for iz in 0..nz {
        for iy in 0..ny {
            for ix in 0..nx {
                let in_lv = ix == 1 && iy == 1 && iz >= 1;
                let in_rv = ix == 5 && iy == 1 && iz >= 1;
                if in_lv || in_rv {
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
                    let p = c.map(|i| grid_verts[i as usize]);
                    if (p[1] - p[0]).dot(&(p[2] - p[0]).cross(&(p[3] - p[0]))) < 0.0 {
                        c.swap(0, 1);
                    }
                    raw_cells.push(c);
                }
            }
        }
    }

    let mut remap = vec![u32::MAX; grid_verts.len()];
    let mut vertices = Vec::new();
    let mut cells = Vec::with_capacity(raw_cells.len());
    for c in raw_cells {
        let mut mc = [0u32; 4];
        for (k, v) in c.into_iter().enumerate() {
            if remap[v as usize] == u32::MAX {
                remap[v as usize] = vertices.len() as u32;
                vertices.push(grid_verts[v as usize]);
            }
            mc[k] = remap[v as usize];
        }
        cells.push(mc);
    }

    let mesh = TetrahedralMesh::new(vertices, cells, VolumeLimits::unbounded(), || false).unwrap();

    let x_min = -3.5 * dx;
    let x_max = 3.5 * dx;
    let y_min = -1.5 * dy;
    let y_max = 1.5 * dy;
    let z_min = 0.0;
    let z_max = (nz as f64) * dz;

    let mut tagged = Vec::with_capacity(mesh.boundary_faces().len());
    for bf in mesh.boundary_faces() {
        let pts = bf.vertices().map(|v| mesh.vertices_m()[v as usize]);
        let c = Point3::from((pts[0].coords + pts[1].coords + pts[2].coords) / 3.0);
        let tag = if (c.z - z_max).abs() < 1e-9 {
            CardiacSurfaceTag::Base
        } else if (c.x - x_min).abs() < 1e-9
            || (c.x - x_max).abs() < 1e-9
            || (c.y - y_min).abs() < 1e-9
            || (c.y - y_max).abs() < 1e-9
            || (c.z - z_min).abs() < 1e-9
        {
            CardiacSurfaceTag::Epi
        } else if c.x < 0.0 {
            CardiacSurfaceTag::LvEndo
        } else {
            CardiacSurfaceTag::RvEndo
        };
        tagged.push(TaggedBoundaryFace {
            vertices: bf.vertices(),
            tag,
        });
    }

    (mesh, TaggedBoundaryFaces::new(tagged))
}

#[test]
fn canonical_lv_and_biventricular_shells_pass_validation_and_readiness_with_uom_metrics() {
    // 1. Canonical LV shell
    let lv = make_canonical_lv_shell(0.035, 0.075, 0.022, 0.058, 24, 10, false);
    let lv_report = validate_heart_model(&lv);
    assert_eq!(lv_report.schema, "heart-geometry-contract-v1");
    assert_eq!(
        lv_report.status,
        ValidationStatus::Valid,
        "{:?}",
        lv_report.diagnostics
    );
    assert!(lv_report.model_id.starts_with("sha256:"));
    assert_eq!(lv_report.model_id.len(), 7 + 64);
    assert!(lv_report.research_only);
    assert!(!lv_report.clinical_validation);
    assert_eq!(lv_report.coordinate_frame, "canonical_z_up_m");
    assert!(lv_report.topology.watertight);
    assert!(lv_report.topology.manifold);
    assert!(lv_report.topology.outward_normals);
    assert_eq!(lv_report.topology.connected_components, 1);
    assert_eq!(lv_report.topology.open_boundary_edges, 0);
    assert_eq!(lv_report.topology.non_manifold_edges, 0);
    assert_eq!(lv_report.topology.non_manifold_vertices, 0);
    assert_eq!(lv_report.topology.self_intersecting_pairs, 0);
    assert!(lv_report.tags.missing_required.is_empty());
    assert_eq!(lv_report.tags.untagged_faces, 0);

    // Check anatomical plausibility and uom SI accessors
    assert!(lv_report.anatomy_metrics.myocardium_volume_ml > 50.0);
    assert!(lv_report.anatomy_metrics.lv_cavity_volume_ml > 30.0);
    assert_eq!(lv_report.anatomy_metrics.rv_cavity_volume_ml, None);
    assert!(
        (lv_report.anatomy_metrics.mean_lv_wall_thickness_mm - 13.0).abs() < 4.0,
        "unexpected mean wall thickness: {}",
        lv_report.anatomy_metrics.mean_lv_wall_thickness_mm
    );
    assert!(lv_report.anatomy_metrics.lv_endo_enclosed_in_epi);
    assert_eq!(lv_report.anatomy_metrics.rv_endo_enclosed_in_epi, None);

    let myo_m3 = lv_report
        .anatomy_metrics
        .myocardium_volume()
        .get::<uom::si::volume::cubic_meter>();
    assert!((myo_m3 * 1e6 - lv_report.anatomy_metrics.myocardium_volume_ml).abs() < 1e-12);
    let thick_m = lv_report
        .anatomy_metrics
        .mean_lv_wall_thickness()
        .get::<uom::si::length::meter>();
    assert!((thick_m * 1000.0 - lv_report.anatomy_metrics.mean_lv_wall_thickness_mm).abs() < 1e-12);
    for region in &lv_report.tags.regions {
        assert!(region.area_m2 > 0.0);
        assert!(
            (region.area().get::<uom::si::area::square_meter>() - region.area_m2).abs() < 1e-15
        );
    }

    let lv_ready = check_meshing_readiness(&lv);
    assert!(lv_ready.ready, "{:?}", lv_ready.diagnostics);
    assert!(lv_ready.min_angle_deg >= 5.0);
    assert!(lv_ready.max_aspect_ratio <= 20.0);

    // 2. Canonical biventricular shell
    let bv = make_canonical_biventricular_shell();
    let bv_report = validate_heart_model(&bv);
    assert_eq!(
        bv_report.status,
        ValidationStatus::Valid,
        "{:?}",
        bv_report.diagnostics
    );
    assert!(bv_report.topology.watertight);
    assert!(bv_report.topology.manifold);
    assert!(bv_report.topology.outward_normals);
    assert!(bv_report.anatomy_metrics.myocardium_volume_ml > 100.0);
    assert!(bv_report.anatomy_metrics.lv_cavity_volume_ml > 5.0);
    assert!(bv_report.anatomy_metrics.rv_cavity_volume_ml.unwrap() > 5.0);
    assert!(bv_report.anatomy_metrics.mean_lv_wall_thickness_mm > 5.0);
    assert!(bv_report.anatomy_metrics.lv_endo_enclosed_in_epi);
    assert_eq!(
        bv_report.anatomy_metrics.rv_endo_enclosed_in_epi,
        Some(true)
    );
    assert!(check_meshing_readiness(&bv).ready);

    // Blender name normalization & canonical hash invariance to -0.0
    assert_eq!(
        CardiacSurfaceTag::from_blender_name("  LV-Endo.001 "),
        Some(CardiacSurfaceTag::LvEndo)
    );
    assert_eq!(
        CardiacSurfaceTag::from_blender_name("Mitral Ring.012"),
        Some(CardiacSurfaceTag::MitralRing)
    );
    assert_eq!(CardiacSurfaceTag::from_blender_name("Material.001"), None);
}

#[test]
fn negative_geometry_checks_emit_expected_codes_and_blender_hints() {
    let assert_all_hints_non_empty = |diags: &[hemo_geom::heart::ValidationDiagnostic]| {
        assert!(!diags.is_empty());
        for d in diags {
            assert!(
                !d.blender_hint.trim().is_empty(),
                "diagnostic {:?} had empty blender_hint",
                d.code
            );
        }
    };

    // 1. Millimetre-scale export -> SCALE_OUT_OF_RANGE, rejected
    let lv = make_canonical_lv_shell(0.035, 0.075, 0.022, 0.058, 16, 6, false);
    let mm_verts: Vec<Point3<f64>> = lv.vertices().iter().map(|v| *v * 1000.0).collect();
    let mm_mesh = TaggedTriangleMesh::from_raw_parts(
        mm_verts,
        lv.triangles().to_vec(),
        lv.face_tags().to_vec(),
    )
    .unwrap();
    let mm_report = validate_heart_model(&mm_mesh);
    assert_eq!(mm_report.status, ValidationStatus::Rejected);
    assert_all_hints_non_empty(&mm_report.diagnostics);
    let scale_diag = mm_report
        .diagnostics
        .iter()
        .find(|d| d.code == DiagnosticCode::ScaleOutOfRange)
        .expect("SCALE_OUT_OF_RANGE");
    assert_eq!(scale_diag.severity, DiagnosticSeverity::Error);
    assert!(scale_diag.blender_hint.contains("0.001"));

    // 2. Open boundary -> NON_WATERTIGHT_SURFACE, needs_repair
    let mut open_tris = lv.triangles().to_vec();
    let mut open_tags = lv.face_tags().to_vec();
    open_tris.pop();
    open_tags.pop();
    let open_mesh =
        TaggedTriangleMesh::from_raw_parts(lv.vertices().to_vec(), open_tris, open_tags).unwrap();
    let open_report = validate_heart_model(&open_mesh);
    assert_eq!(open_report.status, ValidationStatus::NeedsRepair);
    assert!(!open_report.topology.watertight);
    assert!(open_report.topology.open_boundary_edges > 0);
    assert!(
        open_report
            .diagnostics
            .iter()
            .any(|d| d.code == DiagnosticCode::NonWatertightSurface)
    );
    assert_all_hints_non_empty(&open_report.diagnostics);

    // 3. Non-manifold edge -> NON_MANIFOLD_GEOMETRY, needs_repair
    let mut nm_edge_tris = lv.triangles().to_vec();
    let mut nm_edge_tags = lv.face_tags().to_vec();
    let [a, b, _] = nm_edge_tris[0];
    let c = nm_edge_tris[nm_edge_tris.len() - 1][2];
    nm_edge_tris.push([a, b, c]);
    nm_edge_tags.push(Some(CardiacSurfaceTag::Epi));
    let nm_edge_mesh =
        TaggedTriangleMesh::from_raw_parts(lv.vertices().to_vec(), nm_edge_tris, nm_edge_tags)
            .unwrap();
    let nm_edge_report = validate_heart_model(&nm_edge_mesh);
    assert_eq!(nm_edge_report.status, ValidationStatus::NeedsRepair);
    assert!(!nm_edge_report.topology.manifold);
    assert!(nm_edge_report.topology.non_manifold_edges > 0);
    assert!(
        nm_edge_report
            .diagnostics
            .iter()
            .any(|d| d.code == DiagnosticCode::NonManifoldGeometry)
    );
    assert_all_hints_non_empty(&nm_edge_report.diagnostics);

    // 4. Non-manifold pinched vertex (two closed tetrahedra sharing exactly one vertex)
    let pinched_verts = vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.05, 0.0, 0.0),
        Point3::new(0.0, 0.05, 0.0),
        Point3::new(0.0, 0.0, 0.05),
        Point3::new(-0.05, 0.0, 0.0),
        Point3::new(0.0, -0.05, 0.0),
        Point3::new(0.0, 0.0, -0.05),
    ];
    let pinched_tris = vec![
        [0, 2, 1],
        [0, 1, 3],
        [1, 2, 3],
        [2, 0, 3],
        [0, 4, 5],
        [0, 5, 6],
        [4, 6, 5],
        [0, 6, 4],
    ];
    let pinched_tags = vec![
        Some(CardiacSurfaceTag::Epi),
        Some(CardiacSurfaceTag::Epi),
        Some(CardiacSurfaceTag::LvEndo),
        Some(CardiacSurfaceTag::Base),
        Some(CardiacSurfaceTag::Epi),
        Some(CardiacSurfaceTag::Epi),
        Some(CardiacSurfaceTag::LvEndo),
        Some(CardiacSurfaceTag::Base),
    ];
    let pinched_mesh =
        TaggedTriangleMesh::from_raw_parts(pinched_verts, pinched_tris, pinched_tags).unwrap();
    let pinched_report = validate_heart_model(&pinched_mesh);
    assert_eq!(pinched_report.status, ValidationStatus::NeedsRepair);
    assert!(!pinched_report.topology.manifold);
    assert!(pinched_report.topology.non_manifold_vertices > 0);
    assert!(
        pinched_report
            .diagnostics
            .iter()
            .any(|d| d.code == DiagnosticCode::NonManifoldGeometry)
    );
    assert_all_hints_non_empty(&pinched_report.diagnostics);

    // 5. Missing required tags + untagged faces -> MISSING_REQUIRED_TAG & UNTAGGED_FACES
    let mut untagged_tags = lv.face_tags().to_vec();
    for tag in &mut untagged_tags {
        if *tag == Some(CardiacSurfaceTag::Base) {
            *tag = None;
        }
    }
    let untagged_mesh = TaggedTriangleMesh::from_raw_parts(
        lv.vertices().to_vec(),
        lv.triangles().to_vec(),
        untagged_tags,
    )
    .unwrap();
    let untagged_report = validate_heart_model(&untagged_mesh);
    assert_eq!(untagged_report.status, ValidationStatus::NeedsRepair);
    let untagged_codes: HashSet<_> = untagged_report.diagnostics.iter().map(|d| d.code).collect();
    assert!(untagged_codes.contains(&DiagnosticCode::MissingRequiredTag));
    assert!(untagged_codes.contains(&DiagnosticCode::UntaggedFaces));
    assert_eq!(
        untagged_report.tags.missing_required,
        vec![CardiacSurfaceTag::Base]
    );
    assert!(untagged_report.tags.untagged_faces > 0);
    assert_all_hints_non_empty(&untagged_report.diagnostics);

    // 6. Inverted normals -> INVERTED_NORMALS
    let inv_mesh = make_canonical_lv_shell(0.035, 0.075, 0.022, 0.058, 16, 6, true);
    let inv_report = validate_heart_model(&inv_mesh);
    assert_eq!(inv_report.status, ValidationStatus::NeedsRepair);
    assert!(!inv_report.topology.outward_normals);
    assert!(
        inv_report
            .diagnostics
            .iter()
            .any(|d| d.code == DiagnosticCode::InvertedNormals)
    );
    assert_all_hints_non_empty(&inv_report.diagnostics);

    // 7. Self-intersecting triangles -> SELF_INTERSECTING_TRIANGLES
    let mut si_verts = lv.vertices().to_vec();
    let mut si_tris = lv.triangles().to_vec();
    let mut si_tags = lv.face_tags().to_vec();
    let v_base = si_verts.len() as u32;
    si_verts.extend([
        Point3::new(-0.01, -0.01, -0.02),
        Point3::new(0.01, -0.01, -0.02),
        Point3::new(0.0, 0.01, -0.02),
        Point3::new(0.0, -0.005, -0.03),
        Point3::new(0.0, 0.005, -0.03),
        Point3::new(0.0, 0.0, -0.01),
    ]);
    si_tris.push([v_base, v_base + 1, v_base + 2]);
    si_tags.push(Some(CardiacSurfaceTag::Scar));
    si_tris.push([v_base + 3, v_base + 4, v_base + 5]);
    si_tags.push(Some(CardiacSurfaceTag::Scar));
    let si_mesh = TaggedTriangleMesh::from_raw_parts(si_verts, si_tris, si_tags).unwrap();
    let si_report = validate_heart_model(&si_mesh);
    assert_eq!(si_report.status, ValidationStatus::NeedsRepair);
    assert!(si_report.topology.self_intersecting_pairs >= 1);
    assert!(
        si_report
            .diagnostics
            .iter()
            .any(|d| d.code == DiagnosticCode::SelfIntersectingTriangles)
    );
    assert_all_hints_non_empty(&si_report.diagnostics);

    // 8. Poor triangle quality: warning on import, blocking error on readiness
    let sliver_lv = make_canonical_lv_shell(0.035, 0.095, 0.025, 0.080, 96, 2, false);
    let sliver_report = validate_heart_model(&sliver_lv);
    let sliver_ready = check_meshing_readiness(&sliver_lv);
    assert_eq!(sliver_report.status, ValidationStatus::Valid);
    assert!(sliver_report.diagnostics.iter().any(|d| {
        d.code == DiagnosticCode::PoorTriangleQuality && d.severity == DiagnosticSeverity::Warning
    }));
    assert!(!sliver_ready.ready);
    assert!(sliver_ready.diagnostics.iter().any(|d| {
        d.code == DiagnosticCode::PoorTriangleQuality && d.severity == DiagnosticSeverity::Error
    }));
    assert_all_hints_non_empty(&sliver_ready.diagnostics);

    // 9. lv_endo outside epi -> lv_endo_enclosed_in_epi == false
    let outside_lv = make_canonical_lv_shell(0.030, 0.060, 0.045, 0.080, 16, 6, false);
    let outside_report = validate_heart_model(&outside_lv);
    assert_eq!(outside_report.status, ValidationStatus::NeedsRepair);
    assert!(!outside_report.anatomy_metrics.lv_endo_enclosed_in_epi);
    assert_all_hints_non_empty(&outside_report.diagnostics);
}

#[test]
fn rule_based_fibers_on_lv_and_biventricular_meshes_are_unit_right_handed_and_cancellation_safe() {
    let assert_valid_fiber_basis = |result: &hemo_geom::fibers::FiberFieldResult, cells: usize| {
        assert_eq!(result.fibers.len(), cells);
        assert_eq!(result.sheets.len(), cells);
        assert_eq!(result.normals.len(), cells);
        assert!(result.max_unit_norm_error <= 1e-12);
        for i in 0..cells {
            let f = result.fibers[i];
            let s = result.sheets[i];
            let n = result.normals[i];
            assert!(f.iter().all(|x| x.is_finite()));
            assert!(s.iter().all(|x| x.is_finite()));
            assert!(n.iter().all(|x| x.is_finite()));
            assert!((f.norm() - 1.0).abs() <= 1e-12);
            assert!((s.norm() - 1.0).abs() <= 1e-12);
            assert!((n.norm() - 1.0).abs() <= 1e-12);
            let det = f.cross(&s).dot(&n);
            assert!(det.is_finite() && det > 0.0);
        }
    };

    // 1. Canonical LV tetrahedral annulus: check transmural helix progression
    let (lv_mesh, lv_boundary) = make_lv_annulus_tet_mesh(0.020, 0.034, -0.05, 0.02, 4, 16, 6);
    let lv_fibers = generate_fibers(&lv_mesh, &lv_boundary, &FiberConfig::default())
        .expect("LV fiber generation");
    assert_valid_fiber_basis(&lv_fibers, lv_mesh.cells().len());

    let mut endo_fz = Vec::new();
    let mut epi_fz = Vec::new();
    for (i, cell) in lv_mesh.cells().iter().enumerate() {
        let z_mean = 0.25
            * cell
                .iter()
                .map(|&v| lv_mesh.vertices_m()[v as usize].z)
                .sum::<f64>();
        if (-0.02..=0.01).contains(&z_mean) {
            if lv_fibers.transmural[i] < 0.35 {
                endo_fz.push(lv_fibers.fibers[i].z);
            } else if lv_fibers.transmural[i] > 0.65 {
                epi_fz.push(lv_fibers.fibers[i].z);
            }
        }
    }
    assert!(!endo_fz.is_empty() && !epi_fz.is_empty());
    let mean_endo_z: f64 = endo_fz.iter().sum::<f64>() / endo_fz.len() as f64;
    let mean_epi_z: f64 = epi_fz.iter().sum::<f64>() / epi_fz.len() as f64;
    assert!(
        (mean_endo_z - mean_epi_z).abs() > 0.5,
        "expected transmural helix progression: endo_z={mean_endo_z}, epi_z={mean_epi_z}"
    );

    // 2. Biventricular tetrahedral mesh: free walls + septum without NaN/RV cancellation
    let (bv_mesh, bv_boundary) = make_biventricular_tet_mesh();
    let bv_fibers = generate_fibers(&bv_mesh, &bv_boundary, &FiberConfig::default())
        .expect("biventricular fiber generation");
    assert_valid_fiber_basis(&bv_fibers, bv_mesh.cells().len());
    assert!(bv_fibers.fallback_cells < bv_mesh.cells().len() / 2);

    // 3. Vector-cancellation resistance via high gradient threshold + uom Length helper
    let strict_cfg = FiberConfig {
        min_gradient_norm: 500.0,
        ..FiberConfig::default()
    };
    let fallback_res = generate_fibers(&bv_mesh, &bv_boundary, &strict_cfg)
        .expect("vector cancellation fallback must produce valid orthonormal fibers");
    assert!(fallback_res.fallback_cells > 0);
    assert_valid_fiber_basis(&fallback_res, bv_mesh.cells().len());

    let uom_cfg = FiberConfig::default()
        .with_min_gradient_scale(Length::new::<uom::si::length::meter>(1e8))
        .unwrap();
    assert!((uom_cfg.min_gradient_norm - 1e-8).abs() < 1e-20);

    // 4. Natural zero apicobasal gradient (all-base tetrahedron)
    let zero_ga_verts = vec![
        Point3::new(0.0, 0.0, 0.0),
        Point3::new(0.04, 0.0, 0.0),
        Point3::new(0.0, 0.04, 0.0),
        Point3::new(0.04, 0.04, 0.0),
        Point3::new(0.0, 0.0, 0.03),
        Point3::new(0.04, 0.0, 0.03),
        Point3::new(0.0, 0.04, 0.03),
        Point3::new(0.04, 0.04, 0.03),
        Point3::new(0.0, 0.0, 0.06),
        Point3::new(0.04, 0.0, 0.06),
        Point3::new(0.0, 0.04, 0.06),
        Point3::new(0.04, 0.04, 0.06),
        Point3::new(0.02, 0.01, 0.07),
    ];
    let mut zero_ga_cells = vec![
        [0, 1, 3, 7],
        [0, 3, 2, 7],
        [0, 2, 6, 7],
        [0, 6, 4, 7],
        [0, 4, 5, 7],
        [0, 5, 1, 7],
        [4, 5, 7, 11],
        [4, 7, 6, 11],
        [4, 6, 10, 11],
        [4, 10, 8, 11],
        [4, 8, 9, 11],
        [4, 9, 5, 11],
        [8, 9, 11, 12],
    ];
    for c in &mut zero_ga_cells {
        let p = c.map(|i| zero_ga_verts[i as usize]);
        if (p[1] - p[0]).dot(&(p[2] - p[0]).cross(&(p[3] - p[0]))) < 0.0 {
            c.swap(0, 1);
        }
    }
    let zero_ga_mesh = TetrahedralMesh::new(
        zero_ga_verts,
        zero_ga_cells,
        VolumeLimits::unbounded(),
        || false,
    )
    .unwrap();
    let zero_ga_tags: Vec<_> = zero_ga_mesh
        .boundary_faces()
        .iter()
        .map(|bf| {
            let pts = bf.vertices().map(|v| zero_ga_mesh.vertices_m()[v as usize]);
            let c = Point3::from((pts[0].coords + pts[1].coords + pts[2].coords) / 3.0);
            let tag = if c.z > 0.059 {
                CardiacSurfaceTag::Base
            } else if (c.x < 1e-6 && c.y < 1e-6) || (c.z > 0.02 && (c.x < 1e-3 || c.y < 1e-3)) {
                CardiacSurfaceTag::LvEndo
            } else {
                CardiacSurfaceTag::Epi
            };
            TaggedBoundaryFace {
                vertices: bf.vertices(),
                tag,
            }
        })
        .collect();
    let zero_ga_res = generate_fibers(
        &zero_ga_mesh,
        &TaggedBoundaryFaces::new(zero_ga_tags),
        &FiberConfig::default(),
    )
    .expect("zero raw_ga on all-base cell must resolve cleanly");
    assert!(zero_ga_res.fallback_cells >= 1);
    assert_valid_fiber_basis(&zero_ga_res, zero_ga_mesh.cells().len());

    // 5. Missing required tag fails cleanly
    let mut missing_base = lv_boundary;
    missing_base
        .faces
        .retain(|f| f.tag != CardiacSurfaceTag::Base);
    let err = generate_fibers(&lv_mesh, &missing_base, &FiberConfig::default())
        .expect_err("missing base tag must fail");
    assert!(matches!(err, Error::InvalidInput(_)));
}
