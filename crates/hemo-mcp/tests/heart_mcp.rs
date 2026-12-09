use hemo_geom::Point3;
use hemo_geom::heart::{
    CardiacSurfaceTag, TaggedTriangleMesh, ValidationStatus, validate_heart_model,
};
use hemo_geom::volume::{TetrahedralMesh, VolumeLimits};
use hemo_io::Limits;
use hemo_io::heart_gltf::{canonical_to_gltf_y_up, export_tagged_glb, import_tagged_glb};
use hemo_io::vtu_heart::TaggedBoundaryMap;
use hemo_mcp::heart_store::HeartStore;
use serde_json::{Value, json};
use std::collections::HashSet;
use std::fmt::Write as _;
use std::fs;
use std::io::{BufRead, BufReader, Write};
use std::os::unix::fs::PermissionsExt;
use std::path::Path;
use std::process::{Child, ChildStdin, ChildStdout, Command, Stdio};
use uuid::Uuid;

struct McpProcess {
    child: Child,
    stdin: ChildStdin,
    stdout: BufReader<ChildStdout>,
    next_id: u64,
    tools: Vec<Value>,
}

impl McpProcess {
    fn spawn(data_dir: &Path, extra_env: &[(&str, &Path)]) -> Self {
        let mut cmd = Command::new(env!("CARGO_BIN_EXE_hemo-mcp"));
        cmd.arg("--stdio")
            .env_clear()
            .env("PATH", "/usr/bin:/bin")
            .env("HEMO_OWNER_ID", Uuid::new_v4().to_string())
            .env("HEMO_DATA_DIRECTORY", data_dir)
            .stdin(Stdio::piped())
            .stdout(Stdio::piped())
            .stderr(Stdio::piped());
        for &(k, v) in extra_env {
            cmd.env(k, v);
        }
        let mut child = cmd.spawn().expect("spawn hemo-mcp binary");
        let stdin = child.stdin.take().expect("piped stdin");
        let stdout = BufReader::new(child.stdout.take().expect("piped stdout"));

        let mut proc = Self {
            child,
            stdin,
            stdout,
            next_id: 1,
            tools: Vec::new(),
        };
        proc.initialize();
        proc
    }

    fn send(&mut self, msg: &Value) {
        let line = format!("{msg}\n");
        self.stdin
            .write_all(line.as_bytes())
            .expect("write jsonrpc");
        self.stdin.flush().expect("flush jsonrpc");
    }

    fn recv(&mut self) -> Value {
        let mut line = String::new();
        let n = self.stdout.read_line(&mut line).expect("read jsonrpc");
        assert!(n > 0, "hemo-mcp stdout closed unexpectedly");
        serde_json::from_str(&line).expect("parse jsonrpc response")
    }

    fn request(&mut self, method: &str, params: Value) -> Value {
        let id = self.next_id;
        self.next_id += 1;
        self.send(&json!({
            "jsonrpc": "2.0",
            "id": id,
            "method": method,
            "params": params
        }));
        let resp = self.recv();
        assert_eq!(resp["id"], id);
        resp
    }

    fn initialize(&mut self) {
        let init = self.request(
            "initialize",
            json!({
                "protocolVersion": "2025-06-18",
                "capabilities": {},
                "clientInfo": { "name": "heart-mcp-blackbox-test", "version": "1.0" }
            }),
        );
        assert_eq!(init["result"]["protocolVersion"], "2025-06-18");
        self.send(&json!({
            "jsonrpc": "2.0",
            "method": "notifications/initialized"
        }));

        let list = self.request("tools/list", json!({}));
        let tools = list["result"]["tools"].as_array().unwrap().clone();
        assert_eq!(tools.len(), 36);
        for tool in &tools {
            assert_eq!(tool["inputSchema"]["type"], "object");
            assert!(jsonschema::meta::is_valid(&tool["inputSchema"]));
            assert!(jsonschema::meta::is_valid(&tool["outputSchema"]));
            jsonschema::validator_for(&tool["inputSchema"]).unwrap();
            jsonschema::validator_for(&tool["outputSchema"]).unwrap();
        }
        self.tools = tools;
    }

    fn read_resource(&mut self, uri: &str) -> Value {
        let resp = self.request("resources/read", json!({ "uri": uri }));
        let text = resp["result"]["contents"][0]["text"].as_str().unwrap();
        serde_json::from_str(text).unwrap()
    }

    fn call_tool(&mut self, name: &str, arguments: Value) -> Value {
        let tool = self
            .tools
            .iter()
            .find(|t| t["name"] == name)
            .cloned()
            .unwrap_or_else(|| panic!("tool not found: {name}"));
        assert!(
            jsonschema::is_valid(&tool["inputSchema"], &arguments),
            "invalid inputSchema args for {name}: {arguments}"
        );
        let resp = self.request(
            "tools/call",
            json!({
                "name": name,
                "arguments": arguments
            }),
        );
        let result = resp["result"].clone();
        let structured = &result["structuredContent"];
        let validator = jsonschema::validator_for(&tool["outputSchema"]).unwrap();
        let errors: Vec<_> = validator
            .iter_errors(structured)
            .map(|e| e.to_string())
            .collect();
        assert!(errors.is_empty(), "{name}: {}", errors.join("\n"));
        assert_eq!(
            serde_json::from_str::<Value>(result["content"][0]["text"].as_str().unwrap()).unwrap(),
            *structured
        );
        result
    }

    fn close(mut self) {
        drop(self.stdin);
        let status = self.child.wait().expect("wait for hemo-mcp exit");
        assert!(status.success(), "hemo-mcp exited with {status:?}");
    }
}

fn f32_point(x: f64, y: f64, z: f64) -> Point3<f64> {
    Point3::new(
        f64::from(x as f32),
        f64::from(y as f32),
        f64::from(z as f32),
    )
}

fn make_lv_shell(scale: f64, invert_all: bool) -> TaggedTriangleMesh {
    let outer_rx = 0.035 * scale;
    let outer_rz = 0.075 * scale;
    let inner_rx = 0.022 * scale;
    let inner_rz = 0.058 * scale;
    let n_theta = 16usize;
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

    if invert_all {
        for tri in &mut triangles {
            tri.swap(1, 2);
        }
    }

    TaggedTriangleMesh::from_raw_parts(vertices, triangles, face_tags).unwrap()
}

fn make_biventricular_shell() -> TaggedTriangleMesh {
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

fn make_lv_cup_tet_mesh() -> (TetrahedralMesh, TaggedBoundaryMap, TaggedTriangleMesh) {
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

    // Compact vertices so every vertex in `mesh` belongs to at least one tet
    let mut remap = vec![u32::MAX; grid.len()];
    let mut vertices = Vec::new();
    let mut cells = Vec::with_capacity(raw_cells.len());
    for c in raw_cells {
        let mut mc = [0u32; 4];
        for (k, v) in c.into_iter().enumerate() {
            if remap[v as usize] == u32::MAX {
                remap[v as usize] = vertices.len() as u32;
                vertices.push(grid[v as usize]);
            }
            mc[k] = remap[v as usize];
        }
        cells.push(mc);
    }

    let mesh = TetrahedralMesh::new(vertices, cells, VolumeLimits::unbounded(), || false).unwrap();
    let mut tags = Vec::with_capacity(mesh.boundary_faces().len());
    let mut tris = Vec::with_capacity(mesh.boundary_faces().len());
    let mut opt_tags = Vec::with_capacity(mesh.boundary_faces().len());
    for bf in mesh.boundary_faces() {
        let pts = bf.vertices().map(|v| mesh.vertices_m()[v as usize]);
        let c = Point3::from((pts[0].coords + pts[1].coords + pts[2].coords) / 3.0);
        let tag = if (c.z - 0.06).abs() < 1e-6 {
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
        };
        tags.push(tag);
        tris.push(bf.vertices());
        opt_tags.push(Some(tag));
    }
    let boundary = TaggedBoundaryMap::from_boundary_tags(&mesh, &tags).unwrap();
    let surface =
        TaggedTriangleMesh::from_raw_parts(mesh.vertices_m().to_vec(), tris, opt_tags).unwrap();
    (mesh, boundary, surface)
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

fn format_result_vtu(mesh: &TetrahedralMesh, time_s: f64, apical_disp_z: f64) -> String {
    let cells = native_cells(mesh);
    let mut xml = String::new();
    writeln!(
        xml,
        "<?xml version=\"1.0\"?><VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\"><UnstructuredGrid><FieldData><DataArray type=\"Float64\" Name=\"TimeValue\" NumberOfTuples=\"1\" format=\"ascii\">{time_s}</DataArray></FieldData><Piece NumberOfPoints=\"{}\" NumberOfCells=\"{}\"><Points><DataArray type=\"Float32\" Name=\"Points\" NumberOfComponents=\"3\" format=\"ascii\">",
        mesh.vertices_m().len(),
        cells.len()
    )
    .unwrap();
    for p in mesh.vertices_m() {
        writeln!(xml, "{} {} {}", p.x as f32, p.y as f32, p.z as f32).unwrap();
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
    for p in mesh.vertices_m() {
        if p.z < 1e-6 {
            writeln!(xml, "0.0 0.0 {apical_disp_z}").unwrap();
        } else {
            writeln!(xml, "0.0 0.0 0.0").unwrap();
        }
    }
    xml.push_str("</DataArray><DataArray type=\"Float64\" Name=\"Velocity\" NumberOfComponents=\"3\" format=\"ascii\">");
    for _ in mesh.vertices_m() {
        writeln!(xml, "0.0 0.0 0.0").unwrap();
    }
    xml.push_str("</DataArray><DataArray type=\"Float64\" Name=\"Acceleration\" NumberOfComponents=\"3\" format=\"ascii\">");
    for _ in mesh.vertices_m() {
        writeln!(xml, "0.0 0.0 0.0").unwrap();
    }
    xml.push_str("</DataArray></PointData></Piece></UnstructuredGrid></VTKFile>");
    xml
}

#[test]
fn stdio_server_phase1b_round_trips_negative_fixtures_and_unavailable_phase2_errors() {
    let dir = tempfile::tempdir().unwrap();
    let data_dir = dir.path().join("data");
    let fixtures = dir.path().join("fixtures");
    fs::create_dir_all(&fixtures).unwrap();

    // Pre-stage a volume mesh via HeartStore::store_volume_mesh on the shared storage root
    let (tet_mesh, boundary, cup_surface) = make_lv_cup_tet_mesh();
    let store = HeartStore::open(&data_dir).unwrap();
    let staged_volume_id = store.store_volume_mesh(&tet_mesh, &boundary).unwrap();

    // Spawn real `hemo-mcp` server with HEMO_TETGEN_BIN / HEMO_SVMULTIPHYSICS_BIN unset
    let mut mcp = McpProcess::spawn(&data_dir, &[]);

    let caps = mcp.read_resource("hemo://capabilities");
    assert_eq!(
        caps["heart_geometry_contract"],
        "heart-geometry-contract-v1"
    );
    assert_eq!(caps["research_only"], true);
    assert_eq!(caps["clinical_validation"], false);
    assert_eq!(caps["heart_tools"].as_array().unwrap().len(), 8);

    // 1. Canonical LV and Biventricular `.glb` round-trip
    for (label, mesh) in [
        ("lv", make_lv_shell(1.0, false)),
        ("biventricular", make_biventricular_shell()),
    ] {
        let in_glb = fixtures.join(format!("{label}.glb"));
        let bytes = export_tagged_glb(&mesh, None, None).unwrap();
        fs::write(&in_glb, bytes).unwrap();

        let imported = mcp.call_tool(
            "import_heart_model",
            json!({ "path": in_glb.to_str().unwrap() }),
        );
        assert_eq!(imported["isError"], false, "{label}: {imported}");
        let report = &imported["structuredContent"]["data"];
        assert_eq!(report["schema"], "heart-geometry-contract-v1");
        assert_eq!(report["status"], "valid");
        assert_eq!(report["persisted"], true);
        assert_eq!(report["research_only"], true);
        assert_eq!(report["clinical_validation"], false);
        let model_id = report["model_id"].as_str().unwrap().to_string();
        assert!(model_id.starts_with("sha256:"));

        let inspected = mcp.call_tool("inspect_heart_model", json!({ "model_id": model_id }));
        assert_eq!(inspected["isError"], false);
        assert_eq!(inspected["structuredContent"]["data"]["model_id"], model_id);
        assert_eq!(
            inspected["structuredContent"]["data"]["research_only"],
            true
        );

        let ready = mcp.call_tool("check_meshing_readiness", json!({ "model_id": model_id }));
        assert_eq!(ready["isError"], false);
        assert_eq!(ready["structuredContent"]["data"]["ready"], true);

        let exported_glb = fixtures.join(format!("{label}_exported.glb"));
        let exported = mcp.call_tool(
            "export_heart_model",
            json!({
                "model_id": model_id,
                "path": exported_glb.to_str().unwrap()
            }),
        );
        assert_eq!(exported["isError"], false, "{exported}");
        assert!(exported_glb.is_file());

        // Re-importing exported .glb yields the exact same content-addressed model_id
        let reimported = mcp.call_tool(
            "import_heart_model",
            json!({ "path": exported_glb.to_str().unwrap() }),
        );
        assert_eq!(reimported["isError"], false);
        assert_eq!(
            reimported["structuredContent"]["data"]["model_id"],
            model_id
        );
    }

    // 2. Valid Y-up .obj import via MCP
    let lv = make_lv_shell(1.0, false);
    let mut obj_y = String::new();
    for p in lv.vertices() {
        let g = canonical_to_gltf_y_up(*p);
        writeln!(obj_y, "v {} {} {}", g.x, g.y, g.z).unwrap();
    }
    let mut cur_tag = None;
    for (tri, tag) in lv.triangles().iter().zip(lv.face_tags().iter()) {
        if *tag != cur_tag {
            cur_tag = *tag;
            writeln!(obj_y, "usemtl {}", cur_tag.unwrap().as_str()).unwrap();
        }
        writeln!(obj_y, "f {} {} {}", tri[0] + 1, tri[1] + 1, tri[2] + 1).unwrap();
    }
    let obj_path = fixtures.join("lv_yup.obj");
    fs::write(&obj_path, obj_y).unwrap();
    let obj_imported = mcp.call_tool(
        "import_heart_model",
        json!({ "path": obj_path.to_str().unwrap(), "obj_up_axis": "y_up" }),
    );
    assert_eq!(obj_imported["isError"], false);
    assert_eq!(obj_imported["structuredContent"]["data"]["status"], "valid");
    assert_eq!(obj_imported["structuredContent"]["data"]["persisted"], true);

    // 3. Negative .glb and .obj fixtures -> persisted: false, exact codes + non-empty blender_hint
    let assert_negative =
        |mcp: &mut McpProcess, path: &Path, expected_status: &str, expected_code: &str| {
            let res = mcp.call_tool(
                "import_heart_model",
                json!({ "path": path.to_str().unwrap() }),
            );
            assert_eq!(res["isError"], false, "{res}");
            let data = &res["structuredContent"]["data"];
            assert_eq!(data["status"], expected_status, "{data}");
            assert_eq!(data["persisted"], false, "{data}");
            let diags = data["diagnostics"].as_array().unwrap();
            assert!(!diags.is_empty());
            let codes: HashSet<&str> = diags.iter().map(|d| d["code"].as_str().unwrap()).collect();
            assert!(
                codes.contains(expected_code),
                "expected {expected_code}, got {codes:?}"
            );
            for d in diags {
                assert!(!d["blender_hint"].as_str().unwrap().trim().is_empty());
            }
            let bad_id = data["model_id"].as_str().unwrap();
            let inspect_missing =
                mcp.call_tool("inspect_heart_model", json!({ "model_id": bad_id }));
            assert_eq!(inspect_missing["isError"], true);
            assert_eq!(
                inspect_missing["structuredContent"]["error"]["code"],
                "not_found"
            );
        };

    // 3a. mm-scale GLB
    let mm_glb = fixtures.join("mm_scale.glb");
    fs::write(
        &mm_glb,
        export_tagged_glb(&make_lv_shell(1000.0, false), None, None).unwrap(),
    )
    .unwrap();
    assert_negative(&mut mcp, &mm_glb, "rejected", "SCALE_OUT_OF_RANGE");

    // 3b. Open boundary GLB
    let mut open_tris = lv.triangles().to_vec();
    let mut open_tags = lv.face_tags().to_vec();
    open_tris.pop();
    open_tags.pop();
    let open_mesh =
        TaggedTriangleMesh::from_raw_parts(lv.vertices().to_vec(), open_tris, open_tags).unwrap();
    let open_glb = fixtures.join("open.glb");
    fs::write(
        &open_glb,
        export_tagged_glb(&open_mesh, None, None).unwrap(),
    )
    .unwrap();
    assert_negative(
        &mut mcp,
        &open_glb,
        "needs_repair",
        "NON_WATERTIGHT_SURFACE",
    );

    // 3c. Non-manifold GLB
    let mut nm_tris = lv.triangles().to_vec();
    let mut nm_tags = lv.face_tags().to_vec();
    let [a, b, _] = nm_tris[0];
    let c = nm_tris[nm_tris.len() - 1][2];
    nm_tris.push([a, b, c]);
    nm_tags.push(Some(CardiacSurfaceTag::Epi));
    let nm_mesh =
        TaggedTriangleMesh::from_raw_parts(lv.vertices().to_vec(), nm_tris, nm_tags).unwrap();
    let nm_glb = fixtures.join("non_manifold.glb");
    fs::write(&nm_glb, export_tagged_glb(&nm_mesh, None, None).unwrap()).unwrap();
    assert_negative(&mut mcp, &nm_glb, "needs_repair", "NON_MANIFOLD_GEOMETRY");

    // 3d. Missing required tag OBJ
    let missing_tag_obj = fixtures.join("missing_tag.obj");
    let mut obj_no_base = String::new();
    for p in lv.vertices() {
        writeln!(obj_no_base, "v {} {} {}", p.x, p.y, p.z).unwrap();
    }
    for (tri, tag) in lv.triangles().iter().zip(lv.face_tags().iter()) {
        let mapped = match tag {
            Some(CardiacSurfaceTag::Base) => "epi",
            Some(other) => other.as_str(),
            None => "epi",
        };
        writeln!(obj_no_base, "usemtl {mapped}").unwrap();
        writeln!(
            obj_no_base,
            "f {} {} {}",
            tri[0] + 1,
            tri[1] + 1,
            tri[2] + 1
        )
        .unwrap();
    }
    fs::write(&missing_tag_obj, obj_no_base).unwrap();
    assert_negative(
        &mut mcp,
        &missing_tag_obj,
        "needs_repair",
        "MISSING_REQUIRED_TAG",
    );

    // 3e. mm-scale OBJ
    let mm_obj = fixtures.join("mm_scale.obj");
    fs::write(
        &mm_obj,
        "mtllib /nonexistent/mm.mtl\nusemtl epi\nv 0 0 0\nv 60 0 0\nv 0 60 0\nv 0 0 80\nusemtl lv_endo\nf 1 3 2\nusemtl base\nf 1 2 4\nusemtl epi\nf 2 3 4\nf 3 1 4\n",
    )
    .unwrap();
    assert_negative(&mut mcp, &mm_obj, "rejected", "SCALE_OUT_OF_RANGE");

    // 4. Phase 2 tools with HeartStore::store_volume_mesh + unavailable mesher/solver errors
    let cup_glb = fixtures.join("cup.glb");
    fs::write(
        &cup_glb,
        export_tagged_glb(&cup_surface, None, None).unwrap(),
    )
    .unwrap();
    let cup_import = mcp.call_tool(
        "import_heart_model",
        json!({ "path": cup_glb.to_str().unwrap() }),
    );
    let cup_model_id = cup_import["structuredContent"]["data"]["model_id"]
        .as_str()
        .unwrap()
        .to_string();

    let mesh_unavail = mcp.call_tool("mesh_heart_volume", json!({ "model_id": cup_model_id }));
    assert_eq!(mesh_unavail["isError"], true);
    assert_eq!(
        mesh_unavail["structuredContent"]["error"]["code"],
        "mesher_unavailable"
    );

    let staged_fibers = mcp.call_tool(
        "generate_cardiac_fibers",
        json!({ "volume_id": staged_volume_id }),
    );
    assert_eq!(staged_fibers["isError"], false, "{staged_fibers}");
    assert_eq!(
        staged_fibers["structuredContent"]["data"]["cell_count"],
        tet_mesh.cells().len()
    );
    assert_eq!(
        staged_fibers["structuredContent"]["data"]["research_only"],
        true
    );

    let solver_unavail = mcp.call_tool(
        "run_mechanics_simulation",
        json!({
            "volume_id": staged_volume_id,
            "young_modulus_pa": 80_000.0,
            "poisson_ratio": 0.45,
            "lv_pressure_pa": 1500.0
        }),
    );
    assert_eq!(solver_unavail["isError"], true);
    assert_eq!(
        solver_unavail["structuredContent"]["error"]["code"],
        "solver_unavailable"
    );

    mcp.close();
}

#[test]
#[cfg(target_os = "linux")]
fn stdio_server_full_phase2_pipeline_with_controlled_stubs() {
    let dir = tempfile::tempdir().unwrap();
    let data_dir = dir.path().join("data");
    let stubs_dir = dir.path().join("stubs");
    let runtime_dir = dir.path().join("runtime");
    fs::create_dir_all(&stubs_dir).unwrap();
    fs::create_dir_all(&runtime_dir).unwrap();

    let (tet_mesh, _boundary, cup_surface) = make_lv_cup_tet_mesh();
    assert_eq!(
        validate_heart_model(&cup_surface).status,
        ValidationStatus::Valid
    );

    // Build TetGen stub outputting `surface.1.node` and `surface.1.ele` matching `tet_mesh`
    let mut node_txt = format!("{} 3 0 0\n", tet_mesh.vertices_m().len());
    for (idx, p) in tet_mesh.vertices_m().iter().enumerate() {
        writeln!(node_txt, "{idx} {} {} {}", p.x, p.y, p.z).unwrap();
    }
    let mut ele_txt = format!("{} 4 0\n", tet_mesh.cells().len());
    for (idx, c) in tet_mesh.cells().iter().enumerate() {
        writeln!(ele_txt, "{idx} {} {} {} {}", c[0], c[1], c[2], c[3]).unwrap();
    }
    let tetgen_stub = stubs_dir.join("tetgen_stub");
    let tetgen_script = format!(
        "#!/bin/sh\nset -eu\ncat > surface.1.node <<'EOF_NODE'\n{node_txt}EOF_NODE\ncat > surface.1.ele <<'EOF_ELE'\n{ele_txt}EOF_ELE\n"
    );
    fs::write(&tetgen_stub, tetgen_script).unwrap();
    fs::set_permissions(&tetgen_stub, fs::Permissions::from_mode(0o700)).unwrap();

    // Build svMultiPhysics stub writing native-order Float32 result_002.vtu & result_004.vtu
    let r2 = format_result_vtu(&tet_mesh, 0.002, -0.00025);
    let r4 = format_result_vtu(&tet_mesh, 0.004, -0.00050);
    let svmp_stub = stubs_dir.join("svmp_stub");
    let svmp_script = format!(
        "#!/bin/sh\nset -eu\ntest -f solver.xml\ntest -f mesh.vtu\ntest -f face-0.vtp\ntest -f face-1.vtp\ntest -f pressure-1.dat\ntest -f active-fiber-stress.dat\nmkdir -p 1-procs\ncat > 1-procs/result_002.vtu <<'EOF_R2'\n{r2}\nEOF_R2\ncat > 1-procs/result_004.vtu <<'EOF_R4'\n{r4}\nEOF_R4\necho \" ST 1-1 1.0 [ -240 1e-13 1e-13 0.0 ] [ 1 0 1 ]\"\necho \" ST 2-1s 1.0 [ -240 1e-13 1e-13 0.0 ] [ 1 0 1 ]\"\necho \" ST 3-1 1.0 [ -240 1e-13 1e-13 0.0 ] [ 1 0 1 ]\"\necho \" ST 4-1s 1.0 [ -240 1e-13 1e-13 0.0 ] [ 1 0 1 ]\"\n"
    );
    fs::write(&svmp_stub, svmp_script).unwrap();
    fs::set_permissions(&svmp_stub, fs::Permissions::from_mode(0o700)).unwrap();

    let cup_glb = dir.path().join("lv_cup.glb");
    fs::write(
        &cup_glb,
        export_tagged_glb(&cup_surface, None, None).unwrap(),
    )
    .unwrap();

    let mut mcp = McpProcess::spawn(
        &data_dir,
        &[
            ("HEMO_TETGEN_BIN", &tetgen_stub),
            ("HEMO_SVMULTIPHYSICS_BIN", &svmp_stub),
            ("HEMO_SVMP_RUNTIME_PREFIX", &runtime_dir),
            ("HEMO_SVMP_LIBRARY_DIRS", &runtime_dir),
        ],
    );

    // 1. import_heart_model -> check_meshing_readiness
    let imported = mcp.call_tool(
        "import_heart_model",
        json!({ "path": cup_glb.to_str().unwrap() }),
    );
    assert_eq!(imported["isError"], false, "{imported}");
    assert_eq!(imported["structuredContent"]["data"]["status"], "valid");
    let model_id = imported["structuredContent"]["data"]["model_id"]
        .as_str()
        .unwrap()
        .to_string();

    let readiness = mcp.call_tool("check_meshing_readiness", json!({ "model_id": model_id }));
    assert_eq!(readiness["structuredContent"]["data"]["ready"], true);

    // 2. mesh_heart_volume
    let meshed = mcp.call_tool("mesh_heart_volume", json!({ "model_id": model_id }));
    assert_eq!(meshed["isError"], false, "{meshed}");
    let mesh_data = &meshed["structuredContent"]["data"];
    assert_eq!(mesh_data["node_count"], tet_mesh.vertices_m().len());
    assert_eq!(mesh_data["cell_count"], tet_mesh.cells().len());
    assert_eq!(mesh_data["boundary_faces"], tet_mesh.boundary_faces().len());
    assert_eq!(mesh_data["research_only"], true);
    let volume_id = mesh_data["volume_id"].as_str().unwrap().to_string();
    assert!(volume_id.starts_with("sha256:"));

    // 3. generate_cardiac_fibers
    let fibers = mcp.call_tool("generate_cardiac_fibers", json!({ "volume_id": volume_id }));
    assert_eq!(fibers["isError"], false, "{fibers}");
    let fib_data = &fibers["structuredContent"]["data"];
    assert_eq!(fib_data["cell_count"], tet_mesh.cells().len());
    assert!(fib_data["max_unit_norm_error"].as_f64().unwrap() <= 1e-12);
    assert!(
        fib_data["fibers_sha256"]
            .as_str()
            .unwrap()
            .starts_with("sha256:")
    );
    assert_eq!(fib_data["research_only"], true);

    // 4. run_mechanics_simulation
    let sim = mcp.call_tool(
        "run_mechanics_simulation",
        json!({
            "volume_id": volume_id,
            "young_modulus_pa": 80_000.0,
            "poisson_ratio": 0.45,
            "lv_pressure_pa": 1500.0,
            "dynamics": {
                "density_kg_m3": 1050.0,
                "time_step_seconds": 0.001,
                "number_of_steps": 4,
                "output_interval_steps": 2,
                "pressure_ramp_seconds": 0.002
            },
            "active_fiber_stress": {
                "peak_second_piola_stress_pa": 20_000.0,
                "ramp_seconds": 0.004
            }
        }),
    );
    assert_eq!(sim["isError"], false, "{sim}");
    let sim_data = &sim["structuredContent"]["data"];
    assert_eq!(sim_data["constitutive_model"], "neo_hookean_st91");
    assert_eq!(sim_data["frames"].as_array().unwrap().len(), 2);
    assert!((sim_data["maximum_displacement_m"].as_f64().unwrap() - 0.0005).abs() < 1e-12);
    assert_eq!(sim_data["research_only"], true);
    let simulation_id = sim_data["simulation_id"].as_str().unwrap().to_string();

    // 5. export_simulation_frame_glb (final step = 4) and verify deformed GLB
    let frame_glb = dir.path().join("deformed_step4.glb");
    let exported = mcp.call_tool(
        "export_simulation_frame_glb",
        json!({
            "simulation_id": simulation_id,
            "path": frame_glb.to_str().unwrap()
        }),
    );
    assert_eq!(exported["isError"], false, "{exported}");
    let exp_data = &exported["structuredContent"]["data"];
    assert_eq!(exp_data["step"], 4);
    assert_eq!(exp_data["time_seconds"], 0.004);
    assert!((exp_data["maximum_displacement_m"].as_f64().unwrap() - 0.0005).abs() < 1e-12);
    assert_eq!(exp_data["coordinate_frame"], "glTF 2.0 Y-up metres");
    assert_eq!(exp_data["research_only"], true);
    assert_eq!(exp_data["clinical_validation"], false);
    assert!(frame_glb.is_file());

    let glb_bytes = fs::read(&frame_glb).unwrap();
    let reimported = import_tagged_glb(&glb_bytes, &Limits::default()).unwrap();
    let bbox = reimported.bounding_box_m();
    assert!(
        (bbox.min[2] - (-0.0005)).abs() < 1e-6,
        "expected displaced apical z_min=-0.0005, got {}",
        bbox.min[2]
    );
    assert_eq!(
        validate_heart_model(&reimported).status,
        ValidationStatus::Valid
    );

    mcp.close();
}
