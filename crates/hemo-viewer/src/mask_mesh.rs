//! Bounded voxel-block tetrahedralization of an explicitly selected binary mask.
//! This is not a general anatomical surface mesher or clinical tool.
use super::*;
use hemo_geom::{
    Point3,
    volume::{TetrahedralMesh, VolumeLimits},
};
use serde_json::{Value, json};
use std::{
    collections::HashMap,
    ffi::OsString,
    time::{Duration, Instant},
};

const HELP: &str = "Usage: hemo-viewer mesh-mask --segmentation SEGMENTATION_DIR --stride INTEGER --output NEW_DIRECTORY\nConverts binary mask blocks to a staircase tetrahedral volume; research only, not clinical.";
const MAX_VOXELS: usize = 2_000_000;
const MAX_NODES: usize = 5_000;
const MAX_CELLS: usize = 25_000;
const MAX_VTU: usize = 64 * 1024 * 1024;
const PERMUTATIONS: [[usize; 3]; 6] = [
    [0, 1, 2],
    [0, 2, 1],
    [1, 0, 2],
    [1, 2, 0],
    [2, 0, 1],
    [2, 1, 0],
];

fn read_bounded(path: &Path, limit: u64) -> Result<Vec<u8>, Box<dyn std::error::Error>> {
    let mut file = File::open(path)?;
    if !file.metadata()?.is_file() {
        return Err("input must be a regular file".into());
    }
    let mut bytes = Vec::new();
    Read::by_ref(&mut file)
        .take(limit + 1)
        .read_to_end(&mut bytes)?;
    if bytes.is_empty() || bytes.len() as u64 > limit {
        return Err("input size limit".into());
    }
    Ok(bytes)
}

fn compare_vector(value: &Value, expected: &[f64; 3]) -> bool {
    value.as_array().is_some_and(|items| {
        items.len() == 3
            && items.iter().zip(expected).all(|(v, e)| {
                v.as_f64()
                    .is_some_and(|x| x.is_finite() && (x - e).abs() <= 1e-12)
            })
    })
}

pub(super) fn run(args: &[OsString]) -> Result<(), Box<dyn std::error::Error>> {
    if args.len() == 1 && (args[0] == "--help" || args[0] == "-h") {
        println!("{HELP}");
        return Ok(());
    }
    let mut opts = HashMap::new();
    let mut iter = args.iter();
    while let Some(key) = iter.next() {
        let key = key.to_str().ok_or("invalid option")?;
        if opts
            .insert(key, iter.next().ok_or("missing option value")?)
            .is_some()
        {
            return Err("duplicate option".into());
        }
    }
    if opts.len() != 3
        || !["--segmentation", "--stride", "--output"]
            .iter()
            .all(|k| opts.contains_key(k))
    {
        return Err(HELP.into());
    }
    let stride: usize = opts["--stride"].to_str().ok_or("invalid stride")?.parse()?;
    if !(1..=8).contains(&stride) {
        return Err("stride must be between 1 and 8".into());
    }
    let input = Path::new(opts["--segmentation"]);
    let seeded = input.join("segmentation.json");
    let imported = input.join("import.json");
    let report_path = match (seeded.is_file(), imported.is_file()) {
        (true, false) => seeded,
        (false, true) => imported,
        _ => return Err("expected exactly one segmentation or import receipt".into()),
    };
    let report_bytes = read_bounded(&report_path, 1_000_000)?;
    let report: Value = serde_json::from_slice(&report_bytes)?;
    if !matches!(
        report["schema"].as_str(),
        Some("heart-seeded-segmentation-result-v1" | "heart-imported-labelmap-result-v1")
    ) || report["mask"]["file"] != "mask.nrrd"
    {
        return Err("unsupported segmentation receipt".into());
    }
    let limits = Limits {
        input_bytes: 4 * 1024 * 1024,
        voxels: MAX_VOXELS,
        ..Limits::default()
    };
    let (raw, map) = labelmap::read_map(&input.join("mask.nrrd"), 0.001, limits)?;
    if report["mask"]["sha256"] != segment::sha(&raw)
        || report["mask"]["dimensions"] != json!(map.dims)
        || !compare_vector(&report["mask"]["origin_lps_m"], &map.origin_m)
    {
        return Err("mask identity or geometry does not match receipt".into());
    }
    let axes = report["input"]
        .get("axes_m")
        .or_else(|| report["input"].get("axes_lps_m"))
        .and_then(Value::as_array)
        .ok_or("missing receipt axes")?;
    if axes.len() != 3
        || !axes
            .iter()
            .zip(&map.axes_m)
            .all(|(a, b)| compare_vector(a, b))
    {
        return Err("mask axes differ from receipt".into());
    }
    let content_hash = report["input"]["content_set_sha256"]
        .as_str()
        .ok_or("missing source identity")?;
    if content_hash.len() != 64
        || !content_hash
            .bytes()
            .all(|b| b.is_ascii_digit() || (b'a'..=b'f').contains(&b))
    {
        return Err("invalid source identity".into());
    }
    if map.dims.iter().any(|d| *d < stride) {
        return Err("stride must not exceed any mask dimension".into());
    }
    let started = Instant::now();
    let cancelled = || started.elapsed() > Duration::from_secs(120);
    let n = map.dims.iter().product::<usize>();
    let mut original_count = 0usize;
    for i in 0..n {
        if i % 4096 == 0 && cancelled() {
            return Err("mask conversion deadline".into());
        }
        match map.value(i) {
            0 => (),
            1 => original_count += 1,
            _ => return Err("mask must contain only labels 0 and 1".into()),
        }
    }
    if report["selected_voxels"].as_u64() != Some(original_count as u64) {
        return Err("selected voxel count differs from receipt".into());
    }
    let dims = map.dims.map(|d| d.div_ceil(stride));
    let mut blocks = Vec::new();
    let mut retained_voxel_volume = 0usize;
    for z in 0..dims[2] {
        if cancelled() {
            return Err("mask conversion deadline".into());
        }
        for y in 0..dims[1] {
            for x in 0..dims[0] {
                let mut foreground = 0usize;
                let extent = [x, y, z].map(|coordinate| coordinate * stride);
                let shape: [usize; 3] =
                    std::array::from_fn(|axis| (map.dims[axis] - extent[axis]).min(stride));
                let volume_per_block = shape.iter().product::<usize>();
                for dz in 0..shape[2] {
                    for dy in 0..shape[1] {
                        for dx in 0..shape[0] {
                            let index = ((z * stride + dz) * map.dims[1] + y * stride + dy)
                                * map.dims[0]
                                + x * stride
                                + dx;
                            foreground += usize::from(map.value(index) == 1);
                        }
                    }
                }
                if 2 * foreground >= volume_per_block {
                    if blocks.len() >= MAX_CELLS / 6 {
                        return Err("tetrahedron count limit".into());
                    }
                    blocks.push([x, y, z]);
                    retained_voxel_volume += volume_per_block;
                }
            }
        }
    }
    if blocks.is_empty() {
        return Err("no foreground blocks after majority coarsening".into());
    }
    let mut lookup: HashMap<[usize; 3], u32> = HashMap::new();
    let mut vertices: Vec<Point3<f64>> = Vec::new();
    let mut cells = Vec::with_capacity(blocks.len() * 6);
    let mut cell_blocks = Vec::with_capacity(blocks.len() * 6);
    for (block_number, &block) in blocks.iter().enumerate() {
        if block_number % 256 == 0 && cancelled() {
            return Err("mask conversion deadline".into());
        }
        let mut corner = [0u32; 8];
        for (bits, slot) in corner.iter_mut().enumerate() {
            let key = [
                block[0] + (bits & 1),
                block[1] + ((bits >> 1) & 1),
                block[2] + ((bits >> 2) & 1),
            ];
            *slot = if let Some(&id) = lookup.get(&key) {
                id
            } else {
                if vertices.len() >= MAX_NODES {
                    return Err("vertex count limit".into());
                }
                let mut pos = map.origin_m;
                for (axis, &coordinate) in key.iter().enumerate() {
                    for (k, component) in pos.iter_mut().enumerate() {
                        let grid_coordinate = (coordinate * stride).min(map.dims[axis]);
                        *component += map.axes_m[axis][k] * (grid_coordinate as f64 - 0.5);
                    }
                }
                let id = vertices.len() as u32;
                vertices.push(Point3::new(pos[0], pos[1], pos[2]));
                lookup.insert(key, id);
                id
            };
        }
        for perm in PERMUTATIONS {
            let a = 1 << perm[0];
            let b = a | (1 << perm[1]);
            let mut ids = [corner[0], corner[a], corner[b], corner[7]];
            let p = ids.map(|i| vertices[i as usize]);
            let det = (p[1] - p[0]).dot(&(p[2] - p[0]).cross(&(p[3] - p[0])));
            if !det.is_finite() || det == 0.0 {
                return Err("degenerate block tetrahedron".into());
            }
            if det < 0.0 {
                ids.swap(1, 2);
            }
            cells.push(ids);
            cell_blocks.push(block);
        }
    }
    let mesh = TetrahedralMesh::new(
        vertices,
        cells,
        VolumeLimits {
            maximum_vertices: MAX_NODES,
            maximum_cells: MAX_CELLS,
            maximum_face_records: 4 * MAX_CELLS,
            ..VolumeLimits::default()
        },
        cancelled,
    )?;
    let volume: f64 = mesh.cell_geometry().iter().map(|g| g.volume_m3()).sum();
    if !volume.is_finite() || volume <= 0.0 {
        return Err("invalid mesh volume".into());
    }
    let axes = map.axes_m.map(|a| Point3::new(a[0], a[1], a[2]).coords);
    let voxel_volume = axes[0].dot(&axes[1].cross(&axes[2])).abs();
    let original_volume = original_count as f64 * voxel_volume;
    let block_volume = retained_voxel_volume as f64 * voxel_volume;
    if !original_volume.is_finite() || original_volume <= 0.0 || !block_volume.is_finite() {
        return Err("invalid source or block volume".into());
    }
    let mut bounds_min = [f64::INFINITY; 3];
    let mut bounds_max = [f64::NEG_INFINITY; 3];
    for point in mesh.vertices_m() {
        for k in 0..3 {
            bounds_min[k] = bounds_min[k].min(point[k]);
            bounds_max[k] = bounds_max[k].max(point[k]);
        }
    }
    let mut vtk = Vec::new();
    writeln!(
        vtk,
        "<?xml version=\"1.0\"?><VTKFile type=\"UnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\"><UnstructuredGrid><Piece NumberOfPoints=\"{}\" NumberOfCells=\"{}\">",
        mesh.vertices_m().len(),
        mesh.cells().len()
    )?;
    write!(
        vtk,
        "<Points><DataArray type=\"Float64\" NumberOfComponents=\"3\" format=\"ascii\">"
    )?;
    for p in mesh.vertices_m() {
        write!(vtk, "{:.17e} {:.17e} {:.17e} ", p.x, p.y, p.z)?;
    }
    write!(
        vtk,
        "</DataArray></Points><Cells><DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">"
    )?;
    for c in mesh.cells() {
        write!(vtk, "{} {} {} {} ", c[0], c[1], c[2], c[3])?;
    }
    write!(
        vtk,
        "</DataArray><DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">"
    )?;
    for i in 1..=mesh.cells().len() {
        write!(vtk, "{} ", i * 4)?;
    }
    write!(
        vtk,
        "</DataArray><DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">"
    )?;
    for _ in mesh.cells() {
        write!(vtk, "10 ")?;
    }
    write!(
        vtk,
        "</DataArray></Cells><CellData><DataArray type=\"Int32\" Name=\"mask_block_ijk\" NumberOfComponents=\"3\" format=\"ascii\">"
    )?;
    for b in &cell_blocks {
        write!(vtk, "{} {} {} ", b[0], b[1], b[2])?;
    }
    writeln!(
        vtk,
        "</DataArray></CellData></Piece></UnstructuredGrid></VTKFile>"
    )?;
    if vtk.len() > MAX_VTU {
        return Err("VTU output size limit".into());
    }
    let output = Path::new(opts["--output"]);
    let mut info = json!({"schema":"heart-mask-tetrahedra-v1","status":"completed","scope":"voxel-block majority approximation; research only, not anatomy or clinical validation","segmentation_receipt_sha256":segment::sha(&report_bytes),"source_content_set_sha256":content_hash,"mask_sha256":segment::sha(&raw),"mask_dimensions":map.dims,"mask_origin_lps_m":map.origin_m,"mask_axes_lps_m":map.axes_m,"stride":stride,"block_selection":"foreground when at least half of block voxels are selected; ties foreground","original_selected_voxels":original_count,"retained_blocks":blocks.len(),"original_foreground_volume_m3":original_volume,"block_foreground_volume_m3":block_volume,"block_volume_change_fraction":(block_volume-original_volume)/original_volume,"vertices":mesh.vertices_m().len(),"tetrahedra":mesh.cells().len(),"boundary_faces":mesh.boundary_faces().len(),"bounds_min_lps_m":bounds_min,"bounds_max_lps_m":bounds_max,"tetrahedral_volume_m3":volume,"mesh_sha256":segment::sha(&vtk),"coordinate_frame":"DICOM BIPED LPS; metres","limitations":"staircase voxel approximation; no anatomical labels, material, registration or clinical validation; edge/vertex-only contacts may be rejected"});
    info["edge_block_policy"] =
        json!("partial edge blocks use only in-bounds voxels and retain exact grid extent");
    info["retained_block_voxel_volume"] = json!(retained_voxel_volume);
    segment::create_private_dir(output)?;
    write_new(&output.join("mesh.vtu"), &vtk)?;
    let mut info_bytes = serde_json::to_vec_pretty(&info)?;
    info_bytes.push(b'\n');
    write_new(&output.join("mesh.json"), &info_bytes)?;
    println!(
        "Mask tetrahedral volume complete: {} (research only)",
        output.display()
    );
    Ok(())
}
