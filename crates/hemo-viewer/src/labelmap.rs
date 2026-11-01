//! Import a 3D scalar NRRD labelmap onto an exactly matched DICOM grid.
use super::*;
use flate2::read::MultiGzDecoder;
use hemo_geom::segmentation::{
    ExtractionLimits, GridGeometry, IsoOptions, MarchingTetrahedra, ScalarGrid, SurfaceExtractor,
};
use hemo_io::export::{
    BufferVisualizationExporter, Compression, ExportFormat, ExportOptions, VertexFields,
    VisualizationExporter,
};
use serde_json::json;
use std::{
    collections::{BTreeMap, HashMap},
    ffi::OsString,
};

const MAX_ROI: usize = 2_000_000;
const GEOMETRY_TOLERANCE_M: f64 = 1e-5;
const HELP: &str = "Usage:\n  hemo-viewer import-labelmap --input DICOM_DIRECTORY --series CODE --labelmap LABEL.nrrd --label POSITIVE_INTEGER --labelmap-scale-to-m NUMBER --output NEW_DIRECTORY\n  hemo-viewer import-labelmap --demo --labelmap LABEL.nrrd --label POSITIVE_INTEGER --labelmap-scale-to-m NUMBER --output NEW_DIRECTORY\nImports one scalar label from a 3D NRRD whose complete grid matches the DICOM. Research use only.";

pub(super) struct Labelmap {
    pub(super) dims: [usize; 3],
    pub(super) origin_m: [f64; 3],
    pub(super) axes_m: [[f64; 3]; 3],
    data: Zeroizing<Vec<u8>>,
    width: usize,
    signed: bool,
    little: bool,
}

fn vector(text: &str) -> Result<[f64; 3], Box<dyn std::error::Error>> {
    let text = text
        .trim()
        .strip_prefix('(')
        .and_then(|s| s.strip_suffix(')'))
        .ok_or("expected NRRD vector")?;
    let values = text
        .split(',')
        .map(|s| s.trim().parse::<f64>())
        .collect::<std::result::Result<Vec<_>, _>>()?;
    if values.len() != 3 || values.iter().any(|x| !x.is_finite()) {
        return Err("invalid NRRD vector".into());
    }
    Ok([values[0], values[1], values[2]])
}

fn vectors(text: &str) -> Result<[[f64; 3]; 3], Box<dyn std::error::Error>> {
    let mut s = text.trim();
    let mut out = Vec::new();
    while !s.is_empty() {
        if !s.starts_with('(') {
            return Err("expected three spatial NRRD directions".into());
        }
        let end = s.find(')').ok_or("invalid NRRD directions")?;
        out.push(vector(&s[..=end])?);
        s = s[end + 1..].trim_start();
    }
    out.try_into()
        .map_err(|_| "expected three spatial NRRD directions".into())
}

fn parse(
    bytes: &[u8],
    scale: f64,
    max_voxels: usize,
) -> Result<Labelmap, Box<dyn std::error::Error>> {
    if !scale.is_finite() || scale <= 0.0 {
        return Err("labelmap scale must be finite and positive".into());
    }
    let marker = [
        bytes
            .windows(2)
            .position(|w| w == b"\n\n")
            .map(|i| (i, i + 2)),
        bytes
            .windows(4)
            .position(|w| w == b"\r\n\r\n")
            .map(|i| (i, i + 4)),
    ]
    .into_iter()
    .flatten()
    .min_by_key(|x| x.0)
    .ok_or("missing NRRD header terminator")?;
    if marker.0 > 65_536 {
        return Err("NRRD header size limit".into());
    }
    let header = std::str::from_utf8(&bytes[..marker.0])?;
    let mut lines = header.lines();
    if !matches!(
        lines.next().map(str::trim),
        Some("NRRD0001" | "NRRD0002" | "NRRD0003" | "NRRD0004" | "NRRD0005")
    ) {
        return Err("unsupported NRRD magic".into());
    }
    let mut fields = HashMap::new();
    for line in lines {
        let line = line.trim();
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        if let Some((key, _)) = line.split_once(":=") {
            let key = key.to_ascii_lowercase();
            if key.starts_with("segmentation_") || (key.starts_with("segment") && key.contains('_'))
            {
                return Err("Slicer segmentation metadata is unsupported; export a scalar labelmap with reference geometry".into());
            }
            continue;
        }
        let (key, value) = line.split_once(':').ok_or("malformed NRRD field")?;
        if fields
            .insert(key.trim().to_ascii_lowercase(), value.trim())
            .is_some()
        {
            return Err("duplicate NRRD field".into());
        }
    }
    for key in ["data file", "datafile", "byte skip", "line skip"] {
        if fields.contains_key(key) {
            return Err("detached or skipped NRRD data is unsupported".into());
        }
    }
    if fields.get("dimension") != Some(&"3") {
        return Err("labelmap must be three-dimensional".into());
    }
    if fields.get("space dimension").is_some_and(|v| *v != "3") {
        return Err("labelmap space dimension must be three".into());
    }
    if let Some(kinds) = fields.get("kinds") {
        let v: Vec<_> = kinds.split_whitespace().collect();
        if v.len() != 3 || v.iter().any(|x| !matches!(*x, "domain" | "space")) {
            return Err("labelmap axes must be spatial".into());
        }
    }
    let dims: Vec<usize> = fields
        .get("sizes")
        .ok_or("missing NRRD sizes")?
        .split_whitespace()
        .map(str::parse)
        .collect::<std::result::Result<_, _>>()?;
    let dims: [usize; 3] = dims.try_into().map_err(|_| "invalid NRRD sizes")?;
    let count = dims
        .iter()
        .try_fold(1usize, |a, &b| a.checked_mul(b))
        .ok_or("NRRD size overflow")?;
    if dims.contains(&0) || count > max_voxels {
        return Err("NRRD voxel limit".into());
    }
    let (width, signed) = match fields
        .get("type")
        .ok_or("missing NRRD type")?
        .to_ascii_lowercase()
        .as_str()
    {
        "uchar" | "unsigned char" | "uint8" | "uint8_t" => (1, false),
        "char" | "signed char" | "int8" | "int8_t" => (1, true),
        "short" | "short int" | "signed short" | "signed short int" | "int16" | "int16_t" => {
            (2, true)
        }
        "ushort" | "unsigned short" | "unsigned short int" | "uint16" | "uint16_t" => (2, false),
        "int" | "signed int" | "int32" | "int32_t" => (4, true),
        "uint" | "unsigned int" | "uint32" | "uint32_t" => (4, false),
        _ => return Err("unsupported NRRD integer label type".into()),
    };
    let little = if width == 1 {
        true
    } else {
        match fields.get("endian").copied() {
            Some("little") => true,
            Some("big") => false,
            _ => return Err("missing or unsupported NRRD endian".into()),
        }
    };
    let space = fields
        .get("space")
        .ok_or("missing NRRD patient space")?
        .to_ascii_lowercase();
    let signs = match space.as_str() {
        "left-posterior-superior" | "lps" => [1., 1., 1.],
        "right-anterior-superior" | "ras" => [-1., -1., 1.],
        _ => return Err("unsupported NRRD coordinate space".into()),
    };
    if let Some(units) = fields.get("space units") {
        let units: Vec<_> = units.split_whitespace().collect();
        if units.len() != 3 || units.iter().any(|x| *x != units[0]) {
            return Err("unsupported NRRD space units".into());
        }
        let declared = match units[0].trim_matches('"') {
            "mm" => 0.001,
            "cm" => 0.01,
            "m" => 1.0,
            _ => return Err("unsupported NRRD space unit".into()),
        };
        if (scale - declared).abs() > 1e-12 * declared {
            return Err("labelmap scale conflicts with declared NRRD units".into());
        }
    }
    let mut origin = vector(fields.get("space origin").ok_or("missing NRRD origin")?)?;
    let mut axes = vectors(
        fields
            .get("space directions")
            .ok_or("missing NRRD directions")?,
    )?;
    for i in 0..3 {
        origin[i] *= scale * signs[i];
        for axis in &mut axes {
            axis[i] *= scale * signs[i];
        }
    }
    if origin
        .iter()
        .chain(axes.iter().flatten())
        .any(|x| !x.is_finite())
    {
        return Err("NRRD geometry overflow".into());
    }
    let size = count.checked_mul(width).ok_or("NRRD data overflow")?;
    let payload = &bytes[marker.1..];
    let mut data = Zeroizing::new(Vec::new());
    match fields.get("encoding").copied() {
        Some("raw") => {
            if payload.len() != size {
                return Err("NRRD payload size mismatch".into());
            }
            data.extend_from_slice(payload);
        }
        Some("gzip" | "gz") => {
            MultiGzDecoder::new(payload)
                .take((size as u64) + 1)
                .read_to_end(&mut data)?;
            if data.len() != size {
                return Err("NRRD decompressed size mismatch".into());
            }
        }
        _ => return Err("unsupported NRRD encoding".into()),
    }
    Ok(Labelmap {
        dims,
        origin_m: origin,
        axes_m: axes,
        data,
        width,
        signed,
        little,
    })
}

impl Labelmap {
    pub(super) fn value(&self, i: usize) -> i64 {
        let p = &self.data[i * self.width..(i + 1) * self.width];
        match (self.width, self.signed, self.little) {
            (1, false, _) => i64::from(p[0]),
            (1, true, _) => i64::from(p[0] as i8),
            (2, false, true) => i64::from(u16::from_le_bytes([p[0], p[1]])),
            (2, false, false) => i64::from(u16::from_be_bytes([p[0], p[1]])),
            (2, true, true) => i64::from(i16::from_le_bytes([p[0], p[1]])),
            (2, true, false) => i64::from(i16::from_be_bytes([p[0], p[1]])),
            (4, false, true) => i64::from(u32::from_le_bytes([p[0], p[1], p[2], p[3]])),
            (4, false, false) => i64::from(u32::from_be_bytes([p[0], p[1], p[2], p[3]])),
            (4, true, true) => i64::from(i32::from_le_bytes([p[0], p[1], p[2], p[3]])),
            (4, true, false) => i64::from(i32::from_be_bytes([p[0], p[1], p[2], p[3]])),
            _ => unreachable!(),
        }
    }
}

pub(super) type EncodedLabelmap = (Zeroizing<Vec<u8>>, Labelmap);

pub(super) fn read_map(
    path: &Path,
    scale: f64,
    limits: Limits,
) -> Result<EncodedLabelmap, Box<dyn std::error::Error>> {
    let mut file = File::open(path)?;
    if !file.metadata()?.is_file() {
        return Err("labelmap must be a regular file".into());
    }
    let mut bytes = Zeroizing::new(Vec::new());
    Read::by_ref(&mut file)
        .take(limits.input_bytes as u64 + 1)
        .read_to_end(&mut bytes)?;
    if bytes.is_empty() || bytes.len() > limits.input_bytes {
        return Err("labelmap input size limit".into());
    }
    let map = parse(&bytes, scale, limits.voxels)?;
    Ok((bytes, map))
}

pub fn list(args: &[OsString]) -> Result<(), Box<dyn std::error::Error>> {
    if args.len() == 1 && args[0] == "--help" {
        println!(
            "Usage: hemo-viewer list-labels LABEL.nrrd --labelmap-scale-to-m NUMBER\nLists numeric label values and voxel counts, without inferring anatomy."
        );
        return Ok(());
    }
    if args.len() != 3 || args[1] != "--labelmap-scale-to-m" {
        return Err(
            "usage: hemo-viewer list-labels LABEL.nrrd --labelmap-scale-to-m NUMBER".into(),
        );
    }
    let scale: f64 = args[2].to_str().ok_or("invalid labelmap scale")?.parse()?;
    let (bytes, map) = read_map(Path::new(&args[0]), scale, Limits::default())?;
    let mut counts = BTreeMap::<i64, usize>::new();
    for i in 0..map.dims[0] * map.dims[1] * map.dims[2] {
        *counts.entry(map.value(i)).or_default() += 1;
        if counts.len() > 1024 {
            return Err("too many distinct label values".into());
        }
    }
    println!("SHA256 {}\nLABEL  VOXELS", segment::sha(&bytes));
    for (label, count) in counts {
        println!("{label:5}  {count}");
    }
    Ok(())
}

fn alignment(
    map: &Labelmap,
    volume: &hemo_io::dicom::VoxelVolume,
) -> Result<(f64, f64), Box<dyn std::error::Error>> {
    if map.dims != volume.dimensions() {
        return Err("labelmap dimensions do not match DICOM volume".into());
    }
    if map.dims.iter().any(|&n| n < 3) {
        return Err("labelmap dimensions must each be at least three".into());
    }
    let origin = volume.origin_m();
    let axes = volume.voxel_axes_m();
    let min_spacing = axes.iter().map(|a| a.norm()).fold(f64::INFINITY, f64::min);
    if !min_spacing.is_finite() || min_spacing <= 0.0 {
        return Err("invalid DICOM spacing".into());
    }
    let tolerance = GEOMETRY_TOLERANCE_M.min(0.01 * min_spacing);
    let mut max = 0.0_f64;
    for bits in 0..8 {
        let idx: [usize; 3] = std::array::from_fn(|i| {
            if bits & (1 << i) == 0 {
                0
            } else {
                map.dims[i] - 1
            }
        });
        for k in 0..3 {
            let a = map.origin_m[k]
                + (0..3)
                    .map(|i| map.axes_m[i][k] * idx[i] as f64)
                    .sum::<f64>();
            let b = origin[k] + (0..3).map(|i| axes[i][k] * idx[i] as f64).sum::<f64>();
            if !a.is_finite() || !b.is_finite() {
                return Err("labelmap geometry overflow".into());
            }
            max = max.max((a - b).abs());
        }
    }
    if !max.is_finite() || max > tolerance {
        return Err("labelmap geometry differs from DICOM grid".into());
    }
    Ok((max, tolerance))
}

pub fn run(args: &[OsString]) -> Result<(), Box<dyn std::error::Error>> {
    if args.len() == 1 && args[0] == "--help" {
        println!("{HELP}");
        return Ok(());
    }
    let mut it = args.iter();
    let mut opts = HashMap::new();
    let mut demo = false;
    while let Some(arg) = it.next() {
        let key = arg.to_str().ok_or("invalid option")?;
        if key == "--demo" {
            if demo {
                return Err("duplicate demo".into());
            }
            demo = true;
        } else {
            let value = it.next().ok_or("missing option value")?;
            if opts.insert(key, value).is_some() {
                return Err("duplicate option".into());
            }
        }
    }
    let keys = ["--labelmap", "--label", "--labelmap-scale-to-m", "--output"];
    if !keys.iter().all(|k| opts.contains_key(k))
        || (demo && opts.len() != 4)
        || (!demo
            && (opts.len() != 6 || !opts.contains_key("--input") || !opts.contains_key("--series")))
    {
        return Err(HELP.into());
    }
    let label: u32 = opts["--label"].to_str().ok_or("invalid label")?.parse()?;
    if label == 0 {
        return Err("label must be positive".into());
    }
    let scale: f64 = opts["--labelmap-scale-to-m"]
        .to_str()
        .ok_or("invalid labelmap scale")?
        .parse()?;
    let limits = Limits::default();
    let (label_bytes, map) = read_map(Path::new(opts["--labelmap"]), scale, limits)?;
    let instances = if demo {
        hemo_viewer::demo::demo_images()
            .into_iter()
            .map(Zeroizing::new)
            .collect()
    } else {
        let code = opts["--series"].to_str().ok_or("invalid series code")?;
        let selected = discover::discover(Path::new(opts["--input"]), limits)?
            .into_iter()
            .find(|x| x.code == code)
            .ok_or("series code not found")?;
        let paths: Vec<_> = selected.files.into_iter().map(|p| (p, false)).collect();
        load_paths(&paths, Some(code), limits)?
    };
    let slices: Vec<_> = instances.iter().map(|v| v.as_slice()).collect();
    let volume = NativeDicomParser.parse_series(&slices, limits)?;
    if !volume.biped_patient_coordinates() {
        return Err("labelmap import requires BIPED patient coordinates".into());
    }
    let (discrepancy, tolerance) = alignment(&map, &volume)?;
    let d = map.dims;
    let mut min = d;
    let mut max = [0usize; 3];
    let mut selected = 0usize;
    for i in 0..d[0] * d[1] * d[2] {
        if map.value(i) == i64::from(label) {
            let p = [i % d[0], i / d[0] % d[1], i / (d[0] * d[1])];
            for axis in 0..3 {
                min[axis] = min[axis].min(p[axis]);
                max[axis] = max[axis].max(p[axis]);
            }
            selected += 1;
        }
    }
    if selected == 0 {
        return Err("selected label is absent".into());
    }
    if (0..3).any(|i| min[i] == 0 || max[i] + 1 == d[i]) {
        return Err("selected label touches image boundary".into());
    }
    let roi_min = min.map(|v| v - 1);
    let roi_max = max.map(|v| v + 1);
    let roi: [usize; 3] = std::array::from_fn(|i| roi_max[i] - roi_min[i] + 1);
    let count = roi
        .iter()
        .try_fold(1usize, |a, &v| a.checked_mul(v))
        .ok_or("ROI overflow")?;
    if count > MAX_ROI {
        return Err("label bounding box exceeds ROI limit".into());
    }
    let origin = volume.voxel_position(roi_min)?;
    let geometry = GridGeometry::new(roi, origin, volume.voxel_axes_m())?;
    let mut mask = Zeroizing::new(Vec::with_capacity(count));
    for z in roi_min[2]..=roi_max[2] {
        for y in roi_min[1]..=roi_max[1] {
            for x in roi_min[0]..=roi_max[0] {
                mask.push(u8::from(
                    map.value(x + d[0] * (y + d[1] * z)) == i64::from(label),
                ));
            }
        }
    }
    let scalar = Zeroizing::new(mask.iter().map(|&v| f32::from(v)).collect::<Vec<_>>());
    let surface = MarchingTetrahedra.extract(
        ScalarGrid::new(geometry, &scalar)?,
        IsoOptions {
            limits: ExtractionLimits {
                cells: 2_100_000,
                vertices: 500_000,
                triangles: 1_000_000,
            },
            ..IsoOptions::default()
        },
    )?;
    let vtp = Zeroizing::new(
        BufferVisualizationExporter
            .export(
                surface.mesh(),
                &VertexFields::default(),
                ExportOptions {
                    format: ExportFormat::Vtp,
                    compression: Compression::None,
                    maximum_bytes: 64 * 1024 * 1024,
                },
            )?
            .bytes,
    );
    let nrrd = Zeroizing::new(segment::mask_nrrd(&geometry, &mask)?);
    let input_origin = volume.origin_m();
    let mut report = json!({"schema":"heart-imported-labelmap-result-v1","scope":"explicit labelmap surface; research only; no anatomical or clinical validation","input":{"kind":if demo {"synthetic demo"} else {"caller-selected DICOM series"},"file_count":instances.len(),"content_set_sha256":segment::source_digest(&instances),"dimensions":d,"origin_lps_m":[input_origin.x,input_origin.y,input_origin.z],"axes_lps_m":volume.voxel_axes_m().map(|v|[v.x,v.y,v.z])},"labelmap_sha256":segment::sha(&label_bytes),"label":label,"labelmap_scale_to_m":scale,"labelmap_grid_lps_m":{"origin":map.origin_m,"axes":map.axes_m},"geometry_max_corner_component_error_m":discrepancy,"geometry_tolerance_m":tolerance,"coordinate_frame":"DICOM BIPED LPS; metres","selected_voxels":selected,"selected_bbox_min":min,"selected_bbox_max_inclusive":max,"roi_min":roi_min,"roi_max_inclusive":roi_max,"surface":{"file":"surface.vtp","sha256":segment::sha(&vtp),"vertices":surface.mesh().vertices().len(),"triangles":surface.mesh().triangles().len(),"closed":surface.is_closed(),"units":"metres"},"mask":{"file":"mask.nrrd","sha256":segment::sha(&nrrd),"dimensions":roi,"origin_lps_m":[origin.x,origin.y,origin.z]}});
    report["input"]["max_slice_origin_fit_error_m"] = json!(volume.max_slice_origin_fit_error_m());
    let output = Path::new(opts["--output"]);
    segment::create_private_dir(output)?;
    write_new(&output.join("mask.nrrd"), &nrrd)?;
    write_new(&output.join("surface.vtp"), &vtp)?;
    write_new(
        &output.join("import.json"),
        &serde_json::to_vec_pretty(&report)?,
    )?;
    eprintln!(
        "Saved {}. Outputs contain image-derived data; research use only.",
        output.display()
    );
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn alignment_tolerance_scales_down_for_fine_voxels() {
        let mut images = hemo_viewer::demo::demo_images();
        for image in &mut images {
            let tag = [0x28, 0, 0x30, 0, b'D', b'S'];
            let pos = image.windows(tag.len()).position(|v| v == tag).unwrap();
            let len = u16::from_le_bytes([image[pos + 6], image[pos + 7]]) as usize;
            let mut value = b"0.001\\0.001".to_vec();
            if value.len() & 1 == 1 {
                value.push(b' ');
            }
            image[pos + 6..pos + 8].copy_from_slice(&(value.len() as u16).to_le_bytes());
            image.splice(pos + 8..pos + 8 + len, value);
        }
        let slices: Vec<_> = images.iter().map(Vec::as_slice).collect();
        let volume = NativeDicomParser
            .parse_series(&slices, Limits::default())
            .unwrap();
        let origin = volume.origin_m();
        let axes = volume.voxel_axes_m();
        let mut map = Labelmap {
            dims: volume.dimensions(),
            origin_m: [origin.x + 5e-7, origin.y, origin.z],
            axes_m: axes.map(|a| [a.x, a.y, a.z]),
            data: Zeroizing::new(Vec::new()),
            width: 1,
            signed: false,
            little: true,
        };
        assert!(alignment(&map, &volume).is_err());
        map.origin_m[0] = origin.x + 5e-9;
        let (error, tolerance) = alignment(&map, &volume).unwrap();
        assert!((error - 5e-9).abs() < 1e-15 && (tolerance - 1e-8).abs() < 1e-15);
    }
}
